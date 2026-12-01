"""PB-4 slit-carriage sampling work orders and same-grid retake verification.

A work order walks the slit carriage through native detector columns in a fixed
station order.  Every station reuses the vertical cross-dispersion profile of
that column: the slit must cover one continuous run of original rows whose
background-subtracted positive flux collects at least the requested share of
the complete, natively measured profile.  Adjacent stations can only be joined
when their actual centre-row difference stays within the carriage step limit.

The retake check never shifts the detector grid, borrows light from neighbouring
windows or reuses stored values: each saved window is re-read only from the new
frame's original pixels inside the same column and row interval.
"""

import numpy as np

from .colour import luminance_from_frame
from .values import InputError, integer, rounded, value_range


def _integer_list(value, label, low, high, *, minimum, maximum):
    if not isinstance(value, (list, tuple)) or not value:
        raise InputError(f"{label} must list at least one whole number.")
    rows = [integer(item, label, low, high) for item in value]
    if not minimum <= len(rows) <= maximum:
        raise InputError(f"{label} must contain {minimum} to {maximum} entries.")
    if len(set(rows)) != len(rows):
        raise InputError(f"{label} must not repeat a detector column.")
    return rows


def _station_columns(params, width):
    columns = params.get("columns")
    if columns is None:
        raise InputError("List the native detector columns to stop at, in carriage order.")
    return _integer_list(columns, "Station columns", 0, width - 1, minimum=1, maximum=24)


def _row_bounds(params, height):
    first = integer(params.get("first_row", 0), "First profile row", 0, height - 2)
    last = integer(params.get("last_row", height - 1), "Last profile row", first + 1, height - 1)
    return first, last


def _centre_limits(params, first, last, half_height, height):
    lowest = first + half_height
    highest = last - half_height
    if lowest > highest:
        raise InputError("The profile span is too short for the requested slit half height.")
    low = params.get("centre_first")
    high = params.get("centre_last")
    centre_first = integer(low, "First usable centre row", lowest, highest) if low is not None else lowest
    centre_last = integer(high, "Last usable centre row", centre_first, highest) if high is not None else highest
    if centre_first > centre_last:
        raise InputError("The usable centre-row range is empty.")
    return centre_first, centre_last


def _profile(light, native, column, first, last, background):
    span = np.arange(first, last + 1)
    measured = native[span, column]
    if not bool(measured.all()):
        missing = span[~measured].tolist()
        return None, span, missing
    readings = np.maximum(light[span, column] - background, 0.0)
    return readings, span, []


def _window_candidates(readings, span, column, half_height, max_rows, required_fraction, total_flux):
    first, last = int(span[0]), int(span[-1])
    window_len = 2 * half_height + 1
    if window_len > max_rows:
        raise InputError("The slit is taller than the largest allowed window.")
    candidates = []
    for centre in range(first + half_height, last - half_height + 1):
        rows = np.arange(centre - half_height, centre + half_height + 1)
        flux = float(readings[rows - first].sum())
        fraction = float(flux / total_flux) if total_flux > 1e-12 else 0.0
        if fraction + 1e-12 >= required_fraction:
            candidates.append({
                "column": column, "centre_row": centre,
                "upper_original_row": centre - half_height, "lower_original_row": centre + half_height,
                "window_rows": window_len, "window_flux": rounded(flux, 6),
                "collected_fraction": rounded(fraction, 6),
            })
    return candidates


def _prune_frontier(states):
    """Keep nondominated (max flux, min movement) states for one station."""
    ordered = sorted(states, key=lambda state: (-state["flux"], state["movement"], state["path"]))
    kept = []
    best_movement = None
    for state in ordered:
        if best_movement is None or state["movement"] < best_movement:
            kept.append(state)
            best_movement = state["movement"]
    return kept


def _extend_frontier(previous, candidates, step_limit):
    frontier = []
    for window in candidates:
        centre = window["centre_row"]
        for state in previous:
            difference = abs(centre - state["path"][-1])
            if difference <= step_limit:
                frontier.append({
                    "flux": state["flux"] + window["window_flux"],
                    "movement": state["movement"] + difference,
                    "path": state["path"] + [centre],
                })
    return _prune_frontier(frontier)


def _route_payload(station_order, windows_by_station, state):
    route = []
    total_fraction = 0.0
    for index, centre in enumerate(state["path"]):
        station = station_order[index]
        window = next(item for item in windows_by_station[index] if item["centre_row"] == centre)
        total_fraction += window["collected_fraction"]
        route.append({
            "station": index + 1, "column": station["column"],
            "centre_row": centre, "upper_original_row": window["upper_original_row"],
            "lower_original_row": window["lower_original_row"], "window_rows": window["window_rows"],
            "window_flux": window["window_flux"], "collected_fraction": window["collected_fraction"],
            "step_from_previous_px": 0 if index == 0 else abs(centre - state["path"][index - 1]),
        })
    return {
        "centres": list(state["path"]), "stations": route,
        "total_collected_fraction": rounded(total_fraction, 6),
        "total_window_flux": rounded(state["flux"], 6),
        "total_movement_px": int(state["movement"]),
    }


def slit_plan(frame, params):
    height, width = frame.shape
    columns = _station_columns(params, width)
    first, last = _row_bounds(params, height)
    half_height = integer(params.get("slit_half_height_px", 7), "Slit half height", 1, height // 2)
    max_rows = integer(params.get("maximum_window_rows", 15), "Maximum window rows",
                       2 * half_height + 1, height)
    step_limit = integer(params.get("maximum_step_px", 9), "Maximum centre-row step", 0, height)
    required_fraction = value_range(params.get("required_fraction", 0.62),
                                    "Required profile flux fraction", 0.0001, 0.9999)
    background = value_range(params.get("background_level", 0.08),
                             "Continuum reference luminance", 0.0, 0.88)
    centre_first, centre_last = _centre_limits(params, first, last, half_height, height)
    preference = params.get("route_preference", "light")
    if preference not in ("light", "motion", "auto"):
        raise InputError("Route preference must be light, motion or auto.")

    light, native = luminance_from_frame(frame)
    positive = np.maximum(light - background, 0.0)
    positive[~native] = 0.0

    station_order = []
    windows_by_station = []
    incomplete = []
    for index, column in enumerate(columns, start=1):
        readings, span, missing = _profile(light, native, column, first, last, background)
        entry = {
            "station": index, "column": column, "profile_first_row": first,
            "profile_last_row": last, "centre_first_row": centre_first,
            "centre_last_row": centre_last, "slit_half_height_px": half_height,
            "maximum_window_rows": max_rows, "required_fraction": rounded(required_fraction, 6),
            "background_level": rounded(background, 6),
        }
        if readings is None:
            entry.update({
                "complete_native_profile": False, "missing_original_rows": missing,
                "profile_flux": None, "eligible_windows": 0,
            })
            incomplete.append({"station": index, "column": column, "missing_original_rows": missing})
            station_order.append(entry)
            windows_by_station.append([])
            continue
        total_flux = float(readings.sum())
        entry.update({
            "complete_native_profile": True, "missing_original_rows": [],
            "profile_flux": rounded(total_flux, 6),
        })
        candidates = _window_candidates(
            readings, span, column, half_height, max_rows, required_fraction, total_flux
        )
        usable = [item for item in candidates if centre_first <= item["centre_row"] <= centre_last]
        entry["eligible_windows"] = len(usable)
        if not usable:
            best = max((item["collected_fraction"] for item in candidates), default=0.0)
            entry["best_available_fraction"] = rounded(best, 6)
            incomplete.append({
                "station": index, "column": column,
                "reason": "No continuous slit window reaches the required profile flux fraction.",
                "best_available_fraction": rounded(best, 6),
            })
        station_order.append(entry)
        windows_by_station.append(usable)

    support = np.zeros(frame.shape, dtype=bool)
    selection = np.zeros(frame.shape, dtype=bool)
    edge = np.zeros(frame.shape, dtype=bool)
    for column, windows in zip(columns, windows_by_station, strict=True):
        support[first : last + 1, column] = native[first : last + 1, column]
        for window in windows:
            rows = np.arange(window["upper_original_row"], window["lower_original_row"] + 1)
            selection[rows, column] = True
        if windows:
            edge[windows[0]["upper_original_row"], column] = True
            edge[windows[-1]["lower_original_row"], column] = True

    routes = []
    route_choices = []
    chosen = None
    blocked = list(incomplete)
    if all(windows for windows in windows_by_station):
        frontier = [
            {"flux": window["window_flux"], "movement": 0, "path": [window["centre_row"]]}
            for window in windows_by_station[0]
        ]
        for candidates in windows_by_station[1:]:
            frontier = _extend_frontier(frontier, candidates, step_limit)
            if not frontier:
                break
        routes = [_route_payload(station_order, windows_by_station, state) for state in frontier]
        if routes:
            light_route = max(routes, key=lambda item: (item["total_window_flux"], -item["total_movement_px"]))
            motion_route = min(routes, key=lambda item: (item["total_movement_px"], -item["total_window_flux"]))
            objectives_coincide = light_route["centres"] == motion_route["centres"]
            route_choices = [
                {"objective": "most_light", **light_route, "objectives_coincide": objectives_coincide},
                {"objective": "least_motion", **motion_route, "objectives_coincide": objectives_coincide},
            ]
            if preference == "motion":
                chosen = motion_route
            elif preference == "light":
                chosen = light_route
            else:
                chosen = light_route
        else:
            blocked.append({"station": None, "column": None,
                            "reason": "No chain of windows stays within the centre-row step limit."})
    no_route = chosen is None
    missing_profile = any(not item["complete_native_profile"] for item in station_order)
    if no_route:
        if missing_profile:
            reason = "One or more profiles lack complete original rows, so no work order can be issued."
        elif not routes:
            reason = "No chain of windows stays within the centre-row step limit."
        else:
            reason = "A walkable slit route could not be built."
    else:
        if route_choices and route_choices[0]["objectives_coincide"]:
            reason = "One route simultaneously maximises collected light and minimises carriage movement."
        elif preference == "motion":
            reason = "The adopted route minimises carriage movement while meeting every station fraction and step limit."
        else:
            reason = "The adopted route maximises collected light while meeting every station fraction and step limit."

    report = {
        "title": "Slit carriage sampling work order",
        "annotation": [[column, first] for column in columns]
        + [[column, last] for column in reversed(columns)],
        "statistics": {
            "stations": len(columns),
            "complete_native_profiles": sum(1 for item in station_order if item["complete_native_profile"]),
            "stations_with_eligible_windows": sum(1 for item in station_order if item["eligible_windows"]),
            "pareto_routes": len(routes), "walkable": not no_route,
            "objectives_coincide": bool(routes and route_choices[0]["objectives_coincide"]),
            "adopted_total_flux": None if no_route else chosen["total_window_flux"],
            "adopted_collected_fraction_sum": None if no_route else chosen["total_collected_fraction"],
            "adopted_movement_px": None if no_route else chosen["total_movement_px"],
        },
        "parameters": {
            "slit_half_height_px": half_height, "maximum_window_rows": max_rows,
            "maximum_step_px": step_limit, "required_fraction": rounded(required_fraction, 6),
            "background_level": rounded(background, 6), "route_preference": preference,
        },
        "stations": station_order,
        "routes": routes,
        "route_choices": route_choices,
        "adopted_route": chosen,
        "blocked_stations": blocked,
        "decision": {"usable": not no_route, "reason": reason},
        "legend": "Continuous original-row windows from complete cross-dispersion profiles; "
                  "routes trade total collected light against total carriage movement.",
    }
    arrays = {"main": np.where(support, positive, np.nan), "support": support,
              "selection": selection, "edge": edge, "path": selection}
    return report, arrays


def _gap_rectangles(params, height, width):
    raw = params.get("gap_rectangles", [])
    if not isinstance(raw, list):
        raise InputError("Retake gap rectangles must be a list of row/column ranges.")
    if len(raw) > 12:
        raise InputError("List at most twelve retake gap rectangles.")
    rectangles = []
    for item in raw:
        if not isinstance(item, dict):
            raise InputError("Each retake gap rectangle needs integer bounds.")
        left = integer(item.get("left"), "Gap left column", 0, width - 1)
        right = integer(item.get("right"), "Gap right column", 0, width - 1)
        top = integer(item.get("top"), "Gap top row", 0, height - 1)
        bottom = integer(item.get("bottom"), "Gap bottom row", 0, height - 1)
        if right < left or bottom < top:
            raise InputError("Gap rectangle bounds must run from low to high.")
        rectangles.append((left, right, top, bottom))
    return rectangles


def _apply_gaps(native, rectangles):
    masked = native.copy()
    for left, right, top, bottom in rectangles:
        masked[top : bottom + 1, left : right + 1] = False
    return masked


def slit_retake(frame, params):
    saved = params.get("work_order")
    if not isinstance(saved, dict):
        raise InputError("Select the saved slit-carriage work order to retake.")
    stations = saved.get("stations")
    plan_route = saved.get("adopted_route")
    plan_params = saved.get("parameters", {})
    if not isinstance(stations, list) or not stations:
        raise InputError("The selected work order has no station list.")
    if not isinstance(plan_route, dict) or not isinstance(plan_route.get("stations"), list):
        raise InputError("The selected work order has no adopted route to retake.")
    if len(plan_route["stations"]) != len(stations):
        raise InputError("The work order route does not cover every listed station.")

    height, width = frame.shape
    background = value_range(plan_params.get("background_level", 0.08),
                             "Work order continuum reference luminance", 0.0, 0.88)
    required_fraction = value_range(plan_params.get("required_fraction", 0.62),
                                    "Work order required flux fraction", 0.0001, 0.9999)
    light, native = luminance_from_frame(frame)
    native = _apply_gaps(native, _gap_rectangles(params, height, width))
    positive = np.maximum(light - background, 0.0)
    positive[~native] = 0.0

    support = np.zeros(frame.shape, dtype=bool)
    selection = np.zeros(frame.shape, dtype=bool)
    gaps = np.zeros(frame.shape, dtype=bool)
    checks = []
    missing_rows = []
    failing = []
    for station, planned in zip(stations, plan_route["stations"], strict=True):
        column = integer(station.get("column"), "Work order station column", 0, width - 1)
        if planned.get("column") != column:
            raise InputError("The work order route stations are out of column order.")
        upper = integer(planned.get("upper_original_row"), "Planned window upper row", 0, height - 1)
        lower = integer(planned.get("lower_original_row"), "Planned window lower row", upper, height - 1)
        rows = np.arange(upper, lower + 1)
        window_native = native[rows, column]
        support[rows, column] = True
        selection[rows, column] = window_native
        gaps[rows, column] = ~window_native
        absent = rows[~window_native].tolist()
        if absent:
            missing_rows.append({"column": column, "rows": absent})
        plan_flux = value_range(planned.get("window_flux"), "Saved work order window flux", 0.0, 1e9)
        retake_flux = float(positive[rows, column].sum()) if window_native.all() else None
        ratio = (retake_flux / plan_flux) if retake_flux is not None and plan_flux > 1e-12 else None
        passed = ratio is not None and ratio + 1e-12 >= required_fraction
        if not passed and ratio is not None:
            failing.append({"column": column, "rows": [upper, lower], "observed_ratio": rounded(ratio, 6)})
        checks.append({
            "station": station["station"], "column": column,
            "upper_original_row": upper, "lower_original_row": lower,
            "window_rows": int(len(rows)), "original_rows_measured": int(window_native.sum()),
            "missing_original_rows": absent, "work_order_window_flux": rounded(plan_flux, 6),
            "retake_window_flux": rounded(retake_flux, 6) if retake_flux is not None else None,
            "retake_to_order_ratio": rounded(ratio, 6) if ratio is not None else None,
            "required_fraction": rounded(required_fraction, 6), "passes": bool(passed),
        })

    measured = [item for item in checks if not item["missing_original_rows"]]
    all_measured = len(measured) == len(checks)
    all_passing = all_measured and all(item["passes"] for item in checks)
    if all_passing:
        reason = "Every station was remeasured inside its saved window and meets the work order fraction."
    elif missing_rows:
        reason = "The retake lacks original pixels for one or more saved windows; no stored or neighbour values are substituted."
    else:
        reason = "Every window was remeasured but at least one station is below the work order flux fraction."

    report = {
        "title": "Slit carriage retake verification",
        "annotation": [[[item["column"], item["upper_original_row"]],
                        [item["column"], item["lower_original_row"]]] for item in checks],
        "statistics": {
            "stations": len(checks), "stations_measured": len(measured),
            "stations_with_missing_original_rows": len(missing_rows),
            "stations_below_fraction": len(failing), "all_stations_verified": bool(all_passing),
        },
        "required_fraction": rounded(required_fraction, 6),
        "background_level": rounded(background, 6),
        "station_checks": checks,
        "missing_original_windows": missing_rows,
        "fraction_failures": failing,
        "decision": {"usable": bool(all_passing), "reason": reason},
        "legend": "Only original pixels inside each saved work order window are read; the detector grid is never shifted.",
    }
    arrays = {"main": np.where(support, positive, np.nan), "support": support,
              "selection": selection, "gaps": gaps, "edge": gaps, "path": selection}
    return report, arrays
