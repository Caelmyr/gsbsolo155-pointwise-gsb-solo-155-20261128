"""Quartz wedge fitting order and same-grid flux recheck for the dual-exit bench.

The teaching card places the two spectral lines on their own detector columns.
Each column carries three calibrated readings: the pre-wedge light monitor, the
through exit and the cross exit.  The stored green channel byte is the calibrated
linear power code; a code ``n`` covers the half-cell range ``[n-0.5, n+0.5)``
(code 0 starts at zero), matching the round-to-nearest, half-rounds-up rule.

A single wedge locks one actual thickness ``d`` and one axis angle ``theta``.
With transverse-polarised input the cross exit receives
``S(theta) * A_k(d) = sin^2(2*theta) * sin^2(pi*k*d)`` of the pre-wedge power of
the band with constant ``k``; the through exit receives the rest.  The wedge does
not absorb light, so through and cross power together equal the monitor power.
"""

from dataclasses import dataclass, field

import numpy as np

from .values import InputError, rounded, value_range


# Teaching-card workcard geometry, zero-based detector coordinates.
MONITOR_ROW = 12
THROUGH_ROW = 22
CROSS_ROW = 34
BANDS = (
    {
        "band": "short", "label": "Short-wave line", "column": 12, "k": 0.5,
        "target_exit": "cross", "target_fraction": 0.8,
        "target_relation": "cross_fraction_gte",
        "target_text": "at least 0.80 of the short-wave power to the cross exit",
    },
    {
        "band": "long", "label": "Long-wave line", "column": 32, "k": 0.25,
        "target_exit": "through", "target_fraction": 0.9,
        "target_relation": "through_fraction_gte",
        "target_text": "at least 0.90 of the long-wave power kept at the through exit",
    },
)
D_MIN, D_MAX = 0.35, 1.0
THETA_MIN, THETA_MAX = 0.0, 45.0
EPS = 1e-9
GRID_POINTS = 40001


def green_code(frame, x, y):
    """Return the stored green power code, or None when the cell has no reading."""
    if not (0 <= x < frame.shape[1] and 0 <= y < frame.shape[0]):
        return None
    if not bool(frame.valid[y, x]):
        return None
    return int(frame.rgb[y, x, 1])


def code_interval(code):
    """Half-cell range of the calibrated power that rounds to this integer code."""
    low = max(0.0, float(code) - 0.5)
    return low, float(code) + 0.5


def s_factor(theta_deg):
    return float(np.sin(2.0 * np.radians(theta_deg)) ** 2)


def amplitude(k, d):
    return float(np.sin(np.pi * k * d) ** 2)


def cross_fraction(k, d, theta_deg):
    return s_factor(theta_deg) * amplitude(k, d)


def theta_for_s(s_value):
    """Inverse of S(theta) on theta in [0, 45] degrees; S lives in [0, 1]."""
    s_value = min(1.0, max(0.0, float(s_value)))
    return float(np.degrees(0.5 * np.arcsin(np.sqrt(s_value))))


def interval_intersects(left, right):
    """Whether two half-open [low, high) intervals share any point."""
    return left[0] < right[1] - EPS and right[0] < left[1] - EPS


@dataclass
class BandConstraint:
    band: str
    k: float
    f_low: float           # required cross/monitor fraction, lower bound (closed)
    f_high: float          # upper bound (open; np.inf when unrestricted)

    def theta_span(self, d):
        factor = amplitude(self.k, d)
        low_s = self.f_low / factor
        if low_s > 1.0 + EPS:
            return None
        high_s = min(1.0, self.f_high / factor)
        if high_s < low_s - EPS:
            return None
        return theta_for_s(low_s), theta_for_s(high_s)


@dataclass
class WedgeRegion:
    feasible: bool
    grid_points: int = 0
    d_min: float = None
    d_max: float = None
    theta_min: float = None
    theta_max: float = None
    segments: list = field(default_factory=list)
    fraction_min: dict = field(default_factory=dict)
    fraction_max: dict = field(default_factory=dict)
    samples: list = field(default_factory=list)

    def payload(self):
        def shown(value):
            return rounded(value, 6) if value is not None else None
        return {
            "feasible": self.feasible,
            "compatible_grid_settings": self.grid_points,
            "thickness_range": [shown(self.d_min), shown(self.d_max)],
            "axis_angle_range_deg": [shown(self.theta_min), shown(self.theta_max)],
            "feasible_thickness_segments": [
                [rounded(lo, 6), rounded(hi, 6)] for lo, hi in self.segments
            ],
            "cross_fraction_minimum": {key: shown(value) for key, value in self.fraction_min.items()},
            "cross_fraction_supremum": {key: shown(value) for key, value in self.fraction_max.items()},
            "sample_settings": self.samples,
        }


def solve_region(constraints):
    """Find every (d, theta) in the workcard box satisfying all band constraints.

    A fine one-dimensional thickness scan is used; at each thickness the required
    S(theta) interval of every band is intersected analytically, so the full
    compatible installation set is characterised rather than a single guess.
    """
    names = [item.band for item in constraints]
    grid = np.linspace(D_MIN, D_MAX, GRID_POINTS)
    feasible_d = []
    spans = {}
    for d in grid:
        per_band = {}
        low_theta, high_theta = THETA_MIN, THETA_MAX
        for constraint in constraints:
            span = constraint.theta_span(float(d))
            if span is None:
                per_band = None
                break
            per_band[constraint.band] = span
            low_theta = max(low_theta, span[0])
            high_theta = min(high_theta, span[1])
        if per_band is None or low_theta > high_theta + EPS:
            continue
        feasible_d.append(float(d))
        spans[float(d)] = (low_theta, high_theta, per_band)
    if not feasible_d:
        return WedgeRegion(False)
    d_min, d_max = feasible_d[0], feasible_d[-1]
    theta_min = min(spans[d][0] for d in feasible_d)
    theta_max = max(spans[d][1] for d in feasible_d)
    fraction_min = {name: np.inf for name in names}
    fraction_max = {name: -np.inf for name in names}
    for d in feasible_d:
        low_theta, high_theta, _ = spans[d]
        for constraint in constraints:
            smallest = cross_fraction(constraint.k, d, low_theta)
            largest = cross_fraction(constraint.k, d, high_theta)
            fraction_min[constraint.band] = min(fraction_min[constraint.band], smallest)
            fraction_max[constraint.band] = max(fraction_max[constraint.band], largest)
    segments = []
    run_start = feasible_d[0]
    previous = feasible_d[0]
    step = grid[1] - grid[0]
    for d in feasible_d[1:]:
        if d - previous > step * 1.5:
            segments.append((run_start, previous))
            run_start = d
        previous = d
    segments.append((run_start, feasible_d[-1]))
    sample_ds = [d_min, 0.5 * (d_min + d_max), d_max]
    sample_keys = [min(spans, key=lambda key: abs(key - target))
                   for target in dict.fromkeys(round(value, 10) for value in sample_ds)]
    samples = []
    for d in dict.fromkeys(sample_keys):
        low_theta, high_theta, _ = spans[d]
        point = {"thickness": rounded(d, 6),
                 "axis_angle_low_deg": rounded(low_theta, 6),
                 "axis_angle_high_deg": rounded(high_theta, 6)}
        for constraint in constraints:
            point[constraint.band + "_cross_fraction_low"] = rounded(
                cross_fraction(constraint.k, d, low_theta), 6)
            point[constraint.band + "_cross_fraction_high"] = rounded(
                cross_fraction(constraint.k, d, high_theta), 6)
        samples.append(point)
    return WedgeRegion(
        True, len(feasible_d), d_min, d_max, theta_min, theta_max, segments,
        fraction_min, fraction_max, samples,
    )


def setting_fractions(d, theta):
    return {item["band"]: cross_fraction(item["k"], d, theta) for item in BANDS}


def point_in_region(d, theta, constraints):
    for constraint in constraints:
        fraction = cross_fraction(constraint.k, d, theta)
        if fraction < constraint.f_low - EPS or fraction >= constraint.f_high - EPS:
            return False
    return True


def read_card(frame):
    cells = []
    missing = []
    for band in BANDS:
        entry = {"band": band["band"], "column": band["column"], "k": band["k"]}
        for role, row in (("monitor", MONITOR_ROW), ("through", THROUGH_ROW), ("cross", CROSS_ROW)):
            code = green_code(frame, band["column"], row)
            entry[role + "_row"] = row
            entry[role + "_code"] = code
            if code is None:
                missing.append({"band": band["band"], "reading": role,
                                "column": band["column"], "row": row})
        cells.append(entry)
    return cells, missing


def _order_block(d, theta, source_name):
    return {
        "thickness": rounded(d, 6),
        "axis_angle_deg": rounded(theta, 6),
        "thickness_range": [D_MIN, D_MAX],
        "axis_angle_range_deg": [THETA_MIN, THETA_MAX],
        "monitor_row": MONITOR_ROW,
        "through_row": THROUGH_ROW,
        "cross_row": CROSS_ROW,
        "bands": [
            {"band": item["band"], "column": item["column"], "k": item["k"],
             "target_exit": item["target_exit"], "target_fraction": item["target_fraction"],
             "target_relation": item["target_relation"],
             "signed": item["band"] == "short"}
            for item in BANDS
        ],
        "source_capture": source_name,
    }


def wedge_order(frame, params):
    """Open an installer order from the original, wedge-free teaching card."""
    cells, missing = read_card(frame)
    if missing:
        raise InputError(
            "The original card has no native reading at: "
            + ", ".join(f"{item['band']} {item['reading']} (col {item['column']}, row {item['row']})"
                        for item in missing)
            + "."
        )
    conflicts = []
    for entry in cells:
        monitor, through, cross = entry["monitor_code"], entry["through_code"], entry["cross_code"]
        consistent = monitor > 0 and through == monitor and cross == 0
        entry["no_wedge_consistent"] = bool(consistent)
        if not consistent:
            conflicts.append(entry["band"])
    if conflicts:
        raise InputError(
            "The original card must show both lines passing the through exit with a dark cross exit; "
            "conflicting bands: " + ", ".join(conflicts) + "."
        )

    short, long = BANDS
    short_constraint = BandConstraint("short", short["k"], short["target_fraction"], np.inf)
    long_constraint = BandConstraint("long", long["k"], 0.0, 1.0 - long["target_fraction"])
    joint = solve_region([short_constraint, long_constraint])
    short_region = solve_region([short_constraint])
    long_region = solve_region([long_constraint])

    # Short-wave plan: maximum thickness makes A_s = 1, so S = 0.8 exactly reaches
    # the 0.80 cross requirement with the smallest axis angle that still signs it.
    short_d = D_MAX
    short_theta = theta_for_s(short["target_fraction"])
    # Long-wave plan: zero axis angle leaves every line at the through exit;
    # the smallest allowed thickness is the simplest actual install.
    long_d, long_theta = D_MIN, THETA_MIN
    short_fractions = setting_fractions(short_d, short_theta)
    long_fractions = setting_fractions(long_d, long_theta)

    adopted_d, adopted_theta = short_d, short_theta
    plans = [
        {"plan": "short-cross", "feasible": short_region.feasible,
         "region": short_region.payload(),
         "setting": {"thickness": rounded(short_d, 6), "axis_angle_deg": rounded(short_theta, 6),
                     "short_cross_fraction": rounded(short_fractions["short"], 6),
                     "long_cross_fraction": rounded(short_fractions["long"], 6),
                     "long_through_fraction": rounded(1.0 - short_fractions["long"], 6)}},
        {"plan": "long-through", "feasible": long_region.feasible,
         "region": long_region.payload(),
         "setting": {"thickness": rounded(long_d, 6), "axis_angle_deg": rounded(long_theta, 6),
                     "short_cross_fraction": rounded(long_fractions["short"], 6),
                     "long_cross_fraction": rounded(long_fractions["long"], 6),
                     "long_through_fraction": rounded(1.0 - long_fractions["long"], 6)}},
    ]
    promises = [
        {"band": "short", "exit": "cross", "relation": ">=",
         "fraction_target": short["target_fraction"], "signed": True,
         "honored_at_adopted": short_fractions["short"] + EPS >= short["target_fraction"],
         "note": short["target_text"]},
        {"band": "long", "exit": "through", "relation": ">=",
         "fraction_target": long["target_fraction"], "signed": False,
         "honored_at_adopted": (1.0 - short_fractions["long"]) + EPS >= long["target_fraction"],
         "note": "Given up: the adopted setting sends "
                 f"{rounded(short_fractions['long'], 4):.4f} of the long-wave power to the cross exit."},
    ]
    report = {
        "title": "Quartz wedge fitting order",
        "statistics": {
            "cells_with_native_readings": 6,
            "joint_promises_feasible": joint.feasible,
            "signed_promises": 1,
            "adopted_thickness": rounded(adopted_d, 6),
            "adopted_axis_angle_deg": rounded(adopted_theta, 6),
        },
        "card_readings": cells,
        "workcard": {
            "thickness_range": [D_MIN, D_MAX],
            "axis_angle_range_deg": [THETA_MIN, THETA_MAX],
            "rounding": "nearest integer code, half a cell rounds up",
            "bands": [
                {"band": item["band"], "column": item["column"], "k": item["k"],
                 "target_exit": item["target_exit"], "target_fraction": item["target_fraction"],
                 "target_text": item["target_text"]}
                for item in BANDS
            ],
        },
        "joint_evaluation": {
            "feasible": joint.feasible,
            "reason": "sin^2(pi k_s d) is at least twice sin^2(pi k_l d) over the allowed thickness, "
                      "so reaching 0.80 short-wave cross power never leaves 0.90 long-wave power at the "
                      "through exit with one shared thickness and axis angle."
                      if not joint.feasible else "Both promises share a common installation region.",
        },
        "plans": plans,
        "adopted": {
            "plan": "short-cross",
            "thickness": rounded(adopted_d, 6),
            "axis_angle_deg": rounded(adopted_theta, 6),
            "rationale": "Only one promise can be signed with a single wedge. The short-wave cross-exit "
                         "measurement is signed at its minimum acceptable delivery; the long-wave "
                         "calibration line is given up and listed on the order.",
        },
        "promises": promises,
        "order": _order_block(adopted_d, adopted_theta, frame.metadata.name),
        "guidance": {"position": [short["column"], MONITOR_ROW], "grid": list(frame.shape)},
        "decision": {
            "usable": True,
            "status": "order_signed",
            "reason": "One real, in-range wedge setting is signed for installation; the surrendered "
                      "long-wave calibration promise is documented on the order.",
        },
        "legend": "Green-channel power codes on the original wedge-free card, with the single wedge "
                  "thickness and axis angle chosen over the continuous workcard ranges.",
    }
    arrays = _wedge_planes(frame, cells)
    return report, arrays


def _wedge_planes(frame, cells):
    main = np.where(frame.valid, frame.rgb[:, :, 1].astype(np.float32), np.nan)
    support = frame.valid.copy()
    selection = np.zeros(frame.shape, dtype=bool)
    for entry in cells:
        if entry["monitor_code"] is not None:
            selection[MONITOR_ROW, entry["column"]] = True
        if entry["through_code"] is not None:
            selection[THROUGH_ROW, entry["column"]] = True
        if entry["cross_code"] is not None:
            selection[CROSS_ROW, entry["column"]] = True
    return {"main": main, "support": support, "selection": selection}


def _validated_order(params):
    block = params.get("wedge_order")
    if not isinstance(block, dict) or not block:
        raise InputError("Choose the saved quartz wedge fitting order to recheck against the rephoto.")
    d = value_range(block.get("thickness"), "Adopted wedge thickness", D_MIN, D_MAX)
    theta = value_range(block.get("axis_angle_deg"), "Adopted wedge axis angle", THETA_MIN, THETA_MAX)
    bands = block.get("bands")
    if not isinstance(bands, list) or len(bands) != len(BANDS):
        bands = [
            {"band": item["band"], "column": item["column"], "k": item["k"],
             "target_exit": item["target_exit"], "target_fraction": item["target_fraction"],
             "target_relation": item["target_relation"], "signed": item["band"] == "short"}
            for item in BANDS
        ]
    by_name = {item["band"]: item for item in bands}
    if set(by_name) != {item["band"] for item in BANDS}:
        raise InputError("The saved wedge order must describe both the short and long spectral bands.")
    for card in BANDS:
        entry = by_name[card["band"]]
        try:
            entry_k = float(entry.get("k", card["k"]))
            entry_column = int(entry.get("column", card["column"]))
            target = float(entry.get("target_fraction", card["target_fraction"]))
        except (TypeError, ValueError):
            raise InputError(f"The saved wedge order carries non-numeric geometry for the {card['band']} band.") from None
        if entry_k != card["k"] or entry_column != card["column"]:
            raise InputError(f"The saved wedge order changes the fixed teaching-card position of the {card['band']} band.")
        relation = entry.get("target_relation", card["target_relation"])
        if relation not in {"cross_fraction_gte", "through_fraction_gte"}:
            raise InputError("The saved wedge order carries an unsupported promise relation.")
        if not 0.0 <= target <= 1.0:
            raise InputError("The saved wedge order carries a target fraction outside 0 to 1.")
    return d, theta, bands, block.get("source_capture")


def wedge_flux(original, reshot, params):
    """Recheck a same-grid rephoto against every installation the readings allow."""
    if original.shape != reshot.shape:
        raise InputError("Choose a rephoto on the same detector grid as the original order card.")
    adopted_d, adopted_theta, order_bands, order_source = _validated_order(params)
    original_cells, _ = read_card(original)
    reshot_cells, missing = read_card(reshot)

    band_lookup = {item["band"]: item for item in order_bands}
    constraints = []
    conflict_bands = []
    conflict_reasons = []
    band_reports = []
    for entry in reshot_cells:
        name = entry["band"]
        k = float(band_lookup[name]["k"])
        report_entry = {"band": name, "k": k, "column": entry["column"],
                        "monitor_code": entry["monitor_code"],
                        "through_code": entry["through_code"],
                        "cross_code": entry["cross_code"]}
        if entry["monitor_code"] is None or entry["through_code"] is None or entry["cross_code"] is None:
            report_entry["conservation_ok"] = None
            report_entry["cross_fraction_interval"] = None
            band_reports.append(report_entry)
            continue
        m_interval = code_interval(entry["monitor_code"])
        t_interval = code_interval(entry["through_code"])
        c_interval = code_interval(entry["cross_code"])
        sum_interval = (t_interval[0] + c_interval[0], t_interval[1] + c_interval[1])
        conservation = interval_intersects(m_interval, sum_interval)
        report_entry["monitor_power_interval"] = [rounded(m_interval[0], 6), rounded(m_interval[1], 6)]
        report_entry["exit_sum_interval"] = [rounded(sum_interval[0], 6), rounded(sum_interval[1], 6)]
        report_entry["conservation_ok"] = bool(conservation)
        if not conservation or entry["monitor_code"] <= 0:
            conflict_bands.append(name)
            conflict_reasons.append({
                "band": name,
                "reason": "Through and cross power cannot sum to the pre-wedge monitor power within "
                          "the half-cell code ranges."
                          if conservation else "The monitor has no measurable positive pre-wedge power.",
            })
            band_reports.append(report_entry)
            continue
        f_low = c_interval[0] / m_interval[1]
        f_high = c_interval[1] / m_interval[0]
        report_entry["cross_fraction_interval"] = [rounded(f_low, 6), rounded(f_high, 6)]
        constraints.append(BandConstraint(name, k, f_low, f_high))
        band_reports.append(report_entry)

    region = solve_region(constraints) if constraints and not conflict_bands else WedgeRegion(False)
    if constraints and not conflict_bands and not region.feasible:
        conflict_bands = [item.band for item in constraints]
        conflict_reasons.append({
            "band": "all",
            "reason": "No thickness and axis angle inside the workcard ranges reproduces the observed "
                      "cross-exit fractions of both bands with one wedge.",
        })

    promise_checks = []
    for item in BANDS:
        order_band = band_lookup[item["band"]]
        relation = order_band.get("target_relation", item["target_relation"])
        target = float(order_band.get("target_fraction", item["target_fraction"]))
        signed = bool(order_band.get("signed", item["band"] == "short"))
        check = {"band": item["band"], "target_exit": item["target_exit"],
                 "relation": relation, "fraction_target": target, "signed": signed}
        observed_band = region.feasible and item["band"] in region.fraction_min
        if observed_band:
            if relation == "cross_fraction_gte":
                observed_min = region.fraction_min[item["band"]]
                observed_max = region.fraction_max[item["band"]]
                check["cross_fraction_minimum"] = rounded(observed_min, 6)
                check["cross_fraction_supremum"] = rounded(observed_max, 6)
                held = observed_min + EPS >= target
                some = observed_max + EPS >= target
            else:
                through_min = 1.0 - region.fraction_max[item["band"]]
                through_max = 1.0 - region.fraction_min[item["band"]]
                check["through_fraction_minimum"] = rounded(through_min, 6)
                check["through_fraction_supremum"] = rounded(through_max, 6)
                held = through_min + EPS >= target
                some = through_max + EPS >= target
            check["held_by_every_compatible_install"] = bool(held)
            check["available_from_some_compatible_install"] = bool(some)
        else:
            check["held_by_every_compatible_install"] = False
            check["available_from_some_compatible_install"] = False
        promise_checks.append(check)

    adopted_fractions = setting_fractions(adopted_d, adopted_theta)
    adopted_constraints = constraints if region.feasible else []
    adopted_compatible = point_in_region(adopted_d, adopted_theta, adopted_constraints) if adopted_constraints else False
    adopted = {
        "thickness": rounded(adopted_d, 6),
        "axis_angle_deg": rounded(adopted_theta, 6),
        "compatible_with_reshot_readings": bool(adopted_compatible),
        "cross_fractions": {key: rounded(value, 6) for key, value in adopted_fractions.items()},
        "through_fractions": {key: rounded(1.0 - value, 6) for key, value in adopted_fractions.items()},
    }

    if missing:
        status = "evidence_incomplete"
        usable = False
        reason = ("Required cells without a native reading: "
                  + ", ".join(f"{item['band']} {item['reading']}" for item in missing)
                  + ". Re-photo the full same-grid card before verifying.")
    elif conflict_bands:
        status = "install_conflict"
        usable = False
        reason = ("No compatible wedge installation exists; conflict bands: "
                  + ", ".join(conflict_bands) + ". Return the order for correction.")
    elif all(check["held_by_every_compatible_install"] for check in promise_checks if check["signed"]):
        status = "ready_to_verify"
        usable = True
        reason = "All required cells have native readings and every compatible wedge installation honours every signed promise."
    else:
        status = "evidence_pending"
        usable = False
        reason = ("Compatible installations exist, but some signed promises are not honoured by every "
                  "compatible setting. Keep the finding open for supplementary evidence.")

    report = {
        "title": "Wedge flux recheck",
        "statistics": {
            "required_cells": 6,
            "cells_with_native_readings": 6 - len(missing),
            "compatible_grid_settings": region.grid_points,
            "status": status,
        },
        "original_card_readings": original_cells,
        "reshot_card_readings": band_reports,
        "missing_cells": missing,
        "conflict_bands": conflict_bands,
        "conflict_reasons": conflict_reasons,
        "installs": region.payload(),
        "promise_checks": promise_checks,
        "adopted_setting": adopted,
        "saved_order_source": order_source,
        "decision": {"usable": usable, "status": status, "reason": reason},
        "legend": "Each stored code is checked on its own half-cell range; monitor brightness is taken "
                  "from this rephoto only, and one shared thickness and axis angle must fit both bands.",
    }
    arrays = _wedge_planes(reshot, reshot_cells)
    return report, arrays
