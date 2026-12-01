#!/usr/bin/env python3
"""End-to-end checks for the PB-4 slit-carriage work order and retake tools.

Runs entirely against a temporary evidence store and synthetic frames; it does
not touch PRISMBENCH_DATA.  Exits non-zero on the first failed expectation.
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from prismbench.demo import TRAINING_LABEL, TRAINING_SOURCE, survey_frames
from prismbench.frame import Frame
from prismbench.operations import TOOLS, compute
from prismbench.store import WorkspaceStore
from prismbench.values import InputError
from prismbench import slit
from prismbench.web import create_app


PLAN_PARAMS = {
    "columns": [52, 130, 220, 257, 326, 391],
    "first_row": 110, "last_row": 170,
    "centre_first": 132, "centre_last": 152,
    "slit_half_height_px": 7, "maximum_window_rows": 15,
    "maximum_step_px": 9, "required_fraction": 0.62,
    "background_level": 0.08,
}


def check(condition, label):
    if not condition:
        raise AssertionError(label)
    print("ok -", label)


def main():
    with tempfile.TemporaryDirectory() as root:
        store = WorkspaceStore(root)
        workspace = store.create_demo(TRAINING_SOURCE, TRAINING_LABEL, "demo", survey_frames())
        captures = store.list_captures(workspace["id"])
        lamp, repeat = captures[0], captures[1]

        check({"slit-plan", "slit-retake"} <= set(TOOLS), "operations are registered")

        handles, options, report, arrays = compute(
            store, workspace["id"], "slit-plan", [lamp.id],
            {**PLAN_PARAMS, "route_preference": "light"},
        )
        stats = report["statistics"]
        check(stats["walkable"] and stats["stations"] == 6, "six-station work order is walkable")
        check(stats["complete_native_profiles"] == 6, "every profile is natively complete")
        check(stats["pareto_routes"] > 1, "the plan exposes a light/motion Pareto frontier")
        check(not stats["objectives_coincide"], "synthetic exercise keeps the two objectives distinct")
        check(arrays["main"].shape == (lamp.height, lamp.width),
              "result planes share the detector grid")
        light_route, motion_route = report["route_choices"]
        check(light_route["total_window_flux"] >= motion_route["total_window_flux"],
              "the most-light route collects at least as much flux")
        check(motion_route["total_movement_px"] <= light_route["total_movement_px"],
              "the least-motion route moves no more rows")
        check(report["adopted_route"]["centres"] == light_route["centres"],
              "light preference adopts the maximum-light route")
        saved = store.create_result(workspace["id"], "slit-plan", handles, options, report, arrays)

        _, _, motion_report, _ = compute(
            store, workspace["id"], "slit-plan", [lamp.id],
            {**PLAN_PARAMS, "route_preference": "motion"},
        )
        check(motion_report["adopted_route"]["centres"] == motion_route["centres"],
              "motion preference adopts the minimum-motion route")

        retake, retake_arrays = slit.slit_retake(
            store.load_frame(repeat),
            {"work_order": saved.public()["report"], "gap_rectangles": []},
        )
        check(retake["decision"]["usable"], "the repeat frame passes the same-grid retake")
        check(retake["statistics"]["stations_measured"] == 6, "all six windows are remeasured")

        gap_window = saved.report["adopted_route"]["stations"][3]
        gapped, _ = slit.slit_retake(
            store.load_frame(repeat),
            {"work_order": saved.public()["report"], "gap_rectangles": [{
                "left": gap_window["column"], "right": gap_window["column"],
                "top": gap_window["upper_original_row"],
                "bottom": gap_window["lower_original_row"],
            }]},
        )
        check(not gapped["decision"]["usable"], "a missing window blocks verification")
        check(gapped["missing_original_windows"][0]["column"] == gap_window["column"],
              "the missing window is reported by original column and rows")
        check("gaps" in retake_arrays, "retake planes include a gap overlay")

        small = Frame(
            store.load_frame(repeat).rgb[:200, :400].copy(),
            store.load_frame(repeat).valid[:200, :400].copy(),
            store.load_frame(repeat).metadata,
        )
        small_handle = store.add_capture(workspace["id"], small)
        client = create_app(root).test_client()
        response = client.post(
            f"/api/results/{saved.id}/slit-retake", json={"capture": small_handle.id}
        )
        check(response.status_code == 400, "the HTTP retake rejects a different detector grid")

        bad = dict(PLAN_PARAMS, columns=[52, 52])
        try:
            compute(store, workspace["id"], "slit-plan", [lamp.id], bad)
            raise AssertionError("duplicate station columns were accepted")
        except InputError:
            print("ok - duplicate station columns are rejected")

        _, _, blocked, _ = compute(
            store, workspace["id"], "slit-plan", [repeat.id],
            {**PLAN_PARAMS, "columns": [52, 340], "first_row": 180, "last_row": 200,
             "centre_first": 187, "centre_last": 193},
        )
        check(not blocked["statistics"]["walkable"], "incomplete native profiles block the work order")
        check(blocked["blocked_stations"][1]["column"] == 340, "the blocked station column is named")

        saved_retake, _ = slit.slit_retake(
            store.load_frame(repeat),
            {"work_order": saved.public()["report"], "gap_rectangles": []},
        )
        saved_retake["unit"] = "relative flux"
        saved_retake["default_layer"] = "selection"
        saved_retake["captures"] = [{
            "id": repeat.id, "name": repeat.measurement.name,
            "capture_time": repeat.measurement.captured_at,
        }]
        retake_result = store.create_result(
            workspace["id"], "slit-retake", [repeat],
            {"work_order": saved.public()["report"], "gap_rectangles": []},
            saved_retake, retake_arrays,
        )
        review = client.post(
            f"/api/results/{retake_result.id}/review",
            json={"status": "verified", "revision": 0, "reviewer": "QA", "note": "pass"},
        )
        check(review.status_code == 201, "a fully measured passing retake can be verified")

    print("\nAll slit-carriage checks passed.")


if __name__ == "__main__":
    main()
