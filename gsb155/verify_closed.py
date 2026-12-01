#!/usr/bin/env python3
"""Re-verify the GSB-155/20 Line doublet work order against actual return
plates and the two independent closed-shutter witness reads.

This script NEVER mutates work_order.json (the original order and stage-1
conclusion are preserved). It writes a new report under
gsb155/verification_reports/ each run.

Inputs (JSON) example:
{
  "closed": {
    "P_A": {"g1": 132, "g2": 96},
    "P_B": {"g1": 128, "g2": 92}
  },
  "calibration": {"codes_per_grid": {"P_A": 20.0, "P_B": 20.0},
                  "source": "标定照 2026-... read by ..."},
  "actual_sequence": ["A_lo","A_hi","B_pre","B_post"],
  "actual_captures": {"A_lo": "<capture id>", ...},
  "evidence_note": "..."
}

Raw green codes may also be supplied by pointing --closed-image at two PNGs;
the centre green channel at the station coordinates from work_order.json is
read directly (the actual original read).
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from workorder_solver import EXPOSURES, CAP, evaluate, closed_shutter_inversion  # noqa: E402

GSB = Path(__file__).resolve().parent
ORDER_PATH = GSB / "work_order.json"
REPORT_DIR = GSB / "verification_reports"

STATION_TO_CELL = {"P_A": "A", "P_B": "B"}
REQUIRED_BY_GROUP = {"A": ["A_lo", "A_hi"], "B": ["B_pre", "B_post"]}


def read_green_from_image(path: Path, x: int, y: int) -> int:
    from PIL import Image
    with Image.open(path) as im:
        rgb = im.convert("RGB")
        if x >= rgb.width or y >= rgb.height:
            raise SystemExit(f"Coordinate ({x},{y}) outside {path} ({rgb.width}x{rgb.height})")
        return int(rgb.getpixel((x, y))[1])


def load_readings(args):
    if args.readings:
        data = json.loads(Path(args.readings).read_text(encoding="utf-8"))
    else:
        data = {}
    closed = data.get("closed", {})
    # Alternative schema: {"g1": {"P_A": g,...}, "g2": {...}}
    if not closed and "g1" in data and "g2" in data:
        closed = {p: {"g1": data["g1"][p], "g2": data["g2"][p]} for p in data["g1"]}
    if args.closed_image_1 and args.closed_image_2:
        order = json.loads(ORDER_PATH.read_text(encoding="utf-8"))
        for p, st in order["stations"].items():
            x, y = st["xy"]
            g1 = read_green_from_image(Path(args.closed_image_1), x, y)
            g2 = read_green_from_image(Path(args.closed_image_2), x, y)
            closed[p] = {"g1": g1, "g2": g2,
                         "source_images": [str(args.closed_image_1), str(args.closed_image_2)]}
    return data, closed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--readings", help="JSON with closed readings / calibration / actual sequence")
    ap.add_argument("--closed-image-1")
    ap.add_argument("--closed-image-2")
    ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true", help="pipeline self-test with synthetic data")
    args = ap.parse_args()

    order = json.loads(ORDER_PATH.read_text(encoding="utf-8"))
    if args.selftest:
        data = {
            "closed": {"P_A": {"g1": 120, "g2": 80}, "P_B": {"g1": 120, "g2": 80}},
            "calibration": {"codes_per_grid": {"P_A": 20.0, "P_B": 20.0},
                            "source": "SELFTEST synthetic mapping 20 codes/grid"},
            "actual_sequence": order["chosen_sequence"]["sequence"],
            "evidence_note": "SELFTEST ONLY - not real evidence",
        }
        closed = data["closed"]
    else:
        data, closed = load_readings(args)

    report = {"generated_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
             "order_card_id": order["card_id"], "order_anchor_finding": order["workbench"]["anchor_doublet_finding_id"],
             "mode": "selftest-synthetic" if args.selftest else "evidence-check",
             "stations": {}, "gate": {}}

    # 1) Closed-shutter inversion per station
    r_start_grid = {"A": None, "B": None}
    all_closed_feasible = True
    calibration = data.get("calibration") or {}
    cpg = calibration.get("codes_per_grid", {}) if calibration else {}
    for station in ("P_A", "P_B"):
        cell = STATION_TO_CELL[station]
        st_info = order["stations"][station]
        entry = {"coordinate": st_info["xy"], "provided": station in closed}
        if station not in closed:
            entry["status"] = "MISSING_READINGS_PENDING"
            entry["note"] = f"缺{station}闭光读数：标出原位 {st_info['xy']} 待补"
            all_closed_feasible = False
            report["stations"][station] = entry
            continue
        readings = closed[station]
        inv = closed_shutter_inversion(readings["g1"], readings["g2"])
        entry.update({"raw": readings, "inversion_code_units": inv})
        if not inv["feasible_nonnegative_floor_and_halving"]:
            entry["status"] = "MISMATCH_不符"
            entry["verdict"] = "两张闭光读拼不成同一个非负黑底与半衰过程"
            all_closed_feasible = False
        else:
            entry["status"] = "OK"
            if station in cpg and cpg[station]:
                slope = float(cpg[station])  # raw green-code increments per 格
                r0 = inv["q_official_beat1_codes"] / slope
                r_start_grid[cell] = r0
                entry["r_official_beat1_grid"] = r0
                entry["calibration_source"] = calibration.get("source", "")
            else:
                entry["r_official_beat1_grid"] = None
                entry["note"] = "标定照格↔绿码换算缺失：实起点残荷只能以原绿码当量表示，格限核验阻塞"
        report["stations"][station] = entry

    grid_ready = all(v is not None for v in r_start_grid.values())

    # 2) Actual sequence / completeness
    actual_seq = data.get("actual_sequence") or order["chosen_sequence"]["sequence"]
    report["actual_sequence"] = actual_seq
    seq_ok_order = True
    try:
        ev = evaluate(actual_seq, r_start={"A": r_start_grid["A"] or 0.0,
                                           "B": r_start_grid["B"] or 0.0})
    except Exception as exc:  # noqa: BLE001
        report["gate"]["error"] = f"sequence evaluation failed: {exc}"
        ev = None
    if ev is not None:
        report["trajectory"] = [{
            "beat": r["beat"], "shot": r["shot"], "group": r["group"],
            "checked_cell": r["cell_checked"],
            "R_checked_grid": (float(r["R_checked"]) if grid_ready else None),
            "R_A_codebasis": None, "R_B_codebasis": None,
            "passes_grid_cap": (r["R_checked"] <= CAP) if grid_ready else None,
        } for r in ev["rows"]]
        completeness = {}
        for group, shots in REQUIRED_BY_GROUP.items():
            present = [s for s in shots if s in actual_seq]
            completeness[group] = {"required": shots, "present_in_actual": present,
                                   "complete": len(present) == 2,
                                   "precedence_ok": (actual_seq.index(shots[0]) < actual_seq.index(shots[1])
                                                     if all(s in actual_seq for s in shots) else False)}
        report["completeness"] = completeness

        # 3) Gate decision against the ORIGINAL order's promised group(s)
        promised = order["chosen_sequence"]["decision"]
        gate = {"closed_pair_consistent": all_closed_feasible,
                "calibration_grid_mapping_present": grid_ready,
                "actual_string_length_beats": len(actual_seq),
                "within_max_8": len(actual_seq) <= 8}
        verifiable = []
        for group in ("A", "B"):
            v = ev["A"] if group == "A" else ev["B"]
            comp = completeness[group]
            checks_pass = v["all_within_cap"] if grid_ready else None
            gate[f"group_{group}"] = {
                "complete_pair": comp["complete"] and comp["precedence_ok"],
                "all_checks_within_4.5_grid": checks_pass,
                "checked_R_grid": v["checked"],
                "may_verify_release": bool(comp["complete"] and comp["precedence_ok"]
                                           and all_closed_feasible and grid_ready and checks_pass),
            }
            if gate[f"group_{group}"]["may_verify_release"]:
                verifiable.append(group)
        gate["groups_that_may_be_verified_and_released"] = verifiable
        gate["anchor_verify_allowed"] = bool(verifiable) and not args.selftest or (args.selftest and bool(verifiable))
        if args.selftest:
            gate["anchor_verify_allowed"] = bool(verifiable)
        if not all_closed_feasible:
            gate["blocker"] = "闭光读数缺失或拼合不符：标出原位待补/报不符，禁止 Verify"
        elif not grid_ready:
            gate["blocker"] = "缺标定照格↔原绿码换算：无法把实起点残荷核到4.5格"
        elif not verifiable:
            gate["blocker"] = "实际整组足拍或实起点核限不满足：仅可对通过组 Verify，未过组记 retake/note"
        else:
            gate["blocker"] = None
        report["gate"] = gate

    REPORT_DIR.mkdir(exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = Path(args.out) if args.out else REPORT_DIR / f"verify_{'selftest_' if args.selftest else ''}{stamp}.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    print(json.dumps(report["gate"], ensure_ascii=False, indent=2))
    print("report written:", out)
    if args.selftest:
        print("SELFTEST complete (synthetic; no real evidence).")


if __name__ == "__main__":
    main()
