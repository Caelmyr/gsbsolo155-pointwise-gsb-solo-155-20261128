#!/usr/bin/env python3
"""Line doublet ledger — exposure-string work-order solver (GSB solo 155/20).

Model (from the task brief, units = 标定格):
* Beats are equally spaced and consecutive; no clearing or waiting beats.
* Planning starts from a clean bench: R_A(1)=R_B(1)=0 at the first official beat.
* At the start of beat k the residual already present at a cell is counted into
  that beat's weak-spectrum reading.
* Transition k -> k+1: the existing residual halves; THEN the calibration charge
  newly left by beat k (visible only at beat k+1) is added.
      R_p(k+1) = R_p(k)/2 + D_p(k)
* Deposit rule: an 甲 (A) exposure leaves +4 at the 乙 weak cell P_B and 0 at
  the 甲 weak cell P_A; a 乙 (B) exposure leaves +4 at P_A and 0 at P_B.
* Batch weak-position cap: 4.5 格 at every weak cell for every checked beat
  (inclusive upper limit).
* Release of a group requires BOTH of its two required exposures to pass at
  their corresponding weak cell under the ACTUAL start residuals.
"""
from __future__ import annotations

import json
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

DEPOSIT = F(4)
CAP = F(9, 2)  # 4.5
MAX_BEATS = 8

# The four mandatory exposures. Ordering constraints:
#   A_lo (甲线 低档衰减片) before A_hi (甲线 高档)
#   B_pre (乙线 灯前谱)      before B_post (乙线 灯后谱)
EXPOSURES = {
    "A_lo":   {"group": "A", "label_zh": "甲·低档衰减片谱", "chain": "A", "rank": 1,
               "release": "甲线透过率比较"},
    "A_hi":   {"group": "A", "label_zh": "甲·高档衰减片谱", "chain": "A", "rank": 2,
               "release": "甲线透过率比较"},
    "B_pre":  {"group": "B", "label_zh": "乙·灯前谱",       "chain": "B", "rank": 1,
               "release": "乙线稳定性记录"},
    "B_post": {"group": "B", "label_zh": "乙·灯后谱",      "chain": "B", "rank": 2,
               "release": "乙线稳定性记录"},
}
CHAIN_ORDER = [("A_lo", "A_hi"), ("B_pre", "B_post")]


def valid_sequences():
    """All permutations of the four shots respecting both precedence chains."""
    out = []
    for perm in permutations(EXPOSURES):
        pos = {e: i for i, e in enumerate(perm)}
        if pos["A_lo"] < pos["A_hi"] and pos["B_pre"] < pos["B_post"]:
            out.append(list(perm))
    return out


def trajectory(seq, r_start=None):
    """Return per-beat residual tables (exact Fractions).

    r_start: optional dict {"A": Fraction, "B": Fraction} = actual residual at
    the start of official beat 1 at each cell (格), e.g. from closed-shutter
    inversion. Defaults to clean bench (0,0) for work-order planning.
    """
    rA = F(0) if r_start is None else F(r_start["A"])
    rB = F(0) if r_start is None else F(r_start["B"])
    rows = []
    for k, shot in enumerate(seq, start=1):
        g = EXPOSURES[shot]["group"]
        # residual at beat start, before this exposure's deposit
        check_cell = "A" if g == "A" else "B"
        r_check = rA if g == "A" else rB
        rows.append({
            "beat": k, "shot": shot, "group": g,
            "cell_checked": f"P_{check_cell}",
            "R_A_start": rA, "R_B_start": rB,
            "R_checked": r_check,
            "passes": r_check <= CAP,
        })
        # transition: halve existing, then add this beat's deposit (next beat)
        rA = rA / 2
        rB = rB / 2
        if g == "A":
            rB += DEPOSIT          # A calibration mark -> opposite (B) cell
        else:
            rA += DEPOSIT          # B calibration mark -> opposite (A) cell
    return rows


def contributions(seq, beat, cell):
    """Attribute R_cell at `beat` start to prior leaving exposures.

    Each prior opposite-group beat j deposited 4 at `cell`; by beat k its
    contribution is 4 * 2^{-(k-j-1)}. The initial start residual (if any) is
    handled separately by the caller.
    """
    k = beat
    parts = []
    for j, shot in enumerate(seq[: k - 1], start=1):
        g = EXPOSURES[shot]["group"]
        deposits_here = (cell == "B" and g == "A") or (cell == "A" and g == "B")
        if deposits_here:
            age = k - j  # beat distance from leaving beat j to checked beat k
            value = DEPOSIT * F(1, 2 ** (age - 1))
            parts.append({"source_beat": j, "source_shot": shot,
                           "left_grid": float(DEPOSIT),
                           "remaining_grid": float(value),
                           "decay_halvings": age - 1})
    return parts


def group_verdict(seq, group, rows):
    shots = [s for s in seq if EXPOSURES[s]["group"] == group]
    checks = [r for r in rows if EXPOSURES[r["shot"]]["group"] == group]
    all_pass = all(r["passes"] for r in checks)
    worst = max(checks, key=lambda r: r["R_checked"])
    return {
        "group": group,
        "shots": shots,
        "shots_complete": len(shots) == 2,
        "all_within_cap": all_pass,
        "checked": [{"beat": r["beat"], "shot": r["shot"],
                     "R_grid": float(r["R_checked"]),
                     "R_exact": str(r["R_checked"]),
                     "margin_grid": float(CAP - r["R_checked"]),
                     "passes": r["passes"]} for r in checks],
        "worst_beat": worst["beat"], "worst_shot": worst["shot"],
        "worst_R_grid": float(worst["R_checked"]),
    }


def evaluate(seq, r_start=None):
    rows = trajectory(seq, r_start)
    vA = group_verdict(seq, "A", rows)
    vB = group_verdict(seq, "B", rows)
    releasable = [v["group"] for v in (vA, vB) if v["all_within_cap"] and v["shots_complete"]]
    # failure attribution for failing checks
    failures = []
    for r in rows:
        if not r["passes"]:
            cell = "A" if r["cell_checked"] == "P_A" else "B"
            failures.append({
                "beat": r["beat"], "shot": r["shot"], "cell": r["cell_checked"],
                "R_grid": float(r["R_checked"]), "limit_grid": float(CAP),
                "excess_grid": float(r["R_checked"] - CAP),
                "sources": contributions(seq, r["beat"], cell),
            })
    return {"sequence": seq, "rows": rows, "A": vA, "B": vB,
            "releasable_groups": releasable, "failures": failures}


def closed_shutter_inversion(g1, g2):
    """Infer per-cell start-of-official-string residual from two consecutive
    closed-shutter raw green readings on the same original cell.

    Closed beat 1 reading g1 = d + q1; closed beat 2 reading g2 = d + q1/2
    (closed beats add no charge; the second read sees half the first residual;
    the per-cell black floor d is unchanged and non-negative).
    Then one more beat elapses before official beat 1, so the residual at the
    official first beat start is q0 = q1/4 = (g1-g2)/2 (code units).
    Returns dict with feasibility and the inverted quantities in raw codes.
    """
    g1, g2 = int(g1), int(g2)
    q1 = 2 * (g1 - g2)          # residual at closed-beat-1 start (code eq.)
    d = 2 * g2 - g1             # black floor
    q2 = g1 - g2                # residual at closed-beat-2 start
    q0_official = (g1 - g2) / 2  # residual at official beat-1 start
    feasible = (g1 >= g2) and (d >= 0) and (q1 >= 0)
    return {
        "g1_raw_green": g1, "g2_raw_green": g2,
        "black_floor_d_codes": d,
        "q_closed1_codes": q1,
        "q_closed2_codes": q2,
        "q_official_beat1_codes": q0_official,
        "feasible_nonnegative_floor_and_halving": feasible,
        "rule": "g2 <= g1 <= 2*g2 required; else report mismatch (不符)",
    }


def main():
    seqs = valid_sequences()
    print(f"Valid precedence-respecting sequences: {len(seqs)}")
    summary = []
    for seq in seqs:
        ev = evaluate(seq)
        tag = "".join(EXPOSURES[s]["group"] for s in seq)
        summary.append((tag, seq, ev))
        print("\n=== order", tag, "->", " ".join(seq), "===")
        for r in ev["rows"]:
            print(f"  beat{r['beat']} {r['shot']:7s} {r['group']} "
                  f"R_A={float(r['R_A_start']):5.2f} R_B={float(r['R_B_start']):5.2f} "
                  f"check {r['cell_checked']}={float(r['R_checked']):5.2f} "
                  f"{'PASS' if r['passes'] else 'FAIL'}")
        print(f"  A releasable={ev['A']['all_within_cap']} worst={ev['A']['worst_R_grid']:.2f} "
              f"B releasable={ev['B']['all_within_cap']} worst={ev['B']['worst_R_grid']:.2f} "
              f"-> releasable={ev['releasable_groups']}")
        for f in ev["failures"]:
            src = ", ".join(f"{s['source_shot']}@b{s['source_beat']}(rem {s['remaining_grid']:g})"
                            for s in f["sources"])
            print(f"  FAIL beat{f['beat']} {f['shot']} {f['cell']} R={f['R_grid']:g} "
                  f"over={f['excess_grid']:g} sources: {src}")

    # Choose the recommended order: save A with block-first A A B B gives the
    # saved group zero internal accumulation (max robustness to unknown actual
    # start residual). Report the mirror too.
    recommended = ["A_lo", "A_hi", "B_pre", "B_post"]
    ev = evaluate(recommended)
    out = Path("/workspace/gsb155/order_evaluation.json")
    payload = {
        "constants": {"deposit_grid": 4, "cap_grid": 4.5, "max_beats": MAX_BEATS,
                      "decay": "halve per beat then add next-beat deposit",
                      "clean_planning_start": True},
        "all_orders": [
            {"tag": "".join(EXPOSURES[s]["group"] for s in seq),
             "sequence": seq,
             "releasable_groups": evaluate(seq)["releasable_groups"],
             "A_worst": evaluate(seq)["A"]["worst_R_grid"],
             "B_worst": evaluate(seq)["B"]["worst_R_grid"]}
            for seq in seqs
        ],
        "recommended": evaluate(recommended),
    }
    out.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
    print("\nWrote", out)

    # Demo closed inversion sanity examples (NOT real readings — formula check)
    print("\nClosed inversion formula self-check (synthetic, not evidence):")
    print(closed_shutter_inversion(g1=120, g2=80))   # d=40,q1=80,q0=20
    print(closed_shutter_inversion(g1=100, g2=90))   # d=80,q1=20,q0=5
    print(closed_shutter_inversion(g1=200, g2=80))    # infeasible d<0 -> 不符


if __name__ == "__main__":
    main()
