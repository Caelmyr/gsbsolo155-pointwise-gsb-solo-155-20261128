#!/usr/bin/env python3
"""Build the authoritative work-order manifest (JSON) and Chinese work card
(Markdown) from the exact solver evaluation and the persisted workbench
finding manifest."""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, "/workspace/gsb155")
sys.path.insert(0, "/workspace")
from workorder_solver import (EXPOSURES, CAP, DEPOSIT, evaluate, valid_sequences,
                              closed_shutter_inversion)
from prismbench.demo import survey_frames
from prismbench import spectral

GSB = Path("/workspace/gsb155")
saved = json.loads((GSB / "saved_findings.json").read_text(encoding="utf-8"))

# Re-read the real anchor report straight from the same handler for the peak table.
_arc = survey_frames()[0]
_anchor_report, _ = spectral.doublet_ledger(_arc, {"points": [[38, 142], [430, 142]]})
PEAK_TABLE = [{"detector_column": p["detector_column"], "detector_row": p["detector_row"],
               "peak_luminance": p["peak_luminance"], "profile_prominence": p["profile_prominence"],
               "raw_green_code_row142": int(_arc.rgb[142, p["detector_column"], 1])}
              for p in _anchor_report["peaks"]]
PAIR_TABLE = [{"left_x": p["left"]["detector_column"], "right_x": p["right"]["detector_column"],
               "weaker_peak_luminance": min(p["left"]["peak_luminance"], p["right"]["peak_luminance"]),
               "valley_luminance": p["valley_luminance"], "sum_peaks": p["sum_peaks"]}
              for p in _anchor_report["pairs"]]

RECOMMENDED = ["A_lo", "A_hi", "B_pre", "B_post"]
ev = evaluate(RECOMMENDED)

# Actual-start acceptance envelopes for each A-saving / B-saving candidate.
def envelope(seq, group):
    rows = evaluate(seq)["rows"]
    tight = None
    for r in rows:
        if EXPOSURES[r["shot"]]["group"] != group:
            continue
        k = r["beat"]
        c = float(r["R_checked"])  # clean-plan checked residual at this beat
        # actual R at beat k = c + r0 / 2**(k-1)  -> r0 <= (CAP - c)*2**(k-1)
        bound = float(CAP - F(c).limit_denominator(1000)) * (2 ** (k - 1))
        tight = bound if tight is None else min(tight, bound)
    return tight

order_table = []
for seq in valid_sequences():
    e = evaluate(seq)
    order_table.append({
        "order_tag": "".join(EXPOSURES[s]["group"] for s in seq),
        "sequence": seq,
        "beat_labels": [f"拍{i+1}:{EXPOSURES[s]['label_zh']}" for i, s in enumerate(seq)],
        "A_checks_grid": [c["R_grid"] for c in e["A"]["checked"]],
        "A_pass": e["A"]["all_within_cap"],
        "B_checks_grid": [c["R_grid"] for c in e["B"]["checked"]],
        "B_pass": e["B"]["all_within_cap"],
        "releasable_groups_clean": e["releasable_groups"],
        "start_residual_envelope_grid": {
            "A": envelope(seq, "A") if e["A"]["all_within_cap"] else None,
            "B": envelope(seq, "B") if e["B"]["all_within_cap"] else None,
        },
    })

forecast = []
for r in ev["rows"]:
    forecast.append({
        "beat": r["beat"], "shot": r["shot"],
        "exposure_zh": EXPOSURES[r["shot"]]["label_zh"],
        "group": r["group"], "release": EXPOSURES[r["shot"]]["release"],
        "checked_cell": r["cell_checked"],
        "station_xy": saved["stations"]["P_A_jia_weak"]["xy"] if r["cell_checked"] == "P_A"
                      else saved["stations"]["P_B_yi_weak"]["xy"],
        "R_PA_start_grid": float(r["R_A_start"]),
        "R_PB_start_grid": float(r["R_B_start"]),
        "R_checked_grid": float(r["R_checked"]),
        "cap_grid": float(CAP), "passes": r["passes"],
        "margin_grid": float(CAP - r["R_checked"]),
        "attribution": next((f["sources"] for f in ev["failures"] if f["beat"] == r["beat"]), []),
    })

work_order = {
    "card_id": "GSB-SOLO-155-20 / Line doublet ledger work order",
    "created_stage": "stage1-planning-and-save",
    "date_utc": "2026-12-01",
    "workbench": {
        "base_url": "http://127.0.0.1:8205",
        "workspace_id": saved["workspace"]["id"],
        "workspace_title": saved["workspace"]["title"],
        "anchor_doublet_finding_id": saved["saved_findings"]["doublet_ledger_anchor"]["id"],
        "finding_ids": {k: v["id"] for k, v in saved["saved_findings"].items()},
        "station_spot_ids": [s["id"] for s in saved["spots"]],
        "anchor_review": {"status": "note", "review_record_id": saved["anchor_review_note"]["id"],
                          "verified": False},
        "data_root": "/workspace/data",
    },
    "detector_grid": {"rows": 284, "columns": 462, "dispersion_axis": "horizontal",
                      "orientation": "upright", "mm_per_pixel": 0.02,
                      "profile_row": 142, "profile_endpoints": [[38, 142], [430, 142]]},
    "stations": {
        "P_A": {"name": "甲线弱谱位", "xy": [281, 142],
                "basis": "最强双峰(257,142强/281,142弱)的弱峰; 即已存doublet finding guidance[257,142]同组双峰",
                "arc_raw_rgb": saved["point_reads"]["P_A_jia_weak"]["centre_rgb"],
                "arc_raw_green_code": saved["point_reads"]["P_A_jia_weak"]["centre_rgb"][1],
                "dark_frame_raw_rgb_at_same_cell": saved["point_reads"]["dark_at_PA_281_142"]["centre_rgb"],
                "calibration_photo_confirmed": False},
        "P_B": {"name": "乙线弱谱位", "xy": [348, 142],
                "basis": "次强双峰(326,142强/348,142弱)的弱峰",
                "arc_raw_rgb": saved["point_reads"]["P_B_yi_weak"]["centre_rgb"],
                "arc_raw_green_code": saved["point_reads"]["P_B_yi_weak"]["centre_rgb"][1],
                "dark_frame_raw_rgb_at_same_cell": saved["point_reads"]["dark_at_PB_348_142"]["centre_rgb"],
                "calibration_photo_confirmed": False},
    },
    "given_rules": {
        "max_mandatory_exposures": 8,
        "beats": "equal spacing, consecutive; no clearing beat and no waiting beat inserted",
        "planning_start": "clean bench: R_PA(beat1)=R_PB(beat1)=0 格",
        "recurrence": "R_p(k+1) = R_p(k)/2 + D_p(k); existing residual halves first, then this beat's new calibration deposit appears at next beat",
        "deposit_grid": {"A_exposure": {"P_B": 4, "P_A": 0}, "B_exposure": {"P_A": 4, "P_B": 0}},
        "cap_grid_each_weak_position": 4.5,
        "order_constraints": ["A_lo(甲低档) before A_hi(甲高档)", "B_pre(乙前谱) before B_post(乙后谱)"],
        "release_rule": "a group is releasable only when BOTH its required exposures pass their own corresponding weak-cell cap",
        "closed_shutter": {
            "two_consecutive_closed_beats_before_start": True,
            "black_floor_d_per_cell_constant_nonnegative": True,
            "closed_beats_add_no_charge": True,
            "reading_model": "g1 = d + q1 ; g2 = d + q1/2",
            "q1_codes": "2*(g1-g2)",
            "black_floor_d_codes": "2*g2 - g1",
            "official_beat1_residual_codes_q0": "(g1-g2)/2  # one more halving after second closed read",
            "feasibility": "g1 >= g2 and d=2*g2-g1 >= 0  <=>  g2 <= g1 <= 2*g2; otherwise report mismatch 不符",
            "spectral_readings_cannot_replace_closed_witnesses": True,
        },
    },
    "calibration_mapping_card": {
        "status": "NOT_READ_PENDING",
        "note": "工单要求的『残荷标定格 ↔ 原绿码 ↔ 已标线性格数』对应来自标定照；当前 PB-4 工作台只有 arc/arc-repeat/flat/dark 四帧，无标定照、无两张闭光图。以下对应表的原绿码与线性格数两列不得编造，待标定照读到后填入并由 verify_closed.py 校验。",
        "known_grid_levels_from_brief": [
            {"residual_label_grid": 0, "meaning": "本组标定向本组弱位留0格 / 空净起点",
             "raw_green_code": "待标定照实读", "marked_linear_grid_count": "待标定照标注"},
            {"residual_label_grid": 4, "meaning": "任一组各次标定向对方弱谱位留下4格",
             "raw_green_code": "待标定照实读", "marked_linear_grid_count": "待标定照标注"},
            {"residual_label_grid": 4.5, "meaning": "本批各弱谱上限",
             "raw_green_code": "待标定照实读", "marked_linear_grid_count": "待标定照标注"},
        ],
        "available_linear_grid_reference": {
            "source": "PB-4 frames bottom ruler drawn by the synthetic workbench (present on all four frames)",
            "baseline_y": 266, "x_start": 30, "minor_step_px": 16,
            "major_tick_every": 32, "ticks_x": list(range(30, 430, 16)),
            "tick_colour_rgb": [152, 165, 189], "baseline_colour_rgb": [99, 113, 151],
            "caveat": "这是像面剖线标尺，不是带残荷格标注的标定照；不能据此顶替标定对应。",
        },
    },
    "original_reads_taken": {
        "tool": "Line doublet ledger (doublet-ledger) on PB-4 Arc lamp, profile [[38,142],[430,142]], defaults",
        "observed_peaks": 12, "display_pairs": 6, "original_columns": 393,
        "peak_table": PEAK_TABLE, "pair_table": PAIR_TABLE,
        "pairs_summary": saved["saved_findings"]["doublet_ledger_anchor"].get("statistics"),
        "routine_findings": {k: v["id"] for k, v in saved["saved_findings"].items()},
    },
    "chosen_sequence": {
        "decision": "RELEASE_GROUP_A_JIA_TRANSMITTANCE_THIS_BATCH",
        "sequence": RECOMMENDED,
        "beat_assignment": [
            {"beat": 1, "shot": "A_lo", "exposure_zh": "甲线·低档衰减片谱", "occupies_beat": 1},
            {"beat": 2, "shot": "A_hi", "exposure_zh": "甲线·高档衰减片谱", "occupies_beat": 2},
            {"beat": 3, "shot": "B_pre", "exposure_zh": "乙线·灯前谱", "occupies_beat": 3},
            {"beat": 4, "shot": "B_post", "exposure_zh": "乙线·灯后谱", "occupies_beat": 4},
        ],
        "length_beats": 4, "max_allowed": 8,
        "why_this_order": [
            "满足两条先后约束（甲低<甲高；乙前<乙后），等间隔连续四拍，无清零/等待拍，4≤8。",
            "六合法序枚举中没有任何四拍序能让两组同时过4.5格上限（见 all_orders）。",
            "AABB 是保甲组的三类序中唯一让被保组两拍在空净计划下残荷均为0的序，对开拍前未知实起点残荷的容差最大：r_PA 包络 ≤4.5 格（拍1紧约束；ABAB 仅≤2.0，BAAB 仅≤1.0）。",
            "同串仍拍完乙两谱，取得全部回照；乙组结论留待新证核/下批重排，原单与本结论保留。",
        ],
        "forecast": forecast,
        "release_guarantee_clean_plan": {
            "group_A": {"required_shots": ["A_lo@b1", "A_hi@b2"], "checked_R_grid": [0.0, 0.0],
                        "within_cap": True, "guaranteed_set": ["甲线透过率比较（低/高两衰减片谱完整两次）"],
                        "actual_start_envelope_r_PA_grid": 4.5},
            "group_B": {"required_shots": ["B_pre@b3", "B_post@b4"], "checked_R_grid": [6.0, 3.0],
                        "within_cap": False, "blocked_beat": 3, "blocked_shot": "B_pre 乙·灯前谱",
                        "failure": ev["failures"][0] if ev["failures"] else None,
                        "not_released": ["乙线稳定性记录（灯前/灯后两谱）"]},
        },
        "mirror_fallback": {
            "order": ["B_pre", "B_post", "A_lo", "A_hi"],
            "would_release": "B（乙稳定性），B checks [0,0], r_PB envelope 4.5",
            "blocked": "A_lo@beat3 R_PA=6.0 = B_pre@b1 remnant 2 + B_post@b2 fresh 4",
            "use_if": "闭光新证显示 r_PA 超包络或本次改发乙组；改选回照后用新证核，原单不覆盖。",
        },
    },
    "all_orders_enumeration": order_table,
    "closed_shutter_evidence": {
        "status": "MISSING_PENDING",
        "needed": ["两张闭光图（或两拍各原位原绿读 g1/g2），覆盖 P_A=(281,142) 与 P_B=(348,142)（或标定照确认的正式原位坐标）",
                   "标定照给出的 格↔原绿码↔已标线性格数 换算"],
        "formula_per_station": closed_shutter_inversion(0, 0) | {"note": "g1=g2=0 仅占位；真实读数未提供"},
        "verifier": "/workspace/gsb155/verify_closed.py",
    },
    "verify_gate": {
        "may_verify_anchor_only_if": [
            "实际回照带入且整组足拍：本单四曝光各有独立实拍件且次序与所选序列一致（或改选后按新实际序重核并留痕）",
            "P_A、P_B 两原位均有连续两拍闭光原读，且逐位满足 g2<=g1<=2*g2 的非负黑底+半衰拼合",
            "标定映射齐备，闭光反推的实起点残荷已换算为格",
            "按实际拍序与实起点重算，被保组（本单为甲）全部核对拍 R<=4.5；若主张乙组则其四拍也须全过（空净计划已证明本序乙 b3=6 不可能过）",
            "谱测读数未被用来替代闭光；缺任一闭光读数的原位标待补，不 Verify",
        ],
        "current_review_state": "note (not verified)",
    },
    "preserved_baseline": "本文件为 stage1 原单；后续 verify_closed 报告写入 verification_reports/，不改写本单。",
}

(GSB / "work_order.json").write_text(json.dumps(work_order, ensure_ascii=False, indent=2), encoding="utf-8")
print("wrote", GSB / "work_order.json")

# ---------- Markdown work card ----------
def f2(x):
    return f"{x:g}"

md = []
A = md.append
A(f"# Line doublet ledger · 曝光串工单 {work_order['card_id']}")
A("")
A(f"- 阶段：① 开工单 + Save finding（{work_order['date_utc']}）　工作台：PrismBench `http://127.0.0.1:8205`")
A(f"- Survey：**{saved['workspace']['title']}**　`workspace_id={saved['workspace']['id']}`")
A(f"- 工单锚定 finding（Line doublet ledger，已保存、可复现 match=True）：`{saved['saved_findings']['doublet_ledger_anchor']['id']}`")
A(f"- 探测器网格：{284} 行 × {462} 列，水平色散、upright、0.02 mm/px；原剖线 `[[38,142],[430,142]]`（row=142），待测谱仍沿此原剖线读。")
A(f"- 锚定双峰（台账 guidance）：左强峰 (257,142) L=0.801563 / 右弱峰 (281,142) L=0.628976；Line flux check 选回该 saved doublet 即带入 (257,142)。")
A("")
A("## 0. 先指出：哪些标定/闭光证据这张工单还没读到")
A("")
A("本次在工作台实读了 PB-4 的四帧合成件（Arc / Arc repeat / Flat / Dark）并保存了双峰、剖面、通量、暗场 finding；但任务要求的两类关键证据**不在当前 survey、提示中也未附原读**，按规则先标出，不估造：")
A("")
A("| 证据 | 状态 | 说明 |")
A("|---|---|---|")
A("| 标定照（残荷「格」↔ 原绿码 G ↔ 已标线性格数） | **未读到，待补** | 现有四帧无带格标注的标定照；底部标尺（y=266，x=30 起， minor 16 px、major 32 px，色 (152,165,189)）只是像面剖线尺，不能顶替标定对应。 |")
A("| 开拍前连续两拍独立闭光图/原读（P_A、P_B 各两位） | **缺读数，原位待补** | 闭光反推公式与核验脚本已备（`gsb155/verify_closed.py`）；暗场帧统计照常保存，但不得代替闭光见证。 |")
A("| 本次实际各拍回照与次序 | 收片时带入 | 届时在 Line flux check 选回本工单 finding，按实际拍序用新证核。 |")
A("")
A("> 因此本工单的残荷核算以题给常数（跨组标定各 4 格、上限 4.5 格、半衰）在**空净台面**上规划；格↔原绿码换算与实起点修正待标定照/闭光证据到位后执行。当前锚定 finding 的评审状态为 `note`，**未 Verify**。")
A("")
A("## 1. 工单卡：必做曝光与拍号（共 4 拍 ≤ 8）")
A("")
A("**本次定序（真实可拍）：拍1 甲·低档衰减片谱 → 拍2 甲·高档衰减片谱 → 拍3 乙·灯前谱 → 拍4 乙·灯后谱。**")
A("")
A("| 拍号 | 曝光件 | 所属组/发布用途 | 先后约束 | 该拍核限弱位（指定原位） | 上限 |")
A("|---|---|---|---|---|---|")
A("| 1 | `A_lo` 甲线·两种亮度衰减片谱之**低档** | 甲 → 透过率比较 | 必须先于拍2 | P_A 甲弱位 `(281,142)`（弧帧原绿 G=209） | 4.5 格 |")
A("| 2 | `A_hi` 甲线·**高档**衰减片谱 | 甲 → 透过率比较 | 后于拍1 ✓ | P_A `(281,142)` | 4.5 格 |")
A("| 3 | `B_pre` 乙线·灯的**前谱** | 乙 → 稳定性记录 | 必须先于拍4 | P_B 乙弱位 `(348,142)`（弧帧原绿 G=212） | 4.5 格 |")
A("| 4 | `B_post` 乙线·灯的**后谱** | 乙 → 稳定性记录 | 后于拍3 ✓ | P_B `(348,142)` | 4.5 格 |")
A("")
A("各组发布要用的全部曝光：**甲组 = 拍1+拍2（完整两次，低→高）**；**乙组 = 拍3+拍4（完整两次，前→后）**。各拍等间隔连续，整串不插清零或等待拍；串长 4，未超工单 8 次上限。")
A("")
A("### 残荷规则（按题设逐拍累积，每个原位各自读数）")
A("")
A("- 起点（拍1开头）按已空净台面：R_PA=R_PB=0。")
A("- 拍 k 开头的已有残荷计入该拍弱谱；进入下一拍先**自然减半**，再**加上本拍新留、下一拍才出现的标定残荷**：`R_p(k+1)=R_p(k)/2+D_p(k)`。")
A("- 标定沉积：甲曝光 → 向 **P_B 留 4 格**、向 P_A 留 0；乙曝光 → 向 **P_A 留 4 格**、向 P_B 留 0。")
A("")
A("## 2. 预期各拍残荷（空净规划，精确值；单位：格）")
A("")
A("| 拍 | 曝光 | 核限位 | R_PA 起拍 | R_PB 起拍 | 本拍核限 R | 上限 | 余量 | 判定 |")
A("|---|---|---|---:|---:|---:|---:|---:|---|")
for r in forecast:
    A(f"| {r['beat']} | {r['exposure_zh']} | {r['checked_cell']} {r['station_xy']} | {f2(r['R_PA_start_grid'])} | {f2(r['R_PB_start_grid'])} | **{f2(r['R_checked_grid'])}** | {f2(r['cap_grid'])} | {f2(r['margin_grid'])} | {'✅过' if r['passes'] else '❌不过'} |")
A("")
A("逐拍过渡（格）：")
A("")
A("- 拍1 甲低读 P_A（0，过）。转拍2：旧荷减半为 0；甲低向 P_B 新留 4（拍2才出现）→ `R_PA(2)=0，R_PB(2)=4`。")
A("- 拍2 甲高读 P_A（0，过）。转拍3：P_B 旧荷 4 减半为 2；甲高再向 P_B 新留 4 → `R_PA(3)=0，R_PB(3)=6`。")
A("- 拍3 乙前读 P_B：**6 > 4.5，不过（超 1.5）**。转拍4：P_B 6 减半为 3；乙前向 P_A 新留 4 → `R_PA(4)=4，R_PB(4)=3`。")
A("- 拍4 乙后读 P_B（3，过）。拍4 开头池为 P_A=4、P_B=3；过渡先减半得 P_A=2、P_B=1.5，再计入乙后向**对方** P_A 的新留 4（乙向本组 P_B 留 0）：该沉积要到第5拍才出现，而本串仅 4 拍，不再参与任何核限。")
A("")
A("**拍3 超限归因（乙前 P_B=6 的来源）**：")
A("")
A("- 拍1 **甲低**留下的 4 格标定荷，到拍3 已自然减半一次，余 **2 格**；")
A("- 拍2 **甲高**本拍新留、到拍3 才出现的标定荷 **4 格**（未衰减）；")
A("- 合计 2+4=**6 格**。即乙组缺的是**合格的乙·灯前谱（拍3）**——它是乙稳定性记录的第一次，先后约束又要求它在乙后之前，故乙组本次不能整组发布（拍4 乙后虽 3.0 过限，也不能替代整组）。")
A("")
A("## 3. 六合法序全枚举：为什么不能两组都交")
A("")
A("两条链各有先后，共 6 种交错序（残荷为精确有理数枚举）：")
A("")
A("| 序（拍1→4 组序） | 甲两拍核限 R | 甲过? | 乙两拍核限 R | 乙过? | 空净下可保证整组 |")
A("|---|---|---|---|---|---|")
for o in order_table:
    A(f"| {o['order_tag']}（{'→'.join(s.split('_')[0] for s in o['sequence'])}） | {o['A_checks_grid']} | {'✅' if o['A_pass'] else '❌'} | {o['B_checks_grid']} | {'✅' if o['B_pass'] else '❌'} | {','.join(o['releasable_groups_clean']) or '无'} |")
A("")
A("每个四拍序都恰有一组的某一拍 ≥5 格（5 或 6），突破 4.5；不存在能在空净起点同时交齐两组的四拍串（加拍也不能插入清零/等待，且每拍都有跨组沉积；题定最多 8 拍的卡容下本单只需 4 拍）。")
A("")
A("## 4. 本次发哪套：**发甲线透过率比较**")
A("")
A("- **保证发布（原单承诺组）**：甲线完整两次——拍1 甲低档、拍2 甲高档；空净计划下两拍 P_A 残荷均为 **0 格**，全在 4.5 内，低→高次序满足，可交透过率比较。")
A("- 对开拍前未知实起点的容差：设闭光反推的拍1开头 P_A 实残荷为 r_A（格），则拍1/拍2 实核限为 `r_A` 与 `r_A/2`；约束 `r_A≤4.5`（拍1紧）、`r_A/2≤4.5`，即 **r_PA ≤ 4.5 格** 时甲组在实起点下仍全过。")
A("- **本次不发**：乙线稳定性记录——缺合格乙前谱（拍3，预测 6.0）。同串拍3/拍4 照拍不误，回照留存，便于用新证核或下批改序（镜像序 `乙前→乙后→甲低→甲高` 可保乙，乙两拍 0/0；其甲低拍3=6 由乙前余2+乙后新4 造成）。")
A("- 选 AABB 而非另两种保甲序（ABAB 甲核限 0/4、实起点包络仅 r_A≤2.0；BAAB 为 4/2、包络仅 r_A≤1.0）：AABB 对未知闭光起点最稳。")
A("")
A("## 5. 收片核验：两张闭光图怎么用（读数到位前不 Verify）")
A("")
A("对每个原位 p（P_A、P_B 分别做），取两张闭光图在**同一原格**的实际原绿码 `g1`、`g2`（闭光拍不添荷；该位黑底 d 两拍不变且非负；第二读只剩第一次残荷一半）：")
A("")
A("```")
A("g1 = d + q1 ;  g2 = d + q1/2")
A("q1 = 2(g1 - g2)          # 第一次闭光拍开头残荷（原绿码当量）")
A("d  = 2 g2 - g1           # 该位黑底（原绿码）")
A("q2 = g1 - g2 = q1/2     # 第二次闭光拍开头残荷")
A("q0(正式拍1开头) = q2/2 = (g1-g2)/2      # 第二读后再过一拍=正式开拍，再半衰一次")
A("```")
A("")
A("- 拼合校验：必须 `g1 ≥ g2`（残荷非负）且 `d=2g2-g1 ≥ 0`，即 **`g2 ≤ g1 ≤ 2 g2`**；任一不满足 → 报**闭光不符**，该位不得用于核限。")
A("- 谱测即使读得到也不能代替闭光；暗场统计（已存 dark-offsets finding）是常规暗场，不是这对闭光见证。")
A("- 码→格：用标定照的对应斜率把 `q0` 换算成格 `r_p`（或直接采用标定卡给出的格值），再代入实际拍序递推 `R(k+1)=R(k)/2+D(k)` 核每拍上限。")
A("- 核验工具：`python3 /workspace/gsb155/verify_closed.py --readings <闭光读数.json> [--calibration <映射.json>]`，报告写入 `gsb155/verification_reports/`，**不改写本原单**。")
A("")
A("## 6. Verify finding 的闸门（当前状态：note，未 Verify）")
A("")
A("只有同时满足才对锚定 finding 执行 Verify finding：")
A("")
A("1. 实际整组足拍：甲低/甲高（以及本单若主张乙则乙前/乙后）各有独立回照件，实际拍序与带入次序一致；改选任何回照后用新证重核并留痕，重开保留原单与本次结论。")
A("2. P_A、P_B 两原位闭光两读齐全且通过非负黑底+半衰拼合；缺读数的原位标「待补」。")
A("3. 标定映射齐备，实起点残荷已换算为格。")
A("4. 按本次实际拍序与实起点重算，**被保的甲组两拍均 ≤4.5**；乙组在本 AABB 序下拍3 空净即 6，任何非负实起点都只会更大，故乙组本次不得 Verify/发布（应记 retake 或留 note，待改序重拍）。")
A("")
A("## 7. 已在工作台保存的原读/finding（Save finding 留痕）")
A("")
for tag, fid in saved["saved_findings"].items():
    A(f"- `{tag}` → `{fid['id']}` ({fid['operation']})")
A(f"- 原位 spot 读数：P_A spot `{saved['spots'][0]['id']}`、P_B spot `{saved['spots'][1]['id']}`")
A(f"- 锚定 finding 评审留痕：note revision 1（reviewer GSB-155-20），记录单与结论；未提交 verified。")
A("- 机读工单：`/workspace/gsb155/work_order.json`；求解枚举：`/workspace/gsb155/order_evaluation.json`；API 留痕：`/workspace/gsb155/saved_findings.json`。")
A("")

md_text = "\n".join(md) + "\n"
Path("/workspace/LINE-DOUBLET-WORK-ORDER.md").write_text(md_text, encoding="utf-8")
(GSB / "LINE-DOUBLET-WORK-ORDER.md").write_text(md_text, encoding="utf-8")
print("wrote /workspace/LINE-DOUBLET-WORK-ORDER.md", len(md_text), "chars")
