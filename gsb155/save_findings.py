#!/usr/bin/env python3
"""Drive the running PrismBench workbench API to persist the GSB-155/20
work-order evidence: demo PB-4 survey, original point reads, saved findings
(doublet ledger = work-order anchor, lamp profile, line flux at guidance and
at the two designated weak stations, dark offsets), and a non-verified note
review carrying the planning conclusion."""
import json
import urllib.request
import urllib.error
from pathlib import Path

BASE = "http://127.0.0.1:8205"
OUT = Path("/workspace/gsb155/saved_findings.json")


def call(method, path, body=None, raw=False):
    data = None
    headers = {}
    if body is not None:
        data = json.dumps(body, ensure_ascii=False).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(BASE + path, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            payload = resp.read()
            return payload if raw else json.loads(payload.decode("utf-8"))
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"HTTP {exc.code} for {method} {path}: {exc.read().decode('utf-8', 'replace')}")


def main():
    manifest = {"base": BASE, "stations": {
        "P_A_jia_weak": {"xy": [281, 142], "meaning": "甲线弱谱位 = guidance doublet 257/281 weak member"},
        "P_B_yi_weak": {"xy": [348, 142], "meaning": "乙线弱谱位 = doublet 326/348 weak member"},
    }}

    demo = call("POST", "/api/workspaces/demo", {})
    ws = demo["id"]
    manifest["workspace"] = {"id": ws, "title": demo["title"], "location": demo.get("location", "")}
    print("workspace:", ws, demo["title"])

    detail = call("GET", f"/api/workspaces/{ws}")
    caps = {c["measurement"]["name"]: c for c in detail["captures"]}
    arc = caps["PB-4 · Arc lamp"]["id"]
    arc_rep = caps["PB-4 · Arc repeat"]["id"]
    dark = caps["PB-4 · Dark detector"]["id"]
    manifest["captures"] = {"arc": arc, "arc_repeat": arc_rep, "dark": dark}
    print("arc capture:", arc, "dark:", dark)

    # Original point reads through the workbench read endpoint (raw centre RGB)
    point_reads = {}
    for key, st in manifest["stations"].items():
        x, y = st["xy"]
        rd = call("GET", f"/api/captures/{arc}/read?x={x}&y={y}&radius=0")
        point_reads[key] = rd
        print("read", key, st["xy"], "centre_rgb=", rd["centre_rgb"], "valid=", rd["valid"])
    # also the guidance anchor and the dark-frame row baseline
    for tag, x, y, cap in [("guidance_257_142", 257, 142, arc),
                           ("dark_at_PA_281_142", 281, 142, dark),
                           ("dark_at_PB_348_142", 348, 142, dark)]:
        rd = call("GET", f"/api/captures/{cap}/read?x={x}&y={y}&radius=0")
        point_reads[tag] = rd
        print("read", tag, (x, y), "centre_rgb=", rd["centre_rgb"])
    manifest["point_reads"] = point_reads

    # Save spot readings at the two designated residual stations on the arc
    spots = []
    for key, st in manifest["stations"].items():
        x, y = st["xy"]
        body = {"title": f"工单残荷原位 {key} ({x},{y})",
                "notes": "GSB-155-20 标定残荷指定原位；原绿码见观测。格↔绿码↔已标线性格对应以未读到的标定照为准，待补。",
                "x": x, "y": y, "radius": 0}
        sp = call("POST", f"/api/captures/{arc}/spots", body)
        spots.append({"id": sp["id"], "title": sp["title"], "observed": sp["observed"]})
        print("spot saved:", sp["id"], sp["title"], sp["observed"]["centre_rgb"])
    manifest["spots"] = spots

    profile_points = {"points": [[38, 142], [430, 142]]}
    saved = {}

    def save_finding(tag, operation, captures_, params):
        res = call("POST", f"/api/workspaces/{ws}/measure",
                   {"operation": operation, "captures": captures_, "params": params, "save": True})
        saved[tag] = {"id": res["id"], "operation": operation,
                      "captures": res["captures"], "params": params,
                      "title": res["report"].get("title"),
                      "statistics": res["report"].get("statistics"),
                      "guidance": res["report"].get("guidance"),
                      "decision": res["report"].get("decision")}
        print("finding saved:", tag, res["id"], res["report"].get("title"),
              "guidance=", res["report"].get("guidance"))
        return res

    # 1) The work-order anchor: Line doublet ledger on the original arc profile
    anchor = save_finding("doublet_ledger_anchor", "doublet-ledger", [arc], profile_points)
    # 2) Original lamp profile (single profile / doublet statistics as usual)
    save_finding("lamp_profile_arc", "lamp-profile", [arc], profile_points)
    # 3) Line flux check at the ledger guidance point (the 选回工单 hook)
    save_finding("line_flux_guidance_257", "line-flux", [arc], {"x": 257, "y": 142,
                                                               "aperture_half_px": 1, "background_width_px": 2})
    # 4/5) Line flux at the two designated weak stations
    save_finding("line_flux_PA_281", "line-flux", [arc], {"x": 281, "y": 142})
    save_finding("line_flux_PB_348", "line-flux", [arc], {"x": 348, "y": 142})
    # 6) Dark frame offsets (dark-field statistics as usual)
    save_finding("dark_offsets", "dark-offsets", [dark], {})
    manifest["saved_findings"] = saved

    # Non-verified review note on the anchor carrying the work-order conclusion.
    note = (
        "GSB-155-20 工单(空净台面规划, 上限4.5格, 跨组标定各4格): 实拍序 拍1甲低(281弱位P_A)→"
        "拍2甲高→拍3乙前(P_B)→拍4乙后。预测残荷起拍 R: b1 P_A0/P_B0; b2 P_A0/P_B4; "
        "b3 P_A0/P_B6(乙前超限: 甲低留存减半2+甲高新留4); b4 P_A4/P_B3。"
        "本次保证并发布甲线透过率组(甲两拍0/0过限, 实起点包络r_PA≤4.5格); 乙组缺合格前谱(b3=6>4.5), "
        "本次不发稳定性记录。标定照(格↔原绿码↔已标线性格)与开拍前两闭光图原读未提供/未读到, "
        "两位闭光待补, 闭光反推与实起点核限完成前不得 Verify。"
    )
    review = call("POST", f"/api/results/{anchor['id']}/review",
                  {"status": "note", "revision": 0, "reviewer": "GSB-155-20", "note": note})
    manifest["anchor_review_note"] = review["record"]
    manifest["anchor_eligibility"] = review["eligibility"]
    print("review note saved:", review["record"]["id"], "status=", review["record"]["status"],
          "eligible=", review["eligibility"]["eligible"])

    # List all results for the manifest
    results = call("GET", f"/api/workspaces/{ws}/results")
    manifest["all_result_ids"] = [r["id"] for r in results["results"]]
    OUT.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
