#!/usr/bin/env python3
"""Read real PB-4 original frames with the PrismBench tool handlers."""
import json, sys
sys.path.insert(0, "/workspace")
from prismbench.demo import survey_frames
from prismbench import spectral, calibration, colour

frames = survey_frames()
for i, f in enumerate(frames):
    print(f"FRAME {i}: {f.metadata.name} kind={f.metadata.exposure_kind} shape={f.shape}")

arc = frames[0]
params = {"points": [[38,142],[430,142]]}
report, arrays = spectral.doublet_ledger(arc, params)
print("\n=== DOUBLET LEDGER (arc, profile row 142) ===")
print(json.dumps({k:v for k,v in report.items() if k not in ("annotation",)}, ensure_ascii=False, indent=1, default=str))

print("\n=== RAW RGB CODES at each peak (row 142 and +/-1) ===")
rgb = arc.rgb
for p in report["peaks"]:
    x, y = p["detector_column"], p["detector_row"]
    print(f"peak x={x} y={y} L={p['peak_luminance']} prom={p['profile_prominence']} "
          f"RGB@({x},{y})={rgb[y,x].tolist()} G={int(rgb[y,x,1])} "
          f"RGB row141={rgb[141,x].tolist()} RGB row143={rgb[143,x].tolist()}")

print("\n=== GREEN CHANNEL along row 142 around each pair weak side ===")
g = rgb[142,:,1].astype(int)
for pair in report["pairs"]:
    l, r = pair["left"], pair["right"]
    print(f"pair Lx={l['detector_column']}(L={l['peak_luminance']},G={g[l['detector_column']]}) "
          f"Rx={r['detector_column']}(L={r['peak_luminance']},G={g[r['detector_column']]}) "
          f"gap={pair['gap_pixels']} valley={pair['valley_luminance']} weaker={min(l['peak_luminance'],r['peak_luminance'])}")

# Dark frame readings at its hot spots and at candidate weak cells
dark = frames[3]
print("\n=== DARK FRAME raw codes ===")
for (x,y) in ((66,63),(142,162),(213,87),(256,133),(317,112),(362,184),(408,59)):
    print(f"dark hotspot ({x},{y}) RGB={dark.rgb[y,x].tolist()} G={int(dark.rgb[y,x,1])}")
print("dark row142 green median-ish samples:", [(x,int(dark.rgb[142,x,1])) for x in range(30,431,20)])

# flux check at guidance position
gx, gy = report["guidance"]["position"]
fx = spectral.flux_check(arc, {"x":gx,"y":gy,"aperture_half_px":1,"background_width_px":2})
print("\n=== LINE FLUX at guidance", (gx,gy), "===")
print(json.dumps(fx[0], ensure_ascii=False, indent=1))

# lamp profile stats
lp, _ = spectral.lamp_profile(arc, params)
print("\n=== LAMP PROFILE stats ===", lp["statistics"])

# dark offsets tool on dark frame (full frame polygon? handler signature frame, params)
try:
    do = calibration.dark_offsets(dark, {})
    print("\n=== DARK OFFSETS ===")
    print(json.dumps(do[0], ensure_ascii=False, indent=1, default=str)[:3000])
except Exception as e:
    print("dark_offsets error:", type(e).__name__, e)
