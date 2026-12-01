import sys
sys.path.insert(0, "/workspace")
from pathlib import Path
from prismbench.demo import survey_frames
out = Path("/workspace/gsb155/frames"); out.mkdir(exist_ok=True)
frames = survey_frames()
names = ["arc","arc_repeat","flat","dark"]
for name, f in zip(names, frames):
    from PIL import Image
    Image.fromarray(f.rgb).save(out / f"{name}.png")
    # crop bottom ruler strip and the spectrum row band
    Image.fromarray(f.rgb[250:284, 0:462]).resize((924, 68), Image.NEAREST).save(out / f"{name}_ruler.png")
    Image.fromarray(f.rgb[128:158, 0:462]).resize((924, 60), Image.NEAREST).save(out / f"{name}_row.png")
print("saved", list(out.iterdir()))
