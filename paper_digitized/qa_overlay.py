"""Draw the digitised points (red +) over the original paper figures -> qa/<fig>_<panel>.png"""
import os, pandas as pd
from PIL import Image, ImageDraw
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "qa"), exist_ok=True)
d = pd.read_csv(os.path.join(HERE, "paper_values.csv"))
for (fig, pan), g in d.groupby(["figure", "panel"]):
    src = g.src.iloc[0]
    f = f"p-{int(src):02d}.png" if src.isdigit() else src
    im = Image.open(os.path.join(HERE, "pages", f)).convert("RGB")
    L, T, R, B = map(int, g.frame.iloc[0].split(","))
    dr = ImageDraw.Draw(im)
    for _, r in g.iterrows():
        if pd.isna(r.E_paper_J):
            continue
        y = (r.E_paper_J - r.b) / r.a
        col = (255, 0, 0) if not r.method.startswith("occ") else (200, 0, 200)
        dr.line([(r.x_px - 12, y), (r.x_px + 12, y)], fill=col, width=3)
        dr.line([(r.x_px, y - 12), (r.x_px, y + 12)], fill=col, width=3)
    pad = 40
    im.crop((max(L - 150, 0), max(T - pad, 0), R + pad, B + 100)).save(os.path.join(HERE, "qa", f"{fig}_{pan}.png"))
print("written", len(d.groupby(["figure", "panel"])), "QA images")
