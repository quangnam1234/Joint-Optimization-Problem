"""Digitise the energy curves of Fig. 3, 4, 6, 7, 8, 9 of Wang et al. (2022) from the PDF.

Method (fully scripted, re-runnable):
  1. pdftoppm renders pages 9-11 at 300 dpi into pages/ (done by the caller).
  2. In each panel the axes frame is found as the long dark lines in an approximate box.
  3. y-calibration: the y tick marks drawn on the inside of the left frame are detected;
     their values are the tick labels printed in the figure (read by eye, listed in PANELS).
     A linear fit tick-row -> tick-value gives the pixel->J map (residual is reported).
  4. x-calibration: frame left/right = first/last x tick (15 and 21 or 25 dBm).
  5. For each curve (MATLAB default colours) and each Pmax, the marker centre is the
     midpoint of the vertical extent of that colour in a +-3 px column at the Pmax position.
Output: paper_values.csv (figure, panel, curve, Pmax_dBm, E_paper_J, y_resolution_J).
"""
import os, sys, json
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"blue": (0, 114, 189), "orange": (217, 83, 25), "yellow": (237, 177, 32), "green": (119, 172, 48)}


def load(src):
    """src = page number (vector page rendered at 300 dpi) or name of an embedded image (600 ppi)."""
    f = f"p-{src:02d}.png" if isinstance(src, int) else src
    return np.asarray(Image.open(os.path.join(HERE, "pages", f)).convert("RGB")).astype(int)


def frame(im, guess, thr=120, search=20):
    """Refine an approximate frame (L, T, R, B) to the darkest line within +-search px."""
    L, T, R, B = guess
    d = im.max(2) < thr
    def best_col(c):
        cand = range(c - search, c + search + 1)
        return max(cand, key=lambda x: d[T + 10:B - 10, x].mean())
    def best_row(r):
        cand = range(r - search, r + search + 1)
        return max(cand, key=lambda y: d[y, L + 10:R - 10].mean())
    return best_col(L), best_row(T), best_col(R), best_row(B)


def yticks(im, fr, thr=170):
    L, T, R, B = fr
    band = im[T:B + 1, L + 3:L + 10].max(2) < thr         # tick marks inside the left frame
    rows = np.nonzero(band.mean(1) > 0.7)[0] + T
    grp = []
    for r in rows:
        if grp and r - grp[-1][-1] <= 2: grp[-1].append(r)
        else: grp.append([r])
    return [float(np.mean(g)) for g in grp]


def legend_box(im, fr, thr=170, minlen=120):
    """Legend = rectangle of dark lines strictly inside the axes frame. Returns (x0,y0,x1,y1) or None."""
    L, T, R, B = fr
    d = im[T + 4:B - 3, L + 4:R - 3].max(2) < thr
    hrows = []
    for y in range(d.shape[0]):
        row = d[y]; best = run = 0; start = s0 = 0
        for x, v in enumerate(row):
            if v:
                if run == 0: s0 = x
                run += 1
                if run > best: best, start = run, s0
            else:
                run = 0
        if best >= minlen:
            hrows.append((y + T + 4, start + L + 4, start + best + L + 4))
    # legend = first long run (top edge) + the next run with the same x-extent (bottom edge)
    for i, top in enumerate(hrows):
        for bot in hrows[i + 1:]:
            if bot[0] - top[0] > 40 and abs(bot[1] - top[1]) <= 6 and abs(bot[2] - top[2]) <= 6:
                return (min(top[1], bot[1]) - 3, top[0] - 3, max(top[2], bot[2]) + 3, bot[0] + 3)
    return None


def color_clusters(im, xpx, color, fr, tol=70, halfw=1):
    """centres of vertical runs of `color` in a 3-px column at xpx (inside the frame +-30 px)."""
    L, T, R, B = fr
    x0 = int(round(xpx))
    sub = im[T - 30:B + 30, max(x0 - halfw, 0):x0 + halfw + 1]
    dist = np.sqrt(((sub - np.array(color)) ** 2).sum(2))
    rows = np.nonzero((dist < tol).any(1))[0] + T - 30
    grp = []
    for r in rows:
        if grp and r - grp[-1][-1] <= 2: grp[-1].append(r)
        else: grp.append([r])
    return [float(np.mean(g)) for g in grp]


def marker_diameter(cl_lists, lo=10, hi=80):
    seps = [b - a for cl in cl_lists for i, a in enumerate(cl) for b in cl[i + 1:] if lo <= b - a <= hi]
    if not seps:
        return np.nan
    h, e = np.histogram(seps, bins=np.arange(lo, hi + 2, 2))
    k = int(np.argmax(h))
    sel = [x for x in seps if e[k] - 1 <= x <= e[k + 1] + 1]
    return float(np.median(sel))


def marker_center(cl, D):
    """Hollow marker: top and bottom edges ~D apart (prefer a pair with the line crossing at mid)."""
    best = None
    for i, a in enumerate(cl):
        for b in cl[i + 1:]:
            if abs((b - a) - D) <= 0.25 * D:
                mid = (a + b) / 2
                has_mid = any(abs(c - mid) <= 0.2 * D for c in cl)
                key = (not has_mid, abs((b - a) - D))
                if best is None or key < best[0]:
                    best = (key, mid)
    if best is not None:
        return best[1], "pair"
    if len(cl) == 1:
        return cl[0], "single"        # e.g. 'x' marker or occluded hollow marker
    return np.nan, "none"


def segment_fit(im, color, fr, xa, xb, rng, frac=(0.25, 0.75), tol=70, min_cover=0.5, leg=None):
    """Robust (RANSAC) straight-line fit y = k x + c to the curve between pixel columns xa < xb,
    using only the middle part of the segment (away from markers)."""
    L, T, R, B = fr
    cols = np.arange(int(xa + frac[0] * (xb - xa)), int(xa + frac[1] * (xb - xa)) + 1)
    pts = []
    for x in cols:
        for c in color_clusters(im, x, color, fr, tol=tol, halfw=0):
            if T - 3 <= c <= B + 3 and not (leg and leg[0] <= x <= leg[2] and leg[1] <= c <= leg[3]):
                pts.append((x, c))
    if len(pts) < 2:
        return None
    P = np.array(pts, float)
    best, best_in = None, None
    for _ in range(300):
        i, j = rng.choice(len(P), 2, replace=False)
        if P[i, 0] == P[j, 0]:
            continue
        k = (P[j, 1] - P[i, 1]) / (P[j, 0] - P[i, 0]); c = P[i, 1] - k * P[i, 0]
        inl = np.abs(P[:, 1] - (k * P[:, 0] + c)) <= 1.5
        ncol = len(np.unique(P[inl, 0]))
        if best is None or ncol > best:
            best, best_in = ncol, inl
    if best < min_cover * len(cols):
        return None                                   # occluded (curves overlap) or not found
    k, c = np.polyfit(P[best_in, 0], P[best_in, 1], 1)
    return k, c


def curve_by_segments(im, color, fr, xpxs, rng, leg=None):
    """y pixel of the curve at each data abscissa = mean of the adjacent segment fits."""
    segs = [segment_fit(im, color, fr, xpxs[i], xpxs[i + 1], rng, leg=leg) for i in range(len(xpxs) - 1)]
    ys, how = [], []
    for i, x in enumerate(xpxs):
        est = [k * x + c for (k, c) in ([segs[i - 1]] if i > 0 and segs[i - 1] else []) +
               ([segs[i]] if i < len(segs) and segs[i] else [])]
        ys.append(float(np.mean(est)) if est else np.nan)
        how.append("lines" + str(len(est)) if est else "none")
    return ys, how


def run(panels, debug=False):
    out = []
    cache = {}
    for p in panels:
        im = cache.setdefault(p["src"], load(p["src"]))
        fr = frame(im, p["frame"])
        L, T, R, B = fr
        ticks = np.array(yticks(im, fr))
        vals = np.array(p["yticks"], float)
        n = len(vals)
        # lowest tick = bottom frame line; spacing s chosen so that the most detected tick
        # marks fall on predicted tick rows (curves crossing the frame create false detections)
        cands = [(B - r) / m for r in ticks for m in range(1, n) if B - r > 5]
        def score(sp):
            pred = B - sp * np.arange(n)
            if pred[-1] < T - 3:
                return -1
            return int(sum(np.min(np.abs(pred - t)) <= 2.5 for t in ticks))
        sp = max(cands, key=lambda c: (score(c), -abs(c)))
        pred = B - sp * np.arange(n)
        matched = [t for t in ticks if np.min(np.abs(pred - t)) <= 2.5]
        a = -(vals[1] - vals[0]) / sp; b = vals[0] - a * B          # value = a*row + b
        resid = 0.0
        if len(matched) >= 2:
            idx = [int(np.argmin(np.abs(pred - t))) for t in matched]
            resid = float(np.max(np.abs(a * np.array(matched) + b - vals[idx])))
        xmin, xmax = p["xlim"]
        rng = np.random.default_rng(0)
        leg = legend_box(im, fr)
        for name, color in p["curves"]:
            xpxs = [L + (x - xmin) / (xmax - xmin) * (R - L) for x in p["xs"]]
            ys, how = curve_by_segments(im, COL[color], fr, xpxs, rng, leg)
            for x, ypx, hw, xp_ in zip(p["xs"], ys, how, xpxs):
                out.append(dict(figure=p["fig"], panel=p["panel"], curve=name, Pmax_dBm=x,
                                E_paper_J=round(float(a * ypx + b), 1) if np.isfinite(ypx) else np.nan,
                                y_resolution_J=round(abs(a), 2), method=hw,
                                calib_resid_J=round(float(resid), 2), src=str(p["src"]),
                                x_px=round(xp_, 1), frame="%d,%d,%d,%d" % tuple(int(v) for v in fr),
                                a=a, b=b))
        # a curve not found at some Pmax is hidden under a curve drawn later (legend order =
        # plotting order). The occluder is the later curve around whose point the hidden
        # curve's colour still peeks out (markers differ in shape); take its value, flag it.
        rows = [r for r in out if r["figure"] == p["fig"] and r["panel"] == p["panel"]]
        names = [c[0] for c in p["curves"]]; colors = dict(p["curves"])
        win = int(0.03 * (B - T)) + 6
        for r in rows:
            if np.isfinite(r["E_paper_J"]):
                continue
            xp = int(round(L + (r["Pmax_dBm"] - xmin) / (xmax - xmin) * (R - L)))
            best = None
            for later in names[names.index(r["curve"]) + 1:]:
                cand = [q for q in rows if q["curve"] == later and q["Pmax_dBm"] == r["Pmax_dBm"]
                        and np.isfinite(q["E_paper_J"]) and not q["method"].startswith("occluded")]
                if not cand:
                    continue
                yp = int(round((cand[0]["E_paper_J"] - b) / a))
                sub = im[max(yp - win, 0):yp + win + 1, max(xp - win, 0):xp + win + 1]
                n = int((np.sqrt(((sub - np.array(COL[colors[r["curve"]]])) ** 2).sum(2)) < 70).sum())
                if best is None or n > best[0]:
                    best = (n, later, cand[0]["E_paper_J"])
            if best and best[0] >= 3:
                r["E_paper_J"] = best[2]; r["method"] = f"occluded_by_{best[1]}"
        if debug:
            print(p["fig"], p["panel"], "frame", [int(v) for v in fr], "tick spacing %.1f px" % sp,
                  "matched %d/%d ticks" % (len(matched), n), "J/px=%.2f" % abs(a), "resid=%.1f J" % resid, "legend", leg)
    return out


if __name__ == "__main__":
    from panels import PANELS
    import csv
    res = run(PANELS, debug="-v" in sys.argv)
    with open(os.path.join(HERE, "paper_values.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0].keys())); w.writeheader(); w.writerows(res)
    print(f"{len(res)} digitised points -> paper_values.csv")
