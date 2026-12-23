"""Write jobs/jobs.txt: one command-line argument set per simulation point.
Each figure of Sec. V maps to a set of points; identical points are run once."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT]
from config.params import (PMAX_SWEEP_FULL as PF, PMAX_SWEEP_FIG6 as P6, E0_FIG3, E0_FIG4, D_FIG8, E0_FIG9)

jobs = []
def add(fig, sc, pq, pm, E0=0.2, D=20e6, am="cutting_plane", extra=""):
    jobs.append((fig, f"--scenario {sc} --pq {pq} --amethod {am} --pmax {pm} --E0 {E0} --D {D:.0f}{extra}"))

for E0, fig in ((E0_FIG3, "fig3"), (E0_FIG4, "fig4")):          # Fig. 3/4 + Table II (Fig. 2 layout)
    for pq in ("seqps", "pspsca", "altpq", "aqsca"):
        for pm in PF: add(fig, "case1_diff", pq, pm, E0)
for sc in ("case1_id", "case1_diff", "case2_id", "case2_diff", "case3_id", "case3_diff"):  # Fig. 6
    for pq in ("pspsca", "aqsca"):
        for pm in P6: add("fig6", sc, pq, pm)
for sc in ("case1_id", "case1_diff", "case3_id", "case3_diff"):  # Fig. 7
    for am in ("cutting_plane", "relaxation"):
        for pm in PF: add("fig7", sc, "aqsca", pm, am=am)
for sc in ("case1_diff", "case2_diff", "case3_diff"):            # Fig. 8 / Fig. 9
    for D in D_FIG8:
        for pm in PF: add("fig8", sc, "aqsca", pm, D=D)
    for E0 in E0_FIG9:
        for pm in PF: add("fig9", sc, "aqsca", pm, E0=E0)
for pm in PF:                                                     # ablation: eq.(42) as printed
    add("ablation_eq42", "case1_diff", "aqsca", pm, extra=" --eq42_sign 1")

seen, uniq = set(), []
for fig, a in jobs:
    if a not in seen:
        seen.add(a); uniq.append(a)
os.makedirs(os.path.join(ROOT, "jobs"), exist_ok=True)
with open(os.path.join(ROOT, "jobs", "jobs.txt"), "w") as f:
    f.write("\n".join(uniq) + "\n")
print(f"{len(jobs)} figure points -> {len(uniq)} unique jobs")
