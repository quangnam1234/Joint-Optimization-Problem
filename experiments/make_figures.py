"""Build figures/ and results/tables/ from results/raw/*.json (read-only on raw results)."""
import glob, json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "src")]
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from config.params import PMAX_SWEEP_FULL as PF, PMAX_SWEEP_FIG6 as P6
from uavdc.scenarios import get_scenario

RAW = os.path.join(ROOT, "results", "raw")
FIG = os.path.join(ROOT, "figures")
TAB = os.path.join(ROOT, "results", "tables")
os.makedirs(FIG, exist_ok=True); os.makedirs(TAB, exist_ok=True)

# fixed categorical order (slot 1..4) + marker as secondary encoding
STY = {
    "pspsca": dict(color="#257de0", marker="o", mfc="none", label="PSPSCA algorithm"),
    "aqsca": dict(color="#f47230", marker=">", mfc="none", label="AQSCA algorithm"),
    "seqps": dict(color="#00b894", marker="x", label="sequential pattern search"),
    "altpq": dict(color="#f2a600", marker="s", mfc="none", label="alternate P Q"),
    "cutting_plane": dict(color="#257de0", marker="o", mfc="none", label="JAPQ algorithm"),
    "relaxation": dict(color="#f47230", marker=">", mfc="none", label="relaxation of A"),
}
SER3 = [dict(color="#257de0", marker="o", mfc="none"), dict(color="#f47230", marker="s", mfc="none"),
        dict(color="#00b894", marker=">", mfc="none")]
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.color": "#e3e3e3", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#888", "lines.linewidth": 1.6, "lines.markersize": 7,
                     "legend.fontsize": 8, "legend.framealpha": 0.95})

rows = []
for f in sorted(glob.glob(os.path.join(RAW, "*.json"))):
    r = json.load(open(f))
    a = r["args"]
    rows.append(dict(job_id=r["job_id"], scenario=a["scenario"], pq=a["pq"], amethod=a["amethod"],
                     pmax=a["pmax"], E0=a["E0"], D=a["D"], eq42_sign=a["eq42_sign"], E=r["E"], EF=r["EF"],
                     EH=r["EH"], feasible=r["feasible"], runtime_s=r["runtime_s"], japq_iters=r["japq_iters"],
                     p1_dBm=r["model"]["p1_dBm"], src_hash=r["src_hash"]))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(TAB, "all_results.csv"), index=False)
print(f"{len(df)} results, src_hash values: {sorted(df.src_hash.unique())}, infeasible: {int((~df.feasible).sum())}")


def sel(**kw):
    d = df[(df.eq42_sign < 0)]
    kw.setdefault("amethod", "cutting_plane"); kw.setdefault("E0", 0.2); kw.setdefault("D", 20e6)
    for k, v in kw.items():
        d = d[np.isclose(d[k], v)] if isinstance(v, float) else d[d[k] == v]
    return d.sort_values("pmax")


def line(ax, d, sty, **extra):
    if len(d):
        ax.plot(d.pmax, d.E, **{**sty, **extra})


def save(fig, name):
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=200)
    plt.close(fig)


def xlab(ax):
    ax.set_xlabel("Maximum transmission power for sensors $P^{max}$ (dBm)")
    ax.set_ylabel("Minimized energy consumption of UAV (J)")


# ---------- Fig. 3 / Fig. 4 ----------
for E0, name in ((0.2, "fig3_E0_0.2J"), (0.5, "fig4_E0_0.5J")):
    fig, ax = plt.subplots(figsize=(5, 4))
    for pq in ("pspsca", "aqsca", "seqps", "altpq"):
        line(ax, sel(scenario="case1_diff", pq=pq, E0=E0), STY[pq])
    ax.set_xticks(PF); xlab(ax); ax.legend(loc="upper left")
    ax.set_title(f"UAV energy vs $P^{{max}}$, four P,Q algorithms, $E_0$={E0} J (Fig. 2 layout)", fontsize=8)
    save(fig, name)

# ---------- Table II (runtimes, E0 = 0.2 J, Fig. 2 layout) ----------
t2 = {}
for pq, lbl in (("aqsca", "AQSCA algorithm"), ("pspsca", "PSPSCA algorithm"), ("seqps", "Sequential pattern search")):
    d = sel(scenario="case1_diff", pq=pq)
    t2[lbl] = {f"{int(p)} dBm": v for p, v in zip(d.pmax, d.runtime_s)}
paper_t2 = {"AQSCA algorithm": [27.7014, 27.1998, 23.8580, 26.2842, 26.6149, 26.5604],
            "PSPSCA algorithm": [110.0013, 2658.9, 2654.8, 4923.9, 4923.6, 5357.4],
            "Sequential pattern search": [658.4714, 2321.4, 13340, 4699.7, 4954.9, 4729.5]}
T = pd.DataFrame(t2).T
for k, v in paper_t2.items():
    T.loc[k + " (paper)"] = v
T.round(2).to_csv(os.path.join(TAB, "table2_runtime_seconds.csv"))
print(T.round(1).to_string())

# (comparison with the paper values: see experiments/make_error_tables.py)

# ---------- Fig. 6 ----------
fig, axs = plt.subplots(3, 2, figsize=(8, 9))
for ax, (sc, cap) in zip(axs.ravel(), [("case1_id", "(a) Case 1, identical"), ("case1_diff", "(b) Case 1, different"),
                                       ("case2_id", "(c) Case 2, identical"), ("case2_diff", "(d) Case 2, different"),
                                       ("case3_id", "(e) Case 3, identical"), ("case3_diff", "(f) Case 3, different")]):
    for pq in ("pspsca", "aqsca"):
        d = sel(scenario=sc, pq=pq); d = d[d.pmax.isin(P6)]
        line(ax, d, STY[pq])
    ax.set_xticks(P6); ax.set_title(cap + " start/endpoints", fontsize=9); xlab(ax)
    ax.xaxis.label.set_size(7); ax.yaxis.label.set_size(7); ax.legend()
save(fig, "fig6_aqsca_vs_pspsca")

# ---------- Fig. 7 ----------
fig, axs = plt.subplots(2, 2, figsize=(8, 6.5))
for ax, (sc, cap) in zip(axs.ravel(), [("case1_id", "(a) Case 1, identical"), ("case1_diff", "(b) Case 1, different"),
                                       ("case3_id", "(c) Case 3, identical"), ("case3_diff", "(d) Case 3, different")]):
    for am in ("cutting_plane", "relaxation"):
        line(ax, sel(scenario=sc, pq="aqsca", amethod=am), STY[am])
    ax.set_xticks(PF); ax.set_title(cap + " start/endpoints", fontsize=9); xlab(ax)
    ax.xaxis.label.set_size(7); ax.yaxis.label.set_size(7); ax.legend()
save(fig, "fig7_cutting_plane_vs_relaxation")


# ---------- Fig. 8 / Fig. 9 (trajectory at Pmax = 25 dBm + energy vs Pmax) ----------
def traj_and_energy(var, values, labels, name, traj_pmax=25):
    fig, axs = plt.subplots(3, 2, figsize=(8.5, 10))
    for row, sc in enumerate(("case1_diff", "case2_diff", "case3_diff")):
        W, s, e = get_scenario(sc)
        axT, axE = axs[row]
        axT.plot(*np.array([s, e]).T, "*", color="#d03030", ms=11, label="Start/end points", ls="none")
        axT.plot(*W.T, "o", mfc="none", color="#555", ms=6, label="Sensor nodes", ls="none")
        for v, lb, st in zip(values, labels, SER3):
            d = sel(scenario=sc, pq="aqsca", **{var: v})
            line(axE, d, {**st, "label": lb})
            dd = d[np.isclose(d.pmax, traj_pmax)]
            if len(dd):
                r = json.load(open(os.path.join(RAW, dd.job_id.iloc[0] + ".json")))
                pts = np.vstack([s, np.array(r["Q"]), e])
                axT.plot(pts[:, 0], pts[:, 1], "-", color=st["color"], marker=st["marker"], mfc="none",
                         ms=5, lw=1.2, label=f"UAV trajectory ({lb})")
        axT.set_aspect("equal", adjustable="datalim"); axT.set_xlabel("x (m)"); axT.set_ylabel("y (m)")
        axT.legend(fontsize=6, loc="best"); axT.set_title(f"({'ace'[row]}) Case {row+1}, trajectory ($P^{{max}}$={traj_pmax} dBm)", fontsize=9)
        axE.set_xticks(PF); xlab(axE); axE.xaxis.label.set_size(7); axE.yaxis.label.set_size(7); axE.legend()
        axE.set_title(f"({'bdf'[row]}) Case {row+1}, optimized energy consumption", fontsize=9)
    save(fig, name)


traj_and_energy("D", [20e6, 40e6, 80e6], ["D = 20 Mbits", "D = 40 Mbits", "D = 80 Mbits"], "fig8_data_size")
traj_and_energy("E0", [0.5, 0.2, 0.05], ["E0 = 0.5 J", "E0 = 0.2 J", "E0 = 0.05 J"], "fig9_energy_budget")

# ---------- extra: eq. (42) printed vs corrected sign ----------
d1 = sel(scenario="case1_diff", pq="aqsca")
d2 = df[(df.eq42_sign > 0) & (df.scenario == "case1_diff")].sort_values("pmax")
if len(d2):
    fig, ax = plt.subplots(figsize=(5, 3.6))
    line(ax, d1, {**STY["aqsca"], "label": "AQSCA, eq. (42) corrected sign (used)"})
    line(ax, d2, {**STY["pspsca"], "label": "AQSCA, eq. (42) as printed"})
    ax.set_xticks(PF); xlab(ax); ax.legend(); ax.set_title("Ablation: sign of the quadratic term in eq. (42)", fontsize=8)
    save(fig, "extra_eq42_sign_ablation")
    pd.concat([d1.assign(variant="corrected"), d2.assign(variant="printed")])[
        ["variant", "pmax", "E", "feasible", "runtime_s"]].to_csv(os.path.join(TAB, "eq42_ablation.csv"), index=False)
print("figures written to", FIG)
