"""Error tables: reproduced energies vs. values digitised from the paper's figures.

Inputs : results/raw/*.json (reproduction, read-only), paper_digitized/paper_values.csv
Outputs: results/tables/error_vs_paper_all_points.csv  (one row per figure point)
         results/tables/error_vs_paper_summary.csv     (one row per figure panel / curve)
         results/tables/error_vs_paper_by_figure.csv   (one row per figure)

Digitisation uncertainty of a paper value: unc_J = 2 px * (J per px of that panel) + axis-calibration
residual. A point is "within tolerance" if |E_repro - E_paper| <= max(unc_J, 5% of E_paper).
E_hover_above_J: trivially feasible reference solution (UAV hovers right above every sensor,
P = P~max, Cutting-Plane order); any optimised JAPQ result should not exceed it (not given for
the "relaxation of A" curve, whose serving order is not the optimal one).
"""
import glob, json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "src")]
import numpy as np
import pandas as pd
from config.params import DEFAULT
from uavdc.system_model import Model
from uavdc.scenarios import get_scenario
from uavdc.order_opt import cutting_plane_order

TAB = os.path.join(ROOT, "results", "tables")
pv = pd.read_csv(os.path.join(ROOT, "paper_digitized", "paper_values.csv"))

rows = []
for f in glob.glob(os.path.join(ROOT, "results", "raw", "*.json")):
    r = json.load(open(f)); a = r["args"]
    if a["eq42_sign"] > 0:
        continue
    rows.append(dict(scenario=a["scenario"], pq=a["pq"], amethod=a["amethod"], pmax=a["pmax"],
                     E0=a["E0"], D=a["D"], E_repro_J=r["E"], feasible=r["feasible"], job_id=r["job_id"]))
rep = pd.DataFrame(rows)

SC6 = dict(zip("abcdef", ["case1_id", "case1_diff", "case2_id", "case2_diff", "case3_id", "case3_diff"]))
SC7 = dict(zip("abcd", ["case1_id", "case1_diff", "case3_id", "case3_diff"]))
SC89 = {"b": "case1_diff", "d": "case2_diff", "f": "case3_diff"}
PQ = {"PSPSCA": "pspsca", "AQSCA": "aqsca", "seqPS": "seqps", "altPQ": "altpq"}


def key(fig, panel, curve):
    """(scenario, pq, amethod, E0, D) of the reproduction run that corresponds to a paper curve."""
    if fig in ("fig3", "fig4"):
        return "case1_diff", PQ[curve], "cutting_plane", 0.2 if fig == "fig3" else 0.5, 20e6
    if fig == "fig6":
        return SC6[panel], PQ[curve], "cutting_plane", 0.2, 20e6
    if fig == "fig7":
        return SC7[panel], "aqsca", "cutting_plane" if curve == "JAPQ" else "relaxation", 0.2, 20e6
    if fig == "fig8":
        return SC89[panel], "aqsca", "cutting_plane", 0.2, float(curve.split("=")[1].replace("Mb", "")) * 1e6
    if fig == "fig9":
        return SC89[panel], "aqsca", "cutting_plane", float(curve.split("=")[1].replace("J", "")), 20e6


_orders = {}
def hover_above(sc, pmax, E0, D):
    W, s, e = get_scenario(sc)
    if sc not in _orders:
        _orders[sc] = cutting_plane_order(W, s, e)
    o = _orders[sc]
    m = Model(DEFAULT.with_(Pmax_dBm=pmax, E0=E0, D=D))
    return m.uav_energy(W[o], np.full(len(W), m.Pt), W[o], s, e)[0]


out = []
for _, p in pv.iterrows():
    sc, pq, am, E0, D = key(p.figure, p.panel, p.curve)
    r = rep[(rep.scenario == sc) & (rep.pq == pq) & (rep.amethod == am) & np.isclose(rep.pmax, p.Pmax_dBm)
            & np.isclose(rep.E0, E0) & np.isclose(rep.D, D)]
    if len(r) != 1:
        raise RuntimeError(f"no unique reproduction result for {p.figure}{p.panel} {p.curve} {p.Pmax_dBm}")
    Er = float(r.E_repro_J.iloc[0])
    unc = 2 * p.y_resolution_J + p.calib_resid_J
    diff = Er - p.E_paper_J
    # the reference uses the optimal (Cutting-Plane) order -> not a valid bound for "relaxation of A"
    Eh = np.nan if p.curve == "relaxation" else hover_above(sc, p.Pmax_dBm, E0, D)
    out.append(dict(figure=p.figure, panel=p.panel, scenario=sc, curve=p.curve, Pmax_dBm=p.Pmax_dBm, E0_J=E0,
                    D_Mb=D / 1e6, E_paper_J=round(p.E_paper_J, 1), digitize_method=p.method,
                    digitize_unc_J=round(unc, 1), E_repro_J=round(Er, 1), diff_J=round(diff, 1),
                    err_pct=round(100 * diff / p.E_paper_J, 2),
                    within_tolerance=bool(abs(diff) <= max(unc, 0.05 * p.E_paper_J)),
                    E_hover_above_J=round(Eh, 1),
                    paper_above_hover_ref=bool(np.isfinite(Eh) and p.E_paper_J > Eh + unc),
                    repro_feasible=bool(r.feasible.iloc[0]), job_id=r.job_id.iloc[0]))
D_ = pd.DataFrame(out)
D_.to_csv(os.path.join(TAB, "error_vs_paper_all_points.csv"), index=False)

agg = dict(n_points=("err_pct", "size"), mean_abs_err_pct=("err_pct", lambda x: round(np.mean(np.abs(x)), 2)),
           max_abs_err_pct=("err_pct", lambda x: round(np.max(np.abs(x)), 2)),
           mean_err_pct=("err_pct", lambda x: round(np.mean(x), 2)),
           n_within_tolerance=("within_tolerance", "sum"), n_paper_above_hover_ref=("paper_above_hover_ref", "sum"))
S = D_.groupby(["figure", "panel", "scenario", "curve"], sort=False).agg(**agg).reset_index()
S.to_csv(os.path.join(TAB, "error_vs_paper_summary.csv"), index=False)
F = D_.groupby("figure", sort=False).agg(**agg).reset_index()
F.to_csv(os.path.join(TAB, "error_vs_paper_by_figure.csv"), index=False)
pd.set_option("display.width", 200)
print(F.to_string(index=False)); print(); print(S.to_string(index=False))
print(f"\nall points: {len(D_)}, within tolerance: {int(D_.within_tolerance.sum())}, "
      f"paper value above the hover-above-sensors reference: {int(D_.paper_above_hover_ref.sum())}")
