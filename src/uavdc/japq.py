"""Algorithm 1 (JAPQ): alternate the serving order A (Sec. III) and (P, Q) (Sec. IV)."""
import time
import numpy as np

from config import params as C
from .system_model import Model
from .order_opt import cutting_plane_order, relaxation_order
from .pq_solvers import Solvers

PQ_METHODS = ("pspsca", "aqsca", "seqps", "altpq")
A_METHODS = ("cutting_plane", "relaxation")


def japq(prm, W, start, end, pq="aqsca", a_method="cutting_plane", log=print, eq42_sign=-1.0):
    t0 = time.perf_counter()
    m = Model(prm)
    S = Solvers(m)
    order_fn = cutting_plane_order if a_method == "cutting_plane" else relaxation_order
    pq_fn = {"pspsca": S.pspsca, "aqsca": lambda *a, **k: S.aqsca(*a, eq42_sign=eq42_sign, **k),
             "seqps": S.seq_pattern, "altpq": S.alternate_pq}[pq]
    N = len(W)
    # Initialise P[0] = P~max, Q[0] = sensor positions (hover above each sensor)
    Qh = W.copy()            # hover point of sensor n (indexed by sensor)
    hist = []
    seen = set()
    order = None
    for i in range(1, C.JAPQ_MAX_ITER + 1):
        # --- A step: order of the current hovering points (Sec. III) ---
        new_order = order_fn(Qh, start, end)
        key = tuple(int(v) for v in new_order)
        if order is not None and (key == tuple(order) or key in seen):
            log(f"[JAPQ] it={i}: serving order unchanged/repeated -> converged")
            break
        seen.add(key)
        order = np.array(key)
        # --- (P,Q) step for the given order (Sec. IV) ---
        Wo = W[order]
        tp = time.perf_counter()
        P, Q, info = pq_fn(Wo, start, end, log=log)
        E, EF, EH = m.uav_energy(Wo, P, Q, start, end)
        feas, Es = m.check_feasible(Wo, P, Q)
        hist.append({"iter": i, "order": order.tolist(), "E": E, "EF": EF, "EH": EH,
                     "feasible": feas, "pq_time": time.perf_counter() - tp, "pq_info": info})
        log(f"[JAPQ] it={i} E={E:.3f} (fly {EF:.1f}, hover {EH:.1f}) feas={feas} "
            f"t_pq={hist[-1]['pq_time']:.1f}s")
        Qh = np.empty_like(W); Qh[order] = Q
        Pn = np.empty(N); Pn[order] = P
        if len(hist) >= 2 and abs(hist[-2]["E"] - E) <= 1e-9 * E:
            log(f"[JAPQ] it={i}: energy unchanged -> converged")
            break
    last = hist[-1]
    order = np.array(last["order"])
    Q_ord = Qh[order]; P_ord = Pn[order]
    return {
        "E": last["E"], "EF": last["EF"], "EH": last["EH"], "feasible": last["feasible"],
        "order": last["order"], "Q": Q_ord.tolist(), "P": P_ord.tolist(),
        "P_dBm": (10 * np.log10(P_ord / 1e-3)).tolist(),
        "sensor_energy": m.sensor_energy(P_ord, np.sum((Q_ord - W[order]) ** 2, axis=1)).tolist(),
        "japq_iters": len(hist), "history": hist,
        "runtime_s": time.perf_counter() - t0,
        "model": {"p1_W": m.p1, "p1_dBm": 10 * np.log10(m.p1 / 1e-3), "Ptilde_W": m.Pt,
                  "l0": m.l0, "y1": m.y1},
    }
