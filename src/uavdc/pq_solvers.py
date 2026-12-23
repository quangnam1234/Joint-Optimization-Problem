"""Sec. IV: joint optimisation of hovering points Q and powers P for a given
serving order. All solvers receive `Wo` = sensor positions already sorted in
the serving order (row t = sensor n_t) and return (P, Q, info).

* sca_Q_given_P   : problem (21) solved by SCA, i.e. repeatedly solving the
                    convex problem (25) (CVX in the paper -> CVXPY + Clarabel).
* pspsca          : Algorithm 2 (pattern search over P, SCA over Q).
* seq_pattern     : benchmark "sequential pattern search" (pattern search on
                    each p_n in turn).
* alternate_pq    : benchmark "alternate P, Q".
* aqsca           : Algorithm 3 (Lemma 1 + Lemma 2 + SCA with (41)/(42)).
"""
import time
import numpy as np
import cvxpy as cp

from config import params as C
from .system_model import g_and_derivs, inflection_y0, ftilde_and_deriv
from .pattern_search import pattern_search

SOLVER = "CLARABEL"
_Y0 = inflection_y0()
Y_CAP = 0.99
OBJ_SCALE = 1e-4   # objective scaling for the conic solver only
LS = 100.0         # length unit inside the conic problems (100 m) for conditioning


# =====================================================================
# Problem (25): convex SCA subproblem of PSPSCA, built once per N (DPP)
# =====================================================================
class _Prob25:
    def __init__(self, N, model):
        m = model
        self.Q = cp.Variable((N, 2))
        self.u = cp.Variable(N)                       # u_t >= ||q_t - w_t||^2
        self.W = cp.Parameter((N, 2))
        self.s = cp.Parameter(2)
        self.e = cp.Parameter(2)
        self.c0 = cp.Parameter(N)                     # f(x0) - f'(x0) x0
        self.c1 = cp.Parameter(N, nonneg=True)        # f'(x0)  (>0)
        self.lim = cp.Parameter(N, nonneg=True)       # l(p_t^(r))
        pts = cp.vstack([cp.reshape(self.s, (1, 2), order="C"), self.Q,
                         cp.reshape(self.e, (1, 2), order="C")])
        path = cp.sum(cp.norm(pts[1:] - pts[:-1], 2, axis=1))
        hover = cp.sum(self.c0 + cp.multiply(self.c1, self.u))
        obj = m.fly_coef * LS * path + m.hover_coef * hover       # = xi in (25a)-(25b)
        cons = [cp.sum(cp.square(self.Q - self.W), axis=1) <= self.u,
                cp.norm(self.Q - self.W, 2, axis=1) <= self.lim]  # (25c)
        self.prob = cp.Problem(cp.Minimize(OBJ_SCALE * obj), cons)

    def solve(self):
        self.prob.solve(solver=SOLVER)
        if self.Q.value is None:
            raise RuntimeError("problem (25) failed: " + str(self.prob.status))
        return LS * np.array(self.Q.value)


def _true_obj_given_P(model, Wo, P, Q, start, end):
    return model.uav_energy(Wo, P, Q, start, end)[0]


class Solvers:
    def __init__(self, model):
        self.m = model
        self._p25 = {}
        self._p40 = {}

    # ---------------- (21) by SCA with (25) ----------------
    def sca_Q_given_P(self, Wo, P, start, end, Q_init=None):
        m = self.m
        N = len(Wo)
        if N not in self._p25:
            self._p25[N] = _Prob25(N, m)
        pr = self._p25[N]
        pr.W.value = Wo / LS; pr.s.value = start / LS; pr.e.value = end / LS
        lim = m.l(P)
        pr.lim.value = lim / LS
        a = P * m.prm.beta0 / m.sigma2
        Q = Wo.copy() if Q_init is None else Q_init.copy()      # Q[0] = (w_n1..w_nN)
        J = _true_obj_given_P(m, Wo, P, Q, start, end)
        hist = [J]
        for k in range(C.SCA_MAX_ITER):
            x0 = np.sum((Q - Wo) ** 2, axis=1)
            f0, df0 = ftilde_and_deriv(x0, a, m.H2)              # (23)-(24)
            pr.c0.value = f0 - df0 * x0
            pr.c1.value = df0 * LS ** 2
            Qn = pr.solve()
            # keep strictly feasible w.r.t. numerical tolerance of the solver
            dv = Qn - Wo; dn = np.linalg.norm(dv, axis=1)
            over = dn > lim
            if np.any(over):
                Qn[over] = Wo[over] + dv[over] * (lim[over] / np.maximum(dn[over], 1e-300))[:, None]
            Jn = _true_obj_given_P(m, Wo, P, Qn, start, end)
            hist.append(Jn)
            Q = Qn
            if abs(J - Jn) <= C.SCA_REL_TOL * abs(Jn):
                J = Jn
                break
            J = Jn
        return Q, J, len(hist) - 1

    # ---------------- Algorithm 2: PSPSCA ----------------
    def pspsca(self, Wo, start, end, log=None):
        m = self.m
        N = len(Wo)
        cache = {}
        nsca = [0]

        def J_of_x(x):
            P = x * m.Pt
            Q, J, it = self.sca_Q_given_P(Wo, P, start, end)
            nsca[0] += it
            cache["last"] = (P, Q)
            return J

        x0 = np.ones(N)                                         # P^(0) = P~max
        x, fx, psinfo = pattern_search(J_of_x, x0, C.PS_X_LB, 1.0, mesh0=C.PS_INIT_MESH,
                                       expansion=C.PS_EXPANSION, contraction=C.PS_CONTRACTION,
                                       mesh_tol=C.PS_MESH_TOL,
                                       max_iter=C.PS_MAX_ITER_PER_VAR * N, log=log)
        P = x * m.Pt
        Q, J, _ = self.sca_Q_given_P(Wo, P, start, end)
        psinfo["sca_iters_total"] = nsca[0]
        return P, Q, psinfo

    # ---------------- benchmark: sequential pattern search ----------------
    def seq_pattern(self, Wo, start, end, log=None):
        m = self.m
        N = len(Wo)
        x = np.ones(N)
        nsca = [0]

        def J_full(xx):
            Q, J, it = self.sca_Q_given_P(Wo, xx * m.Pt, start, end)
            nsca[0] += it
            return J

        fx = J_full(x)
        sweeps, fev = 0, 1
        for sweeps in range(1, C.SEQ_PS_MAX_SWEEPS + 1):
            f_start = fx
            for n in range(N):
                def J1(z, n=n):
                    xx = x.copy(); xx[n] = z[0]
                    return J_full(xx)
                z, fz, inf = pattern_search(J1, [x[n]], C.PS_X_LB, 1.0, mesh0=C.PS_INIT_MESH,
                                            expansion=C.PS_EXPANSION, contraction=C.PS_CONTRACTION,
                                            mesh_tol=C.PS_MESH_TOL, max_iter=C.PS_MAX_ITER_PER_VAR)
                fev += inf["fevals"]
                if fz < fx:
                    x[n] = z[0]; fx = fz
            if log:
                log(f"  seqPS sweep={sweeps} f={fx:.4f} fevals={fev}")
            if f_start - fx <= C.SEQ_PS_REL_TOL * abs(fx):
                break
        P = x * m.Pt
        Q, J, _ = self.sca_Q_given_P(Wo, P, start, end)
        return P, Q, {"sweeps": sweeps, "fevals": fev, "sca_iters_total": nsca[0]}

    # ---------------- benchmark: alternate P, Q ----------------
    def alternate_pq(self, Wo, start, end, log=None):
        m = self.m
        P = np.full(len(Wo), m.Pt)                              # P^(0) = P~max
        Jprev = np.inf
        for it in range(1, C.ALT_PQ_MAX_ITER + 1):
            Q, J, _ = self.sca_Q_given_P(Wo, P, start, end)     # Q-step: problem (21)
            d = np.linalg.norm(Q - Wo, axis=1)
            P = m.lemma1_power(d)                               # P-step: largest feasible p_n
            J = _true_obj_given_P(m, Wo, P, Q, start, end)
            if abs(Jprev - J) <= C.SCA_REL_TOL * abs(J):
                break
            Jprev = J
        return P, Q, {"iterations": it}

    # =================================================================
    # Algorithm 3: AQSCA
    # =================================================================
    def _prob40(self, N):
        if N in self._p40:
            return self._p40[N]
        m = self.m
        K = 1 + C.AQSCA_N_CUTS
        Q = cp.Variable((N, 2)); u = cp.Variable(N); xi = cp.Variable(N)
        W = cp.Parameter((N, 2)); s = cp.Parameter(2); e = cp.Parameter(2)
        A = cp.Parameter((N, K), nonneg=True)   # slopes of the supporting lines of g~ (in y)
        Bc = cp.Parameter((N, K))               # intercepts
        pts = cp.vstack([cp.reshape(s, (1, 2), order="C"), Q, cp.reshape(e, (1, 2), order="C")])
        path = cp.sum(cp.norm(pts[1:] - pts[:-1], 2, axis=1))
        y = (m.cy * LS ** 2) * u + m.cy * m.H2                 # y_t(q_t), eq. (33), u in (100 m)^2
        Ymat = cp.reshape(y, (N, 1), order="C") @ np.ones((1, K))
        cons = [cp.sum(cp.square(Q - W), axis=1) <= u,
                cp.norm(Q - W, 2, axis=1) <= m.l0 / LS * (1 - 1e-9),        # (40c)
                cp.reshape(xi, (N, 1), order="C") @ np.ones((1, K)) >= cp.multiply(A, Ymat) + Bc]
        prob = cp.Problem(cp.Minimize(OBJ_SCALE * (m.fly_coef * LS * path + m.hover_coef * cp.sum(xi))), cons)
        self._p40[N] = (prob, Q, W, s, e, A, Bc, K)
        return self._p40[N]

    @staticmethod
    def gtilde_cuts(yk, eq42_sign=-1.0, convex_whole=False):
        """Supporting lines (slope, intercept) of g~(y; yk), eqs. (41)/(42).

        g~ = tangent of g at yk for y < yk, and h(y) for y >= yk where
          (41) yk >= y0 : h = g
          (42) yk <  y0 : h = g + s * g''(yk)/2 * (y - yk)^2
        The printed (42) has s = +1; s = -1 is the sign for which the three SCA
        conditions hold (see tests/run_tests.py and README). g~ is convex and
        non-decreasing, hence it equals the max of its tangent lines.
        convex_whole=True gives the cuts of g itself on [yk,1) (Problem (39), y1>=y0).
        """
        gk, g1k, g2k = g_and_derivs(yk)
        c = 0.0 if (convex_whole or yk >= _Y0) else eq42_sign * g2k / 2.0
        ys, y = [], yk
        while y < Y_CAP:          # adaptive tangent points: error ~ h'' dy^2 / 8 <= rtol*h
            g, _, g2 = g_and_derivs(y)
            h = g + c * (y - yk) ** 2
            h2 = abs(g2 + 2 * c) + 1e-12
            y = min(y + min(np.sqrt(8 * C.AQSCA_CUT_RTOL * h / h2), C.AQSCA_CUT_MAX_STEP), Y_CAP)
            ys.append(y)
        ys = np.array(ys)
        K = C.AQSCA_N_CUTS
        if ys.size > K:
            ys = ys[np.unique(np.round(np.linspace(0, ys.size - 1, K)).astype(int))]
        g, g1, _ = g_and_derivs(ys)
        h = g + c * (ys - yk) ** 2
        h1 = g1 + 2 * c * (ys - yk)
        slopes = np.concatenate([[g1k], h1])
        inter = np.concatenate([[gk - g1k * yk], h - h1 * ys])
        pad = K + 1 - slopes.size            # fixed shape for the DPP problem
        if pad > 0:
            slopes = np.concatenate([slopes, np.repeat(slopes[:1], pad)])
            inter = np.concatenate([inter, np.repeat(inter[:1], pad)])
        return slopes, inter

    @staticmethod
    def gtilde_value(y, yk, eq42_sign=-1.0):
        gk, g1k, g2k = g_and_derivs(yk)
        c = 0.0 if yk >= _Y0 else eq42_sign * g2k / 2.0
        y = np.asarray(y, float)
        return np.where(y < yk, g1k * (y - yk) + gk, g_and_derivs(y)[0] + c * (y - yk) ** 2)

    def _surrogate_obj(self, Wo, Q, start, end):
        """objective of (39): flying energy + P^H D/B sum g(y_t)."""
        m = self.m
        y = m.y_of_d2(np.sum((Q - Wo) ** 2, axis=1))
        return m.fly_coef * m.path_length(Q, start, end) + m.hover_coef * float(np.sum(g_and_derivs(y)[0]))

    def aqsca(self, Wo, start, end, log=None, eq42_sign=-1.0):
        m = self.m
        N = len(Wo)
        prob, Qv, W, s, e, A, Bc, K = self._prob40(N)
        W.value = Wo / LS; s.value = start / LS; e.value = end / LS
        Q = Wo.copy()                                        # Q[0]
        whole = m.y1 >= _Y0                                  # Algorithm 3, line 2
        Jsur = self._surrogate_obj(Wo, Q, start, end)
        it = 0
        for it in range(1, (1 if whole else C.SCA_MAX_ITER) + 1):
            yk = m.y_of_d2(np.sum((Q - Wo) ** 2, axis=1))
            S = np.empty((N, K)); I = np.empty((N, K))
            for t in range(N):
                S[t], I[t] = self.gtilde_cuts(m.y1 if whole else yk[t], eq42_sign, convex_whole=whole)
            A.value = np.maximum(S, 0.0); Bc.value = I
            prob.solve(solver=SOLVER)
            if Qv.value is None:
                raise RuntimeError("problem (40) failed: " + str(prob.status))
            Qn = LS * np.array(Qv.value)
            Jn = self._surrogate_obj(Wo, Qn, start, end)
            Q = Qn
            if abs(Jsur - Jn) <= C.SCA_REL_TOL * abs(Jn):
                Jsur = Jn
                break
            Jsur = Jn
        d = np.minimum(np.linalg.norm(Q - Wo, axis=1), m.l0 * (1 - 1e-9))
        P = m.lemma1_power(d)                                # Algorithm 3, line 9
        return P, Q, {"sca_iters": it, "surrogate_obj": Jsur, "y1_ge_y0": bool(whole)}
