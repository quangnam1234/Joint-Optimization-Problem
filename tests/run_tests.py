"""Self-checks of the reproduction. Run:  .venv/bin/python tests/run_tests.py"""
import itertools, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "src")]
import numpy as np
from config.params import DEFAULT
from uavdc.system_model import Model, g_and_derivs, g_exact, inflection_y0, ftilde_and_deriv
from uavdc.order_opt import cutting_plane_order, relaxation_order
from uavdc.pattern_search import pattern_search
from uavdc.pq_solvers import Solvers

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")


def test_model():
    m = Model(DEFAULT)
    p1_dbm = 10 * np.log10(m.p1 / 1e-3)
    check("p(1) solves l~(p)=0, eq.(18)", abs(m.ltilde(m.p1)) < 1e-6, f"p1={m.p1:.5f} W = {p1_dbm:.3f} dBm")
    check("P~max = min(p1, Pmax)", m.Pt == min(m.p1, m.Pmax))
    p = np.linspace(1e-4, m.p1, 400)
    check("l~(p) decreasing in p (Sec. IV text after (16))", np.all(np.diff(m.ltilde(p)) < 0))
    check("l0 = lim_{p->0} l(p)", abs(m.l(1e-12) - m.l0) < 1e-3 * m.l0, f"l0={m.l0:.2f} m")
    d = np.linspace(0, 0.98 * m.l0, 50)
    check("l(l^{-1}(d)) = d (eq. 35, Lambert W_-1)", np.allclose(m.l(m.linv(d)), d, atol=1e-5))
    # sensor energy equals E0 on the boundary ||q-w|| = l(p)
    pp = m.linv(d[1:]); Es = m.sensor_energy(pp, d[1:] ** 2)
    check("p*T = E0 on the boundary (constraint (12f) active)", np.allclose(Es, DEFAULT.E0, rtol=1e-8))
    check("y(l0) = 1", abs(m.y_of_d2(m.l0 ** 2) - 1) < 1e-12, f"y1={m.y1:.4e}")


def test_ftilde_concave():
    x = np.linspace(0, 1.4e6, 2000); a = DEFAULT.Pmax * DEFAULT.beta0 / DEFAULT.sigma2
    f, df = ftilde_and_deriv(x, a, DEFAULT.H ** 2)
    check("f~(x) of (23) concave and increasing", np.all(np.diff(f, 2) <= 1e-12) and np.all(df > 0))
    h = 1.0; fd = (ftilde_and_deriv(5e4 + h, a, 1e4)[0] - ftilde_and_deriv(5e4 - h, a, 1e4)[0]) / 2 / h
    check("f~' analytic = finite difference", abs(fd - ftilde_and_deriv(5e4, a, 1e4)[1]) < 1e-6 * abs(fd))


def test_g():
    y0 = inflection_y0()
    check("g increasing on (0,1)", np.all(g_and_derivs(np.linspace(0.003, 0.99, 3000))[1] > 0), f"y0={y0:.5f}")
    for yy in (0.0069, 0.05, 0.2, 0.5, 0.9):
        err = g_and_derivs(yy)[0] / g_exact(yy) - 1
        print(f"      Lemma 2 approx. rel. error at y={yy}: {100*err:+.2f}%")
    h = 1e-6; yy = 0.05
    g, g1, g2 = g_and_derivs(yy)
    check("g', g'' analytic = finite difference",
          abs((g_and_derivs(yy + h)[0] - g_and_derivs(yy - h)[0]) / 2 / h - g1) < 1e-5 and
          abs((g_and_derivs(yy + h)[1] - g_and_derivs(yy - h)[1]) / 2 / h - g2) < 1e-4)


def test_eq42_sign():
    """SCA conditions for g~ of (42): (i) g~ >= g, (ii) g~(yk)=g(yk), (iii) g~'(yk)=g'(yk), + convexity."""
    y0 = inflection_y0()
    for sign, lbl in ((+1.0, "printed  (+g''/2)"), (-1.0, "corrected(-g''/2)")):
        ok_ub, ok_cvx = True, True
        for yk in (0.0069, 0.02, 0.05, 0.1):
            Y = np.linspace(1e-3, 0.98, 6000)
            gt = Solvers.gtilde_value(Y, yk, eq42_sign=sign)
            ok_ub &= bool(np.all(gt >= g_and_derivs(Y)[0] - 1e-12))
            Yr = Y[Y >= yk]; g2k = g_and_derivs(yk)[2]
            ok_cvx &= bool(np.all(g_and_derivs(Yr)[2] + sign * g2k >= -1e-9))
        exp = sign < 0
        check(f"eq.(42) {lbl}: global upper bound={ok_ub}, convex={ok_cvx}",
              (ok_ub and ok_cvx) == exp, "(expected: only the corrected sign satisfies them)")
    # (41): convex & non-decreasing (needed for convexity of (40) in q)
    yk = 0.3
    Y = np.linspace(1e-3, 0.98, 6000); gt = Solvers.gtilde_value(Y, yk)
    check("eq.(41) g~ convex and non-decreasing", np.all(np.diff(gt) >= -1e-12) and np.all(np.diff(gt, 2) >= -1e-9))
    # the tangent cuts reproduce g~ (exactly at yk, closely elsewhere)
    S, I = Solvers.gtilde_cuts(0.02)
    Y = np.linspace(0.0069, 0.9, 3000)
    approx = np.max(S[None] * Y[:, None] + I[None], axis=1)
    rel = np.max(np.abs(approx / Solvers.gtilde_value(Y, 0.02) - 1))
    check("tangent-cut model of g~ accurate (<0.1%)", rel < 1e-3, f"max rel err={rel:.2e}")


def brute_order(Q, s, e):
    best, bo = np.inf, None
    for perm in itertools.permutations(range(len(Q))):
        pts = np.vstack([s, Q[list(perm)], e])
        L = np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))
        if L < best - 1e-9: best, bo = L, perm
    return best


def plen(Q, o, s, e):
    pts = np.vstack([s, Q[o], e]); return np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))


def test_tsp():
    rng = np.random.default_rng(0)
    ok_cp, ok_rx = True, True
    for trial in range(6):
        Q = rng.uniform(-500, 500, (7, 2))
        for s, e in (((-500, -500), (-500, -500)), ((-500, -500), (500, -500))):
            s, e = np.array(s, float), np.array(e, float)
            opt = brute_order(Q, s, e)
            o = cutting_plane_order(Q, s, e)
            ok_cp &= abs(plen(Q, o, s, e) - opt) < 1e-6
            r = relaxation_order(Q, s, e)
            ok_rx &= sorted(r.tolist()) == list(range(7)) and plen(Q, r, s, e) >= opt - 1e-6
    check("Cutting-Plane TSP = brute-force optimum (N=7, 12 instances)", ok_cp)
    check("relaxation of A returns a valid permutation, never shorter than optimum", ok_rx)


def test_pattern_search():
    f = lambda x: float(np.sum((x - np.array([0.3, 0.7, 0.55])) ** 2))
    x, fx, inf = pattern_search(f, np.ones(3), 1e-3, 1.0)
    check("pattern search converges on a box-constrained quadratic", np.allclose(x, [0.3, 0.7, 0.55], atol=1e-5),
          f"fevals={inf['fevals']}")


if __name__ == "__main__":
    test_model(); test_ftilde_concave(); test_g(); test_eq42_sign(); test_tsp(); test_pattern_search()
    print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
    sys.exit(0 if all(RESULTS) else 1)
