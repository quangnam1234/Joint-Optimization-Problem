"""System model of Sec. II and the closed-form quantities of Sec. IV.

Equation numbers refer to Wang et al., IEEE IoT-J 9(13), 2022.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import lambertw

LN2 = np.log(2.0)


class Model:
    def __init__(self, prm):
        self.prm = prm
        self.H2 = prm.H ** 2
        self.sigma2 = prm.sigma2
        self.Pmax = prm.Pmax
        self.kappa = prm.D * LN2 / (prm.E0 * prm.B)      # p*kappa = pD ln2 /(E0 B)
        self.p1 = self._solve_p1()                        # (18)
        self.Pt = min(self.p1, self.Pmax)                 # P~max, before (19)
        self.l0_sq = prm.beta0 * prm.E0 * prm.B / (self.sigma2 * prm.D * LN2) - self.H2
        self.l0 = np.sqrt(self.l0_sq)                     # after (30)
        self.cy = self.sigma2 * prm.D * LN2 / (prm.beta0 * prm.E0 * prm.B)   # (33): y = cy*(d^2+H^2)
        self.y1 = self.cy * self.H2                       # Algorithm 3, line 1
        self.hover_coef = prm.PH * prm.D / prm.B          # P^H D / B in (15a)
        self.fly_coef = prm.PF / prm.V                    # P^F / V in (15a)

    # ---------------- (4), (6), (7) ----------------
    def snr(self, p, d2):
        return p * self.prm.beta0 / (self.sigma2 * (d2 + self.H2))

    def rate(self, p, d2):
        return self.prm.B * np.log2(1.0 + self.snr(p, d2))

    def upload_time(self, p, d2):
        return self.prm.D / self.rate(p, d2)

    def sensor_energy(self, p, d2):
        return p * self.upload_time(p, d2)

    # ---------------- (16)-(18), (20) ----------------
    def ltilde(self, p):
        p = np.asarray(p, float)
        with np.errstate(over="ignore"):
            return p * self.prm.beta0 / (self.sigma2 * np.expm1(p * self.kappa)) - self.H2

    def l(self, p):
        return np.sqrt(np.maximum(self.ltilde(p), 0.0))

    def _solve_p1(self):
        hi = 1.0
        while self.ltilde(hi) > 0:
            hi *= 2
        return brentq(lambda p: float(self.ltilde(p)), 1e-15, hi, xtol=1e-16, rtol=1e-14)

    # ---------------- (33), (35): l^{-1} via Lambert W_{-1} ----------------
    def y_of_d2(self, d2):
        return self.cy * (np.asarray(d2, float) + self.H2)

    def linv(self, d):
        """p such that l(p) = d (exact, eq. (35)); valid for 0 <= d < l0."""
        d2 = np.asarray(d, float) ** 2
        y = self.y_of_d2(d2)
        w = np.real(lambertw(-y * np.exp(-y), k=-1))
        return -w / self.kappa - self.sigma2 * (d2 + self.H2) / self.prm.beta0

    def lemma1_power(self, d):
        """Lemma 1 / Algorithm 3 line 9: p* = min(l^{-1}(d), P~max)."""
        return np.minimum(self.linv(d), self.Pt)

    # ---------------- (9)-(11) ----------------
    def path_length(self, Q, start, end):
        pts = np.vstack([start, Q, end])
        return float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))

    def uav_energy(self, Wo, P, Q, start, end):
        """E_UAV for hover points Q (in visiting order) serving sensors Wo (same order)."""
        d2 = np.sum((Q - Wo) ** 2, axis=1)
        EF = self.fly_coef * self.path_length(Q, start, end)
        EH = self.prm.PH * float(np.sum(self.upload_time(P, d2)))
        return EF + EH, EF, EH

    def check_feasible(self, Wo, P, Q, rtol=1e-6):
        d2 = np.sum((Q - Wo) ** 2, axis=1)
        Es = self.sensor_energy(P, d2)
        return bool(np.all(P <= self.Pmax * (1 + rtol)) and np.all(P > 0)
                    and np.all(Es <= self.prm.E0 * (1 + 1e-4))), Es


# ---------------- Lemma 2: g(y), eq. (32), and its derivatives ----------------
def g_and_derivs(y):
    """g(y) = 1/log2((y - ln y + ln(y - ln y))/y) and g', g''."""
    y = np.asarray(y, float)
    s = y - np.log(y); s1 = 1 - 1 / y; s2 = 1 / y ** 2
    N = -np.log(y) + np.log(s); N1 = -1 / y + s1 / s; N2 = 1 / y ** 2 + (s2 * s - s1 ** 2) / s ** 2
    u = 1 + N / y; u1 = N1 / y - N / y ** 2; u2 = N2 / y - 2 * N1 / y ** 2 + 2 * N / y ** 3
    L = np.log(u); L1 = u1 / u; L2 = u2 / u - (u1 / u) ** 2
    g = LN2 / L
    g1 = -LN2 * L1 / L ** 2
    g2 = LN2 * (2 * L1 ** 2 / L ** 3 - L2 / L ** 2)
    return g, g1, g2


def g_exact(y):
    """Exact counterpart of g before the W_{-1} approximation, eq. (36)."""
    y = np.asarray(y, float)
    w = np.real(lambertw(-y * np.exp(-y), k=-1))
    return 1.0 / np.log2(-w / y)


def inflection_y0():
    """y0 = arg g''(y) = 0 (g is concave on (0,y0), convex on (y0,1))."""
    return brentq(lambda t: float(g_and_derivs(t)[2]), 0.01, 0.9, xtol=1e-14)


# ---------------- f~(x) of (23) used by PSPSCA ----------------
def ftilde_and_deriv(x, a, b):
    """f~(x) = 1/log2(1 + a/(x+b)) and df~/dx (concave, increasing in x)."""
    L = np.log1p(a / (x + b))
    f = LN2 / L
    df = LN2 * a / ((x + b) * (x + b + a) * L ** 2)
    return f, df
