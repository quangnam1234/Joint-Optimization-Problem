"""Simulation parameters of Wang et al., IEEE IoT-J 9(13), 2022 (Table I + Sec. V).

Every value below is copied from Table I / Sec. V-A of the paper unless the
comment says "ASSUMPTION" (the paper does not report it).
"""
from dataclasses import dataclass, replace


def dbm_to_w(dbm: float) -> float:
    return 1e-3 * 10.0 ** (dbm / 10.0)


@dataclass(frozen=True)
class SystemParams:
    H: float = 100.0            # UAV altitude [m]                      (Table I)
    Pmax_dBm: float = 25.0      # sensor power limit [dBm]              (Table I)
    E0: float = 0.2             # sensor energy budget [J]              (Table I)
    sigma2_dBm: float = -110.0  # noise power [dBm]                     (Table I)
    B: float = 1e6              # bandwidth [Hz]                        (Table I)
    beta0: float = 1e-6         # channel power gain at 1 m             (Table I, -60 dB)
    D: float = 20e6             # data per sensor [bit]  -> Table I says 20 Mbits.
                                #   Sec. V-A text says 6 Mbits; 20 Mbits is the value that
                                #   reproduces Fig. 3 (knee at p(1)=19.98 dBm, plateau 4.2e4 J).
    PF: float = 161.5225        # flying power [W]                      (Table I)
    PH: float = 168.4842        # hovering power [W]                    (Table I)
    V: float = 18.2951          # flying speed [m/s]                    (Table I)

    @property
    def Pmax(self) -> float:
        return dbm_to_w(self.Pmax_dBm)

    @property
    def sigma2(self) -> float:
        return dbm_to_w(self.sigma2_dBm)

    def with_(self, **kw) -> "SystemParams":
        return replace(self, **kw)


DEFAULT = SystemParams()

# Sweeps used in the figures of Sec. V
PMAX_SWEEP_FULL = [15, 17, 19, 21, 23, 25]   # Fig. 3, 4, 7, 8, 9 x-axis (dBm)
PMAX_SWEEP_FIG6 = [15, 17, 19, 21]           # Fig. 6 x-axis (dBm)
E0_FIG3, E0_FIG4 = 0.2, 0.5
D_FIG8 = [20e6, 40e6, 80e6]
E0_FIG9 = [0.5, 0.2, 0.05]

# ---------------------------------------------------------------------------
# Algorithm settings. The paper does not report any of these -> ASSUMPTIONS.
# ---------------------------------------------------------------------------
SCA_MAX_ITER = 100          # inner SCA loop of (25) / (40)
SCA_REL_TOL = 1e-6          # stop when |J_k - J_{k-1}| / J_k < tol
JAPQ_MAX_ITER = 20          # outer loop of Algorithm 1
ALT_PQ_MAX_ITER = 50        # "alternate P,Q" benchmark
# Pattern search: MATLAB patternsearch defaults (GPS positive basis 2N,
# InitialMeshSize=1, expansion 2, contraction 0.5, MeshTolerance=1e-6,
# opportunistic poll), applied to the normalised variable x = p / P~max in
# [X_LB, 1] with start x0 = 1 (i.e. P^(0) = P~max).
PS_INIT_MESH = 1.0
PS_EXPANSION = 2.0
PS_CONTRACTION = 0.5
PS_MESH_TOL = 1e-6
PS_X_LB = 1e-3
PS_MAX_ITER_PER_VAR = 100   # MATLAB: MaxIterations = 100*nvars
SEQ_PS_MAX_SWEEPS = 1000    # sequential pattern search: cyclic sweeps over p_n until a sweep improves < SEQ_PS_REL_TOL (cap only as a safeguard)
SEQ_PS_REL_TOL = 1e-6
# AQSCA: g~ (not a CVX/DCP atom) is represented in CVXPY as the max of its
# tangent lines (exact at the linearisation point y^[k], hence exact at SCA
# convergence). Tangent points are placed adaptively so that the max relative
# error of the piecewise-linear model is <= AQSCA_CUT_RTOL.
AQSCA_N_CUTS = 200
AQSCA_CUT_RTOL = 2e-4
AQSCA_CUT_MAX_STEP = 0.01
