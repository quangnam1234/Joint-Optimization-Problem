"""Sec. III: optimisation of the serving order A for given hovering points Q.

* cutting_plane_order : TSP solved exactly by the Cutting-Plane method
  (integer program with degree constraints, subtour-elimination cuts added
  iteratively until the solution is one tour - the same scheme as MATLAB's
  intlinprog TSP example). Different start/end points are handled with the
  dummy node of Sec. III (distance 0 to start and end, infinite to sensors).
* relaxation_order    : the "relaxation of A" benchmark of Sec. V-C. The
  layered formulation (14) is relaxed to continuous variables, solved as an
  LP, and the relaxed association matrix A is rounded to a permutation.
"""
import itertools
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds, linear_sum_assignment
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components


def _edges(n_nodes, forbidden):
    return [(i, j) for i, j in itertools.combinations(range(n_nodes), 2)
            if (i, j) not in forbidden]


def cutting_plane_order(Q, start, end, return_info=False):
    """Return the visiting order (permutation of 0..N-1) of the hover points Q."""
    Q = np.asarray(Q, float)
    N = len(Q)
    same = np.allclose(start, end)
    if N == 1:
        return (np.array([0]), {"cuts": 0, "rounds": 0}) if return_info else np.array([0])
    # node indices: 0..N-1 hover points, N = start(=end if same), N+1 = end, N+2 = dummy
    if same:
        pts = np.vstack([Q, start]); n_nodes = N + 1; forbidden = set()
    else:
        pts = np.vstack([Q, start, end, [np.nan, np.nan]]); n_nodes = N + 3
        dummy = N + 2
        forbidden = {(i, dummy) for i in range(N)} | {(N, N + 1)}
    E = _edges(n_nodes, forbidden)
    cost = np.empty(len(E))
    for k, (i, j) in enumerate(E):
        cost[k] = 0.0 if (not same and j == N + 2) else np.linalg.norm(pts[i] - pts[j])
    A_deg = lil_matrix((n_nodes, len(E)))
    for k, (i, j) in enumerate(E):
        A_deg[i, k] = 1; A_deg[j, k] = 1
    cons = [LinearConstraint(csr_matrix(A_deg), 2, 2)]
    cuts = []
    rounds = 0
    while True:
        rounds += 1
        res = milp(cost, constraints=cons + cuts, integrality=np.ones(len(E)),
                   bounds=Bounds(0, 1), options={"disp": False})
        if res.x is None:
            raise RuntimeError("TSP MILP failed: " + res.message)
        x = np.round(res.x).astype(int)
        sel = [E[k] for k in range(len(E)) if x[k] == 1]
        G = lil_matrix((n_nodes, n_nodes))
        for i, j in sel:
            G[i, j] = 1; G[j, i] = 1
        ncomp, lab = connected_components(csr_matrix(G), directed=False)
        if ncomp == 1:
            break
        for c in range(ncomp):              # one DFJ cut per subtour
            S = set(np.nonzero(lab == c)[0])
            row = np.zeros(len(E))
            for k, (i, j) in enumerate(E):
                if i in S and j in S:
                    row[k] = 1
            cuts.append(LinearConstraint(row[None, :], -np.inf, len(S) - 1))
    # walk the tour from the start node
    nbr = {v: [] for v in range(n_nodes)}
    for i, j in sel:
        nbr[i].append(j); nbr[j].append(i)
    s_node = N
    prev, cur = s_node, None
    first = [v for v in nbr[s_node] if v < N]
    cur = first[0]
    order = []
    while cur < N:
        order.append(cur)
        nxt = [v for v in nbr[cur] if v != prev]
        prev, cur = cur, nxt[0]
    order = np.array(order)
    if not same and cur != N + 1:      # walked towards the wrong terminal (cannot happen)
        raise RuntimeError("tour does not end at the end point")
    if same:   # identical start/end: both directions have equal length, keep the first
        pass
    assert sorted(order.tolist()) == list(range(N))
    return (order, {"cuts": len(cuts), "rounds": rounds}) if return_info else order


def relaxation_order(Q, start, end, return_info=False):
    """LP relaxation of the layered formulation (14) + rounding of A."""
    Q = np.asarray(Q, float)
    N = len(Q)
    if N == 1:
        return np.array([0])
    w0 = np.linalg.norm(Q - start, axis=1)           # w_{0n}
    wE = np.linalg.norm(Q - end, axis=1)             # w_{m0}
    Wmn = np.linalg.norm(Q[:, None, :] - Q[None, :, :], axis=2)
    # variable layout: x1[n] (N) | xk[k=2..N][m][n] ((N-1)*N*N) | xE[m] (N)
    nk = N - 1
    off_k = N
    off_E = N + nk * N * N
    nv = off_E + N
    idx1 = lambda n: n
    idxk = lambda k, m, n: off_k + ((k - 2) * N + m) * N + n
    idxE = lambda m: off_E + m
    c = np.zeros(nv)
    c[:N] = w0
    for k in range(2, N + 1):
        c[idxk(k, 0, 0):idxk(k, N - 1, N - 1) + 1] = Wmn.ravel()
    c[off_E:] = wE
    ub = np.ones(nv)
    for k in range(2, N + 1):           # no self-loops m -> m
        for m in range(N):
            ub[idxk(k, m, m)] = 0
    rows, rhs_eq = [], []
    def new_row():
        r = np.zeros(nv); rows.append(r); return r
    # (14c) one edge per inner step, (14d), (14e)
    for k in range(2, N + 1):
        r = new_row(); r[idxk(k, 0, 0):idxk(k, N - 1, N - 1) + 1] = 1; rhs_eq.append(1)
    r = new_row(); r[:N] = 1; rhs_eq.append(1)
    r = new_row(); r[off_E:] = 1; rhs_eq.append(1)
    # (14g): x1[n] = sum_p x2[n,p]
    for n in range(N):
        r = new_row(); r[idx1(n)] = 1
        for p in range(N): r[idxk(2, n, p)] -= 1
        rhs_eq.append(0)
    # (14f): sum_m xk[m,n] = sum_p x_{k+1}[n,p], k=2..N-1
    for k in range(2, N):
        for n in range(N):
            r = new_row()
            for m in range(N): r[idxk(k, m, n)] += 1
            for p in range(N): r[idxk(k + 1, n, p)] -= 1
            rhs_eq.append(0)
    # (14h): sum_m xN[m,n] = xE[n]
    for n in range(N):
        r = new_row()
        for m in range(N): r[idxk(N, m, n)] += 1
        r[idxE(n)] -= 1
        rhs_eq.append(0)
    # constraint C2 of (12): each sensor served exactly once: sum_t a_nt = 1,
    # with a_n1 = x1[n], a_nt = sum_m x_t[m,n] (t>=2)
    for n in range(N):
        r = new_row(); r[idx1(n)] = 1
        for k in range(2, N + 1):
            for m in range(N): r[idxk(k, m, n)] += 1
        rhs_eq.append(1)
    A_eq = csr_matrix(np.array(rows)); b_eq = np.array(rhs_eq, float)
    # (14i): sum_{k=2..N} sum_n xk[m,n] <= 1
    A_ub = lil_matrix((N, nv))
    for m in range(N):
        for k in range(2, N + 1):
            for n in range(N): A_ub[m, idxk(k, m, n)] = 1
    res = linprog(c, A_ub=csr_matrix(A_ub), b_ub=np.ones(N), A_eq=A_eq, b_eq=b_eq,
                  bounds=np.c_[np.zeros(nv), ub], method="highs")
    if res.status != 0:
        raise RuntimeError("relaxed LP failed: " + res.message)
    x = res.x
    A = np.zeros((N, N))                # relaxed association a_{n t}
    A[:, 0] = x[:N]
    for k in range(2, N + 1):
        A[:, k - 1] = x[idxk(k, 0, 0):idxk(k, N - 1, N - 1) + 1].reshape(N, N).sum(axis=0)
    # rounding: nearest permutation matrix (max sum of a_{nt}) - ASSUMPTION (rule not given)
    rr, cc = linear_sum_assignment(-A)
    order = np.empty(N, int)
    order[cc] = rr                      # slot t is served by sensor order[t]
    frac = float(np.mean((A > 1e-6) & (A < 1 - 1e-6)))
    return (order, {"lp_obj": res.fun, "frac_entries": frac}) if return_info else order
