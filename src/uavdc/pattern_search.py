"""Generalised pattern search (GPS), mirroring MATLAB `patternsearch` defaults:
positive basis 2N (+-e_i), opportunistic poll in consecutive order, mesh
expansion x2 after a successful poll, contraction x0.5 after an unsuccessful
one, stop when the mesh size < MeshTolerance. Bound constraints are handled by
skipping poll points outside the box (the +-e_i directions span the tangent
cone of a box, as in MATLAB's GPS for bound constraints).
"""
import numpy as np


def pattern_search(fun, x0, lb, ub, mesh0=1.0, expansion=2.0, contraction=0.5,
                   mesh_tol=1e-6, max_iter=None, max_fevals=None, log=None):
    x = np.array(x0, float)
    n = x.size
    lb = np.broadcast_to(np.asarray(lb, float), (n,))
    ub = np.broadcast_to(np.asarray(ub, float), (n,))
    max_iter = max_iter or 100 * n
    max_fevals = max_fevals or 2000 * n
    fx = fun(x)
    nfev, it, mesh = 1, 0, mesh0
    dirs = np.vstack([np.eye(n), -np.eye(n)])
    while mesh >= mesh_tol and it < max_iter and nfev < max_fevals:
        it += 1
        success = False
        for d in dirs:
            y = x + mesh * d
            if np.any(y < lb - 1e-15) or np.any(y > ub + 1e-15):
                continue
            fy = fun(y); nfev += 1
            if fy < fx:
                x, fx, success = y, fy, True
                break
        mesh = mesh * expansion if success else mesh * contraction
        if log and it % 10 == 0:
            log(f"  PS it={it} nfev={nfev} mesh={mesh:.2e} f={fx:.4f}")
    return x, fx, {"iterations": it, "fevals": nfev, "final_mesh": mesh}
