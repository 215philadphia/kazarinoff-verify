"""Shared numerics for the Kazarinoff paper (numerical evidence only, not part of the proof).

Simplex S = V_0..V_n in R^n, point P = sum_i w_i V_i (w barycentric). The distance from P to the
facet opposite V_i is r_i = w_i H_i, with H_i the height from V_i. So the ratio
    rho(P) = sum_i |P - V_i| / sum_i w_i H_i
is quasiconvex in w; its minimum over S is found exactly by Dinkelbach iteration, where each step
minimizes the convex function sum_i |P - V_i| - lam * sum_i w_i H_i (a second-order cone program).
"""
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

R2 = 2.0 * np.sqrt(2.0)


def heights(V):
    """H_i = distance from V_i to the affine hull of the other vertices (any dimension)."""
    V = np.asarray(V, float)
    H = np.empty(len(V))
    for i in range(len(V)):
        F = np.delete(V, i, axis=0)
        B = (F[1:] - F[0]).T
        q, _ = np.linalg.qr(B)
        d = V[i] - F[0]
        H[i] = np.linalg.norm(d - q @ (q.T @ d))
    return H


def ratio_at(V, w, H=None):
    H = heights(V) if H is None else H
    P = w @ V
    return np.linalg.norm(V - P, axis=1).sum() / (w @ H)


def _convex_min(V, H, lam):
    w = cp.Variable(len(V))
    P = V.T @ w
    obj = sum(cp.norm(P - V[i]) for i in range(len(V))) - lam * (H @ w)
    pr = cp.Problem(cp.Minimize(obj), [w >= 0, cp.sum(w) == 1])
    try:
        pr.solve(solver=cp.CLARABEL)
    except cp.error.SolverError:
        pass
    if w.value is None:
        pr.solve(solver=cp.SCS, eps=1e-10, max_iters=200000)
    if w.value is None:
        raise RuntimeError("convex solver failed")
    return pr.value, np.clip(w.value, 0, None) / np.clip(w.value, 0, None).sum()


def exact_min_ratio(V, tol=1e-11, maxit=40):
    """Exact minimum of the ratio over the simplex (Dinkelbach + SOCP). Returns (ratio, w)."""
    V = np.asarray(V, float); H = heights(V)
    w = np.full(len(V), 1.0 / len(V)); lam = ratio_at(V, w, H)
    for _ in range(maxit):
        val, wn = _convex_min(V, H, lam)
        lam_new = ratio_at(V, wn, H)
        if lam_new > lam - tol:
            break
        lam, w = lam_new, wn
    return lam, w


def fast_min_ratio(V, H=None, multistart=False):
    """Quick local minimum of the ratio (SLSQP from the centroid); used inside searches only.
    Search results are re-checked with exact_min_ratio before they are reported."""
    V = np.asarray(V, float); H = heights(V) if H is None else H
    n = len(V)
    f = lambda w: ratio_at(V, w, H)
    best = None
    starts = [np.full(n, 1.0 / n)] + ([np.eye(n)[i] * 0.6 + 0.4 / n for i in range(n)] if multistart else [])
    for w0 in starts:
        r = minimize(f, w0, method='SLSQP', bounds=[(0, 1)] * n,
                     constraints=[{'type': 'eq', 'fun': lambda w: w.sum() - 1}],
                     options={'ftol': 1e-12, 'maxiter': 300})
        if best is None or r.fun < best[0]:
            best = (r.fun, np.clip(r.x, 0, None))
    return best


# ---------- 3D shapes ----------
def shape_from_params(p):
    """Normalized tetrahedron: V1=(0,0,0), V2=(1,0,0), V3=(x3,y3,0), V4=(x4,y4,z4)."""
    x3, y3, x4, y4, z4 = p
    return np.array([[0, 0, 0], [1, 0, 0], [x3, abs(y3), 0], [x4, y4, abs(z4)]], float)


def vol(V):
    return abs(np.linalg.det((V[1:] - V[0]).T)) / 6.0


def diam(V):
    return max(np.linalg.norm(V[i] - V[j]) for i in range(4) for j in range(i + 1, 4))


PAIRS = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]


def _dist_point_line(Pt, A, B):
    d = B - A
    return np.linalg.norm(np.cross(Pt - A, d)) / np.linalg.norm(d)


def crit_T(V, H):
    return max(np.linalg.norm(V[a] - V[b]) + np.linalg.norm(V[k] - V[m]) for (a, b), (k, m) in PAIRS) >= R2 * H.max()


def crit_C(V, H):
    return any(H[i] >= R2 * np.delete(H, i).max() for i in range(4))


def crit_M(V, H):
    for (a, b), (k, m) in PAIRS:
        for (p, q), (s, t) in [((a, b), (k, m)), ((k, m), (a, b))]:
            eps = np.linalg.norm(V[s] - V[t])
            if _dist_point_line((V[s] + V[t]) / 2, V[p], V[q]) >= (1 + R2) * eps:
                return True
    return False


def crit_S(V, H):
    for a in range(4):
        for b in range(a + 1, 4):
            others = [k for k in range(4) if k not in (a, b)]
            if all(np.sqrt(2) * (H[a] - H[k]) >= np.linalg.norm(V[a] - V[k]) and
                   np.sqrt(2) * (H[b] - H[k]) >= np.linalg.norm(V[b] - V[k]) for k in others):
                return True
    return False


def _bary(V, P):
    A = np.vstack([V.T, np.ones(4)])
    return np.linalg.solve(A, np.append(P, 1.0))


def crit_ED2(V, H, grid=41):
    """Theorem 4.1 evaluated on a grid of E in ab, F in km (floating point; evidence only)."""
    s = np.linspace(0, 1, grid)
    Ainv = np.linalg.inv(np.vstack([V.T, np.ones(4)]))
    D = lambda P: (Ainv @ np.append(P, 1.0)) @ H
    def g(P):
        return np.linalg.norm(V - P, axis=1).sum() - R2 * D(P)
    for (a, b), (k, m) in PAIRS:
        ok = True
        for u in s:
            E = (1 - u) * V[a] + u * V[b]; gE = g(E); DE = D(E)
            for v in s:
                F = (1 - v) * V[k] + v * V[m]; gF = g(F); DF = D(F)
                sE = sum((E - V[i]) @ (F - E) / np.linalg.norm(E - V[i]) for i in (k, m)) - R2 * (DF - DE)
                sF = sum((F - V[i]) @ (E - F) / np.linalg.norm(F - V[i]) for i in (a, b)) - R2 * (DE - DF)
                # min over t in [0,1] of max(gE + t sE, gF + (1-t) sF)
                cands = [0.0, 1.0]
                den = sE + sF
                if abs(den) > 1e-15:
                    t = (gF + sF - gE) / den
                    if 0 < t < 1:
                        cands.append(t)
                val = min(max(gE + t * sE, gF + (1 - t) * sF) for t in cands)
                if val < 0:
                    ok = False; break
            if not ok:
                break
        if ok:
            return True
    return False


def random_tetra(rng):
    """Four i.i.d. standard Gaussian points in R^3."""
    return rng.standard_normal((4, 3))
