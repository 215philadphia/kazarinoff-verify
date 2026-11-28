"""Section 8 numerical evidence (not proof). Usage: python3 sec8_evidence.py <check> [seed]
checks: sharpness, adv4, edge, location
c(lam) = (1 + (lam/2)^(2/3))^(3/2); Theorem 8.2 says the sharp constant on edges of n-simplices is c(n-1).
Every reported minimum is recomputed with the exact solver (Dinkelbach + SOCP)."""
import sys, json, time
import numpy as np, cvxpy as cp
from scipy.optimize import minimize, minimize_scalar
from kazcore import *

check = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed); out = {"check": check, "seed": seed}; t0 = time.time()
c = lambda lam: (1 + (lam / 2) ** (2 / 3)) ** 1.5


def simplex_from(p, n):
    """V0 = 0, V1 = e1, remaining n-1 vertices free (n(n-1) parameters)."""
    V = np.zeros((n + 1, n)); V[1, 0] = 1.0; V[2:] = np.asarray(p).reshape(n - 1, n)
    return V


def nondeg(V):
    s = np.linalg.svd(V[1:] - V[0], compute_uv=False)
    return s.min() > 1e-6 * s.max()


if check == "sharpness":
    # (1) Lemma 8.1 constant is attained: min over triangles, P on side AB, of the planar ratio.
    def dline(P, X, Y):
        d = Y - X; return abs(d[0] * (P - X)[1] - d[1] * (P - X)[0]) / np.linalg.norm(d)
    def planar(v, lam):
        t, x, y = v; y = abs(y); t = min(max(t, 1e-9), 1 - 1e-9)
        A, B, P, X = np.zeros(2), np.array([1.0, 0]), np.array([t, 0.0]), np.array([x, y])
        return (1 + lam * np.linalg.norm(X - P)) / (dline(P, X, A) + dline(P, X, B))
    lem = []
    for lam in (1, 2, 3, 4, 5):
        best = min(minimize(planar, [rng.uniform(.05, .95), rng.uniform(-1, 2), rng.uniform(.05, 2)], args=(lam,),
                            method='Nelder-Mead', options={'xatol': 1e-11, 'fatol': 1e-13, 'maxiter': 5000}).fun for _ in range(60))
        lem.append({"lam": lam, "numeric_min": best, "c_lam": c(lam), "holds": bool(best >= c(lam) - 1e-7)})
    # (2) Theorem 8.2 sharpness: merged-vertex simplices with cluster spread eps, exact minimum over all P.
    sh = []
    for n in (3, 4, 5):
        k = n - 1; E = np.eye(k) - 1.0 / k; Qm, _ = np.linalg.qr(E.T); pts = E @ Qm[:, :k - 1]
        pts /= np.linalg.norm(pts[0])
        def build(h, eps):
            V = np.zeros((n + 1, n)); V[1, 0] = 1
            for j in range(k):
                V[2 + j, 0] = 0.5; V[2 + j, 1] = h; V[2 + j, 2:] = eps * pts[j]
            return V
        h = 0.5 * (2 / (n - 1)) ** (1 / 3)
        r_exact = exact_min_ratio(build(h, 1e-5))[0]
        sh.append({"n": n, "h_opt": h, "exact_min_eps_1e-5": r_exact, "c_n_minus_1": c(n - 1),
                   "shields_bound": (n + 1) / np.sqrt(2)})
    out.update(lemma81=lem, theorem82_sharpness=sh)

elif check == "adv4":
    # adversarial local searches for the smallest ratio over all 4-simplices and all P
    n = 4; mins = []; failed = 0
    def obj(p):
        V = simplex_from(p, n)
        return fast_min_ratio(V)[0] if nondeg(V) else 50.0
    for s in range(8):
        p0 = rng.standard_normal(n * (n - 1)) * 0.6 + 0.3
        r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 6000, 'xatol': 1e-9, 'fatol': 1e-12, 'adaptive': True})
        V = simplex_from(r.x, n)
        try:
            mins.append(exact_min_ratio(V)[0])
        except Exception:
            mins.append(float(r.fun)); failed += 1
    out.update(starts=8, minima=sorted(mins), best=min(mins), c3=c(3), below_c3=int(sum(m < c(3) - 1e-9 for m in mins)),
               exact_solver_failed=failed)

elif check == "edge":
    # P restricted to the edge V0V1: min over shapes and t of the ratio, n = 3..6
    res = []
    for n in (3, 4, 5, 6):
        def edge_min(V):
            H = heights(V)
            f = lambda t: ratio_at(V, np.r_[1 - t, t, np.zeros(n - 1)], H)
            return minimize_scalar(f, bounds=(1e-9, 1 - 1e-9), method='bounded', options={'xatol': 1e-12}).fun
        def obj(p):
            V = simplex_from(p, n)
            return edge_min(V) if nondeg(V) else 50.0
        best = 50
        for s in range(6):
            p0 = rng.standard_normal(n * (n - 1)) * 0.6 + 0.3
            r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-9, 'fatol': 1e-12, 'adaptive': True})
            best = min(best, r.fun)
        res.append({"n": n, "min_edge_ratio": best, "c_n_minus_1": c(n - 1), "holds": bool(best >= c(n - 1) - 1e-9)})
    out["rows"] = res

elif check == "location":
    # random 4-simplices (5 i.i.d. Gaussian points in R^4): where does the minimizer of sum R - c(3) sum r lie?
    names = {1: "vertex", 2: "edge", 3: "2-face", 4: "3-face", 5: "interior"}
    counts = {v: 0 for v in names.values()}; lam = c(3); N = 600; relaxed = 0; skipped = 0
    for _ in range(N):
        V = rng.standard_normal((5, 4)); H = heights(V)
        w = cp.Variable(5); P = V.T @ w
        pr = cp.Problem(cp.Minimize(sum(cp.norm(P - V[i]) for i in range(5)) - lam * (H @ w)), [w >= 0, cp.sum(w) == 1])
        try:
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
        except cp.error.SolverError:
            try:
                pr.solve(solver=cp.CLARABEL); relaxed += 1
            except cp.error.SolverError:
                try:
                    pr.solve(solver=cp.SCS, eps=1e-11, max_iters=200000); relaxed += 1
                except cp.error.SolverError:
                    skipped += 1; continue
        if w.value is None:
            skipped += 1; continue
        counts[names[int((w.value > 1e-6).sum())]] += 1
    out.update(samples=N, counts=counts, solves_at_relaxed_tolerance=relaxed, skipped_solver_failure=skipped)

out["seconds"] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
