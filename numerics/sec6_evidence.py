"""Section 6 numerical-evidence table and Remark 3.3 (evidence only, not part of the proof).

Usage: python3 sec6_evidence.py <check> [seed]
checks: remark33, coverage, adv_ed2, flat_tcm, flat_tcm_ed2, soundness, global, cert_gap
Random tetrahedra are four i.i.d. standard Gaussian points in R^3. Searches run over the
normalized 5-parameter shape space (V1=0, V2=e1) with Nelder-Mead from random starts.
Every reported minimum ratio is recomputed with the exact solver (Dinkelbach + SOCP).
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
from kazcore import *

check = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
rng = np.random.default_rng(seed)
out = {"check": check, "seed": seed}
t0 = time.time()


def rand_params(rng):
    return np.array([rng.uniform(0, 0.5), rng.uniform(0.05, 0.87), rng.uniform(0, 1),
                     rng.uniform(-0.87, 0.87), rng.uniform(0.05, 0.87)])


def valid(V):
    """Normalized shape: V1V2 is a longest edge (all edges <= 1) and non-degenerate."""
    return diam(V) <= 1 + 1e-12 and vol(V) > 1e-9


if check == "remark33":
    # Tetrahedra whose pair V3, V4 is separated by eps = 1e-3 along the normal of plane V1V2X,
    # versus the 2D limit: min over Q in triangle V1V2X of (R1 + R2 + 2 R_X) / (d(Q,XV2) + d(Q,XV1)).
    rows = []
    for X in [(0.5, 0.5), (0.5, 0.3), (0.3, 0.6), (0.7, 0.45)]:
        X3 = np.array([X[0], X[1], 0.0]); eps = 1e-3
        V = np.array([[0, 0, 0], [1, 0, 0], X3 + [0, 0, eps / 2], X3 - [0, 0, eps / 2]])
        r3d, _ = exact_min_ratio(V)
        A, B, Xp = np.zeros(2), np.array([1.0, 0]), np.array(X)
        def dl(Q, P1, P2):
            d = P2 - P1; return abs(d[0] * (Q - P1)[1] - d[1] * (Q - P1)[0]) / np.linalg.norm(d)
        def f(z):
            w = np.abs(z) / np.abs(z).sum(); Q = w[0] * A + w[1] * B + w[2] * Xp
            num = np.linalg.norm(Q - A) + np.linalg.norm(Q - B) + 2 * np.linalg.norm(Q - Xp)
            return num / (dl(Q, Xp, B) + dl(Q, Xp, A))
        r2d = min(minimize(f, z0, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14, 'maxiter': 20000}).fun
                  for z0 in [[1, 1, 1], [1, 1, 0.1], [2, 1, 0.5], [1, 2, 0.5]])
        rows.append({"X": X, "tetra_eps_1e-3": r3d, "limit_2d": r2d, "abs_diff": abs(r3d - r2d)})
    out["rows"] = rows

elif check == "coverage":
    N = 3000; cov = 0
    for _ in range(N):
        V = random_tetra(rng); cov += crit_ED2(V, heights(V))
    out.update(N=N, covered=cov, fraction=cov / N)

elif check == "adv_ed2":
    # smallest exact ratio among normalized shapes where ED2 fails (hard penalty if ED2 holds)
    def obj(p):
        V = shape_from_params(p)
        if not valid(V): return 10.0
        H = heights(V)
        if crit_ED2(V, H, grid=21): return 10.0
        return fast_min_ratio(V, H)[0]
    best = []
    for s in range(32):
        p0 = rand_params(rng)
        while obj(p0) >= 10: p0 = rand_params(rng)
        r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 600, 'xatol': 1e-9, 'fatol': 1e-12})
        V = shape_from_params(r.x); H = heights(V)
        if valid(V) and not crit_ED2(V, H, grid=41):
            best.append((exact_min_ratio(V)[0], r.x.tolist()))
    best.sort()
    out.update(starts=32, kept=len(best), min_ratio=best[0][0], params=best[0][1], frac_192_65=192 / 65,
               all_minima=[b[0] for b in best])

elif check in ("flat_tcm", "flat_tcm_ed2"):
    use_ed2 = check == "flat_tcm_ed2"
    def esc(V, H):
        e = not (crit_T(V, H) or crit_C(V, H) or crit_M(V, H))
        return e and (not crit_ED2(V, H, grid=21) if use_ed2 else True)
    def obj(p):
        V = shape_from_params(p)
        if not valid(V): return 1.0
        H = heights(V)
        return vol(V) / diam(V) ** 3 if esc(V, H) else 1.0
    best = []
    for s in range(32 if use_ed2 else 64):
        p0 = rand_params(rng); k = 0
        while obj(p0) >= 1.0 and k < 2000: p0 = rand_params(rng); k += 1
        if obj(p0) >= 1.0: continue
        r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 1500, 'xatol': 1e-10, 'fatol': 1e-14})
        V = shape_from_params(r.x); H = heights(V)
        if valid(V) and (not (crit_T(V, H) or crit_C(V, H) or crit_M(V, H))) and (not use_ed2 or not crit_ED2(V, H, grid=41)):
            best.append(vol(V) / diam(V) ** 3)
    best.sort()
    out.update(starts_kept=len(best), min_vol_over_diam3=best[0] if best else None, lemma54_bound=1 / 6367)

elif check == "soundness":
    # Shapes certified by T, C, M, S or ED2 must have exact minimum ratio >= 2*sqrt(2).
    shapes = [random_tetra(rng) for _ in range(300)]
    for _ in range(300):  # flattened shapes, where T, C, M matter
        V = random_tetra(rng); V[:, 2] *= 10 ** rng.uniform(-3, -0.5); shapes.append(V)
    rows = {"T": 0, "C": 0, "M": 0, "S": 0, "ED2": 0}; viol = 0; certified = 0; minr = 9
    for V in shapes:
        H = heights(V)
        cs = {"T": crit_T(V, H), "C": crit_C(V, H), "M": crit_M(V, H), "S": crit_S(V, H), "ED2": crit_ED2(V, H)}
        if any(cs.values()):
            certified += 1
            for k, v in cs.items(): rows[k] += v
            r = exact_min_ratio(V)[0]; minr = min(minr, r)
            if r < R2 - 1e-9: viol += 1
    out.update(shapes=len(shapes), certified=certified, by_criterion=rows, violations=viol, min_ratio_certified=minr)

elif check == "global":
    # Search for a counterexample to (*): minimize the exact ratio over normalized shapes.
    starts = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    def obj(p):
        V = shape_from_params(p)
        if not valid(V): return 10.0
        return fast_min_ratio(V)[0]
    mins = []
    for s in range(starts):
        p0 = rand_params(rng)
        while obj(p0) >= 10: p0 = rand_params(rng)
        r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 400, 'xatol': 1e-8, 'fatol': 1e-11})
        V = shape_from_params(r.x)
        mins.append(exact_min_ratio(V)[0] if valid(V) else 10.0)
    mins = np.array(mins)
    out.update(starts=starts, min_ratio=float(mins.min()), below_2sqrt2=int((mins < R2 - 1e-9).sum()),
               gap_to_2sqrt2=float(mins.min() - R2))

elif check == "cert_gap":
    # Exact certificate: u_i = (P* - V_i)/R_i at the exact minimizer P* of g = sum R_i - 2sqrt2 D.
    # Linear lower bound min_j m_j, m_j = sum_{i != j} (V_j - V_i).u_i - 2sqrt2 H_j, vs the exact min of g.
    import cvxpy as cp
    gaps = []; vertex_cases = 0; vertex_gaps = []
    for _ in range(300):
        V = random_tetra(rng); H = heights(V)
        w = cp.Variable(4); P = V.T @ w
        pr = cp.Problem(cp.Minimize(sum(cp.norm(P - V[i]) for i in range(4)) - R2 * (H @ w)), [w >= 0, cp.sum(w) == 1])
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-14, tol_gap_rel=1e-14, tol_feas=1e-14, tol_ktratio=1e-12, max_iter=500)
        Pst = V.T @ w.value
        Rv = np.linalg.norm(V - Pst, axis=1)
        if Rv.min() < 1e-6:
            # vertex minimizer P* = V_i: choose u_i in the unit ball to maximize min_j m_j (an SOCP)
            i0 = int(np.argmin(Rv)); Pv = V[i0]
            uo = {k: (Pv - V[k]) / np.linalg.norm(Pv - V[k]) for k in range(4) if k != i0}
            ui = cp.Variable(3); tt = cp.Variable()
            cons = [cp.norm(ui) <= 1]
            for j in range(4):
                mj = sum((V[j] - V[k]) @ uo[k] for k in uo if k != j) - R2 * H[j]
                if j != i0: mj = mj + (V[j] - V[i0]) @ ui
                cons.append(tt <= mj)
            cp.Problem(cp.Maximize(tt), cons).solve(solver=cp.CLARABEL)
            gv = np.linalg.norm(V - Pv, axis=1).sum() - R2 * H[i0]
            vertex_gaps.append(gv - tt.value); vertex_cases += 1; continue
        # active-set Newton refinement of P* on the face spanned by the support of w
        S = [i for i in range(4) if w.value[i] > 1e-9]
        gradD = np.linalg.inv(np.vstack([V.T, np.ones(4)]))[:, :3].T @ H
        Q, _ = np.linalg.qr((V[S[1:]] - V[S[0]]).T) if len(S) > 1 else (np.zeros((3, 0)), None)
        for _ in range(30):
            Rv = np.linalg.norm(V - Pst, axis=1); u = (Pst - V) / Rv[:, None]
            gr = u.sum(0) - R2 * gradD
            Hs = sum((np.eye(3) - np.outer(u[i], u[i])) / Rv[i] for i in range(4))
            if Q.shape[1] == 0: break
            step = Q @ np.linalg.lstsq(Q.T @ Hs @ Q, Q.T @ gr, rcond=None)[0]
            Pn = Pst - step
            wn = np.linalg.solve(np.vstack([V.T, np.ones(4)]), np.append(Pn, 1))
            Rn = np.linalg.norm(V - Pn, axis=1)
            if wn.min() < -1e-12 or Rn.min() < 1e-12: break
            grn = ((Pn - V) / Rn[:, None]).sum(0) - R2 * gradD
            if np.linalg.norm(Q.T @ grn) >= np.linalg.norm(Q.T @ gr): break
            Pst = Pn
            if np.linalg.norm(step) < 1e-15: break
        Rv = np.linalg.norm(V - Pst, axis=1)
        gval = Rv.sum() - R2 * (np.linalg.solve(np.vstack([V.T, np.ones(4)]), np.append(Pst, 1)) @ H)
        u = (Pst - V) / Rv[:, None]
        m = [sum((V[j] - V[i]) @ u[i] for i in range(4) if i != j) - R2 * H[j] for j in range(4)]
        # on face j-terms: bound at vertex j is sum_i u_i.(V_j - V_i) - 2sqrt2 H_j (term i=j vanishes)
        gaps.append(gval - min(m))
    gaps = np.array(gaps)
    out['n_gap_gt_2e-7']=int((gaps>2e-7).sum()); out['vertex_max_gap']=float(np.max(np.abs(vertex_gaps))) if vertex_gaps else None
    out.update(shapes=300, nonvertex=len(gaps), vertex_minimizers=vertex_cases,
               max_gap=float(np.abs(gaps).max()), min_gap=float(gaps.min()))

out["seconds"] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
