"""(a) Section 1: share of random tetrahedra whose circumcenter lies outside them.
(b) Lemma 5.4: the arithmetic chain of constants, in exact/high-precision arithmetic."""
import numpy as np, json
from mpmath import mp, mpf, sqrt
rng = np.random.default_rng(0); out = {}
def circumcenter(V):
    A = 2 * (V[1:] - V[0]); b = (V[1:] ** 2).sum(1) - (V[0] ** 2).sum()
    return np.linalg.solve(A, b)
def outside(V):
    O = circumcenter(V); w = np.linalg.solve(np.vstack([V.T, np.ones(4)]), np.append(O, 1)); return w.min() < 0
for name, gen in [("gaussian", lambda: rng.standard_normal((4, 3))), ("uniform_cube", lambda: rng.random((4, 3)))]:
    N = 100000; k = sum(outside(gen()) for _ in range(N)); out[f"exterior_circumcenter_{name}"] = k / N
mp.dps = 30
h0 = 1 / (2 * sqrt(2)); ell = 48 / h0                      # step 3: l < 48V/h0
mid = (1 + 2 * sqrt(2)) * ell                               # step 4: dist(midpoint, V3V4) < (1+2sqrt2) l
eta = mid + ell / 2                                         # eta < mid + l/2
e13 = eta / h0; e14 = eta / mpf(1) * 8                      # step 5: |V1V3| < eta/h0, |V1V4| < eta/(1/8)
out["lemma54"] = {"ell_coeff": float(ell), "paper_ell": 135.8, "mid_coeff": float(mid), "paper_mid": 520,
                  "eta_coeff": float(eta), "paper_eta": 588, "V1V3_coeff": float(e13), "paper_V1V3": 1663,
                  "V1V3_from_paper_eta_588": float(588 / h0), "V1V4_coeff": float(e14), "paper_V1V4": 4704,
                  "max_edge_coeff": float(e13 + e14), "paper_bound": 6367}
print(json.dumps(out, indent=1))
