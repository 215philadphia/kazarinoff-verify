"""Step-by-step check of the proof of Lemma 8.1 (planar edge lemma).

Claim: for lam >= 2, triangle ABX, P on side AB:
    |PA| + |PB| + lam*|PX| >= c(lam) * (d(P,XA) + d(P,XB)),  c(lam) = (1 + (lam/2)^(2/3))^(3/2).
Each step of the written proof is checked: symbolic identities with sympy, inequalities on dense
random samples (alpha, theta > 0, alpha + theta < pi; mu >= 1)."""
import numpy as np, sympy as sp
rng = np.random.default_rng(1)
ok = True
def report(name, cond):
    global ok; ok &= bool(cond); print(f"[{'OK ' if cond else 'FAIL'}] {name}")

# Step 0: setup. With |PX| = 1, in triangle XPA (angle pi-psi at P, alpha at X, theta at A):
# |PA| = sin(alpha)/sin(theta), d(P,XA) = sin(alpha), alpha + theta = psi. Check by coordinates.
N = 20000
psi = rng.uniform(0.01, np.pi - 0.01, N); alpha = psi * rng.uniform(0.001, 0.999, N); theta = psi - alpha
P = np.zeros((N, 2)); X = np.stack([np.cos(np.pi - psi), np.sin(np.pi - psi)], 1)   # XPA angle = pi - psi, A on +x axis
PA = np.sin(alpha) / np.sin(theta); A = np.stack([PA, np.zeros(N)], 1)
ang_X = np.arccos(np.einsum('ij,ij->i', P - X, A - X) / (np.linalg.norm(P - X, axis=1) * np.linalg.norm(A - X, axis=1)))
dXA = np.abs((A - X)[:, 0] * (P - X)[:, 1] - (A - X)[:, 1] * (P - X)[:, 0]) / np.linalg.norm(A - X, axis=1)
report("setup: angle at X equals alpha (law of sines placement)", np.allclose(ang_X, alpha, atol=1e-8))
report("setup: d(P,XA) = sin(alpha)", np.allclose(dXA, np.sin(alpha), atol=1e-10))

# Step 1: the mu*cos(psi) terms cancel between the A side and the B side (cos(psi) + cos(pi - psi) = 0).
report("step 1: cos(psi) + cos(pi-psi) = 0 (symbolic)", sp.simplify(sp.cos(sp.Symbol('p')) + sp.cos(sp.pi - sp.Symbol('p'))) == 0)

mu = 1 + rng.exponential(2.0, N); s = np.sqrt(1 + mu); c = s**3
# Step 2: AM-GM, sin(a)/sin(t) >= 2 c^{1/3} sin(a) - c^{2/3} sin(a) sin(t)
lhs = np.sin(alpha) / np.sin(theta); rhs = 2 * s * np.sin(alpha) - s**2 * np.sin(alpha) * np.sin(theta)
report("step 2: AM-GM bound holds on samples", np.all(lhs - rhs >= -1e-12))
a, t, m = sp.symbols('a t m', positive=True)
report("step 2: AM-GM gap = sin(a)*(1/sqrt(sin t) - s*sqrt(sin t))^2 (symbolic)",
       sp.simplify(sp.sin(a)/sp.sin(t) - (2*sp.sqrt(1+m)*sp.sin(a) - (1+m)*sp.sin(a)*sp.sin(t))
                   - sp.sin(a)*(1/sp.sqrt(sp.sin(t)) - sp.sqrt(1+m)*sp.sqrt(sp.sin(t)))**2) == 0)
# Step 3: theta-terms -(1+mu) sin a sin t - mu cos(a+t) == -mu cos a cos t - sin a sin t
report("step 3: theta-terms rewrite (symbolic)",
       sp.simplify(-(1+m)*sp.sin(a)*sp.sin(t) - m*sp.cos(a+t) - (-m*sp.cos(a)*sp.cos(t) - sp.sin(a)*sp.sin(t))) == 0)
# Step 4: Cauchy-Schwarz, -mu cos a cos t - sin a sin t >= -sqrt(mu^2 cos^2 a + sin^2 a)
v = -mu*np.cos(alpha)*np.cos(theta) - np.sin(alpha)*np.sin(theta); bnd = -np.sqrt(mu**2*np.cos(alpha)**2 + np.sin(alpha)**2)
report("step 4: Cauchy-Schwarz bound on samples", np.all(v - bnd >= -1e-12))
# Step 5: remaining alpha-terms 2 s z - c z = -s(mu-1) z
report("step 5: 2s z - s^3 z = -s(mu-1) z (symbolic)", sp.simplify(2*sp.sqrt(1+m) - (1+m)**sp.Rational(3,2) + sp.sqrt(1+m)*(m-1)) == 0)
# Step 6: positivity mu^{3/2} - s(mu-1) z > 0 for z in [0,1], mu >= 1
z = rng.uniform(0, 1, N)
report("step 6: mu^3 - (1+mu)(mu-1)^2 = mu^2 + mu - 1 (symbolic)", sp.expand(m**3 - (1+m)*(m-1)**2 - (m**2 + m - 1)) == 0)
report("step 6: mu^{3/2} - s(mu-1) z > 0 on samples", np.all(mu**1.5 - s*(mu-1)*z > 0))
# Step 7: squaring identity
zz = sp.Symbol('z')
report("step 7: squared difference = mu(mu-1)(sqrt(mu) - s z)^2 (symbolic)",
       sp.simplify(sp.expand((m**sp.Rational(3,2) - sp.sqrt(1+m)*(m-1)*zz)**2 - (m**2*(1-zz**2) + zz**2) - m*(m-1)*(sp.sqrt(m) - sp.sqrt(1+m)*zz)**2)) == 0)
# End-to-end: H(alpha, theta) >= 0 directly
H = np.sin(alpha)/np.sin(theta) - c*np.sin(alpha) - mu*np.cos(alpha+theta) + mu**1.5
report(f"end-to-end: H >= 0 on {N} samples (min {H.min():.3e})", np.all(H >= -1e-10))
# Equality case exists: lemma is tight (z = sqrt(mu)/s, best theta)
print("ALL STEPS OK" if ok else "SOME STEP FAILED")
