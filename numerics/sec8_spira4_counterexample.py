"""Explicit 4-simplex and point P violating the n-simplex conjecture recorded by Spira (1971), eq. (4):
    sum_i |P V_i| / sum_i d(P, facet_i)  >  (n+1)/2 * sqrt(2)      (n = 4: 5/sqrt(2) = 3.5355...)
The simplex is the merged-vertex configuration of Theorem 8.2 with finite spread eps (non-degenerate).
The ratio is evaluated in interval arithmetic (mpmath.iv, 60 digits), so the inequality below is rigorous."""
from mpmath import iv, mpf
iv.dps = 60
n = 4
h = iv.mpf('0.4368'); eps = iv.mpf('0.001')
s3 = iv.sqrt(3)
# regular triangle (3 points) centred at 0 in the two coordinates normal to the plane of V1, V2, X
p = [(iv.mpf(1), iv.mpf(0)), (iv.mpf(-1)/2, s3/2), (iv.mpf(-1)/2, -s3/2)]
V = [[iv.mpf(0)]*4, [iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0)]]
for a, b in p:
    V.append([iv.mpf(1)/2, h, eps*a, eps*b])
P = [iv.mpf(1)/2, iv.mpf(0), iv.mpf(0), iv.mpf(0)]

def sub(x, y): return [xi - yi for xi, yi in zip(x, y)]
def dot(x, y): return sum(xi*yi for xi, yi in zip(x, y))
def norm(x): return iv.sqrt(dot(x, x))

def dist_to_affine_hull(Q, pts):
    """distance from Q to the affine hull of pts (Gram-Schmidt in interval arithmetic)"""
    base = pts[0]; basis = []
    for q in pts[1:]:
        v = sub(q, base)
        for b in basis:
            c = dot(v, b); v = [vi - c*bi for vi, bi in zip(v, b)]
        nv = norm(v); basis.append([vi/nv for vi in v])
    w = sub(Q, base)
    for b in basis:
        c = dot(w, b); w = [wi - c*bi for wi, bi in zip(w, b)]
    return norm(w)

num = sum(norm(sub(P, v)) for v in V)
den = sum(dist_to_affine_hull(P, V[:i] + V[i+1:]) for i in range(len(V)))
ratio = num / den
spira = (n + 1) * iv.sqrt(2) / 2
c3 = (1 + (iv.mpf(3)/2) ** (iv.mpf(2)/3)) ** (iv.mpf(3)/2)
print("ratio at P        :", ratio)
print("Spira (4), n=4    :", spira)
print("c(3) (limit)      :", c3)
print("ratio < Spira (4) :", ratio.b < spira.a)   # upper end of ratio below lower end of the bound
