# numerics/ — numerical evidence for the Kazarinoff paper (not part of the proof)

The proof of (∗) consists of the hand-proved results in Sections 3–5 and 8 and the interval-arithmetic
verifier in `../verify/`. Nothing in this folder is needed for the proof. These scripts regenerate the
*numerical evidence* quoted in the paper (Remark 3.3, the Section 6 table, Section 8), so that every
number in the paper can be rerun. They were written and run for version 3 (November 2026); the figures
in version 3 of the paper are the outputs stored here (`*.out`).

Exact minima: for a simplex V and a point P = Σ wᵢVᵢ, the facet distances are rᵢ = wᵢHᵢ, so the ratio
ΣRᵢ/Σrᵢ is quasiconvex in w. `kazcore.exact_min_ratio` finds its minimum by Dinkelbach iteration, each
step a second-order cone program solved with Clarabel. Searches use a fast local solver inside the loop,
and every reported minimum is recomputed with the exact solver.

| Script / command | Paper | Output |
| --- | --- | --- |
| `python3 sec1_sec5_checks.py` | Section 1: share with exterior circumcenter; Lemma 5.4: the chain of constants | `sec1_sec5_checks.out` |
| `python3 sec6_evidence.py remark33` | Remark 3.3: separated pair vs. 2D limit | `sec6_remark33.out` |
| `python3 sec6_evidence.py coverage` | Table: ED2 coverage | `sec6_coverage.out` |
| `python3 sec6_evidence.py adv_ed2` | Table: smallest ratio where ED2 fails | `sec6_adv_ed2.out` |
| `python3 sec6_evidence.py flat_tcm` | Table: flattest shape escaping T, C, M | `sec6_flat_tcm.out` |
| `python3 sec6_evidence.py flat_tcm_ed2` | Table: flattest shape escaping T, C, M, ED2 | `sec6_flat_tcm_ed2.out` |
| `python3 sec6_evidence.py soundness` | Table: soundness against exact minima | `sec6_soundness.out` |
| `python3 sec6_evidence.py global 1 800` | Table: global search, 800 starts | `sec6_global.out` |
| `python3 sec6_evidence.py cert_gap` | Section 6: exact-certificate gap | `sec6_cert_gap.out` |
| `python3 sec8_lemma81_steps.py` | Lemma 8.1: every proof step | `sec8_lemma81_steps.out` |
| `python3 sec8_evidence.py sharpness` | Lemma 8.1 tightness; Theorem 8.2 sharpness | `sec8_sharpness.out` |
| `python3 sec8_spira4_counterexample.py` | Corollary 8.3: counterexample to Spira's eq. (4), interval arithmetic | `sec8_spira4_counterexample.out` |
| `python3 sec8_evidence.py adv4` | Section 8: adversarial search over 4-simplices | `sec8_adv4.out` |
| `python3 sec8_evidence.py edge` | Section 8: edge search, n = 3..6 | `sec8_edge.out` |
| `python3 sec8_evidence.py location` | Section 8: where the minimizer lies, 600 random 4-simplices | `sec8_location.out` |

Random seeds are fixed (default 0; the global search uses seed 1). Random shapes are i.i.d. standard
Gaussian points. Searches use Nelder–Mead from random starts, so a different machine or library version
can give slightly different minima; the conclusions (no value below 2√2, minima above the stated bounds)
should not change.

Only `sec8_spira4_counterexample.py` is rigorous (60-digit interval arithmetic via `mpmath.iv`).

Environment: see `versions.txt` (Python 3.13, NumPy, SciPy, CVXPY with Clarabel, SymPy, mpmath).
Install: `pip install numpy scipy cvxpy clarabel sympy mpmath`.
