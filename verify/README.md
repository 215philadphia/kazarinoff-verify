# Interval verification of Kazarinoff's 2√2 conjecture: COMPLETE (2026-11-21)

Binary of record: km11 (source km11.cpp, hashes in km11_hashes.txt), g++ 13.3, -O2 -ffp-contract=off.
Domain (every tetrahedron up to similarity): V1=(0,0,0), V2=(1,0,0) longest edge, V3=(x3,y3,0), y3>=0,
V4=(x4,y4,z4), z4>=0; x3 in [0,1/2] by the symmetry V1<->V2, x -> 1-x.
80 jobs (jl.txt: x3 in [0.375,0.5]; jlA.txt: x3 in [0,0.375]) tile the box exactly (checked).

Result: 9,481,690 boxes examined, 4,740,885 final cells (4,667,013 closed by a criterion, 73,872 outside the domain), FAIL 0, unfinished 0, 100.0000% of volume in every job.
Closed by: adaptive certificate 4,137,791 | M 257,250 | ED2 225,585 | invalid (edge>1) 73,872 | T 36,057 | flat (Lemma 5.4) 10,235 | C 73 | S 22.

Each cell is accepted only if a proved criterion holds for EVERY shape in it, in outward-rounded interval arithmetic.

## New in km6-km11: adaptive dual certificate
For a cell with centre c: Q0 = argmin over T of g = sum R - 2sqrt2 sum r (active-set Newton), K = dQ*/dp by finite
differences, Q(p) = Q0 + K(p-c). u_i(p) = (Q(p)-V_i(p))/|Q(p)-V_i(p)| are exact unit vectors for every p, so
sum R_i >= sum u_i.(P-V_i) and the conjecture holds at p if m_j(p) = sum_{i!=j}(V_j-V_i).u_i - 2sqrt2 H_j >= 0 for all j.
m_j is bounded over the cell by naive interval evaluation and by the mean-value form (interval forward-mode AD).
Fallbacks: frozen u (the km3 test), and Q from the Dinkelbach ratio-optimal lambda.
If the minimiser is at a vertex V_i, u_i is a constant vector with |u_i| < 1 chosen to maximise the other margins.
Q0, K, u are double constants that define the test function; only its evaluation needs to be rigorous.

## Soundness tests (negtest.py)
Replace 2sqrt2 by lambda, disable all other criteria, run on 1e-4 boxes around shapes with known exact minimum ratio lambda*:
- lambda = lambda* + 0.02 is never certified (4/4 shapes).
- lambda = lambda* - 0.02 is certified on 3/4 shapes.
- Regular tetrahedron: lambda = 2.99 is certified, 3.01 is not.

## Caveats
Not independently reviewed. The proof depends on Theorems E, S, ED2, T, C, M, the Flat-End Lemma and the correctness of this code.
