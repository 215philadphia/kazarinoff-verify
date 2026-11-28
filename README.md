# kazarinoff-verify

Interval-arithmetic verifier for the computer-assisted part of the proof of Kazarinoff's 2√2 conjecture for tetrahedra:
for every tetrahedron and every point P in it, the sum of the distances from P to the vertices is at least 2√2 times the sum of the distances from P to the faces.

- Paper and archive: Jonathan Clark, *Kazarinoff's Tetrahedron Inequality: A Computer-Assisted Proof of the 1957 Conjecture on the Erdős–Mordell Inequality in Three Dimensions*, Zenodo, version 2, [doi:10.5281/zenodo.24633712](https://doi.org/10.5281/zenodo.24633712). All versions: [doi:10.5281/zenodo.24562651](https://doi.org/10.5281/zenodo.24562651).
- The `verify/` folder is byte-identical in Zenodo versions 2 and 3. Version 3's `kazarinoff_verify.tar.gz` adds `numerics/`; this repository holds both folders.

**Status:** a claimed proof. It has not yet been independently reviewed or rerun.

## What is here

| Path | What it is |
| --- | --- |
| `verify/README.md` | Description of the method, the result and the soundness tests |
| `verify/km11.cpp` | Verifier of record (SHA-256 in `verify/km11_hashes.txt`) |
| `verify/km.cpp` … `verify/km10.cpp` | Earlier versions, kept for the record |
| `verify/jl.txt`, `verify/jlA.txt` | The 80 job boxes; together they tile the normalized shape domain exactly |
| `verify/jobs11.sh` | Runs one job with km11 |
| `verify/j11/` | Reference output (`.out`) and progress log (`.err`) of all 80 jobs |
| `verify/negtest.py` | Soundness tests: with the constant raised above the true minimum, the checker must refuse to certify |
| `numerics/` | Scripts and outputs behind every numerical claim in the paper (Remark 3.3, the Section 6 table, Section 8). Evidence only, not part of the proof; see `numerics/README.md` |
| `verify/jobs/`, `verify/prog_*.log`, `verify/runseg*.sh`, `verify/jobs.sh` | Material from earlier runs; not part of the 80-job result |

## How to check it

```sh
cd verify
g++ -O2 -ffp-contract=off -o km11 km11.cpp
sha256sum km11.cpp   # compare with km11_hashes.txt
```

`jobs11.sh` skips any job whose output in `j11/` already passes, so move the reference outputs aside before rerunning; otherwise nothing is recomputed:

```sh
mv j11 j11_ref && mkdir j11
cat jl.txt jlA.txt | while read -r L; do bash jobs11.sh "$L"; done   # 80 jobs, run one at a time; the original run took about 75 min on two cores in parallel
grep -L "unfinished stack 0" j11/*.out          # should print nothing
grep -h "FAIL" j11/*.out | grep -v "FAIL 0 "    # should print nothing
diff -r j11_ref j11 --exclude='*.err'           # outputs should match the reference
```

Each job runs `./km11` with its box bounds, minimum width 1e-4 and a box cap of 2e9. A job passes if its output ends with `FAIL 0` and `unfinished stack 0` at 100% of volume. Original build: g++ 13.3.0, Ubuntu 24.04.

## Result

Summed over the 80 reference outputs in `verify/j11/`:

- 9,481,690 boxes examined, 4,740,805 split
- 4,740,885 final cells: 4,667,013 closed by a proved criterion, 73,872 discarded as outside the normalized domain (some edge exceeds 1)
- FAIL 0, unfinished 0, 100.0000% of volume in every job

Each sub-box's search tree is binary, so boxes examined = 2 × final cells − 1 per sub-box.

## Credits and license

Computations and drafting were AI-assisted (Claude, Anthropic); see Appendix A of the paper. The author takes responsibility for the content.

The contents of this repository are licensed under the [MIT License](LICENSE). The same files are also deposited on Zenodo, together with the paper, under CC BY 4.0.
