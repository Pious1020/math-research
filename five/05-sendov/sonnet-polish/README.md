# Degree-9 Sendov, phase 1: epigraph SLSQP + continuation (sonnet-polish)

Goal: for real a in [0,1] maximise d(p) = min_k |c_k - a| (c_k = zeros of p') over
p(z) = (z-a) * prod_{j=1..8}(z - z_j), |z_j| <= 1, z_j complex, no symmetry imposed.  Sendov: d <= 1.

## Files (all in this directory)
- `sendov9_epi.py`  multistart + neighbour-continuation SLSQP search. Log `scan_main.log`, data `results_main.json` (5113 SLSQP runs, 300 s, seed 20261219).
- `polish_verify.py` KKT-Newton polish, mpmath(50 digit) evaluation, random-perturbation test, symmetry audit. `report_main.txt`, `witnesses_main.json`, `curve_main.csv` (a=0.30..0.60, step 0.01).
- `continuation.py` branch following in a, both directions, step 0.01 (down from a=0.85 to 0.60, up from 0.60 to 0.85). `continuation.log`, `curve_cont.csv`, `cont_solutions.json`.
- `summarize.py` best mp-verified polynomial per a: `witness_best.json` (roots as r, theta; repr() doubles, so exactly reproducible), `SUMMARY_table.md`.
- valley check: `python3 sendov9_epi.py --tag valley --a 0.72,0.73,0.74 --nfresh 260 --nseed 4 --sweeps 1 --seed 777 --tmax 75` -> `scan_valley.log`, `results_valley.json`.
- `struct_refine.py` exploratory exact-multiplicity Newton (mp). Negative result, see caveat 6. `report_struct.txt`, `struct_witnesses.json`.

Reproduce: `python3 sendov9_epi.py --tag main --tmax 300; python3 polish_verify.py --results results_main.json --tag main; python3 continuation.py; python3 summarize.py`
(numpy 2.4, scipy 1.18, mpmath 1.3; BLAS pinned to 1 thread; scan is deterministic per seed except the 300 s wall-clock cut).

## Method
Smooth NLP with the critical points as extra variables, tied to the roots by the coefficient identity
`(9-m) P_m(a,z) = 9 S_m(c)`, m=1..8 (i.e. p' == 9 prod(x-c_k) as polynomials, 16 real equalities, analytic Jacobian):
variables (z[8], c[8], s=d^2) = 33 reals; max s s.t. |z_j|^2<=1, |c_k-a|^2 >= s. No root/critical-point labelling problem and
no way to "hide" a critical point. Every reported d is recomputed from the roots alone (np.roots of p', then mpmath 40-50 digits).
Starts: 5 random families (uniform disk, circle, near-circle, left-biased, clustered), all complex-asymmetric; plus neighbour/own-pool seeds with perturbations.
~0.06 s per SLSQP run.

## Results: best d found (mp-verified for the printed double-precision roots), a in grid
| a | d | 1-d | roots on circle (of 8) | interior |z| | note |
|---|---|---|---|---|---|
| 0.10 | 0.77630547 | 0.2237 | 8 | - | a=0 exact value is 9^(-1/8)=0.75984 |
| 0.20 | 0.80403269 | 0.1960 | 8 | - | |
| 0.30 | 0.83340821 | 0.1666 | 8 | - | |
| 0.35 | 0.84796173 | 0.1520 | 8 | - | |
| 0.40 | 0.86224682 | 0.1378 | 8 | - | |
| 0.45 | 0.87618318 | 0.1238 | 8 | - | |
| 0.50 | 0.88971192 | 0.1103 | 8 | - | |
| 0.55 | 0.90278455 | 0.0972 | 8 | - | |
| 0.60 | 0.91535238 | 0.0846 | 8 | - | |
| 0.65 | 0.92420612 | 0.0758 | 6 | 0.9840 x2 | hard basin (1% of fresh starts) |
| 0.70 | 0.92924800 | 0.0708 | 6 | 0.9518 x2 | hard basin (1%) |
| 0.71 | 0.92997977 | 0.0700 | 6 | - | continuation only; local max of d*(a) found |
| 0.72 | 0.92598 (mp; np.roots says 0.92653) | 0.074 | 4 | - | valley; `scan_valley.log` fresh start, nA=1, ill-conditioned |
| 0.73 | 0.92165 (mp) | 0.078 | 5 | 0.976,0.917,0.856 | valley bottom, ASYMMETRIC (defect 0.33), unconverged (nA=1) |
| 0.75 | 0.92681156 | 0.0732 | 6 | 0.8603 x2 | |
| 0.80 | 0.94140266 | 0.0586 | 6 | 0.8839 x2 | hard basin (<1%) |
| 0.85 | 0.95607744 | 0.0439 | 6 | 0.9100 x2 | basin hit by 48% of fresh starts |

Full 0.05 grid incl. 0.15,0.25,0.90,0.95 with source tags: `SUMMARY_table.md`; fine curve step 0.01 for a in [0.60,0.85]: `curve_cont.csv`.
Every value is far from 1 (nearest: a=0.85, gap 0.044), so no near-counterexample for degree 9 in a in [0.3,0.85] from this search.

Structure of the winners (conjugate-symmetric polynomials found from asymmetric starts):
- a <= 0.60: all 8 free roots on |z|=1 (4 conjugate pairs); all 8 critical points on the circle |c-a|=d; the two real critical points coalesce into a double critical point c0 = a-d (Im c = +-3e-8 numerically at a=0.5); KKT multipliers all > 0 (0.055..0.070), KKT residual ~1e-14.
- a >= 0.65: 6 roots on the circle plus one interior conjugate pair; again 8 critical points on |c-a|=d, six of them spread along a short arc (|Im c| <~ 0.05 at a=0.85) near the negative real axis, i.e. nearly (not exactly) a 6-fold critical point.
- d*(a) is NOT monotone: local max d=0.92998 at a~0.71, valley near 0.73, then increasing again; two branches cross there. Both continuation directions reproduce the same curve.

Witness a=0.85 (d = 0.956077436870110287...; roots a=0.85 and r*exp(i*theta), all |z|<=1; mp max|z|-1 = 0 at 40 digits for the circle roots):
r     = [1,1,1,0.9100043806917025,0.910004379743587,1,1,1]
theta = [-2.8009624219839524,-2.1166134458833232,-1.4644403814827238,-0.7978853480492019,0.7978853488447623,1.4644403770644052,2.11661345630735,2.800962418290752]
Witness a=0.50 (d = 0.889711923646455777...): all r=1, theta = +-[1.0949690212298415, 1.4628081630254457, 2.129200259203945, 2.8082211946697537].
All other a: `witness_best.json`.

## Symmetry audit (false-symmetry check)
All starts were random complex (asymmetric). Winners for a in 0.10..0.85 have conjugation defect <= 1e-8 (numerically symmetric).
Best competing asymmetric local optima (defect >= 1e-5) are strictly lower (a=0.50: 0.8579 vs 0.8897; a=0.60: 0.9048 vs 0.9154; a=0.65: 0.9109 vs 0.9242);
at a=0.70..0.80 the "asymmetric" best differs from the symmetric one by only 1e-5..1e-6 (same optimum, flat directions). Details: `report_main.txt`.
No evidence that a symmetric assumption loses anything for a in [0.3,0.85]. Outside range: a=0.95 best has defect 2.5e-4 (unresolved, see caveat 4).

## Caveats
1. Accuracy: d values are numerical (50-digit arithmetic on explicit double-precision roots), not interval-rigorous. They are lower bounds for the sup. Local-optimum accuracy ~1e-8 (a<=0.6, limited by the double critical point: rounding delta gives sqrt(delta) splitting) and ~1e-7 or worse for a>=0.65 where critical points are nearly coincident. SLSQP's own s and np.roots-based d can differ from the mp value by 1e-8 (up to 7e-4 at a=0.90); trust the mp column.
2. Not a global-optimality proof. a<=0.60: 87-98% of fresh asymmetric starts end at the same d (to 1e-7). a=0.65..0.80: only ~0-2% of 240 fresh starts reach the best; those values (and the valley near 0.73) came from continuation and lucky starts, so a higher branch may be missed. The valley depth is uncertain by ~2e-4.
3. KKT Newton polish converged (res ~1e-14) only for a<=0.60; for a>=0.65 the Jacobian is too ill-conditioned (near-clustered critical points), so those are SLSQP-level optima (perturbation test: no random perturbation of size 1e-6..3e-2 improved d, max gain < 0).
4. a=0.90 and 0.95 are outside the target range and unreliable: 0.90 best by np.roots 0.96764 but mp 0.96690 for the printed roots (and the `polish_verify` row for a=0.90 is invalid: KKT Newton wandered to another KKT point, d=0.204; ignore it); at 0.95 the best (0.98221) has defect 2.5e-4 and 4 circle roots; fresh-start hit rate 0-1%.
4b. Valley a=0.72..0.73 is NOT converged: both continuation tracks end with only 1 active critical point (nA=1), 4-5 circle roots, and at a=0.73 a strongly asymmetric polynomial (defect 0.33). So the 0.9214-0.9217 value there is only a lower bound, and an asymmetric optimum is plausible exactly where the two symmetric branches cross. Check done (`scan_valley.log`, `results_valley.json`: 260 fresh asymmetric starts each at 0.72/0.73/0.74, seed 777): 0.74 reproduces the continuation value 0.9239078 (symmetric). At 0.73 the best np.roots value comes from an ASYMMETRIC polynomial (defect 0.328, 5 circle roots, r=[0.9757,0.9172,1,1,0.8557,1,1,1], theta(deg)=[-160.58,-120.22,-68.71,-58.25,51.99,87.57,123.78,161.68]): np d 0.921847 vs best symmetric 0.921370; mp-verified values of the top three asymmetric polynomials 0.921486/0.921652/0.921519 vs continuation (symmetric-ish) 0.921444/0.921607. The gain (<=3e-4) is the same size as the evaluation noise (np.roots overestimates by up to 5.5e-4 at 0.72 where critical points nearly coincide), and only 1 of 260 starts reaches it, so this is a hint of a false-symmetry spot at the branch crossing, not an established fact. Sendov margin there is still 0.078. Needs a denser multistart / exact-multiplicity parametrisation to settle.
5. The earlier pilot (pilot.log, 5 starts) reports 0.867 / 0.816 / 0.807 at a=0.70 / 0.80 / 0.85; this search finds 0.929 / 0.941 / 0.956 (explicit polynomials), so the pilot's basin hopping was far from converged there.
6. `struct_refine.py` (force an exact 6-fold critical point at a=0.85, solve circle conditions in mp) gives d=0.954598 < 0.956077: the optimum is not an exact multiple critical point. Other a skipped (unknown/non-square structure). Treat as exploratory.
7. Run hygiene: single process except a ~10 s overlap of a test run with the main scan; test output files I made were moved to ~/.Trash. No file outside this directory was edited.
