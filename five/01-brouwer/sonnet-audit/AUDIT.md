# Audit of `../search.py` (read only) — Sonnet 5.5

Run: `python3 -I test_audit.py` (single process, BLAS threads=1, ~20 s). Output: `audit_run_output.txt`, `extra_stats.txt`.
Result: **0 failures**, no regressions, no suspicious near-zero candidates.

## What was cross-checked (independent code in `test_audit.py`)
| Test | Independent side | Result |
|---|---|---|
| T1 encoding | own `combinations(range(n),2)` encoder/decoder; 512 graphs n=1..16 incl. empty/complete | `bits()` matches, round-trips |
| T2 threshold | forbidden induced 2K2/P4/C4 on 4-subsets; all 2^15 labeled n≤6, samples n=7..16 incl. random threshold graphs and 1-edge perturbations (39 607 graphs) | 0 disagreements |
| T3 score + winners | exhaustive labeled enumeration n=4..7 (superset of atlas; networkx not installed), vectorised numpy; compared per k to `run()` best / strict / non_threshold_strict | 66/66 equal to exhaustive optimum (tol 1e-9); stored gap/m/degrees/threshold flag all match recomputation; oracle never positive (Brouwer holds n≤7) |
| T4 | determinism (same seed → identical JSON); monkeypatched eigenvalues ×1.6 to force positive gap | deterministic; raises `RuntimeError` as designed |
| T5 saved `runs/11..16` | decode all 243 records, recompute gap with scipy and mpmath (50 digits), threshold via forbidden subgraphs | all match; strict/non-threshold lists strictly negative in mp; `positive==0`; `tested == 4*steps*n*reps` |

## Findings (none are correctness bugs in the reported numbers)
1. **Positive gap aborts without saving** (`search.py:56-57`): `RuntimeError` is raised before the JSON write, so the counterexample lives only in the traceback and the chain's other winners are lost. Suggest writing the record to disk before raising.
2. **Ties stored sparsely** (`:52`): `best` keeps one graph per k; a later tie only replaces it if gap exceeds by >1e-10, so ties are effectively "first found" (floating noise ~1e-15 decides). Fine for existence, but not a tie census. `tiny` counts visits (not distinct graphs).
3. **Every `best` record with gap≈0 is threshold**: 0 non-threshold exact-zero cases (mp, |gap|<1e-20) in runs n=11..16; 75 of 81 best records are ties (k=n never ties; n=11..16: 10/11, 11/12, 12/13, 13/14, 14/15, 15/16 — all k<n). Consistent with known equality cases.
4. **Closest strict non-threshold gaps (nonzero, verified in mp)** shrink with n: n=11 −0.002746 (k=7), 12 −0.002001 (k=6), 13 −0.001503 (k=8), 14 −0.001158 (k=3), 15 −0.00091 (k=6), 16 −0.000729 (k=10). Trend toward 0 is expected to be watched, but still far above float noise (1e-14) and the 1e-9 strict cut; no near-zero candidate within 1e-4 was found (`near` list empty).
5. Minor: when `1+int(t%9==8)==2`, both flips may hit the same edge (prob 1/C(n,2)) and cancel → a no-op proposal; harmless. `main` print line `max(r['non_threshold_strict'],…)` raises `ValueError` if that list is empty (cannot happen n≥11 but would for tiny n via CLI `--lo`). `top[1]`/`top[2]` thresholds use stale values within a batch but are re-tested in the inner `if`, so correct. Precedence of the `h` list expression (`:51`) parses as intended.
6. Search limitation (not a bug): annealing is heuristic. At n≤7 it hit the exhaustive optimum for every k and category, but no exhaustive truth exists for n≥8. The n≥11 "closest strict" gaps are search-found lower bounds on the true closest gap; the true value could be closer to 0.
