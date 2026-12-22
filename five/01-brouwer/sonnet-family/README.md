# sonnet-family — Brouwer Phase 2 family

**Result.** Deficit `f(n-2) = n-2-(sqrt(n²-4n+8)+sqrt(n²-4n))/2` is attained, for every `n>=5` and every
`2<=k<=n-3`, by the nonthreshold graphs `G(H)`: path `a-u-v-b`, with `u` and `v` joined to every vertex of a
*threshold* graph `H` on `n-4` vertices of clique number `k-1`. Exactly `C(n-5,k-2)` nonisomorphic graphs per `(n,k)`,
`2^(n-5)` per `n`. Simplest: `G_{n,k} = G(K_{k-1} ∪ (n-k-3)K_1)`,
`charpoly = x (x²-nx+n)(x²-nx+n-2)(x-2)^(n-k-3)(x-k-1)^(k-2)`.
Mechanism: `spec L(G(H)) = {0, (n±√(n²-4n))/2, (n±√(n²-4n+8))/2} ∪ {μ_i(H)+2}` (three invariant subspaces), and
`D_k(G(H)) = f(n-2) + D_{k-2}(H)` for all `H`; threshold `H` have `D_j(H)=0` iff `j=ω(H)-1`.
General form (core `Q`, attachment set `S`, any `H`): Theorem 5 in the paper.

**Files**

| file | purpose |
|---|---|
| `paper.md`, `paper.pdf` | the paper proof (statements, proofs, check table, scope) |
| `run_all.sh` | reruns every check (~1 min), writes `logs/*.log`, ends with `ALL CHECKS PASSED` |
| `gadget.py` | helpers: `G(H)`, deficits, `f`, threshold test/creation sequences |
| `symbolic_blocks.py` | sympy proofs of block matrices and algebra, `h` symbolic |
| `verify_spectrum.py` | exact charpoly identity, additivity, explicit family n≤80, iterated gadget |
| `tight_threshold.py` | threshold graphs: `D_j=0 ⇔ j=c=ω-1`; census of all graphs h≤7 |
| `exhaustive_small.py`, `classify_extremal.py` | all graphs n=5..8 (degree-sorted labelings): minimisers = the family exactly |
| `decompose_certified.py`, `old_snapshot_check.py` | the 12 `certified.json` strict graphs (current + earlier copy) |
| `check_runs.py` | all 198 `../runs/*.json` annealing files (read only) |
| `gadget_calculus.py` | Theorem 5 on random `(Q,S,H)`; census of all cores `|Q|<=5` |
| `extremal_n*.json` | exhaustive minimisers (labeled), input of the classifier |

**Caveats.** `../certified.json` was regenerated (17:00:43) after my first read; scripts use the current copy
(`logs/environment.log` has its sha256), `old_snapshot_check.py` covers the first copy (hex codes hardcoded).
Not proved: that `f(n-2)` is the global minimum positive deficit of nonthreshold graphs for `n>=9`, or that the class is
exhaustive there (checked exhaustively only for `n<=8`, by annealing for `n=11..16`).
No file outside this directory was written.
