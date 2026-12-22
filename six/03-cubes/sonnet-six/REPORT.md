# Meng Conjecture 2, d = 6, cyclic groups: search for a counterexample or a proof

Work dir: `/Users/piousvir/Documents/math/six/03-cubes/sonnet-six`. One core, RSS under 1 GB, no remote compute, no subagents.
Context: `../opus/REPORT.md`, `../proof.md` (counterexamples for d = 5 and all d >= 7; d = 6 open).

## 0. Verdict

**d = 6 is not resolved.** No counterexample was found. No proof for all N exists here.

What was added:

1. **Exhaustive decision for every modulus m <= 176, plus m = 180, 192, 256** (see Section 3 for the exact list):
   no B subset Z_m with 0 in B, |B| < m/6 meets every projective 6-cube. Equivalently, no 6-cube-free A in Z_m has |A| > 5m/6.
   This covers the listed moduli, including every N <= 176 with 6 | N, and N = 180, 192. At larger multiples of a checked modulus the lifting argument covers only sets that are full preimages under the reduction. It gives no conclusion for arbitrary subsets of those multiples.
   The previous exhaustive range was m <= 56 (m = 57..60 timed out) and unit-invariant sets up to 499.
   Moduli coprime to 30 are covered by Theorem 2 of `../opus/REPORT.md` (re-checked below). Not finished: m = 177 (time cap) and m = 240 (aborted after ~9 min at wrap-up); no modulus above 256 was tried.
2. **Meng's diagonal Conjecture 3 is false for d = 6** (smallest N = 96). So Meng's case split plus diagonal averaging cannot prove d = 6, for a structural reason, not only because LP averaging fails. A genuine cube argument is needed.
3. **The 2-adic layer family is not tight at 5/6.** The best 6-cube-free layer set is T = {0,1,3,5} with density 53/64 < 5/6 for every n >= 6 (checked n <= 8). T = {0,1,3,5,7} has a 6-cube at n = 8. Exact minimum hitting sizes at 2-power moduli equal ceil(2^n/6) for n <= 7.
4. Structural lemmas that cut the search (Section 2) and a note on why large primes behave fractionally (Section 6), explaining why a finite computation cannot close the problem by itself.

## 1. Reformulation

G = Z_m, B = G \ A. 0 in B always (a generator 0 gives sum 0; generators 0 are allowed in Meng's definition, and forbidding them only removes cubes). A is 6-cube-free iff B meets Sigma*(a) for every multiset a of six elements.
Counterexample to Conj 2 at modulus m (any m, then lift to lcm(m,6)): a hitting set B with |B| < m/6.

## 2. Rigorous ingredients (all used by the solver)

**L1 (Meng split, any m).** If |B| < m/6 then B meets every D(x) = {x,2x,3x,4x,5x}.
Proof: if D(x) is inside A, take the multiset {x^5, y} with y in the intersection of A - jx, j = 0..5. Its sums are D(x) together with y + jx, j = 0..5, all in A. Hence the six translates B - jx cover G, so 6|B| >= m.

**L2 (minimal counterexample cuts).** Suppose every modulus h < m has no hitting set smaller than h/6. If B hits at modulus m and H is a subgroup of order h < m, then B ∩ H hits all 6-cubes inside H, so |B ∩ H| >= ceil(h/6).
The solver uses this cut only for divisors h already decided in the same sweep (increasing m, `proven` set).

**L3 (units).** For a unit u, cubes map to cubes under x -> ux. Every cube constraint is added together with its unit images.

**L4 (Theorem 2 of the opus report, re-checked).** If every prime factor of m is >= 7, take N = 6m, H = 6G, mu uniform on 1 + 6G (m elements). The sets D(x), x in 1+6G, are pairwise disjoint: jx = j x' forces j(x-x') = 0 with x-x' in 6G, and j is invertible modulo m, so x = x'. They also avoid H. So |B \ H| >= m, plus 0 in B. Hence a counterexample at m would lift to a counterexample at N = 6m, which is impossible. This is the `THM2` status (gcd(m,30) = 1).

**L5 (short cube plus shifts).** Let c be an r-cube inside A and Sigma_0(c) its subset sums including 0. Then T(c) = ∩_{s in Sigma_0(c)} (A - s) is (6-r)-cube-free, since a (6-r)-cube in T(c) completes c to a 6-cube.
Consequences used for reasoning (not in the solver):
- r = 5: the translates B - s, s in Sigma_0(c), cover G. So |Sigma_0(c)| >= 7 for 5-cubes when |B| < m/6. For |Sigma_0| = 6 this is L1.
- r = 4: T(c) is sum-free, so density(T) <= delta(m) (1/2 for even m) and density(T) >= 1 - |Sigma_0(c)| |B|/m. This gives nothing at |B| ~ m/6 because |Sigma_0| >= 5.
- If H has index q and c lies in H, density of T(c) in each coset g+H is at least 1 - |Sigma_0(c)| beta_g.

**L6 (the structure A >= G \ K).** If G/K is cyclic of order q: for q >= 7 six elements congruent to a generator have all sums outside K, so a cube exists; q = 6 forces K inside B (the 6-tuple of generators has the single block sum, arbitrary in K), so |B| >= m/6. For q = 5, L1 forces B to contain 5x for every x not in K. If 5 ∤ m/5 this puts all of K in B; if 25 | m, E = A ∩ K lies in a subgroup K'' of index 5 in K and has density > 5/6 inside K'': a smaller counterexample. So with q >= 5 and A containing G \ K nothing beats 5/6. Only q in {2,3,4} remain for that shape, and for q = 4 and even |K| one gets E' inside the even part of K.

## 3. Computer-assisted theorem

**Statement.** For every m in the list below there is no hitting set B subset Z_m with |B| < m/6. Hence every 6-cube-free subset of Z_m has at most floor(5m/6) elements, and Conj 2 holds at that m when 6 divides m. A counterexample would lift to all multiples of m, whereas a positive result descends to divisors of m.

**List (see `STATUS.txt`, produced by `summarize.py`):**
- All m <= 176, and m = 180, 192, 256 (the last with unit orbits capped at 24 images per cube for memory; this only removes rows, so the infeasibility proof stays valid).
- Of these 179 moduli (all m <= 176, and 180, 192, 256): 17 moduli >= 113 coprime to 30 were skipped by THM2 (L4; m <= 112 were decided by the solver itself). The diagonal ILP alone (L1 + L2) decided 140. The remaining 21 needed cube-level CEGAR:
  m = 32, 40, 64, 75, 80, 88, 100, 110, 112, 120, 128, 136, 144, 150, 152, 160, 166, 168, 176, 192, 256.
  (Those are exactly the moduli where the diagonal-only problem is feasible: some set meets all {x,..,5x} with |B| < m/6.)
- Undecided: m = 177 (time cap), m = 240 (aborted), and every m not listed.

**Method.**
1. Master ILP (HiGHS via `scipy.optimize.milp`): minimise |B| with b_0 = 1, rows = diagonals D(x) (L1), subgroup cuts (L2), plus unit-closed cube rows found so far.
2. If the optimum exceeds ceil(m/6) - 1, then no B exists. This is rigorous: every row is a necessary condition.
3. Otherwise the C routine `cubefind.c` runs an exhaustive DFS for 6-cubes inside A = Z_m \ B. It returns up to 48 cubes (smallest sum-sets first). All unit images become new rows. If the DFS finds none, B is a hitting set of size < m/6, which would be a counterexample.
4. Repeat. No such B appeared.

**Validation** (`validate_pipeline.py`): the same code finds the known sets for d = 5 (Z_16, B = {0,4,12}), d = 7 (Z_24), d = 8 (Z_36), d = 9 (Z_32); it reports none for d = 5 at m = 10, 15, ..., 75 (agreeing with the exhaustive negatives of `../opus/REPORT.md`); and `find_cubes` returns no d-cube and some (d-1)-cube on each known example. `validate_oracle.py` compares the DFS with brute-force enumeration on 300 random instances (m in 10..22, d in 3..5): 300/300 agree.

**Trust.** The only non-elementary parts are HiGHS (optimal status, integer objective) and my DFS. Both were exercised on the known counterexamples above. The ILP rows are necessary conditions, so a wrong DFS can only slow termination, never produce a false "none"; a wrong DFS returning "no cube" would produce a false counterexample, and none was ever reported.

## 4. Meng's Conjecture 3 fails for d = 6

`conj3_d6.py` solves the pure diagonal problem exactly (no cuts). Examples with |B| < m/6 that meet every {x,..,5x}:

| m | B | lifts to N | |A_N| > 5N/6 |
|---|---|---|---|
| 32 | {0,4,12,20,28} | 96 | 81 > 80 |
| 40 | {0,4,12,20,28,36} | 120 | 102 > 100 |
| 64 | 10 elements | 192 | 162 > 160 |
| 75, 80, 88, 96, 100, ... | see `conj3_d6.log` | | |

`verify_conj3_N96.py` checks N = 96 with plain Python: A = {x : x mod 32 not in {0,4,12,20,28}} has 81 elements, no D(x) lies in A, and it contains the 6-cube (1,1,1,5,8,8). So A does not contradict Conjecture 2.
Consequence: any proof for d = 6 must use cubes with at least two distinct generator values; the diagonal route stops here (matches the LP gaps found in the opus report, now realised by an actual set).

## 5. The 2-adic structure at d = 6

Layer sets A_T = {x != 0 in Z_{2^n} : v_2(x) in T} (`layerscan2.py`, exhaustive DFS for each T):
- Best 6-cube-free layer set: T = {0,1,3,5}, |A| = 53, 106, 212 for n = 6, 7, 8. Density 53/64 = 0.828 < 5/6 = 0.833.
- T = {0,1,3,5,7} is NOT 6-cube-free for n = 8 (a 6-cube exists). The pattern T = {0,1} ∪ {odd >= 3} would have density 5/6 in the limit, but it fails already at 2^8.
- `layered2adic.py`: A_n (T = {0,1,3,5,...} truncated) is 6-cube-free for n = 4..7 with |B_n| = ceil(2^n/6) = 3, 6, 11, 22, matching the exact minimum hitting sizes found by the ILP for n <= 7 (`exact_tau.py` for n <= 6; n = 7 lower bound 22 plus this witness). At n = 8 the best 6-cube-free layer set (T = {0,1,3,5}) has |B| = 44 > ceil(256/6) = 43; the pattern with |B| = 43 (T = {0,1,3,5,7}) contains a 6-cube.
- So at 2-power moduli the extremal sets sit at density 1/6 + O(2^-n) from above and the 2-adic family alone cannot reach 1/6. At m = 256 the ILP master (with the cube rows it generated, 5 iterations, 148 s) proves there is no hitting set with |B| <= 42, so tau(256) is 43 or 44; whether 43 occurs (a non-layered set with |B| = ceil(256/6)) was not settled. Either way there is no counterexample.

## 6. Why a finite sweep cannot finish the problem by itself

Let m = P p with P the 30-smooth part and p a prime >= 7. Lift every element of a P-tuple x with the same z-coordinate t, t uniform in Z_p. A subset I then lands on the pair (x_I, |I| t), so averaging over t gives the *necessary* condition, with beta(y) = |B_y|/p:

    for every x in P^6:  sum over distinct pairs (y, j) = (x_I, |I|) of beta(y) >= 1.

This is weaker than the ungraded problem on P, because the same y can occur with several different sizes |I| and is then counted several times. So the density bound for P x Z_p is not implied by the bound for P. This is consistent with the data: m = 166 = 2*83 and m = 110 needed cube-level work although the smooth part is tiny, and with the fact that Theorem 2 (no smooth part) is the only clean reduction I have. (This paragraph is reasoning about necessary conditions, not a theorem about the limiting density.)
A complete proof must either control the graded problem for all smooth P (finite for each exponent pattern but infinitely many patterns), or find a structural argument. I found no short one.

## 7. Open items and suggested next steps

1. m = 177, 178, 179, 181..191, 193..230 (except those decided), 240, 288, 300, 320: not decided here (time caps 150 to 400 s per master solve; m = 256 first exceeded 1 GB with full unit orbits, hence `ORBIT_CAP`; m = 240 ran ~9 min without finishing). The CEGAR master gets slow beyond m ~ 160 because B&B must prove infeasibility; stronger cuts (exact tau(h) for divisors; the T(c) density inequalities of L5 at q = 2, 3, 4 with |Sigma_0(c)| <= 8) are the natural next ingredient.
2. A direct search for B of the shape (inverse image of a small hitting set) plus a few correction elements in Z_{2^a 3^b 5^c}, with the minimal-counterexample constraint |B ∩ H| >= ceil(|H|/6) for all H, would prune hard. Nothing of that shape exists up to 176.
3. Conj 2 for d = 6 looks true in the tested range with exact margin: for 6 | m the index-6 subgroup gives exactly m/6, and the CEGAR bound never fell below ceil(m/6).

## 8. Files

- `cubefind.c` (+ `libcubefind.so`): exhaustive 6-cube DFS, m <= 512.
- `cegar.py`: CEGAR master + oracle. `sweep.py`: sweep driver. `summarize.py`: merges logs (`STATUS.txt`).
- Raw logs: `sweep_2_128.log`, `sweep_113_320.log` (m = 160 was decided here, 280 s), `sweep_160_230.log` (its m = 160 line is a time-capped re-run, superseded), `sweep_extra.log` (m = 192), `sweep_extra2.log` (m = 180; m = 240 aborted), `sweep_m256.log`. `sweep_smooth_160_320.log` is an aborted run. `sweep_all_so_far.log` is a concatenation used to preload `proven`.
- `validate_pipeline.py`, `validate_oracle.py`, `exact_tau.py`, `layered2adic.py`, `layerscan2.py`, `conj3_d6.py` (+ `.log`), `verify_conj3_N96.py`, `run256.py` (+ `run_m256.log`), `sweep2.py` (capped-orbit driver).

Reproduce (m <= 176 took roughly 25 min on one core; m = 256 needs `python3 run256.py 256 24`): `cc -O2 -shared -fPIC -o libcubefind.so cubefind.c; python3 validate_pipeline.py; SWEEP_TL_DIAG=600 SWEEP_TL_MASTER=900 python3 sweep.py $(seq 2 176) 192 > new_sweep.log; python3 summarize.py`. The `proven` set grows in increasing order (cuts L2), so keep the list increasing.
