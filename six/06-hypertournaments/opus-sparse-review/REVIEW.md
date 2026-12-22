# Adversarial review: `proof.md` and `obstruction/certify.py`

**Verdict: correct.** I found no counterexample and no gap. Every finite claim was reproduced by independent code (`indep.py`), which shares no code with `obstruction/`. That code has its own encoding, a Burnside count, the pair-cancelling (PC) test taken straight from Def. 3.1, and its own side enumerator. The existing files were not modified. No bytecode was written into `obstruction/`.

## Mathematical check (by hand)

- **§1 Lemma.** Correct.
  - Monochromatic count: at least C(v,m)/C(R,m). Each monochromatic m-set is a good block with probability p/2, independently, so μ = Θ(v^{r+ε}). The Chernoff bound beats the union bound over 2^{C(v,r)} colourings.
  - Minimal violating subcollection: each block contributes at least 1, so j ≤ w−r+1 ≤ L. The exponent is at most w−(w−r+1)+jε < r−1/2.
  - Markov's inequality gives fewer than v^r violations and at most v^{r+2ε} blocks.
  - Deletion: every minimal violating configuration loses a block, so no violation survives. The Ramsey property survives because v^r = o(v^{r+ε}).
  - Covered (r+1)-sets: o(v^{r+1}), since 2ε = 1/(L+1) < 1.
- **§2.**
  - n-tuples and (n−1)-tuples lie in at most one block (|W| = r+1 case), so the assignments never conflict.
  - The only possible identification in an ordinary amalgam is a = b. It is excluded by an uncovered (r+1)-set, or by a tag whose a-list differs from its b-list (both tags occur).
  - A monochromatic block of the right tag gives {a,b} ∪ B ≅ F.
  - The side analysis needs (2) only on subsets of the side (L ≥ t).
- **§3 bound (1).** Correct.
  - The map from (description, free bits) to structures covers every F for which Forb(F) has AP, with fixed backgrounds (g, 0, 1).
  - The free-bit maximisation is confirmed by brute force: exact knapsack maximum, 3 ≤ n ≤ 7, t up to n+24, 0 mismatches (`count_check.py`).
  - The exponent identity C(t−1,n)+1 − (C(t,n) − C(t−2,n−2)) = −C(t−2,n−1)+1 is checked.
  - The t! factor for labelled vs. isomorphism-class counting is correct.

## Finite claims (`check_n4t6.log`, `compare_certify.log`)

- **Classes:** 68 classes (Burnside gives 68 independently). The PC classes are exactly ids 60–67.
- **X59:** code 326, class 59, orbit 720.
  - (3,5) is the only pair with a constant ordered link. Its only orders are (4,0,1,2), with link ≡ 0, and (2,1,0,4), with link ≡ 1.
  - In both orders the quartet bit is 0, the a(=3)-list is 0101 and the b(=5)-list is 1010.
  - The minimum number of ones over the orbit is 4.
  - Orders with zero base quartets have one-point weight histogram {4: 6, 6: 6}.
  - The literal §4 template (all backgrounds 0) leaves 59 out of every side. Note: `templates.json` row 59 uses backgrounds (0,1,1), not §4's (0,0,0). Both are valid. `certify.py` checks the json one plus §4's histogram.
- **All 12 rows of `templates.json`:**
  - Both forced completions have class t.
  - a and b cannot be identified.
  - t is in no side.
- **Side enumeration.** My enumerator imposes (2) on every subset of the side, with all tags and all placements of each trace in its block. Its side-class sets **equal** those of `certify.py` row by row (52 or 57 classes each). So certify's "overestimate" is exactly the set Lemma 1 permits.
- **Exhaustive search** over all 60 non-PC types, every template pair and all 8 background choices certifies exactly **{24, 33, 46, 48, 52, 53, 54, 55, 56, 57, 58, 59}**. Twelve is the full reach of this template scheme. The other 48 non-PC types need a different idea.
- `python3 obstruction/certify.py` replays and prints PASS.

## Extension to other arities (`check_arities.log`, `n3t5.log`)

- **Sanity test against Konečný's Thm 6.3** for (n+1)-constrained classes, n = 3,4,5,6, with family version and different targets per tag allowed:
  - **No AP class is ever "refuted"**: 0 contradictions. This includes the even classes Forb(O4) for n=3 and Forb(T50,T52) for n=5, whose forbidden sets contain non-PC members.
  - The method certifies **nothing** at t = n+1. When m = n−1, each block carries one one-point bit and no base tuple, so it cannot reach Theorem 6.3's negative cases. For the even class this is forced: if g ≠ β, the one-point side already contains O4.
- **n = 3, t = 5:** 12 classes, of which exactly one is PC. That one is the paper's P (012, 023, 034), which matches.
  - The method certifies failure for 2 of the 11 non-PC types: code 82 (positive triples 013, 024, 123) and code 83 (012, 013, 024, 123).
  - Witnesses are in `n3t5.log`. This is consistent with Kon26a, which has no single non-PC 5-vertex amalgamation class.

## Nits (presentation only)

1. §4 could say that the a-lists and b-lists are the same for both tags. It could also say that the certify row uses other backgrounds than §4.
2. The `certify.py` comment "intersecting in at most two" is really "exactly two" inside a 6-set (the code does this correctly).
3. (1) is vacuous for small t (for example t = 6, n = 4, where the O(t log t) term dominates). It is purely asymptotic. The 12 finite results are what carry content at t = 6.
4. "Remaining gap" is stated accurately. A finite set of passed tests does not imply AP, and the method has no converse.
