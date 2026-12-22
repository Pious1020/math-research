# Adversarial review of `one-residue/proof.md`

Scope: Theorem 1 (packing structure, exact length range, uniqueness, count), §2 rigidity (3), Theorem 2 (one extra residue), §4 (dimension 8), §5 (corollaries for Meng, Conjecture 2). Earlier reports were not used. Every computation below uses new code in this directory. The checks ran on one CPU.

## Verdict

| Claim | Status | Basis |
|---|---|---|
| Thm 1, form (1), every h in ((k-1)m, km) | **holds** | Line-by-line check, no gap found. Exhaustive check over the full h range (below). |
| Thm 1, uniqueness of g | **holds** | The §2 proof is correct. Exhaustively, at most one unit normalises each multiset. |
| Thm 1, count φ(m)·C(km-1,h) | **holds** | Proof correct; exact match in every tested case. |
| Length range h > (k-1)m sharp | **holds, trivially for all (m,k)** | See note L. The paper's example is valid but proves less than is true. |
| (3) rigidity | **holds** | Checked by hand. |
| Thm 2, height 2m-1 / m, witness form | **holds** | Proof correct. Exhaustive check for all (m,l,e) with N=ml ≤ 48 (556 cases), including the witness form at every length m < d ≤ 2m-1. |
| §4: height 7 in C36 \ {0,6,24,30} | **holds** | Proof checked by hand. An independent exhaustive search finds no 8-cube. |
| §5: Meng Conj. 2 fails for d=5 and every d≥7 | **holds** | Arithmetic checked for d<400. Brute force for C16, C24, C32, C40. The definitions match Meng Def. 1.1/1.2 (multiset, nonempty index sets, d \| N): see `opus/dl/paper.txt`. |

I found no mathematical error. The issues below are presentation points and one priority caveat.

## Line-by-line notes

1. **Integer lemma.** Besides b, there are at most e-(b-1) other non-ones. So the number of ones is at least a-1-(e-b+1) = a-e+b-2 ≥ b-1. For the second part, at most e-b+1 non-ones are selected, so at least j-e+b ≥ b ones are selected. Both parts are correct.
2. **Case k≥3 or r≤⌈m/2⌉.** The bound e ≤ r-2 comes from a+e < (k-1)m and h ≥ (k-1)m+1. The k=2 bound a ≥ m+1-r ≥ r-1 needs r ≤ m/2+1, which holds. For (2), the integer lemma needs j=r-2 ≥ e, e < a, and m-c ≤ a+e (from r-2 ≤ a). All three hold. The weight-≥2m step needs c ones of B, which (2) supplies, and h-r-c ≥ (k-2)m. Both hold.
3. **Case k=2, r>⌈m/2⌉.** The replacement loop is correct. The text could state more explicitly that (2) is **re-derived with the current excess e'** at each step. This is valid because e' ≤ m-r ≤ r-2 = j and e' < a. A one is always available to swap out: the list has at least a-e' ≥ a-(r-2) ≥ 1 ones. The bound 2E ≤ 2(m-r) < m uses r > m/2. All of this is correct.
4. **§2.** The text uses two ones without proving they exist. In fact there are at least h-E ≥ (k-2)m+3 ≥ 3 of them, so this is fine. In the uniqueness proof, the k-2 extra zero-sums come from h-|S| ≥ (k-2)m+1 positions. Correct.
5. **Theorem 2.** This needs me ≠ 0, which follows from 1 ≤ e < l. The CRT existence argument is correct. Correct.
6. **§4.** The c≥2 comparison uses the integer lemma with a=5-c and excess ≤ 4-c. At c=4 the single remaining position is forced to be a one. The partial-sum contradiction uses the fact that {2-b, 3-b} omits 0 for b ≡ ±1 (mod 6). Correct.
7. **Citation.** arXiv math/0602568 is Savchev–Chen, "Long zero-free sequences in finite cyclic groups". The quoted theorem (length > m/2) matches its abstract.
8. **Priority (not established).** A quick literature search found no earlier statement of Theorem 1 for cyclic groups. The nearest work is on inverse problems for D_k: Freeze–Schmid arXiv 0905.4248 and Zhong arXiv 2503.21231. The k=2 case is close to Savchev–Chen-type results. Treat novelty as unverified.

**Note L (length range).** The theorem allows zero entries. Take the sequence 0, 1^{(k-1)m-1}, of length (k-1)m. It has at most k-1 disjoint zero-sums and is not of form (1). So the threshold is sharp for **every** (m,k), not just "not uniformly lowerable". The paper's zero-free example (k=2, m=2s≥6) is correct and stronger. Zero-free data at h=(k-1)m (`thm1_check.log`, `boundary.log`): non-normal multisets exist only for k=2 with m even: m=6: 12, m=8: 18, m=10: 60. There are none for k=2 with m=3,5,7,9, none for k=3 with m≤8, none for k=4 with m≤6, and none for k=5,6 at small m. This suggests, but does not prove, that the zero-free statement extends to h=(k-1)m when k≥3 or m is odd.

## Independent checks (this directory)

- `thm1_check.py` (9 s): computes the packing number by recursion over **minimal** zero-sum atoms. This is a different method from `packings.py`, which only covered h ≤ (k-1)m+3. Checks the characterisation, uniqueness and count for **all** h in ((k-1)m, km], with (k,m) ∈ {2:≤8, 3:≤6, 4:≤5, 5:≤4, 6:≤3}. All PASS.
- `boundary.py`: zero-free counts at h=(k-1)m (Note L).
- `cubes.py`: depth-first search with a reachable-sum bitset and memoised dead states. `validate_search.py` agrees with naive enumeration on 2600 random sets. `cubes.py thm2 48` passes 556 cases. `sec4` passes: (1,1,1,1,1,7,7) is a 7-cube and there is no 8-cube. `sec5` passes.

## Extension: general E inside the subgroup

Let A_E = (C_N \ mC_N) ∪ mE with E ⊆ C_l and 0 ∉ E. (If 0 ∈ E, repeated zeros give unbounded height.) Write h(E) for the cube height of A_E and t(E) for the projective-cube height of E inside C_l. For a zero-sum S mod m, φ(S) = (Σ_S x)/m is additive over disjoint unions.

**Proposition (proved here).**
(a) h(E) ≤ (t(E)+1)m-1. Any (t+1)m generators contain t+1 disjoint zero-sums mod m. Their φ-values generate a projective (t+1)-cube inside E.
(b) Suppose E ⊇ Σ*{β^j, f_1..f_s}, and β is compatible when j≥1 (some b ≡ β mod l is a unit mod m). Then h(E) ≥ (j+1)m-1+s. Witness: (j+1)m-1 copies of b together with m f_1, ..., m f_s. A subset with i copies of b lies outside mC_N unless i = j'm with j' ≤ j, and then its sum is m(j'β + Σ_T f) ∈ mE. In particular h(E) ≥ m-1+t(E). Theorem 2 is the case E={e}.

**Data** (`general_E_24.log`: all 4409 sets E with 2≤m≤6 and N≤24; `general_E_pairs.log`: full tables for (m,l) = (6,6), (4,6), (6,4), (5,5), (4,8), (3,9), (6,8), (8,4)). The bounds L ≤ h ≤ U hold in every case. When E contains a compatible progression achieving t(E), h = U. Otherwise h can exceed the lower bound in (b). The §4 set E={2,3} with m=l=6 gives h=7 against 6. Larger gaps also occur:

| (m,l) | E | lower (b) | h | upper (a) |
|---|---|---|---|---|
| (6,6) | {2,4} | 7 | 9 | 17 |
| (6,8) | {2,4,6} | 8 | 12 | 23 |
| (3,9) | {1,3,4,6,7} | 5 | 7 | 11 |
| (4,8) | {1,2,4,5,6} | 11 | 12 | 15 |

The source of these gaps is lifts x_i = c_i b + m u_i with u not proportional to c, as in the §4 witness 1^5 7^2. Rigidity (3) rules such lifts out only when |E|=1. Determining h(E) in general remains open.

## d = 6

- **One residue cannot give d=6.** The obstructed case needs m ≤ 5 and l < 6 with gcd(m,l,e) > 1, which is impossible. The aligned case needs 2m-1 < 6, after which the density condition fails.
- **Complement Z inside any subgroup mC_N.**
  - m ≥ 7 is impossible: six copies of 1 avoid mC_N.
  - m=6 forces Z = mC_N (generators 1^5, 1+6t), so |Z| = N/6.
  - m=4,5: any compatible element of E gives a (2m-1)-cube, so E must be incompatible.
  - m=5 then forces E ⊆ 5C_l \ {0} with l > 30. In that case A ∩ 25C_N has density > 5/6 in a smaller cyclic group. So m=5 can only reproduce a smaller counterexample.
- **Exhaustive search** (`general_E.py d6`, unit-multiplier classes of Z, every N ≤ 60 rather than only 6 \| N, since a counterexample pulls back): no set with |A| > 5N/6 and no 6-cube. 1,507,262 classes tested; `d6_family_60.log`. The d=6 case stays open; this family yields nothing for N ≤ 60.
