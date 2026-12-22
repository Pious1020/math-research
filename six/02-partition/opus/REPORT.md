# 3-good partitions of [n]: Gurvich–Naumova Conjecture 1

Status: **proved.** The proof below is the recursion of Bhattacharjee–Bhattacharya (B–B, Oct 2026). Here it is re-derived step by step and re-implemented independently in Python and C. Nothing below is claimed as new.

## Sources (fetched and read)
- [GN] V. Gurvich, M. Naumova, arXiv:2508.00946v3 (15 Jul 2026), LaTeX source in `sources/v3src/`. Definitions: a part has at most 3 elements and its sum is 3^k with k ≥ 0, so {1} is allowed. Conjecture 1 says [n] has a 3-good partition for every n ≥ 1. Theorem 1 says a minimal counterexample has n = 3^t+3k+2 with 0 ≤ k < (3^{t-1}-1)/2 and k ≠ (3^ℓ-1)/2. GN report a computer check up to n ≤ 844 (D. Rybin, private communication).
- [BB] D. Bhattacharjee, U. Bhattacharya, "Partitioning {1,…,n} into parts of size at most three whose sums are powers of three":
  - Hexagon 2610.00364v1 (20 Oct 2026), https://hexagonmath.org/2610.00364v1
  - Zenodo record 23541141 (v2.1.0, 2026-10-21) and record 23316427 (v1.0.1)
  - GitHub creelie/didactic-lamp; their paper source is saved as `sources/bb/main.tex`
  - Not on arXiv and not peer reviewed. Their Lean formalization was not inspected here.
- Errata in GN:
  - The index in the proof of GN Lemma 1 must start at i = 0. B–B note this too.
  - GN's (ii′) "3k+2 < (3^{t+1}+1)/2" is not equivalent to (ii). The intended statement is n < (3^{t+1}+1)/2, which is the same as 3k+2 < (3^t+1)/2.

## Definitions
- [a,b] means the integers from a to b. A set A ⊂ ℤ is **admissible** if |A| ≤ 3 and ΣA = 3^k for some k ≥ 0.
- A finite set S is **good** if it is a disjoint union of admissible sets. So [n] is good exactly when it has a 3-good partition.
- A set Z is **balanced** if it is a disjoint union of sets each equal to {0} or to a 3-element set with sum 0.

## Proof

**L1 (GN Lemma 1).** If ℓ ≥ 0 and ℓ ≢ 2 (mod 3), then [−ℓ,ℓ] is balanced.

Proof. Write ℓ = 3k+r with r ∈ {0,1}. For 0 ≤ i < k take
- A_i = {−(3k−i), 1+i, 3k−1−2i}
- B_i = {−(2k−i), −(k−i), 3k−2i}

Each has sum 0. Their negative entries run over [−3k,−2k−1], [−2k,−k−1] and [−k,−1]. Their positive entries run over [1,k] and over both parity classes of [k+1,3k]. Together the A_i and B_i partition [−3k,3k]∖{0}. Add {0} if r = 0, and {−ℓ,0,ℓ} if r = 1.

**L2.** If Z is balanced, Q = 3^q and s ≠ 0, then Q+sZ is good and sZ is balanced. The map x ↦ Q+sx sends {0} to {Q} and a 3-set with sum 0 to a 3-set with sum 3Q.

**L3.** If X ⊆ [1,Q−1], Q = 3^q and Q−X = X, then X is good. Q is odd, so X splits into pairs {x, Q−x}.

**L4 (assembly).** Let T = 3^t, j ≥ 0, D ⊆ [1,T−1] and W ⊆ [T+1,T+j] ∪ (T−D). Put
- F = {d ∈ D : T−d ∉ D}
- R = ({T} ∪ [T+1,T+j] ∪ (T−D)) ∖ W
- E = {x ∈ [1,T−1] : x ∉ D and T−x ∉ D}

Then [1,T+j]∖W is the disjoint union E ⊔ F ⊔ R. E is good by L3, so F and R good imply [1,T+j]∖W good.

To check the union, take x ∈ [1,T+j]∖W:
- if x ≥ T, or T−x ∈ D, then x ∈ R;
- otherwise x ∈ F when x ∈ D, and x ∈ E when x ∉ D.

Disjointness holds because F ⊆ [1,T−1] is disjoint from T−D.

**L5 (involution σ_N).** Let N ≡ 1 (mod 3) and K = 2N−2. There is a fixed-point-free involution σ of [1,K], with Π = {z : z < σ(z)}, such that:
- (i) the sums z+σ(z) for z ∈ Π are distinct;
- (ii) Δ_N := {2N−2} ∪ {z+σ(z)−(2N+1) : z ∈ Π} has N distinct elements and is balanced;
- (iii) |δ| ≤ 2N−2 for every δ ∈ Δ_N, and every positive δ is even.

Three cases:
- **N = 1.** Then Δ = {0}.
- **N = 2M**, with M ≡ 2 (mod 3). Take σ: z ↔ z+N−1 for 1 ≤ z ≤ N−1. Then Δ = {4M−2, −2M, −(2M−2)} ∪ 2·[−(M−2),M−2].
- **N = 2M+1**, with M ≡ 0 (mod 3) and M ≥ 3. Take σ: 1↔N, 2↔N+1, 3↔N−1, 4↔N+2, 2N−3↔2N−2, and x ↔ x+N−2 for 5 ≤ x ≤ N−2. The pair sums are N+1, N+3, N+2, N+6, 4N−5 and N+8, N+10, …, 3N−6; they are distinct. Then Δ = {4M, −(2M+1), −(2M−1)} ∪ {4M−4, −2M, −(2M−4)} ∪ 2·[−(M−3),M−3].

In both even and odd cases the listed triples have sum 0, the last part is balanced by L1 and L2, and the parts are disjoint by size. Properties (i)–(iii) can be read off from these formulas. They were also checked by computer for all N < 3000.

**Setup for case (d).** Let n = T+j with T = 3^t, t ≥ 1, and
- j ≡ 2 (mod 3),
- 2 ≤ j,
- 2j+1 ≤ T.

Put W_n = {n−1, n, T−2j+1}. These are distinct and sum to 3T. **H(n)** is the statement that [n]∖W_n is good.

**Proposition.** If [m] is good for every m < n, and H(m) holds for every m < n where it is defined, then H(n) holds.

Proof. Here T ≥ 9. Each case picks D with 2j−1 ∈ D and applies L4 with W = W_n.

- **j = 2.** Take D = {3}. Then F = {3} and R = {T}.

- **j ≥ 5.** Let 3^u ≤ j < P := 3^{u+1}. Then u ≥ 1, j ≥ 3^u+2, and 3j ≠ T.

  - **Lower half: 3j > T, or 2j+1 ≤ P.** Note that 3j > T forces P = T and 2j+1 ≤ P. Take D = [1,j−2] ∪ {2j−1}. Then R = T+[−(j−2), j−2], which is good by L1 and L2 because j−2 ≡ 0 (mod 3). For F there are two sub-cases:
    - If 3j > T, then T−2j+1 ∈ [2,j−2] and F = [j]∖W_j. Since j = 3^u+(j−3^u) is in range at level u, F is good by H(j).
    - If 3j < T, then T ≥ 3^{u+2}, so no element of D reflects into D, and F = D = ([j]∖W_j) ⊔ {p, 2j−1}. Here p = P−2j+1 ∈ [2,j−2] and p+(2j−1) = P, so F is good by H(j).

  - **Upper half: 3j < T and 2j+1 > P.** Write P = 2c+1 and set N = j−c and e = P−1−j. Then N ≡ 1 and e ≡ 0 (mod 3), j = e+2N, and 2N−2 ≤ P−3. Take D = [1,e] ∪ (P+Δ_N). Here P+Δ_N ⊆ [2e+3, 2j−1], and P+(2N−2) = 2j−1.
    - **F = D.** Suppose d+d′ = T with d, d′ ∈ D. If d ≤ e, then d+d′ < 3P ≤ T, which is impossible. Otherwise δ+δ′ = T−2P with δ, δ′ ∈ Δ_N. If T ≥ 9P this is too large. If T = 3P the sum is odd, while δ and δ′ are both positive and therefore both even.
    - F is good: [e] by induction, and P+Δ_N by L5 and L2.
    - R = T+Z, where Z = [−e,e] ∪ ⋃_{z∈Π} {e+z, e+σ(z), −(2e+z+σ(z))}. This uses P−2N−1 = 2e, and L5(ii) keeps T−(2j−1) ∈ W apart from the other elements. Z is balanced: [−e,e] by L1, and each 3-set has sum 0. As z runs over Π, the entries e+z and e+σ(z) cover e+[1,K] exactly once, and the negative entries are distinct by L5(i) and lie below −e.

  L4 then gives H(n).

**Theorem.** For every n ≥ 1, [n] is good.

Proof by strong induction on n, proving at each step both that [n] is good and that H(n) holds whenever it is defined. The cases n = 1 and n = 2 are {1} and {1,2}. For n ≥ 3 let T = 3^t ≤ n < 3T.
- **(a) n = T.** [n] = [T−1] ⊔ {T}.
- **(b) 2n ≥ 3T+1.** With a = 3T−1−n < n, [n] = [a] ⊔ [a+1,n], and [a+1,n] is good by L3 with Q = 3T.
- **(c) 2n ≤ 3T and j = n−T ≢ 2 (mod 3).** [n] = [T−j−1] ⊔ (T+[−j,j]), and the second set is good by L1 and L2.
- **(d) 2n ≤ 3T and j ≡ 2 (mod 3).** Then j is in range, and [n] = ([n]∖W_n) ⊔ W_n. The first set is good by H(n) from the Proposition, and W_n is admissible.

The recursion uses O(n) arithmetic operations and has depth O(log n).

## Computation (all files under this folder)
1. **Brute-force counts.** `code/count_bruteforce.py` computes exact counts of 3-good partitions for n ≤ 43; output is in `count_small.txt`. A second, independent exact-cover enumerator, `code/enum_exactcover.py`, agrees at n = 13, 20, 21, 22, 24 and 31. The counts confirm every claim in GN Theorem 3: unique partition for the listed n, exactly 2 for 6, 13 and 24, and 14 for n = 31.
2. **Construction.** `code/construct.py` builds the partition by the recursion above. It reproduces B–B's example for n = 35 exactly, and every n ≤ 3000 passes the verifier.
3. **Second implementation.** `code/check.c` is an independent C implementation with its own verifier. Each run checks that every element lies in [1,n], none appears twice, n elements are covered, and every part has 1–3 elements with sum 3^k.
   - **All n ≤ 300,000 pass** (`run_full_300k.txt`).
   - **1083 edge values up to 5·10^7 also pass** (`edge_list.txt`, `run_edge.txt`). They cover 3^t−8 … 3^t+12 and (3^{t+1}+1)/2 ± 4 for t ≤ 16, the lower-half/upper-half boundaries for every u < t, and 40 random values.
4. **Lemma checks.** `code/lemma_checks.py` checks L1 for ℓ < 3000 and L5 (i)–(iii) for N < 3000.

Peak usage was one core and under 500 MB of RAM.

## Extension: a counterexample to GN's side conjecture
GN (v3 abstract and §1) conjecture that the number of 3-good partitions is greater than 2 for every n outside their unique-partition list N_u, the values 3^t−3, and 13. GN say this was "verified up to 844". The exhaustive counts here disagree:
- **[21] has exactly 2 partitions:**
  - (1,2)(3)(4,5) together with the pairs {x, 27−x} for 6 ≤ x ≤ 13;
  - the same with (4,5) and (9,18) replaced by (4,5,18) and (9).
- **[75] = [81−6] also has exactly 2**, found by capped exhaustive search (`count_capped_1_130.txt`).

For n ≤ 109 the n with at most 2 partitions are exactly N_u ∪ {3^t−3} ∪ {13} ∪ {21, 75}. This suggests that 3^t−6 (t ≥ 3) is a further exceptional family; that is not proved.

## Gaps and caveats
- The proof is B–B's. My contribution is an independent line-by-line re-check and re-implementation, plus computation. I found no gap.
- No simpler uniform proof was found in the time budget. A natural attempt, making G(j) = [j−2] ∪ {2j−1} good for every j, fails at j = 8, which is why B–B need the involution in the upper half.
- The exact uncapped counter also gives 2 for n = 75 and for n = 21. The exact-cover enumerator gives 2 for n = 21; it was not run at n = 75.
