# Meng, arXiv:2311.12318v2, Conjecture 2 (projective d-cubes in Z_N)

Work dir: `/Users/piousvir/Documents/math/six/03-cubes/opus` (sources in `dl/`, code and logs in `src/`).
Date of work: 2026-12-20. One local core, no subagents, no remote compute.

## 0. Headline

1. **Conjecture 2 is false.** For d = 5 and every N divisible by 80, the set
   `A_N = { x in Z_N : (x mod 16) not in {0, 4, 12} }`
   is 5-cube-free and has |A_N| = 13N/16 > 4N/5. There is a short hand proof (Theorem 1 below) and two
   independent computer checks. N = 80 is the smallest counterexample for d = 5: exhaustive search shows
   that the conjecture holds for d = 5 at N = 10, 15, ..., 75 and at N = 85.
   Computer-verified counterexamples also exist for **d = 7** (N = 168k), **d = 8** (N = 72k, explicit
   |A| = 64 > 63 in Z_72), d = 9, 10, 11, 12 and 17, ..., 21 (Sections 3.3–3.4).
   All of them have the form A = (Z_m \ mZ_m-type subgroup) ∪ (a few elements of that subgroup).
   None has been found for d = 6 (exhaustive for m ≤ 56).
2. **New positive cases (full proofs, Section 4).** Conj 2 is true for d ≤ 4 and false for d ∈ {5, 7, 8, 9, 10, 11, 12, 17–21}.
   d = 6 is the smallest open case.
   - (Theorem 2) Conj 2, and also Meng's Conj 3, holds for **every d** whenever every prime factor of N/d is
     at least d. For prime d this is Meng's case (ii). For composite d it is new, for example d = 4 with N = 20, 28, 44, ...,
     and d = 6 with N = 42, 66, ....
   - (Theorem 3) **d = 4 holds for all N divisible by 4.** In fact the diagonal statement (Meng's Conj 3) holds for d = 4
     and every N: if A ⊂ Z_N contains no {x, 2x, 3x}, then |A| ≤ 3N/4. Meng had d = 4 only for N = 2^l.
   - Together with Meng's d = 3 and the trivial d = 2, Conj 2 is now true for every d ≤ 4.
3. **Barrier data (Section 5).** Any proof that uses only "the set contains no {x, ..., (d−1)x}" plus averaging stops working at
   d ≥ 5. Exact rational fractional covers show that averaging over cubes alone fails even with integer
   rounding, at (N, d) = (48, 4) and (40, 5).

The literature check (Section 1.2) found no resolution of Conjecture 2. The journal version (EJC 2026) still lists it as open.

---

## 1. Sources and exact definitions

### 1.1 Primary source (read in full: `dl/paper.txt`, `dl/ejc.txt`)
Y. Meng, *A note on cube-free problems*, arXiv:2311.12318v2 (3 Apr 2025). Journal version: *On cube-free problems*,
Electron. J. Combin. 33(1) (2026) #P1.16, where the conjecture is numbered "Conjecture 4". The statements are the same.

- **Def 1.1.** For a multiset S = {a_1, ..., a_d} of size d, the projective d-cube is
  Σ*S = { Σ_{i∈I} a_i : ∅ ≠ I ⊂ [d] }. Sums run over index sets, so repeated elements count with multiplicity.
- **Def 1.2.** A is d-cube-free if there is no multiset S of size d with Σ*S ⊂ A.
- **Conjecture 2.** If A ⊂ Z_N is d-cube-free and d | N, then |A| ≤ (d−1)N/d.
- **Theorem 1.3.** The conjecture holds if (i) d = 3, (ii) d is the smallest prime factor of N, or (iii) N is a prime power.
- **Conjecture 3.** If A ⊂ Z_N is {x, 2x, ..., (d−1)x}-free and d | N, then |A| ≤ (d−1)N/d.
  The paper proves that Conj 3 implies Conj 2 (Lemma 1 below).

Conventions. Generators may be 0, as in Meng's definition. Then S = {0, ..., 0} shows 0 ∉ A. All counterexamples below
also hold if generators must be nonzero, because that convention only removes cubes. The positive results hold in both conventions
(see the remarks).

### 1.2 Literature status (primary texts checked, not summaries)
- EJC version (2026): Conjecture 4 is still stated as open, with the same Theorem 5 (i)–(iii) (`dl/ejc.txt`).
- Ž. Ranđelović, *3-Cube-Free Sets in Cyclic Groups*, arXiv:2611.23559 (Nov 2026), `dl/cf3.txt`. Only d = 3:
  density at most 2/3 − ε when 3 ∤ m, and progress on Long–Wagner's 5/8 conjecture. It says nothing about general d.
- J. Long, A. Z. Wagner, *The largest projective cube-free subsets of Z_{2^n}*, Eur. J. Combin. 81 (2019) 156–171
  (arXiv:1810.01225). Not re-read here. Our counterexample is a 2-adic "layer" set in their spirit.
- I found no paper that addresses Conj 2 for d ≥ 4 beyond Meng's cases.

---

## 2. Notation
G = Z_N, B = G \ A (the complement must meet every cube), D_k(x) = {x, 2x, ..., kx}, v_p = p-adic valuation.
Under Meng's convention, 0 ∈ B.

---

## 3. Counterexamples to Conjecture 2

### 3.1 Lifting lemma
Suppose m | N, π: Z_N → Z_m is reduction, and A_m ⊂ Z_m is d-cube-free. Then π^{-1}(A_m) is d-cube-free and has density |A_m|/m.

*Proof.* π is a homomorphism, so π(Σ*S) = Σ*π(S), where π(S) is the image multiset. If Σ*S ⊂ π^{-1}(A_m), then
Σ*π(S) ⊂ A_m, which is a contradiction. ∎

So a d-cube-free set A_m ⊂ Z_m with |A_m|/m > 1 − 1/d gives a counterexample at every N divisible by lcm(m, d).

### 3.2 Theorem 1 (d = 5)
A_16 := Z_16 \ {0, 4, 12} = { x : v_2(x) ∈ {0, 1, 3} } is 5-cube-free. Hence for every N with 80 | N,
A_N = π^{-1}(A_16) ⊂ Z_N is 5-cube-free with |A_N| = 13N/16 > 4N/5.
(For N = 80: |A| = 65 > 64. Explicitly, B = {0,4,12,16,20,28,32,36,44,48,52,60,64,68,76}.)

*Proof.* Suppose a_1, ..., a_5 ∈ Z_16 have every nonempty subset sum s_I in A_16.

- **F1.** If s_I ≡ 0 (mod 4), then s_I = 8, because v_2(s_I) ≥ 2 and the only element of A_16 with v_2 ≥ 2 is 8.
- **F2.** There are no disjoint nonempty I, J with s_I ≡ s_J ≡ 0 (mod 4). Otherwise s_{I∪J} = 16 = 0 ∉ A_16.
- **Step 1.** No a_i ≡ 0 (mod 4). If a_i were, the other four elements, read in Z_4, would contain a nonempty zero-sum
  subsequence, since the Davenport constant of Z_4 is 4 (prefix-sum pigeonhole). That subsequence is disjoint from {i}, contradicting F2.
- **Setup.** Let n_r be the number of a_i with a_i ≡ r (mod 4), for r = 1, 2, 3, so n_1 + n_2 + n_3 = 5. A_16 = −A_16, and negation
  maps cubes to cubes and swaps residues 1 and 3, so we may use that symmetry.
  - Pairs {1,3} and {2,2} sum to 0 mod 4. By F2: min(n_1, n_3) ≤ 1, and n_2 ≤ 3.
    If n_2 ≥ 2 and n_1, n_3 ≥ 1, a {2,2} pair and a {1,3} pair are disjoint, which is impossible.
- **Case min(n_1, n_3) = 1.** By symmetry n_3 = 1 (element y). Then n_2 ≤ 1 and n_1 ∈ {3, 4}.
  - (n_1, n_2) = (3, 1), with x_1, x_2, x_3, a: the sets {x_1, x_2, a} and {x_3, y} are disjoint zero-sum sets mod 4, contradicting F2.
  - (n_1, n_2) = (4, 0): by F1, x_i + y = 8 for all i. So all x_i are equal to some x, and {x_1, ..., x_4} gives 4x = 8.
    Then x is even, contradicting x ≡ 1 (mod 4).
- **Case n_3 = 0** (the case n_1 = 0 is symmetric). Then n_1 = 5 − n_2 ≥ 2.
  - n_2 = 3: {x_1, x_2, a_1} and {a_2, a_3} are disjoint zero-sum sets, contradicting F2.
  - n_2 = 2 (a, b): by F1, a + b = 8, x_1 + x_2 + a = 8 and x_1 + x_2 + b = 8. So a = b and 2a = 8, giving a ∈ {4, 12}.
    This contradicts a ≡ 2 (mod 4).
  - n_2 = 1 (a): by F1, x_i + x_j + a = 8 for all i < j ≤ 4. So all x_i are equal to x, and x_1 + ... + x_4 = 8 gives 4x = 8,
    so x is even. Contradiction.
  - n_2 = 0: by F1, every 4-subset sums to 8. So s − x_i = 8 for all i, all x_i are equal to x, and 4x = 8 makes x even. Contradiction.

Every case is impossible. ∎

Computer cross-checks:
- `src/verify_ce.py` enumerates all C(20,5) = 15504 multisets in Z_16 naively and runs a DFS on Z_80.
- `src/chk.c` is an independent C DFS.
- `src/cubes.c` is a hitting-set branch and bound; it found this B by itself at N = 80.
- Sanity check: A_16 does contain the 4-cube (1,1,1,5).

### 3.3 More counterexamples (computer-verified; `src/layerscan.py` with `src/chk`)
Each line is A = {x ≠ 0 in Z_m : v_p(x) ∈ T}, its density, the cube sizes d it avoids with density > 1 − 1/d, and the moduli N it breaks.

| Z_m | layers T | density | d with density > 1−1/d and A d-cube-free | fails for N divisible by |
|---|---|---|---|---|
| Z_16 | {0,1,3} | 13/16 | 5 | 80 |
| Z_32 | {0,1,2,4} (= Z_32 \ {0,8,24}) | 29/32 | 9, 10 | 288, 160 |
| Z_64 | {0,1,2,4,5} (= Z_64 \ {0,8,24,40,56}) | 59/64 | 11, 12 | 704, 192 |
| Z_64 | {0,1,2,5} | 57/64 | 9 | 576 |
| Z_64 | {0,1,2,3,5} (= Z_64 \ {0,16,48}) | 61/64 | 17, ..., 21 | lcm(64, d) |
| Z_81 | 3-adic {0,1,3} | 74/81 | 11 | 891 |
| Z_128 | {0,1,2,4,6} | 117/128 | 10 | 640 |

- The scan reports the least such d. Larger d also fail, for as long as the density stays above 1 − 1/d, because a d-cube-free set is also d'-cube-free for every d' ≥ d.
- Pattern, conjectural: Z_{2^n} \ {0, ±2^{n−2}} is (2^{n−2}+1)-cube-free. Verified for n = 4, 5, 6.
  It would give counterexamples for every d with 2^{n−2} + 1 ≤ d < 2^n/3, i.e. d ∈ {5} ∪ [9,10] ∪ [17,21] ∪ [33,42] ∪ ....
  I have **not** proved the general n.
- The p-adic layer scans over p^n ≤ 128 (p = 2), 81 (p = 3) and 125 (p = 5) found nothing for d = 6, 7, 8.
  Mixed 2·3 moduli do give examples for d = 7 and 8; see Section 3.4.

### 3.4 Mixed-modulus counterexamples, d = 7 and d = 8 (computer-verified)
Both are found by `src/cubes.c` (exhaustive hitting-set search in Z_36) and confirmed FREE by `src/chk.c` and an
independent Python DFS. K = 6Z_36 ≅ Z_6 has index 6.

- **d = 8.** A_36 = Z_36 \ {0, 6, 24, 30} = (Z_36 \ K) ∪ {12, 18}. Its density is 32/36 = 8/9 > 7/8, and it is 8-cube-free.
  It does contain a 7-cube, {1,1,1,1,1,7,7}.
  - Lifted to Z_72: |A| = 64 > 63 = 7·72/8, and A is 8-cube-free (checked directly in Z_72 by chk and by Python).
  - **Conj 2 fails for d = 8 at every N divisible by 72.** Meng's case (iii) covers only N = 2^l, so there is no conflict.
- **d = 7.** A_24 = Z_24 \ {0, 6, 18} = (Z_24 \ 6Z_24) ∪ {12}. Its density is 21/24 = 7/8 > 6/7, and it is 7-cube-free
  (chk and Python DFS agree; it contains the 6-cube {1,1,1,1,1,7}). The lift to Z_120 was also checked directly.
  - **Conj 2 fails for d = 7 at every N divisible by 168.**
  - A_36 = Z_36 \ {0,6,12,18,30} (density 31/36, giving N divisible by 252) and a density-7/8 example in Z_48 also work.
- **Minimality.** For d = 8, N = 72 is the smallest counterexample: N ≤ 56 is exhaustive, and N = 64 is covered by Meng's (iii).
  For d = 5, N = 80 is the smallest. For d = 7, the smallest is somewhere in (56, 168].
- **Search coverage** (`src/densescan.txt`, timeout 25 s per run): a dense d-cube-free set (density > 1 − 1/d) in Z_m was found
  - for d = 6: none for any m ≤ 56 (m = 57–60 timed out);
  - for d = 7: m = 24, 36, 48 (m ≤ 54 exhaustive);
  - for d = 8: first at m = 36, none for 37 ≤ m ≤ 55.

**Unifying pattern (conjectural; proved only for (m, ℓ) = (4, 4)).**
Take G = Z_{mℓ} and K = mG ≅ Z_ℓ, and let A = (G \ K) ∪ E with E ⊂ K \ {0} small.
- The density is 1 − 1/m + |E|/(mℓ).
- For |E| = 1 this beats 1 − 1/(m+1) exactly when ℓ ≤ m.
- The cube-free mechanism: every zero-sum-mod-K index set must have its sum in E, and E + E is disjoint from A.
  That forces "F1/F2" exactly as in the proof of Theorem 1.

Instances:
- Z_16, E = {8}, d = 5.
- Z_32 and Z_64 with E = {16} or {32}, d = 9 and d = 17.
- Z_24, E = {12}, d = 7.
- Z_36, E = {24}, d = 7.
- Z_36, E = {12, 18}, d = 8.
- Z_64, E = 16Z_64 \ {0}, d = 11.
- Z_81, E = {27, 54}, d = 11.

For prime m every nonzero k ∈ K equals m·u for some unit u. Then {u^{m+1}}-type cubes kill |E| = 1, and d = 6 = 5 + 1 resists.
This is consistent with the search: no 6-cube-free set of density > 5/6 exists in any Z_m with m ≤ 56.

---

## 4. Positive results (complete proofs)

### Lemma 1 (Meng's case split)
If A ⊂ Z_N is d-cube-free and D_{d−1}(x) ⊂ A for some x, then |A| ≤ (d−1)N/d.

*Proof.* If y, y+x, ..., y+(d−1)x ∈ A, then the multiset {x^{d−1}, y} has Σ* = D_{d−1}(x) ∪ {y + ix : 0 ≤ i ≤ d−1}, which lies in A.
Hence ⋂_{i=0}^{d−1} (A − ix) = ∅, and so d·|G \ A| ≥ N.
(If generators must be nonzero, the intersection is contained in {0}. Then d|B| ≥ N − 1, which still gives |A| ≤ (d−1)N/d by integrality.) ∎

So if A is a counterexample, its complement B meets every D_{d−1}(x), x ∈ G.

### Lemma 2 (averaging over random diagonals)
Let μ be a probability measure on G, and suppose B meets D_{d−1}(x) for every x in the support of μ. Define
ν(y) = Σ_{j=1}^{d−1} μ{x : jx = y}. Then |B| ≥ 1 / max_y ν(y).

*Proof.* 1 ≤ E_x Σ_j 1[jx ∈ B] = Σ_{y∈B} ν(y) ≤ |B| max ν. ∎

**Corollary.** If some μ has ν ≤ d/N pointwise, then Conj 3, and hence Conj 2, holds at (N, d).
By LP duality, such a μ exists if and only if the fractional cover number of {D_{d−1}(x)} ∪ {{0}} is at least N/d.

### Theorem 2
If d | N and every prime factor of N/d is ≥ d, then Conj 3 and Conj 2 hold at (N, d). In the diagonal-free case, in fact |B| ≥ N/d + 1.

*Proof.* Let H = dG and let μ be uniform on H_1 = 1 + dG, which has N/d elements.
- For x ∈ H_1, jx lies in the coset j + dG, so different j ∈ [d−1] land in different cosets, none of them H.
- jx = jx' with x − x' = ds means js ≡ 0 (mod N/d). Since gcd(j, N/d) = 1 for j < d, this forces x = x'.
- So the N/d sets D_{d−1}(x), x ∈ H_1, are pairwise disjoint and lie in G \ H, and ν ≤ d/N.
- Hence |B \ H| ≥ N/d, and 0 ∈ B ∩ H.

Combine with Lemma 1. ∎

(This is new for composite d. For prime d it equals Meng's (ii).)

### Theorem 3 (d = 4)
For every N: if A ⊂ Z_N contains no set {x, 2x, 3x} (x ∈ Z_N), then |A| ≤ 3N/4. Consequently Conjecture 2 holds for d = 4
and all N divisible by 4. This is new except for N = 2^l.

*Proof.* Write N = P·Q with Q = 3^b, 3 ∤ P, and identify Z_N with Z_P × Z_Q.

**The measure on Z_Q.** Define μ_Q by its value on each 3-adic layer L_k = {v_3 = k}, for 0 ≤ k ≤ b−1, where |L_k| = 2·3^{b−1−k}:
- μ_Q = 4/3^{b+1} on L_k for even k;
- μ_Q = 0 on L_k for odd k;
- μ_Q(0) = 9^{−c}, where c = ⌈b/2⌉. If b = 0, μ_Q = δ_0.

Total mass: (8/9) Σ_{i<c} 9^{−i} + 9^{−c} = 1.

**The measure on Z_N.** Let x = (p, q), with p uniform on Z_P and q ~ μ_Q, independent.
- 3 is invertible on Z_P, and 2 is invertible on Z_Q.
- μ_Q depends only on v_3, so it is invariant under ×2.
- Doubling on Z_P is at most 2-to-1.

Therefore, for y = (y_P, y_Q):
ν(y) ≤ (1/P)[ μ_Q(y_Q) + 2μ_Q(y_Q) + μ_Q^{(3)}(y_Q) ] = f(y_Q)/P,
where μ_Q^{(3)} is the push-forward of μ_Q under ×3.

**Claim: f ≡ 4/3^b.**
- On L_0: f = 3·4/3^{b+1}.
- On L_k with 1 ≤ k ≤ b−1: y has exactly 3 preimages under ×3, all in L_{k−1}. So f = 3(μ_k + μ_{k−1}) = 3·4/3^{b+1}.
- At 0: the preimages under ×3 are 0 and two points of L_{b−1}. So f(0) = 4·9^{−c} + 2μ_{b−1}.
  - b odd: 4/3^{b+1} + 8/3^{b+1}.
  - b even: 4/3^b + 0.

In every case f = 4/3^b. Hence ν ≤ 4/N, and Lemma 2 gives |B| ≥ N/4.

If x ≠ 0 is required in "{x, 2x, 3x}-free", the atom μ(0) = 9^{−c}/P loses at most 1/4 of an element. Then |B| ≥ N/4 − 1/4, which is enough when 4 | N.
For Conj 2, combine with Lemma 1. ∎

Exact rational check of ν ≤ 4/N for all N ≤ 120 and N ∈ {162, 216, 243, 324, 360, 486, 540, 729, 972} (129 values; the maximum always equals 4/N): `src/verify_d4.py`.

**Remark (general cheap bound).** μ uniform on 1 + dG gives, for every d | N, |B| ≥ N/(d·max_{j<d} gcd(j, N/d)) in the diagonal-free case.
Hence |A| ≤ (1 − 1/(d(d−1)))N always. This is weak, and Section 3 shows the sharp constant is not 1 − 1/d in general.

---

## 5. Computations and barriers

**Exhaustive hitting-set search** (`src/cubes.c`). Mode 0 uses all cubes. Mode 3 uses cubes plus the sets D_{d−1}(x); this is valid by Lemma 1.
Each run decides whether some B with |B| ≤ N/d − 1 meets every d-cube.
- d = 4: no counterexample for N ≤ 72 (now a theorem).
- d = 5: none for N ≤ 75 or N = 85. **N = 80 is a counterexample.** N ≥ 90 timed out.
- d = 6: none for N ≤ 60. d = 7: none for N ≤ 56. d = 8: none for N ≤ 56. d = 9: none for N ≤ 54.

Logs: `src/sweep1.txt`, `src/sweep3_partial.txt`, `src/n80_d5.txt`.

**Conj 3 (diagonal version) counterexamples found.** (d, N) = (5, 40) with B = {0,4,8,12,20,28,36} (as reported), and (8, 48).

Numerical fractional cover τ*(diag) < N/d, meaning Meng's split plus diagonal averaging is insufficient (`src/lpdiag.py`):
- d = 4: never, for N ≤ 400. This is consistent with Theorem 3.
- d = 5: N = 40, 80, 90, 120, 160, 180, 200, 240, 270, 280, ....
- d = 6: N = 48, 60, 72, 90, 96, ....
- d = 7: N = 84, 126, 140, ....
- d = 8: N = 48, 56, 72, ....

**Fractional covers of the cube hypergraph** (element 0 has weight 1). These are exact rationals and are checked against all cubes, not only minimal ones (`src/lp3.py`, `src/lp3.txt`).

| (N, d) | τ*(cubes) | τ*(cubes + diag) | N/d |
|---|---|---|---|
| (24, 4) | 162/31 | 46/7 | 6 |
| (36, 4) | 39/5 | 10 | 9 |
| (48, 4) | 348/35 ≈ 9.94 | 217/17 | 12 |
| (30, 5) | 126/23 | 7 | 6 |
| (40, 5) | 1184/173 ≈ 6.84 | 47/6 ≈ 7.83 | 8 |

So no weighting of cubes, even with rounding, proves the bound at (48, 4) or (40, 5). At (40, 5) even "split plus cubes" needs integrality.

**Mechanism.** Inside the N = 40 diagonal-free example, 5-cubes such as {1,1,1,16,16} use two generator values: x^3 together with y^2, where y lies in the index-4 subgroup.
The true counterexample at N = 80 removes exactly the residue classes that kill every such two-layer cube.
It is the same 2-adic layer phenomenon that, according to Ranđelović's summary, Long–Wagner highlighted in Z_{2^n}. I did not re-read their paper. It beats 1 − 1/d once d ≥ 5.

---

## 6. Gaps and open points (stated honestly)
- **Proved:**
  - Theorem 1 (hand proof plus computer checks).
  - Lemmas 1–2 and Theorems 2–3 (hand proofs; Theorem 3 also checked numerically).
- **Computer-verified only:**
  - The counterexamples for d = 9, 10, 11, 12, 17–21 (finite DFS checks in Z_m for m ≤ 81, plus the lifting lemma).
  - Exhaustive positive cases for small N.
  - The LP numbers. The LP rows marked exact are rigorous rational certificates; the lpdiag list is floating-point HiGHS output.
- **Not proved:**
  - The general family Z_{2^n} \ {0, ±2^{n−2}}.
  - Any statement for d = 5 when 16 ∤ N, such as N = 120. For N with 16 ∤ N and N/5 not coprime to 6, nothing is known beyond N ≤ 85.
  - The status of d = 6 (open; no counterexample in Z_m for m ≤ 56).
  - The general unifying family of Section 3.4.
  - The correct replacement threshold. Natural candidate: max(1 − 1/d, best p-adic layer density) for d | N; unknown.
- The counterexample is robust to the convention for zero generators. It uses Meng's Def 1.1–1.2 verbatim, with sums over index subsets of the multiset.

---

## 7. Files
- `REPORT.md`: this file.
- `dl/`: downloaded sources (`paper.pdf`/`.txt` arXiv v2, `ejc.pdf`/`.txt` journal version, `cf3.pdf`/`.txt` arXiv:2611.23559).
- `src/cubes.c`: exact hitting-set search. Usage: `cubes N d mode budget [maxsol]`.
- `src/chk.c`: independent check of whether a cube lies inside Z_m \ B.
- `src/verify_ce.py`: independent Python check of the N = 16 and N = 80 counterexample.
- `src/verify_d4.py`: exact check of the d = 4 measure.
- `src/layerscan.py`, `layerscan.txt`: scan over p-adic layer sets.
- `src/densescan.sh`, `densescan.txt`: scan over all Z_m for dense d-cube-free sets, d = 6, 7, 8.
- `src/lp.py`, `lp2.py`, `lp3.py`, `lpdiag.py`: LP and barrier computations.
- `src/findcubes.py`: lists the cubes inside a given set (used for the mechanism at N = 40).
- Logs: `src/sweep1.txt`, `src/sweep3_partial.txt`, `src/n80_d5.txt`, `src/lp3.txt`.

## 8. References
- Y. Meng, A note on cube-free problems, arXiv:2311.12318v2; EJC 33(1) (2026) #P1.16.
- Ž. Ranđelović, 3-Cube-Free Sets in Cyclic Groups, arXiv:2611.23559 (2026).
- J. Long, A. Z. Wagner, The largest projective cube-free subsets of Z_{2^n}, Eur. J. Combin. 81 (2019) 156–171; arXiv:1810.01225.
- Davenport constant of Z_n equals n (prefix-sum pigeonhole); used in Theorem 1, Step 1.
