# Final review of `classification.md`

## Verdict

The proof is correct. I found no mathematical error. I checked every symbolic family, every implication, every index and every interval in §1–§5 by hand. I also checked the 12 involution certificates and 6 of the template witnesses by hand.

There are a few rigor and wording gaps, listed in section 2. None of them changes a claim. Each has a one-line fix.

The main improvement is in section 3. Three short lemmas remove all 23 symbolic templates in `counts-certificate.json`. Only 9 explicit witnesses are left, and they are printed in this file. After this change, the only finite inputs are the counts for n ≤ 26 and 12 small pairings, and both can be checked by hand.

Files in this folder:
- `final_checks.py` and `final_checks.log` check the section 3 constructions at concrete powers. Each output is verified as a partition, with three distinct witnesses per case. A coverage audit runs for 27 ≤ n < 3^11. All checks pass in 2.2 s.
- `switch_small.py` and `switch_small.log` enumerate every partition of [a] for a ≤ 14 and list the available switches.
- `rerun_verify_counts.log` shows that the parent `verify_counts.py` still passes.

The earlier interrupted review (`../opus-count-review`, log: ALL REVIEW CHECKS PASS) covers the computational side independently. I used it for reference only.

## 1. What was verified by hand

**Statement.**
- f(1..26) matches all independent counters.
- The families do not overlap, because 3^{t+1}−3^t ≥ 18 > 11.
- The restrictions t ≥ 2 and t ≥ 3 for −6 are both needed. With t = 1, the statement would claim f(6) = 1. With t = 2 in the −6 family, it would claim f(3) = 2.
- Every n ≤ 14 has f ≤ 2. This justifies "smaller exceptions ≤ 14" in §5.

**§1.**
- An element P−s with a < s ≤ h lies in (P/2, P). The smallest power of three that is at least P−s is P, and three distinct entries sum to at most 3P−6. So the block sums to P and holds no second element above P/2.
- Mass identity (1): h(h+1)/2 − Σ_{s=a+1}^{h} s = a(a+1)/2. ✓
- a = 0, 1, 3 are forced. a = 2 gives exactly {1,2} or {3}+{1,2,P−3}.
- a = 5: a sum-1 block is impossible since 14 ≢ 0 (mod 3). This forces 15 = 9+3+3, so the sum-9 block is {4,5} or {9}. In the {9} case, targets 6, 7, 8 cannot split (4+5 = 9) and target 9 takes {4,5}. Only h ≥ 9 is needed; the text says h ≥ 13, which is harmless.

**§2.**
- Every block with sum 3T contains some T+i, because three entries ≤ T sum to at most 3T−3. The deviation forms are (i,i′,−i−i′) and (i,−b,−c), and every negative magnitude is at most 2j−1.
- Σ_S s = j(j+1)/2, and S ⊆ [h]. Small-only blocks have mass ≤ 15, so no small-only block can have sum T (such blocks exist, e.g. {2,h−1,h}, but mass rules them out).
- j = 2: (1,0,−1) and (2,0,−2) would both need 0.
- j = 3: 6 or 7 entries; divisibility by 3 forces 6. Two triples, one with two positive entries, whose sum must lie in S = {1,2,3}.
- j = 5: S = {1,2,3} ∪ X with ΣX = 9. X = {4,5} gives 10 or 11 entries, which is impossible. −9 needs (4,5,−9). Targets 4 and 5 are then forced ordinary, so the sum-9 block is {9}. ✓

**§3.** With k = 3r, 3r+1, 3r+2 (r ≥ 2) and k = 5, I wrote out every replaced triple in r:
- k = 3r: B_0 = (−6r,−3r,9r), B_r = (−5r,−2r,7r), B_{2r} = (−4r,−r,5r).
- k = 3r+1: A_0 = (−9r−3,1,9r+2), B_{r+1} = (−5r−1,−2r,7r+1), A_{2r+1} = (−7r−2,2r+2,5r).
- k = 3r+2: A_r = (−8r−6,r+1,7r+5), B_{2r+2} = (−4r−2,−r,5r+2), B_{3r+1} = (−3r−3,−1,3r+4).
- k = 5: A_0, B_2, A_3, B_4 = (−15,1,14), (−8,−3,11), (−12,4,8), (−6,−1,7).

For each family:
- The indices are below k and pairwise distinct. For k = 3r+2, B_{2r+2} ≠ B_{3r+1} needs r ≠ 1, which is why k = 5 is separate.
- The old and new multisets agree.
- Each new triple sums to 0 and has distinct entries. For k = 3r+2 this needs r ≥ 2 (3r+4 ≠ 5r+2 and −r ≠ −1).
- The third partition differs from the first (a replaced triple is gone) and from the negation, through A_0 or B_0 as stated.

I also checked the index lists `sel` in `count.py` against the interleaved order A_0, B_0, A_1, …:
- [1, 2r+1, 4r+1] = B_0, B_r, B_{2r}
- [0, 2r+3, 4r+2] = A_0, B_{r+1}, A_{2r+1}
- [0, 5, 6, 9] = A_0, B_2, A_3, B_4
- [2r, 4r+5, 6r+3] = A_r, B_{2r+2}, B_{3r+1}

**§4.**
- short has c ≥ a+1 on every row, and near has c ≥ q+1 on every row. Below these bounds the top interval would be empty or misplaced.
- Smallest instances: low [1,7] ∪ [20,34]; short [1,16] ∪ [65,68]; near [1,7] ∪ [20,34] ∪ [47,59]. All are disjoint.
- near needs R+c < P−R−c, which follows from P ≥ 3R and R > 2c = 14.
- The complements pair to the targets, since (c+1)+(R−c−1) = R and (R+c+1)+(P−R−c−1) = P. The union is exactly [1,n].
- Coefficient test: in near, Σw = 0 forbids (·,−1,1) entries, and then Σv = 0 forbids (·,1,0) entries. So (3^b,0,0) blocks are purely small. A sum-P block has exactly one entry near P−R and one near R.

**§5.**
- The halves are exhaustive because P is odd. §1 applies since a ≤ (P−3)/2 < h.
- short needs n ≥ T, which is 3T−15 ≥ T. ✓
- R ≤ T: otherwise R ≥ 3T and 3T−6 < (3T−1)/2, which is false.
- Lower half: 2j < T gives 2j+1 ≤ T.
- Hard case:
  - 3j > T implies 2j+1 ≤ Q, so the REPORT's lower half is exactly 2j+1 ≤ Q. The first such j is 11, and the free set is R = T+[−(j−2), j−2].
  - If 2j+1 > Q then 3j < T, since 3j = T is impossible for j ≡ 2. Then T > 3j ≥ Q, so T ≥ 3Q.
  - e = Q−1−j ≡ 0 and (Q−1)/2 ≡ 1, so N ≡ 1 (mod 3).
  - N = (Q−1)/2 − e ≥ 34 when Q ≥ 81.
  - The radius is M−2 (M ≡ 2) or M−3 (M ≡ 0), so it is divisible by 3. It is at least 15, more than the stated 9.
  - The remaining cases are j = 8 (Q = 9) and j ∈ {20, 23, 26} (Q = 27). The cases j = 14, 17 have e = 12, 9.
  - The assembly checks hold: Q+Δ ⊆ [2e+3, 2j−1], Q−2N−1 = 2e, and [−e, j−2] = [−e,e] ∪ (e+[1,2N−2]).

**Certificates (12 pairings).** I checked by hand that each pairing covers [1,2N−2] with distinct sums. Δ then has N elements and the listed blocks are zero-sum. No two elements sum to Q:
- N = 4: the only positive element is 6, so no pair sums to 9.
- N = 7: the largest possible sum is 12+8 = 20 < 27.
- N = 10, 13: the only candidates are 18+9, 11+16, 24+3, 20+7 and 9+18, and the second element is absent each time.

Certificate 3 of N = 13 has odd positive δ = 1, 11. This is why the text correctly says "check directly" and does not rely on parity.

**Citation.** GN v3's third `theorem` is `t-unique`. The counting conjecture is the next sentence, and the 844 range is stated two lines later. 21, 75, 237 and 723 are all at most 844. ✓

## 2. Errors, gaps and fixes

1. **The source link is inconsistent.** Line 11 links B–B to `hub.valency.io/works/W_afhznbdx`. The recursion notes and the saved source (`opus/sources/bb/hexagon.html`) identify the paper as hexagon:2610.00364v1 (hexagonmath.org), with the Zenodo DOI 10.5281/zenodo.23455972. I could not check the valency link, since no remote access was allowed. *Fix:* cite the identifiers used in `opus/REPORT.md`.
2. **The reason for the target sum in §2 is not stated.** The text asserts that T−s (s ∉ S) needs complementary mass s, but does not give the reason. *Fix:* add "A block of sum 3T contains an entry above T, since three entries ≤ T sum to at most 3T−3. So the 3T-blocks are exactly the listed triples, and every other block containing T−s > T/2 has sum T."
3. **The induction is never stated.** *Fix:* add "We prove the classification C(n) by strong induction, using the existence theorem as a black box. C(a) for a < n is used only in the upper-half reflection step."
4. **The greedy forcing step is informal.** "This follows in increasing order of s…" should be stated as an invariant. *Fix:* "If every available number below s is already used and s is available, target s takes {s}. Then the invariant holds at s+1." The special cases (a = 2, 5; j = 2, 5) start this invariant after the displayed choices.
5. **The definition of S in §2 is ambiguous.** "The set of these positive magnitudes" should read "the set of s > 0 with T−s in one of these triples".
6. **Two reasons are conflated in §4.** "Odd target sums give no fixed points. Thus the symbolic witnesses remain distinct" mixes two facts. Odd sums make the complement pairing well defined. Distinctness comes from evaluation being injective on the disjoint intervals.
7. **Minor:**
   - §1: "because h ≥ 13" can become h ≥ 9.
   - §5: "radius … at least nine" is in fact at least 15.
   - §5: "the smaller listed exceptions are at most 14" should say "every exception not of the form R+q with R ≥ 27 is at most 14 (indeed f(n) ≤ 2 for all n ≤ 14)".

## 3. Improvement: a template-free proof

### Switch Lemma (upper half)

Let P = 3^m, h = (P−1)/2, 0 ≤ a < h and n = P−1−a. Let π be a good partition of [a], and set ρ₀(π) = π ∪ {{y, P−y} : a < y ≤ h}. Suppose B ∈ π and ∅ ≠ C ⊆ B with |C| ≤ 2, |B∖C| ≤ 2 and y := ΣC ∈ [a+1, h]. Replace B and {y, P−y} by C ∪ {P−y} (sum P) and (B∖C) ∪ {y} (sum ΣB). The result ρ_{B,C}(π) is a good partition of [n].

The map is injective, and its image is disjoint from every ρ₀(π′):
- In ρ_{B,C}, y is the unique target whose top element P−y is not paired with y. Its block gives C.
- The block of y gives B∖C.
- π is the set of blocks inside [a], plus B.

Hence f(n) ≥ Σ_π (1 + #switches of π).

The case C = B (|B| ≤ 2, ΣB a power of three in (a, h]) is the move behind §1's second partitions for a = 2 and a = 5.

### Replacing `short` (a = 4, 6, …, 14 with P ≥ 81, so h ≥ 40 > 2a−1)

One partition of [a] with two switches is enough. Each C below has ΣC > a.

| a | π | two switches C |
|---|---|---|
| 4 | {1},{2,3,4} | {2,3}, {2,4} |
| 6 | {1,2},{3,6},{4,5} | {4,5}, {3,6} |
| 7 | {1},{2,7},{3,6},{4,5} | {4,5}, {3,6} |
| 8 | {1,8},{2,7},{3,6},{4,5} | {4,5}, {3,6} |
| 10 | {1},{2,7},{3,6},{4,5},{8,9,10} | {8,9}, {8,10} |
| 11 | {1,8},{2,7},{3},{4,5},{6,10,11},{9} | {6,10}, {6,11} |
| 12 | {1,2},{3},{4,5},{6,10,11},{7,8,12},{9} | {6,10}, {7,8} |
| 13 | {1},{2,3,4},{5,9,13},{6,10,11},{7,8,12} | {5,9}, {6,10} |
| 14 | {1,2},{3},{4,5},{6,10,11},{7,8,12},{9},{13,14} | {13,14}, {6,10} |

a = 9 is the one case with no switch: the unique π_9 has only sum-9 blocks, and 9 ≤ a. Three explicit witnesses on [1,10] ∪ {P−10} work, with pairs {y, P−y} for y ≥ 11 added:
- π_9 ∪ {10, P−10}
- {3,7,P−10}, {8,9,10}, {1,2,6}, {4,5}
- {4,6,P−10}, {8,9,10}, {1,3,5}, {2,7}

### Replacing `low` (j = 4, 6, 7)

[n] = [T−j−1] ⊔ (T+[−j,j]), and the second set is good by L1, since j ≢ 2. So f(T+j) ≥ f(T−j−1). The values T−5, T−7, T−8 are not exceptional (for T = 27 they are 22, 20, 19), so f ≥ 3 by induction.

The same inequality gives every lower-half j ≢ 2 (mod 3) outside {0,1,2,3,5} except (T,j) ∈ {(27,12), (27,13)}. So §3 is needed only in the hard case and for n = 39, 40.

### Replacing `near` (a = R+q, R ≥ 27, P ≥ 3R)

- **q < 0** (a′ = −q−1 ∈ {0,1,2,3,5}): §1's partition of [R−1−a′] contains {10,R−10} and {11,R−11}. Switch them with C = B and y = R. This works because a < R ≤ (3R−1)/2 ≤ h. So f ≥ 3.
- **q ∈ {1,2,3,5} and P ≥ 9R:** §2's partition of [R+q] has a 3R-triple B ∋ R+1 with B ⊆ [R−9, R+5]. Its three 2-subsets have sums in [2R−17, 2R+9] ⊆ (a, h], since R ≥ 23 and h ≥ (9R−1)/2. So f ≥ 4.
- **q ∈ {1,2,5} and P = 3R** (so R = T and n = 2T−1−q): [n] = [q] ⊔ (T+[−ℓ,ℓ]) with ℓ = T−1−q ≡ 1, 0, 0 (mod 3) and ℓ ≥ 21. §3 gives f ≥ 3. This is GN case (c) used past the midpoint.
- **q = 0 (every P ≥ 3R) and q = 3 (only P = 3R):** no switch exists. For q = 0 every block of π_R has sum ≤ a. For q = 3 with P = 3R every pair sum is ≥ 2R−3 > h. Use these hand-checkable witnesses (here m = P−R), adding {x, R−x} for c < x < R/2 and {x, P−x} for R+c < x < P/2:
  - q = 0 (c = 3):
    - (i) {m−3,R+3} {R−3,3} {m−2,R+2} {R−2,2} {m−1,R+1} {R−1,1} {R}
    - (ii) {m−3,R+3} {R−3,3} {m−2,1,R+1} {R−2,R,R+2} {m−1,R−1,2}
    - (iii) {m−3,R+3} {R−3,1,2} {m−2,R+2} {R−2,m−1,3} {R−1,R,R+1}
  - q = 3 (c = 6):
    - (i) {m−6,R+6} {R−6,6} {m−5,R+1,4} {R−5,R+2,R+3} {m−4,R−1,5} {R−4,R,R+4} {R−3,R−2,R+5} {1,2} {3}
    - (ii) {m−6,R+6} {R−6,6} {m−5,R+5} {R−5,5} {m−4,R+4} {R−4,4} {R−3,R+1,R+2} {R−2,R−1,R+3} {R} {1,2} {3}
    - (iii) {m−6,R+6} {R−6,R+1,R+5} {m−5,R,5} {R−5,R+2,R+3} {m−4,R−2,6} {R−4,4} {R−3,R−1,R+4} {1,2} {3}

Every block sums to R, 3R or P. Each witness covers exactly [1,c] ∪ [R−c,R+c] ∪ [m−c, m−q−1]. I checked this by hand.

### Net effect

The JSON template section and the coefficient-test machinery can be deleted. The finite input is then:
- the counts for n ≤ 26;
- the 9 witnesses above;
- the 12 involution pairings for (Q,N) = (9,4), (27,7), (27,10), (27,13), which can be printed inline.

The table in §4 can be replaced by the Switch Lemma, roughly 15 lines. `final_checks.py` checks every branch:
- upper a ≤ 14: 50 (a,P) cases;
- near: 150 (R,P,q) cases;
- low: 18 (T,j) cases;
- coverage: every 27 ≤ n < 177147 is assigned a valid method.

### Possible next step (not verified)

The Switch Lemma also works at level T in the hard case. Swap a 3Q-block of F with a pair {y, T−y} of E. A rough check suggests this replaces the four involution certificates whenever T ≥ 9Q. The only cases left would be n ∈ {35, 101, 104, 107}, which are small enough for direct witnesses. I have not checked this.
