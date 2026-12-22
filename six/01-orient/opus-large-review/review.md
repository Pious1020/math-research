# Review of `../proof.md`, focused on §§3–6 (m(n,3) = C(n−2,2)+4 for n ≥ 512)

Reviewer: independent pass (Opus). I worked only in this folder and changed no parent files.
Files here: `inequalities.py`/`.log` (exact rational scan of every numeric inequality, n = 13..3000), `simulate.py`/`.log` (the §§4–6 constructions run literally at n = 512 on adversarial graphs, then checked for diameter ≤ 3), `negative_controls.py`/`.log` (checks that the diameter checker rejects bad orientations), `threshold_scan.py`/`.log` (how far the threshold 512 can be lowered).

## Verdict

**I found no gap that breaks the argument.** I checked every inequality, case split, path direction and independence claim in §§3–6 by hand. All of them hold for every integer n ≥ 512. The large-order theorem m(n,3) = C(n−2,2)+4 = C(n−3,2)+n+1 is proved as written, up to the minor presentation points listed below. None of these points needs a new idea.

The hypotheses match arXiv:2508.17569. The paper defines m(n,d) as the least m such that every bridgeless graph (the paper's definition of bridgeless includes connected) of order n and size ≥ m has an orientation of diameter ≤ d. Conjecture 4 states m(n,d) = C(n−d,2)+n+2 for 2 ≤ d ≤ n−2. The proof gets m(n,3) = C(n−3,2)+n+1, which is one less. So Conjecture 4 fails for d = 3 and every n ≥ 512. It also follows that the paper's Problem 7 (find a graph of size C(n−d,2)+n+1 with no orientation of diameter ≤ d, for d = 3, 4) has **no** solution when d = 3 and n ≥ 512. The proof could say this explicitly. The §1 graph has size C(n−d,2)+n, one less than Problem 7 asks for, so it does not answer Problem 7. It gives the matching lower bound.

## Section-by-section checks (what was verified)

**Reduction.** Let G have min degree ≥ 2 and ≥ C(n−2,2)+4 edges. Then G is connected and bridgeless. Each side of a bridge (and each component) has ≥ 3 vertices, so such a graph has at most C(n−3,2)+4 < C(n−2,2)+4 edges. So "only minimum degree two" is correct. The number of missing edges is C(n,2) − C(n−2,2) − 4 = 2n−7.

**§3.**
- Sizes: |U| > (n/4−1) − n/10 − 1 = A, and likewise for V.
- U ∩ V = ∅ and u ∉ V, v ∉ U. So the 3m edges uu_i, u_iv_i, v_iv are pairwise distinct, and the 3-paths are edge-disjoint.
- Each prescribed edge lies on at most one path of an edge-disjoint family, so at most 2 paths are lost.
- The endpoint count is ≤ 4n/A, using Σ non-degrees = 2·missing ≤ 4n. The matching loss is ≤ (#U–V non-edges)/|V| ≤ 2n/A, because each non-edge lies in exactly one cyclic shift.
- Exact check at n = 512 with floored exponents: term₁ < 0.1980, term₂ < 0.3274, sum < 0.5254.

**§4.**
- At most two low vertices: edges meeting three vertices ≥ (C(n−2,2)+4) − C(n−3,2) = n+1 > 3n/4.
- For one low vertex: missing(H) ≤ 2n−7 − (n−1−t) = n+t−6.
- Poor-pair endpoints ≤ (5n/2)/A < 18 (17.11 at n = 512). So for t ≥ 19 at least t−17 ≥ 2 neighbours of x avoid every poor pair.
- For t ≤ 18:
  - Two disjoint poor pairs need > 9n/5−10 missing edges. Only the ≤ 4 cross edges can be double counted.
  - Two poor pairs sharing u need > 4n/5 + d − 5 ≥ 21n/20 − 6 missing edges. The only double count is vw. This needs n > 20t, i.e. n > 360. Both bounds are true.
- For t ∈ {2,3}, a non-adjacent pair with no common neighbour forces n−2 > n+t−6 missing edges, so every pair of H is at undirected distance ≤ 2. The prescribed ≤ 2 arcs are exactly what is needed:
  - pair {p,r}: p reaches r within 2;
  - pair {r,q}: r reaches q within 2;
  - pair {p,q}: one request.
- Then x→p reaches everything in ≤ 1+2 steps, and everything reaches q→x in ≤ 2+1 steps.

**§5.**
- missing(H) ≤ d+e−i−4 < n/2−4, so every pair of H has > n/2 common neighbours, and the diameter-2 union bound is tiny.
- i = 1: (d−1)(e−1) − (d+e−5) = (d−2)(e−2)+2 > 0.
- i = 0, one common vertex: (d−1)(e−1) − (d+e−4) = (d−2)(e−2)+1 > 0.
- i = 0, no common vertex (star bound, d ≥ e ≥ 2): de − d − (d+e−4) = d(e−2) − e + 4 > 0.
- The two prescribed arcs b₁→c₁ and c₂→b₂ can only lie on one edge if b₁ = c₂ and c₁ = b₂. In that case they are the same arc in the same direction, so there is no conflict.
- Edges at x and y are distinct, because b₁ ≠ b₂ and c₁ ≠ c₂.

**§6.**
- b = e−1 ≥ 2 because ≥ 4 edges meet {x,y}. missing(H) ≤ b−2.
- Choosing q:
  - a ∈ W: ≤ b−2 members of J are rejected.
  - a ∈ J unsuitable: a's own missing edge to W plus one distinct missing edge per rejected candidate gives ≤ b−3 rejections among b−1 candidates.
- p₀ exists: missing edges from q into P are ≤ b−2 (≤ b−3 if a ∈ P, because of a's edge to W).
- b ≥ 3, trial probabilities for an intermediate universal w ∉ {a,s,t} (with |P| ≥ 2):
  - (W,W): 1/4.
  - (P,P): (1/4)/(1−2^{−|P|}).
  - (W,P): ½·(½−2^{−|P|})/(1−2^{−|P|}) ≥ 1/6.
  - (P,W): ≥ 1/4.
  - Reaching q: ≥ ½, because w→q is forced for w ≠ a. This is why a is excluded.
- The trials are independent across w: they use the W–W edges sw, wt and the group of edges from w to P, and the groups are independent across w. No prescribed arc lies inside H−q.
- The routes through x, y and q are all correct:
  - q→y→P→W;
  - q→a→x, or q = a→x;
  - y reaches a by y→a, by y→p→a, or by y→p₀→q = a;
  - x→y→p₀→q.
- b = 2: H is complete and a ∈ {q} ∪ W. Every listed route was checked, including a ∈ W reaching q through an out-neighbour in the tournament.

**Computation.**
- `inequalities.log`: every inequality used holds for each integer n in [512, 3000] with exact rationals. Beyond 3000 the monotonicity argument below covers it.
- `simulate.log`: 35 adversarial configurations, 3 random completions each, all PASS at n = 512. Most are tight, with exactly C(n−2,2)+4 edges. They cover:
  - §4: t = 2, 3 with the poor pair = {p,q}, meeting p only, meeting q only, or neither; also t = 10 and t = 40.
  - §5: i = 0/1; 0, 1, or 2 common vertices; star-shaped missing sets; d,e up to 120.
  - §6: b = 2, 3, 4, 5, 7, 100, 126 with a in W, a in J and suitable, or a in J and unsuitable. Missing edges are concentrated at a, at q's P-side, or on one W-vertex.
- `negative_controls.log`: the checker rejects the §1 lower graph in 3 of 3 runs. It also rejects §6 when q→y is reversed.

## Objections and fixes (all minor; none affects validity)

1. **Monotonicity of the ratio constants is not stated.** The text proves only that the exponential terms decrease, and `constants.py` checks 4n/A < 28, 2n/A < 14 and (5n/2)/A < 18 at n = 512 only. *Fix:* add one line. With A = 3n/20−2, these quantities equal 80n/(3n−40), 40n/(3n−40) and 50n/(3n−40). All three decrease for n > 40, with limits 80/3, 40/3 and 50/3. Also note that n/20 > 18 and 4n/5 > 22 increase with n.
2. **§3 endpoint count wording.** "Fewer than 4n/A+1 … we use 28" is loose. The count is an integer ≤ 4n/A < 28, so it is ≤ 27. *Fix:* say "at most 27 endpoints, hence at most 27·26 ≤ 28·27 ordered poor pairs".
3. **§3 edge-disjointness of the 3-paths is asserted, not justified.** *Fix:* add that the u_i are distinct and the v_i are distinct, and u ∉ V, v ∉ U. So the edges uu_i, u_iv_i, v_iv are pairwise distinct, and each prescribed edge meets at most one path.
4. **§6 (b ≥ 3) relies on w being universal without saying so.** The formulas (1/4)/(1−2^{−|P|}) and (½−2^{−|P|})/(1−2^{−|P|}) need N(w) ⊇ P. *Fix:* say so. Also, the edges between q and P∖{p₀,a} are never oriented. *Fix:* add "orient all remaining edges arbitrarily", as §4 does.
5. **§6 (b ≥ 3) trial count is conservative.** Excluding a, s and t still leaves ≥ n−1−3b > n/4+2 trials, not just > n/4−3. This is harmless, but the exponent could be n/4+2.
6. **§6 "every core vertex reaches x via a in ≤ 3"** combines three facts: the diameter of H−q is ≤ 2, q→a when a ≠ q, and distance to q is ≤ 2 when a = q. *Fix:* spell out the three cases in one sentence each.
7. **The threshold can be lowered for free.** With exactly the same constants, every inequality holds for all n ≥ 480. The binding one is (2), checked exactly on 480..3000; all others hold from n ≤ 361. Replacing the poor threshold n/10 by βn does not help much: the best grid value is n ≥ 475 at β ≈ 0.10, and β ≥ 0.12 breaks the §4 shared-vertex bound. So the uncovered window is 13 ≤ n ≤ 479 with this method. Closing it needs a different argument for the first union-bound term, or computation.
8. **Statement scope.** Point out that the result answers Problem 7 of arXiv:2508.17569 negatively for d = 3 at all n ≥ 512, and also at the certified orders 7..12 (d = 3) and 7..10 (d = 4). The formula M_d(n) must not be read as covering d = 2, or n = d+2 (for example m(5,3) = 8 ≠ M_3(5) = 7). The text restricts n correctly, but one sentence would prevent misreading.

I did not re-run the finite certificates of §2; they are outside this review's focus. I re-derived the §2 reduction to exactly M_d(n) edges: ear argument, with M_d(n) ≥ 2n−3 in every listed case, tight at d = 4, n = 7. At these sizes, min degree ≥ 2 with M_d(n) edges already forces bridgelessness, so geng `-d2` covers exactly the needed graphs.
