# Review of `induction/proof.md` (m(n,3) = C(n-2,2)+4 for all n ≥ 7)

Reviewer: Opus sub-agent, 2026-12-20. No files outside this folder were edited.

## Verdict

**I found no mathematical error.** I checked every implication in §§1–6 line by line, and all the finite inputs reproduce. The remaining objections are about exposition (some reasons are left implicit, some bounds are loose, and the parent document is now stale). None of them is a gap in the argument. I would accept the proof once the minor fixes below are made.

## What was checked independently (all in this folder)

| Check | File / log | Result |
|---|---|---|
| All 36 template witnesses, with graphs rebuilt **from the proof's prose and table** rather than from `templates.py`. Distances by BFS, explicit triangle search. | `check_templates.py`, `check_templates.log` | 36/36 pass |
| Blow-ups exactly as §2 uses them: every ordinary vertex of the first family, and the last vertex of U in the (a,1,1) rows, duplicated 2, 3, 7 or 8 times. In the star rows the copies also form a clique, oriented at random. | same | 0 failures |
| §2 implemented literally (grouping, truncation, choice of row, duplication), on random G with n ∈ {13,…,20}: the degree-two case and the two-leaves case, marked and unmarked x, with adversarial complements. The resulting orientation of G is verified directly. | `simulate.py`, `simulate.log` | 2,500 trials, every row family exercised (star-6 21×, star-2 121×), 0 failures, no "impossible case" assertion fired |
| §4 implemented literally on planted groups of all types, n ∈ {13,14,16}, including the tight n = 13. Intermediates are chosen at random, and both (P,Q) orders are tried. | `simulate.py` | 4,998 orientations, 0 failures |
| **§§5–6 as a statement about F alone.** For every graph F on N ≤ 12 vertices with ≤ 2N−7 edges satisfying only (H1) distinct leaf neighbours, (H2) the triangle rule and (H3) the L-pair rule, F has two disjoint groups with no F-edge between them. These hypotheses are weaker than "no contraction (1)". The §§5–6 proof never uses n, so this is a faithful exhaustive test. | `groups_exhaustive.cpp`, `groups_exhaustive.log` | 0 counterexamples. At N = 12: 12,232,034 graphs, 67,780 satisfy the hypotheses. |
| Full base replay at n = 12: original `base12.cpp`, compiled with `-Wall -Wextra -Werror`, piped from geng 2.9.3 `-D9 12 0:17`. `geng -u` count. | `base12_fullreplay.log`, `base12_spotcheck.log` | PASS, 12,230,492 graphs in 25 s. Output **identical** to `induction/base12.log`. The geng count agrees. |

I also read `base12.cpp`'s `verify()` by hand. It decodes graph6 again in standard column order and requires exactly one arc per G-edge and none per non-edge. It rejects loops and out-of-range bits. "Reached" is the closed 3-step out-ball. A closed 3-walk in a loopless orientation without 2-cycles is a directed triangle. Marked means deg_G ≥ 6, which is c ≤ 5 at n = 12. The search never feeds into the verdict, so `verify()` is sound for the assertion.

## Step-by-step audit (key points; everything else checked and correct)

- **Statement.** C(n,2) − C(n−2,2) = 2n−3, so ≥ C(n−2,2)+4 edges means |E(F)| ≤ 2n−7. Bridgeless and connected gives δ ≥ 2. Conversely δ ≥ 2 with |E(F)| ≤ 2n−7 forces connected and bridgeless, since a side has ≥ 3 vertices and 3(n−3)−1 > 2n−7. The lower bound is fine: c is a cut vertex, so some clique vertex v has v→c, and d(t₁,v) ≥ 2+2.
- **Duplication.** Correct, including simultaneous duplication. Copies stay independent in the template, and G's extra edges are oriented arbitrarily.
- **§2, degree two.** |E(F−x)| ≤ n−4 gives ≥ 3 components. With ≥ 4 components a grouping with second-largest part ≥ 2 exists. With exactly 3, F−x is a spanning forest, so (n−3,1,1) has F[U] a tree. Truncated shapes are exactly the five templates. A part truncated from ≥ 4 to 3 always keeps an ordinary vertex to duplicate. Case analysis in U: no 1-, 2- or 3-path forces the double-star structure, and the "both have G-neighbours ⇒ 3-path" step is right. p and q cannot both be isolated in G[U]. The star exempt vertex has deg_G = 3.
- **§2, two leaves.** The bound n+d−6 is right. In the marked case C(d,2) > 2d ≥ n+d−6 for d ≥ 7. The concavity endpoints n−6 and (n−5)(n−6)/2 are right.
- **§3.** c_z = c_u+c_v−2i−s and ΔE(F) = −(i+s) are right. Outside degrees drop by ≤ 1, which needs δ(G) ≥ 3 (available). deg z ≥ n−7. Old marked vertices stay marked, since c'_w ≤ c_w. Both bullets follow.
- **§4.** All counts check for n ≥ 13: 2 candidates for each pair, ≥ n−12 ≥ 1 surviving q→r→p. The flips are edge-disjoint. Every vertex ends on a triangle, and all nine distance types are ≤ 3.
- **§5.** (2) and (3) are right, including (c_x−4)₊ = c_x−4 once |U| ≥ 4. The v_u are distinct, lie outside U, and the "≥ 3 good ones" count holds. The two groups have no cross edges. The isolated-edge variant (w(O)=6, |U| ≥ 4, ≥ 2 good v_u) also holds.
- **§6.** Isolated vertex and isolated edge, ≤ 2 leaves, l ≥ 6, C₅ case, double-star case (|I| ≥ 2, and |I| ≤ 1 forcing l = 7), star or edgeless case with the |I| ≥ 6 pair-consumption count (≤ 5 of the 20 triples, 10 splits) and the |I| = 5 case. All correct. In every case the common point y has multiplicity ≥ 4 or is a singleton's point with multiplicity 5, so y ∉ L, consistent with §5.

## Objections and fixes (none affects validity)

1. **The parent document is stale (needs fixing before publication).** `../proof.md` still says the arguments "leave 13 ≤ n < 512 outside their joint coverage". The new proof also depends on the parent's certified range 7 ≤ n ≤ 11, which I did not re-run here. Fix: update the parent's Result and final paragraph, or mark the n ≥ 512 section as superseded.
2. **The note about Problem 7 is unchecked.** I did not consult the cited paper. Confirm that Problem 7 asks for exactly C(n−3,2)+n+1 = C(n−2,2)+4 edges for d = 3 before asserting that "the graph does not exist".
3. **§2, mixed-edge and star-6.** The rows put the outside port at u, the first singleton. Add "swap u,v if q = v".
4. **§2, first family.** The duplicated vertex must be a **non-port** of the truncated part. That is automatic, since a truncated part holds ≤ 2 ports among 3 vertices, but say it. Also say that p is assigned to the smaller part index, since rows are unordered pairs.
5. **§5, "subfamily of L with no group".** Add the word *contained*. A group of the edge kind may have its degree-≤4 endpoint outside L. Only groups inside the subfamily are excluded.
6. **§5, simplification.** A v_u in S_x with c ≤ 4 would create an F-triangle u,v_u,x through an edge of small degrees, which §3 excludes. So the "≤ c_x−|U| belong to S_x" term is redundant. You can drop it or keep it, since the bound still holds.
7. **§6, three leaves.** The bound w(L) ≤ 11 is loose: the only extra vertex has c = 3, so w(L) ≤ 10. Harmless.
8. **§4, the n ≥ 13 requirement.** It enters as n−2−|Q|−6 ≥ 2 and n−12 ≥ 1. State it explicitly, because this is why the base is n = 12 and not 11.
9. **Reproducibility.** `replay-base.sh` defaults to an ephemeral `/tmp/...` geng path. Pin the nauty tarball checksum, or require GENG.

## Possible simplifications (optional)

- In §4 every vertex lands on a directed triangle, so marking only matters in §§2–3. Saying so clarifies why the assertion is closed under the induction.
- §§5–6 hold for F of any order. Stating them as a standalone lemma ("weight ≥ 14 with H1–H3 implies two separated groups") makes the n-dependence visibly confined to §§2–4. The exhaustive check above supports that lemma for N ≤ 12.
