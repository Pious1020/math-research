# arXiv:2611.20784, Conjecture 1.4: what one session found (n = 4, 6-vertex constraint level)

**Subsequent result.** The [sparse Ramsey obstruction](../proof.md) rules out the candidate $X_{59}$ discussed below by proving failure of ordinary amalgamation. The [six-vertex classification](../six-four/proof.md) now covers every single prohibition at this size in arity four. This report records the earlier search.

## Primary source (checked against the TeX source)
- M. Konečný, *On homogeneous hypertournaments*, arXiv:2611.20784, submitted 16 Nov 2026. https://arxiv.org/abs/2611.20784 . I read the TeX from https://arxiv.org/e-print/2611.20784 .
- **Conjecture 1.4** (label `conj:all-homogeneous`), verbatim: *Let n≥3 and let M be a countably infinite homogeneous n-hypertournament. Then exactly one of the following holds: (i) Age(M)=Forb(F) for a family F of finite pair-cancelling n-hypertournaments; (ii) n is odd and Age(M) is the class of even n-hypertournaments; (iii) n=3 and M is the countable homogeneous cyclic order.*
- Pair-cancelling (Def 3.1, due to Sullivan): X has at least n+1 vertices, and for every pair u,v and every linear order ≺ on X∖{u,v}, the values ω(u,v,x_1..x_{n-2}) on ≺-increasing tuples are not all equal. For n=4 this means: every pair link (a tournament on the other vertices) is non-transitive.
- Evidence in the paper: Thm 8.2 (classification of (n+1)-constrained classes; the negative direction is computer-assisted, with transfer lemmas and "two exceptional families", one handled probabilistically); arity 3 with constraints on ≤5 vertices (5 classes); Obs 8.3 (strict hierarchy). The weaker question "unbounded AP implies SAP?" is open.
- Related: Sullivan, *Ultrahomogeneous hypertournaments*, arXiv:2611.07292. Supplements and Lean code: https://github.com/shulda/hypertournaments (classification supplement PDF at `papers/hypertournaments_classification_supplement.pdf`).

## Proved here (short, rigorous)
**Lemma A.** Let M be a countably infinite homogeneous n-hypertournament, n≥3.
1. Aut(M) is (n−1)-transitive.
2. Aut(M) is transitive on n-sets and has exactly 2 orbits on injective n-tuples, which odd permutations swap.
3. acl(A)=A whenever |A|≤n−1.

*Proof.* Sets with at most n−1 points carry no relations, so any bijection between them is a partial isomorphism. Homogeneity then gives (1). All n-vertex hypertournaments are isomorphic, and the automorphism group of an n-vertex hypertournament is A_n; this gives (2).

For (3), take |A|≤n−2. By (1) the stabiliser of A is transitive on M∖A, which is infinite. Now take |A|=n−1 and let a be an enumeration of A. The type of b over A is ω(a,b)∈Z₂. Some automorphism fixes A setwise and acts on it as a transposition, since a transposed enumeration is a partial isomorphism. That automorphism maps {b: ω(a,b)=0} onto {b: ω(a,b)=1}. So the two orbits have equal size, and since they cover the infinite set M∖A, both are infinite. ∎

So any algebraicity first appears over sets of size at least n.

**Remark B (the δ route cannot give a counterexample; likely the same as your "switching cancellation").** Take n odd. If K is a switching-closed strong amalgamation class of (n−1)-hypertournaments, then δK is a strong amalgamation subclass of E_n. (Proof as in Prop 4.2: switch potentials until they agree on A, then amalgamate in K.) A δ-counterexample would need a nonempty switching-closed family of pair-cancelling (n−1)-hypertournaments, and none exists. Reason: switching by s on (n−2)-sets changes φ(u,v,W) by s(u∪W)+(terms not containing u), so choosing the values s(u∪W) can make the (u,v)-link constant. Every switching class therefore contains a member that is not pair-cancelling.

## Computation (new): arity 4, constraints on ≤6 vertices
The code is in `code/`: `ht4.c` (types), `check6.c`, `check8.c`, `cegar6.py` (CaDiCaL via pysat), `block59.py`.
- There are **68** isomorphism types of 6-vertex 4-hypertournaments (from 2^15 labelled ones; canonical form under S6 with sign twist). **8** of them are pair-cancelling (ids 60–67). So the conjecture predicts exactly **260** unbounded 6-constrained amalgamation classes: Forb(F) with F ⊆ {T_{4,0}} ∪ {60..67}.
- **Exact tests (all diagrams):**
  - one-point amalgamation over every base of 3, 4 and 5 vertices, using 7-vertex amalgams with all 1024 completions;
  - every allowed 6-type has a 7-vertex one-point extension, over all 2^20 extensions.
- **Sampled test:** one-point amalgamation over 6-vertex bases, with every one of the 2^15 completions searched for each sampled diagram.
- **Loop:** the SAT solver proposes a class that is *not* of the predicted form. The checkers either refute it with a sound learned clause, or the class survives. Across two runs this produced 15,505 learned clauses (in `code/learned_nonpred.txt`) and, in the final run, 14 survivors that pass all of the tests above. The loop was stopped at the time limit, so the search is **not exhaustive**.

### Candidate: Forb(X₅₉)
X₅₉ is on vertex set {0..5}. Its increasing 4-tuples with ω=1 are exactly 0124, 0125, 0234 and 0245; all other increasing 4-tuples have ω=0. In code it is `code 326`, with bit i = ω of the i-th 4-subset in lex order. It has trivial automorphism group (orbit 720).

Its pair links: 14 are cyclic, and exactly one, pair {3,5}, is transitive (order 4,0,1,2). So X₅₉ is **not pair-cancelling**, though only barely.

Forb(X₅₉) has a single minimal forbidden structure, X₅₉, and that structure is not pair-cancelling. So **if Forb(X₅₉) has AP, then its Fraïssé limit is a homogeneous 4-hypertournament that contradicts Conjecture 1.4**: (i) fails, and n=4 rules out (ii) and (iii).

Status:
- It passes every exact test above.
- It passes about 1.2M sampled 6-base diagrams.
- The block completions of Prop 3.3 do **not** work for it. `block59.py` finds explicit block-ordered embeddings of X₅₉ for each of the rules L0, L1, P0 and P1, all with cut (1,5): one point on each side, and {3,5} as the crossing pair. A proof of AP would need a new completion.

## Weaknesses (important)
- **My test battery is too weak to separate the candidate from known failures.** The 5-constrained class K_{T42} for n=4 also passes every exact ≤5-base test and the sampled 6-base test. But Konečný's Thm 8.2 says it fails AP. His supplement mentions large and probabilistic obstructions, so for n=4 the failures probably occur over larger bases. The survivors, Forb(X₅₉) included, are therefore **unverified candidates, not evidence against the conjecture**.
- Testing one-point AP over bases of size ≥6 is incomplete (sampled at 6, untested above 6). The SAT loop did not finish.
- The checkers are my own unreviewed C. Positive sanity checks pass: the generic class and Forb(60..67) both pass. Negative sanity checks rely only on the learned-clause volume.

## Next steps
1. Look for an AP failure of Forb(X₅₉) over larger bases. Run a CSP or SAT on the crossing 4-sets of B1 ∪ B2, with |A| = 7–12 and A chosen near X₅₉ minus a point, along the lines of Konečný's probabilistic family.
2. If none is found, look for a completion rule: make each crossing pair's link transitive, but in an order chosen to avoid the (u,v)=(3,5) pattern.
3. Before trusting the checker, reproduce Konečný's n=4 obstruction for K_{T42} with it.
