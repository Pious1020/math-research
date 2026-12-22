# A sparse Ramsey obstruction for hypertournaments

**Further results.** For a single forbidden type on six vertices, the classification is complete in [arity three](ternary/proof.md) and [arity four](six-four/proof.md). In arity four, eight of the 68 types give strong amalgamation and the remaining 60 fail ordinary amalgamation. For arities three and four [the packing theorem](quaternary/proof.md) covers every single prohibition on at least 13 vertices and certain families of prohibitions. The [array construction](ternary/large.md) gives smaller witnesses for large sizes in arity three. The full conjecture remains open here.

For an integer $n\ge3$, an $n$-hypertournament assigns a bit $\omega$ to each ordered $n$-tuple of distinct vertices, with the bit toggled by odd permutations. In particular we can specify all bits by giving their values in a chosen increasing order. A pair $a,b$ has a **constant ordered link** if there is an order on the rest for which $\omega(a,b,x_1,\ldots,x_{n-2})$ is constant on increasing tuples. An object on at least $n+1$ vertices is pair-cancelling if it has no such pair. Write $\operatorname{Forb}(\mathcal F)$ for the hereditary class omitting induced copies of every member of $\mathcal F$. The classification problem is [Konečný, Conjecture 1.4](https://arxiv.org/abs/2611.20784).

The **amalgamation property** (AP) requires that every two extensions of a common base embed in a further member with identical embeddings on the base. It permits the new vertices on the two sides to be identified. Every age of a homogeneous structure has AP, by aligning two embeddings of the base with an automorphism.

**Results.** The proposed candidate $\operatorname{Forb}(X_{59})$ fails ordinary AP. A finite template check gives 12 distinct failures of this kind in arity four with single six-vertex constraints. More generally, for every fixed $n\ge3$, the proportion of non-pair-cancelling $t$-vertex constraints $F$ for which $\operatorname{Forb}(F)$ has AP is at most
$$
 2^{-\binom{t-2}{n-1}+O_n(t\log t)}. \tag{1}
$$
This holds for labelled structures and for isomorphism classes counted uniformly. In particular the proportion tends to zero **within** the non-pair-cancelling constraints. The argument does not settle every single constraint or every family of constraints.

## 1. A sparse Ramsey family

Fix $r\ge1$, $m>r$ and $L\ge m$. There are arbitrarily large ordered vertex sets $V$ with a collection $\mathcal B$ of $m$-element blocks, each tagged by a bit, satisfying the following conditions.

* Every bit colouring of the $r$-subsets of $V$ has a block on which all $r$-subsets have the block's tag. Both tags occur.
* For every $W\subseteq V$ with $r\le |W|\le L$,
$$
  \sum_{B\in\mathcal B} (|B\cap W|-r)_+\ \le\ |W|-r. \tag{2}
$$
* Some $(r+1)$-subset of $V$ lies in no block. In fact the covered fraction tends to zero.

**Proof.** Put $v=|V|$ and $\epsilon=1/(2(L+1))$. Independently select each $m$-subset with probability $p=v^{r+\epsilon-m}$ and give each selected block a uniform independent tag. For any fixed colouring, take a finite two-colour Ramsey number $R=R_r(m,m)$. Every $R$-set contains a monochromatic $m$-set. Double counting gives at least $\binom vm/\binom Rm$ monochromatic $m$-sets. Each is selected with its correct tag independently with probability $p/2$. By the binomial lower-tail bound the probability that fewer than $c v^{r+\epsilon}$ survive is at most $\exp(-c' v^{r+\epsilon})$ for positive constants $c,c'$. The union bound over $2^{\binom vr}$ colourings tends to zero. The two constant colourings ensure both tags.

For a violation of (2) choose $w=|W|$ and a minimal subcollection of $j$ distinct selected blocks already violating it. With $i_b=|B_b\cap W|$ we have $i_b\ge r+1$, $j\le w-r+1\le L$ and $\sum_b(i_b-r)\ge w-r+1$. For fixed sizes the expected number of such choices is bounded by
$$
 O_{m,L}\big(v^{w+\sum_b(m-i_b)}p^j\big)
 =O_{m,L}\big(v^{w-\sum_b(i_b-r)+j\epsilon}\big)
 =O_{m,L}(v^{r-1/2}).
$$
This bound permits repeated exterior vertices when counting configurations. There are boundedly many size patterns. By Markov's inequality there is a realization with fewer than $v^r$ such violations, at most $v^{r+2\epsilon}$ blocks, and the simultaneous Ramsey property just proved. Delete one selected block from every offending configuration. Deleting blocks cannot create violations of (2), and $v^r=o(v^{r+\epsilon})$, so the colour condition survives. At most $\binom m{r+1}v^{r+2\epsilon}=o(v^{r+1})$ of the $(r+1)$-sets are covered. This proves the lemma. Taking $|W|=r+1$ shows that distinct blocks meet in at most $r$ vertices.

## 2. An explicit necessary condition for finite systems of constraints

Let $r=n-2$, and let $F$ have $t\ge n+1$ vertices, including a pair with a constant ordered link. Set $m=t-2$. Use a copy of $F$ in the order $a,b,1,\ldots,m$ for each tag $c=0,1$, placing the special pair so its link has value $c$. The two orders may differ. Exchanging $a,b$ supplies the other tag if needed.

Use §1 with $L\ge t$. Make an ordered base $V$ and two extensions $V\cup\{a\}$ and $V\cup\{b\}$, placing each new vertex first. Choose three background bits for increasing tuples in $V$, through $a$, and through $b$, respectively. On each block copy the restriction of its tagged pattern to the block and to the block with one new vertex, matching the base order. All assigned base tuples use $n$ base vertices and all assigned one-point tuples use $n-1=r+1$, so assignments from different blocks never conflict. Everywhere else use the background bits. If the two one-point backgrounds differ, the uncovered $(r+1)$-set ensures that $a,b$ cannot be identified. It also suffices that one tag has different one-point restrictions, since a block of that tag occurs.

Any amalgam would now give a colouring of the $r$-subsets by $\omega(a,b,x_1,\ldots,x_r)$ on increasing base tuples. A block matching its tag would realize $F$. Thus, if both sides omit a forbidden family containing $F$, AP fails. The same argument allows different forbidden targets of the same size for the two tags.

In particular, suppose $\mathcal F$ is finite with largest size at most $L$, and $\operatorname{Forb}(\mathcal F)$ has AP. For **each** choice of patterns and backgrounds as above distinguishing $a,b$, some member of $\mathcal F$ must occur on one side. Order its $w$ base vertices as inherited. They have a list of subsets $E_j$ of sizes $r+1\le |E_j|\le m$ with
$$
 \sum_j (|E_j|-r)\le w-r. \tag{3}
$$
Here $E_j$ are the intersections with relevant blocks. All deviations from background have their base vertices in one of these $E_j$, and the bits there are the restrictions of the corresponding ordered patterns. This is a finite test. We assume obstruction sizes at least $n+1$ throughout.

## 3. Counting the exceptional single constraints

Take $\mathcal F=\{F\}$ and use differing one-point backgrounds. On a side containing $F$, either $w=t$ (base alone) or $w=t-1$ (one new vertex). For fixed $n$, all possible labelled orders, designations of the new vertex, background bits and lists in (3) have at most $2^{O_n(t\log t)}$ descriptions. Indeed there are at most $w-r$ entries, and $\sum |E_j|\le(r+1)(w-r)$, so listing all vertex indices and separators takes that many bits up to a factor $O(\log t)$.

For each description grant arbitrary bits on every tuple allowed to differ from background, disregarding consistency with the templates. In the one-point case, at most
$$
 \sum_j \binom{|E_j|+1}{n}\ \le\ \binom{t-1}{n}+1
$$
bits are free. To see this put $z_j=|E_j|-r$, $b=m-r=t-n\ge1$. The budget is $\sum z_j\le b+1$, with $0\le z_j\le b$. The function $z\mapsto\binom{z+r+1}{n}$ is zero at zero and has nondecreasing forward differences by Pascal's identity. Moving units to the largest unsaturated coordinate gives a maximum at $(b,1,0,\ldots)$, allowing extra slots. For the base-only case the budget is $b+2$ and the function is $\binom{z+r}{n}$. For $b\ge2$ the same argument gives $\binom{t-2}{n}+1$. For $b=1$ there are no free base bits. Both cases are bounded by $\binom{t-1}n+1$.

On the other hand, fixing one pair and requiring all its link bits to be zero in a fixed order already gives $2^{\binom tn-\binom{t-2}{n-2}}$ different labelled non-pair-cancelling structures. Dividing the upper bound by this lower bound proves (1) by Pascal's identity. Passing to isomorphism classes costs at most $t!$, absorbed in the error term.

## 4. The six-vertex candidate

In arity four let $X_{59}$ have increasing positive tuples $0124,0125,0234,0245$ and all other increasing bits zero. Its pair $3,5$ has link constantly zero in the order $(4,0,1,2)$ and constantly one in the reverse order $(2,1,0,4)$. In both orders the base quartet has value zero, and the two one-point lists in lexicographic triple order are $0101$ and $1010$.

Take $r=2,m=4,L=6$ with all backgrounds zero. The two new vertices have different links on every selected block. The base has no copy of $X_{59}$ since in all 720 orders it has at least four positive tuples. A five-set of the base has budget three. If no whole block occurs, at most three triples have a nonzero one-point value. If a whole block occurs it costs two, supplies exactly two positive triples, and at most one further positive triple is available. But among orders of $X_{59}$ with all five base quartet values zero, the one-point list has weight four in six orders and weight six in six orders. This excludes a copy on either side. Section 2 proves failure of ordinary amalgamation. The 720-permutation statements are checked directly by [certify.py](obstruction/certify.py).

## 5. Reproducible finite extension

Encode increasing quadruples in lexicographic order, starting at the low bit. Sort orbit minima numerically and number from zero. [certify.py](obstruction/certify.py) recomputes all 68 orbits of the 32,768 labelled objects without a canonical labelling library. The [12 templates](obstruction/templates.json) give failures for single prohibitions numbered
$$
 24,33,46,48,52,53,54,55,56,57,58,59.
$$
Each row contains the forbidden index, the three background bits and the two tagged prescriptions of the form (quartet bit, first four triple bits, second four triple bits). It checks both possible monochromatic completions, the impossibility of identification, and an overestimate of side types.

On six base vertices at most two full blocks occur and if there are two they intersect in exactly two vertices. On five base vertices and a new point the possible cases are those of §4, allowing any marks in the prescribed full block. Without a full block three nondefault triples cannot all lie in one quartet by (2) on that quartet. For any side with no possible triple deviation none is generated. The [verification log](obstruction/certify.log) also lists the additional types that may be simultaneously omitted without affecting each obstruction. To replay, run `python3 obstruction/certify.py` with assertions enabled. The search that located the templates is separate from this verification.

**Remaining gap.** The local condition (3) can hold even though AP fails. The argument gives no converse, and leaves unresolved classes with constraints of low complexity, including possibly infinite families. Passing finitely many extension tests does not establish AP.
