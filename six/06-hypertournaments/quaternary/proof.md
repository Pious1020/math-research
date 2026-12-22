# Large forbidden hypertournaments in arities three and four

**Theorem.** In arity $k=3$ or $4$, let $F$ be a hypertournament on $t\ge13$ vertices. The following are equivalent.

1. The finite hypertournaments omitting $F$ have ordinary amalgamation.
2. They have strong amalgamation.
3. The prohibition $F$ is pair-cancelling.

There is also a result for families. Put $h=k-1$, $c_2=24$, $c_3=240$, and
$$
 b_h(w)=\max\{1,\ \binom{w-1}h-\lceil w\log_2 w\rceil-c_h\}.
$$
Let $\mathcal F$ be a nonempty, possibly infinite family with smallest size $t\ge13$ and at most $2^{b_h(w)}$ isomorphism types on $w+1$ points for every $w\ge t-1$. If **one of its smallest** members fails to be pair-cancelling, then $\operatorname{Forb}(\mathcal F)$ fails ordinary amalgamation. In particular, for equal sizes the equivalence above holds with (3) requiring every member to be pair-cancelling. No unboundedness hypothesis is needed.

This is a partial result on [Konečný, Conjecture 1.4](https://arxiv.org/abs/2611.20784). It leaves open, among other cases, families having only pair-cancelling smallest prohibitions and a larger non-pair-cancelling minimal prohibition. For arity three the [array argument](../ternary/large.md) gives a smaller witnessing base in its range. There are separate six-point results for [arity three](../ternary/proof.md) and [arity four](../six-four/proof.md).

Here are the main ingredients. We pack ordered copies of the two one-point restrictions of a prohibition so every potential joint link completes one of the copies. A variable counting argument on all remaining orientation bits keeps both sides free of prohibitions. Most of the proof uses only a greedy packing and the largest intersection of a forbidden copy with a block. Two refinements are needed near the lower cutoff. The only computer-assisted step consists of integer inequalities in §7.

## 1. What is to be packed

A $k$-hypertournament is a bit function $\omega$ on ordered $k$-tuples of distinct vertices, with odd permutations toggling its value. A pair $a,b$ is flat if there is an order on the remaining vertices in which $\omega(a,b,\cdot)$ is constant on increasing $(k-2)$-tuples. A structure of size at least $k+1$ is pair-cancelling if it has no flat pair.

If all prohibitions are pair-cancelling, two allowed one-point extensions can be amalgamated with distinct new points $a,b$ by setting $\omega(a,b,\cdot)$ constant in any base order. Every new prohibited copy would have this flat pair. This gives strong amalgamation for general finite sides by adjoining the points of the first side one at a time, at each step extending the new one-point extension successively over the points of the second side. Strong amalgamation implies ordinary amalgamation, which permits identifications.

For the converse take a smallest prohibition $F$ with a flat pair. Write $m=t-2\ge11$. Order $F$ as $a,b,1,\ldots,m$ so that the indicated link bit is zero on increasing tuples. Use also the listing with $a,b$ exchanged for bit one. We seek a base of $N$ points, one of them reserved, with ordered $m$-point blocks avoiding the reserved point. Distinct blocks must meet in fewer than $h$ vertices.

* For $h=2$, a block also has a tag $0$ or $1$. Every two-colouring of the base points must have a constant block matching its tag.
* For $h=3$, every tournament on the base must have a block with all arcs forward in **that block's order**. Use the zero listing on every block.

On a block prescribe all base $k$-tuples and all tuples with one new point and $h$ block points as in the indicated listing of $F$. These prescriptions are compatible because each $h$-set belongs to at most one block. Through one $h$-set containing the reserved point require opposite bits for the two new points. This prevents identification in any amalgam. The remaining base bits are independent and fair. In most cases fix all one-point bits arbitrarily subject to these prescriptions. For $h=3$ and $m=11,12$ choose all unprescribed link bits fairly and independently, using a single independent coin with opposite signs for the distinguished $h$-set.

Every amalgam would give a colouring of the points for $h=2$ or a tournament for $h=3$ by the link through the two distinct new points, taking zero to denote a forward arc. A matching block gives $F$. Thus we need only make the two sides individually allowed.

## 2. A greedy packing estimate

Write $(m)_h=m!/(m-h)!$, $D_0=\binom mh(m)_h N^{m-h}$ and $C=\binom m{h-1}$. Set
$$
 N=\left\lceil \frac{a(m)_h^2 2^C}{h!(h-1)!}\right\rceil,\qquad
 a=\begin{cases}2 & h=3,\ m=11,12,\\65/64 &\text{otherwise}.\end{cases} \tag{1}
$$
Use all ordered injections into the $N-1$ unreserved points, with both tags for $h=2$. Join two candidates if they intersect in at least $h$ points. Each closed neighbourhood has size at most $D=\tau D_0$, where $\tau=2$ for $h=2$ and $\tau=1$ for $h=3$. Choose $h$ points of the candidate, give them distinct positions in its neighbour, then complete the order.

For any fixed colouring or tournament let $S$ be its good candidates. We claim
$$ |S|\ \ge\ (99/100)\tau N^m 2^{-C}. \tag{2} $$
For colours of sizes $u,v$ among unreserved points, count $(u)_m+(v)_m$, with falling factorials zero below $m$. By convexity of $(z-m+1)_+^m$ the count is at least $2^{1-m}(N-2m+1)^m$. In a tournament on $n$ points the number of forward ordered $m$-tuples is at least
$$ 2^{-\binom m2}(n-2^{m-1}+1)_+^m. $$
Induct starting at $m=1$. Sum the lower bound for $m-1$ inside each out-neighbourhood and use convexity and mean outdegree $(n-1)/2$. This gives $2^{-\binom m2}n(n-2^{m-1}+1)_+^{m-1}$ for $m\ge2$, which suffices. Inserting $n=N-1$ proves (2) by Bernoulli's inequality. Indeed (1) gives $N\ge100m(2m-1)$ for $h=2$ and $N\ge100m2^{m-1}$ for $h=3$ at $m\ge11$. In particular
$$ |S|/D\ \ge\ (99/100)aN^{h-1}/(h-1)!. \tag{3} $$

Take a uniform remaining candidate, retain it and delete its closed neighbourhood, repeating to exhaustion. For a graph of closed degrees at most $D$, the probability that this procedure misses a specified $S$ of size $s$ is at most $2^{-s/D}$. To prove this, induct on the number $M$ of candidates. On choosing $u\notin S$ the new good count is $s-d_u$ where $d_u=|S\cap N[u]|$. The induction bound averaged over the first choice is at most
$$
 \frac{2^{-s/D}}{M}\sum_{u\notin S}2^{d_u/D}
 \ \le\ \frac{2^{-s/D}}M(M-s+\sum_u d_u/D)\ \le\ 2^{-s/D}.
$$
Here $2^z\le1+z$ on $[0,1]$ and $\sum d_u\le Ds$. The empty case is immediate. By (3), $(99/100)(65/64)>1$ and there are at most $2^{N^{h-1}/(h-1)!}$ choices of the link. This proves the required packing property. For the two special parameters we need the additional control in §3.

## 3. Sparse uncovered links for $h=3$, $m=11,12$

For every set $U$ of $j\le m$ points and $z\notin U$, let $c_U(z)$ count pairs of $U$ whose triple with $z$ is covered by a block meeting $U$ in **exactly those two** points. We can require, simultaneously,
$$
 \sum_{z\notin U}2^{c_U(z)}\le 2N. \tag{4}
$$
The restriction on the intersection matters. We use (4) only when appending $z$ creates no covered quartet with three earlier points.

Give each candidate an independent Poisson clock of rate $1/D$, accepting it at its first ring if still present and deleting the closed neighbourhood. Stop at time $q=1/2$. For fixed $S$ the probability of no accepted good candidate by time $q$ is at most
$$ \exp(-\beta(q)s/D),\qquad
 \beta(q)=\log(2/(1+e^{-2q})), $$
where $\log$ here denotes the natural logarithm. For clarity let $f_G(q)$ be the failure probability for the remaining graph with its remaining good set. The first-ring equation is
$$
 f'_G=\frac1D\left(\sum_{u\notin S} f_{G-N[u]}-M f_G\right),\qquad f_G(0)=1.
$$
For $g_G=e^{-\beta s/D}$ the right side with $g$ in place of $f$ is bounded above by $g_G(s/D)(e^\beta-2)$, using the chord bound on $e^{\beta d_u/D}$ as in §2. This equals $g'_G$ since $\beta'=2-e^\beta$. Induction on $M$ and the integrating factor $e^{Mq/D}$ give $f_G\le g_G$. As $\beta(1/2)>3/8$ and $\log 2<7/10$, (3) with $a=2$ gives failure probability below $e^{-N^2/50}$ after the union over tournaments.

For (4) count even the candidates whose clocks ring but which are discarded. For each $z$ let $Y_z$ be 2 to the power of the number of pairs in $U$ witnessed with $z$ by such a ring or an accepted ring, still requiring intersection exactly two. Each pair has probability at most
$$ \frac{(m)_3 N^{m-3}}{2D}=\frac1{2\binom m3}, $$
and different pairs for fixed $z$ involve disjoint sets of clocks. Thus $Y_z\le H=2^{\binom m2}$ and $\mathbb E Y_z\le e^{3/(2(m-2))}<6/5$.

Each clock influences at most $m$ of these $Y_z$. For functions $Z_i\ge0$ of independent coordinates read at most $m$ times in total per coordinate, $\mathbb E\prod_i Z_i\le\prod_i(\mathbb E Z_i^m)^{1/m}$. Integrate out one coordinate at a time by Hölder with exponent $m$ on the at most $m$ affected functions, padding by ones. Apply this with $Z_z=\exp(Y_z/(2mH))$. The chord bound gives $\mathbb E e^{Y_z/(2H)}\le 1+(e^{1/2}-1)6/(5H)$. Markov's inequality gives
$$
 \Pr\left(\sum_z Y_z>2N\right)\le e^{-N/(5mH)}
$$
since $e^{1/2}<1.65$. There are at most $N^{m+1}$ sets $U$. Directly from (1) for $m=11,12$ we have $N<2^{90}$ and $N/(5mH)>2900$. Hence the two union bounds sum to less than one. The actual accepted blocks have $2^{c_U(z)}\le Y_z$, as required.

## 4. Avoidance by counting assignments

Each event $E$ specifies a particular assignment to a nonempty set $S_E$ of independent fair bits. Put
$$
 v=(m+1)^h,\qquad \alpha=1+1/v,\qquad A=v+1.
$$
A sufficient condition for avoiding every event is that at each bit $z$
$$
 \sum_{E:z\in S_E} 2^{-|S_E|}\alpha^{|S_E|-1}\ \le\ 1/A. \tag{5}
$$
Indeed let $T(U)$ count assignments to a set of bits $U$ avoiding all events supported there. Induct on $|U|$ to show $T(U)\ge(2/\alpha)T(U\setminus\{z\})$. Among the $2T(U\setminus\{z\})$ extensions, event $E$ containing $z$ with support in $U$ costs at most $T(U\setminus S_E)$ assignments. By induction this costs at most $(\alpha/2)^{|S_E|-1}T(U\setminus\{z\})$. Subtract and use $1-1/A=1/\alpha$. Start with $T(\varnothing)=1$.

Use one event for each possible copy of a prohibited type with a particular bijection onto its positions, discarding any conflicting with a prescribed bit. Let $W$ be its $w$ base points. A rooted copy also uses $a$ or $b$, so $w\ge m+1$. A base copy uses neither, so $w\ge m+2$. There are only finitely many events even if $\mathcal F$ is infinite. Either type count at fixed $w$ is at most $2^{b_h(w)}$. Indeed $b_h$ is nondecreasing for $w\ge12$ since $\binom{w-1}{h-1}\ge w-1$ and $(w+1)^{w+1}/w^w\le e(w+1)<2^{w-1}$.

For base copies the label factor is $w!$. For rooted copies it is at most $2(w+1)!$. When the root bits are all prescribed, use the smaller of this and
$$ 2(w+1)(w)_{h-2}B(w-h+2), \tag{6} $$
where $B(1)=1$ and $B(n)$ is the maximum of $B(i)B(n-i)$ over $1\le i<n$, also allowing $n B((n-1)/2)^2$ if $n$ is odd. This bounds tournament automorphisms. In the nonregular case partition by any nontrivial outdegree class and its complement. In the regular case fix one vertex, allowing $n$ images for it, then restrict its stabilizer to the in- and out-neighbourhoods. Now choose the side and preimage of the root. Its $h$-ary link is fixed. Choose images of $h-2$ fixed points in this link. The rest must be isomorphic to a prescribed tournament, which gives (6).

We prove (5) by bounding the contribution for each $w$ by $2^{m-w}/A$. These budgets sum to at most $1/A$. For a given incident bit fix a subset $X\subseteq W$ as follows, and write $x=|X|$.

* For any base event, or when all root bits are prescribed, take the bit's free $(h+1)$-set, so $x=h+1$.
* For rooted events with random link bits, take $x=h$. For a link bit take its underlying $h$-set. For a free base bit take any one fixed $h$-subset of it, thus overcounting events.

No block contains more than $h$ points of $X$.

## 5. Counting positions and free bits

Let $l$ be the largest intersection of $W$ with a block, raised to $h$ if smaller, and $d=w-l$. Thus $h\le l\le m$, $d\ge1$. The number of free base bits is at least
$$
 F=\binom w{h+1}-\binom l{h+1}
 -\left\lfloor\frac{\min(l-h,d-1)}{h+1}
        \left(\binom wh-\binom lh\right)\right\rfloor. \tag{7}
$$
If $l=h$ no base tuple is covered. Otherwise take one largest intersection $L$ of size $l$. Every other block meets $L$ in at most $h-1$ points, hence meets $W$ in at most $\min(l,d+h-1)$. Each $h$-set is used at most once. Count the $(h+1)$-sets in every other intersection by marking $h$ points in them. This proves (7). Two bounds we also use are
$$
 F\ge d\binom wh/(h+1),\qquad
 \#\text{free base bits}\ \ge d\binom lh\quad(l>h). \tag{8}
$$
The first follows by bounding every intersection by $l$ in the same count. The second counts sets with $h$ points in $L$ and one outside. For $h=2$ we also increase $F$ to the maximum of (7) and
$$
 \binom w3-\binom l3-\left\lfloor\min(l,d+1)\binom d2/3\right\rfloor.
$$
In a block other than the largest, $u$ points outside $L$ allow at most $\binom{u+1}3=(u+1)\binom u2/3$ triples if it meets $L$, and $\binom u3=(u-2)\binom u2/3$ otherwise. In the former case $u+1\le\min(l,d+1)$ and in the latter $u\le\min(l,d)$. No outside pair repeats.

When $l=h$ there are at most $N^{w-x}/(w-x)!$ positions $W$ containing $X$. For $l>h$, put $j=|L\cap X|$, $s=x-j$. In the range $\max(0,x-d)\le j\le h$ the number of choices of largest block and $L$ is at most
$$ K N^{h-j},\qquad
 K=\frac{\binom xj\binom{m-j}{l-j}}{(h-j)!\binom{m-j}{h-j}}. \tag{9} $$
Indeed choose the $j$ points in $X$. Each block through them uses $\binom{m-j}{h-j}$ different $h$-sets through them, of at most $\binom{N-j}{h-j}$ available. Then select the rest of $L$. For the basic count choose the other $d-s$ positions freely and unordered. This gives
$$ K N^{d+h-x}/(d-s)!. \tag{10} $$
Together with (7) these counts suffice for $m\ge13$, and also suffice for every $m$ in the analytic tail.

## 6. Refinements for $m=11,12$

For $l>h$ start with the seed $L\cup X$. A pivot list consists of $p$ distinct points of $W$ outside the seed. Starting with all of $W$ except this list, adjoin the listed points successively, each belonging to a block with at least $h$ points already present. Take a longest such list for the chosen $W,L,X$. There is no covered $(h+1)$-set in the initial points that uses a point outside the seed. Otherwise prepend that point to the list, as the other $h$ points of its covered set already suffice. The previous additions still work. We can overcount every length $0\le p\le d-s$.

In (10) replace the count by
$$
 K \frac{N^{d+h-x-p}}{(d-s-p)!}
 \prod_{i=1}^p \left[\binom{w-i}h(m-h)\right]. \tag{11}
$$
The product bounds the ordered additions, since each choice of $h$ points belongs to at most one block. For $l=h$ leave the count unchanged and use $p=0$.

Every covered $(h+1)$-set outside the largest block lies either in the seed or through a pivot. In the seed and outside the largest block their number is at most
$$
 I_2=\binom s2+\binom s3,\qquad
 I_3=\left\lfloor\binom s2 l/2\right\rfloor+2\binom s3+\binom s4.
$$
For $h=2$ each pair outside $L$ can extend to at most one point of $L$. For $h=3$ each such pair occurs with disjoint pairs of $L$, since repeating a point of $L$ would repeat a triple in different blocks, and inside one other block at most two points of $L$ are available. Each triple outside $L$ can extend to at most two points of $L$. Through one pivot there are at most $\min(l-h,d-1)\binom{w-1}{h-1}/h$ covered tuples, by marking an $h$-subset through the pivot. Thus for $l>h$ increase $F$ to at least
$$
 \binom w{h+1}-\binom l{h+1}-I_h-
 \left\lfloor p\min(l-h,d-1)\binom{w-1}{h-1}/h\right\rfloor. \tag{12}
$$

There is a further saving for rooted events with random link bits. Put $a_0=l+s$ for $l>h$, or $a_0=x$ for $l=h$. Start with that many seed points and adjoin the unordered nonpivot exterior points in any order, before making the pivot additions. Suppose the current set is $U$ of size $j$ and the next point is $z$. No covered $(h+1)$-set with $z$ and $h$ points in $U$ is possible, by maximality of the list or $l=h$. Therefore every covered $h$-set through $z$ with the other points in $U$ comes from a block meeting $U$ in exactly $h-1=2$ points. The number of new free link bits is at least $\binom j{h-1}-c_U(z)$, except for the single distinguished $h$-set used to separate the links.

To remove this exception, in these two cases choose the two link bits at the distinguished set **opposite with a fair independent coin**, shared with opposite signs between the two sides. They are distinct, and any event uses at most one of them. This coin is an ordinary variable of (5) with underlying $h$-set as usual. Thus every claimed bit on either individual side really is free. The weighted count of choices of $z$, with weight $2^{-\#\text{new link bits}}$, is at most $2N\,2^{-\binom j{h-1}}$ by (4) for $j\le m$. Thereafter use $N$ and no credit. Multiplying the bounds and dividing by the factorial of the number of exterior nonpivots gives an extra factor $2^{-J}$ in the probability sum, where
$$
 r=\max(a_0,\min(w-p,m+1)),\qquad
 J=\binom rh-\binom{a_0}h-(r-a_0). \tag{13}
$$
The division is valid because every order of the exterior nonpivots is admissible for the actual configuration, and the weight from all actual free bits is at most the truncated weight in every order. The pivot choices themselves need no additional link credit.

## 7. Finite integer verification

Run [bounds.py](bounds.py) with Python 3 and assertions on. [The log](bounds.log) covers all $4,692$ triples $(h,m,w)$ with $11\le m<w<80$. The following specifies the arithmetic independently of the code.

For each applicable count $T$ from §5 or §6 multiply by its label factor $Q$ from §4. Rooted and base counts may be combined when they use the same $x$ and no random links. Write $R=\binom wh$ for a rooted event with random link bits, $R=0$ otherwise, and $J=0$ if (13) is unused. Upper bound the contribution divided by its budget by
$$
 A\cdot T Q\cdot 2^{b_h(w)+w-m-F-J+\lceil3(F-1+R)/(2v)\rceil}. \tag{14}
$$
Indeed $2^{-u}\alpha^{u-1}$ decreases in the number $u$ of base bits. Use $F$ for them, and charge at most $\alpha^R$ for the additional link bits before using (13). The exponent follows from $\log_2(1+1/v)\le3/(2v)$.

Round (14) upwards in units of $2^{-48}$, sum at fixed $(h,m,w)$ and check the sum is at most one. The maximum recorded upper bound is $138752385549171/281474976710656<1/2$, at $(2,11,12)$. The two small $m$ are checked separately, as is $m=w-1$. In the remaining interval $13\le m\le w-2$ use the lower endpoint for $v$ and the exponent $w-m$, the upper endpoint for $A,N$ and all position counts. This is valid since (7) depends on $w,l$ only, and
$$ \frac{\binom{m-j}{l-j}}{\binom{m-j}{h-j}}=
 \frac{\binom{m-h}{l-h}}{\binom{l-j}{h-j}} $$
is nondecreasing in $m$ at fixed $l,j$. Extra values of $l$ at the upper endpoint only enlarge the sum.

An [independent checker](audit.py) evaluates all the triples separately. It separates the base and root label counts, bounds integer logarithms by raising to the 32nd power and rounds each full term up to a power of two. Its [log](audit.log) records 1,609,152 terms. This check uses neither the first program nor its tables.

## 8. Analytic tail

Take $w\ge80$, $B=\binom{w-1}h$ and $L_N=\log_2N$. Use only the basic position counts, without pivots or link credit. We may ignore all extra link bits because $\alpha/2<1$. For a fixed $l$ the sum of the coefficients in (10) is at most $2^{x+m}\le2^{w+3}$, by summing $\binom xj$ and bounding the second binomial by $2^m$. This bound also works for $l=h$. The factor $N^{d+h-x}$ is at most $N^d$. Both choices of $x$ can be charged at these uniform bounds with total label factor $3(w+1)!$. We have
$$
 L_N\le \binom w{h-1}+2h\log_2 w\le B/20,\qquad
 2w+(h+2)\log_2(w+1)+6\le B/12. \tag{15}
$$
For example $\log_2(w+1)\le w/12$ at $80$ and thereafter by differentiation. For $h=2$ the first left side after the initial bound is at most $4w/3$ and $B\ge(78/80)^2w^2/2$. For $h=3$ it is at most $w^2/2+w/2$ and $B\ge(77/80)^3w^3/6$. These estimates also give the second inequality. In particular the maximum with one in $b_h(w)$ is inactive.

If $d\ge2$, write $P$ for any lower bound on free base bits used below. Since $v\ge144$, the probability factor with its $\alpha$ weight is at most $2^{-0.98 P}$. For each $d$, multiply the contribution by $w A2^{w-m}$ to ask for at most $1/w$ of the budget. Its binary logarithm is at most
$$
 B+dL_N+2w+(h+2)\log_2(w+1)+6-0.98P.
$$
Here $(w+1)!\le(w+1)w^w$ cancels the $w^w$ in the type bound. For $d\ge6$ use $P\ge dB/4$ by (8). Then $0.98d/4-d/20>1+1/12$. For $2\le d\le5$, (8) gives $P\ge d\binom{w-d}h\ge0.84dB$ since $(1-4/(w-h))^h\ge0.84$. This also suffices.

If $d=1$, necessarily $m=w-1$, $x=h+1$, $j=h$, with coefficient $h+1\le4$ and no power of $N$. There are $B$ free base bits and $\alpha^{B-1}\le2$. Since $w!\le w^w 2^{-\lfloor w/2\rfloor}$, the contribution multiplied by $w A 2^{w-m}$ is at most
$$
 48w(1+w^h)(w+1)2^{-\lfloor w/2\rfloor-c_h}<1.
$$
For instance replacing the floor by $(w-1)/2$ gives a decreasing upper bound below one from $w=80$. There are fewer than $w$ values of $d$. This finishes (5), so both sides can be chosen allowed, proving the theorem.

The result supplies an explicit finite upper bound (1) on witness size. The large value is a sufficient bound and no optimality is claimed.
