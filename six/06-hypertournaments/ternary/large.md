# Amalgamation for large ternary prohibitions

**Theorem.** Let $t\ge28$. Let $\mathcal F$ consist of at most $\lfloor 2^{(t-28)/128}\rfloor$ isomorphism types of ternary hypertournaments on $t$ vertices. Suppose $\operatorname{Forb}(\mathcal F)$ is unbounded. Then the following are equivalent.

1. The class has ordinary amalgamation.
2. The class has strong amalgamation.
3. Every member of $\mathcal F$ is pair-cancelling.

In particular this holds for every single forbidden type in the size range. When (3) fails a witnessing base for failure of (1) has at most $(t-2)^2+1$ points. We use [these definitions and the array construction](proof.md). The bounds are sufficient conditions and no optimality of the cutoff is asserted.

## 1. The random choices

Write $m=t-2$. No member of $\mathcal F$ is linear, by Ramsey's theorem. The implications (3) to (2) to (1) were proved in [the six-vertex note](proof.md) for arbitrary sizes. For the converse take $F\in\mathcal F$ with a flat pair. Make the $m$ by $m$ array with the two listings of $F$ from that note. Write $a,b$ for the two extension points. Each transversal has its prescribed structure with $a$ alone or $b$ alone, as does each whole row. Only triples with two points in a row and a third point in a different row remain to be assigned on the sides.

For each row $i$ and each pair of columns $u<v$ choose an independent uniform word $Y_{i,uv}$ on the other $m-1$ rows. Set
$$
 \omega((i,u),(i,v),(j,w))=Y_{i,uv}(j)\quad(i\ne j)
$$
for every column $w$. There are $V=m\binom m2$ variables with $q=2^{m-1}$ choices each. The same word serves every possible column of the outside vertex.

A prohibited copy on a side uses $s=0$ or $1$ extension points and $n=t-s$ array positions, distributed across $g$ occupied rows with sizes $b_1,\ldots,b_g$. Thus
$$
 2\le g\le m,\quad k=n-g\ge1,\quad P=\sum_i\binom{b_i}2\ge k,\quad h=\#\{i:b_i=2\}.
$$
In a singleton row we need only use the first column, since changing it does not affect any triple in the copy. Call these compressed choices of positions placements. For a given placement and bijection from $G\in\mathcal F$ to it, discard the choice if any prescribed bits conflict. Otherwise the event that the bijection is an isomorphism specifies exactly $g-1$ entries of each of $P$ words. Its probability is $2^{-(g-1)P}$. Its support is the set of these $P$ variables. Multiple descriptions of the same event are harmless upper bounds.

## 2. Two facts about twins

Use [Dixon's tournament bound](https://doi.org/10.4153/CMB-1967-048-9). A tournament on $d\ge1$ vertices has at most $3^{(d-1)/2}$ automorphisms. Consequently a ternary hypertournament on $d\ge2$ vertices has at most
$$ A(d)=d\,3^{(d-2)/2} $$
automorphisms. Choose the image of one vertex, then its stabilizer acts faithfully on its link tournament. Set $A(1)=1$. The number of isomorphisms between two structures of the same size is zero or the automorphism group size.

Call two vertices of a tournament twins if they see each other vertex the same way. The graph joining twins is a disjoint union of paths. In fact a vertex cannot have two out-neighbours both twins of it, since each would have to beat the other. The analogous argument applies to in-neighbours. Thus paths are coherently directed, and successive twin equalities imply all forward edges of each directed path are present in the tournament. This rules out cycles, including a directed triangle. Each component is transitive and seen uniformly by every outsider. Automorphisms permute the components and act trivially if all components are fixed setwise. Hence, if there are at least $J$ twin edges on $d\ge1$ vertices, the group embeds into the automorphism group of the quotient tournament on at most $d-J$ vertices. Its size is at most $3^{(d-J-1)/2}$.

In a ternary hypertournament call $u,v$ twins if $\omega(u,x,y)=\omega(v,x,y)$ for every pair $x,y$ outside $\{u,v\}$. In the link at any vertex outside the pair they are tournament twins. For a non-linear $G$ on $t\ge5$ vertices, the twin graph is again a union of paths. A vertex with three neighbours would survive with those neighbours in the link of a fifth vertex, which is impossible. A non-spanning cycle is excluded by a link outside it. If a cycle spans $G$, order it cyclically. At any vertex $z$, the remaining cycle path consists of tournament twins in the link at $z$, so its tournament is transitive along that path or its reversal. All cyclically ordered triples containing $z$ therefore have the same bit. For two vertices these bits agree by using a triple containing both. Cutting the cyclic order gives a linear structure, a contradiction.

Write $H$ for the total number of twin edges of $G$. The number of matchings of size $h$ is at most $\binom{t-h}h$. Join the paths into one path, and count choices of $h$ nonconsecutive edge positions. In any copy under consideration, the vertices of a row of size two are twins. For two outside vertices in distinct rows this follows from the transversal prescription, for two in the same row from the shared outside-column rule, and for an extension point and a vertex in another row from the prescribed link.

## 3. Bijections for a fixed placement

Write $(z)_r=z!/(z-r)!$. Take the minimum of the following upper bounds for the number of consistent bijections of one fixed $G$. A representative means the first selected vertex of a row.

* The $k$ nonrepresentatives have at most $(t)_k$ ordered preimages. On the representatives and the possible extension point all triples are fixed, so the bound is $(t)_k A(g+s)$.
* Assign the preimage sets for every row and the possible extension point, then use the fixed internal triples. This gives $t!\prod_i A(b_i)/b_i!$, with each factorial in the product's denominator.
* If $s=1$, the entire tournament at the extension point is fixed, so the bound is $t\,3^{(t-2)/2}$.
* For $h>0$, put $D=(2-s)^h(t-2h)_{k-h}$. A bound is
$$ D\binom{t-h}h A(g+s). \tag{1} $$
Choose the matching of $h$ twin edges and retain a canonical endpoint of each. Choose the ordered $k-h$ additional nonrepresentatives in rows of size at least three. The remaining $g+s$ vertices must match the prescribed representatives and possible extension point. Either endpoint of a selected edge gives the same triples on this reduced set. After matching, each pair can be flipped in at most two ways if $s=0$, and in at most one way if $s=1$, by the prescribed triple with the extension point.
* A second bound for $h>0$ is
$$ D(2k+h)_h\,3^{\max(0,g+s-h-1)/2}. \tag{2} $$
Choose the edges in order for the prescribed double rows, using at most $(H)_h$ choices. The images of all $h$ marked representatives in the reduced structure are now fixed. Fix one as pivot. On the $d=g+s-h$ remaining unmarked vertices the stabilizer acts faithfully as tournament automorphisms in the link at this pivot. Deleting both endpoints of each chosen edge loses at most three twin edges per pair. Deleting the other $k-h$ nonrepresentatives loses at most two per vertex. At least $J=\max(0,H-2k-h)$ twin edges therefore survive on the unmarked vertices in this tournament. For $d=0$ the group is trivial and $J=0$. For $d\ge1$ the group size is at most $3^{(d-J-1)/2}$. Finally,
$$
 (H)_h\,3^{-\max(0,H-2k-h)/2}\le(2k+h)_h .
$$
Indeed beyond $2k+h$ the successive ratio is at most $(1+h/(2k+1))/\sqrt3<1$, since $h\le k$. This proves (2).

In the special case $k=1$ there is one double row, $s=1$, $g=m$. The choice of the double pair specifies the whole compressed array placement. For each variable, the total probability from such events for one $G$ is bounded using (2) and the two sides by
$$ \beta=6\,(\sqrt3/2)^{m-1}. \tag{3} $$

## 4. Avoiding all copies at once

For events on independent uniform $q$-valued variables, write $S_E$ for an event's nonempty support and $p_E$ for its probability. A sufficient condition for simultaneous avoidance is that at every variable $v$,
$$
 \sum_{E:v\in S_E}p_E(5/4)^{|S_E|-1}\le 1/5. \tag{4}
$$
Here is the counting proof. For a set $U$ of variables let $N(U)$ count assignments avoiding every event supported in $U$. Induct on $|U|$ to show $N(U)\ge(4q/5)N(U\setminus\{v\})$ for each $v\in U$, starting at $N(\varnothing)=1$. Of the $qN(U\setminus\{v\})$ extensions, a violation via $E$ containing $v$ and supported in $U$ costs at most $p_E q^{|S_E|} N(U\setminus S_E)$. By the inductive bound for successively adjoining $S_E\setminus\{v\}$ this is at most $p_E q(5/4)^{|S_E|-1} N(U\setminus\{v\})$. Subtract and apply (4).

For an unordered partition $b$ of $n=t-s$ into $g$ positive parts of size at most $m$, let $\nu_j$ be the number of parts $j$, and $B(b,s)$ the least applicable bound of §3. The number of placements including side selection is
$$
 W=(1+s)\binom mg \frac{g!}{\prod_j \nu_j!}
        \prod_{i:b_i>1}\binom m{b_i}.
$$
Upper bound the event multiplicity uniformly by $B(b,s)$ for each placement. With this bound the incidence counts are the same for every variable, by permuting the rows and the column pairs within each row via column permutations. Singleton columns do not appear in supports. Thus the contribution per variable and per $G$ from this partition is at most
$$ \frac{WP}{V}B(b,s)(5/4)^{P-1}2^{-(g-1)P}. \tag{5} $$
This symmetry is required only for the upper counts. The actual patterns can be asymmetric.

## 5. Exact finite check and analytic tail

[The integer checker](bounds.py) and [its output](bounds.log) cover $26\le m\le511$. Run `python3 bounds.py` in this directory with assertions enabled. For $m\le39$ it adds (3) and (5) for $k\ge2$ (using (3) only once). It rounds radicals upward to integers before multiplication, then each summand upward in units of $10^{-15}$. The largest upper bound per member is $0.183463519572896$ at $m=26$. The script also checks that the family size in the theorem fits the remaining margin at every $m$.

For $40\le m\le511$ keep (3). For $k\ge2$ group by $s,g$ and use only the first bound of §3. For given occupied rows the total number of choices of sizes and positions is at most
$$
 \min\left\{\binom{n-1}k\binom m2^k,\binom{mg}n\right\}.
$$
The first bound uses the number of positive compositions and $\binom mb\le\binom m2^{b-1}$ for $b\ge2$. The second counts even uncompressed selections. If $n=ag+r$ with $0\le r<g$, convexity gives $P\ge g\binom a2+ra$. The factor $P(5/4)^{P-1}2^{-(g-1)P}$ decreases from $P=2$ onward since its successive ratio is at most $15/16$. Substitute the minimum and then bound $(5/4)^{P-1}$ by $2^{\lceil(P-1)/3\rceil}$.

For $m\ge512$ the same grouping, before radical rounding, gives an upper bound per $s,g$ with $k\ge2$ of
$$
 2^{t+1} t^{5k+1}\, 2^{-(g-3/2)P_{\min}}. \tag{6}
$$
Indeed $\binom mg\le t^k$ as $m-g\le k$, and compositions and position choices cost at most $t^k t^{2k}$. The first label bound is at most $t^{k+1}2^t$, the side factor is at most two, $P/V\le1$ and $5/4<\sqrt2$. Here $P_{\min}\ge k$ and $P_{\min}\ge nk/(2g)$ by Cauchy–Schwarz.

We have $\log_2 t\le m/50$ at 512 and thereafter by differentiation. If $k\le m/4$, then $g\ge 3m/4+1$. The binary logarithm of (6) is at most
$$ m+3+(5k+1)m/50-(3m/4-1/2)k\le -mk/8 $$
by $k\ge2$. If $k>m/4$, then $(g-3/2)P_{\min}\ge (m+1)k/8$ since $g\ge2$. Dividing the binary logarithm by $k$ gives at most
$$ 4+12/m+(5+4/m)m/50-(m+1)/8\le -m/64. $$
In either case (6) is at most $2^{-m/16}$, using $k\ge4$ in the second case. There are at most $2m$ such terms. Even after multiplication by $2^{m/128}$, the sum of (3) and $2m\,2^{-m/16}$ is below $1/5$ at 512 and decreases thereafter. This proves (4) for the requisite family.

## 6. Distinguishing the extensions

Choose the assignment just proved to exist. If the two links differ, the array already proves failure of ordinary amalgamation. Otherwise adjoin one more base vertex $z$ and choose independent fair bits on all new triples in the union of the sides, sharing the base data. The probability of identical links is now $2^{-m^2}$. A forbidden copy involving $z$ on either side has at most $t$ choices for the preimage of $z$ and $(m^2+1)^{m+1}$ ordered choices for all other images. Its required $\binom{m+1}2$ new bits are independent. Thus the probability of any new forbidden copy is at most
$$
 2t|\mathcal F|(m^2+1)^{m+1}\, 2^{-\binom{m+1}2} <1/2 .
$$
The checker verifies the strict inequality through $m=511$. Thereafter the binary logarithm of $4t|\mathcal F|(m^2+1)^{m+1}$ is at most $2+m/50+m/128+2(m+1)m/50<\binom{m+1}2$. The two bad probabilities sum to less than one. We now have distinct links, allowed sides, and the same transversal or all-one row obstruction. This proves the theorem.

