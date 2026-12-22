# A corrected threshold for directed diameter three

Let $m(n,d)$ be the least integer $m$ such that every connected simple bridgeless graph of order $n$ with at least $m$ edges can be oriented with directed distances at most $d$. The expression in [Boriboon–Kittipassorn, Conjecture 4](https://arxiv.org/abs/2508.17569) is $\binom{n-d}2+n+2$.

**Result.** Write $M_d(n)=\binom{n-d+1}2+d+1$, exactly one less than that expression. We prove $m(n,3)=M_3(n)$ for all $n\ge512$ and certify the formula for $7\le n\le12$. We certify $m(n,4)=M_4(n)$ for $7\le n\le10$. In particular the proposed formula fails infinitely often. The upper bound at large orders needs only minimum degree two.

## 1. Common sharp lower construction

For $d=3,4$ in the stated ranges take $K_{n-d+1}$ and a $d$-cycle sharing exactly one vertex $c$ with the clique. It has $M_d(n)-1$ edges and each edge belongs to a cycle. Any strong orientation must orient the attached cycle cyclically, by its degree-two vertices. Some vertex $u$ of the clique must send an arc to $c$ or it is impossible to reach the cycle from the clique. Starting immediately after $c$ on the cycle requires $d-1$ steps to return to $c$, then at least two to reach $u$. Hence this graph has no orientation of diameter at most $d$.

## 2. Finite upper certificates

[seven.py](seven.py) uses only Python 3. It verifies the graph and orientation records in [n7_exact.txt](agy/n7_exact.txt) by computing every directed distance by Floyd–Warshall, then expands each record through all $7!$ permutations of the vertices. Distinct orbits must be disjoint. It examines **all** $2^{21}$ labelled graphs. The unlisted ones must have a cut with fewer than two edges. Conversely, all representatives have at least two edges across every nontrivial cut, exactly the criterion for connectedness without bridges. This gives [1,047,613 labelled graphs in 502 classes](seven.log). All 136 classes with 14 or more edges have witnesses for diameter three, and all 404 with 11 or more edges have witnesses for diameter four. Only upper witnesses are used.

For the broader check it suffices to certify graphs with exactly $M_d(n)$ edges. Indeed a connected bridgeless graph has a spanning connected bridgeless subgraph with at most $2n-3$ edges. Start with a cycle. Until it spans, a component outside the current vertex set has at least two edges into the set, by bridgelessness. Join the two attachments by a simple path through the component, allowing the same endpoint in the original set. Each step adds $j\ge1$ vertices and $j+1\le 2j$ edges. The new edges all lie on a cycle. The starting cycle used at least three vertices, giving the claimed count. Add arbitrary remaining edges back to reach $M_d(n)\ge 2n-3$ in our cases. Extra edges can be oriented arbitrarily.

[generate.sh](generate.sh) uses nauty geng 2.9.3 to enumerate connected simple graphs of minimum degree two and exactly $M_d(n)$ edges up to isomorphism. The [orientation finder](agy/orient_solver.c) supplies an edge-direction mask per graph. [verify.sh](verify.sh) repeats generation and [verify.cpp](verify.cpp) requires an exact match of every graph in sequence and checks the $d$th Boolean power of the oriented adjacency matrix with loops. Format: after the success flag, order and size, bit $i$ of the hex value reverses edge $i$ from smaller-to-larger to larger-to-smaller. Graph6 order is by larger endpoint first, then smaller endpoint. A skipped or failed graph fails this comparison. The verification does not depend on completeness of the orientation search.

| $n$ | $M_3(n)$ | Graphs at that size | $M_4(n)$ | Graphs at that size |
|---:|---:|---:|---:|---:|
| 7 | 14 | 59 | 11 | 89 |
| 8 | 19 | 386 | 15 | 1,214 |
| 9 | 25 | 3,210 | 20 | 25,390 |
| 10 | 32 | 34,548 | 26 | 803,240 |
| 11 | 40 | 467,472 | | |
| 12 | 49 | 7,738,587 | | |

See [the verification log](verify.log) and [compressed certificates](certificates). Set **GENG** to the path of the executable from [nauty 2.9.3](https://pallini.di.uniroma1.it/nauty2_9_3.tar.gz) to override the local default. The order-seven verification is independent of nauty.

## 3. A dense orientation lemma

All remaining sections assume $n\ge512$. Let $H$ have $n$ or $n-1$ vertices, minimum degree at least $n/4-1$, and at most $2n$ missing edges. Call an unordered pair poor if it has fewer than $n/10$ common neighbors in $H$. At most two arbitrary edge directions may be prescribed in advance. There is an orientation extending these prescriptions such that every nonpoor pair is joined in both directions within two steps and every poor pair within three.

To prove it, orient every free edge independently and uniformly. Put $A=3n/20-2$. A poor pair $u,v$ gives disjoint sets
$$
 U=N_H(u)\setminus(N_H(v)\cup\{v\}),\qquad
 V=N_H(v)\setminus(N_H(u)\cup\{u\})
$$
of sizes at least $A$. Each endpoint therefore has at least $A$ nonneighbors, so fewer than $4n/A+1$ vertices can be endpoints. We use the upper bound 28, since $4n/A<28$. The bipartite edges between $U,V$ contain a matching of size at least $A-2n/A>A-14$. Indeed if $|U|\le|V|$, the complete bipartite graph splits into $|V|$ matchings saturating $U$ by cyclic shifts. Some matching loses at most $2n/|V|$ edges to nonedges. Interchange the sides otherwise. This gives edge-disjoint three-step paths $u,U,V,v$. Removing paths touching a prescribed edge loses at most two further paths. For nonpoor pairs use their edge-disjoint two-step paths through distinct common neighbors, again losing at most two. The union bound for all ordered failures is at most
$$
 n^2(3/4)^{n/10-2}+28\cdot27(7/8)^{3n/20-18}<1. \tag{2}
$$
The first term decreases since $(513/512)^{20}(3/4)<1$, and the second decreases directly. At 512 it suffices to round the exponents down to 49 and 58. All arithmetic checks are in [constants.py](constants.py).

## 4. Zero or one low-degree vertex

Suppose $G$ has at least $\binom{n-2}{2}+4$ edges and minimum degree two or greater. At most $2n-7$ edges are missing. Call a vertex low if its degree is less than $n/4$. There are at most two, since at least $n+1$ edges touch any three vertices, whereas three low degrees sum to less than $3n/4$. If there are none, §3 applies.

Suppose only $x$ is low, and write $t=\deg_G(x)$. In $H=G-x$ the minimum degree is at least $n/4-1$ and the number of missing edges is at most $n+t-6<5n/4$. Each endpoint of a poor pair has at least $A$ nonneighbors. There are fewer than $(5n/2)/A<18$ such endpoints. Thus if $t\ge19$, we can choose two distinct neighbors $p,q$ of $x$ lying in no poor pair.

If $t\le18$ there is at most one poor pair in $H$. Each poor pair accounts for more than $9n/10-3$ missing edges incident to its endpoints, by considering every other vertex that is not a common neighbor. Two disjoint pairs would lose at most four to double counting, requiring more than $9n/5-10>n+t-6$ missing edges. For pairs $u,v$ and $u,w$, put $d=\deg_H(u)$. There are $n-2-d$ nonedges at $u$. Both $v$ and $w$ miss more than $d-1-n/10$ neighbors of $u$, allowing at most one double count for $vw$. This requires more than
$$
 n-2-d+2(d-1-n/10)-1\ge 21n/20-6> n+t-6
$$
missing edges. Thus if $4\le t\le18$ the two neighbors can again be chosen outside all poor pairs.

Finally if $t=2,3$, no two vertices of $H$ can be nonadjacent with no common neighbor. That would require at least $(n-3)+1=n-2>n+t-6$ missing edges. Choose distinct $p,q\in N_G(x)$. If the unique poor pair meets $p$ or $q$, prescribe a one- or two-step path from $p$ to the other endpoint when the pair meets $p$, or toward $q$ when it meets $q$. If the pair is $\{p,q\}$ both requests are $p$ to $q$. This uses at most two arcs.

Section 3 now supplies an orientation of $H$ of diameter at most three in which $p$ reaches everyone within two and everyone reaches $q$ within two. Add $q\to x\to p$ and orient unused edges freely.

## 5. Two low vertices with at least two neighbors each in the core

Let the two low vertices be $x,y$, with degrees $d,e$, and $H=G-\{x,y\}$. Write $i=1_{xy\in E}$. The number of missing edges inside $H$ is at most $d+e-i-4<n/2-4$. Hence any two vertices of $H$ have more than $n/2$ common neighbors. There is an orientation of $H$ of diameter two extending up to two prescribed arcs. The probability of failure is at most $n^2(3/4)^{n/2-2}<1$.

Suppose the sets $B=N_G(x)\cap H$ and $C=N_G(y)\cap H$ each have at least two elements, writing membership in $H$ for membership in its vertex set. For each low vertex choose an outgoing neighbor $p$ and a distinct incoming neighbor $q$ in $H$. These choices already handle all distances to and from the core. We need only arrange the two low-to-low paths.

When $i=1$, direct $y\to x$ and choose $p_x\in B,q_y\in C$ equal or adjacent. If that were impossible, the disjoint sets would cost $(d-1)(e-1)>d+e-5$ missing edges. Prescribe the arc $p_x\to q_y$ if distinct. Choose $q_x,p_y$ freely subject to distinctness within each pair.

When $i=0$, choose two disjoint matches from $B$ to $C$, in the bipartite sense, equating or joining the matched vertices. Two common vertices suffice. With exactly one common vertex, match it to itself. Among the remaining disjoint sets at least one edge exists since $(d-1)(e-1)>d+e-4$. With no common vertex, a bipartite graph without two disjoint edges is a star or empty. This costs at least $de-\max(d,e)>d+e-4$ missing edges for $d,e\ge2$. Use one match for $(p_x,q_y)$ and the other for $(q_x,p_y)$, directing the distinct matches $p_x\to q_y$ and $p_y\to q_x$. The chosen arcs do not conflict. The stated extension on $H$ completes the construction.

## 6. The adjacent degree-two case

The only remaining case has $xy$ an edge, $N(x)=\{a,y\}$ with $a\in H$, and $J=N(y)\cap H$ of size $b=e-1$. Here $b\ge2$, since at least four edges touch the pair $x,y$. Inside $H$ there are at most $b-2$ missing edges. Set $W=V(H)\setminus J$. We will use
$$
 a\to x\to y,\qquad q\to y,\qquad y\to P,\quad P=J\setminus\{q\}.
$$

Choose $q$ in $J$ adjacent to all of $W$. If $a\in J$ has this property, use $q=a$. Otherwise insist that $q$ is adjacent to $a$. When $a\in W$, at most $b-2$ members of $J$ fail the first requirement and the second is automatic. When $a\in J$ is unsuitable, each rejected candidate in $J\setminus\{a\}$ costs a distinct missing edge to $W$ or to $a$. There are $b-1$ candidates. Orient $q\to a$ when distinct and $w\to q$ for $w\in W\setminus\{a\}$.

There exists $p_0\in P$ adjacent to $q$ with $p_0\ne a$. Indeed $q$ has a neighbor in $P$ by the missing-edge bound. If $a\in P$, a missing edge from $a$ to $W$ already uses one unit of that bound, so $q$ has at least two neighbors in $P$. Orient $p_0\to q$.

**Case $b\ge3$.** Every $w\in W$ has at least one neighbor in $P$, since $|P|=b-1$. Orient the edges from $w$ to $P$ uniformly subject to at least one incoming edge, independently over $w$. Orient the remaining free edges inside $H-\{q\}$ independently and uniformly. In particular every member of $W$ now receives from $P$.

At least $|W|-2(b-2)=n+2-3b>n/4$ vertices of $W$ are universal in $H$. For each ordered pair $s,t$ of distinct vertices of $H-\{q\}$ use those universal intermediate vertices $w$ other than $a,s,t$. The events $s\to w\to t$ are independent over these $w$. When both endpoints are in $W$ the probability is $1/4$. If both are in $P$, the probability is $(1/4)/(1-2^{-|P|})\ge1/4$, since the requested path already supplies an incoming edge. In the mixed cases an incoming edge to $w$ has probability at least $1/2$, and an outgoing edge to $P$ has probability $(1/2-2^{-|P|})/(1-2^{-|P|})\ge1/3$. Either is paired with an independent fair edge. Each trial therefore succeeds with probability at least $1/6$. To reach $q$ from $s$ the same trials use $s\to w\to q$, with the last arc forced. Thus with failure probability at most
$$
 n^2(5/6)^{n/4-3}<1
$$
we obtain diameter two on $H-\{q\}$ and distances at most two from there to $q$. The inequality holds at 512 and decreases since $(513/512)^8(5/6)<1$.

Now $q$ reaches $P$ through $y$ and reaches $W$ through $y,P$ in at most three steps. Every core vertex reaches $x$ via $a$ in at most three steps and $y$ via $q$ in at most three. Vertex $x$ reaches $P$ via $y$, reaches $W$ via $y,P$, and reaches $q$ via $y,p_0$. Vertex $y$ reaches $a$ in at most two steps whether $a$ lies in $P$, in $W$, or equals $q$. Hence $y$ reaches $x$ in three and also reaches all other vertices within the bound.

**Case $b=2$.** Here $H$ is complete, $P=\{p_0\}$, and either $a=q$ or $a\in W$. Direct $p_0\to W$ and orient the clique $W$ as a tournament of diameter two. This exists by the same two-step union bound $|W|^2(3/4)^{|W|-2}<1$ since $|W|=n-4$. Every $w\in W\setminus\{a\}$ reaches $p_0$ via $q,y$ and reaches $x$ via $q$ and if needed $a$. If $a\in W$, it reaches $p_0$ via $x,y$ and reaches $q$ via an outneighbor in $W$. The vertex $q$ reaches $W$ via $y,p_0$, and $x$ directly or via $a$. The arcs from $p_0$ to $q$ and $W$ give all its required paths. The paths from $x,y$ are as above.

This finishes all cases. The proof of the large-order bound uses no enumeration. The finite and large-order arguments leave $13\le n<512$ outside their joint coverage for diameter three, and make no general assertion beyond the certified orders for diameter four.
