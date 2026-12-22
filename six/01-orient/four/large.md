# The sharp diameter-four threshold at large orders

**Theorem.** For every $n\ge512$,
$$
 m(n,4)=\binom{n-3}2+5 .
$$
In fact minimum degree at least two and at most $3n-11$ missing edges suffice for the upper bound. The argument uses no enumeration or induction on smaller orders. This extends the [finite result and common lower example](../proof.md) and has the same one-edge correction to [Boriboon–Kittipassorn, Conjecture 4](https://arxiv.org/abs/2508.17569) as the [diameter-three theorem](../induction/proof.md).

For the lower bound attach a four-cycle to a clique of order $n-3$ at a shared vertex $c$. In a strong orientation the cycle must be directed and some clique vertex $v$ sends to $c$. The successor of $c$ on the cycle takes at least three steps to return to $c$, then at least two more to reach $v$.

Throughout the upper bound let $G$ satisfy the minimum degree and missing edge hypotheses. A degree-two vertex with nonadjacent neighbors can be settled first. Delete it and join its neighbors by an edge. The smaller graph has minimum degree at least two and at most $2(n-1)-7$ missing edges. Use the strengthened [diameter-three theorem](../induction/proof.md), then subdivide the new arc. Old distances increase by at most one. Paths starting at the head or ending at the tail can be taken to avoid the arc, so distances to and from the new vertex are also at most four. Henceforth the two neighbors of any degree-two vertex are adjacent.

Call a vertex low when its degree is less than $n/4$. There are at most three, since four would account for more than $4(3n/4-1)-6=3n-10$ missing edges. Write $L$ for the low vertices, $t=|L|$, $H=G-L$, and $M=n-t$. A contact of a low vertex is a neighbor in $H$. Denote the number of missing edges of $H$ by $b$. Subtracting missing edges incident with $L$ gives
$$
 b\le3n-11-t(n-1)+\sum_{x\in L}d_G(x)+\binom t2-e(G[L]). \tag{1}
$$

## 1. Orienting the core

If $t=0$, choose a vertex $h$ with at most five nonneighbors, by averaging. Color its neighbors in two colors independently with equal probabilities. For each $v\ne h$ the set $N_G(h)\cap N_G[v]$ has size at least $n/4-5$. The probability that some set is monochromatic is at most $n\,2^{6-n/4}<1$. Choose a good coloring $A,B$. Orient $h\to A\to B\to h$ on the available edges, and $A\to R\to B$ for the nonneighbors $R$ of $h$. Every vertex can reach $h$ and be reached from it in at most two steps. Complete all unspecified edges arbitrarily.

If $t=3$ then $b<3n/4-5$ by (1). Each pair in $H$ has at least $M-2-b>n/4$ common neighbors. Even after prescribing a single arc in advance, independent uniform orientations of the remaining edges give all ordered distances at most two with positive probability, since the failure probability is at most $n^2(3/4)^{n/4-1}<1$.

For $t=1,2$ we have $\delta(H)\ge n/4-2$ and $b<9n/4$. Call an unordered pair in $H$ poor if it has fewer than $n/10$ common neighbors. We claim that after prescribing up to two arcs we can orient $H$ with all distances at most three and all nonpoor pairs joined in both directions within two steps.

Indeed for a poor pair $u,v$ the sets of exclusive neighbors
$$
 U=N_H(u)\setminus(N_H(v)\cup\{v\}),\qquad
 V=N_H(v)\setminus(N_H(u)\cup\{u\})
$$
are disjoint and each has size at least $A=3n/20-3$. Each endpoint has at least $A$ nonneighbors. There are at most 32 endpoints, since $2b/A<33$. Between $U,V$ there is a matching of size at least $A-b/A>A-16$. To see this, split the complete bipartite graph into $\max(|U|,|V|)$ matchings saturating the smaller side by cyclic shifts. Some matching loses at most $b/\max(|U|,|V|)$ edges. This supplies edge-disjoint three-step paths for the pair. At most two of them use prescribed edges. For nonpoor pairs use their edge-disjoint two-step paths. The probability of any failure is at most
$$
 n^2(3/4)^{n/10-2}+32\cdot31(7/8)^{3n/20-21}<1 . \tag{2}
$$
At $n=512$ round the exponents down to 49 and 55. The first term decreases because $(513/512)^{20}(3/4)<1$, and the second clearly decreases. The same checks apply to the easier bounds above. See [bounds.py](bounds.py) for rational checks. We can now settle $t=1$ by orienting one contact edge each way at the single low vertex.

## 2. Two low vertices

Write $L=\{x,y\}$, $d=d_G(x)$, $e=d_G(y)$ and $i=1_{xy\in E(G)}$. Thus $b\le n+d+e-8-i<3n/2$. We use two consequences.

* At most **six** vertices in $H$ occur in poor pairs. If there are seven, select both ends of a poor pair and five further endpoints. The first pair accounts for more than $M-2-n/10$ missing edges. Adding at least $A$ per further endpoint and subtracting $\binom72$ for possible double counts gives more than $3n/2$ for $n\ge512$.
* If $d,e\le8$, there is at most **one** poor pair. Two disjoint such pairs give more than $2(M-2-n/10)-4>n+8$ missing edges. For pairs $u,v$ and $u,w$ write $D=d_H(u)$. Counting first at $u$ then from $v,w$ to $N_H(u)$ gives more than
$$
 M-1-D+2(D-1-n/10)-1\ge21n/20-8>n+8 ,
$$
also impossible.

First suppose both low vertices have at least two contacts. Choose distinct outgoing and incoming contacts $p_x,q_x$ of $x$ and similarly $p_y,q_y$ of $y$. Require $p_x,q_y$ to be equal or nonpoor, and likewise $p_y,q_x$. If $d\ge9$ or $e\ge9$, the corresponding vertex has at least eight contacts and can choose two avoiding every poor pair. Otherwise choose any two contacts on each side. There are two possible matchings between them. A single forbidden unordered pair cannot spoil both matchings, since if it occurs twice its two occurrences form one matching. Label a good matching as required. Using §1, all distances involving one low vertex and the core are at most four, and both distances between low vertices use at most $1+2+1$ steps.

Otherwise take $N_G(x)=\{a,y\}$ with $a\in H$. Then $a$ is also a contact of $y$. If $e=2$, the triangle is pendant. We give a general elementary argument for this case below. Suppose $e\ge3$. Orient
$$ y\to x\to a\to y.$$
Choose one contact $p\ne a$ as outgoing from $y$, and all its other contacts incoming. We need every core vertex to reach an incoming contact within two steps. This ensures that everyone in the core reaches $y$ within three and $x$ within four. Outward distances are already at most four.

For $e\ge9$, retain an incoming contact outside all poor pairs, possible since there are at least eight contacts. For $4\le e\le8$ there are at least two incoming contacts and at most one poor pair, so for any source there is an equal or nonpoor incoming contact. For $e=3$ the only incoming contact is $a$, but $b\le n-4=M-2$. Any distinct nonadjacent pair without a common neighbor would cost $M-1$ missing edges. Thus if a poor pair involves $a$, prescribe a path to $a$ of length at most two for its other endpoint, then apply §1.

**Pendant triangle at $a$.** This argument works at every order under consideration, independently of the definition of low. Deleting the two pendant vertices leaves a graph $J$ on $m=n-2$ vertices with at most $m-3$ missing edges. Put $N=N_J(a)$ and $R=V(J)\setminus(N\cup\{a\})$. Apart from edges at $a$ there are at most $|N|-2$ missing edges. Thus $J[N]$ has no isolated vertex. If $s$ edges are missing in $J[N]$, at least $s+2$ members of $N$ see every vertex of $R$, and some two of these are adjacent since $\binom{s+2}2>s$. Extend this edge to a spanning forest of $J[N]$ with one tree per component. Its two-coloring satisfies the hub condition of §1 at $a$. Orient the triangle cyclically. Every route between it and $J$ takes at most four steps via $a$.

## 3. Three low vertices

By §1 the core has an orientation of diameter two, with one edge direction at our disposal. Each low vertex with a direct incoming and outgoing contact has distances at most three to and from the core. Any two such vertices have mutual distances at most four. A two-step route into or out of the core suffices for distances between a low vertex and core vertices. The cases below check the remaining low-to-low routes explicitly. All directions on unused edges can be chosen freely.

**No internal edge.** Give each low vertex an incoming and an outgoing contact.

**One internal edge $xy$, with $z$ isolated in $G[L]$.** Give every vertex two opposite contacts if possible. Otherwise assume $x$ has the single contact $a$, also adjacent to $y$. The case when $y$ has only one contact is the pendant triangle. In the remaining case let $Y,Z$ be the contact sets of $y,z$, both of size at least two. There are $p\in Z,q\in Y$ equal or adjacent, since otherwise the missing edges would number at least $|Y||Z|>|Y|+|Z|-3\ge b$ by (1). Direct $p\to q$ if distinct. Use $z\to p$, $q\to y$, an incoming contact for $z$ and an outgoing contact for $y$ distinct from the respective choices. Direct $y\to x\to a$. Then $z$ reaches $x$ via $p,q,y$ in at most four steps, and $x$ reaches $z$ using the core. Vertex $x$ reaches $y$ through $a$, the core and $q$.

**Path $x,y,z$.** The middle vertex has at least one contact, since otherwise its two neighbors would be nonadjacent. Both ends have at least one. If both ends have at least two, assign opposite contacts at each. When $y$ has only one contact, direct $x\to y\leftarrow z$ and send $y$ into the core. The ends reach $y$ directly and $y$ reaches each through the core. When $y$ has more contacts, just use opposite ones.

Otherwise $x$ has the single contact $a$, also adjacent to $y$. If $z$ has a single contact $b'$, also adjacent to $y$, use both directed triangles
$$ a\to x\to y\to a,\qquad b'\to z\to y\to b'.$$
This works also for $a=b'$. The two ends reach one another via $y$ and a contact in three steps. All three vertices reach and are reached from the core using at most two attachment steps.

If $z$ has at least two contacts, direct $z\to y\to x\to a\to y$ and give $z$ opposite contacts. The only potentially long route is $y$ to $z$. If $y$ has a further contact, send it there to obtain this route through the core. Otherwise $d_G(y)=3$, and (1) gives $b\le d_G(z)-2$. Since $z$ has $d_G(z)-1$ contacts, at least one is equal or adjacent to $a$. Use it as incoming to $z$, prescribing the arc from $a$ if distinct. This gives the required route via $x,a$.

**Triangle $x,y,z$.** If two vertices have no contacts this is the pendant case, as all three without contacts would contradict (1). Otherwise let $r,s,u$ be the contact counts, at least two positive. We have $b\le r+s+u-2$. Some two contact sets contain equal or adjacent vertices, since otherwise the missing cross edges give $b\ge rs+su+ur>r+s+u-2$. Relabel so these contacts are $p$ of $z$ and $q$ of $x$. Prescribe $p\to q$ when distinct. Direct
$$ q\to x\to y\to z\to p,\qquad x\to z.$$
Every low vertex reaches the core and is reached from it using at most two attachment steps. The route from $z$ to $x$ via $p,q$ has length at most three. Prepending $y\to z$ or appending $x\to y$ covers both remaining backward routes within four.

This exhausts the possibilities and proves the theorem. The [finite route check](routes.py) also verifies all the attachment patterns used above with only the core distance bounds. The remaining orders between the finite checks and this theorem need a separate argument.
