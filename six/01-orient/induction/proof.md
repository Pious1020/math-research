# The sharp diameter-three threshold at every order from seven

For every integer $n\ge7$,
$$
 \boxed{m(n,3)=\binom{n-2}{2}+4.}
$$
This is one less than the value in [Boriboon and Kittipassorn, Conjecture 4](https://arxiv.org/abs/2508.17569). Consequently the graph requested by their Problem 7 for $d=3$ does not exist at any of these orders. The argument below is a computer-assisted proof. Its finite parts are the small-order enumeration and 36 tiny orientations. The induction has no upper cutoff.

**Lower bound.** Attach a triangle to a clique of size $n-2$ at one shared vertex $c$. This bridgeless graph has one fewer edge than the displayed threshold. In a strong orientation the triangle is cyclic, and some clique vertex $v$ has $v\to c$. From the successor of $c$ on the triangle, reaching $v$ takes at least two steps back to $c$ and at least two more, as required.

**Upper bound.** For $7\le n\le11$ use the [small-order witnesses and edge deletion argument](../proof.md). For $n\ge12$ prove the following stronger assertion by induction. All graphs here are simple and finite. Write $F=\overline G$, $c_v=\deg_F(v)$ and $S_v=N_F(v)$. Call $v$ marked when $c_v\le5$.

> If $\delta(G)\ge2$ and $|E(F)|\le 2n-7$, there is an orientation of $G$ of diameter at most three in which every marked vertex lies on a directed triangle.

The hypotheses follow from connected bridgelessness and the edge threshold. We prove the assertion for the entire edge range because markings can change under deletion.

## 1. Finite inputs and duplication

At $n=12$ the complemented inputs are precisely the graphs of maximum degree at most 9 with at most 17 edges. [replay-base.sh](replay-base.sh) enumerates them up to isomorphism with nauty geng 2.9.3. For each input [base12.cpp](base12.cpp) searches for a witness. Its separate verification routine decodes the original bit string again, verifies each edge direction and explicitly enumerates walks through length three. It requires every ordered pair and a length-three return at each vertex of degree at least six in $G$. A search timeout would fail the check. There were [12,230,492 successes](base12.log), including 7,738,587 at 49 edges in $G$. No completeness guarantee of the orientation search is used.

If a vertex lies on a directed triangle, it may be replaced by any nonempty independent set with all its incident arcs duplicated. This may be done at several such vertices simultaneously. Paths with distinct endpoints in the original graph lift by choosing representatives. Within one replacement set the original triangle gives a three-step route between any two copies. Every old directed triangle lifts through every copy of each of its vertices. Extra edges can be oriented arbitrarily.

We use this observation with small spanning subgraphs. The notation $(a,b,c)$ means three independent parts of those sizes with all cross edges, plus a vertex $x$. The neighbors of $x$ and any extra edges are specified separately. [templates.json](templates.json) gives explicit orientations. [templates.py](templates.py) checks them using only Python integer and set operations. Vertex 0 is $x$, then the parts are numbered consecutively. For the lexicographically ordered edges with smaller index first, bit $i$ of a witness reverses edge $i$ from smaller-to-larger, starting at zero. The optional [SAT generator](make_templates.py) is unnecessary for verification. The following list describes all the certificates.

* For $(3,2,1),(3,2,2),(3,3,1),(3,3,2),(3,3,3)$ select any two distinct neighbors of $x$. There is one row for each unordered pair of their part indices, counted from zero. All vertices other than $x$ have directed triangles.
* For $(a,1,1)$ use the following rows. Denote the large part by $U$ and the singletons by $u,v$. Use only the listed edges inside $U$. Apart from the indicated exceptions, every vertex has a directed triangle.

| Row | $a$ | Neighbors of $x$ | Extra edges in $U$ | Exempt |
|---|---:|---|---|---|
| singletons | 3 | $u,v$ | none | $x$ |
| mixed-edge | 3 | $1,u$ | $12$ | $x$ |
| same-edge | 3 | $1,2$ | $12$ | $x$ |
| same-2path | 4 | $1,3$ | $12,23$ | $x$ |
| same-3path | 5 | $1,4$ | $12,23,34$ | $x$ |
| star-2 | 5 | $1,2$ | clique on $2,3,4,5$ | $x,1$ |
| star-6 | 5 | $1,u$ | clique on $2,3,4,5$ | $x,1$ |
| marked | 5 | $1,2,3,4$ | $12$ | none |

Each row has diameter at most three. When enlarging $U$, duplicate the last vertex of $U$. In the two star rows the set replacing that vertex must be adjacent to $2,3,4$, as it will be inside a clique.

## 2. Special vertices

Assume $n\ge13$ and the assertion at $n-1$.

**A degree-two vertex in $G$.** Let $N_G(x)=\{p,q\}$. Then $F-x$ has at most $n-4$ edges on $n-1$ vertices, hence at least three components. Group them into three nonempty parts, all cross edges present in $G$. If their second-largest size is at least two, truncate each size to at most three, retaining $p,q$ and at least one other vertex in each part to be enlarged. The largest size before truncation is at least four. The first family of §1 applies after permuting within parts. Duplicate the retained ordinary vertices to recover the original sizes. Only $x$ is exempt, and $c_x=n-3>5$.

The remaining grouping has sizes $(n-3,1,1)$. One can choose such a grouping with $F[U]$ a tree whenever no grouping with second-largest size at least two exists. Indeed with four or more components a grouping with second-largest size at least two is possible, since $n-1\ge12$. With exactly three components the edge bound forces a forest, so its large component is a tree.

Use the singletons row if $p,q$ are both outside $U$. If just $p$ lies in $U$, use mixed-edge when $p$ has a neighbor in $G[U]$. Otherwise $F[U]$ is a star centered at $p$ and the other vertices of $U$ form a clique in $G$. Use star-6. When both $p,q$ lie in $U$, any path of length one, two or three in $G[U]$ between them suffices by the corresponding row. If there is no such path, $pq\in E(F)$ and every other vertex of $U$ is joined in $F$ to at least one of $p,q$. This uses all $|U|-1$ tree edges. If both have a neighbor in $G[U]$, these neighbors are distinct and adjacent in $G$, giving a path of length three. Otherwise relabel the isolated one in $G[U]$ as $p$ and use star-2. The extra exempt vertex in either star row has degree just three in $G$, so is unmarked. The large part has room for all indicated vertices and duplications.

We may henceforth assume $\delta(G)\ge3$.

**Two leaves of $F$ with the same neighbor $x$.** Call the leaves $u,v$. Together with $U=V\setminus\{x,u,v\}$ they give the same complete tripartite subgraph in $G-x$. Put $D=N_G(x)\subseteq U$, $d=|D|\ge3$. There are at most $n+d-6$ missing edges inside $U$, by subtracting the $n-1-d$ at $x$.

If $x$ is marked, $d\ge n-6\ge7$. Some pair in $D$ is adjacent in $G$ since $\binom d2>2d\ge n+d-6$. Add two more members of $D$ and use the marked row. Otherwise there are two members of $D$ at distance at most two in $G[U]$. If not, the number of missing edges inside $U$ is at least
$$
 \binom d2+(n-3-d)(d-1)>n+d-6.
$$
The difference is concave in $d$ on $[3,n-3]$, with endpoint values $n-6$ and $(n-5)(n-6)/2$. Thus same-edge or same-2path applies. This lets us assume all leaves of $F$ have distinct neighbors.

## 3. Contraction

For distinct $u,v$ put $i=1_{uv\in E(F)}$ and $s=|S_u\cap S_v|$. In $G$ identify $u,v$ to a vertex $z$ adjacent only to their common neighbors. In the new complement this removes $i+s$ edges in total and gives $c_z=c_u+c_v-2i-s$. All other complement degrees stay the same or decrease. If
$$
 i+s\ge2,\qquad c_u+c_v-2i-s\le5, \tag{1}
$$
the new graph satisfies the induction hypotheses. Indeed an outside degree in $G$ drops by at most one, and $z$ has degree at least $n-7$. It is marked, so duplicate it to lift the orientation. All old marked vertices remain on directed triangles.

Suppose no such contraction exists. Two facts follow.

* No edge of $F$ with endpoints of degree at most four each lies in a triangle of $F$, since then $c_u+c_v-2i-s\le8-3=5$.
* For $L=\{v:c_v\le3\}$, any two distinct vertices of $L$ have at most one common neighbor in $F$. Adjacent ones have none. In fact two common neighbors suffice for (1) as soon as $c_u+c_v\le7$.

## 4. A direct orientation

A group is one of the following subsets of vertices.

1. A singleton isolated in $F$.
2. A pair of vertices of $L$ with disjoint $F$-neighborhoods, or an edge of $F$ joining degrees two and at most four.
3. An independent triple of $F[L]$ whose three $F$-neighborhoods have empty intersection.

Every vertex outside a group has a $G$-neighbor inside it. For the extra pair type this uses the first consequence of §3. Every group member misses at most three vertices *outside* its group in $G$.

We claim the assertion follows if there are two disjoint groups $P,Q$ with no $F$-edge between them. Let $R$ consist of the other vertices. Direct
$$
 P\longrightarrow Q,\qquad Q\longrightarrow R,\qquad R\longrightarrow P
$$
on all available edges. Orient any triple as a directed cycle in $G$. For a two-element $P=\{a,b\}$ choose distinct $r,s\in R$ adjacent to both and change just two arcs to give $a\to r\to b$ and $b\to s\to a$. There are at least $n-2-|Q|-6\ge2$ candidates. Make the reverse construction for a two-element $Q$, using the same intermediate vertices if desired. These changes involve disjoint sets of edges. Each vertex of $R$ still sends to at least one member of $P$ and receives from at least one member of $Q$. Every group now has internal distances at most two, allowing intermediates in $R$.

For any $q\in Q,p\in P$ there are at least $n-|P|-|Q|-6$ common neighbors in $R$. At most $1_{|P|=2}+1_{|Q|=2}$ are lost for the path $q\to r\to p$. At least one remains since $|P|+1_{|P|=2}\le3$ and similarly for $Q$. This places every member of $P,Q$ on a triangle. Every $r\in R$ is on one via its surviving contacts. The distances $R\to R$ use $P,Q$ in that order. The distances $R\to P$ and $Q\to R$ use one contact and the internal distance bound. The directions $P\to R$ and $R\to Q$ use a contact and the complete orientation $P\to Q$. Thus all distances are at most three.

## 5. Concentration of small degrees

Assume that there are no two groups as in §4. Write $w(U)=\sum_{v\in U}(4-c_v)$ for $U\subseteq L$. We have
$$
 w(L)\ge14+\sum_{c_v\ge5}(c_v-4) \tag{2}
$$
by the complement edge bound. A subfamily of $L$ with no group must have a common neighbor in $F$ if nonempty. Indeed an empty neighborhood, an edge or two disjoint neighborhoods give a group. Otherwise the vertices are independent and every pair of neighborhoods meets in a unique point by §3. If one of the other sets misses the point of a given pair, these three form a group.

Here is the counting step. Suppose a vertex $x$ is adjacent in $F$ to all of $L$ except a set $O$ of weight at most five. Write $U=L\cap S_x=L\setminus O$, and let $l_i$ count the vertices of degree $i$ there, $i=1,2,3$. Then $|U|\ge4$ by (2) and $l_1\le1$, so $x\notin L$. With $E=\sum_{v\ne x}(c_v-4)_+$, (2) gives
$$
 (c_x-|U|)+E\le 2l_1+l_2+w(O)-10. \tag{3}
$$
For each degree-two vertex $u\in U$ let $v_u$ be its neighbor other than $x$ in $F$. All these $v_u$ are distinct, since otherwise two vertices of degree two share two neighbors. None lies in $U$, by the triangle restriction. At most $c_x-|U|$ belong to $S_x$ and at most $E$ have degree at least five. Hence at least
$$
 10-2l_1-w(O)\ge3
$$
of them have degree at most four and do not neighbor $x$. Among any three there are two nonadjacent in $F$ by §3. The corresponding two edges $uv_u$ are groups with no cross edge. Indeed each $u$ has only its designated neighbor and $x$, and its partner is outside $S_x$. This is a contradiction.

We will also use (3) when an isolated edge of $F$ forms the entire exceptional set $O$. Then $w(O)=6$ and $w(U)\ge8$, so again $|U|\ge4$. We obtain at least two suitable $v_u$. Just one edge $uv_u$ suffices together with the isolated edge, which has no other incident edges.

## 6. Exhausting the complement

If $F$ has an isolated vertex, take it as the first group. All remaining vertices of $L$ must have a common neighbor, or we get the second group immediately. This contradicts §5 with exceptional weight four. The isolated-edge case follows identically using the last paragraph of §5. In what follows all degrees in $L$ are positive and no leaves of $F$ are adjacent to each other.

There are at most two leaves. Four leaves can be put into two pairs since their neighbors are distinct. With exactly three leaves, each nonleaf $v\in L$ would need all three leaf neighbors in $S_v$. Otherwise pair $v$ with a leaf whose neighbor it misses, and pair the other two leaves together. If $v$ is itself a leaf neighbor, use the leaf adjacent to it, so there is no cross edge. At most one $v$ can contain all three neighbors by §3. This would give $w(L)\le11$, contradicting (2).

Put $l=|L|$. Thus $14\le w(L)\le2l+2$ and $l\ge6$. In case $l=6$ equality forces two leaves and four vertices of degree two. The graph $F[L]$ contains no triangle, no four-cycle and no induced pair of disjoint edges, by §§3–4. There is at most one component with an edge. If there is a cycle, a shortest cycle is induced and has length five, since length at least six supplies an induced pair of disjoint edges. A vertex outside this five-cycle has at most one neighbor on it, and one such neighbor would give an induced pair of disjoint edges using the opposite edge. Thus the other vertices are isolated in $F[L]$. Pick one of them, $z$. For each cycle vertex $v$ the opposite edge is one group, so $v,z$ must have a common neighbor in $F$. These five common neighbors are outside the cycle and distinct, since two cycle vertices already have distance at most two on it and a shared outside neighbor gives a triangle or four-cycle through those vertices. This contradicts $c_z\le3$.

It remains that the nontrivial component, if any, is a tree of diameter at most three, since a path of four edges contains an induced pair of disjoint edges. First consider diameter three. Write $a,b$ for the centers, $A,B$ for their respective nonempty sets of other neighbors in $F[L]$, and $I$ for the isolated vertices in $F[L]$. Both $|A|,|B|\le2$.

* If $|I|\ge2$, the edge from $a$ to any member of $A$ forces $B\cup I$ to have a common neighbor, since there are no cross edges to that edge. Similarly $A\cup I$ has a common neighbor. The two neighbors agree by §3 applied to any two members of $I$. Thus §5 applies with exceptional weight at most $w(\{a,b\})\le4$.
* If $|I|\le1$, then $l\le7$. The case $l=6$ forces both centers to have degree two and hence $|I|=2$. So $l=7$, $|I|=1$, and the centers both have degree three. By (2) there must be two leaves of $F$, at least one in $A\cup B$. A leaf in $B$ and the isolated vertex in $I$ form a group, since the latter is not adjacent to $b$. Use an edge from $a$ to $A$ as the other group. Interchange sides if the leaf lies in $A$.

Finally, $F[L]$ is edgeless or a single star together with isolated vertices. In the latter case remove its center, choosing one of degree at least two in $F$ if the star is one edge. This is possible since an isolated edge of $F$ has already been treated. The independent set $I$ left in $L$ has size at least five. We show that some point belongs to all but at most one of its neighborhoods.

If $|I|\ge6$ and some point belongs to at least four neighborhoods, then two outside this collection would give two disjoint triples with empty intersection, using two of the four for each outsider. Otherwise choose six members. At most five of their twenty triples can have a common neighbor, since each such triple consumes three different pairs, and each pair has at most one common neighbor. Here we are in the case of multiplicity at most three, so no pair can be consumed twice. There are ten ways to divide six members into two triples, giving a division into two groups.

If $|I|=5$, then $l=6$ and the neighborhoods have size at most two, with at least one singleton. If pairwise intersecting, they share its point. Otherwise choose a disjoint pair. The other three sets must share a point $x$, so are disjoint from each other off $x$. If neither set of the original pair contains $x$, one of them, of size at most two, misses one of these three sets. This new disjoint pair leaves a triple with empty intersection, a contradiction.

Thus at most one member of $I$ and the possible star center are exceptional. Their weight is at most $3+2=5$, contradicting §5. All cases have now been exhausted. This proves the induction and the sharp formula.

## Reproduction

Run `python3 templates.py` and `./replay-base.sh` in this directory. The latter expects a C++17 compiler and the path to nauty 2.9.3 geng in the environment variable `GENG` if the local default is unavailable. For orders seven through eleven use the [small-order verification](../verify.sh). The finite base relies on isomorphism-free generation by nauty and ordinary integer programs. No proof-assistant verification of this induction is claimed.
