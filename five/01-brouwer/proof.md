# Brouwer's inequality with a sharp separation from threshold graphs

Write $S_k=\sum_{i=1}^k\mu_i$, $D_k=m+k(k+1)/2-S_k$ for a simple undirected graph. A threshold graph is built from one vertex by adjoining isolated or universal vertices. A split graph is a clique together with an independent set and arbitrary cross edges. Put
$$
f(d)=d-\tfrac12\left(\sqrt{d^2+4}+\sqrt{d^2-4}\right),\qquad d\ge2.
$$

**Result.** For every $1\le k\le n$, $D_k\ge0$. For $n\ge8$ and every graph that is not threshold, $D_k\ge f(n-2)>0$. This is sharp for every $2\le k\le n-3$. Section 6 extends the separation to orders 4 through 7 by exact computation and gives the sharp endpoint values. More precisely, every nonsplit graph satisfies $D_k\ge1/81$, independently of order. For split graphs that are not threshold, $D_k\ge f(n-2)$ already for $n\ge4$.

The proof uses the centered-projection method of [Kothari and Tudose, §5](https://arxiv.org/abs/2606.12197) and the invariant-subspace idea of [Bai](https://arxiv.org/abs/0911.2172). All inequalities used below are proved here. The quantitative refinements come from retaining a square in the projection argument and a two-by-two block in the split argument. No priority claim is intended.

## 1. An exact split-graph trace formula

Let $H$ have clique $K$ of size $r$, independent set $T$ of size $s$, cross incidence matrix $B$ of shape $r\times s$, $C=\mathbf1\mathbf1^t-B$ of that same shape, and $e=\sum B_{ij}$. Let $a_i=\sum_j B_{ij}$, $b_j=\sum_i C_{ij}$, $A=\operatorname{diag}(a)$, $F=\operatorname{diag}(b)$. We will prove
$$
\sum_{\ell=1}^n(\mu_\ell(H)-r)_+=e-\operatorname{tr}(CX)\tag{1}
$$
with $X$ an entrywise nonnegative $s\times r$ matrix satisfying
$$
(a_i+b_j)X_{ji}=B_{ij}+(XCX)_{ji}.\tag{2}
$$
If $r=0$ or $s=0$, the graph is empty or complete and (1) holds with an empty matrix. In the latter case $L=nI-J$, so the only possible eigenvalues are $0,n$.

**Shift.** On the hyperplane $\mathbf1^\perp$, $L_H-rI$ acts as
$$
M=\begin{pmatrix} A&C\\-B^t&-F\end{pmatrix}.
$$
Indeed the top-left block of $L_H-rI$ is $A-J$, and on vectors $(x,y)$ of sum zero the term $-Jx$ equals $\mathbf1\sum_j y_j$. The columns of $M$ sum to zero, so its action on the one-dimensional quotient is zero. Its spectrum is $0$ together with that of the symmetric restriction, with multiplicities. This gives exactly the positive eigenvalues needed in (1), including when $H$ is disconnected.

**Monotone construction.** For $0<t<1$ let $M_t$ scale both off-diagonal blocks of $M$ by $t$. Starting with $Z=0$, replace
$$
Z'_{ji}=t\,[B_{ij}+(ZCZ)_{ji}]/(a_i+b_j)
$$
where the denominator is positive. Set the other entries to zero. A column with $a_i=0$ stays zero, so no nonzero numerator is discarded. The map is order preserving and the iterates increase entrywise. If all column sums of $Z$ are at most one, then
$$
a_i\sum_j Z'_{ji}+\sum_j b_j Z'_{ji}
\le t a_i+t\sum_j b_j Z_{ji}.
$$
This follows from $\mathbf1^t Z C Z\le\mathbf1^t C Z=b^t Z$. Since $Z'\ge Z$ the new column sums are at most $t$. Thus the iterates converge entrywise to $X_t$, with column sums at most $t$. The equation $F X_t+X_t A=t(B^t+X_t C X_t)$ makes $(x,-X_t x)$ an invariant graph, with restriction $A-tCX_t$. The action on the quotient, in the coordinate $y+X_t x$, is $tX_tC-F$. Its off-diagonal entries are nonnegative and all column sums are nonpositive, so each eigenvalue has real part $\le0$ by the column Gershgorin disks.

**Signs.** Repeating the construction with $B$ replaced by $C^t$ and the two parts exchanged gives $Y_t$ with column sums at most $t$ and
$A Y_t+Y_t F=t(C+Y_t B^tY_t)$. The subspace $(-Y_t y,y)$ is invariant for $M_t$ and the quotient in $x+Y_t y$ has matrix $A-tY_t B^t$ with nonpositive off-diagonal entries and nonnegative column sums. Its eigenvalues have real parts $\ge0$. The two graph subspaces intersect trivially since $\|Y_t X_t\|_1\le t^2<1$. Their dimensions add to $n$. Consequently the restriction $A-tCX_t$ is similar to the latter quotient and has no eigenvalues with negative real part.

Take $t\uparrow1$ along a subsequence with $X_t\to X$, possible by boundedness. Equation (2) follows by continuity. The characteristic polynomial of $M_t$ factors as those of $A-tCX_t$ and $tX_tC-F$ by invariance. At the limit these factors have roots in the closed right and left half-planes respectively, by continuity of the multiset of roots of monic polynomials. All roots of the product are real by the shift argument. Thus the positive sum is $\operatorname{tr}(A-CX)$, proving (1). No assumption that the limiting graph subspaces are complementary is needed.

**Trace consequence.** For any orthogonal projection $P$ of rank $k$, the diagonal entries of $P$ in an orthonormal eigenbasis of $L_H$ lie in $[0,1]$ and sum to $k$. Thus
$$
\operatorname{tr}(P L_H)\le rk+e-\operatorname{tr}(CX).\tag{3}
$$
In particular $D_k(H)\ge (r-k)(r-k-1)/2+\operatorname{tr}(CX)$, since $m=\binom r2+e$ and one may use the projection on the top $k$ eigenvectors. The integer factor $(r-k)(r-k-1)$ is nonnegative.

## 2. A crossing forces a sharp loss

In a split partition, if all rows of $B$ are nested under inclusion, the graph is threshold. Indeed, a column of zeros gives an isolated vertex. Otherwise a largest row covers every column and its clique vertex is universal. Delete that vertex and repeat, with the empty-part cases immediate. Hence a nonthreshold split graph has two incomparable rows, and two columns on which the selected submatrix of $B$ is $\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Each selected $a_i\le s-1$ and each selected $b_j\le r-1$.

Put $d=n-2\ge2$. On these indices write $X_{\rm sub}=\left(\begin{smallmatrix}x&p\\q&y\end{smallmatrix}\right)$. Since the selected submatrix of $C$ is the identity, (2) and nonnegativity give
$$
d x\ge x^2+pq,\quad d y\ge y^2+pq,\quad
(d-x-y)p\ge1,\quad(d-x-y)q\ge1.\tag{4}
$$
Set $u=d-x-y$. Then $u>0$, $u^2pq\ge1$, and
$$
d^2-u^2=2d(x+y)-(x+y)^2\ge (x-y)^2+4pq\ge4/u^2.
$$
It follows that $(u+2/u)^2\le d^2+4$ and $(u-2/u)^2\le d^2-4$. Taking upper square-root bounds and adding yields
$$
\operatorname{tr}(CX)\ge x+y=d-u\ge f(d).
$$
This proves the split bound. For use below, let $w=(\sqrt{d^2+4}+\sqrt{d^2-4})/2$. Then $w^2=(d^2+\sqrt{d^4-16})/2$, so
$$
 f(d)=\frac{8}{(d+w)(d^2+\sqrt{d^4-16})}>0.
$$
It decreases for $d\ge2$ and is asymptotic to $2/d^3$. For $d=6$, $w>5$ and $\sqrt{6^4-16}>35$, hence $f(6)<8/(11\cdot71)<1/81$.

## 3. An exact deficit identity for arbitrary graphs

For $k=n$, $D_n=\binom{n+1}2-m\ge n$ by the trace and the edge count. For $1\le k<n$ take a top-$k$ orthogonal projection $P$ annihilating $\mathbf1$. This is possible since $L_G\mathbf1=0$ and $L_G$ is positive semidefinite by its sum of edge outer products. If zero eigenvalues are needed, choose them in $\mathbf1^\perp$. Put $d_i=P_{ii}$ and for $i<j$ let
$$
 a_{ij}=d_i+d_j-2P_{ij},\quad h_{ij}=|d_i-d_j|,\quad
 c_{ij}=\tfrac12(|a_{ij}-2e_{ij}|-h_{ij}),
$$
where $e_{ij}$ is the zero-one adjacency indicator. Since $a_{ij}=\|P(e_i-e_j)\|^2\in[0,2]$, the two forms of $c$ are $\min(d_i,d_j)-P_{ij}$ on a nonedge and $1-\max(d_i,d_j)+P_{ij}$ on an edge.

Expanding $(a_{ij}^2-h_{ij}^2)/4=d_i d_j-(d_i+d_j)P_{ij}+P_{ij}^2$ over **ordered** pairs gives $k^2+0+k$ using zero row and column sums, $P^2=P=P^t$, and $\operatorname{tr}P=k$. Diagonal terms vanish. Passing to unordered pairs and replacing $a$ by $a-2e$ adds $\sum_{ij\in E}(1-a_{ij})=m-S_k$. Therefore
$$
D_k=\sum_{i<j}(c_{ij}^2+h_{ij}c_{ij}).\tag{5}
$$

Order vertices so $d_1\ge\cdots\ge d_n$. For $U=\{1,\ldots,r\}$ and $V=U^c$, construct the split graph $H$ complete on $U$, empty on $V$, with the original cross edges. On a cross pair $c_{ij}=d_j-P_{ij}-e_{ij}(a_{ij}-1)$. Since $\sum_{U\times V}P_{ij}=-\sum_{U\times U}P_{ij}$ and the trace contribution of the clique is $r\sum_U d_i-\sum_{U\times U}P_{ij}$, we obtain
$$
\sum_{U\times V} c_{ij}=r k+e(U,V)-\operatorname{tr}(P L_H)\ge0
$$
by (3). Telescoping $h_{ij}=\sum_{i\le r<j}(d_r-d_{r+1})$ gives
$$
D_k\ge\sum_{i<j}c_{ij}^2.\tag{6}
$$
In particular this proves Brouwer's inequality without assuming a strict spectral gap.

## 4. Small loss forces a split graph

Suppose $D_k<1/81$. Every $|c_{ij}|<1/9$ by (6). Partition by $d_i\le1/2$ (low) and $d_i>1/2$ (high). For every $i$ we have $\sum_{j\ne i}P_{ij}^2=d_i(1-d_i)\le1/4$.

* If there is a low-low edge $uv$ with $d_u\ge d_v$, then $P_{uv}< -7/18$. Since $|P_{uv}|\le\sqrt{d_u d_v}\le d_u$, the edge formula gives $d_u>4/9$. Both rows have every other off-diagonal entry of absolute value $<\sqrt{1/4-(7/18)^2}<1/3$. In particular neither vertex is on another low-low edge. The vertex $u$ is adjacent to **every** high vertex, since a nonedge to such a vertex would give $c>4/9-1/3=1/9$. Two disjoint low-low edges are also impossible. Their larger-diagonal endpoints would have to be adjacent by the same nonedge test, which would make another low-low edge.
* If there is a high-high nonedge $uv$ with $d_u\le d_v$, then $P_{uv}>7/18$. Apply the entry estimate to $I-P$ to get $P_{uv}\le\sqrt{(1-d_u)(1-d_v)}\le1-d_u$, hence $d_u<5/9$. The other off-diagonal entries of both rows again have absolute value $<1/3$. Neither vertex is on another high-high nonedge. The vertex $u$ has **no** low neighbor, since such an edge gives $c>1-5/9-1/3=1/9$. Two disjoint high-high nonedges would have their smaller-diagonal endpoints nonadjacent by the same test, again impossible.

The two exceptions cannot coexist, since their designated endpoints would have to be both adjacent and nonadjacent. If there is a unique low-low edge move its designated endpoint to the high side. If there is a unique high-high nonedge move its designated endpoint to the low side. The high side is now a clique and the low side independent. Thus every nonsplit graph has $D_k\ge1/81$. Combining with §2 proves the stated separation.

## 5. Sharp witnesses

For $n\ge 8$ put $h=n-4$ and $0\le j\le h-1$. Choose $H$ on $h$ vertices consisting of $K_{j+1}$ and isolates. Make two new adjacent vertices $u,v$ complete to $H$, then attach a private leaf to each. The two leaves and $u,v$ induce a four-vertex path, impossible in a threshold graph since its last added vertex on those four would have degree zero or three.

The $h-1$ eigenvectors of $H$ orthogonal to constants extend by zero, shifting the corresponding eigenvalues by two. The remaining antisymmetric block in the coordinates on $u$ and its leaf has matrix $\left(\begin{smallmatrix}n-1&-1\\-1&1\end{smallmatrix}\right)$ and characteristic polynomial $x^2-nx+n-2$. The symmetric block in the common hub value, common leaf value, and common value on $H$ is
$$
\begin{pmatrix}n-3&-1&-h\\-1&1&0\\-2&0&2\end{pmatrix},
$$
with polynomial $x(x^2-nx+n)$. At $x=2$ and $x=n-2$ both quadratics are negative for $n>4$. Hence their large roots are above all shifted eigenvalues, which lie in $[2,n-2]$, and their small roots are below. Here $m=\binom{j+1}2+2n-5$ and $S_j(H)=j(j+1)$, also for $j=0$ with empty sum. Therefore
$$
 S_{j+2}=n+\tfrac12(\sqrt{(n-2)^2+4}+\sqrt{(n-2)^2-4})+2j+j(j+1),
 \qquad D_{j+2}=f(n-2).
$$
This realizes every $2\le k\le n-3$. Equality $D_k=0$ itself is already realized by $K_{k+1}$ and isolates for every $1\le k<n$.

## 6. Small orders and exact endpoint values

For $4\le n\le7$ the exact check in [small.py](small.py) uses [nauty geng](https://pallini.di.uniroma1.it/) to generate all unlabeled simple graphs. It tests all bipartitions and on the nonsplit cases isolates every real root of the integer Laplacian characteristic polynomial with multiplicity. The upper endpoints yield $D_k\ge3/5$ for every $k$ on all 2, 13, 100, and 880 nonsplit graphs respectively. The counts of all graphs are 11, 34, 156, 1044. This is enough since $f(d)\le f(2)=2-\sqrt2<3/5$. The witness calculation in §5 applies unchanged to $n\ge5$. All graphs of order $\le3$ are threshold.

**Endpoints.** For a nonthreshold graph on $n\ge4$ the least possible $D_1$ is $2-\sqrt2$. Choose a connected component attaining the largest Laplacian eigenvalue. A connected simple graph on $v$ vertices with $t$ edges satisfies $\mu_1\le v\le t+1$ by the complementary Laplacian identity $L+\bar L=vI-J$ and connectivity. If any edge lies outside the chosen component, or the chosen component is not a tree, this gives $D_1\ge1$. Hence only a tree with isolates remains. A star with isolates is threshold, so the tree contains a three-edge path. Let its two end edges be $a,b$ and its middle edge $c$.

Use the oriented incidence matrix $N$ of the tree, all edges directed from one bipartition class to the other. Then $NN^t=L$ and $N^tN=2I+A$, where $A$ is the adjacency matrix of the line graph on the $m$ edges. The two products have the same nonzero eigenvalues. For the largest eigenvalue of $A$ take a unit vector with nonnegative entries by maximizing the Rayleigh quotient and replacing coordinates by absolute values. Interchange $a,b$ if necessary so that $z_a\ge z_b$. No other tree edge besides $c$ can meet both $a$ and $b$, since that would make a cycle. Hence, for every line-graph vertex outside $\{a,b,c\}$, replacing any connection to $b$ by one to $a$ cannot decrease the quadratic form at $z$. Completing all edges away from $b$ only increases it. The resulting comparison graph is $K_{m-1}$ with a pendant vertex $b$ attached at $c$. Write $Q$ for its adjacency matrix.

Let $v_c=\sqrt2$ and every other $v_i=1$. Then $Qv\le(m-3+\sqrt2)v$ coordinatewise. On an ordinary clique vertex equality holds, at the pendant vertex use $m\ge3$, and at $c$ use $m-1\le(m-3)\sqrt2+2$. The maximum row sum after positive diagonal similarity by $\operatorname{diag}(v)$ bounds the spectral radius. Thus $\mu_1\le2+m-3+\sqrt2$. The path $P_4$ plus isolates realizes equality since its largest eigenvalue is $2+\sqrt2$ (the line graph is $P_3$).

On $\mathbf1^\perp$ the spectrum of the complement is $n-\mu_i$ in reversed order. Substituting $\sum \mu_i=2m$ and $\bar m=\binom n2-m$ gives $D_k(G)=D_{n-1-k}(\bar G)$ for $1\le k\le n-2$. Complementation preserves threshold graphs, so $k=n-2$ has the same minimum. Finally $D_{n-1}=\bar m$ and $D_n=\bar m+n$. A graph with zero or one missing edge is threshold. Two missing disjoint edges realize the minimum because their endpoints induce a four-cycle.

**Combined result for $n\ge4$.** Over all nonthreshold graphs the minimum deficit is $2-\sqrt2$ for $k=1,n-2$, $f(n-2)$ for $2\le k\le n-3$, $2$ for $k=n-1$, and $n+2$ for $k=n$. The middle range is empty for $n=4$. For $n\ge8$ no enumeration is used. In the unrestricted problem the maximum gap $-D_k$ is zero for $k<n$ and $-n$ for $k=n$.

## 7. Classification of the middle-range extremizers

In fact equality for $2\le k\le n-3$ among nonthreshold graphs forces exactly the construction of §5 with $H$ **any** threshold graph on $n-4$ vertices having clique number $k-1$.

The nonsplit estimates are strict compared with $f(n-2)$. In the split case every inequality from $D_k$ down to $f(d)$ must be tight. In particular $x+y=f(d)$ in §2. The two upper bounds on $u\pm 2/u$ must both be equalities because their sum is, so $d^2-u^2=4/u^2$. All inequalities between the two sides in §2 are equalities. Thus $x=y$, $u^2pq=1$, $up=uq=1$, and both diagonal inequalities in (4) are tight. All four entries are positive. In passing from (2) to (4), each coefficient $a_i+b_j$ on the selected block must therefore equal $d$. Each of the selected clique vertices is adjacent to every independent vertex except its own missing neighbor, and each selected independent vertex has degree one. These are exactly the two hubs and two private leaves. Deleting them gives an induced split graph $H$.

The same block computation as in §5 works for this arbitrary $H$, because $0\le\mu_i(H)\le n-4$. It gives
$$D_k(G)=f(n-2)+D_{k-2}(H),\qquad D_0(H):=|E(H)|.$$
Consequently $D_{k-2}(H)=0$. For $k=2$ this says $H$ is empty. Otherwise the strict separation already proved implies $H$ is threshold, also automatic for orders at most three.

For a threshold graph $H$ on $h\ge1$ vertices and $0\le j\le h-1$, $D_j(H)=0$ exactly when $j=\omega(H)-1$. To check this by induction, an isolated vertex appends a zero eigenvalue and preserves the old deficits, with the old full-order deficit strictly positive. Adjoining a universal vertex to an $h$-vertex graph gives eigenvalues $h+1,1+\mu_1,\ldots,1+\mu_{h-1},0$ by restricting to old sum-zero vectors and their orthogonal complement. Thus $D'_j=D_{j-1}$ for $1\le j\le h$ and $D'_0>0$. The base case is a single vertex. This proves necessity and sufficiency, with no uniqueness assertion for the internal threshold graph.
