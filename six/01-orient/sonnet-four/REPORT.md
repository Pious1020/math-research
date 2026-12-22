# Diameter four: attack on $m(n,4)\le\binom{n-3}{2}+5$

Notation: $M_4(n)=\binom{n-3}2+5$, $M_3(m)=\binom{m-2}2+4$. Note the identity $M_4(n)=M_3(n-1)+1$. All graphs are simple. Parent inputs used: the diameter-three theorem $m(m,3)=M_3(m)$ for every $m\ge7$ ([induction/proof.md](../induction/proof.md)), and the finite certificates for $n=7,\dots,10$, $d=4$ ([proof.md](../proof.md) §2).

## Verdict

**The sharp bound is NOT proved here for all $n\ge7$, and no large-$n$ threshold is established.** What is proved rigorously:

1. **Theorem A (new, all $n\ge8$).** Let $G$ be bridgeless of order $n\ge8$ with $e(G)\ge M_4(n)$. If $G$ has a vertex of degree two whose two neighbours are nonadjacent, then $G$ has an orientation of diameter at most four.
2. **Theorem H (new, deterministic, all $n$).** A bridgeless graph with a dominating vertex has an orientation of diameter at most four.
3. Structural facts (§3) shrinking the unresolved class, and mechanical validation (§4).

The unresolved class is: bridgeless $G$ with $e(G)=M_4(n)$ in which every degree-two vertex lies in a triangle (including $\delta\ge3$). §5 states exactly what remains.

## 1. Theorem A (ear subdivision through the diameter-three theorem)

**Lemma 1 (adding a vertex).** Let $x$ have neighbours $p,q$ in $G$, and suppose $G-x$ has an orientation $O'$ of diameter $\le3$. Then $G$ has one of diameter $\le4$.
*Proof.* Add $p\to x\to q$. Old distances do not grow. $d(x,v)=1+d(q,v)\le4$ and $d(v,x)=d(v,p)+1\le4$. $\square$

**Theorem A.** Let $n\ge8$, $G$ bridgeless, $e(G)\ge M_4(n)$, $N(x)=\{p,q\}$, $pq\notin E(G)$. Then $G$ has an orientation of diameter $\le4$.

*Proof.* Put $G''=G-x+pq$, a simple graph on $n-1\ge7$ vertices.

*Edge count.* $e(G'')=e(G)-1\ge M_4(n)-1=\binom{n-3}2+4=\binom{(n-1)-2}2+4=M_3(n-1)$.

*Bridgeless.* Every edge of $G''$ lies on a cycle. Let $f\in E(G'')$. If $f=pq$: the edge $xp$ lies on a cycle $C$ of $G$ through $x$; as $\deg x=2$, $C=p\,x\,q\,P\,p$ with $P$ a $q$–$p$ path in $G-x$ of length $\ge2$ (since $pq\notin E$); then $P+pq$ is a cycle of $G''$ through $f$. If $f\in E(G-x)$: take a cycle $C\ni f$ of $G$. If $x\notin C$ it survives. Otherwise $C$ contains the subpath $p\,x\,q$; replace it by the edge $pq$ (not yet on $C$ because $pq\notin E(G)$). The result is a cycle of $G''$ through $f$. $G''$ is connected since $G$ is.

By the diameter-three theorem ($n-1\ge7$), $G''$ has an orientation $O''$ of diameter $\le3$. By symmetry say $p\to q$ in $O''$. Let $O$ be $O''$ with the arc $p\to q$ replaced by $p\to x\to q$.
* $u,v\ne x$: a shortest $u\to v$ path of $O''$ uses the arc $pq$ at most once, so $d_O(u,v)\le3+1=4$.
* $d_O(x,v)=1+d_O(q,v)$. A shortest $q\to v$ path of $O''$ cannot use the arc $p\to q$ (it would re-enter $q$), so it persists in $O$ and $d_O(q,v)\le3$. Likewise $d_O(v,x)=d_O(v,p)+1\le4$, since a shortest $v\to p$ path cannot use $p\to q$. $\square$

*Range.* $n\ge8$ exactly (so that the theorem applies at order $n-1\ge7$). $n=7$ is covered by the parent's finite certificate. No trimming of edges is needed: the argument holds for every $e(G)\ge M_4(n)$.

*Sharpness remark.* For the extremal graph $K_{n-3}\cup C_4$ at a vertex, the middle cycle vertex $x$ has nonadjacent neighbours and $G''$ is the diameter-three extremal graph $K_{n-3}$+triangle with $M_3(n-1)-1$ edges. So Theorem A is consistent with the lower bound, and explains $M_4(n)=M_3(n-1)+1$.

## 2. Theorem H (dominating vertex)

**Theorem H.** If $G$ is bridgeless and $h$ is adjacent to all other vertices, $G$ has an orientation of diameter $\le4$.

*Proof.* $G-h$ has no isolated vertex (it would have degree one in $G$, giving a bridge). Properly 2-colour a spanning forest of $G-h$ (every component has $\ge2$ vertices), classes $A,B$; each vertex has a neighbour of the other colour. Orient $h\to A$, $B\to h$, every $A$–$B$ edge from $A$ to $B$, all other edges arbitrarily. Then $d(h,a)=d(b,h)=1$; $d(h,b)=d(a,h)=2$ via a neighbour on the other side; $d(b,a)=2$ via $h$; $d(a,a')\le3$ via $a\to b_0\to h\to a'$; $d(b,b')\le3$ via $b\to h\to a_0\to b'$; $d(a,b)\le4$ via $a\to b_0\to h\to a_0\to b$ (or $1$ if adjacent). $\square$

This is the deterministic seed for "hub" arguments: in the unresolved class $\min_v c_v\le5$ (average $c_v<6$), so a hub with at most five non-neighbours always exists. The extension of Theorem H to a hub with $\le5$ non-neighbours that also absorbs up to three low-degree vertices is **not done**.

## 3. Structure of the unresolved class (all rigorous; $n\ge8$)

Let $F=\overline G$. For $e(G)=M_4(n)$ we have $|E(F)|=3n-11$.

* **(a)** WLOG $e(G)=M_4(n)$: the parent's argument (a bridgeless graph has a bridgeless spanning subgraph with $\le2n-3\le M_4(n)$ edges, then add edges).
* **(b)** At most three vertices of degree two for $n\ge8$: $k$ such vertices have $k(n-3)-\binom k2$ incident $F$-edges, and for $k=4$ this is $4n-18>3n-11$ iff $n>7$.
* **(c)** At most three vertices of degree $<n/4$: four of them touch more than $4(3n/4-1)-6=3n-10$ $F$-edges.
* **(d)** For $t$ low vertices $T$ and core $H=G-T$: $e_F(H)\le 3n-11-t(n-1)+\sum_{x\in T}\deg x+e_F(T)$. For $t=3$ this is $\sum\deg x+e_F(T)-8$; e.g. three independent degree-two vertices leave at most one missing core edge.
* **(e) Bridge lemma.** Let $\deg x=2$, $N(x)=\{p,q\}$, $pq\in E$, $e(G)=M_4(n)$, $n\ge8$. If $G-x$ has a bridge then $\{x,q,p\}$ is a pendant triangle: $\deg q=2$ and $p$ is a cut vertex.
  *Proof.* Let $f=uv$ be a bridge of $G-x$, with sides $A\ni u$, $B\ni v$. Since $G$ is bridgeless, $x$ has a neighbour on each side, so $p\in A$, $q\in B$, and $pq$ is the only $A$–$B$ edge, i.e. $f=pq$. Then $e(G)\le\binom a2+\binom b2+3$ with $a+b=n-1$. For $2\le b\le n-3$ convexity gives $\le\binom{n-3}2+4<M_4(n)$. So $\min(a,b)=1$, say $B=\{q\}$, giving $\deg q=2$. $\square$
* **(f)** Otherwise ($G-x$ bridgeless) $e(G-x)=M_3(n-1)-1$, one below the diameter-three threshold. By Lemma 1, $G$ is done unless $G-x$ lacks a diameter-three orientation. The parent's failure lists show exactly eight such graphs for each order $8,9,10,11$ at $M_3-1$ edges ([agy/n9_d3_fail_ge24.txt](../agy/n9_d3_fail_ge24.txt) etc.). A proof that this set is a bounded family of explicit shapes for all orders is **not available**: the parent's induction proves only the threshold. Two shapes are known: $K_{n-3}$ with a pendant triangle at $c$, and $K_{n-3}$ with an ear $a,u,v,b$ ($a\ne b$ in the clique). Only the ear has a degree-two vertex with nonadjacent neighbours ($u$ and $v$), so Theorem A applies to $G=(G-x)+x$ unless $x$ is adjacent to $u$ or $v$. The pendant-triangle shape does not: $G$ is then $K_{n-3}$ plus a pendant triangle plus a degree-two vertex $x$ on an edge $pq$ (with $x$ possibly attached to the triangle). Such graphs stay in the unresolved class, and I have no general orientation for them beyond the certificates at $n\le10$.

## 4. Computation (reproducible, only parent tools used, parent files untouched)

Files here: [residual.py](residual.py), [lemmaS_check.py](lemmaS_check.py), [lemmaE_scan.py](lemmaE_scan.py), [hard_core.py](hard_core.py), [g6util.py](g6util.py), [lemmaS_check.log](lemmaS_check.log). Tools: nauty 2.9.3 `geng -cq -d2 n m:m` with $m=M_4(n)$; the parent's `agy/orient_solver.c` compiled unchanged.

* **Lemma S mechanical check.** For every graph with $M_4(n)$ edges and $\delta\ge2$ having a degree-two vertex with nonadjacent neighbours: build $G''$, obtain a diameter-3 orientation from the solver, lift as in Theorem A, and verify diameter $\le4$ by BFS. Result: $n=8$: 440 instances, $n=9$: 4,565, $n=10$: 56,947. **Every $G''$ was solved and every lift verified; 0 failures.** (This checks the construction mechanically; it is not part of the proof.)
* **Class sizes** (graphs with $\delta\ge2$, exactly $M_4(n)$ edges; totals match the parent's table): 

| $n$ | total | Theorem-A reducible | residual | residual with a deg-2 vertex | residual $\delta\ge3$ |
|---:|---:|---:|---:|---:|---:|
| 7 | 89 | 52 | 37 | 33 | 4 |
| 8 | 1,214 | 440 | 774 | 465 | 309 |
| 9 | 25,390 | 4,565 | 20,825 | 6,691 | 14,134 |
| 10 | 803,240 | 56,947 | 746,293 | 102,489 | 643,804 |

  Small orders are dominated by generic graphs; the reduction matters only in the large-$n$ regime where degree-two vertices are the obstruction.
* **Vertex-deletion scan (Lemma 1 with the solver at $d=3$, no theorem assumed).** Graphs with no vertex $x$ such that $G-x$ is bridgeless and diameter-3 orientable: $n=7$: 74/89, $n=8$: 173/1,214, $n=9$: 201/25,390 (of these, also not Theorem-A reducible: 32, 116, 98). The finite certificates already settle all of these graphs. The scan is **not evidence for large $n$**: at small order $G-x$ is far below the diameter-three threshold and often genuinely non-orientable.

## 5. What remains, precisely

* **Unresolved class $\mathcal R_n$:** bridgeless, $e=M_4(n)$, every degree-two vertex in a triangle. By §3(e),(f), a degree-two vertex of $\mathcal R_n$ either is in a pendant triangle $\{x,q,p\}$ (then $G=G_A\cup$ triangle at $p$, with $G_A=K_{n-2}$ minus $n-5$ edges; one needs an orientation of $G_A$ of diameter $\le4$ in which $p$ has out- and in-eccentricity $\le2$; **not proved**), or has $G-x$ among the exceptional diameter-three graphs (**not classified**).
* **Large $n$:** the parent's §3 dense lemma (random orientation, poor pairs at distance 3) should extend to cores of order $n-3,\dots,n$ with $\le3n/4$ missing edges and a bounded number $k\le12$ of prescribed arcs. I did **not** write or re-verify that lemma; no explicit threshold $N_0$ is claimed. After it, one must treat up to three low vertices (by (c),(d)) with ports of out/in distance $\le3$ into the core, low-to-low paths needing core distance $\le2$ between chosen ports, and low vertices attached through other low vertices. Theorem A already removes the hardest configuration (a path of degree-two vertices $x_1x_2x_3$, which forces the middle vertex to have nonadjacent neighbours unless $x_1x_3\in E$).
* **Intermediate orders** $11\le n<N_0$ for $d=4$ are not covered by any certificate (the parent stops at 10).

## 6. Reproduction

```
GENG=/tmp/five-deps-20261219/nauty2_9_3/geng
cc -O3 -std=c11 -o orient ../agy/orient_solver.c
for n in 8 9 10; do m=$(( (n-3)*(n-4)/2 + 5 ))
  $GENG -cq -d2 $n $m:$m | python3 -I lemmaS_check.py $n ./orient; done
for n in 7 8 9 10; do m=$(( (n-3)*(n-4)/2 + 5 ))
  $GENG -cq -d2 $n $m:$m | python3 -I residual.py $n > residual_n$n.g6; done
```
