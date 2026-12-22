# Every vertex is abundant for the two stated graph families

Take a finite **nonempty** simple undirected graph $G=(V,E)$. By generators we mean all the closed neighborhoods, or all independent sets. Count distinct sets once. Initially include the empty union. If $V$ is empty there is no element, so the unqualified existential statement fails for the degenerate family $\{\varnothing\}$.

## Closed neighborhoods

Write $N[v]=\{v\}\cup\{w:vw\in E\}$ and $N[A]=\bigcup_{a\in A}N[a]$. Let $\mathcal F=\{N[A]:A\subseteq V\}$. This is union closed since $N[A]\cup N[B]=N[A\cup B]$. Put
$$T(X)=N[V\setminus X].$$
The following statements all concern *sets* in $\mathcal F$, independently of how many generating subfamilies yield a set.

1. $T(X)\in\mathcal F$ and $X\cup T(X)=V$. Every omitted vertex belongs to its own neighborhood.
2. $T(T(X))\subseteq X$ for any $X\subseteq V$. If $v\in T(T(X))$, choose $a\notin T(X)$ with $v\in N[a]$. If $v\notin X$, symmetry gives $a\in N[v]\subseteq T(X)$, a contradiction.
3. For $X=N[A]$, $A\cap T(X)=\varnothing$. Otherwise some $a\in A$ lies in $N[b]$ for $b\notin X$, implying $b\in N[a]\subseteq X$. Hence $X=N[A]\subseteq T(T(X))$, proving that $T$ is an involution on $\mathcal F$.

Fix any $v\in V$ and write $f_v=|\{X\in\mathcal F:v\in X\}|$. The two subfamilies specified by $v\in X$ and $v\in T(X)$ have equal size by the involution. Their union is $\mathcal F$. By inclusion-exclusion,
$$
2f_v=|\mathcal F|+|\{X\in\mathcal F:v\in X,\ N[v]\not\subseteq X\}|.\tag{1}
$$
Thus **every** vertex has frequency at least $1/2$.

The last count is zero exactly when $N[v]$ induces a clique. If it is a clique and $v\in N[A]$, choose $a\in A\cap N[v]$. Then $N[v]\subseteq N[a]\subseteq N[A]$. Conversely if $a,b\in N[v]$ are distinct and nonadjacent, $X=N[a]$ contains $v$ and omits $b$. Both $N[a]$ and $N[b]$ witness the strict surplus. In particular the maximum frequency is exactly $1/2$ iff every component is a clique. A connected nonclique has a shortest path between nonadjacent vertices, whose first three vertices show the middle one is not simplicial. Conversely the union of clique components has one free binary choice per component.

If the empty union is excluded, no other set is lost, since each closed neighborhood is nonempty. For $n=|V|\ge1$ the least possible maximum frequency then equals $2^{n-1}/(2^n-1)$. Indeed $M=|\mathcal F|\le2^n$, $M\ge2$, and $f_v/(M-1)\ge M/(2(M-1))\ge 2^{n-1}/(2^n-1)$. The edgeless graph attains equality.

## Independent sets

All singletons are independent. Every nonempty subset is a union of these singletons, and the empty set itself is independent. The resulting family is $2^V$, in which each vertex occurs $2^{n-1}$ times. If the independent generators are required to be nonempty and the empty union is forbidden, remove just the empty set. Taking **both** kinds of generators also gives $2^V$ if the empty set is allowed.

Two different questions should be kept separate. Allowing an arbitrary *selection* of independent sets would include arbitrary set systems on the edgeless graph. In that reading the existence question is equivalent to unrestricted Frankl. Using only *maximal* independent sets is another variant. For that variant we give exhaustive results through order ten, and make no general claim. On the four-vertex path the maximal independent sets are $13,14,24$, giving seven unions with the empty set. Vertices 2 and 3 occur in only three. This shows why the every-vertex conclusion cannot be transferred to that variant.

## Verification

The Python driver [search.py](search.py) compiles [enumerate.cpp](enumerate.cpp) and partitions the [nauty geng](https://pallini.di.uniroma1.it/) stream by residue class. Each new generator $S$ replaces the distinct masks $F$ by $F\cup\{X\cup S:X\in F\}$, starting at $\{0\}$. Maximal independent sets come from Bron–Kerbosch on the complement. For all independent sets the singleton argument lets us reuse the same powerset for each order. Python also explicitly regenerates all independent sets and checks their unions for every saved extremizer. All minima are compared by cross multiplication. See [counts.json](counts.json) for witnesses and the exact frequency vectors.

The 12,293,434 graphs of orders 1 through 10 give 122,630,935 vertex tests with zero violations of (1)'s half-frequency criterion. Exactly 138 graphs attain maximum $1/2$ for closed neighborhoods. At order ten, 42 attain it and the least maximum among graphs with a nonclique component is $29/46$. The exploratory test “the whole component is a clique iff this vertex is at half” failed already on the two leaves of $P_3$. The field `half_iff_clique_component_failures` counts failures of that discarded test. The two corrected criteria have zero failures.

[GraphUnions.lean](../lean/GraphUnions.lean) proves the stated two variants, the involution, the counting identity, and the individual equality criterion. It uses simple graphs, sets, arbitrary unions of subfamilies on a finite type, and natural-number cardinalities in Mathlib. The existence theorem assumes a nonempty vertex type.
