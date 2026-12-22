# A single forbidden four-place hypertournament on six vertices

**Theorem.** For a four-place hypertournament $F$ on six vertices, the following are equivalent.

1. The class of all finite four-place hypertournaments omitting $F$ has ordinary amalgamation.
2. That class has strong amalgamation.
3. The link of every pair of $F$ is a nontransitive tournament.

There are 68 isomorphism types. Exactly eight satisfy (3). We give certificates of failure of ordinary amalgamation for the other 60. This settles the six-vertex **single-prohibition** case of [Konečný's classification question](https://arxiv.org/pdf/2611.20784#page=14). Arbitrary families of prohibitions require separate arguments.

## 1. The two sides

A four-place hypertournament is a bit $\omega$ on each ordered quadruple of distinct vertices, toggled by odd permutations. It suffices to specify it in increasing order. For fixed distinct $a,b$, declare $i\to j$ when $\omega(a,b,i,j)=0$. The resulting tournament is transitive exactly when some ordering of the remaining points gives a constant link bit on increasing pairs. Property (3) is the pair-cancelling condition.

Given two one-point extensions of the same base by $a$ and $b$, use distinct points and make their joint link transitive in any base order. Any new forbidden copy would have to contain both points, contrary to (3). General strong amalgamation follows by adjoining points one at a time. More explicitly, induct on the total number of new points on the two sides. When one side has at least two new points, remove one, amalgamate, then amalgamate this result with the original side over the reduced side. Each problem has smaller total, and taking the induced union at each stage preserves distinctness. This proves (3) implies (2), and (2) implies (1).

For the converse we construct finite diagrams consisting of a common base and two one-point extensions. Write the two new points first, in order $a,b$. Every diagram has three properties.

* Neither side contains the forbidden type. This checks the base alone and each of the two extensions.
* The functions $\omega(a,\cdot)$ and $\omega(b,\cdot)$ differ on some base triple. Thus ordinary amalgamation cannot identify $a$ with $b$.
* Every completion of the bits $\omega(a,b,i,j)$ produces the forbidden type on the two new points and four base points. Even an amalgam with extra points would have such a completion on the induced union.

Each of the four constructions below reduces these properties to finite tables. The [checker](verify.py) uses only the Python standard library and the four JSON files. It recomputes isomorphism types directly. The [log](verify.log) lists the disjoint coverage by construction.

## 2. Encoding and finite tests

On ordered vertices $0,\ldots,5$ list the 15 increasing quadruples lexicographically. The first bit is the least significant bit of an integer. Apply all 720 permutations, toggling for odd parity on each restricted quadruple. Number the resulting orbits by their least integer, starting at zero. In the order $a,b,i,j,k,l$ the six lowest bits encode the joint link. An orbit is pair-cancelling exactly when no member has those six bits all zero or all one. The direct computation partitions all 32,768 labelled tables and finds the pair-cancelling indices $60,\ldots,67$.

For a lookup table encoded by an integer $L$, entry $i$ is $\lfloor L/2^i\rfloor\bmod 2$, with indexing from zero. In each of the next two constructions, the input is an auxiliary ordered structure. A record $[U,V,H]$ gives the two root bits on each increasing triple by looking up its auxiliary pattern in $U,V$, and the base bit on each increasing quartet by looking up its auxiliary pattern in $H$. The auxiliary relations play no role in deciding isomorphism of the output hypertournaments.

## 3. Ordered graphs, 18 types

Use [graphs.json](graphs.json). A pattern on $j$ points is the integer formed from its $\binom j2$ adjacency bits in lexicographic order, low bit first. All $2^{15}$ ordered graphs on six points are tested for the base, and all $2^{10}$ ordered graphs on five points with each root are tested for the sides. The root tables differ and the host will contain all triples.

There is a finite ordered graph $G$ such that for every two-colouring of **all** its pairs, some induced ordered subgraph containing all ordered graphs on four points has the colour of each pair depending only on adjacency. Indeed let $B$ be an ordered sum of copies of all 64 ordered graphs on four points. Apply the [Ramsey theorem for finite ordered graphs](https://arxiv.org/pdf/1706.05558#page=14) first to get $D$ in which every two-colouring of the ordered nonedges admits an induced copy of $B$ monochromatic on nonedges. Then get $G$ in which every two-colouring of edges admits an induced copy of $D$ monochromatic on edges. Restriction to that $D$ and then to $B$ gives the assertion.

Colour each pair $i<j$ by the joint link bit in a putative amalgam. On the copy of $B$ there are only four possible functions of adjacency. For each function the checker finds a four-point ordered graph for which the completed six-table is forbidden. This proves failure for all 18 records.

## 4. Two orders, 14 types

Use [permutations.json](permutations.json). On a tuple increasing in its first order, write the ranks of its elements in the second order as a permutation. Its index is the zero-based lexicographic rank among all permutations of that length. The checks for the base and the two rooted sides use all $6!$ and $5!$ permutations respectively. Again the two root tables differ.

Take a finite rectangular grid, ordered first lexicographically by row then column, and second by column then row. For two rows $i<j$ and two columns $u<v$, record the two joint link bits on
$$
 ((i,u),(j,v)),\qquad ((i,v),(j,u)).
$$
This four-colouring of pairs of rows times pairs of columns is constant on some four rows times four columns if the grid is large enough. To see this, take $M$ columns sufficient for the ordinary four-colour pair Ramsey theorem with target four. Colour each row pair by the vector of answers for all $\binom M2$ column pairs, and take sufficiently many rows to find four rows with the same vector. Then choose four columns by the definition of $M$.

Taking one point in each selected row and column realizes every permutation of four points. On these tuples the joint bit depends only on whether the second order inverts the pair. The checker finds a forbidden completion for every one of the four functions of this inversion bit. The same grid realizes every three-point pattern, so the different root tables prevent identification.

## 5. Sparse marked triples, 26 types

Use [rules.json](rules.json) and the [sparse Ramsey lemma](../proof.md#1-a-sparse-ramsey-family) with $r=2,m=4,L=6$. It supplies a finite ordered set with four-point blocks tagged zero or one. Every two-colouring of pairs has a block with all pair colours equal to its tag. Both tags occur, some triple is uncovered, and for each $W$ of at most six points and at least two,
$$
 \sum_{\text{blocks }D} (|D\cap W|-2)_+\le |W|-2. \tag{1}
$$
In particular two blocks never share a triple. Mark a triple just when it belongs to a block.

A record $[P,u,v,D_0,D_1,15,15]$ uses root defaults $u,v$ on unmarked triples. For each full block of tag $c$, $D_c=[h,A,B]$ prescribes its base bit $h$ and the two lists $A,B$ of root bits in increasing lexicographic triple order. The two 15s mean all four triples of each block are marked. On a quartet that is not a block, collect the four marks in lexicographic triple order as a four-bit integer, low bit first. By (1) on this quartet at most two marks occur. Its base bit is the entry of $P$ indexed by the position of the integer in
$$ (0,1,2,3,4,5,6,8,9,10,12). $$
The checker checks that the root defaults differ or the two lists differ on some tag, and that a block whose six pair bits all equal its tag gives the forbidden type for both choices of tag.

For the side check, enumerate possible traces of the blocks on a five- or six-point set $W$. Retain only intersections of size three or four. If $a$ of them have size four and $b$ have size three, then $2a+b\le |W|-2$. No repeated trace of either size is possible. Enumerate these subsets and filter by (1) on every subset of $W$. This leaves 191 trace sets on five points and 6,301 on six. Try both tags on every full block independently. For five points with a root, a three-point trace may take any root value occurring anywhere in that root's lists for either tag. This includes every actual possibility, even when the position of the omitted fourth point would restrict the choice. No tested side has its prohibited type.

## 6. Two letters and one distinguished base point, the last two types

The two types are the all-zero increasing table and its opposite. They are different orbits in arity four. [words.json](words.json) gives the entries $[H,A,B,Z,AZ,BZ]$. Place the special points $a,b,z$ in that order, followed by an ordered word of ordinary points with letters zero and one. The common base contains $z$ and the word. Read the letters on an increasing tuple as a binary integer **most significant letter first**. Look it up in the table indexed by the tuple's special prefix, using $H$ if empty. For the all-zero type the six tables are
$$
 [37449,\ 4,\ 180,\ 182,\ 1,\ 4].
$$
For the other type take the bitwise complement in the respective table lengths. The checker tests every six-point side word for the prefixes $\varnothing,a,b,z,az,bz$. Repeated letters always refer to distinct points. The root tables differ already on ordinary triples.

Use many consecutive copies of the word $01$, indexed by $i$, with points $i_0,i_1$. Given a completion, colour each index $i$ by the two bits $\omega(a,b,z,i_e)$ for $e=0,1$. Colour each index pair $i<j$ by the four bits $\omega(a,b,i_e,j_f)$ for $e,f\in\{0,1\}$. First take enough indices of a single vertex colour by pigeonhole, then take four of those with a single pair colour by the ordinary finite Ramsey theorem. Choosing at most one point per index realizes every word of length three or four. On these choices only $4\cdot16=64$ joint responses are possible. The checker verifies that each response yields a forbidden copy on $a,b$ and either four ordinary points or $z$ and three ordinary points.

## 7. Replay

From this directory run

~~~sh
python3 verify.py
~~~

The checker derives every quadruple bit from the specified rules and checks all 60 negative orbits, independently of the search programs and any SAT solver. For the graph and permutation tests it reuses a base calculation when two records have the same base table. The Ramsey arguments and the induction for the positive cases are mathematical proofs. The finite tests are executable certificates. This is a computer-assisted proof and has not been formalized in Lean.
