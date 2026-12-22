# Projective cubes in cyclic groups

Write $G_m=\mathbb Z/m\mathbb Z$ and $\Sigma^*(x)$ for the sums over nonempty index subsets of a sequence $x$. Repetitions are allowed. Call $B\subseteq G_m$ a hitting set at length $r$ if every $x\in G_m^r$ has $\Sigma^*(x)\cap B\ne\varnothing$.

**Theorem.** For $d=5$ and for **every** $d\ge7$, there are infinitely many multiples $N$ of $d$ with a set $A\subseteq G_N$ of size strictly larger than $(d-1)N/d$ containing no projective $d$-cube. Thus [Meng, Conjecture 2](https://arxiv.org/abs/2311.12318v2) is false. In the journal numbering the projective statement is Conjecture 4. This result concerns the multiset definition. No assertion of priority is intended.

The [packing theorem and exact height formula](one-residue/proof.md) give a separate proof of this whole range without finite enumeration. In dimension six the bound holds for all [sets invariant under multiplication by units](invariant/proof.md) and whenever [the complement is contained in a proper subgroup](six.md).

## A counterexample without a computer

Take $B=\{0,4,12\}\subseteq G_{16}$. Suppose five generators avoid $B$ in all their nonempty sums. Every nonempty index set summing to zero modulo 4 must then sum to 8 modulo 16. Call such a set a block. There cannot be two disjoint blocks, since their union would sum to 0 modulo 16. Four elements always contain a block by the five partial sums modulo 4, starting with the empty sum. Thus none of the five entries is 0 modulo 4.

Let $x_i$ be the elements congruent to 1, $a_j$ those congruent to 2 and $y_k$ those congruent to 3, all modulo 4. Negating the entire sequence preserves the hypotheses, so assume there are at least as many $x$ as $y$. There can be at most one $y$ and at most three $a$'s, since two disjoint opposite pairs are impossible.

* If there is a $y$, at most one $a$ can occur. With one $a$ we have disjoint blocks $x_1,x_2,a_1$ and $x_3,y_1$. With none, all four $x_i$ coincide in $G_{16}$ since $x_i+y_1=8$. Their sum would give $4x_1=8$, impossible for odd $x_1$.
* With no $y$ and three $a$'s, $a_1,a_2$ and $x_1,x_2,a_3$ are disjoint blocks. With two $a$'s, $x_1+x_2+a_j=8$ for both $j$, so $a_1=a_2$ and $2a_1=8$. This forces $a_1\equiv0\pmod4$.
* With no $y$ and one $a$, all pairs $x_i,x_j$ sum to $8-a_1$, so all four $x$'s coincide. With five $x$'s all four-element sums equal 8, so again they coincide. In either case $4x_1=8$ is impossible.

Therefore $B$ hits at length 5. In $G_{80}$ take all residues whose reductions mod 16 avoid $B$. There are $5\cdot13=65>64$ of them. Reduction preserves each indexed sum, so no five-generator cube is present.

[The complete Lean theorem](Meng.lean) is `Meng.meng_false`. It uses an exhaustive kernel computation on $G_{16}$ as an independent proof of this one disproof. [check.py](check.py) is a direct check on all $\binom{20}5=15504$ multisets, enumerating the 31 nonempty index sets as needed. The following higher-dimensional results use paper proofs and a separate exact finite check.

## Disjoint blocks change the dimension

**Lemma.** If $B\subseteq G_m$ hits at length $r\ge1$ and $k\ge1$, then $kB=\{kb\pmod{km}:b\in B\}$ hits at every length $d\ge kr$ in $G_{km}$.

Take the first $kr$ entries and divide them into $r$ disjoint consecutive lists of size $k$. In each list the $k+1$ partial sums, including zero, have two equal residues modulo $k$. Their difference supplies a nonempty sublist whose sum belongs to $kG_{km}$. This subgroup is isomorphic to $G_m$ by $kb\mapsto b$. The resulting $r$ elements of $G_m$ have a nonempty subsum in $B$. The union of the selected sublists realizes the corresponding element of $kB$. Disjointness ensures that no index is used twice.

If $d|N$, $km|N$, $kr\le d$ and $d|B|<km$ (the last expression is a product), set
$$
 A=\{x\in G_N:x\bmod km\notin kB\}.
$$
The map $b\mapsto kb$ into $G_{km}$ is injective. Consequently
$$
 |A|=N\left(1-\frac{|B|}{km}\right)>N(1-1/d).
$$
The lemma applied after reduction proves cube-freeness. Every positive multiple of $\operatorname{lcm}(d,km)$ works.

## Five finite inputs

| $m$ | $r$ | $B$ | Number of distinct states tested | One avoiding sequence of length $r-1$ |
|---:|---:|---|---:|---|
|16|5|0, 4, 12|282|$1^3,5$|
|24|7|0, 6, 18|3,007|$1^5,7$|
|36|8|0, 6, 24, 30|21,291|$1^5,7,7$|
|32|9|0, 8, 24|24,895|$1^7,9$|
|40|11|0, 10, 30|137,161|$1^9,11$|

Here $1^j$ denotes $j$ copies. [family.py](family.py) checks every row with integers in the Python standard library. Start with $Q=\{0\}$, the possible sums including the empty sum, and lower bound $l=0$. For every $l\le x<m$, all newly generated index sums form $Q+x$. Discard the branch if this intersects $B$. Otherwise recurse with $(Q\cup(Q+x),x)$ and one fewer entry to choose. A branch reaching zero remaining entries exhibits a cube. Every possible multiset occurs in nondecreasing order, and reusing a state is valid since only the remaining count, lower bound and reachable sums affect the test. The script also checks each shorter sequence by explicit enumeration. See [family.log](family.log).

For each row try $k=\lfloor d/r\rfloor$. The available integer interval for a fixed $k$ extends from $kr$ through $\lceil km/|B|\rceil-1$ (using that $k$ even beyond the first such interval is also valid). For transparency, the following overlapping intervals already suffice.

* Use the first row at 5, the second at 7, the third at 8 and the fourth at 9–10.
* The fifth row covers 11–13, 22–26, 33–39 and 44–53. For $k\ge5$ its intervals leave no gap starting at 55, since $11k+10<40k/3$.
* The second row covers 14–15, 21–23, 28–31, 35–39, 42–47 and 49–55. The third row covers 16–17, 24–26, 32–35 and 40–44. The fourth row covers 18–21 and 27–31.

This proves the claimed range. [family.py](family.py) independently constructs and checks the size inequalities through 64. For $d\ge65$ the first row alone works, since $k=\lfloor d/5\rfloor\ge13$ gives $3d\le15k+12<16k$.

## Scope and other definitions

The case $d=6$ is outside this family. The [companion report, §4](opus/REPORT.md) gives diagonal arguments in small dimensions, including a weighted proof at $d=4$. For $d=2,3$, if the complement meets every $\{x,\ldots,(d-1)x\}$, then counting preimages under multiplication by $j$ gives $N\le\sum_{j<d} j|B|\le d|B|$. Otherwise $d$ translates of the complement cover $G_N$ by appending a final generator to $d-1$ copies of $x$, with the same conclusion.

For the separate multiplier condition of Conjecture 3, the supplied example excludes $\{0,4,8,12,20,28,36\}$ in $G_{40}$. Its size is $33>32$. [check.py](check.py) verifies the condition for every $x$ and checks that $1,1,1,13,16$ nevertheless yield a full projective 5-cube in this set.

For an **affine** cube including the base point and allowing repeated nonzero steps, the bound for $d\mid N$, $d\ge2$, follows by using $d$ copies of the nonzero step $N/d$. All $d$ elements of a coset occur, so an avoiding set must omit at least one element from each of the $N/d$ cosets.
