# A restriction on a possible dimension-six counterexample

Related results cover [sets determined by the gcd, at every modulus](invariant/proof.md), and arbitrary sets when [the modulus is coprime to 15](six-proof/coprime15.md) or [divisible by neither 5 nor 8](six-proof/diagonal.md).

**Theorem.** Let $G=C_N$ be any finite cyclic group. Suppose $A\subseteq G$ has $|A|>5N/6$ and $G\setminus A$ is contained in a proper subgroup of $G$. Then $A$ contains all nonempty sums from a list of six generators, with repetitions allowed.

In particular a counterexample to [Meng's projective statement](https://arxiv.org/abs/2311.12318v2) at $d=6$ would need an omitted set generating $G$. No divisibility of $N$ by 6 is required in the theorem.

Write $B=G\setminus A$. We can assume $0\in B$, since otherwise six zeros work. We use three observations.

* If $x,2x,3x,4x,5x\in A$, the union of $B-jx$ for $0\le j\le5$ has cardinality at most $6|B|<N$. Choose $y$ outside it to obtain the six generators $x,x,x,x,x,y$.
* A subset $Y$ of a finite cyclic group $H$ with $|Y|>2|H|/3$ contains a projective three-cube. In fact some $z,2z$ belong to $Y$, since the complement and its preimage by doubling have total size at most $3|H\setminus Y|<|H|$. Choose $w$ in the intersection of $Y,Y-z,Y-2z$ by the same bound. Use $z,z,w$.
* Passing to the full preimage under reduction from any multiple of $N$ preserves density. A cube found there projects to a cube here, even if some projected entries coincide.

Every proper subgroup is contained in $pG$ for some prime $p\mid N$. Fix one with $B\subseteq pG$. When needed, replace $N$ by a multiple to make $p^3\mid N$.

For $p\ge7$ take $x=1$ in the first observation. For $p=3$ or $5$, if $A$ contains an element $px$ in $pG\setminus p^2G$, the only multiple of $x$ among the first five in $pG$ is $px$, and we are done. Otherwise $A\cap pG\subseteq p^2G$. For $p=3$ this is impossible since $|A\cap 3G|>N/3-N/6=N/6>N/9$. For $p=5$ we have
$$
 |A\cap25G|>N/5-N/6=N/30=(5/6)|25G|.
$$
Take two generators of a cube there using the second observation. Adjoin four copies of 1. All sums using one to four of those copies lie outside $5G$.

It remains to treat $p=2$. All odd residues are present. Assume that the first observation never applies. Let $L_1=2G\setminus4G$, $L_2=4G\setminus8G$, $H=8G$ and $b=|B\cap L_1|$. For $z\in L_1$, choose an odd $x$ with $2x=z$. If both $z$ and $2z$ are present then the first five multiples of $x$ are present. Thus each element of $A\cap L_2$ has both its preimages by doubling in $B\cap L_1$, and $|B\cap L_2|\ge N/8-b/2$. It follows that
$$
 |A\cap H|=N/8-|B|+b+|B\cap L_2|>N/12+b/2.
$$
The two cosets of $H$ comprising $L_1$ have only $b$ omissions between them. In the better coset choose a present $z=2x$, $x$ odd. This is possible since $b/2<N/12<N/8$. The set
$$
 Y=H\cap A\cap(A-z)
$$
then has size greater than $N/12=2|H|/3$. Choose a three-cube in $Y$ and adjoin three copies of $x$. Sums using one or three copies of $x$ are odd. Sums using two are $z$ or $z+Y$, both allowed, and all nonempty sums using none already lie in $Y$. This proves the theorem.

## A second necessary condition

For an arbitrary omitted set, still suppose $A$ is six-cube-free and $|B|<N/6$. Work in a multiple divisible by eight. Put $b_0=|B\setminus 2G|$, $b_1=|B\cap L_1|$ and $b_2=|B\cap L_2|$. If $x$ ranges over odd residues with $4x\in A$, the first observation forces at least one of $x,2x,3x,5x$ to be omitted. Counting preimages gives
$$
 4(N/8-b_2)\le (1+\gcd(3,N)+\gcd(5,N))b_0+2b_1.
$$
Also, for every odd $x$ with $x,2x,3x\in A$, the second observation applied to the shifted intersection in $H$ gives
$$
 |B\cap H|+\sum_{j=1}^3|B\cap(jx+H)|\ge N/24.
$$
Indeed if this sum were smaller we could adjoin three copies of $x$ exactly as above. These are necessary conditions. The general case with $B$ generating all of $G$ remains unresolved here.
