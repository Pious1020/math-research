# Which intervals have at most two 3-good partitions?

Write $f(n)$ for the number of unordered partitions of $[n]=\{1,\ldots,n\}$ into nonempty sets of size at most three whose sums are powers of three, including $1=3^0$. Set $f(0)=1$.

**Classification for $n\ge1$.**

* $f(n)=1$ precisely for $n\in\{1,2,3,4\}$ or $n=3^t+j$ with $t\ge2$ and $j\in\{-4,-2,-1,0,1,2,3,5\}$.
* $f(n)=2$ precisely for $n=13$, $n=3^t-3$ with $t\ge2$, or $n=3^t-6$ with $t\ge3$.
* All other positive $n$ have $f(n)\ge3$.

In particular $21,75,237,723$ contradict the counting conjecture just after Theorem 3 in [Gurvich–Naumova v3](https://arxiv.org/abs/2508.00946v3), within their reported experimental range. The existence conjecture holds. We use the existence construction of [Bhattacharjee–Bhattacharya](https://hub.valency.io/works/W_afhznbdx) in the form proved in the [recursion notes](opus/REPORT.md), specifically L1–L5, the auxiliary statement $H$, and the two constructions of $H$. The extra arguments here determine the small counts. This is a proof with finite constructive certificates.

## 1. Reflection near the upper end

For $P=3^t\ge27$, $h=(P-1)/2$, consider $n=P-1-a$ with $0\le a<h$. Each element $P-s$ for $a<s\le h$ lies above $P/2$, so its part must sum to $P$ and contains no other such element. Indeed a sum of three distinct entries is strictly below $3P$. Its other elements are either $s$ or two distinct positive integers summing to $s$. The mass left for parts wholly in $[h]$ is exactly
$$
 \sum_{i=1}^h i-\sum_{s=a+1}^h s=a(a+1)/2 . \tag{1}
$$
The only possible part of sum one is $\{1\}$. There are just two possible parts of sum three, namely $\{3\}$ and $\{1,2\}$.

For $a=0,1$ this forces the empty remainder or $\{1\}$. For $a=2$ the remainder is either $\{1,2\}$ or $\{3\}$. In the latter case $P-3$ takes $1,2$. For $a=3$ the remainder has mass six, forcing both sum-three parts. All unmentioned targets are paired with their ordinary complements. This follows in increasing order of $s$ because all smaller available numbers have already been used.

For **$a=5$** the remainder has mass 15. There can be no part of sum one, since $15$ is divisible by three. Five parts of sum three are impossible. Thus there are exactly two parts of sum three and one of sum nine. After removing $1,2,3$ the latter part can only be $\{4,5\}$ or $\{9\}$. In the first case all other parts are complementary pairs. In the second, targets $6,7,8$ cannot split since the least available two numbers have sum nine. Target $9$ must use $4,5$, and later targets are paired. Both choices work because $h\ge13$. In particular the two partitions differ exactly by
$$
 \{\{4,5\},\{9,P-9\}\}\quad\longleftrightarrow\quad
 \{\{9\},\{4,5,P-9\}\}.
$$

## 2. The lower end of a power interval

Let $T=3^t\ge27$, $n=T+j$, $0\le j\le5$. At $j=0$ the part of $T$ is a singleton and the rest is forced by §1. When $j>0$ all entries $T+i$ for $1\le i\le j$ must occur in triples summing to $3T$, since even two largest entries sum to less than $3T$. Every such triple has, after subtracting $T$ throughout, one of the forms
$$
 (i,i',-i-i'),\qquad (i,-b,-c),\quad 0\le b<c,\ b+c=i.
$$
Here $i,i'$ are distinct positive deviations. All negative deviations $-s$ have $s\le 2j-1\le9$. Let $S$ be the set of these positive magnitudes. Then $\sum_{s\in S}s=j(j+1)/2$. If $T$ is unused it must now be a singleton, since three distinct remaining entries cannot sum to $3T$. All remaining elements $T-s>T/2$ require complementary mass $s$, for $s\notin S$. As in (1) the small-only blocks have total mass $j(j+1)/2$.

* For $j=1$ the sole triple of deviations is $(1,0,-1)$.
* For $j=2$, two separate positive triples would both need zero. Thus the triple is $(1,2,-3)$. Small numbers $1,2$ must be partners of $T-1,T-2$, forcing singleton $3$.
* For $j=3$ the small mass six forces $\{3\},\{1,2\}$. Hence $1,2,3\in S$, as no other available numbers can make these targets. Their sum exhausts the mass. Zero cannot be used by the deviation triples, by cardinality. The only positive pair whose sum is at most three is $1,2$. Thus the triples are $(1,2,-3)$ and $(3,-1,-2)$.
* For $j=5$ the small mass 15 again forces $\{3\},\{1,2\}$ and a sum-nine part. Thus $1,2,3\in S$. The remaining sum of $S$ is nine, which gives $\{9\}$ or $\{4,5\}$. The latter would require $10$ or $11$ entries in the deviation triples, impossible modulo three. Thus $S=\{1,2,3,9\}$ and zero is unused. The pair $4,5$ is required to make nine, reducing the rest to $j=3$. The small targets $4,5$ use their ordinary partners, so the small sum-nine part is $\{9\}$.

In every case described the rest is forced by increasing targets and the displayed choices work. The case $j=4$ is handled by the three-witness construction below.

## 3. Three balanced partitions

A balanced partition uses zero-sum triples and possibly the singleton $\{0\}$. For $\ell=3k$ or $3k+1$, $k\ge3$, the interval $[-\ell,\ell]$ has at least three balanced partitions. The first is L1 of the recursion notes with zero-based indices $0\le i<k$,
$$
 A_i=(-3k+i,1+i,3k-1-2i),\qquad
 B_i=(-2k+i,-k+i,3k-2i).
$$
Complete by the singleton zero for $\ell=3k$ or the triple $(-\ell,0,\ell)$ otherwise. The second partition negates all entries of the first. They differ at $-3k$, whose two companions are $1,3k-1$ versus $k,2k$.

For the third, keep the first partition outside the following replacements. Each replacement preserves the multiset of entries and all displayed new triples have sum zero.

* For $k=3r$ replace $B_0,B_r,B_{2r}$ by
$$(-6r,-r,7r),\quad(-5r,-4r,9r),\quad(-3r,-2r,5r).$$
* For $k=3r+1$ replace $A_0,B_{r+1},A_{2r+1}$ by
$$(-9r-3,2r+2,7r+1),\quad(-7r-2,-2r,9r+2),\quad(-5r-1,1,5r).$$
* For $k=3r+2$ with $r\ge2$ replace $A_r,B_{2r+2},B_{3r+1}$ by
$$(-8r-6,3r+4,5r+2),\quad(-4r-2,-3r-3,7r+5),\quad(-r,-1,r+1).$$
* For $k=5$ replace $A_0,B_2,A_3,B_4$ by
$$(-15,7,8),\quad(-12,1,11),\quad(-8,-6,14),\quad(-3,-1,4).$$

In the first case $A_0$ remains unchanged, and in every other case $B_0$ remains unchanged. Thus the third partition differs from the negative partition as well. Translating by a power $T$ gives good parts of sums $T$ and $3T$, provided all entries are positive.

## 4. Fixed symbolic templates

We describe the finite certificates used below in terms of two powers $R$ and $P$. A triple $(u,v,w)$ in [the certificate](counts-certificate.json) represents $u+vR+wP$. A block passes the coefficient test if its vector sum is $(3^b,0,0)$, $(0,1,0)$, $(0,3,0)$, or $(0,0,1)$. Thus it always has an admissible sum. For each row below choose the indicated $c$ in the order of its parameter list. A **template** supplies three distinct partitions of the indicated set, checked by coefficient sums.

| Kind | Parameters | Values of $c$ | Set to cover |
|---|---|---|---|
| low | $j=4,6,7$ | $5,6,7$ | $[1,c]\cup[R-c,R+j]$ |
| short | $a=4,6,7,8,9,10,11,12,13,14$ | $6,7,9,9,10,12,12,16,14,16$ | $[1,c]\cup[P-c,P-a-1]$ |
| near | $q=-6,-4,-3,-2,-1,0,1,2,3,5$ | $7,5,3,3,2,3,3,4,6,7$ | $[1,c]\cup[R-c,R+c]\cup[P-R-c,P-R-q-1]$ |

Here low uses $R\ge27$, short uses $P\ge81$, and near uses $P\ge3R$, $R\ge27$. The indicated intervals are disjoint and positive even at the smallest parameters. The uncovered intervals are tiled by reflection. For low, pair $[c+1,R-c-1]$ to sum $R$. For short, pair $[c+1,P-c-1]$ to sum $P$. For near, pair $[c+1,R-c-1]$ to sum $R$ and $[R+c+1,P-R-c-1]$ to sum $P$. Odd target sums give no fixed points. Thus the symbolic witnesses remain distinct after evaluation.

The finite search in [count.py](count.py) lists all size-one, two and three blocks passing the coefficient test, picks an uncovered entry, and tries every available block containing that entry. Only the first three complete covers are needed. [verify_counts.py](verify_counts.py) checks the supplied witnesses directly without the search.

## 5. Induction

For $1\le n\le26$ direct exact cover gives the following counts, in order:
$$
1,1,1,1,1,2,1,1,1,1,1,1,2,1,20,17,56,95,33,11,2,7,1,2,1,1.
$$
For a nonempty residual set $S$ containing largest element $x$, the recurrence is the sum of counts on $S\setminus B$ over admissible $B\subseteq S$ containing $x$. The empty set has count one. Each partition is counted once by the block of $x$.

Suppose $n\ge27$, and let $T\le n<3T=P$ be consecutive powers of three.

**Upper half, $2n>P$.** Set $a=P-1-n$. All $a=0,1,2,3,5$ are settled by §1. For other $a\le14$ use the short template. For $a\ge15$, any partition of $[a]$ extends by reflection on $[a+1,n]$ to sum $P$. If $f(a)\ge3$, we are done. Otherwise induction implies $a=R+q$ with $R\ge27$ a power of three and $q$ from the near row. Indeed the smaller listed exceptions are at most 14. Also $R\le T$ since $a<(P-1)/2$ and $R-6\le a$. Apply the near template.

**Lower half, $2n<P$.** Write $n=T+j$, so $2j+1\le T$. Section 2 settles $j=0,1,2,3,5$. For $j=4,6,7$ use low with $R=T$. If $j\ge9$ and $j\not\equiv2\bmod 3$, put any good partition on $[T-j-1]$ by existence, and translate the three partitions of §3 by $T$.

It remains that $j\ge8$ and $j\equiv2\bmod3$. Apply the strengthened existence recursion $H(n)$ from the [recursion notes](opus/REPORT.md), adding back the same triple $\{T+j-1,T+j,T-2j+1\}$ in each construction. Let $Q$ be the least power of three strictly larger than $j$.

* If $2j+1\le Q$, the construction has a free balanced interval $[-(j-2),j-2]$ translated by $T$. The first possible $j$ here is $11$, so §3 applies.
* If $2j+1>Q$, then $T\ge3Q$. Write $e=Q-1-j$ and $N=j-(Q-1)/2$. Here $e$ is divisible by three and $N\equiv1\bmod3$. There is a free balanced interval $[-e,e]$. If $e\ge9$, use §3. Otherwise $e\in\{0,3,6\}$. For $Q\ge81$ we have $N\ge34$. The decomposition of $\Delta_N$ in L5 contains a dilated balanced interval of radius $N/2-2$ for even $N$ or $(N-1)/2-3$ for odd $N$, before dilation by two. The radius is divisible by three and at least nine. Repartition it in three ways by §3. This changes only the partition, keeping the required set fixed.
* The remaining pairs $(Q,N)$ are $(9,4),(27,7),(27,10),(27,13)$. The certificate supplies three distinct pairings of $[1,2N-2]$ in each case. For pairs $(z,s)$ the sums $z+s$ are distinct and $\Delta=\{2N-2\}\cup\{z+s-2N-1\}$ has size $N$, is balanced and lies in $[-2N+2,2N-2]$. We check directly that no two elements of $\Delta$ sum to $Q$. This is exactly the property for which L5 uses positivity parity when $T=3Q$. When $T\ge9Q$ the upper size bound suffices. Consequently the same assembly works. Different pairings give different triples containing the pairs of positive deviations $e+z,e+s$.

This exhausts the induction. All uses of the recursion vary disjoint pieces of a partition or use distinct pairings recoverable from the final triples. The process counts unordered partitions.

## Replay

Run **python3 verify_counts.py** for the independent finite checks and **python3 count.py --through 2400** to replay the construction. **python3 count.py --n 75** prints both partitions at order 75. The numerical checks on further orders are regression tests for the implementation. The induction and finite certificates establish the unbounded claim.
