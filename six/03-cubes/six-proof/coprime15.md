# The six-cube bound when 3 and 5 are units

**Theorem.** If $\gcd(N,15)=1$, every subset of $C_N$ of size greater than $5N/6$ contains all nonempty indexed subset sums of six elements, with repetitions allowed.

This includes all powers of two. The theorem concerns the auxiliary unrestricted-order problem. Meng's formulation also requires $6\mid N$, so the result on its own does not settle that formulation. It rules out a counterexample obtained by pulling a bad set back from any cyclic quotient of order coprime to 15.

Suppose $G=C_N$ has a counterexample $A$ of least possible order in the stated class. Put $B=G\setminus A$ and write $D_r(x)$ for $x,2x,\ldots,rx$. If $D_5(x)$ lies in $A$, the six translates $B-jx$ for $0\le j\le5$ cannot cover $G$. Taking a point outside them supplies a sixth generator. Hence every $D_5(x)$ meets $B$. If $N$ is odd the five multipliers are units, implying $5|B|\ge N$ by counting. Thus $N$ is even.

Pass to the full inverse image under reduction from $C_{64N}$ and retain the same notation. Density is unchanged and a cube upstairs would project to one downstairs. The missing density in $2^jG$ for every $1\le j\le6$ is at least $1/6$, since that subgroup projects uniformly onto a proper subgroup of the original even-order group. Minimality applies there.

Let $b_i$ denote the relative missing density on $2^iG\setminus2^{i+1}G$ for $0\le i<6$, and $\gamma_j$ the missing density in $2^jG$. Put $a=b_0,b=b_1,c=b_2,z=b_3,\gamma=\gamma_3$. On a uniform choice in the first or second layer, multiplication by 3 or 5 preserves uniformity, while doubling moves to the next layer uniformly. Counting $D_5$ and splitting the total density therefore gives
$$
 3a+b+c\ge1,\qquad 3b+c+z\ge1,\qquad 4a+2b+c+\gamma<4/3.
 \tag{1}
$$
In particular
$$ a+b+\gamma<1/3,\qquad \gamma\ge1/6. \tag{2}$$

**Extension step.** Take any cube of dimension $r$ inside $A\cap 8G$, and let $S$ be its set of sums including zero. Choose $x$ uniformly among the odd elements of $G$. For $s\in S$, each of $x+s,2x+s,3x+s$ is uniform on its respective layer. To extend by two copies of $x$ the union bound costs $|S|(a+b)$, and to extend by three it costs $|S|(2a+b)$. In either case a cost below one guarantees the extension. No independence is assumed.

By (2), $a+b<1/6$. Thus no $D_4(y)$ lies in $A\cap 8G$, since its at most five sums including zero would allow extension by two copies of $x$. Count $D_4$ in the third layer. This gives $2z+b_4+b_5\ge1$. It follows that
$$
 8\gamma=4z+2b_4+b_5+\gamma_6\ge 2z+1+1/6,\qquad z\le4\gamma-7/12.
 \tag{3}
$$

Since $\gamma<1/3$, there is a $y\in8G$ with $y,2y\in A$. Indeed the two preimages of the missing set under these multipliers have total relative size at most $3\gamma$ in $8G$. Choose $w$ in this subgroup so that $w,w+y,w+2y\in A$ by the same union bound. The triple $y,y,w$ gives at most six sums including zero, so the extension step forces $2a+b\ge1/6$. In particular $a+b\ge1/12$ and (2) gives $\gamma<1/4$.

Now $8G$ contains $D_3(y')$ in $A$, since the three multipliers have preimage sizes bounded by $1,2,1$ times the missing size. The extension step with at most four sums forces $u=2a+b\ge1/4$. By (2),
$$ b+2\gamma <2/3-u\le5/12.$$
The second and third inequalities of (1) give $3b+z>2u+\gamma-1/3\ge\gamma+1/6$. Substituting (3) yields $b+\gamma>1/4$. Subtraction gives $\gamma<1/6$, a contradiction.

The only uses of invertibility of 5 are the two counts of $D_5$ in (1). The first count is the only place where the density of $B$ in the layer of fourth multiples enters with a positive lower bound. When 3 is a nonunit the extension cost also changes.

