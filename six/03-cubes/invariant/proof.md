# Six generators for sets invariant under multiplication by units

**Theorem.** Let $N$ be any positive integer and $A\subseteq\mathbb Z/N\mathbb Z$ a union of classes of constant $\gcd(x,N)$. If $|A|>5N/6$, there are $x_1,\ldots,x_6$ such that every nonempty indexed subset sum belongs to $A$. Repetitions are permitted. The threshold is sharp when $6\mid N$.

In particular, no counterexample to the dimension-six case of [Meng's projective cube conjecture](https://arxiv.org/abs/2311.12318v2) can be invariant under all units. This is a result for all orders. The restriction on $A$ is essential to the argument. The original question for arbitrary $A$ remains open here.

For sharpness take the complement of the multiples of six. The seven partial sums of any six entries, including the initial zero, repeat modulo six. Their difference is a nonempty indexed sum outside the set.

## 1. Reduction to three primes

Write $N=PM$ where $P$ has only primes $2,3,5$ and $\gcd(M,30)=1$. In the Chinese remainder decomposition fix a second coordinate $u\in C_M$ for which the first-coordinate slice has density greater than $5/6$. If the slice contains a six-cube, give each generator second coordinate $u$. Every nonempty sum has second coordinate $ju$, $1\le j\le6$, of the same gcd with $M$ as $u$. It is therefore enough to treat the slice. It is invariant under all units of $C_P$, by the original hypothesis.

Pull the slice back to $G=\mathbb Z_2\times\mathbb Z_3\times\mathbb Z_5$, with normalized product measure $\mu$. Equivalently use independent uniform digits in each base, reducing to the required finite powers. All constructed sums project back to the slice, and all densities of sets from the finite group are unchanged. The probability of a zero coordinate is zero. Multiplying a uniform element by $j$ sends it uniformly onto $jG$ of index $j$ for $1\le j\le6$, by reduction of the digits. Translation preserves uniform measure. These facts also apply inside any subgroup $dG$.

Write $B=G\setminus A$ with $\mu(B)<1/6$ and suppose no six-cube is present. For a positive $d$ with primes only in $2,3,5$ let $C_d$ denote the layer on which the three valuations equal those of $d$. Its measure is $4/(15d)$. The pullback is constant on every layer, even if some exponents exceed those in $P$. Say a layer is missing if it lies in $B$. The set $E$ of missing indices has
$$
 W(E)=\sum_{d\in E}\frac1d=\frac{15}{4}\mu(B)<\frac58. \tag{1}
$$
We use $W$ with the same meaning for subsets of $E$.

No $x$ has $x,2x,3x,4x,5x$ all in $A$. Otherwise choose $y$ outside the six translates $B-jx$ for $0\le j\le5$, possible since $6\mu(B)<1$. Five copies of $x$ and one $y$ give a cube. In particular each set $\{d,2d,3d,4d,5d\}$ meets $E$.

## 2. Necessary mass away from subgroups

The following three lower bounds hold even before using layer invariance. Write $W_{\ne p}$ for $W(\{d\in E:p\nmid d\})$, including composite $p$ in this notation. Then
$$
 W_{\ne6}\ge5/48,\qquad W_{\ne5}\ge1/20,\qquad W_{\ne3}\ge5/72. \tag{2}
$$

**Outside $6G$.** Fix $w\in A\cap6G$, which exists by the strict density hypothesis. Let $x$ vary over the points coprime to 6, of measure $1/3$. Try five copies of $x$ and one $w-5x$. Apart from $w$, the sums are $jx,w-jx$ for $1\le j\le5$, all outside $6G$. For the first list, the images of $j=1,5$ are coprime to 6 and have combined preimage cost at most $1+5=6$. The images of $j=2,4$ are even and prime to 3, with cost at most $2+4=6$. For $j=3$ the cost is at most three on the remaining class. These are disjoint target classes. Thus the measure of bad choices of $x$, measured in $G$, is at most $6\mu(B\setminus6G)$ for the first list and the same for the second. This must cover $1/3$. Multiply by $15/4$ to get the first inequality.

**Outside $5G$.** Write $a,c,\gamma$ for the relative missing densities outside $5G$, on $5G\setminus25G$, and in $25G$. The five-multiple obstruction applied to $x$ uniform outside $5G$ gives $c+10a\ge1$, since the first four maps have costs at most $1,2,3,4$. Also $20a+4c+\gamma<25/6$. If $a<1/60$, then $\gamma<1/6+20a<1/2$. Thus $A\cap25G$ has a two-cube. In fact any subset of density greater than $1/2$ meets its translate by one of its own elements. Let $S$ be the at most four sums of that cube including zero. Adjoin four copies of a uniformly chosen $x$ outside $5G$. For $s\in S$, all the sums $jx+s$ for $1\le j\le4$ are allowed except on a set of probability at most $10a$. As $40a<1$, this would give the required six-cube. Hence $a\ge1/60$ and $W_{\ne5}\ge(15/4)(4/5)/60$.

**Outside $3G$.** Define $a,c,\gamma$ analogously for $3G$ and $9G$. We have $c+12a\ge1$ by the five-multiple obstruction and $6a+2c+\gamma<3/2$. These give $a>1/36$ and the last inequality in (2).

## 3. A second alternative at the prime two

We will prove
$$
 W_{\ne4}\ge5/64 \quad\text{or}\quad
 W(E\cap\{8,16,32,64,\ldots\})\ge1/8. \tag{3}
$$
Suppose both fail. Then all layers
$$ L=\{1,2,3,5,6,8,9,2^j\} $$
are present for some $j\ge4$. Indeed every listed index prime to 4 or divisible by 2 exactly once has weight at least $1/9$. Also $8$ alone has weight $1/8$ and $\sum_{j\ge4}2^{-j}=1/8$. Layer $4$ is missing by the five-multiple obstruction at $1$.

Let $a,b,1-u,\gamma$ denote the relative missing densities in $G\setminus 2G$, $2G\setminus4G$, $4G\setminus8G$, $8G$ respectively. Then
$$ 4a+2b+1-u+\gamma<4/3. \tag{4} $$
The failure of the first inequality in (3) gives $4a+b\le 8(a/2+b/4)<1/6$. We claim $\gamma\ge1/3$. Otherwise $A\cap8G$ contains a cube of the form $z,z,y$. To find $z,2z$ use the preimage costs $1,2$, and to find $y,y+z,y+2z$ use three translates of the missing set. This cube has at most six different sums including zero. For each such sum $s$, adjoining three copies of a uniform odd $x$ incurs probability at most $a+b+3a$ that some $s+x,s+2x,s+3x$ is missing. Since $6(4a+b)<1$, this gives a contradiction. Thus (4) implies
$$ u>4a+2b. \tag{5} $$

### The local construction

Let $v$ have 2-adic valuation one. If $v,2v\in A$, then
$$ 3v\in B\quad\text{and}\quad 6v\in B. \tag{6} $$
Here the simultaneous conclusion is needed. Suppose first $3v\in A$ and put $K=1$. Otherwise suppose $6v\in A$ and take $K$ congruent to 1 modulo $2^{j+1}$ and 21 modulo $27\cdot25$. Set
$$ z=v-x,\qquad \delta=2(K-1)v . $$
We will use the six entries $x,x,x,z,z,z+\delta$. A sum choosing $a'$ of the three $x$'s, $b'$ of the first two $z$'s and $c'$ of the final entry is
$$ (a'-b'-c')x+\big(b'+c'+2c'(K-1)\big)v. \tag{7} $$
When the coefficient of $x$ vanishes, the nonempty sums are $v,2v$ and possibly $3v$ for $K=1$. In the second case the factors multiplying $v$ are $1,2,2K-1,2K,2K+1$. The odd neighbours of $2K$ are prime to 30 and $2K$ has the same three valuations as 6. These sums are therefore allowed.

For the other sums we specify $x$ locally. By unit invariance normalize the 2-component of $v$ to 2. Modulo 27 normalize it to $3^r$, where $r$ is its 3-adic valuation truncated at three. Modulo 25 normalize to $5^s$ with the valuation truncated at two. This uses independent units in the three factors, and is harmless also for a coordinate zero modulo the indicated modulus. The case $r=s=0$ is impossible since $2v$ would be in missing layer 4.

* In the 2-component choose $x=3-2^{j-1}$. In (7) the odd coefficients of $x$ give odd sums. For the four pairs $(a',b'+c')=(2,0),(3,1),(0,2),(1,3)$ the valuations are $1,3,1,j$ respectively. The $\delta$ correction has valuation at least $j+3$ if nonzero.
* Modulo 27 take $x=26$ if $r>0$. If $r=0$, take 23 for $K=1$ and 24 for the second case.
* Modulo 25 take $x=24$ if $s>0$. If $s=0$, take 18 for $K=1$ and 13 for the second case.

Substituting in (7), every sum with nonzero coefficient of $x$ has 3-adic valuation at most two and 5-adic valuation at most one. Its layer belongs to $L$. [verify.py](verify.py) checks all $2(4\cdot3-1)(4\cdot3\cdot2-1)=506$ cases, including the balanced sums. For the 2-component it uses $j=4$ as a representative. Only the indicated pair $(1,3)$ has valuation four in that test, and for general $j$ its odd-prime valuations stay zero by the same test. Thus all sums are present. This contradiction proves (6).

### Counting the two exclusions

In $2G\setminus4G$ use relative measure and let $T=\{v:2v\in A\}$, $F=T\cap A$, $f=\mu_{\rm rel}(F)$. Then $T$ has relative size $u$. For a uniform odd $x$ with $2x\in F$, the five-multiple obstruction must come from $x,3x$ or $5x$. Hence $f\le9a$. By (6), $3F$ lies in $B$ but is disjoint from $T$ since $6v\in B$ for $v\in F$. Multiplication by three gives $3F$ relative measure $f/3$. Counting also $T\setminus F$ gives
$$ b\ge u-f+f/3,\qquad
 4a+2b\ge4f/9+2u-4f/3=2u-8f/9\ge u . $$
This contradicts (5) and proves (3).

## 4. The remaining finite calculation

Run `python3 verify.py` in this directory. It reads only the [721 six-tuples](cubes.txt) and uses the standard library. For each tuple of positive integers, put the same integer in all three coordinates of each generator. The verifier computes all 63 nonempty sums $s$ and records their layers $2^{v_2(s)}3^{v_3(s)}5^{v_5(s)}$. At least one of these layers must be missing. The 23 five-multiple tests from §1 give 744 constraints in total.

The remaining test is an exact weighted hitting-set calculation. All weights and bounds have common denominator $7\,776\,000$. Start with the strict budget $5/8$ and all constraints unsatisfied. Choose any unsatisfied constraint and branch on every layer in it that can still fit strictly below budget. On choosing a layer subtract its weight, remove every constraint it satisfies, and subtract its weight from the applicable requirements in (2) and (3), stopping each at zero. No chosen layer can occur again in an unsatisfied constraint. If the remaining budget is at most the maximum of the three outstanding requirements in (2) and the lesser of the two outstanding requirements in (3), no branch can succeed. This test even allows arbitrary further missing layers outside the finite list. Caching identical states changes no conclusion.

Any true counterexample would yield a surviving path, since every constraint selected would contain some member of its $E$ and the weight yet to be chosen would be strictly below the remaining budget. The [verification log](verify.log) reports 42,287 branching states and no surviving path. This contradicts (1) and completes the proof.

