# Consecutive divisor sums with multipliers through ten

Write $\sigma(n)=\sum_{d\mid n}d$ and $I(n)=\sigma(n)/n$.

**Unconditional result.** For every $k=1,\ldots,10$ there is an integer $n_k$ such that $\sigma(n_k+1)=k\sigma(n_k)$. More generally, there is a periodic set of shifts of natural density greater than $0.092816883342$ for which **all ten** equations $\sigma(n+h)=k\sigma(n)$ have positive integer solutions. The integer $n$ can depend on $k,h$. This gives existence for these shifts. Infinitely many solutions at each fixed shift is a separate question.

The largest consecutive example here has 888 digits and multiplier 10. A further example at $(h,k)=(6,5)$ has 912 digits. [All decimal examples and both divisor sums](examples.txt) are provided. The [certificate](witnesses.json), [main verifier](verify.py), [primality verifier](lucas.py) and [output](verify.log) use the Python standard library. The final grid count also reads [families.csv](../families.csv), which has its own independent checker.

## 1. A direct sufficient condition

Suppose $I(B)=m$, $h\mid B$, and $m h=k\sigma(h)$. If $p=B/h-1$ is prime and coprime to $h$, take $n=hp$. Then
$$
 n+h=B,\qquad k\sigma(n)=k\sigma(h)(p+1)=m B=\sigma(B).
$$
In particular a multiperfect number with prime predecessor suffices at $h=1$.

For $k=1,2$ use $n_1=14$ and $n_2=5$. The corresponding sums are $24,24$ and $6,12$. For $k=3,\ldots,10$ use the certified predecessors in the file. For example $n_5=14182439039$ and $n_6=26832781969073015897675582668799999$.

Form $S$ from the primes dividing the twenty numbers $n_i,n_i+1$. For any $h$ avoiding all primes of $S$, multiplication by $h$ takes each of these solutions to the shift $h$ by multiplicativity. The set of allowed shifts is periodic with period $\prod_{p\in S}p$. By the Chinese remainder theorem its natural density is $\prod_{p\in S}(1-1/p)$. The verifier obtains 206 distinct primes and a product whose floor after multiplication by $10^{12}$ is $92\,816\,883\,343$.

## 2. What the prime certificates prove

The originating data are factorizations in [Achim Flammenkamp's multiply perfect numbers database](https://wwwhomes.uni-bielefeld.de/achim/mpn.html), edition of 2022-12-31. Only the selected numerical factors are used. [build.py](build.py) can regenerate the file from the [compressed database](https://wwwhomes.uni-bielefeld.de/achim/mpn.gz) with Python and python-flint. All multiperfect identities and all primes are proved independently by running `python3 verify.py` with assertions enabled in this directory. There is no primality oracle in the verifier.

For all listed factors below 10,000 the checker uses trial division. For each larger factor $p$ of a listed multiperfect number, the table gives a full recursive factorization of $p-1$ and a base $a$ verifying
$$
 a^{p-1}=1\pmod p,\qquad
 \gcd(a^{(p-1)/q}-1,p)=1 \quad(q\mid p-1,\ q\ {\rm prime}).
$$
For any prime $r\mid p$ this gives an element of order exactly $p-1$ modulo $r$. Since $p-1\le r-1$, it forces $r=p$. The checker recomputes $\sigma(B)$ from the prime powers and checks every claimed index.

For a large proposed prime $N=B/h-1$, use the known prime factorization of $N+1$. Take a product $K$ of full prime powers in that factorization with $(K-1)^2>N$. The certificate supplies one positive integer $P$. Verify $N$ is odd and $\gcd(N,P^2+4)=1$. Compute
$$ X^j=c_j+d_j X\quad\text{in }(\mathbb Z/N\mathbb Z)[X]/(X^2-PX-1). $$
Check $d_{N+1}=0$ and $\gcd(N,d_{(N+1)/q})=1$ for every prime $q\mid K$. The implementation shares partial powers among the $q$ using a product tree.

To prove sufficiency, take any prime divisor $r$ of $N$. In the splitting field over $\mathbb F_r$ the polynomial has distinct nonzero roots $\alpha,\beta$. We have $\alpha^j-\beta^j=(\alpha-\beta)d_j$. Thus $\alpha/\beta$ has order dividing $N+1$ but not dividing $(N+1)/q$ for each $q\mid K$. Its order is divisible by $K$. The $r$-power map either fixes both roots or exchanges them. Hence the order divides $r-1$ or $r+1$, so $r\ge K-1>\sqrt N$. A composite $N$ would have a prime divisor at most $\sqrt N$. This proves each claimed primality unconditionally.

## 3. Other fixed factors

For a record without a prime witness the verifier still proves $I(B)=k I(A)$, $g=\gcd(A,B)\mid h$, $\gcd(h/g,AB/g^2)=1$ and the required parity condition. By [the four-form construction](../proof.md) this yields an admissible family for each recorded pair. Infinitude from this step is conditional on Dickson's conjecture.

In particular for $h=1,k=11$ we can take $A=1$ and a verified 1,739-digit $11$-perfect $B$. At $k=2$ take $B=6$. Adding the primes of the $11$-perfect number to $S$ yields 375 primes and a density exceeding $0.084244506433$. Every such shift has four-form families for all $2\le k\le11$ by taking $A=1$ and the corresponding even multiperfect $B$. These shifts also retain the unconditional examples for $1\le k\le10$.

In the finite range $1\le h\le64$, $1\le k\le6$ the multiperfect records add 23 pairs to the 247 four-form certificates in the earlier table. Ten of the additional pairs have a direct example by §1. The two sources together give 270 verified admissible families and explicit solutions at 257 distinct pairs. No claim of nonexistence is made for the other pairs.

