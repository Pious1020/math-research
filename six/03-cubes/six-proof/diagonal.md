# A five-multiple certificate for 8 ∤ N and 5 ∤ N

**Theorem.** When $8\nmid N$ and $5\nmid N$, every $A\subset C_N$ of density greater than $5/6$ contains $x,2x,3x,4x,5x$. Hence $A$ contains a projective six-cube.

The conclusion about five multiples is stronger than necessary. For the last step, the six translates $B-jx$ for $0\le j\le5$, where $B=C_N\setminus A$, cannot cover $C_N$. A point $y$ outside them supplies the cube with list $x,x,x,x,x,y$.

Replace $N$ by $\operatorname{lcm}(N,324)$ and $A$ by its full inverse image. The density is unchanged, and five multiples upstairs project to five multiples downstairs. The enlarged order has $v_2(N)=2$ and $v_3(N)\ge4$.

For an element $x$, set $i=\min(v_2(x),2)$ and $r=\min(v_3(x),4)$, with $v_p(0)=\infty$. Define an integer weight $w(x)$ by the left table. The right table gives its total incoming weight $W(y)=\sum_{j=1}^5\sum_{jx=y} w(x)$.
$$
\begin{array}{c|rrrrr}
w & 0&1&2&3&4\\\hline
0&4&0&3&0&0\\
1&2&2&0&0&0\\
2&0&2&0&0&0
\end{array}
\qquad
\begin{array}{c|rrrrr}
W & 0&1&2&3&4\\\hline
0&8&12&6&9&0\\
1&12&10&12&0&0\\
2&12&12&12&0&0
\end{array}
$$
Rows index $i$ and columns index $r$. Here is a direct way to reproduce the right table. At $(i,r)$, the two unit multipliers contribute $2w_{ir}$. Multiplication by two contributes $0,2w_{0r},w_{1r}+w_{2r}$ respectively in the three rows. Multiplication by four contributes $2w_{0r}+w_{1r}+w_{2r}$ in the last row and zero elsewhere. Multiplication by three contributes $3w_{i,r-1}$ for $1\le r\le3$ and zero elsewhere. At $r=4$ all preimages have valuation at least three and weight zero. These counts follow from the Chinese remainder theorem and hold at every higher 3-adic exponent.

A uniform element has independent row and column indices with probabilities $(1/2,1/4,1/4)$ and $(2/3,2/9,2/27,2/81,1/81)$, respectively. Hence $\sum_x w(x)=2N$. If every list of five multiples meets $B$, then
$$
  2N\le \sum_{y\in B} W(y)\le 12|B|,
$$
contradicting $|B|<N/6$. This proves the theorem. The short support in the tables suffices for all exponents, simplifying the search in [verify_measure.py](../opus-d6-proof/verify_measure.py).

The proof covers, in particular, orders divisible by six but by neither eight nor five. For a complementary argument allowing every 2-adic exponent when 3 and 5 are units see [coprime15.md](coprime15.md).

