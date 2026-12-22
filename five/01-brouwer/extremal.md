# Brouwer's inequality by minimizing over all graphs of a fixed order

This argument uses the projection and cut idea of [Kothari and Tudose](https://arxiv.org/abs/2606.12197). A finite minimization gives the cut bound needed for the unweighted inequality. In particular this argument needs no prior theorem on split-graph eigenvalues. The [other proof](proof.md) gives a sharp stability result.

Fix a finite vertex set $V$, possibly empty. For every graph $G$ on $V$ and every selection $I$ of its Laplacian eigenvalues, indexed with multiplicity, write
$$D(G,I)=|E(G)|+k(k+1)/2-\sum_{i\in I}\mu_i(G),\qquad k=|I|.$$
The empty selection is allowed. Let $D$ be the minimum of these finitely many numbers. At a minimizing pair, discard any selected nonpositive eigenvalues. This cannot increase the value so the resulting pair still minimizes. Let $P$ be the orthogonal projection onto the selected eigenvectors. Then
$$
 P=P^\mathsf{T}=P^2,\quad P\mathbf 1=0,\quad
 \operatorname{tr}P=k,\quad D=|E(G)|+k(k+1)/2-\operatorname{tr}(P L_G).
$$
The centering follows from $L_G\mathbf1=0$ and orthogonality of distinct eigenspaces. Write $d_i=P_{ii}\in[0,1]$ and use the *directed* costs
$$
 b_{ij}=d_j-P_{ij}-e_{ij}(d_i+d_j-2P_{ij}-1),\qquad e_{ij}=\mathbf1_{\{i,j\}\in E(G)} .
$$

## 1. Every cut has cost at least the common minimum

For $S\subseteq V$ of size $r$, form $H$ by filling the clique on $S$, deleting all edges inside $S^c$ and keeping cross edges. The cost directed from $S$ to $S^c$ is
$$
 \sum_{i\in S,j\notin S} b_{ij}
 =|E(H)|-\frac{r(r-1)}2+rk-\operatorname{tr}(P L_H). \tag{1}
$$
Indeed $\sum_{i\in S,j\notin S}(d_j-P_{ij})=rk-r\sum_{i\in S}d_i+\sum_{i,j\in S}P_{ij}$ by the zero row sums. The last two terms give the negative of the trace contribution of the clique. Each cross edge contributes a further $1-(d_i+d_j-2P_{ij})$.

In an orthonormal eigenbasis of $L_H$ the diagonal entries of $P$ are between zero and one and sum to $k$. Thus
$$\operatorname{tr}(P L_H)-rk\le\sum_{\lambda_i(H)>r}(\lambda_i(H)-r).$$

The number of eigenvalues strictly above $r$ is at most $r$. Indeed a vector supported on $S^c$ satisfies $v^\mathsf{T}L_Hv\le r\|v\|^2$ since $S^c$ is independent and every degree there is at most $r$. Restriction to $S$ is therefore injective on the span of all eigenvectors strictly above $r$. Likewise, at most $|V|-r+1$ eigenvalues are strictly below $r$. The map taking a vector to its coordinates on $S^c$ and its sum on $S$ is injective on their span. In its kernel, the clique alone contributes $r\|v\|^2$ to $v^\mathsf{T}L_Hv$, and every other edge contributes a nonnegative square.

Hence, by including as many eigenvalues equal to $r$ as needed, there is a selection $I'$ of size $l\in\{r-1,r\}$ containing all the eigenvalues strictly above $r$ and none strictly below $r$. When $r=0$, take $I'=\varnothing$. Substitution in (1) gives
$$
 \sum_{i\in S,j\notin S} b_{ij}
 \ge D(H,I')-\frac{(l-r)(l-r+1)}2 = D(H,I')\ge D.
$$
The cardinality restriction is essential for the vanishing correction term.

## 2. An average and an exact remainder

For $t\in[0,1]$, take $S_t=\{i:d_i>t\}$. In the average of its directed cut cost, a pair $i,j$ has weight $(d_i-d_j)_+$. Therefore
$$
 D\le\sum_{i,j}(d_i-d_j)_+b_{ij}.\tag{2}
$$
This average is a finite sum of interval lengths times the constant values between consecutive diagonal entries.

Direct multiplication gives
$$
 b_{ij}b_{ji}=d_i d_j-(d_i+d_j)P_{ij}+P_{ij}^2-e_{ij}(d_i+d_j-2P_{ij}-1).
$$
The four sums over ordered pairs are $k^2,0,k,2|E(G)|-2\operatorname{tr}(P L_G)$, using $P\mathbf1=0$ and $P^2=P=P^\mathsf T$. Thus the product sum equals $2D$. Since $b_{ji}-b_{ij}=d_i-d_j$, the same product also equals
$$
 \min(b_{ij},b_{ji})^2+(d_i-d_j)_+b_{ij}+(d_j-d_i)_+b_{ji}.
$$
Summing this expression and using (2) shows $2D\ge\sum_{i,j}\min(b_{ij},b_{ji})^2+2D$. Every minimum must be zero. Then each product $b_{ij}b_{ji}$ is zero and $D=0$.

By the definition of $D$ every spectral selection satisfies the claimed inequality, including the largest $k$ entries for every $k$. The proof covers ties, disconnected graphs and the full selection.
