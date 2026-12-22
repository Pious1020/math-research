# Uniform stability under changes to distance classes

This strengthens [the quantitative circulant proof](proof.md). Use its notation $L=\log n$, $R=\Theta/\sqrt n$, and either of its group hypotheses. A bit corresponds to one inversion class $\{s,-s\}$ with $s\ne0$.

**Theorem.** For any fixed $C>0$ let
$$
 Z_C=\max_{D':\,\#\text{changed bits}\le L^C}
 \left|\Theta(D')/\sqrt n-1\right|,
$$
where $D$ is sampled once and the maximum is over changes to its bits. For any $0<\alpha<2/3$, $1\le p<\infty$ and $A>0$,
$$
 \Pr(Z_C>2L^{-\alpha})=O_{C,\alpha,A}(L^{-A}),
 \qquad \|Z_C\|_p=O_{C,\alpha,p}(L^{-\alpha}).
$$
This maximum permits the choice of both positions and values after seeing the whole graph. In particular the same bounds hold for the law conditioned on any fixed pattern on at most $L^C$ specified classes. To sample that law, sample the independent signs and overwrite just those classes. The conditional normalized mean differs from one by $O(L^{-\alpha})$. The proof of the faster unconditional mean bound uses complementation and does not apply to arbitrary changes.

## 1. A simultaneous kernel estimate

Use the event in §3 of the main proof, on which the original quadratic form $W$ has absolute value at most $1/2$ throughout $\mathcal A$. Put $b'=\min(b,n/(16L^C))$. In the smaller body $\|z\|_2\le1$, $\|z\|_1\le\sqrt{b'}$, any altered quadratic form $W'$ differs from $W$ by at most $4L^C b'/n\le1/4$. Indeed each bit changes at most two signs of modulus one, and $\|F^*z\|_\infty\le\|z\|_1$. For all sufficiently large $n$, a unit vector from either altered kernel in this body would have $|W'|\ge1-b'/n>3/4$, a contradiction. Consequently the exact solution $f'$ for *every* alteration satisfies
$$
 \|f'\|_2\le 2\sqrt{n\omega/b'}=O_C(L^2+L^{C/2}).
$$
The shared event has failure probability $O(\exp(-cL^2))$.

## 2. The trial vector has no large Fourier coordinate

Use $v=H_D[n]/\sqrt n$ as in §§7–8, with the subscript $D=\lfloor L^x\rfloor$ the node cutoff, $3\alpha/2<x<1$. Define $\widehat v=F^*v/\sqrt n$. In $F^* Z_T/n$ at a fixed group element $s$ only assignments with root sum $s$ survive, by character orthogonality. There are at most $n^{\ell_T-1}$ such assignments, since the last leaf is then determined. Each Walsh support has multiplicity at most $2^{d_T}d_T!$. Orthogonality and the coefficient $n^{-\ell_T/2}/\sqrt{a_T}$ therefore give a second moment at most $B_D/n$ per coordinate. The squared coefficient sum of $H_D$ is bounded by $2\pi$, and there are at most $4^D$ trees, giving $\|\widehat v_s\|_{L^2}\le n^{-1/2} B_D$ after increasing the absolute constant in $B_D$.

These coordinates are real sign polynomials of degree at most $D$. By the sign moment inequality of §5, at $r=\lceil L\rceil$ their $L^{2r}$ norms are at most
$$
 (2r-1)^{D/2}B_D/\sqrt n=n^{-1/2+o(1)}.
$$
Markov's inequality and a union bound over $n$ coordinates imply
$\|\widehat v\|_\infty\le n^{-1/4}$ except on probability $\exp(-\Omega(L^2))$.

## 3. Compare all residuals without counting the changes

Let $S$ be the union of the changed classes and $P_S=F\operatorname{diag}(1_S)F^*/n$. Let $K'$ denote the altered operator, $r=v-K\Phi(v)$ and $r'=v-K'\Phi(v)$. Since $0\notin S$, $K$ acts isometrically on this projection. Thus
$$
 \begin{aligned}
 \|r'\|_2&\le\|r\|_2+2\|P_S\Phi(v)\|_2\\
 &=\|r\|_2+2\|P_SK\Phi(v)\|_2\\
 &\le3\|r\|_2+2\|P_Sv\|_2\\
 &\le3\|r\|_2+2\sqrt{2L^C}\,n^{-1/4}
 \end{aligned}
$$
on the second event, uniformly in $S$. We used $K-K'=2KP_S$ and unitarity of $F/\sqrt n$. The same $v$ works for every alteration.

Use (2) of the main proof with the altered solution and the same weights. On the intersection of the two events,
$$
 \sup_{D'} B'\le(\|v\|_2+O_C(L^2+L^{C/2}))
 (3\|r\|_2+2\sqrt{2L^C}n^{-1/4}).
$$
Its expectation restricted to this event is $O_A(L^{-A})$ for every $A$, by (15), §8 and Cauchy–Schwarz. The bound on $v_0$ is unchanged. Therefore except on probability $O_A(L^{-A})$ all the altered graphs satisfy $|\log R'|\le\tau=L^{-\alpha}$, giving the probability estimate. For moments, uniformly $\|F\epsilon'\|_\infty\le\|F\epsilon\|_\infty+4L^C$, so the polynomial-tail bound and truncation argument in §8 apply to the maximum. This proves the theorem.
