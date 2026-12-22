---
title: "A $P_4$-gadget family attaining the Brouwer deficit $f(n-2)$ at every admissible $k$"
subtitle: "Exact spectra by invariant subspaces, additivity of the deficit, and the class of all threshold cores"
date: "19 December 2026 (Brouwer Phase 2, sonnet-family)"
geometry: margin=2.3cm
fontsize: 11pt
colorlinks: true
---

## 0. Summary

For a graph $G$ with $n$ vertices, $m$ edges and Laplacian eigenvalues $\mu_1\ge\dots\ge\mu_n=0$ put
$$S_k(G)=\sum_{i\le k}\mu_i,\qquad D_k(G)=m+\binom{k+1}{2}-S_k(G)\quad(0\le k\le n),\qquad D_0(G)=m .$$
Brouwer's conjecture is $D_k\ge0$. Let
$$f(d)=d-\tfrac12\big(\sqrt{d^2+4}+\sqrt{d^2-4}\big)\qquad(d\ge2).$$
The Phase 2 search (`certified.json`, $n=11,\dots,16$) found as closest nonthreshold strict graphs deficit exactly $f(n-2)=n-2-\tfrac12(\sqrt{n^2-4n+8}+\sqrt{n^2-4n})$. This note explains the number and gives the family.

**Gadget.** For a graph $H$ on $h\ge1$ vertices let $G(H)$ have vertex set $\{a,u,v,b\}\sqcup V(H)$, $n=h+4$, and edges $au,\ uv,\ vb$, all $ux,\ vx$ $(x\in V(H))$, and $E(H)$. Thus $a\,u\,v\,b$ is an induced $P_4$ whose two middle vertices are joined to *everything* of $H$; $\deg u=\deg v=n-2$, $\deg a=\deg b=1$, $\deg x=d_H(x)+2$.

**Results.**

* **Theorem 1 (spectrum, any $H$).** $\operatorname{spec}L(G(H))=\{0\}\cup\{\tfrac{n\pm\sqrt{n^2-4n}}2\}\cup\{\tfrac{n\pm\sqrt{n^2-4n+8}}2\}\cup\{\mu_i(H)+2:1\le i\le h-1\}$.
* **Theorem 2 (additivity, any $H$).** For $2\le k\le n-3$: $\;D_k(G(H))=f(n-2)+D_{k-2}(H)$.
* **Theorem 3 (tight cores).** For a threshold graph $H$ on $h$ vertices and $0\le j\le h-1$: $D_j(H)\ge0$ with equality iff $j=\omega(H)-1$.
* **Corollary 4 (the family).** For every $n\ge5$ and every $2\le k\le n-3$ there are exactly $\binom{n-5}{k-2}$ pairwise nonisomorphic graphs $G(H)$, $H$ threshold, with $D_k(G(H))=f(n-2)$; all are nonthreshold (split) graphs. Explicitly $G_{n,k}=G(K_{k-1}\cup(n-k-3)K_1)$ has
 $$\chi_{L}(x)=x\,(x^2-nx+n)(x^2-nx+n-2)(x-2)^{n-k-3}(x-k-1)^{k-2}.$$
* **Theorem 5 (attachment calculus).** The same mechanism holds for any core $Q$, any attachment set $S\subseteq V(Q)$ and any $H$; deficits add whenever $|S|$ quotient eigenvalues separate. Theorem 2, the apex lemma and iterated gadgets are special cases (Corollary 6).
* **Computation.** For $5\le n\le8$ an exhaustive census over all graphs shows these $2^{n-5}$ classes are *exactly* the graphs attaining the smallest positive deficit over all graphs and all $k$ (§6); all 198 annealing run files for $n=11..16$ agree. I do **not** prove that $f(n-2)$ is the global minimum for $n\ge9$ (§7).

## 1. Preliminaries

**Fact 0 (the number $f$).** With $s=\sqrt{d^2+4}$, $t=\sqrt{d^2-4}$,
$$f(d)=\frac{16}{(s+t)(d+s)(d+t)} .$$
*Proof.* $f=\tfrac{d-t}2-\tfrac{s-d}2$, and $\tfrac{s-d}2=\tfrac{s^2-d^2}{2(s+d)}=\tfrac2{d+s}$, $\tfrac{d-t}2=\tfrac{d^2-t^2}{2(d+t)}=\tfrac2{d+t}$. So $f=\tfrac2{d+t}-\tfrac2{d+s}=\tfrac{2(s-t)}{(d+s)(d+t)}$ and $s-t=\tfrac{s^2-t^2}{s+t}=\tfrac8{s+t}$. $\square$
Hence $f>0$, $f$ is strictly decreasing, and $d^3f(d)\to2$ (each of the three factors is $\sim2d$). Values: $f(3)=0.079190$, $f(4)=0.031881$, $f(5)=0.016130$, $f(6)=0.009295$, $f(9)=0.002746$, $f(14)=0.000729$.

**Fact 1.** $\mu_1(H)\le h$ for a graph $H$ on $h$ vertices. *Proof.* $L(K_h)-L(H)=L(\overline H)\succeq0$ and $L(K_h)=hI-J\preceq hI$. $\square$

**Threshold graphs.** A graph is *threshold* if it arises from $K_1$ by successively adding an isolated (I) or a dominating (J) vertex; the word $\sigma\in\{I,J\}^{h-1}$ is its creation sequence and $c(\sigma)$ the number of J's. A threshold graph with $\ge2$ vertices has an isolated vertex or a dominating vertex, not both (a dominating vertex is adjacent to an isolated one). Hence the last letter is determined by the isomorphism class, and, since all isolated (resp. dominating) vertices are twins, so is the graph after deleting that vertex: **creation sequences are in bijection with isomorphism classes**, giving $2^{h-1}$ threshold graphs on $h$ vertices, $\binom{h-1}{c}$ of them with $c$ J's. A threshold graph has no induced $P_4$: a $P_4$ contains no isolated and no dominating vertex of itself, so a last-added vertex cannot lie on an induced $P_4$, and induction applies. Therefore every $G(H)$ is nonthreshold.

## 2. Proof of Theorem 1 (three invariant subspaces)

Write $L=L(G(H))$, $(Lf)(y)=\deg(y)f(y)-\sum_{z\sim y}f(z)$, $\mathbf 1_H$ the indicator of $V(H)$. Decompose $\mathbb R^{V}=W_0\oplus W_-\oplus W_+$ (pairwise orthogonal):

* $W_0=\{f:\ f=0\text{ off }V(H),\ \sum_Hf=0\}$, $\dim=h-1$;
* $W_-=\operatorname{span}\{e_a-e_b,\ e_u-e_v\}$, $\dim=2$;
* $W_+=\operatorname{span}\{e_a+e_b,\ e_u+e_v,\ \mathbf 1_H\}$, $\dim=3$.

Total $h+4=n$. Each is $L$-invariant:

**$W_0$.** For $f\in W_0$ and $x\in V(H)$: $(Lf)(x)=(d_H(x)+2)f(x)-\sum_{y\sim_Hx}f(y)-f(u)-f(v)=((L_H+2I)f)(x)$. At $a,b$ the value is $0$; at $u$: $(h+2)f(u)-f(a)-f(v)-\sum_Hf=0$, same at $v$. As $L_H\mathbf 1=0$, $L_H$ preserves $\mathbf 1^\perp$. So $L|_{W_0}\cong(L_H+2I)|_{\mathbf 1^\perp}$ with eigenvalues $\mu_1(H)+2,\dots,\mu_{h-1}(H)+2$ (the spectrum of $L_H$ with one $0$ removed).

**$W_-$.** For $f=\alpha(e_a-e_b)+\beta(e_u-e_v)$: $(Lf)(a)=\alpha-\beta$; $(Lf)(u)=(h+2)\beta-\alpha+\beta=(h+3)\beta-\alpha$; $(Lf)(b),(Lf)(v)$ are the negatives; for $x\in V(H)$, $(Lf)(x)=-f(u)-f(v)=0$. On $(\alpha,\beta)$ the matrix is $\begin{pmatrix}1&-1\\-1&h+3\end{pmatrix}$ with trace $n$, determinant $h+2=n-2$: eigenvalues are the roots of $\lambda^2-n\lambda+(n-2)$, i.e. $\tfrac{n\pm\sqrt{n^2-4n+8}}2$.

**$W_+$.** For $f=\alpha(e_a+e_b)+\beta(e_u+e_v)+\gamma\mathbf 1_H$: $(Lf)(a)=\alpha-\beta$; $(Lf)(u)=(h+2)\beta-\alpha-\beta-h\gamma=(h+1)\beta-\alpha-h\gamma$; for $x\in V(H)$: $(Lf)(x)=(d_H(x)+2)\gamma-2\beta-d_H(x)\gamma=2\gamma-2\beta$. On $(\alpha,\beta,\gamma)$:
$$M_+=\begin{pmatrix}1&-1&0\\-1&h+1&-h\\0&-2&2\end{pmatrix},\quad \operatorname{tr}=n,\quad\textstyle\sum\text{principal }2\times2\text{ minors}=h+2+2+h=n,\quad\det=0\ (M_+\mathbf 1=0),$$
so $\chi_{M_+}=\lambda(\lambda^2-n\lambda+n)$: eigenvalues $0$ and $\tfrac{n\pm\sqrt{n^2-4n}}2$. $\square$

(Equivalently: $\chi_L(x)=x(x^2-nx+n)(x^2-nx+n-2)\,q_H(x-2)$, $q_H=\chi_{L(H)}/x$. This is verified symbolically in $h$, and exactly for 178 random $H$, in §6.)

## 3. Proof of Theorem 2 (additivity)

Write $d=n-2$, so $n^2-4n+8=d^2+4$, $n^2-4n=d^2-4$. Let $A_\pm=\tfrac{n\pm\sqrt{d^2+4}}2$, $B_\pm=\tfrac{n\pm\sqrt{d^2-4}}2$.

**Lemma 3.1 (ordering, $n\ge5$).** $A_+>B_+>n-2\ge\mu_1(H)+2\ge\dots\ge\mu_{h-1}(H)+2\ge2>B_->A_->0$.
*Proof.* $A_+>B_+$ and $B_->A_-$ are clear. $B_+>n-2\iff\sqrt{n^2-4n}>n-4\iff n>4$ (square both sides); the same inequality gives $B_-<2$. $\mu_1(H)+2\le h+2=n-2$ is Fact 1. $A_->0\iff n>2$. $\square$

So for $0\le j\le h-1$, i.e. $2\le k=j+2\le n-3$, the $k$ largest eigenvalues of $G(H)$ are $A_+,B_+,\mu_1(H)+2,\dots,\mu_j(H)+2$ and
$$S_k(G(H))=A_++B_++2j+S_j(H),\qquad A_++B_+=n+\tfrac12(\sqrt{d^2+4}+\sqrt{d^2-4}).$$
With $m(G(H))=3+2h+e(H)=2d-1+e(H)$ ($h=d-2$) and $\binom{j+3}2=\binom{j+1}2+2j+3$:
$$D_{j+2}(G)=2d-1+e(H)+\tbinom{j+3}2-(d+2)-\tfrac{s+t}2-2j-S_j(H)
=\Big[d-\tfrac{s+t}2\Big]+\Big[e(H)+\tbinom{j+1}2-S_j(H)\Big]=f(d)+D_j(H).\ \square$$

**Remark (outside the window).** For $k\in\{1,n-2,n-1,n\}$ the deficit of $G(H)$ exceeds $1$: $D_1=m+1-A_+>n-3-\tfrac1{n-2}\ge\tfrac53$ (as $\sqrt{d^2+4}<d+\tfrac2d$ and $m\ge2n-5$); $S_{n-2}=2m-A_-$, $S_{n-1}=S_n=2m$, and $m\le2n-5+\binom{n-4}2$ give $D_{n-2}>n-4\ge1$, $D_{n-1}\ge2n-5$, $D_n\ge3n-5$. So $f(n-2)$ can be hit by $G(H)$ only inside $2\le k\le n-3$ — which the family fills completely.

## 4. Threshold cores: proof of Theorem 3 and Corollary 4

Both lemmas below are again invariant-subspace computations.

**Lemma I (padding by an isolated vertex).** For any graph $G$ on $N$ vertices, $\operatorname{spec}L(G\cup K_1)=\operatorname{spec}L(G)\cup\{0\}$, hence $D_j(G\cup K_1)=D_j(G)$ for $0\le j\le N$.

**Lemma J (apex).** For $H$ on $h$ vertices, $\operatorname{spec}L(K_1\vee H)=\{h+1,\ 0\}\cup\{\mu_i(H)+1:i\le h-1\}$, and $D_j(K_1\vee H)=D_{j-1}(H)$ for $1\le j\le h$.
*Proof.* On $\{f\ \text{supported on }H,\ \sum f=0\}$, $L=L_H+I$. On $\operatorname{span}\{e_w,\mathbf 1_H\}$ ($w$ the apex): $Le_w=he_w-\mathbf 1_H$, $L\mathbf 1_H=-he_w+\mathbf 1_H$, matrix $\begin{pmatrix}h&-h\\-1&1\end{pmatrix}$, eigenvalues $h+1,0$. By Fact 1, $h+1\ge\mu_1+1$, so for $1\le j\le h$: $S_j=(h+1)+(j-1)+S_{j-1}(H)$; with $e(K_1\vee H)=e+h$:
$D_j=e+h+\binom{j+1}2-h-j-S_{j-1}(H)=e+\binom j2-S_{j-1}(H)=D_{j-1}(H)$. $\square$

**Proof of Theorem 3.** Induction on $h$; claim: for threshold $H$ with $c=c(H)$ and $0\le j\le h-1$, $D_j(H)\ge0$ with equality iff $j=c$. $h=1$: $D_0(K_1)=0$, $c=0$. Step to $H'$ on $h+1$ vertices, $0\le j\le h$:

* $H'=H\cup K_1$, $c(H')=c(H)\le h-1$. If $j\le h-1$, $D_j(H')=D_j(H)$ (Lemma I) and induction applies. If $j=h$: $D_h(H')=D_h(H)=\binom{h+1}2-e(H)\ge h>0$, and $j=h\ne c(H')$.
* $H'=K_1\vee H$, $c(H')=c(H)+1\ge1$. If $j=0$: $D_0(H')=e(H)+h>0$ and $0\ne c(H')$. If $1\le j\le h$: $D_j(H')=D_{j-1}(H)$ (Lemma J), $0\le j-1\le h-1$; zero iff $j-1=c(H)$ iff $j=c(H')$.

Finally $\omega(H)=c+1$: if $x_1,\dots,x_h$ is the creation order then $x_i\sim x_l$ ($i<l$) iff $x_l$ is of type J; a clique with earliest vertex $x_{i_0}$ has all other vertices of type J, so $|C|\le c+1$, and $\{x_1\}\cup\{\text{J-vertices}\}$ is a clique. $\square$

**Proof of Corollary 4.** Theorem 2 gives $D_k(G(H))=f(n-2)+D_{k-2}(H)$; by Theorem 3 the second term is $0$ for threshold $H$ iff $k-2=c(H)$, and positive otherwise (so $D_k(G(H))>f(n-2)$ for all other $k$ in the window). Threshold $H$ on $h=n-4$ vertices with $c(H)=k-2$: $\binom{h-1}{k-2}=\binom{n-5}{k-2}$ classes. Non-isomorphism: in $G(H)$ the degrees are $1$ ($a,b$), $n-2$ ($u,v$) and $d_H(x)+2\in[2,n-3]$ on $V(H)$, so $\{a,b\},\{u,v\}$ and $H=G-\{a,b,u,v\}$ are canonical: $G(H)\cong G(H')\iff H\cong H'$. Splitness: $\{u,v\}\cup K_H$ is a clique and $\{a,b\}\cup I_H$ independent for the clique/independent split $K_H\cup I_H$ of $H$. For $H=K_{k-1}\cup(n-k-3)K_1$ (creation word $J^{k-2}I^{n-k-3}$) the spectrum of $L_H$ is $(k-1)^{k-2},0^{\,n-k-2}$; removing one $0$ and adding $2$ gives $(k+1)^{k-2},2^{\,n-k-3}$ in Theorem 1. $\square$

For $n=11$ this gives $1,6,15,20,15,6,1$ classes at $k=2,\dots,8$ ($64$ in total). The twelve strict graphs of the two snapshots of `certified.json` seen during this session are all of this form (creation word of $H$, with $k=c+2$): current copy $(n,k,\text{word})=(11,8,J^6)$, $(12,9,J^7)$, $(13,9,JIJ^6)$, $(14,6,IIJIIJJIJ)$, $(15,11,JJJIJ^6)$, $(16,11,JJJIJJJIJJJ)$; earlier copy $(11,7,JJIJJJ)$, $(12,6,IJJJIJI)$, $(13,8,JJIJJJIJ)$, $(14,3,IIIIIJIII)$, $(15,6,IJIJIIJJII)$, $(16,10,JJIJJJIJIJJ)$. (The smallest case $n=5$, $H=K_1$ is the bull graph, $D_2=f(3)=0.0792$.)

**Padding.** By Lemma I, $G\cup K_1$ keeps every deficit of $G$: the level $f(n'-2)$ also appears at every $n\ge n'$, which is why the next positive level above $f(n-2)$ in the census is $f(n-3)$ (§6).

## 5. The attachment calculus (broadest class justified)

Let $Q$ be a graph on $q$ vertices, $S\subseteq V(Q)$ with $|S|=s$, $H$ any graph on $h\ge1$ vertices; $G=Q\oplus_SH$ is the disjoint union plus all edges between $S$ and $V(H)$. Let $M=M(Q,S,h)$ be the symmetric $(q+1)\times(q+1)$ matrix on $V(Q)\cup\{*\}$:
$$M=L_Q+h\,\mathrm{diag}(\mathbf 1_S)\ \text{on }V(Q),\qquad M_{a*}=M_{*a}=-\sqrt h\ (a\in S),\ \text{else }0,\qquad M_{**}=s .$$

**Theorem 5.** $\operatorname{spec}L(G)=\operatorname{spec}(M)\uplus\{\mu_i(H)+s:\ 1\le i\le h-1\}$.
*Proof.* $U_1=\{f$ supported on $V(H)$, $\sum f=0\}$: for $x\in V(H)$, $(Lf)(x)=(d_H(x)+s)f(x)-\sum_{y\sim_Hx}f(y)$ and $(Lf)(a)=-\sum_Hf=0$ for $a\in S$ (and $0$ for $a\notin S$); so $L|_{U_1}=(L_H+sI)|_{\mathbf 1^\perp}$. Its orthogonal complement $U_2=\{f:\ f|_{V(H)}\text{ constant}=w\}$ is invariant by symmetry. In the orthonormal basis $\{e_a\}\cup\{\mathbf 1_H/\sqrt h\}$: $(Lf)(a)=(L_Qf)(a)+[a\in S]\,h\,(f(a)-w)$ and $(Lf)(x)=sw-\sum_{a\in S}f(a)$ for $x\in V(H)$ (the $H$-edges cancel against $d_H(x)w$); with $w'=\sqrt hw$ this is $M$. $\square$

**Corollary 5.1 (additivity).** Let $s\ge1$, $\theta_1\ge\dots\ge\theta_{q+1}$ the eigenvalues of $M$, and assume the separation $\theta_s\ge h+s$, $\theta_{s+1}\le s$. Then for $0\le j\le h-1$
$$D_{s+j}(G)=\Delta+D_j(H),\qquad \Delta=\Delta(Q,S,h)=e(Q)+sh+\tbinom{s+1}2-(\theta_1+\dots+\theta_s).$$
*Proof.* By Fact 1, $s\le\mu_i(H)+s\le h+s$, so the top $s+j$ eigenvalues are $\theta_1..\theta_s,\mu_1+s,\dots,\mu_j+s$. Use $e(G)=e(Q)+e(H)+sh$ and $\binom{s+j+1}2=\binom{s+1}2+\binom{j+1}2+sj$. $\square$

*Special cases.* $(Q,S)=(K_1,V(Q))$: $M=\begin{pmatrix}h&-\sqrt h\\-\sqrt h&1\end{pmatrix}$, $\Delta=0$ — Lemma J. $(Q,S)=(P_4,\{u,v\})$: $\operatorname{spec}M=\{A_\pm,B_\pm,0\}$, separation is Lemma 3.1, $\Delta=3+2h+3-(A_++B_+)=f(n-2)$ — Theorem 2. In words: **deficit = gadget deficit $\Delta$ + deficit of the attached graph**, as soon as the number of top quotient eigenvalues equals the number $s$ of attachment vertices; the $P_4$ gadget is the one with $\Delta=f(n-2)$, and tight $H$ (threshold) make the sum exactly $\Delta$.

**Corollary 6 (iteration).** For $t\ge1$ let $G^{(t)}=G(G^{(t-1)})$, $G^{(0)}=H$, $n_i=h+4i$. For $2t\le k\le 2t+h-1$:
$$D_k(G^{(t)})=\sum_{i=1}^tf(n_i-2)+D_{k-2t}(H).$$
(Induction with Theorem 2: each step needs $2\le k-2(t-i)\le n_i-3$, which holds in this range.) So the positive levels $\,f(n-2)+f(n-6)+\dots$ occur, and $f(n-2)$ itself is the lowest.

## 6. Computational checks (all reproducible: `run_all.sh`, logs in `logs/`)

| script | what | result |
|---|---|---|
| `symbolic_blocks.py` | sympy, $h$ symbolic: $W_-$, $W_+$, 5×5 quotient char. polys; Theorem 2 arithmetic; Lemma J; Fact 0 | all OK |
| `verify_spectrum.py` (1) | exact $\chi_{L(G(H))}=x(x^2-nx+n)(x^2-nx+n-2)q_H(x-2)$, random $H$, $h\le8$ | 178/178 |
| (2) | $D_k(G(H))=f(n-2)+D_{k-2}(H)$, random $H$, $h\le14$, all $2\le k\le n-3$ | 6300 pairs, err $\le1.1\cdot10^{-13}$ |
| (3) | exact spectrum of $G_{n,k}$, $5\le n\le20$, all $k$ | 136/136 |
| (4) | $D_k(G_{n,k})=f(n-2)$, $5\le n\le80$, all $k$; nonthreshold | 2926 graphs, rel. err $4\cdot10^{-7}$ |
| (5) | iterated gadget (Cor. 6), $t=2$ | 1120 cases, err $4\cdot10^{-14}$ |
| `tight_threshold.py` | all 4094 threshold graphs $h\le12$: $D_j=0\iff j=c=\omega-1$, Lemmas I/J; census of **all** graphs $h\le7$ | no nonthreshold tight $(H,j)$ |
| `exhaustive_small.py` + `classify_extremal.py` | all graphs $n=5..8$ (degree-sorted labelings), all $k$ | see below |
| `decompose_certified.py`, `old_snapshot_check.py` | the six strict graphs of the current `certified.json` (60-digit arithmetic) and of the earlier copy | all 12 are $G(H)$, $H$ threshold, $k=c(H)+2$, deficit $=f(n-2)$ (to $10^{-58}$ for the current copy) |
| `check_runs.py` | all 198 `runs/*.json` (n=11..16): 660–990 nonthreshold strict records per $n$ | none closer than $f(n-2)$; every record at $f(n-2)$ is $G(H)$, $H$ threshold, $k=c+2$ |
| `gadget_calculus.py` | Theorem 5 on 1500 random $(Q,S,H)$; Cor. 5.1 on 435 separated instances; census of **all** cores $|Q|\le5$, all $S$, $H=K_{j+1}\cup$isolates, $n=5..14$ | spectra err $3\cdot10^{-14}$; min positive deficit $=f(n-2)$ for every $n$, every minimiser is a $P_4$-gadget over a threshold $H$ |

**Exhaustive census** (min positive deficit over *all* graphs and all $k$; threshold graphs have integer deficits so any value in $(0,1)$ is nonthreshold):

| $n$ | labeled graphs scanned (degree-sorted) | min positive $D_k$ | $=f(n-2)$ | classes attaining it | predicted $2^{n-5}$, per $k$ $\binom{n-5}{k-2}$ | next positive level |
|---|---|---|---|---|---|---|
| 5 | 84 | 0.0791904 | yes | 1 | 1 | 0.5188 |
| 6 | 936 | 0.0318812 | yes | 2 | $1,1$ | $f(3)=0.0791904$ |
| 7 | 16 758 | 0.0161297 | yes | 4 | $1,2,1$ | $f(4)=0.0318812$ |
| 8 | 602 544 | 0.00929522 | yes | 8 | $1,3,3,1$ | $f(5)=0.0161297$ |

Every attaining $(G,k)$ is (checked structurally) $G(H)$ with $H$ threshold and $k=c(H)+2$, and the set of $(\text{creation word},k)$ found equals the predicted set exactly. Brouwer's inequality itself holds for every graph with $5\le n\le8$ in this census ($\min_{G,k}D_k=0$ up to rounding, $\ge-1.1\cdot10^{-14}$), and all positive deficits are $\ge f(n-2)$. The annealing records cover $45/64$ ($n=11$) down to $226/2048$ ($n=16$) of the predicted classes; no record lies below $f(n-2)$ and every record at $f(n-2)$ lies in the predicted set.

## 7. Scope: proved, checked, not claimed

* **Proved here:** Theorems 1, 2, 3, 5, Corollaries 4, 5.1, 6, Lemmas I, J, Facts 0–1. They give, for every $n\ge5$ and every $2\le k\le n-3$, explicit nonthreshold graphs with $D_k=f(n-2)$, with exact spectra, and describe the largest class reachable by the mechanism: *all* $G(H)$ with $H$ threshold of clique number $k-1$.
* **Checked by exhaustive computation only:** that for $n\le8$ nothing else attains the minimum positive deficit and nothing is smaller. **Checked by search only:** $n=11..16$ (annealing records), and cores $|Q|\le5$.
* **Not claimed:** that no graph with $n\ge9$ has a positive deficit below $f(n-2)$, or that every extremal graph is a $G(H)$. A sharp lower bound $D_k\ge f(n-2)$ for nonthreshold graphs, with equality characterised, would complete the picture; the present class is the natural conjectural equality set: *$D_k(G)=f(n-2)$ with $G$ nonthreshold iff $G\cong G(H)$, $H$ threshold, $k=\omega(H)+1$.*
* The family agrees with the parent directory's `check_family.py` (same witness polynomial, $n\le25$); the checks here are independent of it.
