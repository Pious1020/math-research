# Brouwer stability for non-threshold graphs: partial results (opus-stability)

Notation: L = Laplacian, s_k = sum of the top k eigenvalues, Δ_k = m + C(k+1,2) − s_k.
P is a top-k eigenprojector of L, with λ_k > 0, so P1 = 0. Set a_i = P_ii, w_i = Pe_i, z_i = (I−P)e_i.
The projector SOS inequality (PSI) under test is Δ_k ≥ Σ_{i<j} c_ij², where c_ij = min(a_i,a_j) − P_ij on nonedges and 1 − max(a_i,a_j) + P_ij on edges.

Files: `common.py`, `family.py`, `exhaustive.py`, `relax4.py`, `kyfan_check.py`; outputs in `*_out.txt`.

## 1. Extremal family: exact (rigorous)
G_N = K_N plus pendant p~a and pendant q~b, with a≠b in the core. n = N+2. G_N is non-threshold because p-a-b-q is an induced P4.

Spectrum. Use the equitable partition {p},{a},R,{b},{q}.
- Antisymmetric vectors (x_p=−x_q=s, x_a=−x_b=t) give the matrix [[1,−1],[−1,N+1]], so λ² − nλ + (n−2) = 0.
- Symmetric vectors orthogonal to 1 give the matrix [[1,−1],[1,N+1]], so λ² − nλ + n = 0.
- Vectors on R with zero sum give the eigenvalue N with multiplicity N−3. Then add the eigenvalue 0.

The top N−1 eigenvalues are the two large roots and N^(N−3). With k = N−1:

  Δ_{N−1}(G_N) = N − (√(N²+4) + √(N²−4))/2
              = 8 / [ (N² + √(N⁴−16)) · (N + ½√(N²+4) + ½√(N²−4)) ]   (exact; checked to 1e−48).

Consequences:
- δ_N > 2/N³, because the denominator is less than 2N²·2N.
- δ_N = 2/N³ + 10/N⁷ + O(N⁻¹¹).
- Numerically, 10 ≤ (δ_N − 2/N³)N⁷ ≤ 11.19 for 3 ≤ N < 3000.

The formula matches the certified search records for n = 11..16 (k = n−3, and other k through other graphs with the same deficit). By complementation the same deficit occurs at k = 2.

## 2. Exhaustive check, all labeled graphs n ≤ 7, all k = 1..n−1 (`exhaustive.py`)
- **PSI: 0 violations** among 12.58M (graph, k) pairs at n = 7, and also at n = 4, 5, 6. This includes 644k cases with eigenvalue ties, where the basis is whatever eigh returns.
- At k = n−1 with G connected, P = I − J/n, and the PSI is an identity: Δ = Σc² = number of nonedges.
- The minimum of Δ over non-threshold graphs equals the formula δ exactly:

  | n | min Δ, non-threshold |
  |---|---|
  | 4 | 0.585786 (= 2 − √2) |
  | 5 | 0.079190 |
  | 6 | 0.031881 |
  | 7 | 0.016130 |

- The minimum of Σc² over non-threshold graphs (cases without ties) is 0.028538, 0.008420, 0.003362 for n = 5, 6, 7. These are exactly the values of G_N. So the extremal family also minimizes the SOS side.

## 3. Negative result: the PSI alone cannot give order n⁻³
For G_N at k = N−1 (`family.py`), Σc²·N⁴/2 approaches 1: at N = 50, Σc² = 3.202e−7, while Δ = 1.600e−5. So Σc²/Δ ≈ 1/N. The dominant terms are:
- c_pq (the nonedge between the two pendants) ≈ 1/N²;
- c_ab (the edge between the two attachment points) ≈ 1/N².

The four c's on the alternating cycle p-a, q-b / p-b, q-a are only about 2/N³ each.

So the best stability bound any argument through the PSI can give is about 2/n⁴, not 2/n³. A sharp n⁻³ result needs Δ itself, for example through the eigen-equations, and not Σc².

The one-edge Ky Fan bounds also fail here (`kyfan_check.py`). The bounds are Δ(G) ≥ 1 − ‖P(e_i−e_j)‖² for an edge (using Brouwer for G−e) and Δ(G) ≥ ‖Px_f‖² − 1 for a nonedge f. On G_N both best values are negative, ≈ −1/N, so the bound is vacuous.

## 4. Rigorous lemma (reformulation)
Let g_ij = ‖P(e_i−e_j)‖² and h_ij = ‖(I−P)(e_i−e_j)‖² = 2 − g_ij. Then

  nonedge: c_ij = ½(g_ij − |a_i − a_j|),    edge: c_ij = ½(h_ij − |a_i − a_j|).

Also 0 ≤ a_i ≤ 1 − 1/n, because ⟨z_i, 1/√n⟩ = 1/√n gives ‖z_i‖² ≥ 1/n.

## 5. Theorem A (rigorous, conditional on the PSI): induced 2K2 or C4 gives Δ_k ≥ 1/((3+√2)⁴ n⁴) ≈ 0.00263/n⁴
Setting: take u~x and v~y as edges and u≁y, v≁x as nonedges. The pairs uv and xy are both nonedges (2K2) or both edges (C4). Let α = |a_u−a_v|, β = |a_x−a_y|, ε = max|c| over the 6 pairs, C₄ = c_ux+c_vy+c_uy+c_vx, and Σ₄ = |a_u−a_x|+|a_v−a_y|+|a_u−a_y|+|a_v−a_x|.

Proof.
1. Polarization gives ⟨w_u−w_v, w_x−w_y⟩ = ½(g_uy+g_vx−g_ux−g_vy). Substituting §4 gives this equals C₄ + ½Σ₄ − 2.
2. Let X = 2 − ½Σ₄ − C₄. Since ⟨e_u−e_v, e_x−e_y⟩ = 0, X = −⟨w_u−w_v, w_x−w_y⟩ = ⟨z_u−z_v, z_x−z_y⟩.
3. Cauchy–Schwarz gives X ≤ √(g_uv g_xy) and X ≤ √(h_uv h_xy).
4. 2K2 case: g_uv = 2c_uv+α and g_xy = 2c_xy+β. C4 case: the same holds with h in place of g.
5. So X ≤ √((α+2ε)(β+2ε)) ≤ (√α+√(2ε))(√β+√(2ε)) ≤ √(αβ) + 2√(2ε) + 2ε.
6. √(αβ) ≤ (α+β)/2. Also ½Σ₄ + ½(α+β) is half the sum of all 6 pairwise distances of 4 points in [0, 1−1/n]. For sorted points this sum is 3(t₄−t₁) + (t₃−t₂) ≤ 4(1−1/n). Hence ½Σ₄ + √(αβ) ≤ 2 − 2/n.
7. Combining: 2/n ≤ C₄ + 2√(2ε) + 2ε ≤ 6ε + 2√(2ε).
8. So ε ≥ 1/((3+√2)² n²), or ε ≥ 1. Then Σc² ≥ ε², and the PSI gives the bound. ∎

The proof uses only "P is a centered projection". It works for any k with λ_k > 0 and any valid choice of P when there is a tie.

How sharp: the local relaxation (`relax4.py`, BFGS with 300 restarts; heuristic, not a certificate) minimizes the sum of the 6 c² over 0 ⪯ Q ⪯ I₄ − J₄/n. The minimum is ≈ 0.19, 0.15, 0.137, 0.130 for n = 10, 20, 40, 80, the same for 2K2 and C4. So the truth here is probably a constant (≈ 1/8?), not n⁻⁴. Graphs with an induced 2K2 or C4 are far from the extremum.

## 6. The open case: P4 only (2K2- and C4-free, i.e. pseudo-split, non-threshold)
The same local relaxation for an induced P4 goes to 0: 4.7e−4, 5.9e−6, 3e−18, 2e−18 at n = 10, 20, 40, 80. So no argument that uses only a 4-vertex principal submatrix can work here.

The extremal G_N is split and lies in this class. What is still needed is global information:
- the eigen-equation LP = PL (for example rows p, q: (d_p − λ)-type relations that force a_p ≈ a_q ≈ 1/N² and P_pq ≈ 0);
- or the optimality of P (λ_k ≥ λ_{k+1}).

These should force c_pq ≈ c_ab ≳ 1/N². That gives order 1/n⁴ through the PSI. Getting n⁻³ needs a direct argument on Δ.

Suggested next steps:
1. Prove Σc² ≥ c/n⁴ for pseudo-split graphs, using the split structure (clique K, independent set S) and the rows of LP = PΛP restricted to S.
2. For the sharp n⁻³ bound, compare G with the threshold graph T = G − e, where e = qb. Use Δ(G) = Δ(T) + 1 − [s_k(G) − s_k(T)], and bound s_k(G) − s_k(T) ≤ 1 − 2/N³ by second-order perturbation. The first-order term ‖P_T x_e‖² is close to 1, and the gain is a second-order 1/N³ term.
