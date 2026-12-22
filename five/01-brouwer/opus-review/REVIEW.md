# Opus review: Riccati argument for the sharp split-graph Brouwer gap (Phase 2)

**Verdict: CONFIRMED, with fixable gaps.** The argument is correct. Nine points are missing or
loosely worded (I1–I9 below). None of them breaks the proof, and all are closed here. The
result is stronger than claimed. For any split partition with clique size r ≥ 2:
max_k gap_k = −tr(C X_min) holds **with equality**. The sharp bound holds for **every n ≥ 4**,
via an explicit family (§4).

Files: `verify.py` + `verify_output.txt` (numeric audit), `exact.py` + `exact_output.txt`
(sympy), `edge_t1.py` + `edge_t1_output.txt` (t = 1 edge case).

## 0. Statement being proved

G is a split graph with partition (K, S), where |K| = r, |S| = s and n = r + s. B is the r×s
K–S incidence matrix and C = J − B. a = B·1 (row sums) and b = 1ᵀC (column sums of C).
A = diag a, D = diag b, m = r(r−1)/2 + tr A, gap_k = S_k − m − k(k+1)/2, and
δ(d) = d − (√(d²+4) + √(d²−4))/2.

**Theorem.** (i) Σ_i (μ_i − r)_+ = tr A − tr(C X₁), where X₁ is the minimal nonnegative
solution of DX + XA = Bᵀ + XCX.
(ii) For every k, gap_k ≤ −tr(CX₁) − (r−k)(r−k−1)/2. If r ≥ 2, then
max(gap_{r−1}, gap_r) = −tr(CX₁) exactly.
(iii) B has a crossing ⇔ G is not threshold. In that case tr(CX₁) ≥ δ(n−2).
(iv) Equality holds for every n ≥ 4.
Consequence: every non-threshold split graph satisfies S_k ≤ m + k(k+1)/2 − δ(n−2) for all k,
and this is sharp. δ(d) = 2/d³ + 10/d⁷ + O(d⁻⁸).

## 1. Step-by-step audit of the proposal

| Step | Status | Note |
|---|---|---|
| L − rI = M on 1^⊥, 1ᵀM = 0 | ✔ | (L−rI)_KK = A − J. On 1^⊥, −Jx = J_{rs}y, so the first block is Ax + Cy. Therefore spec M = {μ_i − r}_{i<n} ∪ {0}. The extra 0 comes from the quotient by 1^⊥ and adds nothing to the positive part. |
| Recursion = Riccati DX + XA = t(Bᵀ + XCX) | ✔ | Invariance of {(x, −Xx)} under M_t ⇔ this equation. |
| "0/0 treated as zero" | vacuous (I4) | a_i + b_j ≥ 1 always: if B_ij = 0 then C_ij = 1, so b_j ≥ 1; otherwise a_i ≥ 1. No convention is needed, and none should be used: at a 0/0 entry the fixed point would not solve the Riccati equation. |
| Nonnegative, increasing | ✔ | F_t is monotone on X ≥ 0 because C ≥ 0. |
| Column sums ≤ t | ✔ | Summing over j gives (1ᵀC X′)_i + a_i σ′_i = t a_i + t(σᵀ C X)_i. Use X′ ≥ X: a_i σ′_i ≤ t a_i + ((tσ − 1)ᵀ C X)_i ≤ t a_i, since tσ − 1 ≤ t² − 1 ≤ 0. This also holds at **t = 1**. |
| a_i = 0 ⇒ column i stays 0 | ✔ | If X_{·i} = 0, then (XCX)_{·i} = 0 and B_{i·} = 0. Needed because the sum bound is empty when a_i = 0. |
| Swap A↔D, B↔C^T | ✔ | −P M_t P⁻¹ = [[D, tBᵀ], [−tC, −A]] has the same form for B′ = Cᵀ (C′ = Bᵀ, A′ = D, D′ = A). This gives Y (r×s) ≥ 0 with column sums ≤ t and invariant graph {(−Yy, y)}. |
| Graphs independent | ✔ **only for t < 1** (I3) | ‖YX‖₁ ≤ t² < 1. At t = 1 it can **fail**: for P4, I − Y₁X₁ is singular (`edge_t1_output.txt`: min\|eig\| ≈ 1e−8 → 0). |
| tXC − D: Metzler, column sums ≤ 0 | ✔ | Column k sums to t Σ_i σ_i C_ik − b_k ≤ (t² − 1) b_k. Column Gershgorin gives Re ≤ 0. Zero eigenvalues are possible (b_k = 0, critical case) and harmless. |
| A − tYBᵀ has Re ≥ 0 | ✔ | Same argument applied to tYBᵀ − A. |
| "Union is full spectrum" | ✔ (I3) | For t < 1, G₁ ⊕ G₂ = ℝⁿ. So M_t\|G₁ ≅ M_t mod G₂, hence spec(A − tCX_t) = spec(A − tY_tBᵀ) ⊂ {Re ≥ 0}, and spec M_t = that ⊔ spec(tX_tC − D). |
| Limit t → 1 | ✔ with care (I3, I5) | X_t increases in t (F_t is increasing in t) and column sums are ≤ 1, so X_t ↑ X₁ and X₁ solves the t = 1 equation. X₁ is the minimal solution: X_t ≤ any nonnegative t = 1 solution. Take the limit in the **characteristic polynomials**, not in the subspaces: det(λ − A + CX₁) = det(λ − A + Y₁Bᵀ), so its roots are real and ≥ 0. Block triangularization at t = 1 holds for any solution, and spec(X₁C − D) ≤ 0. |
| tr M₊ = tr A − tr CX₁ | ✔ | |
| Crossing block, denominators ≤ n − 2 | ✔ | In rows i₁, i₂ each row has a 0 in {j₁, j₂}, so a ≤ s − 1. In columns j₁, j₂ each column has a 1 in {i₁, i₂}, so b ≤ r − 1. C on the block is I and Bᵀ on the block is the swap P. Hence (XCX)_block ≥ Z². |
| "X ≥ iterates of Z′ = (P + Z²)/d" | ✘ as written (I1) | X_t only dominates the iterates of Z′ = **t**(P + Z²)/d. Without t the claim is false for t < 1: for P4 the block equals Z*_t < Z*₁. Fix: keep the t, or run the comparison directly at t = 1, which is allowed by the iteration lemma at t = 1. |
| tr Z* → δ(d) | ✔ | Z = αI + βP. On P = ±1: u = (d − √(d² − 4t²))/(2t) and v = (d − √(d² + 4t²))/(2t). The iterates converge (v-map is a contraction for d ≥ 2) and stay entrywise ≥ 0. tr Z*₁ = u + v = δ(d). tr(CX) ≥ X_{j₁i₁} + X_{j₂i₂} = tr Z. d ≥ 2 holds automatically (I8). |
| "hence sharp split gap bound" | gaps (I2, I6, I7) | See below. |

## 2. Gaps to write out

- **I2 (all k).** S_k − kr = Σ_{i≤k}(μ_i − r) ≤ Σ(μ_i − r)₊. Also kr − r(r−1)/2 − k(k+1)/2 = −(r−k)(r−k−1)/2 ≤ 0 for integers r, k. Together these give gap_k ≤ −tr(CX₁) − (r−k)(r−k−1)/2.
- **Exactness (strengthening).** Let W = {x supported on K, Σx = 0}, so dim W = r − 1. Then xᵀLx = r‖x‖² + Σ a_i x_i², and Courant–Fischer gives μ_{r−1} ≥ r. The two blocks split spec M into r values ≥ 0 and s values ≤ 0, so the r-value block is exactly the top r of spec M. Its sum is Σ_{i<r}(μ_i − r) + (μ_r − r)₊. Hence gap_{r−1} = −tr CX₁ − (μ_r − r)₊ and gap_r = −tr CX₁ − (r − μ_r)₊, so max = −tr CX₁. Numerically: `slack_err` ≤ 1.8e−8 for every split matrix with n ≤ 7, and for random n ≤ 16.
- **I6 (any partition).** An induced P4 in a split graph has its middle edge in K and its ends in S. So "non-threshold" ⇔ "B has a crossing" for **every** split partition. Checked exhaustively for n ≤ 6 (`p4mismatch` = 0).
- **Converse (bonus).** If B is Ferrers (no crossing), then supp X₁ ⊂ supp Bᵀ by induction: X_jk C_kl X_li > 0 forces B_kj = 1, B_kl = 0 and B_il = 1. Nested rows then force row k ⊆ row i, so B_ij = 1. Therefore tr CX₁ = 0, and for r ≥ 2 some k has gap_k = 0. Numerically: `thr_tcx` = 0 exactly. So for split graphs with an edge, Brouwer equality ⇔ threshold.
- **I5.** The limit must be identified as the minimal solution. Without that, "with limiting X" is ambiguous, because the t = 1 equation can have several nonnegative solutions.
- **I9.** Re ≤ 0 is not strict. Zero eigenvalues occur in both blocks (when a_i = 0, b_j = 0, or in the critical case). Traces are unaffected.

## 3. Edge cases (all checked)

r = 0 or s = 0: trivial, M = 0 or a complete-graph shift. r = 1 or s = 1: no crossing, and the
identity still holds. For r = 1, the exact max formula involves k = 0, which lies outside
Brouwer's range. a_i = 0 (K-vertex with no S-neighbour): column i of X is 0. b_j = 0
(S-vertex adjacent to all of K, partition not maximal): column j of C is 0, giving a zero
eigenvalue in the second block; Y's column j is 0. Isolated S-vertices: fine. Complex
eigenvalues for t < 1: handled by the real-part split. At t = 1 everything is real. d = 2
(n = 4): √(d² − 4) = 0, and P4 attains equality. Subspace collision at t = 1: P4 (I3).

## 4. Sharpness for every n ≥ 4 (I7)

Take G_n = K₂ = {i₁, i₂}, plus n − 4 common neighbours, plus one pendant at i₁ and one pendant
at i₂. That is, B = [[1…1, 1, 0], [1…1, 0, 1]]. G₄ = P4 and G₅ = the bull. The antisymmetric
and symmetric sectors give the characteristic polynomial
x (x−2)^{n−5} (x² − nx + n − 2)(x² − nx + n), verified exactly in sympy for n = 4…20. With
m = 2n − 5, this gives gap₂ = −δ(n−2) exactly. Also, supp C equals the crossing, so the block
recursion closes and tr CX₁ = tr Z* = δ(n−2). This matches the Phase-1 n = 11 witness:
tr CX = 0.002745577657495315 versus δ(9) = 0.0027455776574953148 (50-digit value). It is
consistent with `sonnet-family` (min deficit over all graphs equals f(n−2) for n ≤ 8).

## 5. Numeric audit summary (`verify_output.txt`)

Exhaustive: every labelled r×s 0/1 matrix with n ≤ 7 (11 658 matrices). Random: 250 per n for
n = 8…16. The quantities checked, with worst observed values:
identity error ≤ 1.8e−8, which is critical-case Newton accuracy of about √eps; 1e−14 in
non-critical cases. k-bound violation ≤ 1.4e−8. Lower-bound slack ≥ −7.7e−16 (328 equality
cases at n = 7). Deep checks run the literal proposal iteration at t ∈ {0.5, 0.9, 0.99}:
monotone, column sums ≤ t, zero columns stay zero, 0 failures. ‖YX‖₁ ≤ 0.82 < 1. Sign split
exact. spec(A − tCX) = spec(A − tYBᵀ), and the union equals spec M_t. The block is ≥ Z*_t
(violation ≤ 2.9e−16). Newton is only my solver and is not part of the proof; its rare tiny
non-monotone steps occur in critical cases.

**Context:** the existence, minimality and spectral splitting are Guo's theory of nonsymmetric
algebraic Riccati equations for the singular M-matrix [[D, −Bᵀ], [−C, A]] (column sums 0).
Reference: C.-H. Guo, SIAM J. Matrix Anal. Appl. 23 (2001). The proposal re-derives this
correctly in elementary form. Brouwer's conjecture for split graphs is already known (usually
cited as Mayank 2010; check the citation before relying on it). What is new here is the exact slack formula and the sharp δ(n−2).
