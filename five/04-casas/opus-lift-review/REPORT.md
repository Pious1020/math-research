# Review of proof.md §§4–6 and proof/verify.py (Opus, independent)

Scope: 11-adic leading forms, divided differences when residues collide, the second scaling, the singular-Jacobian lemma (including ramified solutions), and whether the code does what the text says. I skipped the scenario enumeration (§3) and the projective tests (§7). Compute used: 1 CPU, about 25 minutes.

## Findings

**I found no substantive error in §§4–6, and no gap in their logic.** I re-derived every step by hand. The three exceptional cases come out the same under a separate rebuild and different algorithms (details below).

Minor issues (no effect on correctness):

1. **The lower bound 1/4 is hard-coded.** `augmented_job` (`sl=Fraction(1,4)`) and `lift_two` (`s>=Fraction(1,4)`) use 1/4 directly. That value is only justified as 1/(m−1) with m=5. The text says all three cases have S=(3,4,5), and their tags confirm it, but nothing in the code checks this. Fix: in `main`, add `assert all(max(indices(w))==5 for w in high.values())`, or compute the bound as `Fraction(1,max(indices(w))-1)`.
2. **`integral_jacobian` drops terms the text does not mention.** It skips every term of t-exponent at least 2 (`if j>=2:continue`). This is harmless: those terms carry a factor 11², so they add 0 mod 11 to both DG(x) and G(x)/11. I checked this with the full exact G. Fix: add one sentence to §6, "terms with exponent ≥2 contribute 0 mod 11 to both blocks".
3. **The determinant does not depend on the chosen lift.** Moving x to x+11δ adds DG(x)δ to the last column, which leaves the determinant mod 11 unchanged. An alternate lift (−5, 11, 31, 6, −10) gives det 5 as well. An optional remark in §6 could say so.
4. **The lemma's statement is stricter than needed.** The kernel argument does not need exactly r+1 equations. Squareness only matters for the determinant test. Optional wording change.

## Checks by hand (proved)

- **Equation (1).** Dividing P^{(12−i)}(y_i)=0 by (12−i)!·C(12,i) gives the coefficients C(i,j).
- **The first scale, §4.** λ ≥ 1/(m−1), where λ is the minimum over all nonzero roots ≠1. The −12X¹¹ term is then the unique term of least valuation. All free labels are roots of positive valuation, so Z = z/t^a is integral at s = 1/(m−1). The forms (2) are the initial forms term by term. The unit-ideal and nilpotence certificates are valid in one direction only, as the text says.
- **Divided differences.** Each remainder equals F[z₂..z_k], which is an exact integer polynomial identity in characteristic 0. Its leading forms stay valid when residues collide, because no evaluation at residues is involved. A different construction gives the same equations (below).
- **The second scale, §5.** a_m being a unit is exactly the condition 11∤A_m. That condition is used and enforced by `tail_key`.
  - The coefficient valuations are: mρ−1>0 and (m−1)ρ−1>0 for i=0,1; (m−i)ρ>0 for 2≤i<m.
  - The binomial identities hold, and the recurrence for B_l is correct.
  - Monic division by the product over distinct later labels keeps integrality. Even a non-monic dividend is fine.
  - The equations are homogeneous of degrees d−2, d−3, …. A zero-dimensional homogeneous ideal has only the origin as a point, but some Y = u/u = 1.
  - In the code, `tail_job` has d=len(k)+2 and coefficients C(d,i)·B_i, and its divisions match the text.
- **Lemma (3), ramified case.** The unramified lift Z₀ gives v(G(Z₀,0)) ≥ 1, because the value group is ℤ. We have 0<η≤1/b<1. The quadratic Taylor terms have valuation at least 2η, since G has integer coefficients and Z₀ is integral. Dividing by a coordinate of valuation η gives a nonzero kernel vector. The argument does not care whether Z lives in a ramified extension.
- **The integral lift at s=1.** The vector is ((Z−x)/π, 11/π), and G(x)/11 is integral. The argument is the same, with no ramification needed.
- **Breakpoint logic.** On an open interval with no breakpoint, a single degree attains the minimum, so the initial forms do not change. The tests at 1/4, at 5/8 for (1/4,1), at 1, and at 2 for (1,∞) cover every s ≥ 1/4.
- **The code matches the text:**
  - Singular's `jacob(ideal)` has rows indexed by generators. I checked this directly.
  - In `augmented_job`, the row index is `bit_count(mask)`, and the sign (−1)^{#mask elements > j} is correct for expanding along the last row.
  - `nil_test` accepts only an explicit `reduce(...)==0`.
  - `first_job` tests only the later labels.

## Independent computation (exact over finite fields; correctness of Singular assumed)

Files: `indep.py` (log in `indep.log`, results in `indep.json`), `big.py` (log in `big.log`), `bigdet.py`.

- **The equations.** I built them with sympy.
  - P^{(12−i)}(y_i)=0 is checked symbolically from the derivative itself, for every i.
  - Each remainder is spot-checked against the explicit divided-difference formula at random integer points.
  - The result is exactly equal to `verify.equations(w)` for all three cases.
- **Breakpoints.** I computed them with my own lower-convex-hull code. For all three cases the breakpoints at or above 1/4 are {1/4, 1}.
- **211134567.**
  - At s=1/4, vdim is 8, both in dp and in lp with the variables reversed.
  - `minAssGTZ` gives a single prime of vdim 8. So J is radical: one Galois orbit of 8 points over F_{11⁸}, given by x7⁸−3x7⁴−3=0, x6=5x7⁵−2x7, x5=−5x7, x4=4x7⁵+3x7, x3=x2=−4x7⁵.
  - I evaluated [∂f₀/∂Z | f₁] at this point in my own arithmetic for F₁₁[a]/(a⁸−3a⁴−3). I checked that the point lies on V(f₀) and that it has degree exactly 8.
  - The determinant, by full 7! permutation expansion, is a⁷+3a³ ≠ 0. The conjugate points are Frobenius images, so the determinant is nonzero at all 8 points.
  - This confirms "J + det = unit ideal" by a method unrelated to the Laplace/reduce code.
- **211130456 and 211133456.**
  - The radical of the initial ideal is the maximal ideal at the origin at s = 1/4 and 5/8, and also at the extra point 3/7. Each has vdim 22. The ideal is the unit ideal at s = 2 and at the extra point 7/2. I used `radical()`, not repeated squaring.
  - At s=1, vdim is 1 and the point is (6,0,9,6,1).
  - From the exact, untruncated G_i(Z) = 11^{−L_i}f_i(11Z), the 6×6 matrix is identical to the one displayed in §6, with det ≡ 5 (mod 11).
  - The two cases give identical forms at s=1. The only difference between them, y₇, enters at weight at least L+2.

## Proved or numerical

- **Proved, on paper:** the logic of §§4–6 and Lemma (3).
- **Computed exactly, depending on Singular and sympy being correct:** every Gröbner basis, radical, vdim and point claim above, and the determinant values. Nothing here is floating-point or a heuristic search.
- **Not reviewed:** the counts and coverage in §3 and the projective tests in §7.
