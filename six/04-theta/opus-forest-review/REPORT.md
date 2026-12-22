# Adversarial review: `six/04-theta/proof.md`, forest and weighted-comparison version (α < 2/3)

Reviewer: Claude Opus 5.5. I worked alone on one CPU for about 30 minutes, with no subagents and no remote resources. I did not edit anything outside this folder.

**Version reviewed.** `proof.md` changed while I was reviewing it: a "Uniform strengthening" paragraph and `changes.md` appeared. I reviewed the final state, with md5 `4233e6fc0d725fcdcf2a3beb37eaea21`, and I also checked `changes.md`.

## Verdict

**PASS. I found no serious flaw in §§5–8, and none in `changes.md`.** I re-derived every exponent, and the transfer is sound. The claims hold at the standard of a careful paper proof, though they have not been formalized:

- For all cyclic orders and each fixed α < 2/3:
  - Pr(|R−1| > 2L^{−α}) = O(L^{−A});
  - ‖R−1‖_p = O(L^{−α});
  - 1 ≤ ER ≤ 1 + O(L^{−2α}).
- The bounds still hold after prescribing C log log n bits. Via `changes.md` they hold for L^C bits, and even uniformly over adversarial changes to L^C bits.
- The same conclusions hold for groups with |G[2]| ≤ n^{1−δ}, and for elementary abelian 2-groups.

The barrier 2/3 is intrinsic to truncating by total tree size (see "Sharpness" below). The mixed 2-torsion regime is genuinely outside this method, and it is not just a technical gap. That section also gives numerical evidence that it may behave differently.

## What I checked

### §5, the weighted exchangeable-pair estimate (7). Correct.

**Flip identity.** For homogeneous multilinear Y_i of degree d_i, E[Y_i'−Y_i | ε] = −2d_iY_i/b_0. Exchangeability then gives E[Y_i g] = (b_0/4d_i)E[ΔY_i Δg].

**Gaussian interpolation.**
- Integrating by parts gives the −½Σ∂_ii term.
- The first-order Taylor term is ½Σ E[(Γ_ij − δ_ij)∂_ijψ], with E[ΔY_iΔY_j | ε] = (4/b_0)Σ_b∂_bY_i∂_bY_j.
- EΓ_ij = EY_iY_j, by testing the identity with g = Y_j.
- ‖Γ_ij − δ_ij‖_2 ≤ √(B_D/n) + B_D e_n, using the third part of (4) and (5).

**Weighted moments, the new point.** E Z_T² ≤ d_T! 2^{d_T}/a_T = B_{d_T}, from the sign-support count in §4.
- With Bonami at 2r ≤ 4D+2, ‖Z_i‖_{2r} ≤ exp(C d_i log 2D), including the flipped, convex and Gaussian-interpolated versions.
- Hölder over at most 2D+1 factors, with Σd_i ≤ 2D, gives exp(C·2D log 2D) = B_D. Only one factor B_D enters, from c·Z.
- Without the weighting one gets B_D^{D}, which forces α < 1/3. This is exactly the improvement over the version I reviewed before.

**Profile derivatives.**
- |φ'| ≤ 1.
- |φ''| = 4τ/φ³ ≤ (4τ)^{−1/2}.
- |φ'''| = 12τ|x|/φ⁵ ≤ (3/4)τ^{−1}.

**Remainder.**
- ‖ΔY_i‖_6 ≤ 2·5^{D/2}(B_D/n)^{1/2}.
- Hölder with exponents (6,6,6,2), summed over at most n signs and q³ ≤ 64^D index triples, gives √t·τ^{−1}B_D n^{−1/2}.
- The 1/(2√t) prefactor cancels.
- Only one character is used throughout.

### §6, truncation as τ ↓ 0. Correct, and the exponents are sharp.

- **σ.** The defining equation for σ follows from E H² = 4 + Var φ(H). Both Jensen steps give 4 ≤ σ² ≤ 2π, and Σ_{j≥2}β_j² = σ² − 4.
- **(8).** Σ(j)_rβ_j² = σ^{2r}E|φ^{(r)}(σg)|². For r ≥ 2 the bound C_rτ^{3/2−r} holds: scaling gives τ^{1−r}, and changing variables against a bounded density gives the extra √τ. Here h'' = 4(y²+4)^{−3/2} ∈ L².
- **Branching law.** u_T² is the probability of the unordered family tree, using the multinomial count j!/∏m_T!. The process is subcritical with 1 − EX = E[4τ/(σ²g²+4τ)] ≍ √τ.
- **(9).** I re-derived the induction:
  - for b ≥ 2: (b − 3/2) + Σ(3j_i/2 − 1) + 1/2 = 3s/2 − 1;
  - for b = 1: 3s/2 − 1/2 with s ≤ r−1;
  - the constant term gives τ^{−1/2}.
- **Numerics, `progeny_check.py` → `progeny_check.log`.**
  - E(X)_b has slope 3/2 − b to within 3·10^{−4}, for b = 2…6.
  - E B^r has slope −(3r/2 − 1) to within 10^{−2}, for r = 1…6.
  - The ratios E B^r·τ^{3r/2−1} stay bounded as τ goes from 10^{−2} to 10^{−6}. They converge to about 1.00, 0.59, 1.91, 14.2, 197 and 4700.
  - So (9) is sharp in its exponent for every r tested.
- **(10).** E|H − H_D|² = σ²Pr(B_* > D) ≤ C_r τ(Dτ^{3/2})^{−r}. This is slightly stronger than what is stated.
- **Identity H = 2γ_• + J(φ(H) − Eφ(H)).** It follows from the multinomial Hermite expansion of h_j(Σu_Tγ_T). J is an isometry because distinct multi-indices give distinct trees.

### §7, transfer through one cutoff. Correct.

**(12).** φ(H) − P_D = Σ_{d_S>D}σu_SU_S, so by the isometry J its norm equals ‖H − H_D‖. Since |φ'| ≤ 1 and the triangle inequality holds, this gives 4E|H − H_D|².

**Bookkeeping for (13).**
- P_D only uses fields of size at most D−1.
- Monomial weights are at most d_S − 1.
- The power-coefficient sums are B_D.
- (P_D − φ(H_D))² expands into a polynomial of weight ≤ 2D, using φ² = H_D² + 4τ, plus P_D·φ(c·z) with ‖c‖ ≤ √(2π) < 3.
- (7) is applied at regular characters, and the absolute bound at the fraction η of exceptional ones.

**Contraction.**
- K maps the character vector at t to ε_t times it. It is real symmetric, and ‖K‖ ≤ 1 pointwise.
- The top Walsh degree of KU_S[n] is d_S, and that component is exactly Z_S. Repeated classes, including a root sum lying in a child's class, drop the degree by 2. A zero root sum is killed. Lower Hermite terms have fewer factors.
- The normalization a_S = ∏m_T! a_T^{m_T} is correct.
- Walsh orthogonality holds coordinatewise.
- (7) is applied to U_S², whose Gaussian mean is 1 and whose weight is at most 2D−2. Together with (11), this gives τ^{−1}B_D e_n.
- Constants in k are spatial deltas at 0, and K kills them.

**(15).** The correction is (2+λ)e_0, with |λ| ≤ 2|v_0| + 2√(τ/n) and ‖Z_•‖_av = ‖Ke_0‖ ≤ 1. Then E λ² ≤ B_D/n.

### §8 together with §§2–3. Correct.

**Choice of parameters.**
- τ = L^{−α}, D = L^x with 3α/2 < x < 1.
- Then B_D = n^{o(1)}, so τ^{−1}B_D e_n = n^{−c+o(1)}.
- (Dτ^{3/2})^{−r} = L^{−r(x−3α/2)}, which is O(L^{−A}) for fixed large r.

**§2.**
- I re-derived the B identity, the bound ζ² − 4ω = 2⟨v,r⟩ − ‖r‖², B ≤ (‖v‖ + ½‖f‖)‖r‖, and the zero-coordinate bound with arsinh.
- The stationarity argument and Θ(D)Θ(N) = n hold.

**§3.**
- ‖f‖ = O(L²) holds uniformly in τ, because ω ≤ 2.
- In the chaining, the tail is exp(−C_1²4^jL²/144) against net entropy C·4^jL². With O(L) levels and an increment C_1√c/L per level, c can be chosen last.

**Estimate on the good event.**
- E[B·1_event] = O(L²)·O(L^{−A}), so Markov gives B ≤ τ²/16.
- Off a set of probability at most L^{2α}n^{−1+o(1)}, |v_0| ≤ τ/2.
- Then ½log ω + ½|v_0| + √B ≤ τ.

**Remaining claims.**
- Prescribing bits costs a factor 2^k.
- The L^p bound comes from the split with ‖Fε‖_∞ (Hoeffding gives squared coefficient sum at most 2n) and R ≤ √n.
- The mean bound ER − 1 = ½E[(R−1)²/R] holds because R and 1/R have the same law.

### `changes.md`, uniform stability under L^C changes. Correct.

**§1, kernel estimate.**
- Each changed class moves at most two signs, so |W' − W| ≤ 4L^C b'/n ≤ 1/4.
- Altered kernels have |W'| ≥ 1 − b'/n > 3/4, which gives ‖f'‖ = O(L² + L^{C/2}) on the shared event.

**§2, Fourier sup norm.**
- The second moment of v̂_s is at most B_D/n: only root sum s survives, there are n^{ℓ−1} such assignments, and the multiplicity is d!2^d.
- Bonami at r = ⌈L⌉ costs (2L)^{D/2} = n^{o(1)}.
- Union bound: ‖v̂‖_∞ ≤ n^{−1/4} except with probability e^{−Ω(L²)}.

**§3, residuals.**
- K − K' = 2KP_S, and K is isometric on ran P_S because 0 ∉ S.
- Hence ‖r'‖ ≤ 3‖r‖ + 2‖P_Sv‖, with ‖P_Sv‖² = Σ_{s∈S}|v̂_s|² ≤ 2L^C n^{−1/2}.
- For moments, ‖Fε'‖_∞ ≤ ‖Fε‖_∞ + 4L^C.

The same v serves every alteration, so the bound is simultaneous. This supersedes the C log log n prescription in the theorem.

## Non-blocking findings (wording)

- **F1. §5, "(4) at size d_i".** (4) is stated with B_D for all trees of size at most D. The weighted estimate needs the first part of (4) with B_{d_T}, where d_T is the tree's own size, and an absolute C. This holds by the §4 count (E Z_T² ≤ d_T!2^{d_T}/a_T), and it is the crux of the α < 2/3 improvement. **I recommend stating it explicitly in (4).**
- **F2. (10).** The true bound carries an extra factor τ: C_r τ(Dτ^{3/2})^{−r}. The stated bound is harmless.
- **F3. (7) for pure polynomials ψ = Q.** No τ^{−1} is needed there. Harmless.
- **F4. Theorem statement.** It still says "C log log n" while `changes.md` gives L^C. Consider citing the stronger count in the theorem.

## Sharpness of 2/3 for this method

The exponent 2/3 is the limit of truncation by total size, not an artifact of loose bounds.

1. E B^r ≍ τ^{−(3r/2−1)} exactly (numerics above). The progeny is effectively critical, with 3/2-stable offspring: β_j² ~ j^{−5/2} up to j ~ 1/τ, cut off at total size about τ^{−3/2}. Below that size, Pr(B_* > D) ~ D^{−2/3}.
2. The truncation error must be o(τ⁴L^{−4}), because B ≤ (‖v‖ + ‖f‖)‖r‖ with ‖f‖ = O(L²). So D ≫ τ^{−3/2} is necessary.
3. B_D ≤ n^{c} forces D ≲ L/log L. Removing the log in B_D would not change the exponent.
4. Using a tail bound instead of fixed-r moments could at most give an endpoint rate of L^{−2/3}·polylog L. That would need care, because the offspring tail is only stretched-exponential, exp(−c√(τj)). I have not checked this.

## The mixed 2-torsion issue

The obstruction is structural, not technical. Let η = |G[2]|/n. It is excluded when η ≤ n^{−δ}, and in the elementary case η = 1.

**(a) Leaf variance.** This is an exact computation:

E Z_•(k)² = 1 − η − 1/n + 1[2k=0].

- For (Z/2)^a × Z/3, the variance is 2/3 at regular characters and 5/3 at real ones, instead of 1.
- So the unit-covariance Gaussian model is already wrong for the leaf.

**(b) The doubling map breaks (14).** Z_•² contains n^{−1}Σ_{s∉G[2]}conj k(2s), and K maps each such character term to ε_{2s} times it.

- When 2G is small, this degree-1 term sits on the few signs of the classes in 2G.
- Prediction: E‖Kh_2(Z_•) − Z_cherry‖²_av = η(1−η)/2 + O(1/n). For (Z/2)^a × Z/3 this is 1/9, not small.
- Exact enumeration over all sign patterns (`doubling_check.py` → `doubling_check.log`):

  | Group | n | Low part | Prediction | Note |
  |---|---|---|---|---|
  | (Z/2)²×Z/3 | 12 | 0.194 | 1/9 | excess ≈ 1/n |
  | (Z/2)³×Z/3 | 24 | 0.160 | 1/9 | excess ≈ 1.2/n |
  | (Z/2)⁴ | 16 | exactly 0 | 0 | elementary |
  | Z/25, Z/24 | 25, 24 | 0.096, 0.108 | — | ≈ 2/n plus the small η term |

- This is exactly the η-term in (5), and it explains both covered regimes: it vanishes when η → 0 and when η = 1.

**(c) LP exploration.** I ran `mixed_lp.py` with 12 samples per size, using exact HiGHS LPs on the Fourier side. In (Z/2)^a × Z/3, take t₀ = {(0,±1)}, the unique nonzero class of 2G. Flipping it shifts log R far more than flipping a generic class:

| n | mean shift, t₀ | mean shift, generic class |
|---|---|---|
| 96 | 0.276 | 0.024 |
| 384 | 0.250 | 0.013 |
| 1536 | 0.116 | 0.004 |

For comparison, the generic shift in cyclic Z/1536 is 0.004.

- If the t₀ influence did not tend to 0, then by the R ↔ 1/R symmetry log R would split into two modes at about ±c/2. R → 1 would then **fail** for these groups, and the uniform statement of `changes.md` would fail outright there.
- The data are too small to decide whether the influence tends to 0. It decreases, but not monotonically in any clean way.
- A proof for mixed groups would need a two-type Gaussian model (real versus complex characters), with the signs of the classes of 2G as explicit parameters.
- **I recommend keeping the current hypotheses, and stating that the mixed case is open.**
- I did not finish the larger elementary-group LP run (2^11): I stopped it to stay within the CPU budget.

## Not covered

- No proof assistant.
- I did not re-audit §§1–4 beyond spot checks and the (4) counts. For (5) I relied on the earlier `match_check` (all pairs of trees with at most 7 nodes).
- I did not rerun `exact_lp.py`.
- I did not audit attribution or priority.
- The mixed-group LP numerics are exploratory only.

## Files

- `progeny_check.py` and `.log`: (8) and (9) for r, b ≤ 6, with τ from 10^{−2} to 10^{−6}.
- `doubling_check.py` and `.log`: exact Walsh low part of Kh_2(Z_•) in cyclic, elementary and mixed groups.
- `mixed_lp.py` and `.log`: LP flip-influence experiment. The log is partial; the elementary 2^11 row is missing.
