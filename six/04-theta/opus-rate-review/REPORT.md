# Adversarial review: `six/04-theta/proof.md` (varying-rate version)

Reviewer: Claude Opus 5.5, working alone with no subagents, on one CPU in about 25 minutes. I did not edit `proof.md`.
The baseline is Jin, `/tmp/five-more-papers/aix-theta.txt`, §3, which gives the fixed-τ cyclic limit.

## Verdict

**PASS. No substantive gap was found.** The theorem holds as stated, at the standard of a careful paper proof. It has not been formalized. The verdict covers:

- every cyclic order n → ∞, and also finite abelian G with |G[2]| ≤ n^{1−δ}, and elementary abelian 2-groups;
- each fixed 0 < α < 1/3:
  - Pr(|R−1| > 2L^{−α}) = O(L^{−A});
  - ‖R−1‖_p = O(L^{−α});
  - 1 ≤ ER ≤ 1 + O(L^{−2α});
- prescriptions of at most C log log n bits, including either value of the antipode, with conditional mean 1 + O(L^{−α}).

I tried to break the four focus points: the varying τ, the prescriptions, the group extension and the single-character contraction. I also tried the rank counting, the Walsh transfer, the constants and the log exponents. Each one held up. The only findings are wording or overestimates (N1–N4). None of them changes a statement.

## What was checked, and how

### 1. Varying smoothing τ = L^{−α}. Correct.

- **(8)** The Hermite derivative identity holds, and Σ_{j≥r}(j)_r β_j² ≤ C_r τ^{1−r} is a valid upper bound.
  - The true order is τ^{3/2−r} for r ≥ 2 (numerics below). The proof only needs an upper bound.
- **1 − EX = E[4τ/(σ²g²+4τ)] ≥ c√τ.** Checked by hand. The numerical slope is +0.499.
- **σ² ∈ [4, 2π]** (both Jensen steps) and **Σ_{j≥2}β_j² = σ² − 4.** Checked.
- **(9) E B_*^r ≤ C_r τ^{−(2r−3/2)}.** I re-derived the induction.
  - A term with b distinct children and powers summing to s costs τ^{1−b} · Π τ^{−(2j_i−3/2)} / √τ. That is τ^{−(2s−1/2−b/2)}.
  - The exponent is at most 2r − 3/2, both for b ≥ 2 and for b = 1 with s ≤ r−1.
  - Numerically the exponents are 0.5, 2.0 and 3.5 for r = 1, 2, 3, against the claimed bounds 0.5, 2.5 and 4.5. E B^r · τ^{2r−3/2} stays bounded.
- **(10)** P(B_* > D) ≤ EB^r/D^r ≤ C_r τ^{3/2}(Dτ²)^{−r}. Correct.
- **(12)** The Hermite tail above M is at most C_r τ (Mτ)^{−r}. Correct.
- **(3)** ‖f‖₂ = O(L²) holds uniformly in τ, because ω ≤ 2. Jin only has O_τ, so this uniformity is new and needed here.
- **§8 algebra.** x > 2α, y > α and x+y < 1 can hold together exactly when α < 1/3.
  - e_n ≤ n^{−c}, τ^{−2} = L^{2α} and E_{D,M} = n^{o(1)}.
  - E‖r‖² = O(L^{−A}), so E[B·1_event] = O(L^{2−A}) by Markov.
  - B ≤ τ²/16 and |v₀| ≤ τ/2 give |log R| ≤ τ/2 + τ/4 + τ/4.
  - The L^p split with A, b > p(1/2+α) works.
  - R and 1/R have the same law, so ER − 1 = ½E[(R−1)²/R]. With ‖R−1‖₄² = O(L^{−2α}) this gives the expectation bound.

### 2. Log exponent of the envelope. Correct, and essential.

E_{D,M} = exp(C(D+1)(M+1)log(2+D+M)). I traced every factor:

- The moment factor (1 + 2‖V‖_{2r} + ‖V^g‖_{2r})^r, with r = 2M+3 and ‖V‖_{2r} ≤ (4M+5)^{D/2} · C2^D · B_D^{1/2}. Its log is O((M+1)(D+1)log(2+D+M)).
- 5^{3D/2}, A₁² ≤ C·4^D and B_D².
- e^{CM log M} for the power-coefficient sums of P and of U², and e^{2M} for polarization.
- (1+4^D+M)^M in (14).
- B_{1+DM} = exp(C(1+DM)log(2+2DM)) ≤ E_{D,M}.

No step squares a DM-sized exponent. Jin's cruder exp(C[(D+1)(M+1)]²) would force x+y < 1/2, which means α < 1/6. The sharper envelope is what reaches 1/3, and it is justified.

### 3. Prescribed bits. Correct.

- Conditioning on k ≤ C log L fair bits multiplies the probability of any event by at most 2^k = L^{C log 2}. This is absorbed by taking A larger.
- The antipode is a single bit.
- The Hoeffding/union bound for R ≤ n^{−1/2} + C_b√L is restated conditionally, with a larger b.
- The conditional mean is correctly given as O(L^{−α}), not O(L^{−2α}), because the R ↔ 1/R symmetry is lost under conditioning. The proof says this.

### 4. Finite abelian extension. Correct.

- **§2 setup.** The character-table conventions are right: F*F = nI, PSD ⇔ y ≥ 0, Θ = n·max y₀, and P_D y = 0 ⇔ x|_D = 0.
  - The barrier minimizer argument, (1) and (2) hold. I checked the identities for B, ζ² − 4ω and Kf = (I−Π)(p+q).
  - Θ(D)Θ(N) = n holds.
- **§3 net/chaining.**
  - The sign-coefficient sum is at most 8d²/n.
  - The Maurey net uses m = ⌈CbL/h²⌉ samples.
  - At level j the tail is exp(−cC₁²4^jL²) against a net count of exp(C4^jL²). C₁ does not depend on c, so c can be taken small last.
  - The final error is at most 1/16.
- **§4 ranks.**
  - The unimodular triangular row transform gives n^ρ images with uniform fibres in any abelian group.
  - (6) holds via circuit connectivity.
  - The variance exponent is ℓ_T − ρ(A) − ρ(A^c) ≤ −1.
- **(5), the key new step.** Take a rank-preserving π, which is a matroid isomorphism, so it maps circuits to circuits.
  - Subtract λ_v times the source circuit relation from a transported parent relation. What remains is Σ_U(λ_u+λ_v)r_u, with coefficients in {0, 2λ_v}.
  - So the relation is either an identity, or it says 2·(a uniform sum) = 0, which happens on a fraction exactly |G[2]|/n.
  - Only 2-torsion ever enters. Jin's gcd ≤ D+1 bound is not needed, so groups such as (Z/3)^k are covered.
- **Root/leaf/isomorphism step.** This step is correct.
  - A moved root gives independent uniform sums, so the term averages to 0.
  - A fixed root forces the leaves to be fixed: {root} ∪ leaves is the unique largest root circuit, since no node has exactly one child.
  - Fixed leaves force the laminar leaf sets to match, so π is an isomorphism.
  - The match count is 2a_T · ½ in the first regime and a_T · 1 in the elementary regime.
- **Regular characters.** The excluded fraction is |Ĝ[2]|/n = η.

### 5. Single-character contraction and Walsh transfer. Correct.

- The top Walsh component of KU is exactly Z_{T*}. K multiplies the mode at s by ε_s, giving 0 at s = 0. Repeated classes drop the degree by at least 2, and lower Hermite terms have fewer factors.
- a_{T*} = Π m_T! · a_T^{m_T}, and no factor of 2 appears at self-inverse labels.
- Hence E‖KU−Z_{T*}‖² = E‖KU‖² − E‖Z_{T*}‖² ≤ E‖U‖² − E‖Z_{T*}‖², because ‖K‖ ≤ 1 pointwise in the signs.
- After this, only single-character comparisons (7) and (11) are needed. The two-frequency covariance in Jin's (21) is genuinely avoided.
- (7) is a standard exchangeable-pair argument, and the details check out:
  - the flip identity with factor b₀/(4d_i);
  - Γ, with EΓ = EV²;
  - Hölder with exponents (6,6,6,2), with ‖·‖₆ ≤ 5^{D/2}‖·‖₂;
  - polarization with constant j^j/j!.
- (14) and the residual decomposition (15) hold, including the (2+λ)e₀ correction with |λ| ≤ 2|v₀| + 2√(τ/n).

## Independent tests (in this folder)

| Script | Checks | Result |
|---|---|---|
| `match_check.py 7` | All pairs of allowed trees with at most 7 nodes and equal leaf counts. All 45,607 role bijections; all signs for the 5,399 matroid isomorphisms (677,938 signed cases). Exact solution fractions over Z/m for m = 2,3,4,5,6,8,9. Claims: non-matroid bijections give fraction ≤ 1/m; the {0, 2λ_v} dichotomy; surviving with root fixed ⇒ isomorphism with a global sign; surviving with root moved ⇒ independent root sums; matroid-iso but not surviving ⇒ fraction ≤ gcd(2,m)/m. | **All hold** (`match_check_d7.log`). Both bounds are attained, so the η term in (5) is sharp and the hypothesis on |G[2]| is really needed. Mixed groups such as (Z/2)^k × Z/3 are rightly excluded. |
| `walsh_check.py` | Exact Walsh decomposition over all sign patterns on Z/11, Z/12, Z/13, Z/4×Z/4, Z/2×Z/6, (Z/2)^4 and Z/3×Z/3. Z_• = √n·Ke₀; top component of K·h₂(Z_•), K·h₄(Z_•) and K·h₁(Z_•)h₁(Z_cherry); nothing above the top degree; the identity and inequality in (13). | **Exact to 1e−14** (`walsh_check.log`), including antipodal and other self-inverse labels. |
| `rate_check.py` | σ(τ), 1−EX, E(X)_b and E B^r for r ≤ 3 at τ = 10^{−1} … 10^{−6} | Every claimed τ-bound holds with room to spare (`rate_check.log`). |
| `../exact_lp.py` (replay only) | The §1 stored certificates | `PASS 1338 checked LP intervals` in 0.3 s. I only skimmed the code: integer cosine table, 4Σ|v| slack, diagonal lift. |

## Non-blocking findings (suggested wording fixes)

- **N1. (12).** The bound C_ψ ≤ Cτ^{−2}e^{CM log 2M} is attributed to "(8)". It actually follows from the explicit derivatives |φ''| ≲ τ^{−1/2} and |φ'''| ≲ τ^{−1}, which give τ^{−1}. The τ^{−2} is a harmless overestimate.
- **N2. §2.** "real even mean-zero v": the zero-mean condition is never used in (2). Harmless.
- **N3. (9).** "coefficients bounded by C_r E(X)_b": strictly, these are E(X)_b/b! times multinomials of size at most r!. This is the same bound.
- **N4. (5).** In "If some subset has higher rank…", the count is for fixed (π, θ). Say so explicitly. The sum over at most D!·2^D patterns is already inside B_D.

## Optional sharpening (not needed and not claimed; numerics only)

The profile ψ₀(y) = √(y²+4) satisfies |ψ₀^{(r)}(y)| ≲ (1+|y|)^{1−r}. This gives:

- E(X)_b ≲ τ^{3/2−b} for b ≥ 2, where the proof uses τ^{1−b};
- E B^r ≲ τ^{1−3r/2}, which matches the numerics;
- so truncation only needs D ≫ τ^{−3/2}, i.e. x > 3α/2. Together with y > α this would extend the argument to α < 2/5.

I have not written this out rigorously. It does not affect the verdict.

## Not covered

- No proof assistant.
- I did not audit the attribution or priority statements.
- I did not run the LP generator (`--generate`), and I skimmed the checker rather than auditing it.
- Constants are checked at the level of their exponents, not tracked numerically.
