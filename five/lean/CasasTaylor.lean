import Mathlib

/-!
# Casas–Alvero conjecture in degree 12: statement and Taylor-expansion subcases

**Conjecture (Casas-Alvero).** Let `f ∈ ℂ[x]` have degree `n`. If for every `1 ≤ k ≤ n - 1`
the polynomials `f` and `f^{(k)}` have a common root `z_k` (a root that may depend on `k`), then
`f = c (x - a)^n`.

`CasasAlvero12` states this for `n = 12`, with an independent root `z_k` for each derivative
order `k`. The conjecture itself is only stated here, not proved.

All derivatives are Mathlib's iterates `Polynomial.derivative^[k]`, and polynomials are
`Polynomial ℂ`. Proved here, in arbitrary degree `n` with a degree 12 corollary of each:

* `eq_C_mul_pow_of_sharedRoot` (**unconditional subcase**): if *one* root `z` of `f` is a root
  of every derivative `f', …, f^{(n-1)}`, then `f = c (x - z)^n`. A shared root is a special case
  of independent roots (`independentRoots_of_sharedRoot`), so this is a genuine subcase of the
  conjecture; it is sharp, because pure powers do have a shared root
  (`sharedRoot_iff_pure_power`).
* `casasAlvero_of_two_distinct_roots` (**stronger result**): the full independent-roots
  hypothesis forces `f = c (x - a)^n` as soon as `f` has at most two distinct roots. For
  `f = c (x - a)^p (x - b)^q` with `a ≠ b`, `q ≤ p` and `q ≥ 1`, already the single derivative
  of order `p = max p q` has no root in common with `f`.

Helper proofs doing the work:

* `eval_iterate_derivative_eq_factorial_mul_coeff_taylor` (helper 1): `(derivative^[k] f)(a)` is
  `k!` times the `k`-th coefficient of the Taylor shift `taylor a f`.
* `eq_C_mul_X_pow_of_coeff_eq_zero` (helper 2): a polynomial of degree `n` with vanishing
  coefficients below `n` is its leading monomial.
* `eval_iterate_derivative_two_roots_ne_zero` (helper 3): the non-vanishing of `f^{(p)}` at both
  roots of `c (x - a)^p (x - b)^q`, `q ≤ p`, via explicit Taylor coefficients at `a` and `b`.
* `exists_two_roots_factor`: factorization of a polynomial with two distinct roots.
-/

open Polynomial

namespace CasasTaylor

/-! ## Statements -/

/-- Independent-roots hypothesis of the Casas–Alvero conjecture in degree `n`: for each
`1 ≤ k ≤ n - 1` there is a root `z` of `f` that is also a root of the `k`-th derivative of `f`,
with `z` allowed to depend on `k`. -/
def IndependentRoots (n : ℕ) (f : ℂ[X]) : Prop :=
  ∀ k ∈ Finset.Icc 1 (n - 1), ∃ z : ℂ, f.IsRoot z ∧ (derivative^[k] f).IsRoot z

/-- Shared-root hypothesis in degree `n`: a single root `z` of `f` is a root of every
derivative `f^{(k)}` with `1 ≤ k ≤ n - 1`. -/
def SharedRoot (n : ℕ) (f : ℂ[X]) : Prop :=
  ∃ z : ℂ, f.IsRoot z ∧ ∀ k ∈ Finset.Icc 1 (n - 1), (derivative^[k] f).IsRoot z

/-- The Casas–Alvero conjecture in degree `n` over `ℂ`. -/
def CasasAlvero (n : ℕ) : Prop :=
  ∀ f : ℂ[X], f.natDegree = n → IndependentRoots n f → ∃ a c : ℂ, f = C c * (X - C a) ^ n

/-- The Casas–Alvero conjecture in degree 12 over `ℂ`, with an independent root `z` for each
derivative order `k ∈ {1, …, 11}`. -/
def CasasAlvero12 : Prop :=
  ∀ f : ℂ[X], f.natDegree = 12 →
    (∀ k ∈ Finset.Icc 1 11, ∃ z : ℂ, f.IsRoot z ∧ (derivative^[k] f).IsRoot z) →
    ∃ a c : ℂ, f = C c * (X - C a) ^ 12

/-- `CasasAlvero12` is the general statement in degree `12`. -/
theorem casasAlvero12_iff : CasasAlvero12 ↔ CasasAlvero 12 := Iff.rfl

/-- A shared root is a special case of independent roots. -/
theorem independentRoots_of_sharedRoot {n : ℕ} {f : ℂ[X]} (h : SharedRoot n f) :
    IndependentRoots n f := fun k hk => by
  obtain ⟨z, hz, hd⟩ := h
  exact ⟨z, hz, hd k hk⟩

/-! ## Helpers -/

/-- **Helper 1.** The `k`-th iterated derivative of `f` at `a` is `k!` times the `k`-th
coefficient of the Taylor shift `taylor a f`. -/
theorem eval_iterate_derivative_eq_factorial_mul_coeff_taylor {R : Type*} [CommRing R]
    (f : R[X]) (a : R) (k : ℕ) :
    (derivative^[k] f).eval a = (k.factorial : R) * (taylor a f).coeff k := by
  rw [taylor_coeff, ← factorial_smul_hasseDeriv, LinearMap.smul_apply, eval_smul, nsmul_eq_mul]

/-- **Helper 2.** A polynomial of degree `n` whose coefficients below `n` all vanish is its
leading monomial. -/
theorem eq_C_mul_X_pow_of_coeff_eq_zero {R : Type*} [Semiring R] (g : R[X]) {n : ℕ}
    (hdeg : g.natDegree = n) (h : ∀ k < n, g.coeff k = 0) :
    g = C g.leadingCoeff * X ^ n := by
  ext i
  rw [coeff_C_mul, coeff_X_pow]
  rcases lt_trichotomy i n with hi | hi | hi
  · rw [h i hi, if_neg hi.ne, mul_zero]
  · subst hi
    rw [if_pos rfl, mul_one, leadingCoeff, hdeg]
  · rw [if_neg hi.ne', mul_zero]
    exact coeff_eq_zero_of_natDegree_lt (hdeg ▸ hi)

/-! ## Unconditional subcase: one shared root forces a pure power -/

/-- If `z` is a root of `f` and of all its derivatives of order `1, …, n - 1`, where
`n = deg f`, then `f = lc(f) (X - z)^n`. -/
theorem eq_C_mul_pow_of_sharedRoot {K : Type*} [Field K] [CharZero K] (f : K[X]) (z : K)
    (hz : f.IsRoot z)
    (hd : ∀ k ∈ Finset.Icc 1 (f.natDegree - 1), (derivative^[k] f).IsRoot z) :
    f = C f.leadingCoeff * (X - C z) ^ f.natDegree := by
  -- every Taylor coefficient of `f` at `z` below the degree vanishes ...
  have hcoeff : ∀ k < f.natDegree, (taylor z f).coeff k = 0 := by
    intro k hk
    have h0 : (derivative^[k] f).eval z = 0 := by
      rcases Nat.eq_zero_or_pos k with rfl | hk0
      · simpa using hz
      · exact hd k (Finset.mem_Icc.2 ⟨hk0, by omega⟩)
    rw [eval_iterate_derivative_eq_factorial_mul_coeff_taylor] at h0
    exact (mul_eq_zero.1 h0).resolve_left (Nat.cast_ne_zero.2 (Nat.factorial_ne_zero k))
  -- ... so the Taylor shift is a monomial ...
  have hT : taylor z f = C f.leadingCoeff * X ^ f.natDegree := by
    have := eq_C_mul_X_pow_of_coeff_eq_zero (taylor z f) (natDegree_taylor f z) hcoeff
    rwa [leadingCoeff_taylor] at this
  -- ... and Taylor's formula turns it back into a power of `X - z`.
  calc f = (taylor z f).sum fun i a => C a * (X - C z) ^ i := (sum_taylor_eq f z).symm
    _ = (monomial f.natDegree f.leadingCoeff).sum fun i a => C a * (X - C z) ^ i := by
        rw [hT, C_mul_X_pow_eq_monomial]
    _ = C f.leadingCoeff * (X - C z) ^ f.natDegree := sum_monomial_index _ _ (by simp)

/-- Degree `n` form: a shared root forces `f = c (x - a)^n`. -/
theorem casasAlvero_of_sharedRoot (n : ℕ) (f : ℂ[X]) (hdeg : f.natDegree = n)
    (h : SharedRoot n f) : ∃ a c : ℂ, f = C c * (X - C a) ^ n := by
  subst hdeg
  obtain ⟨z, hz, hd⟩ := h
  exact ⟨z, _, eq_C_mul_pow_of_sharedRoot f z hz hd⟩

/-- Degree 12 corollary, with the hypothesis spelled out: one root `z` shared by `f` and all of
`f', …, f^{(11)}` makes `f` a pure power. -/
theorem casasAlvero12_of_sharedRoot (f : ℂ[X]) (hdeg : f.natDegree = 12)
    (h : ∃ z : ℂ, f.IsRoot z ∧ ∀ k ∈ Finset.Icc 1 11, (derivative^[k] f).IsRoot z) :
    ∃ a c : ℂ, f = C c * (X - C a) ^ 12 :=
  casasAlvero_of_sharedRoot 12 f hdeg h

/-- A pure power `c (x - a)^n` with `n ≥ 1` has `a` as a shared root. -/
theorem sharedRoot_pure_power (n : ℕ) (hn : 0 < n) (a c : ℂ) :
    SharedRoot n (C c * (X - C a) ^ n) := by
  refine ⟨a, ?_, fun k hk => ?_⟩
  · simp [IsRoot.def, hn.ne']
  · have hk' : k < n := by
      have := (Finset.mem_Icc.1 hk).2
      omega
    rw [IsRoot.def, iterate_derivative_C_mul, iterate_derivative_X_sub_pow]
    simp [zero_pow (Nat.sub_ne_zero_of_lt hk')]

/-- For `n ≥ 1` the shared-root locus in degree `n` is exactly the set of pure powers, so the
subcase above is sharp. -/
theorem sharedRoot_iff_pure_power (n : ℕ) (hn : 0 < n) (f : ℂ[X]) (hdeg : f.natDegree = n) :
    SharedRoot n f ↔ ∃ a c : ℂ, f = C c * (X - C a) ^ n := by
  refine ⟨casasAlvero_of_sharedRoot n f hdeg, ?_⟩
  rintro ⟨a, c, rfl⟩
  exact sharedRoot_pure_power n hn a c

/-- Pure powers satisfy the independent-roots hypothesis, so it is not vacuous. -/
theorem independentRoots_pure_power (n : ℕ) (hn : 0 < n) (a c : ℂ) :
    IndependentRoots n (C c * (X - C a) ^ n) :=
  independentRoots_of_sharedRoot (sharedRoot_pure_power n hn a c)

/-- In degree 2 there is a single derivative to match, so the shared-root subcase is already the
whole conjecture. -/
theorem casasAlvero_two : CasasAlvero 2 := by
  intro f hdeg hind
  obtain ⟨z, hz, hz1⟩ := hind 1 (by simp)
  refine casasAlvero_of_sharedRoot 2 f hdeg ⟨z, hz, fun k hk => ?_⟩
  obtain ⟨h1, h2⟩ := Finset.mem_Icc.1 hk
  obtain rfl : k = 1 := by omega
  exact hz1

/-! ## Stronger result: at most two distinct roots, with independent roots per derivative -/

section TwoRoots

variable {K : Type*} [Field K]

/-- The Taylor shift of a linear factor. -/
theorem taylor_X_sub_C (a b : K) : taylor a (X - C b) = X + C (a - b) := by
  rw [taylor_apply, sub_comp, X_comp, C_comp, C_sub]
  ring

/-- Taylor shift of `c (X - a)^p (X - b)^q` at the root `a`. -/
theorem taylor_two_roots_left (c a b : K) (p q : ℕ) :
    taylor a (C c * (X - C a) ^ p * (X - C b) ^ q) = C c * X ^ p * (X + C (a - b)) ^ q := by
  rw [taylor_mul, taylor_mul, taylor_pow, taylor_pow, taylor_C, taylor_X_sub_C, taylor_X_sub_C,
    sub_self, C_0, add_zero]

/-- Taylor shift of `c (X - a)^p (X - b)^q` at the root `b`. -/
theorem taylor_two_roots_right (c a b : K) (p q : ℕ) :
    taylor b (C c * (X - C a) ^ p * (X - C b) ^ q) = C c * (X + C (b - a)) ^ p * X ^ q := by
  rw [taylor_mul, taylor_mul, taylor_pow, taylor_pow, taylor_C, taylor_X_sub_C, taylor_X_sub_C,
    sub_self, C_0, add_zero]

/-- The `p`-th Taylor coefficient of `c (X - a)^p (X - b)^q` at `a` is `c (a - b)^q`. -/
theorem coeff_taylor_two_roots_left (c a b : K) (p q : ℕ) :
    (taylor a (C c * (X - C a) ^ p * (X - C b) ^ q)).coeff p = c * (a - b) ^ q := by
  rw [taylor_two_roots_left, mul_assoc, coeff_C_mul, coeff_X_pow_mul', if_pos le_rfl,
    Nat.sub_self, coeff_X_add_C_pow]
  simp

/-- The `p`-th Taylor coefficient of `c (X - a)^p (X - b)^q` at `b`, when `q ≤ p`. -/
theorem coeff_taylor_two_roots_right (c a b : K) {p q : ℕ} (hqp : q ≤ p) :
    (taylor b (C c * (X - C a) ^ p * (X - C b) ^ q)).coeff p =
      c * ((b - a) ^ q * (p.choose (p - q) : K)) := by
  rw [taylor_two_roots_right, coeff_mul_X_pow', if_pos hqp, coeff_C_mul, coeff_X_add_C_pow,
    Nat.sub_sub_self hqp]

/-- **Helper 3.** If `a ≠ b` and `q ≤ p`, the polynomial `f = c (X - a)^p (X - b)^q` has no common
root with its `p`-th derivative: `f^{(p)}` vanishes neither at `a` nor at `b`. -/
theorem eval_iterate_derivative_two_roots_ne_zero [CharZero K] (c a b : K) (hc : c ≠ 0)
    (hab : a ≠ b) {p q : ℕ} (hqp : q ≤ p) :
    (derivative^[p] (C c * (X - C a) ^ p * (X - C b) ^ q)).eval a ≠ 0 ∧
      (derivative^[p] (C c * (X - C a) ^ p * (X - C b) ^ q)).eval b ≠ 0 := by
  have hfac : (p.factorial : K) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero p)
  have hch : (p.choose (p - q) : K) ≠ 0 :=
    Nat.cast_ne_zero.2 (Nat.choose_pos (Nat.sub_le p q)).ne'
  constructor
  · rw [eval_iterate_derivative_eq_factorial_mul_coeff_taylor, coeff_taylor_two_roots_left]
    exact mul_ne_zero hfac (mul_ne_zero hc (pow_ne_zero _ (sub_ne_zero.2 hab)))
  · rw [eval_iterate_derivative_eq_factorial_mul_coeff_taylor,
      coeff_taylor_two_roots_right c a b hqp]
    exact mul_ne_zero hfac
      (mul_ne_zero hc (mul_ne_zero (pow_ne_zero _ (sub_ne_zero.2 hab.symm)) hch))

/-- The degree of `c (X - a)^p (X - b)^q` is `p + q`. -/
theorem natDegree_C_mul_pow_mul_pow (c a b : K) (hc : c ≠ 0) (p q : ℕ) :
    (C c * (X - C a) ^ p * (X - C b) ^ q).natDegree = p + q := by
  rw [mul_assoc, natDegree_C_mul hc,
    natDegree_mul (pow_ne_zero _ (X_sub_C_ne_zero a)) (pow_ne_zero _ (X_sub_C_ne_zero b)),
    natDegree_pow, natDegree_pow, natDegree_X_sub_C, natDegree_X_sub_C, mul_one, mul_one]

/-- A nonzero polynomial over an algebraically closed field whose roots all lie in `{a, b}`,
`a ≠ b`, is `c (X - a)^p (X - b)^q` with `c ≠ 0`. -/
theorem exists_two_roots_factor [IsAlgClosed K] (f : K[X]) (hf : f ≠ 0) (a b : K) (hab : a ≠ b)
    (hroots : ∀ z, f.IsRoot z → z = a ∨ z = b) :
    ∃ (c : K) (p q : ℕ), c ≠ 0 ∧ f = C c * (X - C a) ^ p * (X - C b) ^ q := by
  classical
  have hsub : f.roots.toFinset ⊆ {a, b} := by
    intro z hz
    rw [Multiset.mem_toFinset, mem_roots hf] at hz
    simpa using hroots z hz
  refine ⟨f.leadingCoeff, f.roots.count a, f.roots.count b, leadingCoeff_ne_zero.2 hf, ?_⟩
  calc f = C f.leadingCoeff * (f.roots.map fun x => X - C x).prod :=
        (C_leadingCoeff_mul_prod_multiset_X_sub_C IsAlgClosed.card_roots_eq_natDegree).symm
    _ = C f.leadingCoeff * ∏ m ∈ f.roots.toFinset, (X - C m) ^ f.roots.count m := by
        rw [Finset.prod_multiset_map_count]
    _ = C f.leadingCoeff * ∏ m ∈ ({a, b} : Finset K), (X - C m) ^ f.roots.count m := by
        congr 1
        refine Finset.prod_subset hsub fun x _ hx => ?_
        rw [Multiset.mem_toFinset] at hx
        rw [Multiset.count_eq_zero.2 hx, pow_zero]
    _ = C f.leadingCoeff * (X - C a) ^ f.roots.count a * (X - C b) ^ f.roots.count b := by
        rw [Finset.prod_pair hab, mul_assoc]

/-- Over an algebraically closed field of characteristic zero, if the roots of `f` lie in a set
`{a, b}` of at most two points and, for each `1 ≤ k ≤ deg f - 1`, `f` and `f^{(k)}` have a common
root (independent per `k`), then `f` is a pure power `c (X - a)^n`. -/
theorem eq_C_mul_pow_of_two_roots [IsAlgClosed K] [CharZero K] (f : K[X])
    (hroots : ∃ a b : K, ∀ z, f.IsRoot z → z = a ∨ z = b)
    (hcond : ∀ k ∈ Finset.Icc 1 (f.natDegree - 1),
      ∃ z : K, f.IsRoot z ∧ (derivative^[k] f).IsRoot z) :
    ∃ a c : K, f = C c * (X - C a) ^ f.natDegree := by
  by_cases hf : f = 0
  · exact ⟨0, 0, by simp [hf]⟩
  obtain ⟨a₀, b₀, h₀⟩ := hroots
  -- Make the two roots distinct; in characteristic zero `a₀ ≠ a₀ + 1`.
  obtain ⟨a, b, hab, hne⟩ : ∃ a b : K, (∀ z, f.IsRoot z → z = a ∨ z = b) ∧ a ≠ b := by
    by_cases h : a₀ = b₀
    · subst h
      exact ⟨a₀, a₀ + 1, fun z hz => Or.inl ((h₀ z hz).elim id id), by simp⟩
    · exact ⟨a₀, b₀, h₀, h⟩
  obtain ⟨c, p, q, hc, rfl⟩ := exists_two_roots_factor f hf a b hne hab
  have hn := natDegree_C_mul_pow_mul_pow c a b hc p q
  rcases Nat.eq_zero_or_pos p with rfl | hp
  · exact ⟨b, c, by rw [hn]; simp⟩
  rcases Nat.eq_zero_or_pos q with rfl | hq
  · exact ⟨a, c, by rw [hn]; simp⟩
  -- Both roots occur, with multiplicities `p, q ≥ 1`: the derivative of order `max p q`
  -- (which lies in `[1, p + q - 1]`) shares no root with `f`.
  exfalso
  rcases le_total q p with hqp | hpq
  · obtain ⟨z, hz, hzd⟩ := hcond p (Finset.mem_Icc.2 ⟨hp, by omega⟩)
    obtain ⟨h1, h2⟩ := eval_iterate_derivative_two_roots_ne_zero c a b hc hne hqp
    rcases hab z hz with rfl | rfl
    · exact h1 hzd
    · exact h2 hzd
  · obtain ⟨z, hz, hzd⟩ := hcond q (Finset.mem_Icc.2 ⟨hq, by omega⟩)
    have hzab := hab z hz
    rw [mul_right_comm (C c) ((X - C a) ^ p)] at hzd
    obtain ⟨h1, h2⟩ := eval_iterate_derivative_two_roots_ne_zero c b a hc hne.symm hpq
    rcases hzab with rfl | rfl
    · exact h2 hzd
    · exact h1 hzd

end TwoRoots

/-- A finset with at most two elements lies in `{a, b}` for some `a, b`. -/
theorem exists_pair_of_card_le_two {K : Type*} [Zero K] (s : Finset K) (h : s.card ≤ 2) :
    ∃ a b : K, ∀ z ∈ s, z = a ∨ z = b := by
  classical
  rcases (by omega : s.card = 0 ∨ s.card = 1 ∨ s.card = 2) with h0 | h1 | h2
  · rw [Finset.card_eq_zero] at h0
    exact ⟨0, 0, by simp [h0]⟩
  · obtain ⟨x, rfl⟩ := Finset.card_eq_one.1 h1
    exact ⟨x, x, by simp⟩
  · obtain ⟨x, y, -, rfl⟩ := Finset.card_eq_two.1 h2
    exact ⟨x, y, by simp⟩

/-- **Stronger result.** In every degree `n`: the independent-roots hypothesis together with at
most two distinct roots forces `f = c (x - a)^n`. -/
theorem casasAlvero_of_two_distinct_roots (n : ℕ) (f : ℂ[X]) (hdeg : f.natDegree = n)
    (h2 : f.roots.toFinset.card ≤ 2) (hind : IndependentRoots n f) :
    ∃ a c : ℂ, f = C c * (X - C a) ^ n := by
  subst hdeg
  by_cases hf : f = 0
  · exact ⟨0, 0, by simp [hf]⟩
  obtain ⟨a, b, hab⟩ := exists_pair_of_card_le_two _ h2
  exact eq_C_mul_pow_of_two_roots f
    ⟨a, b, fun z hz => hab z (Multiset.mem_toFinset.2 ((mem_roots hf).2 hz))⟩ hind

/-- Degree 12 corollary of the stronger result, with the hypotheses spelled out. -/
theorem casasAlvero12_of_two_distinct_roots (f : ℂ[X]) (hdeg : f.natDegree = 12)
    (h2 : f.roots.toFinset.card ≤ 2)
    (hind : ∀ k ∈ Finset.Icc 1 11, ∃ z : ℂ, f.IsRoot z ∧ (derivative^[k] f).IsRoot z) :
    ∃ a c : ℂ, f = C c * (X - C a) ^ 12 :=
  casasAlvero_of_two_distinct_roots 12 f hdeg h2 hind

end CasasTaylor
