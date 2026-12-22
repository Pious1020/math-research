import Mathlib

/-!
Graham's gcd problem for a set of prime size `n`. Fix `x ∈ A`. In a counterexample
every reduced ratio `a / gcd a x` and `x / gcd a x` lies in `[1, n - 1]`, so
`a ↦ (a / gcd a x) * (x / gcd a x)⁻¹` maps `A` into the nonzero residues mod `n`.
It is injective because the reduced ratio of two distinct members also lies in
`[1, n - 1]`. Pigeonhole gives `n ≤ n - 1`.
-/

namespace GrahamPrime

theorem graham_prime (n : ℕ) (hn : n.Prime) (A : Finset ℕ) (hA : A.card = n)
    (hpos : ∀ a ∈ A, 0 < a) :
    ∃ a ∈ A, ∃ b ∈ A, a ≠ b ∧ n ≤ a / Nat.gcd a b := by
  have : Fact n.Prime := ⟨hn⟩
  by_contra hcon
  simp only [not_exists, not_and, not_le] at hcon
  have H : ∀ a ∈ A, ∀ b ∈ A, a / Nat.gcd a b < n := by
    intro a ha b hb
    by_cases hab : a = b
    · subst hab
      rw [Nat.gcd_self, Nat.div_self (hpos a ha)]
      exact hn.one_lt
    · exact hcon a ha b hb hab
  have Hpos : ∀ a ∈ A, ∀ b, 0 < a / Nat.gcd a b := fun a ha b =>
    Nat.div_pos (Nat.gcd_le_left b (hpos a ha)) (Nat.gcd_pos_of_pos_left b (hpos a ha))
  have Hne : ∀ a ∈ A, ∀ b ∈ A, ((a / Nat.gcd a b : ℕ) : ZMod n) ≠ 0 := by
    intro a ha b hb h
    rw [CharP.cast_eq_zero_iff (ZMod n) n] at h
    exact absurd (Nat.le_of_dvd (Hpos a ha b) h) (not_le.mpr (H a ha b hb))
  obtain ⟨x, hx⟩ : A.Nonempty := Finset.card_pos.mp (hA ▸ hn.pos)
  let φ : ℕ → ZMod n := fun a =>
    ((a / Nat.gcd a x : ℕ) : ZMod n) * ((x / Nat.gcd a x : ℕ) : ZMod n)⁻¹
  have hmaps : ∀ a ∈ A, φ a ∈ (Finset.univ.erase (0 : ZMod n)) := by
    intro a ha
    rw [Finset.mem_erase]
    refine ⟨mul_ne_zero (Hne a ha x hx) (inv_ne_zero ?_), Finset.mem_univ _⟩
    rw [Nat.gcd_comm]
    exact Hne x hx a ha
  have hinj : Set.InjOn φ A := by
    intro a ha b hb hab
    simp only [φ] at hab
    set fa := a / Nat.gcd a x with hfa
    set ga := x / Nat.gcd a x with hga
    set fb := b / Nat.gcd b x with hfb
    set gb := x / Nat.gcd b x with hgb
    set α := a / Nat.gcd a b with hα
    set β := b / Nat.gcd a b with hβ
    have e1 : Nat.gcd a b * α = a := Nat.mul_div_cancel' (Nat.gcd_dvd_left a b)
    have e2 : Nat.gcd a b * β = b := Nat.mul_div_cancel' (Nat.gcd_dvd_right a b)
    have e3 : Nat.gcd a x * fa = a := Nat.mul_div_cancel' (Nat.gcd_dvd_left a x)
    have e4 : Nat.gcd a x * ga = x := Nat.mul_div_cancel' (Nat.gcd_dvd_right a x)
    have e5 : Nat.gcd b x * fb = b := Nat.mul_div_cancel' (Nat.gcd_dvd_left b x)
    have e6 : Nat.gcd b x * gb = x := Nat.mul_div_cancel' (Nat.gcd_dvd_right b x)
    have hG : 0 < Nat.gcd a b * Nat.gcd a x * Nat.gcd b x := by
      have h1 := Nat.gcd_pos_of_pos_left b (hpos a ha)
      have h2 := Nat.gcd_pos_of_pos_left x (hpos a ha)
      have h3 := Nat.gcd_pos_of_pos_left x (hpos b hb)
      positivity
    have key : α * ga * fb = β * fa * gb := by
      apply Nat.eq_of_mul_eq_mul_left hG
      calc Nat.gcd a b * Nat.gcd a x * Nat.gcd b x * (α * ga * fb)
          = (Nat.gcd a b * α) * (Nat.gcd a x * ga) * (Nat.gcd b x * fb) := by ring
        _ = a * x * b := by rw [e1, e4, e5]
        _ = (Nat.gcd a b * β) * (Nat.gcd a x * fa) * (Nat.gcd b x * gb) := by
          rw [e2, e3, e6]; ring
        _ = Nat.gcd a b * Nat.gcd a x * Nat.gcd b x * (β * fa * gb) := by ring
    have hga0 : (ga : ZMod n) ≠ 0 := by rw [hga, Nat.gcd_comm]; exact Hne x hx a ha
    have hgb0 : (gb : ZMod n) ≠ 0 := by rw [hgb, Nat.gcd_comm]; exact Hne x hx b hb
    have hfb0 : (fb : ZMod n) ≠ 0 := Hne b hb x hx
    have hI1 : (ga : ZMod n) * (ga : ZMod n)⁻¹ = 1 := mul_inv_cancel₀ hga0
    have hI2 : (gb : ZMod n) * (gb : ZMod n)⁻¹ = 1 := mul_inv_cancel₀ hgb0
    have cross : (fa : ZMod n) * gb = fb * ga := by
      linear_combination ((ga : ZMod n) * gb) * hab - ((fa : ZMod n) * gb) * hI1
        + ((fb : ZMod n) * ga) * hI2
    have keyZ : (α : ZMod n) * ga * fb = β * fa * gb := by exact_mod_cast congrArg (Nat.cast : ℕ → ZMod n) key
    have hαβ : (α : ZMod n) = β := by
      refine mul_right_cancel₀ (mul_ne_zero hga0 hfb0) ?_
      linear_combination keyZ + (β : ZMod n) * cross
    have hαlt : α < n := H a ha b hb
    have hβlt : β < n := by rw [hβ, Nat.gcd_comm]; exact H b hb a ha
    have hαβN : α = β := by
      have h := congrArg ZMod.val hαβ
      rwa [ZMod.val_natCast, ZMod.val_natCast, Nat.mod_eq_of_lt hαlt,
        Nat.mod_eq_of_lt hβlt] at h
    calc a = Nat.gcd a b * α := e1.symm
      _ = Nat.gcd a b * β := by rw [hαβN]
      _ = b := e2
  have hcard := Finset.card_le_card_of_injOn φ (fun a ha => hmaps a ha) hinj
  rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card] at hcard
  have := hn.two_le
  omega

end GrahamPrime
