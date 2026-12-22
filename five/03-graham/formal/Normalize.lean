import GrahamDefs

namespace GrahamProof

/-- Dividing two multiples of `g` by `g` (with `0 < g`) preserves the reduced quotient. -/
private theorem nm_div_gcd_div {a b g : ℕ} (hg : 0 < g) (hga : g ∣ a) (hgb : g ∣ b) :
    (a / g) / Nat.gcd (a / g) (b / g) = a / Nat.gcd a b := by
  calc
    (a / g) / Nat.gcd (a / g) (b / g)
      = (g * (a / g)) / (g * Nat.gcd (a / g) (b / g)) :=
          (Nat.mul_div_mul_left (a / g) (Nat.gcd (a / g) (b / g)) hg).symm
    _ = (g * (a / g)) / Nat.gcd (g * (a / g)) (g * (b / g)) := by
          rw [Nat.gcd_mul_left]
    _ = a / Nat.gcd a b := by
          rw [Nat.mul_div_cancel' hga, Nat.mul_div_cancel' hgb]

/-- A counterexample to `Claim H` yields a primitive counterexample `Bad H A`
by dividing every element by the greatest common divisor of the set. -/
theorem normalize {H : ℕ} (hH : 0 < H) (hfail : ¬ Claim H) : ∃ A : Finset ℕ, Bad H A := by
  have ⟨A₀, hcard₀, hpos₀, hsmall₀⟩ :
      ∃ A₀ : Finset ℕ, A₀.card = H + 1 ∧ (∀ a ∈ A₀, 0 < a) ∧
        ∀ a ∈ A₀, ∀ b ∈ A₀, a ≠ b → a / Nat.gcd a b ≤ H := by
    by_contra h
    apply hfail
    intro A hcard hpos
    by_contra hlt
    apply h
    refine ⟨A, hcard, hpos, fun a ha b hb hne => ?_⟩
    exact Nat.lt_succ_iff.mp (Nat.not_le.mp fun hge => hlt ⟨a, ha, b, hb, hne, hge⟩)
  obtain ⟨a₀, ha₀⟩ := Finset.card_pos.mp (by rw [hcard₀]; exact Nat.succ_pos H)
  let g : ℕ := A₀.gcd id
  have hg_dvd : ∀ a ∈ A₀, g ∣ a := fun _ ha => Finset.gcd_dvd ha
  have hg_ne : g ≠ 0 := fun hg =>
    Nat.ne_of_gt (hpos₀ a₀ ha₀) (zero_dvd_iff.mp (hg ▸ hg_dvd a₀ ha₀))
  have hg_pos : 0 < g := Nat.pos_of_ne_zero hg_ne
  let A : Finset ℕ := A₀.image (· / g)
  refine ⟨A, ⟨?_, ?_, ?_, ?_⟩⟩
  · rw [Finset.card_image_of_injOn, hcard₀]
    intro a ha b hb hab
    dsimp only at hab
    rw [← Nat.mul_div_cancel' (hg_dvd a ha), ← Nat.mul_div_cancel' (hg_dvd b hb), hab]
  · intro x hx
    obtain ⟨a, ha, rfl⟩ := Finset.mem_image.mp hx
    exact Nat.div_pos (Nat.le_of_dvd (hpos₀ a ha) (hg_dvd a ha)) hg_pos
  · intro x hx y hy
    obtain ⟨a, ha, rfl⟩ := Finset.mem_image.mp hx
    obtain ⟨b, hb, rfl⟩ := Finset.mem_image.mp hy
    rw [nm_div_gcd_div hg_pos (hg_dvd a ha) (hg_dvd b hb)]
    by_cases hab : a = b
    · subst hab
      rw [Nat.gcd_self, Nat.div_self (hpos₀ a ha)]
      exact hH
    · exact hsmall₀ a ha b hb hab
  · intro q hq
    by_contra hdiv
    have hq_all : ∀ x ∈ A, q ∣ x := fun x hx =>
      Classical.byContradiction fun hnd => hdiv ⟨x, hx, hnd⟩
    have hqg : q ∣ A.gcd id := Finset.dvd_gcd hq_all
    have hgcd_one : A.gcd id = 1 := by
      change (A₀.image (· / g)).gcd id = 1
      rw [Finset.gcd_image]
      exact Finset.gcd_div_id_eq_one ha₀ (Nat.ne_of_gt (hpos₀ a₀ ha₀))
    rw [hgcd_one] at hqg
    exact hq.not_dvd_one hqg

end GrahamProof
