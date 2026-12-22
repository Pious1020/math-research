import GrahamDefs
import Mathlib.Data.Nat.ModEq
import Mathlib.Order.Interval.Finset.Nat

namespace GrahamProof

/-- No member of a bad set is divisible by a prime above `H`. -/
theorem rs_not_dvd {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p)
    {x : ℕ} (hx : x ∈ A) : ¬ p ∣ x := by
  intro hpx
  obtain ⟨y, hy, hpy⟩ := h.primitive p hp
  have hxpos := h.pos x hx
  have hg : 0 < Nat.gcd x y := Nat.gcd_pos_of_pos_left y hxpos
  have hpg : ¬ p ∣ Nat.gcd x y := fun hd => hpy (hd.trans (Nat.gcd_dvd_right x y))
  have hprod : p ∣ Nat.gcd x y * (x / Nat.gcd x y) := by
    rwa [Nat.mul_div_cancel' (Nat.gcd_dvd_left x y)]
  have hq : p ∣ x / Nat.gcd x y := by
    rcases (Nat.Prime.dvd_mul hp).1 hprod with h1 | h1
    · exact absurd h1 hpg
    · exact h1
  have hqpos : 0 < x / Nat.gcd x y := Nat.div_pos (Nat.gcd_le_left y hxpos) hg
  have h1 := Nat.le_of_dvd hqpos hq
  have h2 := h.small x hx y hy
  omega

/-- The gcd of two members is not divisible by a prime above `H`. -/
theorem rs_not_dvd_gcd {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p)
    {x y : ℕ} (hx : x ∈ A) : ¬ p ∣ Nat.gcd x y :=
  fun hd => rs_not_dvd h hp hlo hx (hd.trans (Nat.gcd_dvd_left x y))

/-- Both reduced coordinates are at most `H`. -/
theorem rs_right_le {H : ℕ} {A : Finset ℕ} (h : Bad H A) {x y : ℕ} (hx : x ∈ A) (hy : y ∈ A) :
    y / Nat.gcd x y ≤ H := by
  have := h.small y hy x hx
  rwa [Nat.gcd_comm] at this

/-- Residues of members modulo a prime above `H` are injective. -/
theorem rs_mod_inj {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p)
    {x y : ℕ} (hx : x ∈ A) (hy : y ∈ A) (hxy : x % p = y % p) : x = y := by
  have hcop : Nat.Coprime p (Nat.gcd x y) :=
    (Nat.Prime.coprime_iff_not_dvd hp).2 (rs_not_dvd_gcd h hp hlo hx)
  have hx' : Nat.gcd x y * (x / Nat.gcd x y) = x := Nat.mul_div_cancel' (Nat.gcd_dvd_left x y)
  have hy' : Nat.gcd x y * (y / Nat.gcd x y) = y := Nat.mul_div_cancel' (Nat.gcd_dvd_right x y)
  have ha : x / Nat.gcd x y ≤ H := h.small x hx y hy
  have hb : y / Nat.gcd x y ≤ H := rs_right_le h hx hy
  have hmod : Nat.gcd x y * (x / Nat.gcd x y) ≡ Nat.gcd x y * (y / Nat.gcd x y) [MOD p] := by
    rw [hx', hy']; exact hxy
  have h2 := Nat.ModEq.cancel_left_of_coprime hcop hmod
  have h3 : x / Nat.gcd x y = y / Nat.gcd x y := by
    unfold Nat.ModEq at h2
    rwa [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at h2
  calc x = Nat.gcd x y * (x / Nat.gcd x y) := hx'.symm
    _ = Nat.gcd x y * (y / Nat.gcd x y) := by rw [h3]
    _ = y := hy'

/-- An opposite-residue pair reduces to a pair of coordinates summing to `p`. -/
theorem rs_sum {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p)
    {x y : ℕ} (hx : x ∈ A) (hy : y ∈ A) (hxy : (x + y) % p = 0) :
    x / Nat.gcd x y + y / Nat.gcd x y = p := by
  have hxpos := h.pos x hx
  have hypos := h.pos y hy
  have hg : 0 < Nat.gcd x y := Nat.gcd_pos_of_pos_left y hxpos
  have hpg := rs_not_dvd_gcd h hp hlo (y := y) hx
  have hx' : Nat.gcd x y * (x / Nat.gcd x y) = x := Nat.mul_div_cancel' (Nat.gcd_dvd_left x y)
  have hy' : Nat.gcd x y * (y / Nat.gcd x y) = y := Nat.mul_div_cancel' (Nat.gcd_dvd_right x y)
  have ha : x / Nat.gcd x y ≤ H := h.small x hx y hy
  have hb : y / Nat.gcd x y ≤ H := rs_right_le h hx hy
  have hapos : 0 < x / Nat.gcd x y := Nat.div_pos (Nat.gcd_le_left y hxpos) hg
  have hdvd : p ∣ Nat.gcd x y * (x / Nat.gcd x y + y / Nat.gcd x y) := by
    rw [Nat.mul_add, hx', hy']
    exact Nat.dvd_of_mod_eq_zero hxy
  have hdvd' : p ∣ x / Nat.gcd x y + y / Nat.gcd x y := by
    rcases (Nat.Prime.dvd_mul hp).1 hdvd with h1 | h1
    · exact absurd h1 hpg
    · exact h1
  exact Nat.eq_of_dvd_of_lt_two_mul
    (Nat.pos_iff_ne_zero.1 (Nat.lt_of_lt_of_le hapos (Nat.le_add_right _ _))) hdvd' (by omega)

/-- At least `2H+3-p` ordered pairs of members have opposite residues. -/
theorem rs_pairs_card {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p) :
    2 * H + 3 - p ≤ ((A ×ˢ A).filter (fun q : ℕ × ℕ => (q.1 + q.2) % p = 0)).card := by
  have hppos := hp.pos
  have hR : (A.image (fun x => x % p)).card = H + 1 := by
    rw [Finset.card_image_of_injOn, h.size]
    intro x hx y hy hxy
    exact rs_mod_inj h hp hlo hx hy hxy
  have hN : (A.image (fun y => p - y % p)).card = H + 1 := by
    rw [Finset.card_image_of_injOn, h.size]
    intro x hx y hy hxy
    apply rs_mod_inj h hp hlo hx hy
    have h1 := Nat.mod_lt x hppos
    have h2 := Nat.mod_lt y hppos
    simp only at hxy
    omega
  have hsub : A.image (fun x => x % p) ∪ A.image (fun y => p - y % p) ⊆ Finset.Icc 1 (p - 1) := by
    intro r hr
    rw [Finset.mem_Icc]
    rcases Finset.mem_union.1 hr with hr | hr
    · obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hr
      have h1 := Nat.mod_lt x hppos
      have h2 : x % p ≠ 0 := fun h0 => rs_not_dvd h hp hlo hx (Nat.dvd_of_mod_eq_zero h0)
      omega
    · obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hr
      have h1 := Nat.mod_lt y hppos
      have h2 : y % p ≠ 0 := fun h0 => rs_not_dvd h hp hlo hy (Nat.dvd_of_mod_eq_zero h0)
      omega
  have hU := Finset.card_le_card hsub
  rw [Nat.card_Icc] at hU
  have hUI := Finset.card_union_add_card_inter (A.image (fun x => x % p))
    (A.image (fun y => p - y % p))
  have hI : A.image (fun x => x % p) ∩ A.image (fun y => p - y % p) ⊆
      ((A ×ˢ A).filter (fun q : ℕ × ℕ => (q.1 + q.2) % p = 0)).image (fun q => q.1 % p) := by
    intro r hr
    obtain ⟨hr1, hr2⟩ := Finset.mem_inter.1 hr
    obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hr1
    obtain ⟨y, hy, hyx⟩ := Finset.mem_image.1 hr2
    refine Finset.mem_image.2 ⟨(x, y), ?_, rfl⟩
    refine Finset.mem_filter.2 ⟨Finset.mem_product.2 ⟨hx, hy⟩, ?_⟩
    have h1 := Nat.mod_lt y hppos
    have h3 : x % p + y % p = p := by omega
    simp only
    rw [Nat.add_mod, h3, Nat.mod_self]
  have hI' := (Finset.card_le_card hI).trans Finset.card_image_le
  omega

theorem repeated_type {H p : ℕ} {A : Finset ℕ} (h : Bad H A) (hp : p.Prime) (hlo : H < p)
    (hhi : p ≤ 2 * H + 1) :
    ∃ a b d e : ℕ, 0 < a ∧ 0 < b ∧ 0 < d ∧ 0 < e ∧ a ≤ H ∧ b ≤ H ∧ a + b = p ∧
      a.Coprime b ∧ d ≠ e ∧ a * d ∈ A ∧ b * d ∈ A ∧ a * e ∈ A ∧ b * e ∈ A := by
  have hP := rs_pairs_card h hp hlo
  have hmaps : Set.MapsTo (fun q : ℕ × ℕ => q.1 / Nat.gcd q.1 q.2)
      ↑((A ×ˢ A).filter (fun q : ℕ × ℕ => (q.1 + q.2) % p = 0)) ↑(Finset.Icc (p - H) H) := by
    rintro ⟨x, y⟩ hq
    have hq1 := Finset.mem_filter.1 (Finset.mem_coe.1 hq)
    have hx : x ∈ A := (Finset.mem_product.1 hq1.1).1
    have hy : y ∈ A := (Finset.mem_product.1 hq1.1).2
    have hxy : (x + y) % p = 0 := hq1.2
    rw [Finset.mem_coe, Finset.mem_Icc]
    have hs := rs_sum h hp hlo hx hy hxy
    have ha : x / Nat.gcd x y ≤ H := h.small x hx y hy
    have hb : y / Nat.gcd x y ≤ H := rs_right_le h hx hy
    show p - H ≤ x / Nat.gcd x y ∧ x / Nat.gcd x y ≤ H
    omega
  have hlt : (Finset.Icc (p - H) H).card <
      ((A ×ˢ A).filter (fun q : ℕ × ℕ => (q.1 + q.2) % p = 0)).card := by
    rw [Nat.card_Icc]
    omega
  obtain ⟨⟨x, y⟩, hq, ⟨x', y'⟩, hq', hne, hfeq0⟩ :=
    Finset.exists_ne_map_eq_of_card_lt_of_maps_to hlt hmaps
  have hq1 := Finset.mem_filter.1 hq
  have hq1' := Finset.mem_filter.1 hq'
  have hx : x ∈ A := (Finset.mem_product.1 hq1.1).1
  have hy : y ∈ A := (Finset.mem_product.1 hq1.1).2
  have hxy : (x + y) % p = 0 := hq1.2
  have hx' : x' ∈ A := (Finset.mem_product.1 hq1'.1).1
  have hy' : y' ∈ A := (Finset.mem_product.1 hq1'.1).2
  have hxy' : (x' + y') % p = 0 := hq1'.2
  have hfeq : x / Nat.gcd x y = x' / Nat.gcd x' y' := hfeq0
  have hxpos := h.pos x hx
  have hxpos' := h.pos x' hx'
  have hg : 0 < Nat.gcd x y := Nat.gcd_pos_of_pos_left y hxpos
  have hg' : 0 < Nat.gcd x' y' := Nat.gcd_pos_of_pos_left y' hxpos'
  have hs := rs_sum h hp hlo hx hy hxy
  have hs' := rs_sum h hp hlo hx' hy' hxy'
  have hbeq : y / Nat.gcd x y = y' / Nat.gcd x' y' := by omega
  have hxd : x / Nat.gcd x y * Nat.gcd x y = x := Nat.div_mul_cancel (Nat.gcd_dvd_left x y)
  have hyd : y / Nat.gcd x y * Nat.gcd x y = y := Nat.div_mul_cancel (Nat.gcd_dvd_right x y)
  have hxd' : x' / Nat.gcd x' y' * Nat.gcd x' y' = x' :=
    Nat.div_mul_cancel (Nat.gcd_dvd_left x' y')
  have hyd' : y' / Nat.gcd x' y' * Nat.gcd x' y' = y' :=
    Nat.div_mul_cancel (Nat.gcd_dvd_right x' y')
  refine ⟨x / Nat.gcd x y, y / Nat.gcd x y, Nat.gcd x y, Nat.gcd x' y',
    Nat.div_pos (Nat.gcd_le_left y hxpos) hg, ?_, hg, hg', h.small x hx y hy,
    rs_right_le h hx hy, hs, Nat.coprime_div_gcd_div_gcd hg, ?_, ?_, ?_, ?_, ?_⟩
  · exact Nat.div_pos (Nat.gcd_le_right _ (h.pos y hy)) hg
  · intro hde
    apply hne
    have e1 : x = x' := by
      calc x = x / Nat.gcd x y * Nat.gcd x y := hxd.symm
        _ = x' / Nat.gcd x' y' * Nat.gcd x' y' := by rw [hfeq, hde]
        _ = x' := hxd'
    have e2 : y = y' := by
      calc y = y / Nat.gcd x y * Nat.gcd x y := hyd.symm
        _ = y' / Nat.gcd x' y' * Nat.gcd x' y' := by rw [hbeq, hde]
        _ = y' := hyd'
    rw [e1, e2]
  · rw [hxd]; exact hx
  · rw [hyd]; exact hy
  · rw [hfeq, hxd']; exact hx'
  · rw [hbeq, hyd']; exact hy'

end GrahamProof
