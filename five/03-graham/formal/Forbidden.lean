import GrahamDefs
import Mathlib.Data.Finset.Max

namespace GrahamProof

/-- If `r ∣ x`, `r ∤ y` and both reduced quotients are at most `H < 2r`,
then `x / r ∣ y` and `y / (x / r) ≤ H`. -/
theorem fb_key {H r x y : ℕ} (hr : r.Prime) (hH : H < 2 * r)
    (hx : 0 < x) (hrx : r ∣ x) (hry : ¬ r ∣ y)
    (hxy : x / Nat.gcd x y ≤ H) (hyx : y / Nat.gcd y x ≤ H) :
    x / r ∣ y ∧ y / (x / r) ≤ H := by
  obtain ⟨c, rfl⟩ := hrx
  have hr0 : 0 < r := hr.pos
  have hcop : Nat.Coprime r y := (Nat.Prime.coprime_iff_not_dvd hr).2 hry
  have hc : 0 < c := Nat.pos_of_ne_zero (by rintro rfl; simp at hx)
  rw [Nat.mul_div_cancel_left _ hr0]
  have hg : Nat.gcd (r * c) y = Nat.gcd c y := Nat.Coprime.gcd_mul_left_cancel c hcop
  have hgd : Nat.gcd c y ∣ c := Nat.gcd_dvd_left c y
  have hg0 : 0 < Nat.gcd c y := Nat.gcd_pos_of_pos_left _ hc
  rw [hg, Nat.mul_div_assoc _ hgd] at hxy
  have hq1 : 1 ≤ c / Nat.gcd c y := Nat.div_pos (Nat.le_of_dvd hc hgd) hg0
  have hq2 : c / Nat.gcd c y < 2 := by
    by_contra hcon
    have : r * 2 ≤ r * (c / Nat.gcd c y) := Nat.mul_le_mul_left _ (not_lt.1 hcon)
    omega
  have hq : c / Nat.gcd c y = 1 := by omega
  have hcg : c = Nat.gcd c y := by
    have := Nat.div_mul_cancel hgd
    rw [hq, one_mul] at this
    exact this.symm
  have hcy : c ∣ y := by
    rw [hcg]
    exact Nat.gcd_dvd_right c y
  refine ⟨hcy, ?_⟩
  have : Nat.gcd y (r * c) = c := by
    rw [Nat.gcd_comm, hg, ← hcg]
  rw [this] at hyx
  exact hyx

/-- Larger divisors of `n` give smaller quotients. -/
theorem fb_div_lt {n a b : ℕ} (hn : 0 < n) (ha : a ∣ n) (hb : b ∣ n) (hab : a < b) :
    n / b < n / a := by
  obtain ⟨p, hp⟩ := ha
  obtain ⟨q, hq⟩ := hb
  have ha0 : 0 < a := Nat.pos_of_ne_zero (by rintro rfl; simp at hp; omega)
  have hb0 : 0 < b := by omega
  have hp0 : 0 < p := Nat.pos_of_ne_zero (by rintro rfl; simp at hp; omega)
  have e1 : n / a = p := by rw [hp, Nat.mul_div_cancel_left _ ha0]
  have e2 : n / b = q := by rw [hq, Nat.mul_div_cancel_left _ hb0]
  rw [e1, e2]
  by_contra hcon
  have hpq : p ≤ q := not_lt.1 hcon
  nlinarith

theorem forbidden {H r : ℕ} {A : Finset ℕ} (h : Bad H A) (hr : r.Prime) (hrH : r ≤ H)
    (hH : H < 2 * r) : ∀ a ∈ A, ¬ r ∣ a := by
  intro a0 ha0 hra0
  obtain ⟨b0, hb0, hrb0⟩ := h.primitive r hr
  set D := A.filter (fun a => r ∣ a) with hD
  set N := A.filter (fun a => ¬ r ∣ a) with hN
  have hDmem : ∀ x, x ∈ D ↔ x ∈ A ∧ r ∣ x := fun x => by rw [hD, Finset.mem_filter]
  have hNmem : ∀ y, y ∈ N ↔ y ∈ A ∧ ¬ r ∣ y := fun y => by rw [hN, Finset.mem_filter]
  have hDne : D.Nonempty := ⟨a0, (hDmem a0).2 ⟨ha0, hra0⟩⟩
  have hNne : N.Nonempty := ⟨b0, (hNmem b0).2 ⟨hb0, hrb0⟩⟩
  have hcard : D.card + N.card = H + 1 := by
    rw [hD, hN, Finset.card_filter_add_card_filter_not]
    exact h.size
  have key : ∀ x ∈ D, ∀ y ∈ N, x / r ∣ y ∧ y / (x / r) ≤ H := by
    intro x hx y hy
    rw [hDmem] at hx
    rw [hNmem] at hy
    exact fb_key hr hH (h.pos x hx.1) hx.2 hy.2 (h.small x hx.1 y hy.1) (h.small y hy.1 x hx.1)
  set S := ((Finset.range (H + 1)).erase 0).erase r with hS
  have hSmem : ∀ x ∈ D, ∀ y ∈ N, y / (x / r) ∈ S := by
    intro x hx y hy
    obtain ⟨hdvd, hle⟩ := key x hx y hy
    have hyA := ((hNmem y).1 hy)
    have hypos : 0 < y := h.pos y hyA.1
    have hcpos : 0 < x / r := Nat.pos_of_dvd_of_pos hdvd hypos
    have hqpos : 0 < y / (x / r) := Nat.div_pos (Nat.le_of_dvd hypos hdvd) hcpos
    rw [hS, Finset.mem_erase, Finset.mem_erase, Finset.mem_range]
    refine ⟨?_, by omega, by omega⟩
    intro heq
    apply hyA.2
    have := Nat.div_mul_cancel hdvd
    rw [heq] at this
    exact ⟨x / r, by rw [← this, mul_comm]⟩
  set xm := D.max' hDne with hxm
  set yM := N.max' hNne with hyM
  have hxmD : xm ∈ D := Finset.max'_mem D hDne
  have hyMN : yM ∈ N := Finset.max'_mem N hNne
  have hyMpos : 0 < yM := h.pos yM ((hNmem yM).1 hyMN).1
  set T1 := N.image (fun y => y / (xm / r)) with hT1
  set T2 := (D.erase xm).image (fun x => yM / (x / r)) with hT2
  have hT1card : T1.card = N.card := by
    apply Finset.card_image_of_injOn
    intro y1 hy1 y2 hy2 heq
    exact (Nat.div_left_inj (key xm hxmD y1 hy1).1 (key xm hxmD y2 hy2).1).1 heq
  have hT2card : T2.card = D.card - 1 := by
    rw [hT2, Finset.card_image_of_injOn, Finset.card_erase_of_mem hxmD]
    intro x1 hx1 x2 hx2 heq
    have hx1D := (Finset.mem_erase.1 hx1).2
    have hx2D := (Finset.mem_erase.1 hx2).2
    have h12 : x1 / r = x2 / r :=
      (Nat.div_eq_iff_eq_of_dvd_dvd hyMpos.ne' (key x1 hx1D yM hyMN).1
        (key x2 hx2D yM hyMN).1).1 heq
    exact (Nat.div_left_inj ((hDmem x1).1 hx1D).2 ((hDmem x2).1 hx2D).2).1 h12
  have hdisj : Disjoint T1 T2 := by
    rw [Finset.disjoint_left]
    intro z hz1 hz2
    obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hz1
    obtain ⟨x, hx, hxz⟩ := Finset.mem_image.1 hz2
    have hxD := (Finset.mem_erase.1 hx).2
    have hxlt : x < xm := lt_of_le_of_ne (Finset.le_max' D x hxD) (Finset.mem_erase.1 hx).1
    have hxr : x / r < xm / r :=
      Nat.div_lt_div_of_lt_of_dvd ((hDmem xm).1 hxmD).2 hxlt
    have h1 : y / (xm / r) ≤ yM / (xm / r) := Nat.div_le_div_right (Finset.le_max' N y hy)
    have h2 : yM / (xm / r) < yM / (x / r) :=
      fb_div_lt hyMpos (key x hxD yM hyMN).1 (key xm hxmD yM hyMN).1 hxr
    omega
  have hsub : T1 ∪ T2 ⊆ S := by
    intro z hz
    rcases Finset.mem_union.1 hz with hz | hz
    · obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hz
      exact hSmem xm hxmD y hy
    · obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hz
      exact hSmem x (Finset.mem_erase.1 hx).2 yM hyMN
  have hScard : S.card = H - 1 := by
    have hr0 : 0 < r := hr.pos
    have h0 : (0 : ℕ) ∈ Finset.range (H + 1) := Finset.mem_range.2 (by omega)
    have hrm : r ∈ (Finset.range (H + 1)).erase 0 :=
      Finset.mem_erase.2 ⟨by omega, Finset.mem_range.2 (by omega)⟩
    have e1 : S.card = ((Finset.range (H + 1)).erase 0).card - 1 := by
      rw [hS]
      exact Finset.card_erase_of_mem hrm
    have e2 : ((Finset.range (H + 1)).erase 0).card = H + 1 - 1 := by
      rw [Finset.card_erase_of_mem h0, Finset.card_range]
    omega
  have hle := Finset.card_le_card hsub
  rw [Finset.card_union_of_disjoint hdisj, hT1card, hT2card, hScard] at hle
  have hDpos : 0 < D.card := Finset.card_pos.2 hDne
  have hr2 : 2 ≤ r := hr.two_le
  omega

end GrahamProof
