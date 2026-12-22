import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.GCDMonoid.Finset
import Mathlib.Data.Nat.GCD.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Finset.Max
import Mathlib.Data.Nat.ModEq
import Mathlib.Order.Interval.Finset.Nat
import Lean

namespace GrahamProof

/-- H is one less than the size of the set. -/
def Claim (H : ℕ) : Prop :=
  ∀ A : Finset ℕ, A.card = H + 1 → (∀ a ∈ A, 0 < a) →
    ∃ a ∈ A, ∃ b ∈ A, a ≠ b ∧ H + 1 ≤ a / Nat.gcd a b

/-- A hypothetical counterexample with no common prime divisor. -/
structure Bad (H : ℕ) (A : Finset ℕ) : Prop where
  size : A.card = H + 1
  pos : ∀ a ∈ A, 0 < a
  small : ∀ a ∈ A, ∀ b ∈ A, a / Nat.gcd a b ≤ H
  primitive : ∀ q : ℕ, q.Prime → ∃ a ∈ A, ¬ q ∣ a

end GrahamProof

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

/-!
A rigidity lemma for the finite verification of Graham's inequality.
Two positive pairs of the same reduced type near the height limit must
be the very same pair if the two cross ratios have bounded height.
-/
namespace GrahamPairs

/-- Unequal factors of a square straddle its square root by a large amount. -/
lemma long_factor {x y t : ℕ} (h : x * y = t ^ 2) (ht : 0 < t) (hy : t < y) :
    t < (y - t) ^ 2 := by
  have hx : x < t := by
    by_contra! h'
    nlinarith [Nat.mul_le_mul_right y h']
  obtain ⟨j, hj⟩ := Nat.exists_eq_add_of_le hx.le
  obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le hy.le
  have hjp : 0 < j := by omega
  have hkp : 0 < k := by omega
  have he : t * k = t * j + j * k := by
    have h1 := congrArg (fun z : ℕ => x * z) hk
    have h2 := congrArg (fun z : ℕ => t * z) hj
    have h3 := congrArg (fun z : ℕ => z * k) hj
    linarith
  have hjk : j < k := by
    by_contra! h'
    linarith [Nat.mul_le_mul_left t h', Nat.mul_pos hjp hkp]
  have hu : t ≤ j * k := by
    linarith [Nat.mul_le_mul_left t (show j + 1 ≤ k by omega)]
  have hd : y - t = k := by omega
  rw [hd, pow_two]
  exact hu.trans_lt (Nat.mul_lt_mul_of_pos_right hjk hkp)

/-- The upper bound on both factors forces equality in a short interval. -/
lemma short_square {x y t g : ℕ} (ht : 0 < t) (h : x * y = t ^ 2)
    (hx : x ≤ t + g) (hy : y ≤ t + g) (hg : g ^ 2 ≤ t) :
    x = t ∧ y = t := by
  have small (u v : ℕ) (huv : u * v = t ^ 2) (hv : v ≤ t + g) : v ≤ t := by
    by_contra! h'
    have hlt := long_factor huv ht h'
    exact hlt.not_ge ((Nat.pow_le_pow_left (show v - t ≤ g by omega) 2).trans hg)
  have xle := small y x (by rw [mul_comm, h]) hx
  have yle := small x y h hy
  constructor
  · by_contra! h'
    linarith [Nat.mul_le_mul_left x yle, Nat.mul_lt_mul_of_pos_right (show x < t by omega) ht]
  · by_contra! h'
    linarith [Nat.mul_le_mul_right y xle, Nat.mul_lt_mul_of_pos_left (show y < t by omega) ht]

/-- A rational equality between products at the height limit has unit scale. -/
lemma product_rigidity {a b x y z w H : ℕ} (hc : a.Coprime b)
    (h : x * y * b ^ 2 = z * w * a ^ 2) (hxy : 0 < x * y)
    (hx : x ≤ H) (hy : y ≤ H) (hh : H ^ 2 < 2 * a ^ 2) :
    x * y = a ^ 2 := by
  have hdvd : a ^ 2 ∣ x * y * b ^ 2 := by
    rw [h]
    exact dvd_mul_left _ _
  apply Nat.eq_of_dvd_of_lt_two_mul hxy.ne' ((hc.pow 2 2).dvd_of_dvd_mul_right hdvd)
  exact lt_of_le_of_lt (Nat.mul_le_mul hx hy) (by simpa only [pow_two] using hh)

/-- The reduced numerator and denominator of a ratio are both bounded by H. -/
def Height (H x y : ℕ) : Prop :=
  x / x.gcd y ≤ H ∧ y / x.gcd y ≤ H

lemma reduced {H x y : ℕ} (hx : 0 < x) (hy : 0 < y) (h : Height H x y) :
    ∃ X Y : ℕ, 0 < X ∧ 0 < Y ∧ X ≤ H ∧ Y ≤ H ∧ X * y = Y * x := by
  have h1 := Nat.div_mul_cancel (Nat.gcd_dvd_left x y)
  have h2 := Nat.div_mul_cancel (Nat.gcd_dvd_right x y)
  refine ⟨x / x.gcd y, y / x.gcd y, ?_, ?_, h.1, h.2, ?_⟩
  · exact Nat.pos_of_mul_pos_right (by rw [h1]; exact hx)
  · exact Nat.pos_of_mul_pos_right (by rw [h2]; exact hy)
  · calc
      _ = (x / x.gcd y) * ((y / x.gcd y) * x.gcd y) := by rw [h2]
      _ = (y / x.gcd y) * ((x / x.gcd y) * x.gcd y) := by ring
      _ = _ := by rw [h1]

/-- Rigidity of two copies (ad,bd) and (ae,be), permitting a or b to equal H.
The hypotheses here are exactly the two short-square tests and the cross heights. -/
theorem no_repeated_type {a b d e H g : ℕ} (ha : 0 < a) (hb : 0 < b)
    (hd : 0 < d) (he : 0 < e) (hc : a.Coprime b)
    (hga : g ^ 2 ≤ a) (hgb : g ^ 2 ≤ b) (hHa : H ≤ a + g) (hHb : H ≤ b + g)
    (hha : H ^ 2 < 2 * a ^ 2) (hhb : H ^ 2 < 2 * b ^ 2)
    (hp : Height H (a*d) (b*e)) (hq : Height H (a*e) (b*d)) :
    d = e := by
  obtain ⟨x,z,hx,hz,hxH,hzH,h1⟩ := reduced (Nat.mul_pos ha hd) (Nat.mul_pos hb he) hp
  obtain ⟨y,w,hy,hw,hyH,hwH,h2⟩ := reduced (Nat.mul_pos ha he) (Nat.mul_pos hb hd) hq
  have hpq : x * y * b ^ 2 = z * w * a ^ 2 := by
    apply Nat.eq_of_mul_eq_mul_right (Nat.mul_pos hd he)
    calc
      _ = (x * (b*e)) * (y * (b*d)) := by ring
      _ = _ := by rw [h1, h2]; ring
  have hab := product_rigidity hc hpq (Nat.mul_pos hx hy) hxH hyH hha
  have hba := product_rigidity hc.symm hpq.symm (Nat.mul_pos hz hw) hzH hwH hhb
  have hxa := (short_square ha hab (hxH.trans hHa) (hyH.trans hHa) hga).1
  have hzb := (short_square hb hba (hzH.trans hHb) (hwH.trans hHb) hgb).1
  rw [hxa, hzb] at h1
  apply Nat.eq_of_mul_eq_mul_left (Nat.mul_pos ha hb)
  calc
    _ = b * (a * d) := by ring
    _ = _ := by rw [← h1]; ring

end GrahamPairs

/-!
Certificate checker for the short-prime criterion. Only the natural numbers in
the tickets are supplied by the search. The soundness proof works for arbitrary
input, including corrupt or out-of-order data. All large reductions are checked
by the Lean kernel.
-/

namespace PrimeWindows

/-- A sufficient prime window. The last conjunct excludes all small divisors. -/
def Good (H : Nat) : Prop :=
  ∃ p : Nat, H < p ∧ p ≤ 2 * H + 1 ∧ (2 * H - p)^2 ≤ p - H ∧
    H * H < 2 * (p - H) * (p - H) ∧ 1 < p ∧
    ∀ d : Nat, 1 < d → d * d ≤ p → ¬ d ∣ p

/-- Half-open intervals facilitate concatenation. -/
def Range (l r : Nat) : Prop := ∀ H, l ≤ H → H < r → Good H

theorem merge {l m r : Nat} (h : Range l m) (g : Range m r) : Range l r := by
  intro H hlo hhi
  by_cases e : H < m
  · exact h H hlo e
  · exact g H (Nat.le_of_not_gt e) hhi

def divs (s len M : Nat) : Prop := ∀ i, s < i → i ≤ s + len → i ∣ M

def fac : Nat → Nat → Nat
  | 0, s => s + 1
  | n+1, s => fac n s * fac n (s + 2^n)

theorem divs_combine {s u v x y : Nat} (h : divs s u x) (h' : divs (s+u) v y) :
    divs s (u+v) (x*y) := by
  intro i hi hj
  by_cases hle : i ≤ s + u
  · exact Nat.dvd_trans (h i hi hle) (Nat.dvd_mul_right _ _)
  · exact Nat.dvd_trans (h' i (Nat.lt_of_not_ge hle) (by omega)) (Nat.dvd_mul_left _ _)

theorem fac_spec (n s : Nat) : divs s (2^n) (fac n s) := by
  induction n generalizing s with
  | zero =>
    intro i hi hj
    have he : i = s+1 := by simp at hj; omega
    rw [he, fac]
  | succ n ih =>
    rw [Nat.pow_succ, Nat.mul_two, fac]
    exact divs_combine (ih s) (ih _)

theorem fac_ticket (n s M : Nat) (h : fac n s = M) : divs s (2^n) M :=
  h ▸ fac_spec n s

def accepts (cap p r : Nat) : Bool :=
  let h := r - 1
  1 < p && p ≤ cap*cap && h < p && (2*h - p)^2 ≤ p-h && h*h < 2*(p-h)*(p-h)

/-- A ticket encodes a list of 43-bit candidates in little-endian order.
For each leaf we check the endpoint immediately before half the next candidate.
The final endpoint comes from the caller. Zero signals failure. -/
def scan (cap : Nat) : Nat → Nat → Nat → Nat
  | 0, data, r =>
    let p := data % 8796093022208
    if accepts cap p r then p else 0
  | n+1, data, r =>
    let s := 2^(43*2^n)
    let tail := data / s
    scan cap n (data % s) ((tail % 8796093022208)/2) * scan cap n tail r

theorem scan_sound (cap n data r H : Nat) (hp : 0 < scan cap n data r)
    (hl : data % 8796093022208 / 2 ≤ H) (hr : H < r) :
    ∃ p : Nat, H < p ∧ p ≤ 2 * H + 1 ∧ (2 * H - p)^2 ≤ p - H ∧
    H * H < 2 * (p - H) * (p - H) ∧ 1 < p ∧ p ≤ cap * cap ∧ p ∣ scan cap n data r := by
  induction n generalizing data r with
  | zero =>
    let p := data % 8796093022208
    have hp' : scan cap 0 data r = if accepts cap p r then p else 0 := rfl
    rw [hp'] at hp ⊢
    have hok : accepts cap p r = true := by
      apply Classical.byContradiction
      intro h
      rw [if_neg h] at hp
      exact Nat.lt_irrefl _ hp
    rw [if_pos hok]
    simp only [accepts, Bool.and_eq_true, decide_eq_true_eq] at hok
    obtain ⟨⟨⟨⟨h1,hcap⟩,h2⟩,h3⟩,h4⟩ := hok
    have hH : H ≤ r-1 := by omega
    have hdiff : p - (r-1) ≤ p - H := by omega
    have hb : p ≤ 2 * H + 1 := by change p/2 ≤ H at hl; omega
    refine ⟨p, by omega, hb, ?_, ?_, h1, hcap, Nat.dvd_refl _⟩
    · exact Nat.le_trans (Nat.pow_le_pow_left (by omega : 2*H - p ≤ 2*(r-1)-p) 2)
        (Nat.le_trans h3 hdiff)
    · exact Nat.lt_of_le_of_lt (Nat.mul_le_mul hH hH)
        (Nat.lt_of_lt_of_le h4 (Nat.mul_le_mul (Nat.mul_le_mul_left _ hdiff) hdiff))
  | succ n ih =>
    let s := 2^(43*2^n)
    let t := data/s
    let m := t % 8796093022208 / 2
    have he : scan cap (n+1) data r = scan cap n (data % s) m * scan cap n t r := rfl
    rw [he] at hp ⊢
    by_cases hlt : H < m
    · have hd : 8796093022208 ∣ s := by
        change 2^43 ∣ 2^(43*2^n)
        exact Nat.pow_dvd_pow 2 (by have := Nat.two_pow_pos n; omega)
      obtain ⟨p,h1,h2,h3,h4,h5,h6,h7⟩ := ih (data % s) m (Nat.pos_of_mul_pos_right hp)
        (by rwa [Nat.mod_mod_of_dvd _ hd]) hlt
      exact ⟨p,h1,h2,h3,h4,h5,h6,Nat.dvd_trans h7 (Nat.dvd_mul_right _ _)⟩
    · obtain ⟨p,h1,h2,h3,h4,h5,h6,h7⟩ := ih t r (Nat.pos_of_mul_pos_left hp)
        (Nat.le_of_not_gt hlt) hr
      exact ⟨p,h1,h2,h3,h4,h5,h6,Nat.dvd_trans h7 (Nat.dvd_mul_left _ _)⟩

/-- GCD with one common multiple tests the entire block at once. -/
theorem ticket (cap n data l r M : Nat) (hd : divs 0 cap M) (hm : 1 < M)
    (hl : data % 8796093022208 / 2 ≤ l) (hg : Nat.gcd (scan cap n data r) M = 1) :
    Range l r := by
  intro H hL hR
  have hp : 0 < scan cap n data r := by
    apply Nat.pos_of_ne_zero
    intro he
    rw [he, Nat.gcd_zero_left] at hg
    omega
  obtain ⟨p,h1,h2,h3,h4,h5,h6,h7⟩ :=
    scan_sound cap n data r H hp (Nat.le_trans hl hL) hR
  refine ⟨p,h1,h2,h3,h4,h5,?_⟩
  intro d hbig hsq hdvd
  have hdcap : d ≤ cap := Nat.mul_self_le_mul_self_iff.mp (Nat.le_trans hsq h6)
  have hdm : d ∣ M := hd d (by omega) (by omega)
  have dh := Nat.dvd_gcd (Nat.dvd_trans hdvd h7) hdm
  rw [hg, Nat.dvd_one] at dh
  omega

end PrimeWindows

namespace GrahamProof
open GrahamPairs

/-- An unequal factorization supplies a factor above its square root. -/
theorem larger_factor {x y t H : ℕ} (h : x * y = t^2) (hx : x ≤ H) (hy : y ≤ H)
    (hne : x ≠ t) : ∃ v, t < v ∧ v ≤ H ∧ v ∣ t^2 := by
  rw [← h]
  by_cases ht : t < x
  · exact ⟨x, ht, hx, dvd_mul_right _ _⟩
  have hlt : x < t := by omega
  have hyt : t < y := by
    by_contra! ht'
    have hs := Nat.mul_lt_mul_of_pos_right hlt (show 0 < t by omega)
    nlinarith [Nat.mul_le_mul_left x ht']
  exact ⟨y, hyt, hy, dvd_mul_left _ _⟩

/-- A repeated type produces an unequal square split and forces its companion
to divide an element of A. This works even if no short-interval bound applies. -/
theorem obstruction {H p : ℕ} {A : Finset ℕ} (h : Bad H A)
    (hp : p.Prime) (hlo : H < p) (hhi : p ≤ 2 * H + 1)
    (hnear : H * H < 2 * (p - H) * (p - H)) :
    ∃ t v : ℕ, p - H ≤ t ∧ t < v ∧ v ≤ H ∧ v ∣ t^2 ∧ ∃ z ∈ A, p - t ∣ z := by
  obtain ⟨a,b,d,e,ha,hb,hd,he,haH,hbH,hab,hcop,hde,had,hbd,hae,hbe⟩ :=
    repeated_type h hp hlo hhi
  have hheight : ∀ x ∈ A, ∀ y ∈ A, Height H x y :=
    fun x hx y hy => ⟨h.small x hx y hy, rs_right_le h hx hy⟩
  obtain ⟨x,z,hx,hz,hxH,hzH,h1⟩ :=
    reduced (Nat.mul_pos ha hd) (Nat.mul_pos hb he) (hheight _ had _ hbe)
  obtain ⟨y,w,hy,hw,hyH,hwH,h2⟩ :=
    reduced (Nat.mul_pos ha he) (Nat.mul_pos hb hd) (hheight _ hae _ hbd)
  have hcross : x * y * b^2 = z * w * a^2 := by
    apply Nat.eq_of_mul_eq_mul_right (Nat.mul_pos hd he)
    calc
      _ = (x * (b*e)) * (y * (b*d)) := by ring
      _ = _ := by rw [h1,h2]; ring
  have sqbound (u : ℕ) (hu : p - H ≤ u) : H^2 < 2 * u^2 := by
    simpa only [pow_two, mul_assoc] using
      hnear.trans_le (Nat.mul_le_mul (Nat.mul_le_mul_left _ hu) hu)
  have hxy := product_rigidity hcop hcross (Nat.mul_pos hx hy) hxH hyH (sqbound a (by omega))
  have hzw := product_rigidity hcop.symm hcross.symm (Nat.mul_pos hz hw) hzH hwH
    (sqbound b (by omega))
  by_cases hxa : x = a
  · have hzb : z ≠ b := by
      intro hzb
      rw [hxa,hzb] at h1
      apply hde
      apply Nat.eq_of_mul_eq_mul_left (Nat.mul_pos ha hb)
      calc
        _ = b * (a * d) := by ring
        _ = _ := by rw [← h1]; ring
    obtain ⟨v,ht,hv,hdiv⟩ := larger_factor hzw hzH hwH hzb
    exact ⟨b,v,by omega,ht,hv,hdiv,a*d,had,by rw [show p-b=a by omega]; exact dvd_mul_right _ _⟩
  · obtain ⟨v,ht,hv,hdiv⟩ := larger_factor hxy hxH hyH hxa
    exact ⟨a,v,by omega,ht,hv,hdiv,b*d,hbd,by rw [show p-a=b by omega]; exact dvd_mul_right _ _⟩

theorem graham_window {H : ℕ} (hH : 0 < H) (good : PrimeWindows.Good H) : Claim H := by
  obtain ⟨p,hlo,hhi,hsq,hnear,hp1,hp2⟩ := good
  have hp : p.Prime := by
    by_contra hn
    have hmf := Nat.minFac_prime (show p ≠ 1 by omega)
    exact hp2 p.minFac hmf.one_lt (by rw [← pow_two]; exact Nat.minFac_sq_le_self (by omega) hn)
      (Nat.minFac_dvd _)
  by_contra hfail
  obtain ⟨A,h⟩ := normalize hH hfail
  obtain ⟨t,v,ht,htv,hv,hd,_⟩ := obstruction h hp hlo hhi hnear
  have he : (t^2 / v) * v = t^2 := Nat.div_mul_cancel hd
  have hlt := long_factor he (by omega) htv
  exact hlt.not_ge ((Nat.pow_le_pow_left (by omega : v - t ≤ 2*H-p) 2).trans (hsq.trans ht))

private theorem check_small :
    ∀ i j : Fin 12, (51+i.val < 51+j.val) → ¬ 51+j.val ∣ (51+i.val)^2 := by
  decide +kernel

private theorem check_large :
    ∀ i j : Fin 32, (648+i.val < 648+j.val) → (648+j.val ∣ (648+i.val)^2) →
      648+i.val = 650 := by
  decide +kernel

theorem graham_61_62 {H : ℕ} (hl : 61 ≤ H) (hu : H ≤ 62) : Claim H := by
  by_contra hfail
  obtain ⟨A,h⟩ := normalize (by omega) hfail
  have hnear : H * H < 2 * (113 - H) * (113 - H) := by
    have h1 : 51 ≤ 113-H := by omega
    exact lt_of_le_of_lt (Nat.mul_le_mul hu hu)
      (lt_of_lt_of_le (by decide : 62*62 < 2*51*51)
        (Nat.mul_le_mul (Nat.mul_le_mul_left _ h1) h1))
  obtain ⟨t,v,ht,htv,hv,hd,_⟩ :=
    obstruction h (by decide +kernel : Nat.Prime 113) (by omega) (by omega) hnear
  have test := check_small ⟨t-51,by omega⟩ ⟨v-51,by omega⟩
  simp only [show 51+(t-51)=t by omega, show 51+(v-51)=v by omega] at test
  exact test htv hd

theorem graham_677_679 {H : ℕ} (hl : 677 ≤ H) (hu : H ≤ 679) : Claim H := by
  by_contra hfail
  obtain ⟨A,h⟩ := normalize (by omega) hfail
  have hnear : H * H < 2 * (1327 - H) * (1327 - H) := by
    have h1 : 648 ≤ 1327-H := by omega
    exact lt_of_le_of_lt (Nat.mul_le_mul hu hu)
      (lt_of_lt_of_le (by decide : 679*679 < 2*648*648)
        (Nat.mul_le_mul (Nat.mul_le_mul_left _ h1) h1))
  obtain ⟨t,v,ht,htv,hv,hd,z,hz,hdiv⟩ :=
    obstruction h (by decide +kernel : Nat.Prime 1327) (by omega) (by omega) hnear
  have test := check_large ⟨t-648,by omega⟩ ⟨v-648,by omega⟩
  simp only [show 648+(t-648)=t by omega, show 648+(v-648)=v by omega] at test
  rw [test htv hd] at hdiv
  exact forbidden h (by decide +kernel : Nat.Prime 677) hl (by omega) z hz hdiv

/-- Convert any three half-open prime ranges to the original finite-set result. -/
theorem graham_cover {U : ℕ} (r₁ : PrimeWindows.Range 1 61)
    (r₂ : PrimeWindows.Range 63 677) (r₃ : PrimeWindows.Range 680 U)
    (n : ℕ) (hn : 2 ≤ n) (hU : n ≤ U) (A : Finset ℕ) (hA : A.card = n)
    (hpos : ∀ a ∈ A, 0 < a) :
    ∃ a ∈ A, ∃ b ∈ A, a ≠ b ∧ n ≤ a / Nat.gcd a b := by
  obtain ⟨H,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show n ≠ 0 by omega)
  have claim : Claim H := by
    by_cases h : H < 61
    · exact graham_window (by omega) (r₁ H (by omega) h)
    by_cases h1 : H < 63
    · exact graham_61_62 (by omega) (by omega)
    by_cases h2 : H < 677
    · exact graham_window (by omega) (r₂ H (by omega) h2)
    by_cases h3 : H < 680
    · exact graham_677_679 (by omega) (by omega)
    exact graham_window (by omega) (r₃ H (by omega) (by omega))
  exact claim A hA hpos

end GrahamProof

namespace PrimeWindows
namespace Short0
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 1 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 2 common := fac_spec 1 0
def data0 : Nat := 0x3
theorem check0 : Range 1 2 :=
  ticket 2 0 data0 1 2 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1 2 := check0
end Short0
end PrimeWindows

namespace PrimeWindows
namespace Short1
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 2 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 4 common := fac_spec 2 0
def data0 : Nat := 0x380000000005
theorem check0 : Range 2 5 :=
  ticket 4 1 data0 2 5 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0xb
theorem check1 : Range 5 7 :=
  ticket 4 0 data1 5 7 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2 7 := (merge check0 check1)
end Short1
end PrimeWindows

namespace PrimeWindows
namespace Short2
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 3 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 8 common := fac_spec 3 0
def data0 : Nat := 0x5600000000094000000000f8000000001d0000000002e0000000004c00000000088000000000d
theorem check0 : Range 7 23 :=
  ticket 8 3 data0 7 23 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x1a8000000002f
theorem check1 : Range 23 29 :=
  ticket 8 1 data1 23 29 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := 0x3b
theorem check2 : Range 29 32 :=
  ticket 8 0 data2 29 32 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 7 32 := (merge (merge check0 check1) check2)
end Short2
end PrimeWindows

namespace PrimeWindows
namespace Short3
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 4 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 16 common := fac_spec 4 0
def data0 : Nat := 0xce00000000184000000002c800000000530000000009e0000000012400000000218000000003d
theorem check0 : Range 32 54 :=
  ticket 16 3 data0 32 54 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x388000000006d
theorem check1 : Range 54 61 :=
  ticket 16 1 data1 54 61 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 32 61 := (merge check0 check1)
end Short3
end PrimeWindows

namespace PrimeWindows
namespace Short4
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 4 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 16 common := fac_spec 4 0
def data0 : Nat := 0x16a000000002b400000000538000000009d0000000012a0000000022c00000000448000000007f
theorem check0 : Range 63 96 :=
  ticket 16 3 data0 63 96 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x1be0000000034c0000000063800000000c1
theorem check1 : Range 96 116 :=
  ticket 16 2 data1 96 116 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := 0x78800000000e9
theorem check2 : Range 116 125 :=
  ticket 16 1 data2 116 125 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := 0xfb
theorem check3 : Range 125 128 :=
  ticket 16 0 data3 125 128 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 63 128 := (merge (merge check0 check1) (merge check2 check3))
end Short4
end PrimeWindows

namespace PrimeWindows
namespace Short5
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 6 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 64 common := fac_spec 6 0
def data0 : Nat := 0xa360000000140c0000000275800000004d500000000982000000012a4000000024980000000481000000008d200000001154000000021f800000004270000000081e00000000ff400000001f2800000003d10000000077200000000e8400000001c580000000377000000006e200000000d6c00000001a38000000033d0000000065200000000c4c0000000182800000002f9000000005ce00000000b5c0000000162800000002b30000000054a00000000a54000000014380000000277000000004d60000000096400000001258000000023b0000000045a000000008740000000105800000001fd000000003d60000000077c00000000e7800000001c1000000003620000000069400000000cc800000001910000000030a000000005d400000000b38000000015d000000002a20000000052c000000009e800000001330000000024a0000000046c000000008780000000101
theorem check0 : Range 128 663 :=
  ticket 64 6 data0 128 663 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x52f
theorem check1 : Range 663 677 :=
  ticket 64 0 data1 663 677 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 128 677 := (merge check0 check1)
end Short5
end PrimeWindows

namespace PrimeWindows
namespace Short6
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 6 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 64 common := fac_spec 6 0
def data0 : Nat := 0x198e00000003274000000064180000000c5b000000018620000000304400000005f480000000bc30000000173600000002e3400000005b280000000b3f0000000163600000002bcc000000056780000000aab0000000150a0000000298c000000051e80000000a21000000013fa000000027ac00000004e3800000009ad0000000131e000000025ac00000004a4800000009250000000120a000000023840000000461800000008a500000001106000000021c40000000429800000008330000000102a00000001fdc00000003ed800000007bb00000000f3e00000001e3400000003bc8000000076100000000e8a00000001c9c0000000389800000006f700000000db200000001aec00000003508000000068300000000cca0000000193400000003178000000061700000000bf60000000179c00000002e7800000005b300000000b320000000160400000002b280000000551
theorem check0 : Range 680 1656 :=
  ticket 64 6 data0 680 1656 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x1e8600000003c5c000000077780000000ec300000001d36000000039d4000000072580000000e2700000001bfe0000000375400000006d580000000d8100000001aaa000000034f4000000068980000000cf1
theorem check1 : Range 1656 1973 :=
  ticket 64 4 data1 1656 1973 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := 0x1fd200000003eec00000007ca80000000f6b
theorem check2 : Range 1973 2048 :=
  ticket 64 2 data2 1973 2048 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 680 2048 := (merge (merge check0 check1) check2)
end Short6
end PrimeWindows

namespace PrimeWindows
namespace Middle
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 11 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 2048 common := fac_spec 11 0
def data0 : Nat := 0x41c876000008380e40000106e1d8000020d8330000041a862000008340d400001066168000020c8330000041886a000008300fc0000105e1f8000020b843000004168ae0000082c15400001056268000020a8470000041487e000008280dc0000104e1a8000020982d00000412856000008240bc000010461380000208823000004108460000082007c0000103e128000020782f0000040e87e0000081c10400001036268000020684b0000040c88e0000081812c0000102e25800002058530000040a8be000008141cc00001026458000020488f000004089320000081029c0000101e5f800002038bd000004069ae0000080c39c0000101676800002028eb000004049f2000008083dc0000100e7b8000020190100000402a0a0000080442400001006868000020091700000400a4e000008004d400000ffea0800001ff963000003feace000007fc5a400000ff6b9800001fe97d000003fcb1a000007f86ec00000feef1800001fd9e7000003fabfa000007f480c00000fe703800001fca1d000003f8c4a000007f092400000fdf29800001fba5b000003f6cda000007ec9dc00000fd742800001faa8f000003f4d4e000007e8b3400000fcf72800001f9afb000003f2e16000007e4c4c00000fc79b800001f8b45000003f0ea2000007e0dcc00000fbfc3800001f7b93000003eef46000007dcedc00000fb7e3800001f6bd7000003ecfc6000007d8fcc00000fb009800001f5c23000003eb06a000007d511400000fa82a800001f4c65000003e9102000007d123c00000fa055800001f3ccf000003e71e2000007cd41c00000f9894800001f2d3f000003e52fa000007c963c00000f90d2800001f1db5000003e3392000007c579c00000f88fd800001f0e0d000003e1452000007c191400000f812a800001efe7d000003df546000007bdaec00000f7968800001eeee7000003dd612000007b9cac00000f71a3800001edf81000003db73a000007b5f2400000f69f0800001ed021000003d9882000007b216400000f623a800001ec0a1000003d7972000007ae38400000f5a86800001eb131000003d5ade000007aa64400000f52d6800001ea1cf000003d3bd6000007a683c00000f4b1d800001e9265000003d1d26000007a2abc00000f436a800001e82f7000003cfe260000079ecc400000f3baf800001e7381000003cdf460000079aef400000f33f0800001e6401000003cc04a0000079716400000f2c4b800001e54cd000003ca1da0000079342c00000f24a4800001e456d000003c831a0000078f6ac00000f1ce6800001e35fb000003c64420000078b92400000f1536800001e2695000003c459a00000787bbc00000f0d8e800001e1745000003c26d200000783e8c00000f05eb800001e080b000003c085a0000078014c00000efe3d800001df89d000003be9820000077c38c00000ef687800001de937000003bcabe0000077863c00000eeeda800001dd9d9000003bac0a0000077490400000ee733800001dca9d000003b8da200000770be400000edf90800001dbb5f000003b6f0e0000076cebc00000ed7ec800001dac07000003b50ae0000076920400000ed056800001d9ce9000003b322a000007654fc00000ec8b8800001d8db3000003b13e6000007618c400000ec135800001d7ea1000003af5aa0000075dc0400000eb99d800001d6f71000003ad74600000759f8c00000eb20b800001d6047000003ab90e000007562d400000eaa70800001d5127000003a9aae0000075262400000ea2db800001d41f7000003a7c6e0000074ea2c00000e9b6d800001d3309000003a5e720000074adb400000e93d2800001d23ed000003a40560000074716c00000e8c47800001d14c7000003a2202000007434ec00000e84b8800001d05a9000003a03ba0000073f84400000e7d2e800001cf6930000039e5b20000073bc4c00000e75a3800001ce77f0000039c76600000737fa400000e6e13800001cd8630000039a95a0000073439c00000e66ac800001cc99f00000398bd2000007308a400000e5f2f800001cbaa300000396dbe0000072cc9400000e57b2800001caba500000394fbe000007290c400000e5034800001c9ca5000003931be0000072547400000e48b2800001c8d9f000003913c60000072187400000e4131800001c7ea50000038f5c60000071dcf400000e39bd800001c6fbd0000038d8060000071a10400000e3243800001c60c30000038ba060000071650c00000e2aca800001c51e100000389c4a000007129cc00000e2359800001c430b00000387ea20000070ee9c00000e1bf3800001c342f000003860fe0000070b31400000e1488800001c255900000384346000007077ac00000e0d18800001c1695000003825e200000703d5400000e05ce800001c07e3000003808760000070026400000dfe6f800001bf9350000037eb12000006fc73400000df70a800001bea610000037cd4a000006f8bac00000def99800001bdb8f0000037afb6000006f508c00000de83a800001bccc50000037923a000006f15a400000de0da800001bbdfd000003774b2000006edab400000dd97b800001baf430000037571e000006e9fa400000dd229800001ba0b100000373a26000006e661400000dcaee800001b923500000371d4a000006e2bbc00000dc39e800001b839f0000036ffd6000006df0e400000dbc4a800001b74e10000036e266000006db5fc00000db4eb800001b66250000036c4ea000006d7b0c00000dad8c800001b57770000036a78a000006d406c00000da636800001b48c700000368a6a000006d067c00000d9ef9800001b3a4500000366d2e000006ccbbc00000d97a6800001b2ba300000364ffa000006c91f400000d9071800001b1d3900000363316000006c577400000d891d800001b0e93000003615e2000006c1d2400000d81d4800001b00010000035f8d2000006be36400000d7a99800001af1890000035dbce000006ba96400000d7361800001ae3270000035bf46000006b702c00000d6c34800001ad4c30000035a266000006b365c00000d6502800001ac6690000035858e000006afc9c00000d5dc2800001ab7e300000356882000006ac29400000d5687800001aa97100000354baa000006a88d400000d4f49800001a9af100000352e9a000006a4eb400000d4805800001a8c670000035118e000006a149400000d40c7800001a7e1d0000034f50a0000069db9400000d39a4800001a6fb30000034d8760000069a28c00000d3283800001a61670000034bb9e000006968d400000d2b4b800001a52fb00000349ece00000692f2c00000d241f800001a44a90000034821e0000068f5cc00000d1cf9800001a3665000003465d60000068bd4400000d15d9800001a282300000344912000006883fc00000d0eb1800001a19cb00000342cbe00000684b1400000d079c800001a0baf00000341032000006812a400000d00898000019fd7b0000033f3ca0000067d95400000cf9698000019ef530000033d77e0000067a0a400000cf2578000019e11b0000033bb06000006767d400000ceb2e8000019d2d900000339eae00000672f3400000ce41e8000019c4c5000003382660000066f67c00000cdd068000019b67f0000033660e0000066bdd400000cd5f68000019a85d000003349a20000066853400000ccedc80000199a4b00000332db600000664d3c00000cc7e880000198c4f0000033117e000006614ec00000cc0d780000197e1f0000032f52a0000065dc1400000cb9c0800001970050000032d9020000065a3f400000cb2c1800001961f90000032bcea00000656bb400000cabbc8000019540f0000032a12a0000065341c00000ca4c780000194603000003285320000064fc4c00000c9dc58000019380b000003269060000064c3e400000c96b7800001929e900000324cbe00000648b6c00000c8fab80000191bd90000032309e0000064534400000c88a780000190dcb000003214a600000641b4c00000c81a58000018ffd10000031f8a60000063e34400000c7aa68000018f1cf0000031dca20000063ab4c00000c73a78000018e3d70000031c0be0000063742c00000c6cc38000018d6030000031a51600000633c2c00000c65c48000018c8110000031893a0000063046400000c5eca8000018ba1100000316d1e0000062cc3c00000c57d18000018ac2b0000031515e000006294bc00000c50d880000189e3b0000031359a00000625d7400000c4a048000018909100000311a260000062264c00000c4310800001882b10000030fe720000061eefc00000c3c20800001874c90000030e29a0000061b78400000c353c800001866fd0000030c70a0000061802c00000c2e49800001859510000030abaa0000061496c00000c279680000184bb30000030906e000006112f400000c20a280000183dcf000003074ae0000060db7c00000c19b580000182ffb000003059020000060a42400000c12ea8000018226900000303e0200000606e7400000c0c18800001814b9000003022a60000060378400000c0542800001807190000030076a0000060010400000bfe798000017f981000002fec1e000005fca8c00000bf7998000017ebcd000002fd0b6000005f93b400000bf0c18000017de17000002fb582000005f5d9c00000be9fa8000017d085000002f9a52000005f26dc00000be3238000017c2db000002f7efe000005ef06400000bdc5a8000017b559000002f63de000005eba1c00000bd58e8000017a7b1000002f48b6000005e83bc00000bcec580000179a1d000002f2d7a000005e4d4c00000bc7f880000178c97000002f1266000005e173400000bc13380000177f13000002ef74e000005de0fc00000bba6f80000177191000002edc66000005dab2c00000bb3b380000176405000002ec162000005d754400000bacf38000017567f000002ea642000005d3ee400000ba629800001748ef000002e8b66000005d097c00000b9f7e80000173baf000002e7096000005cd3bc00000b98c580000172e41000002e55d2000005c9e2400000b9220800001720ed000002e3b22000005c68ac00000b8b6580000171383000002e2046000005c33cc00000b84c98000017065f000002e05fa000005bfe7400000b7e218000016f8f1000002deb52000005bc93c00000b77778000016eb95000002dd09a000005b93f400000b70cf8000016de49000002db5f6000005b5e6c00000b6a268000016d0f3000002d9b2a000005b28fc00000b63728000016c397000002d80ae000005af3ec00000b5cce8000016b643000002d65de000005abe6c00000b56208000016a8ed000002d4b2e000005a88fc00000b4f7280000169b8b000002d30b2000005a541400000b48e480000168e77000002d1642000005a1f1c00000b423a8000016812d000002cfba60000059e9f400000b3b94800001673d7000002ce12a0000059b54400000b3502800001666af000002cc6d2000005980c400000b2e7b800001659af000002cacb600000594c1c00000b27e280000164c6f000002c9236000005917f400000b215b80000163f63000002c78320000058e33400000b1ac580000163241000002c5df20000058aec400000b14318000016251b000002c43ca00000587a4c00000b0daa8000016180d000002c2976000005845c400000b071580000160adb000002c0f1e000005811ac00000b00938000015fdd9000002bf5260000057dd2400000afa048000015f0cb000002bdafa0000057a8bc00000af3768000015e3ad000002bc0c60000057746c00000aecef8000015d6b7000002ba6da000005740c400000ae6728000015c9af000002b8cce00000570c9400000adfed8000015bc93000002b72960000056d82400000ad9638000015af9d000002b58aa0000056a43400000ad2e28000015a2a3000002b3ec20000056707c00000acc79800001595b1000002b24ee00000563cbc00000ac5fb800001588af000002b0aea000005608cc00000abf8080000157bc1000002af1120000055d52400000ab90580000156ec9000002ad71e0000055a13400000ab29c80000156205000002abd9e00000556e2c00000aac2b80000155525000002aa3e200000553aec00000aa5bc80000154841000002a8a220000055073c00000a9f4a80000153b65000002a70660000054d42400000a98e780000152ed3000002a57520000054a1cc00000a929980000152203000002a3d9600000546e8c00000a8c3f80000151541000002a242200000543b5400000a85d98000015087b000002a0a820000054082400000a7f678000014fb9d0000029f0ce0000053d4ac00000a78fd8000014eec10000029d7120000053a15400000a728e8000014e1e30000029bda200000536e7c00000a6c348000014d5410000029a41600000533b7c00000a65e18000014c8a900000298af20000053090c00000a5f8f8000014bbef000002971720000052d64400000a596b8000014afc10000029592a0000052a58400000a53208000014a30b00000293fae0000052729c00000a4cc380000149657000002926520000052400c00000a466a800001489b500000290d0200000520d4400000a400f80000147d070000028f3be0000051dabc00000a39c18000014705f0000028da6e0000051a84400000a3377800001463d10000028c14a000005175ec00000a2d28800001457230000028a7f20000051434c00000a26d580000144a8700000288ee6000005111b400000a20a180000143e15000002875d60000050df7400000a1a5f800001431a700000285cfa0000050ad5400000a141780000142507000002843ba00000507acc00000a0dd08000014187700000282aa2000005048b400000a078580000140be10000028116e0000050166400000a013c8000013ff550000027f866000004fe43c000009faf48000013f2d30000027df5a000004fb254000009f4c48000013e6670000027c686000004f80c4000009ee898000013d9f30000027adaa000004f4ecc000009e84a8000013cd8700000279506000004f1d8c000009e22b8000013c13b00000277c5a000004eec54000009dc028000013b4ed000002763be000004ebb34000009d5e38000013a8af00000274b22000004e89e4000009cfae80000139c3d0000027323e000004e584c000009c98080000139003000002719de000004e2764000009c36b800001383bf00000270142000004df62c000009bd38800001377590000026e87a000004dc51c000009b72180000136b290000026d026000004d93e4000009b0f480000135edb0000026b792000004d630c000009aadb800001352a500000269f2a000004d31ec000009a4b580000134669000002686a6000004d012c0000099e9980000133a2300000266e46000004cd03c000009987c80000132deb000002655aa000004c9f1c0000099260800001321ab00000263d46000004c6e5c0000098c438000013158d0000026252e000004c3ec4000009864e8000013098b00000260cf2000004c0db400000980308000012fd750000025f4c6000004bdd8c0000097a288000012f13f0000025dc5a000004bac7c000009740d8000012e5130000025c412000004b7bdc0000096df58000012d8e90000025abb2000004b4b4c00000967e98000012ccd9000002593ae000004b1b4c00000961eb8000012c0df00000257ba6000004aeb1c0000095bdd8000012b4b500000256352000004aba6c00000955c88000012a89100000254b16000004a8a0c0000094fc880000129c89000002532fa000004a59dc00000949b88000012906b00000251b36000004a2a7400000943d1800001284a70000025034e0000049fa740000093dd7800001278b50000024eb6a0000049cae400000937d980000126cc10000024d38200000499afc00000931dd800001260b90000024bb7200000496b040000092bf4800001254e50000024a40600000493c1c00000926068000012490700000248c1200000490c34000009200d80000123d1b000002474720000048dcdc0000091a1e8000012314b00000245c960000048ad44000009142780000122563000002444d200000487dec0000090e3c8000012198500000242d3e00000484eac000009086380000120dcd0000024159a00000481f3c0000090273800001201ed0000023fdfa0000047effc000008fc818000011f60f0000023e6420000047c09c000008f69f8000011ea530000023cebe0000047918c000008f0cd8000011debd0000023b7ba000004763bc000008eb008000011d3170000023a03e000004734bc000008e5208000011c7470000023889e000004705e4000008df3f8000011bb91000002371760000046d74c000008d9728000011aff100000235a020000046a824000008d3958000011a43d0000023429600000467974000008cdc08000011989900000232b4a00000464b1c000008c7ed80000118ce7000002313e600000461c14000008c208800001181210000022fc6a0000045ed74000008bc35800001175770000022e5120000045becc000008b668800001169fb0000022ce1a00000459074000008b09580000115e3d0000022b6be000004561fc000008aad4800001152bb00000229fbe000004533ec000008a5078000011472100000228862000004505bc0000089f4980000113bc1000002271aa0000044d79c00000899878000011302900000225a8a0000044a97400000893bd8000011249f0000022437a00000447b440000088df68000011190700000222c4600000444cf4000008882980000110d710000022152a00000441eec000008826b800001101f50000021fe560000043f1140000087cae8000010f69f0000021e77a0000043c35400000876f98000010eb0b0000021d04e0000043951400000871448000010dfb70000021b9aa000004367ec0000086b8b8000010d45b0000021a2f200000433a8400000865e58000010c8e900000218c1e00000430cb4000008602d8000010bd790000021753e0000042def40000085a708000010b20300000215e420000042b11400000854ba8000010a6950000021477a000004283740000084f0280000109b350000021311e0000042570400000849718000010900300000211a4e0000042293c00000843ba8000010849f000002103820000041fb940000083e0a800001079390000020ecbe0000041ce9c000008386880000106dfb0000020d6620000041a16400000832bf800001062ad0000020bfba000004174340000082d1b800001057630000020a9320000041470c000008277580000104c1d000002092ae000004119f400000821d6800001040d500000207c3a0000040ed340000081c3f800001035a7000002065d20000040c04c00000816b480000102a9700000204f82000004093ac000008110d80000101f690000020392a000004066fc0000080b7c80000101435000002022ca00000403ab400000805f28000010092100000200caa00000400e640000080067800000ffdff000001ff65a000003fe18c000007fac9800000ff2cf000001fdffe000003fb4dc000007f533800000fe79d000001fc9a6000003f880c000007ef9f800000fdc75000001fb34a000003f5b7c000007ea11800000fd189000001f9d92000003f3034000007e4aa800000fc68b000001f87ba000003f044c000007df28800000fbba9000001f71c2000003ed854000007d9b4800000fb0a7000001f5bba000003eac44000007d427800000fa589000001f457e000003e7fdc000007ce96800000f9a6d000001f2f4a000003e539c000007c914800000f8f7b000001f197a000003e27d4000007c3a9800000f848b000001f038e000003dfc4c000007be2e800000f799d000001eedca000003dd0d4000007b8bb800000f6eb1000001ed7de000003da4ac000007b335800000f63bb000001ec202000003d7914000007adc2800000f58c1000001eac66000003d4dc4000007a85f800000f4dfb000001e9676000003d2274000007a2f1800000f433d000001e8116000003cf7340000079d8b800000f3857000001e6b36000003ccb8c0000079814800000f2d6b000001e557e000003ca01c00000792a7800000f2291000001e3fa6000003c74840000078d32800000f17ab000001e29f2000003c490400000787ca800000f0ce3000001e144e000003c1dcc000007825e800000f022d000001dfefa000003bf3240000077d0b800000ef773000001de97e000003bc83c00000777aa800000eecab000001dd40a000003b9d5c0000077253800000ee1ef000001dbe82000003b72e40000076d0a800000ed775000001da99a000003b486c00000767b5800000eccc9000001d946e000003b1e440000076277800000ec23d000001d7f26000003af3840000075d23800000eb795000001d69c6000003ac8c400000757bf800000eacd3000001d544e000003a9dd40000075264800000ea221000001d3efa000003a732c0000074d0c800000e9779000001d29ae000003a489400000747ba800000e8cc7000001d1436000003a1ddc0000074264800000e8237000001cff220000039f3940000073d1f800000e77a5000001ce9f20000039c94400000737d6800000e6d01000001cd4b600000399f3400000732a2800000e62ab000001cc0160000039757c0000072d61800000e5829000001caafe00000394b640000072825800000e4da3000001c96120000039217400000722dc800000e4311000001c80f20000038f7940000071da5800000e38d3000001c6c760000038ce7c000007187d800000e2e65000001c577e0000038a4cc0000071346800000e23f3000001c42a200000387af40000070e0c800000e1973000001c2d9a000003850ac00000708c2800000e0ef3000001c189a000003826ac000007038b800000e047d000001c03d20000037fd14000006fe54800000dfa05000001beede0000037d384000006f91e800000defa9000001bda120000037aa7c000006f405800000de577000001bc5c60000037811c000006eed3800000ddb09000001bb0d200000375764000006e99d800000dd0c5000001b9c6e00000372e74000006e47e800000dc661000001b8792000003704d4000006df4c800000dbbfb000001b72ca0000036db44000006da1e800000db1a3000001b5e1e0000036b1ec000006d4f0800000da749000001b49760000036889c000006cfc8800000d9d09000001b34ea00000365f6c000006caa0800000d92af000001b204e0000036364c000006c58a800000d8881000001b0bfe00000360dac000006c06b800000d7e3f000001af7560000035e45c000006bb44800000d7411000001ae30a0000035bbbc000006b63f800000d69ff000001aced60000035935c000006b126800000d5fd1000001aba9600000356b34000006ac23800000d55b9000001aa69a0000035431c000006a71c800000d4bb5000001a925e00000351aac000006a215800000d41a3000001a7e360000034f22c0000069d01800000d3787000001a6a020000034ca540000069810800000d2d99000001a562a0000034a21c0000069303800000d237d000001a41de0000034799c0000068df2800000d195f000001a2da20000034512400000688dd800000d0f37000001a196a000003428a400000683d6800000d052b000001a056a000003400b40000067ed1800000cfb170000019f11e0000033d84c00000679d3800000cf12d0000019dd7a0000033b11c00000674df800000ce75b0000019c9b2000003389440000066fec800000cdd530000019b5a2000003361240000066af4800000cd36d0000019a1ce0000033399400000665f4800000cc97300000198dde000003311a400000660f3800000cbf63000001979c60000032e99c0000065bf2800000cb579000001965fa0000032c23c0000065706800000cab910000019521a00000329a340000065207800000ca19b00000193e32000003273040000064d1f800000c97d500000192abe00000324b9c0000064833800000c8deb000001916f60000032243c0000064356800000c8437000001903b20000031fd740000063e76800000c7a7b0000018f0020000031d624000006398c800000c70af0000018dc660000031af0c00000634a3800000c66d90000018c8d20000031880c0000062fc6800000c5d130000018b53a0000031619c0000062afc800000c53890000018a24600000313ad40000062627800000c49db00000188eca000003113ec0000062142800000c400f00000187b6e0000030ed1c0000061c68800000c365f000001867d60000030c5cc000006177e800000c2c890000018542e00000309ebc00000612a5800000c22d5000001840fa000003078740000060dd7800000c194b00000182db6000003051bc0000060903800000c0f9500000181a4200000302af40000060429800000c05e3000001807120000030047c000005ff5e800000bfc4b0000017f3c6000002fddcc000005fa81800000bf2a30000017e072000002fb72c000005f5b9800000be9090000017cd46000002f9104000005f0ee800000bdf710000017ba0e000002f6b0c000005ec2f800000bd6010000017a75e000002f450c000005e76c800000bcc7700000179416000002f1e8c000005e29e800000bc2d3000001780ee000002ef844000005ddd6800000bb94300000176db6000002ed1d4000005d906800000bafa300000175a92000002eabc4000005d44d800000ba641000001747be000002e8604000005cf90800000b9cdb000001734fe000002e6064000005cade800000b936900000172232000002e3ae4000005c633800000b8a0300000170f42000002e1504000005c16f800000b808b0000016fc5a000002def44000005bcb9800000b77130000016e98e000002dc98c000005b809800000b6dbb0000016d6c6000002da48c000005b361800000b64650000016c41e000002d7ed4000005aecd800000b5b3d0000016b1d2000002d5a4c000005aa1c800000b51e300000169f0a000002d34cc000005a56d800000b488d00000168c5e000002d0f5c000005a0bf800000b3f23000001679ae000002cea740000059c27800000b35fd00000166742000002cc53c000005977d800000b2cab000001654ba000002ca01400000592d4800000b235b0000016423a000002c7b0c0000058e3f800000b1a2500000162f9e000002c55dc0000058997800000b10d900000161d56000002c31bc000005850b800000b07c100000160ade000002c0c5c000005805f800000afe6b0000015f82a000002be7040000057bbe800000af5290000015e5ae000002bc204000005771f800000aebe90000015d346000002b9d440000057281800000ae2c90000015c11e000002b795c0000056e05800000ad9b90000015aeee000002b549c000005696c800000ad08f00000159c86000002b2fd400000564e1800000ac77b00000158a52000002b0b7c000005604b800000abe5700000157816000002ae7640000055bc8800000ab541000001565f6000002ac2d4000005573d800000aac2d000001553c2000002a9e8400000552ae800000aa31700000154196000002a7a0c0000054e28800000a9a0500000152f7e000002a55f40000054998800000a90eb00000151d4a000002a31840000054510800000a87df00000150b32000002a0d4c0000054084800000a7ec10000014f9020000029e97c0000053c12800000a75e50000014e7420000029c56c000005378f800000a6cdf0000014d5420000029a17c0000053321800000a63ff0000014c38600000297dfc0000052e9e800000a5b030000014b1ae00000295a9c0000052a33800000a522700000149fe6000002936d400000525ba800000a493300000148df2000002912e4000005213d800000a405d00000147c4a0000028ef940000051cd8800000a376f00000146a7a0000028cc040000051875800000a2ead000001458e20000028a8dc00000513fb800000a25b9000001446f2000002884f40000050f82800000a1cd700000143542000002861d40000050b22800000a141d000001423ca00000283eac00000506c7800000a0b550000014124e00000281bac0000050270800000a02cd000001401560000027f9dc000004fe1e8000009fa070000013efc20000027d6cc000004f9bc8000009f1430000013de460000027b3cc000004f5608000009e8910000013ccc60000027910c000004f1068000009dfdb0000013bb5600000276dcc000004eca18000009d7230000013a9ea00000274b14000004e8558000009ce8d000001398e60000027295c000004e4108000009c5f30000013879a0000027067c000004dfc68000009bd5f0000013766e0000026e444000004db768000009b4cd000001365560000026c1ec000004d7248000009ac1b0000013541e00000269fb4000004d2e88000009a39f000001342e200000267d04000004ce8d80000099af30000013319600000265abc000004ca49800000992650000013207a00000263864000004c5f5800000989bf00000130f3a000002615d4000004c1a6800000981290000012fdfa0000025f34c000004bd558000009787f0000012ecaa0000025d0d4000004b90580000096fdf0000012db7a0000025aeac000004b4c5800000967610000012ca7600000258c4c000004b07780000095ed50000012b96e00000256a54000004ac40800000956630000012a88200000254884000004a7fe80000094ddd0000012979600000252694000004a3c18000009455f000001286920000025049c0000049f8080000093ce5000001275a60000024e2cc0000049b4880000093479000001264ba0000024c10c000004970f80000092c050000012540200000249fd400000492ef800000923cb0000012435e00000247e340000048ebb80000091b550000012326e00000245c740000048a8e80000091309000001221e600000243b6c000004865d80000090ab10000012113600000241a2c000004823980000090265000001200da0000023f9840000047e288000008fa3b0000011f04a0000023d84400000479fa8000008f1e50000011df9a0000023b6f400000475d68000008e9910000011ceee0000023957c00000471a28000008e1410000011be6a0000023746c0000046d848000008d8f50000011adde0000023536c00000469658000008d0b900000119d520000023324c00000465418000008c87b00000118cca0000023114c00000461278000008c03900000117c520000022f0540000045cff8000008b7f500000116bd60000022cf6400000458e28000008afb500000115b5e0000022aec400000454dc8000008a7a900000114b6600000228e8c00000450c980000089f8700000113b1200000226de40000044cb48000008976b00000112ad200000224dec00000448bc80000088f7b00000111aee00000222ddc00000444b68000008876300000110abe00000220d3c00000440a080000087f5b0000010faaa0000021ed7c0000043cb08000008775b0000010ea9a0000021cd4c00000438ae80000086f530000010da8e0000021acfc00000434998000008672f0000010ca5a00000218c8c000004308e80000085f150000010ba3600000216c8c0000042c8f8000008571b0000010aa2e00000214c3c000004288480000084f0500000109a2a00000212c5400000424948000008472100000108a4600000210c74000004209080000083f2d00000107a560000020ece40000041c9d8000008373700000106a7e0000020ccec000004189d80000082f3900000105a8e0000020ad9c00000414d2800000827a700000104b4e00000208e9400000410db80000081fc500000103b9e000002070040000040d018000008180f00000102c1a0000020503c00000409198000008103100000101c8a0000020317400000405398000008087b00000100cfa000002011fc00000401468000008008d000000ffd42000001ff2a4000003fd618000007f8c7000000fed92000001fd39c000003f97e8000007f103000000fde7a000001fb554000003f5b18000007e979000000fcf02000001f961c000003f1c58000007e1a9000000fbf6e000001f774c000003edf08000007da0b000000fb05a000001f58e4000003ea278000007d255000000fa0ca000001f3a2c000003e6498000007ca9b000000f919a000001f1b54000003e26e8000007c2f5000000f8236000001efcc4000003de9e8000007bb4b000000f72ca000001eddbc000003dabe8000007b397000000f636e000001ebf24000003d6f18000007abf3000000f540a000001ea04c000003d3198000007a449000000f44ba000001e81ac000003cf4a80000079cab000000f357e000001e6344000003cb7680000079501000000f261e000001e44cc000003c7a480000078d5b000000f16d6000001e2654000003c3d4800000785d5000000f07d6000001e07f4000003c00980000077e4b000000ef8be000001de9dc000003bc46800000776ad000000ee982000001dcb54000003b87480000076f13000000eda72000001dad3c000003b4bc8000007678f000000ecb66000001d8f3c000003b0fa80000076013000000ebc5a000001d710c000003ad2d80000075889000000ead5a000001d530c000003a97180000075119000000e9e82000001d35f4000003a5cf800000749c5000000e8fd6000001d18bc000003a22c80000074281000000e8142000001cfaec0000039e7580000073b0b000000e724e000001cdd2c0000039ab280000073397000000e637e000001cbf7c000003970580000072c2b000000e549e000001ca1ac0000039347800000724b7000000e45ae000001c83f40000038f9180000071d43000000e36c2000001c66040000038bd1800000715c7000000e27f6000001c486c000003881f80000070e65000000e190a000001c2a9c0000038468800000706f3000000e0a3e000001c0d2400000380bb8000006ffbb000000dfbbe000001bf02c0000037d198000006f857000000ded12000001bd2dc00000379708000006f109000000dde6a000001bb59c00000375cb8000006e9bd000000dcfea000001b988c000003722a8000006e281000000dc14e000001b7b440000036e7b8000006db1f000000db296000001b5dec0000036ad18000006d3cf000000da3f2000001b409c000003672c8000006cc85000000d955e000001b23a4000003638a8000006c53f000000d86e2000001b06940000035fee8000006be1f000000d789a000001ae9fc0000035c5e8000006b6ef000000d6a62000001acd7400000358c78000006afc3000000d5bf2000001ab0b4000003553a8000006a8af000000d4dda000001a94bc00000351b98000006a1b3000000d4006000001a78ec0000034e3680000069a9f000000d31ce000001a5c7c0000034aa880000069383000000d236a000001a3fb4000003470f80000068c53000000d152a000001a236c000003438680000068545000000d06ee000001a06ec000003400280000067e3d000000cf8f60000019eafc0000033c7d8000006772f000000ceae20000019ceac00000338fc80000067037000000cdcfa0000019b2e4000003358280000066961000000ccf5200000199784000003320d80000066257000000cc13600000197b540000032e8680000065b51000000cb32a00000195f440000032b0a80000065459000000ca5320000019435c000003278a80000064d51000000c973600000192794000003241180000064669000000c894a00000190b94000003209180000063f61000000c7b5e0000018efcc0000031d248000006389b000000c6db20000018d46c00000319ac8000006319d000000c5fde0000018b8b4000003163a80000062ae5000000c525a00000189db400000312d7800000623f3000000c44920000018823c0000030f6f80000061d29000000c36da000001866c40000030bfc80000061649000000c291a00000184b5c000003088e80000060f61000000c1b7a0000018308c000003053c800000608c3000000c0e3e000001815a400000301dc8000006020b000000c00a60000017fa64000002fe738000005fb33000000bf3020000017df74000002fb178000005f477000000be59e0000017c464000002f7b18000005edb1000000bd8060000017a92c000002f44d8000005e6f9000000bca8600000178e4c000002f0ee8000005e037000000bbd020000017738c000002ed9f8000005d98b000000bafb6000001758dc000002ea4b8000005d2e9000000ba28a00000173eac000002e7038000005cc5f000000b959a0000017246c000002e3b98000005c5cd000000b886e00000170a4c000002e0718000005bf37000000b7b0e0000016ef74000002dd168000005b87d000000b6da60000016d4bc000002d9bf8000005b1dd000000b607a0000016ba4c000002d6728000005ab39000000b533600000169ffc000002d32a8000005a4b1000000b4616000001685bc000002cfe180000059e19000000b38f600000166b64000002cc9d8000005978f000000b2bca0000016511c000002c94e80000059101000000b1ed2000001636fc000002c60a80000058a6f000000b11c600000161d14000002c2d780000058409000000b04da00000160334000002bfb280000057dbd000000af8320000015ea04000002bc7680000057755000000aeb620000015d034000002b934800000570c5000000ade520000015b614000002b5f080000056a43000000ad15e00000159c64000002b2bc800000563d5000000ac46600000158264000002af7b80000055d63000000ab796000001568bc000002ac47800000556f3000000aaab200000154f34000002a921800000550a3000000a9e32000001535e4000002a5ed80000054a57000000a917e00000151c84000002a2c3800000543eb000000a849a000001502cc0000029f8b80000053d89000000a78160000014e9dc0000029c6f80000053743000000a6b5e0000014d08c0000029945800000530f3000000a5eae0000014b6f4000002961b80000052ab1000000a527a00000149eb400000293098000005248f000000a45ee0000014858c0000028fe680000051e39000000a394200000146c2c0000028cbb800000517eb000000a2caa0000014530400000289a1800000511af000000a203200000143a1c000002868280000050b6f000000a13b60000014212c000002836b8000005055d000000a0796000001408e400000280568000004ff270000009fb260000013f00c0000027d388000004f9010000009eede0000013d7940000027a318000004f2e90000009e2ba0000013bf4400000277208000004ecbb0000009d65a0000013a67400000274088000004e68b0000009c9fe00000138e1400000270fc8000004e0770000009bdd6000001375840000026de98000004da470000009b1a600000135d240000026ade8000004d4350000009a5520000013447400000267c88000004ce170000009992200000132c1400000264bf8000004c7f500000098cde000001313a400000261b08000004c1ef000000980de0000012fbb40000025eb18000004bbe3000000974c20000012e3a40000025bb18000004b5dd000000968ae0000012cb3c00000258a88000004afcb00000095c960000012b35400000255ad8000004a9d5000000950aa00000129b3c00000252a48000004a3c500000094496000001283440000024fa780000049dd7000000938ba00000126b840000024cb7800000497ef00000092cea000001253d400000249c2800000492130000009215600000123cc400000246dd80000048c4f000000915b60000012259400000244058000004868f00000090a3a00000120e8c0000024111800000480c70000008fe960000011f7440000023e2f80000047ae30000008f2ca0000011dfc40000023b3b800000474fd0000008e73e0000011c89c000002385580000046f330000008db720000011b10c0000023568800000469690000008cfde000001199fc00000232838000004638d0000008c426000001182640000022f9180000045db10000008b8aa00000116bb40000022cbc800000458090000008ad2e000001154d400000229df8000004524b0000008a1c600000113df4000002271b80000044ccb000000896ae000001128ac00000224618000004475b00000088c0a00000111274000002219c800000441ef000000880f60000010fc1c0000021ecf80000043c2d0000008757e0000010e5440000021bf08000004367300000086a0e0000010ce740000021918800000430c300000085ed60000010b7fc000002164780000042b29000000853be0000010a1ec0000021386800000425ab0000008488a00000108b6c00000210ba8000004200700000083d62000001075240000020df080000041a890000008323a00000105ecc0000020b28800000414e5000000826f60000010483c000002085880000040f4b00000081bce000001031ec0000020595800000409c3000000810c200000101bf400000202ca8000004042d0000008058a000001005c400000200048000003febf0000007fab6000000ff01c000001fd5b8000003f9590000007eff2000000fda54000001fa9d8000003f3d90000007e542000000fc514000001f7f38000003ee870000007da52000000faf1c000001f5308000003e9170000007cf66000000f994c000001f2788000003e3990000007c46e000000f838c000001efbf8000003de290000007b99a000000f6dac000001ed108000003d8c50000007aee2000000f5864000001ea5b8000003d3550000007a3f2000000f42ac000001e7a68000003cdf100000079936000000f2d44000001e4fa8000003c89500000078e72000000f176c000001e2438000003c3290000007839e000000f01e4000001df8e8000003bdd90000007794a000000eed5c000001dcfd8000003b8b100000076ec2000000ed824000001da5c8000003b36500000076432000000ec314000001d7b68000003ae1f000000759b6000000eae14000001d5258000003a8f100000074f42000000e992c000001d27c8000003a3a3000000744a6000000e83f4000001cfd780000039e6500000073a1a000000e6edc000001cd308000003990d00000072f6e000000e599c000001ca88800000393bf000000724ee000000e44c4000001c7ee80000038e9d00000071a92000000e302c000001c560800000389770000007104e000000e1b6c000001c2cb8000003844f0000007060a000000e0764000001c04c80000037f4f0000006fc0a000000df2ec000001bdb580000037a210000006f1a2000000dde1c000001bb1b800000374f90000006e752000000dc984000001b89780000036fef0000006dd6e000000db5e4000001b61780000036ae10000006d32a000000da11c000001b381800000365b70000006c8da000000d8c94000001b0ed8000003608f0000006beee000000d78c4000001ae7380000035b9f0000006b516000000d651c000001abfe800000356b90000006aade000000d5094000001a972800000351af0000006a11a000000d3d14000001a70080000034cc700000069706000000d2904000001a48a800000347d100000068d86000000d15fc000001a2258000003431f000000683b6000000d02740000019fad80000033e1b000000679e2000000ceecc0000019d468000003395b0000006702e000000cdbbc0000019adc800000334850000006669e000000cc884000001987180000032fa700000065cfe000000cb4f4000001960280000032ae50000006534a000000ca1a4000001939d8000003260f000000649ae000000c8e6400000191398000003213700000064006000000c7b1c0000018ec680000031c6100000063656000000c67c40000018c628000003178f00000062cae000000c549400000189f6800000312c500000062326000000c4174000001879180000030df700000061982000000c2e1c00000185278000003091f00000060fda000000c1acc00000182be800000304430000006061a000000c07b4000001805f8000002ff950000005fcd2000000bf50c0000017e078000002fb0d0000005f3aa000000be28c0000017bb68000002f6470000005ea2a000000bcf8c00000179588000002f1a30000005e0fa000000bbd6c000001771a8000002ed1d0000005d7e2000000bab1400000174cb8000002e8730000005ce7e000000b983c000001726e8000002e3b10000005c516000000b85dc00000170258000002df250000005bbf2000000b73340000016dd38000002da810000005b2aa000000b60cc0000016b838000002d5e90000005a98e000000b4e6c000001693a8000002d14b0000005a03e000000b3be400000166e98000002ccbf0000005972e000000b29cc00000164a58000002c82500000058e1a000000b17ac000001625f8000002c395000000584de000000b054c00000160138000002bf0100000057bae000000af2dc0000015dc88000002ba6f0000005728a000000ae07c0000015b7e8000002b5d700000056972000000ace4c000001594b8000002b17100000056092000000abc9400000157028000002ace50000005577e000000aaa7400000154bc8000002a85900000054e86000000a987c000001527e8000002a3ef000000545ae000000a8724000001505380000029f8d00000053cda000000a75340000014e1680000029b1900000053402000000a637c0000014bdf800000296a100000052afe000000a51b400000149a68000002923300000052246000000a4044000001477e80000028de100000051986000000a2e9c000001454680000028973000000510be000000a1d6400000143218000002852900000050822000000a0bdc00000140f0800000280c70000004ff520000009fa6c0000013ebf80000027c650000004f6a20000009e8dc0000013c958000002780f0000004ee0e0000009d7cc0000013a72800000273d30000004e58a0000009c6dc000001385380000026f8f0000004dd020000009b59c000001362980000026b490000004d47a0000009a4e40000013412800000267110000004cc0a000000993c400000131f0800000262d30000004c3d60000009835c0000012fe480000025eb50000004bb4e000000972440000012dc280000025a750000004b2c2000000961940000012ba98000002563f0000004aa9a00000095144000001299e8000002522f0000004a24e00000094054000001278380000024e1100000049a0e00000092fd40000012573800000249f1000000491c600000091f4c0000012366800000245c50000004897a00000090eec000001215b800000241a90000004817e0000008fec40000011f5180000023da9000000479720000008eeac0000011d4e8000002398f0000004711a0000008de6c0000011b498000002358b000000468fe0000008ce0c000001193f8000002317f0000004611e0000008be1c000001173e80000022d77000000458ea0000008adc4000001153a8000002296d000000450ca00000089da400000113308000002255f000000448ba00000088d6c000001112a8000002214d0000004409e00000087d4c0000010f2680000021d4b0000004388e00000086d140000010d1f800000219410000004307e00000085d140000010b2480000021553000000428a200000084d34000001092680000021157000000420b200000083d7c000001073080000020d71000000418e200000082dbc00000105448000002098f0000004111a00000081e54000001034d800000205c30000004099600000080f44000001016a800000201e9000000401f20000007fffc000000ff8d8000001fe1d0000003fa5a0000007f0cc000000fd9e8000001fa5f0000003f2c60000007e19c000000fbc38000001f6970000003eb3a0000007d2b4000000f9d88000001f2b50000003e37e0000007c354000000f7f28000001eeef0000003dbfa0000007b40c000000f6058000001eb150000003d43e0000007a4bc000000f41d8000001e7430000003cc9a00000079564000000f23a8000001e38f0000003c542000000786ec000000f0698000001dfe10000003bde2000000777ec000000ee898000001dc210000003b67a00000076934000000ecb28000001d8910000003af5a00000075afc000000eaed8000001d4e90000003a7ea00000074c2c000000e90c8000001d13d0000003a09a00000073d74000000e7398000001cd830000003992e00000072ea4000000e55b8000001c9c9000000391be00000071fbc000000e3818000001c61300000038a520000007111c000000e1ad8000001c26d0000003830e0000007027c000000dfda8000001bec900000037bda0000006f404000000de098000001bb3b000000374a20000006e644000000dc538000001b7cd00000036dd60000006d804000000da8a8000001b433000000366a60000006c9c4000000d8c68000001b0b900000035f9e0000006bb9c000000d7018000001ad190000003586a0000006ad54000000d5398000001a99f0000003516e00000069f5c000000d3778000001a60900000034a660000006914c000000d1b88000001a2c9000000343c60000006841c000000d01780000019f7500000033d22000000676ac000000ce6480000019be9000000336160000006689c000000ccaa8000001987100000032f3600000065aec000000caf78000001952b000000328d200000064e5c000000c95d800000191e10000003222e000000640f4000000c7b080000018e8300000031b4a00000063334000000c5f980000018b1d0000003147e0000006257c000000c44a800000187b700000030db2000000617fc000000c29380000018451000000306ee00000060adc000000c0ed80000018103000000300560000005fd7c000000bf4580000017daf0000002f9ba0000005f00c000000bd9880000017a590000002f3360000005e30c000000bbf4800000177110000002ec960000005d5cc000000ba50800000173c90000002e5e20000005c86c000000b8a98000001707b0000002df520000005bb64000000b70380000016d390000002d8ce0000005ae54000000b561800000169ff0000002d25a0000005a16c000000b3c9800000166c10000002cbee000000594f4000000b235800000163990000002c5be0000005885c000000b0a38000001607f0000002bf5e00000057ba4000000af0d80000015d490000002b8fa00000056ec4000000ad6f80000015a0d0000002b276000000561c4000000abd2800000156d70000002ac0e000000554fc000000aa37800000153a70000002a5ae0000005482c000000a8a28000001507900000029f5a00000053b94000000a70d80000014d550000002993600000052f4c000000a58780000014a47000000292f6000000522bc000000a3f18000001471900000028ca20000005162c000000a260800000144130000002869600000050a2c000000a0e2800000140fb000000280660000004fda40000009f5080000013df900000027a660000004f1ec0000009dd980000013af5000000274820000004e5ec0000009c59800000137fb00000026e6a0000004d9e40000009ad9800000134ef0000002686a0000004cdcc0000009957800000131ed000000262520000004c1b400000097d980000012eef00000025c5e0000004b5cc000000965f80000012c010000002567e0000004aa1c00000094e380000012907000000250d600000049edc000000937b8000001263b00000024afa000000492f400000092048000001234d0000002451a0000004873400000090878000001205f00000023f5600000047bcc0000008f1e80000011d83000000239b60000004708c0000008db780000011abf000000234260000004657c0000008c54800000117ef00000022e6e000000459f40000008ae780000011519000000228c200000044eb4000000897c8000001124f0000002232e0000004438c000000881680000010f7b00000021dba000000438ac00000086c080000010ccd0000002183200000042d84000000855c80000010a11000000212ce000000422cc00000084028000001075300000020d3e000000417d400000082a4800000104a1000000207da00000040ce40000008147800000101ed00000020276000000402340000007fec8000000ff2f0000001fcf60000003f7240000007e8c8000000fc730000001f78a0000003ecb40000007d3d8000000f9cd0000001f23a0000003e1bc0000007bde8000000f70f0000001ecc20000003d6c40000007a818000000f4550000001e75e0000003cc2c00000079328000000f1b70000001e2360000003c1c400000077e28000000ef1b0000001dce60000003b714000000768f8000000ec7b0000001d7aa0000003acc400000075448000000e9ef0000001d2a20000003a2bc00000074078000000e76b0000001cd8a0000003987400000072ba8000000e4d30000001c85600000038e0c000000716c8000000e23d0000001c32e000000383e400000070298000000dfc70000001be3e000000379dc0000006ee78000000dd390000001b93a00000036fdc0000006daa8000000dab30000001b42a000000365cc0000006c668000000d8290000001af0600000035bb40000006b308000000d5c70000001aa620000003523400000069f58000000d3550000001a57e0000003487c00000068c38000000d0e70000001a09e00000033ed4000000678c8000000ce7b00000019bb2000000334fc00000066538000000cc0d000000196e200000032b64000000651c8000000c99d0000001920a000000321ac00000063ea8000000c73900000018d520000003184c00000062bb8000000c4f1000000188ae00000030efc00000061928000000c29f0000001840a000000305cc000000606b8000000c03b00000017f420000002fc2c0000005f3c8000000bde300000017a9e0000002f2e40000005e198000000bb9d000000176120000002e9fc0000005cf38000000b951000000171820000002e0b40000005bca8000000b70500000016cde0000002d77c0000005aa58000000b4c70000001686a0000002ce94000000598e8000000b28b000000164020000002c5cc00000058708000000b05100000015f760000002bccc00000057538000000ae1300000015b020000002b3dc00000056318000000abdd000000156b60000002ab2400000055268000000a9c1000000152860000002a31c000000541d8000000a7b900000014e5200000029a6400000053068000000a58b000000149fe000000291d400000051f28000000a355000000145ae0000002893400000050e28000000a153000000141b60000002813c0000004fe380000009f4300000013d7e000000279440000004ee180000009d3d00000013976000000270bc0000004dd380000009b1d000000135220000002683c0000004cc2800000098fb0000001310200000025fdc0000004bb7800000096ef00000012cca000000257a40000004aaf800000094e7000000128f600000024fdc00000049b9800000092f3000000124ea000000247b400000048b3800000090e9000000120e600000023fbc00000047b480000008ee700000011cc60000002377c00000046af80000008ce3000000118ba00000022f8400000045ae80000008b090000001150a0000002286400000044cd800000089270000001114a0000002210c00000043e58000000875900000010dae0000002198c00000042f080000008563000000109c60000002119400000041f68000000836f000000105fa00000020a140000004104800000081890000001021a00000020254000000401180000007fb50000000fe720000001faec0000003f2380000007dd50000000fac60000001f3940000003e3380000007beb0000000f6e20000001ebe40000003d3e80000007a0f0000000f3260000001e4940000003c568000000783d0000000efaa0000001dd7c0000003b78800000076850000000ec1e0000001d6740000003a92800000074b90000000e8820000001cf2400000039b0800000072f50000000e4fe0000001c81c00000038ca800000071330000000e19e0000001c18c00000037fb80000006f850000000de220000001ba7c000000372280000006ddb0000000dafe0000001b43c000000365080000006c310000000d77e0000001ad64000000357380000006a7b0000000d40e0000001a68c0000003497800000068bd0000000d09a00000019f7c00000033b7800000067030000000cd36000000198c400000032e28000000655f0000000c9f2000000192340000003210800000063b30000000c68600000018b540000003132800000061ff0000000c326000000184b4000000305f800000060530000000bfce00000017dec0000002f8880000005eaf0000000bc92000000177740000002ebc80000005d190000000b97a000000171440000002df980000005b870000000b64a00000016aec0000002d3380000005a010000000b33e000000165140000002c6f8000000587b0000000b02a00000015ed40000002ba6800000056f30000000ad1e000000158bc0000002ae48000000556f0000000aa1a000000152a40000002a24800000053e90000000a70e00000014c8c00000029648000000526d0000000a4120000001469c00000028a4800000050fb0000000a142000000140fc00000027ed80000004f8700000009e4a00000013b04000000273380000004e0b00000009b6600000013544000000267980000004c930000000986600000012f9400000025c280000004b3b000000095b600000012a040000002511800000049d3000000092e600000012464000000245c8000000486b0000000901600000011ec400000023ae8000000470f00000008d62000000119740000002304800000045af00000008aaa000000113ec000000225080000004445000000087da00000010e4c000000219c800000042e300000008512000000108bc00000020f3800000041930000000827e000000103ac00000020488000000404500000007ffa0000000fefc0000001fb280000003f0d00000007d920000000f9dc0000001f1180000003dcf00000007b2e0000000f50c0000001e7b80000003ca7000000078a60000000f0040000001dd680000003b59000000076060000000eadc0000001d3680000003a1f0000000739a0000000e60c0000001c97800000038e3000000071320000000e12c0000001bfb800000037ab00000006ec20000000dc6c0000001b688000000368b00000006c760000000d7bc0000001ad080000003551000000069fe0000000d2bc0000001a348000000341b000000067a60000000ce0c00000019a380000003307000000065960000000c9ec000000191a800000031ff000000063620000000c59c000000188c800000030d10000000610a0000000c0ec000000180080000002fb300000005eea0000000bca4000000177580000002ea500000005cb60000000b87c00000016e980000002d8900000005a9a0000000b41c000000166780000002c87000000058820000000aff400000015de80000002b7b0000000567e0000000abec000000155d80000002a730000000545e0000000a7cc00000014d580000002969000000052460000000a37c000000144f800000028670000000504200000009f8c00000013ce8000000275f00000004e3200000009b5400000013478000000265300000004c1e0000000973c00000012c68000000254b00000004a0e0000000931400000012428000000244d0000000482e00000008f5400000011ca800000023630000000464e00000008b9400000011518000000227300000004462000000087c400000010d9800000021730000000426a000000083fc0000001062800000020a1000000040d2000000080a40000000ff580000001faf00000003eea00000007ce40000000f8080000001ec700000003d120000000793c0000000f0b80000001de100000003b4e000000075c40000000e9a80000001cf900000003992000000072340000000e2a80000001c2d000000037ee00000006f140000000dc880000001b590000000364a00000006bcc0000000d5c80000001a89000000034a20000000688c0000000cf6800000019b500000003302000000065240000000c8a800000018df0000000314e000000061c40000000c1d8000000180700000002faa00000005e940000000bbb8000000174100000002e1e00000005b6c0000000b548000000167500000002caa000000058940000000afb800000015cd00000002b36000000055f40000000aa480000001517000000029ce0000000532c0000000a50800000014750000000289a0000000508400000009f9800000013c30000000272600000004d9c000000099b8000000130d000000025be00000004b04000000094b8000000127d000000024a6000000048ac00000008fd800000011d7000000023560000000463400000008b1800000011390000000222a000000043cc0000000864800000010a5000000020f600000004144000000081280000000ffd
theorem check0 : Range 2048 1078308 :=
  ticket 2048 12 data0 2048 1078308 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := 0x65cb9600000cb833c0000196de58000032d6d70000065a39e00000cb334400001963e68000032c2cf00000657bb600000cae37c00001959ed8000032aed7000006553b200000ca936c0000194feb80000329aeb00000652bca00000ca43bc00001945f7800003286ff000006503fe00000c9f44c0000193c1a800003273350000064dc9200000c9a514000019323380000325f750000064b50200000c9562c000019284680000324b9500000648d6a00000c906d40000191e5f800003237cb000006465b200000c8b7bc000019147e8000032240500000643e1600000c8683c0000190a918000032103d0000064167a00000c8193400001900a68000031fc790000063eef600000c7ca14000018f6cc8000031e8b10000063c77200000c77bcc000018ed008000031d5190000063a05200000c72cec000018e3218000031c14d000006378c200000c6ddbc000018d93b8000031ad950000063515600000c68ee4000018cf6e800003199f1000006329f200000c6400c000018c584800003186170000063025a00000c5f0d4000018bbac800003172690000062db0e00000c5a23c000018b1cb80000315eab0000062b39600000c55394000018a7fc80000314b0d00000628c2e00000c504ac0000189e1b8000031375d0000062650a00000c4b6640000189456800003123c700000623daa00000c4678c0000188a84800003110170000062166200000c418fc00001880ae8000030fc830000061ef3a00000c3cac400001876e28000030e8f10000061c80a00000c37c640000186d168000030d53d0000061a0b600000c32dd400001863478000030c1a30000061797200000c2df3400001859738000030adfb0000061521e00000c290bc0000184faa80000309a7300000612b1200000c242a400001845de800003086e1000006103ee00000c1f42c0000183c238000030735b0000060dce200000c1a63c000018326080000305fe90000060b60600000c1586c000018289a80000304c4b00000608ec600000c109f40000181ecc800003038b7000006067b200000c0bbdc000018150f8000030253f000006040b200000c06dfc0000180b5b800003011d5000006019f600000c0205400001801a9800002ffe7b000005ff33600000bfd304000017f7f0800002feb11000005fcc8a00000bf85bc000017ee4d800002fd7ff000005fa67600000bf396c000017e4bd800002fc4cb000005f7fd600000beecac000017db24800002fb16b000005f595e00000be9f3c000017d17c800002f9e1f000005f32ae00000be520c000017c7d8800002f8ad1000005f0bfa00000be0484000017be23800002f7769000005ee52600000bdb714000017b476800002f6413000005ebe7a00000bd69bc000017aacd800002f50c9000005e982600000bd1cdc000017a12f800002f3d85000005e716e00000bccf9c0000179786800002f2a53000005e4afe00000bc82bc0000178ded800002f1709000005e247200000bc35ac000017844e800002f03c9000005dfdee00000bbe8840000177aa6800002ef087000005dd76200000bb9b740000177105800002edd37000005db0f200000bb4e9c0000176768800002eca09000005d8a8e00000bb027c0000175ded800002eb713000005d647e00000bab5cc0000175457800002ea3e3000005d3e4e00000ba695c0000174ac4800002e90bb000005d17e600000ba1cb4000017413a800002e7db5000005cf1fe00000b9d0c400001737b0800002e6aa7000005ccbb200000b9842c0000172e24800002e5781000005ca57200000b937d400001724a0800002e4473000005c7f5200000b8eb8c0000171b12800002e3157000005c591600000b89f240000171180800002e1e37000005c32ea00000b852d400001707f6800002e0b2f000005c0cc600000b8067c000016fe78800002df829000005be6e200000b7baac000016f4ff800002de545000005bc10e00000b76f44000016eb8a800002dd265000005b9b6200000b723a4000016e21e800002dbf75000005b755a00000b6d7ac000016d892800002dac75000005b4f6200000b68bdc000016cf20800002d999b000005b29e600000b640d4000016c5c0800002d86d7000005b043e00000b5f594000016bc50800002d73df000005ade4a00000b5a99c000016b2d6800002d60f5000005ab87200000b55ddc000016a95e800002d4e01000005a92aa00000b512640000169fef800002d3b21000005a6cce00000b4c71c0000169686800002d2857000005a473200000b47b7c0000168d1c800002d157d000005a218600000b4301c00001683ab800002d02ab0000059fc0600000b3e5940000167a59800002ceffd0000059d69a00000b39a4400001670ed800002cdd450000059b11e00000b34f8c000016679f800002cca8900000598bb200000b3047c0000165e43800002cb7e10000059665a00000b2b9ec00001654e3800002ca517000005940c200000b26ea40000164b7a800002c924500000591b1a00000b223740000164232800002c7faf0000058f5fa00000b1d91c00001638c9800002c6cdd0000058d05a00000b18e0c0000162f74800002c5a390000058ab2200000b1440c0000162629800002c47ab0000058864600000b0f9fc0000161ce7800002c352d0000058611a00000b0af740000161399800002c228300000583bc200000b064bc0000160a45800002c0fe10000058166600000b01a0c00001600e9800002bfd290000057f0f200000afcf64000015f7a1800002beac30000057cc3200000af85b4000015ee64800002bd81b0000057a6f600000af3b44000015e51a800002bc5890000057821e00000aef194000015dbe1800002bb31900000575cde00000aea76c000015d298800002ba0b30000057381200000ae5ddc000015c972800002b8e3f0000057132a00000ae13c4000015c029800002b7bb10000056ee3a00000adc9d4000015b6eb800002b69370000056c91e00000ad7fac000015adaf800002b56b90000056a43a00000ad35e4000015a473800002b444300000567f8200000acec940000159b40800002b31dd00000565a9200000aca2b40000159206800002b1f89000005635ca00000ac597400001588e0800002b0d2d0000056111e00000ac0fb40000157faf800002afacd0000055ecaa00000abc70c0000157695800002ae89f0000055c83e00000ab7dfc0000156d73800002ad6550000055a38600000ab349c0000156443800002ac3f100000557eca00000aaeb4c0000155b29800002ab1bb00000555a4e00000aaa22c00001551f8800002a9f67000005535a600000aa58ec00001548cf800002a8d190000055110a00000aa0fa40000153fb4800002a7ad70000054ec8a00000a9c7140000153699800002a68a70000054c82600000a97df40000152d72800002a565f0000054a3be00000a935ac000015246b800002a443f00000547f6600000a8ecd40000151b4e800002a321500000545b1600000a8a40c0000151238800002a1fe1000005436a600000a85b040000150918800002a0dab0000054125600000a8127400001500098000029fb810000053edf200000a7c99c000014f6ee8000029e94b0000053c97200000a7809c000014edd38000029d7190000053a53200000a73854000014e4c98000029c5030000053810200000a6efd4000014dbbd8000029b2fd00000535cea00000a6a7f4000014d2b78000029a0eb000005338be00000a65f5c000014c9af80000298edf000005314a600000a6172c000014c0a380000297cbb0000052f07200000a5cf14000014b7a080000296ab50000052cc5a00000a586b4000014ae97800002958ad0000052a86a00000a53eb4000014a5918000029469b0000052842200000a4f6540000149c878000029348b0000052600a00000a4adf4000014938e8000029229d00000523c4600000a466740000148aa5800002910cd000005218c600000a41fbc00001481b58000028fee50000051f4d600000a3d7c400001478bd8000028ed1f0000051d14e00000a3909c0000146fd58000028db370000051ad6600000a348c400001466d68000028c933000005189aa00000a301540000145df68000028b77b000005165fe00000a2ba1400001455038000028a5850000051421a00000a272340000144c0c800002893af00000511e7600000a22bac0000144336800002881ff0000050fb2e00000a1e46c0000143a4e8000028702d0000050d76600000a19d04000014316680000285e630000050b41200000a15654000014288d80000284ca70000050908a00000a10f240000141fb480000283aef00000506cf600000a0c85c00001416d5800002829350000050497600000a0811c0000140de7800002817670000050260600000a03a44000014050e800002805a900000500282000009ff32c000013fc2c8000027f3eb000004fdef6000009fac1c000013f3658000027e257000004fbbde000009f65ec000013ea898000027d09f000004f986a000009f1f04000013e1aa8000027beeb000004f74fe000009ed83c000013d8d38000027ad3b000004f519a000009e9174000013d01f80000279bd1000004f2ef2000009e4c1c000013c74c80000278a29000004f0bce000009e05dc000013be84800002778a7000004ee876000009dbf2c000013b5af800002766f1000004ec536000009d78fc000013aced8000027557f000004ea23a000009d32dc000013a424800002743ed000004e7f2e000009ced040000139b7480000273281000004e5c2a000009ca6fc00001392ab800002720fb000004e3922000009c60c400001389f080000270f77000004e1622000009c1ab400001381268000026fde3000004df356000009bd514000013787d8000026eca5000004dd07a000009b8f7c0000136fd18000026db41000004dadb2000009b4a9400001367218000026c9e3000004d8b0a000009b04d40000135e6c8000026b87f000004d6846000009abf1c00001355b18000026a707000004d454e000009a79a40000134d11800002695cd000004d2336000009a354c000013447a80000268495000004d00960000099efa40000133bc58000026732b000004cdd920000099aa14000013331f800002661e3000004cbb12000009964b40000132a6b8000026507b000004c984a00000991f1c00001321bc80000263f1b000004c759a0000098da24000013191880000262de9000004c53160000098954c000013108180000261cbb000004c30be0000098503400001307db80000260b75000004c0e5200000980b4c000012ff478000025fa45000004bebde0000097c684000012f6a58000025e90b000004bc96a000009781e4000012ee118000025d7d7000004ba72a00000973d2c000012e5798000025c69f000004b849a0000096f7dc000012dcd38000025b559000004b621e0000096b32c000012d4468000025a443000004b3ffa00000966ee4000012cbc180000259331000004b1dc200000962a34000012c324800002581fd000004afb520000095e564000012ba83800002570b7000004ad8da0000095a07c000012b1e980000255f97000004ab69600000955c1c000012a95e80000254e79000004a94520000095177c000012a0d480000253d71000004a724a0000094d3a4000012984e80000252c73000004a505e00000948fbc0000128fd280000251b63000004a2e6a00000944b9c000012875080000250a6b000004a0c3e000009407540000127ec88000024f9610000049ea2a0000093c37c000012764d8000024e8510000049c80e00000937f040000126dbf8000024d7390000049a5e200000933ac4000012653d8000024c63b0000049842e0000092f74c0000125cc78000024b54b0000049620a0000092b304000012543f8000024a43b0000049400600000926f0c0000124bcb8000024935300000491e2e00000922bbc00001243568000024828d0000048fc9a0000091e83c0000123af5800002471b30000048dade0000091a51c0000123282800002460cd0000048b9920000091622c0000122a2680000245017000004897ae00000911e5400001221b780000243f37000004875ee0000090daec000012193e80000242e3d000004853fe0000090970c00001210c280000241d51000004832320000090539c000012085580000240c85000004810f6000009010f4000012000b8000023fbe70000047ef8a000008fce84000011f7b38000023eb490000047ce66000008f8bdc000011ef5e8000023da8d0000047aca6000008f4874000011e6f48000023c9b900000478afe000008f0524000011de8e8000023b8ef0000047697a000008ec21c000011d6278000023a821000004747ea000008e7f5c000011cdd48000023977d0000047268e000008e3cb4000011c57d800002386db0000047054e000008df9f4000011bd2d800002376310000046e412000008db764000011b4d3800002365730000046c2aa000008d74fc000011ac8d800002354ef0000046a18e000008d328c000011a43b8000023445100000468062000008cf00c0000119be9800002333a500000465eea000008cad64000011939d8000023232100000463de6000008c6b0c0000118b598000023128700000461cba000008c28f40000118310800002301fb0000045fb9e000008be6940000117abb8000022f1570000045da56000008ba3fc00001172698000022e0b30000045b93e000008b62040000116a328000022d0390000045982a000008b1ffc00001161f58000022bfd10000045775a000008ade2c00001159b28000022af3b00000455626000008a9c2c000011517580000229ed70000045356e000008a5ac4000011494480000228e6b00000451496000008a18a4000011410280000227de90000044f39e0000089d6ec00001138d380000226d990000044d3020000089958400001130a880000225d370000044b22e0000089540c000011287b80000224cdd000004491860000089129c000011204780000223c73000004470ce0000088d11c000011182a80000222c35000004450360000088906c000011100080000221bf700000442fca00000884f5c00001107e080000220ba900000440f1e00000880dcc000010ffaa8000021fb4b0000043ee620000087cc8c000010f7858000021eaf70000043cdba00000878b94000010ef698000021dad50000043ad9200000874ad4000010e74f8000021caab00000438d4200000870a1c000010df378000021ba5500000436c7e0000086c95c000010d7218000021aa2900000434c1e00000868804000010cef8800002199dd00000432bb600000864734000010c6e2800002189c900000430b6a000008606cc000010becf8000021798b0000042eaf20000085c5bc000010b6b18000021694f0000042ca820000085850c000010aea3800002159330000042aa5600000854474000010a68a80000214903000004289ea000008503940000109e75800002138db000004269a60000084c374000010966d800002128e1000004249a2000008483140000108e5d800002118af0000042294a0000084426400001086448000021087b00000420926000008402140000107e3d8000020f86d0000041e8c20000083c15c00001076248000020e849
theorem check1 : Range 1078308 1668458 :=
  ticket 2048 10 data1 1078308 1668458 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := 0x7abf6a00000f568b400001eaa6a800003d4f4d000007a93c600000f5117c00001e9f6b800003d3951000007a679200000f4b93400001e9485800003d2385000007a3c0200000f4623400001e8988800003d0d9f000007a104a00000f40a8400001e7e90800003cf7a50000079e44600000f3b29400001e7392800003ce1b50000079b86600000f35ac400001e689c800003ccbdb00000798cee00000f3040400001e5dc0800003cb6090000079611200000f2ac2c00001e52c5800003ca0210000079354a00000f254ec00001e47de800003c8a53000007909ba00000f1fdd400001e3cff800003c74830000078de2e00000f1a68c00001e3213800003c5ec30000078b28a00000f14f4400001e272d800003c48eb0000078873a00000f0f8a400001e1c5c800003c334700000785b9600000f0a1b400001e117e800003c1d890000078303200000f04a8400001e0699800003c07c9000007804c600000eff3b400001dfbbc800003bf2010000077d93e00000ef9d4c00001df0ed800003bdc670000077ade200000ef463400001de610800003bc6b30000077828200000eeeff400001ddb4c800003bb1290000077578a00000ee999400001dd07b800003b9b8500000772c4600000ee42e400001dc5a9800003b85eb000007700f200000edec2c00001dbad3800003b70370000076d58e00000ed957400001db001800003b5a990000076aa5e00000ed3f4400001da536800003b450300000767f4200000ece91c00001d9a6f800003b2f7f0000076545200000ec92fc00001d8fbb800003b1a130000076296200000ec3d8c00001d8503800003b049b0000075feaa00000ebe79c00001d7a43800003aef470000075d3be00000eb91d400001d6f8b800003ad9c50000075a8da00000eb3c2400001d64cf800003ac43500000757dba00000eae5f400001d5a10800003aaecd000007552ea00000ea910400001d4f7d800003a99990000075286600000ea3b2c00001d44b5800003a840d0000074fd5200000e9e51400001d39fa800003a6e8f0000074d28a00000e98f9400001d2f40800003a591d0000074a79a00000e939fc00001d2491800003a43bf00000747cce00000e8e41c00001d19d7800003a2e57000007451f600000e88e5c00001d0f1e800003a18e10000074271a00000e838c400001d046b800003a037f0000073fc5e00000e7e33c00001cf9bb8000039ee330000073d1aa00000e78e6c00001cef1d8000039d9030000073a79200000e739c400001ce48b8000039c3d100000737cea00000e6e46c00001cd9df8000039ae670000073522a00000e68eec00001ccf2e80000399935000007327b200000e639fc00001cc4a5800003983f30000072fd4600000e5e52400001cb9f880000396e9b0000072d28200000e5901c00001caf5b800003959890000072a86e00000e53ba400001ca4ce8000039444700000727df200000e4e6cc00001c9a2e80000392f050000072536600000e4917c00001c8f84800003919bb0000072291200000e43d3400001c84fd800003904bb0000071fed200000e3e8a400001c7a6c8000038ef8d0000071d49a00000e393e400001c6fdd8000038da6d0000071aa4600000e33f8400001c65488000038c53f0000071801600000e2eaf400001c5ab98000038b027000007155b200000e2962400001c502680000389b0f00000712ba600000e2423400001c45a780000388621000007101b200000e1ee2400001c3b20800003871190000070d7c200000e19a6c00001c30ac80000385c310000070adce00000e146ac00001c26328000038471b000007083a600000e0f29400001c1bb580000383225000007059b600000e09e6400001c113880000381d250000070300600000e04af400001c06bb80000380831000007005e200000dff6cc00001bfc418000037f345000006fdc1600000dfa34400001bf1c58000037de4f000006fb22a00000df4f5400001be7488000037c951000006f881e00000defb4400001bdcd38000037b467000006f5e4200000dea78c00001bd25680000379f7b000006f348a00000de546400001bc7ef80000378abd000006f0afa00000de017c00001bbd8f800003775e7000006ee14a00000ddad9400001bb319800003760f7000006eb7ce00000dd5aec00001ba8c380000374c4d000006e8e3e00000dd07a400001b9e6080000373789000006e64a600000dcb4c400001b93ff800003722d5000006e3b3a00000dc618400001b899180000370de7000006e115200000dc0de400001b7f258000036f913000006de7b200000dbbad400001b74c98000036e465000006dbe6600000db682c00001b6a708000036cfad000006d955e00000db15d400001b60218000036bb0d000006d6bb200000dac2ac00001b55b88000036a63f000006d421200000da6f6c00001b4b568000036917b000006d189a00000da1c6400001b410980000367ceb000006cef6e00000d9ca0c00001b36b380000366833000006cc65600000d9780400001b2c6c800003653ab000006c9cfa00000d9254400001b221480000363f01000006c73ae00000d8d29400001b17b880000362a3d000006c4a1a00000d87f9c00001b0d5b8000036158b000006c20ce00000d82ce400001b0303800003600df000006bf79e00000d7dadc00001af8ca8000035ec73000006bce9a00000d7888c00001aee7d8000035d7d3000006ba5ae00000d736a400001ae4408000035c363000006b7c7a00000d6e47c00001ad9f88000035aec3000006b533600000d6924c00001acfc180000359a5b000006b2a6200000d6401400001ac56e800003585d7000006b015e00000d5ee1c00001abb338000035715b000006ad86600000d59c5c00001ab0f780000355cc9000006aaf5600000d54a0c00001aa6b38000035487b000006a86b600000d4f91400001a9c8e80000353407000006a5dc600000d4a70400001a924d80000351f85000006a34c600000d4558c00001a882080000350b21000006a0c0a00000d4044c00001a7df78000034f6d30000069e3a200000d3b2bc00001a73cc8000034e27b0000069bab200000d360fc00001a69918000034ce01000006991ca00000d30f3c00001a5f688000034b9af0000069695600000d2be7c00001a554e8000034a581000006940ca00000d26d3400001a4b1b800003491230000069188200000d21d0c00001a411d80000347d1d0000068f00200000d1cc2400001a36fa800003468df0000068c78600000d17b2400001a2cd78000034549300000689f5600000d12a5c00001a22bf8000034407d000006876d600000d0d9d400001a18ba80000342c6b00000684eae00000d0890400001a0e948000034180f000006825f200000d037a400001a0469800003403bd0000067fd8a00000cfe71c000019fa5b8000033efa10000067d52a00000cf9604000019f0388000033db610000067acba00000cf458c000019e6268000033c7430000067845e00000cef4ac000019dc138000033b31500000675c3a00000cea424000019d20580000339f130000067341a00000ce53e4000019c7f480000338b0300000670be600000ce0384000019bdef800003376d50000066e38a00000cdb31c000019b3e3800003362bd0000066bbbe00000cd63dc000019a9f780000334ee9000006693f200000cd13d40000199ff480000333adf00000666baa00000ccc31c00001995de800003326d5000006643a200000cc730c0000198be1800003312d900000661baa00000cc232c00001981e68000032fed50000065f3c200000cbd37c00001977ec8000032ead5
theorem check2 : Range 1668458 2011799 :=
  ticket 2048 9 data2 1668458 2011799 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := 0x7d82a600000faeeec00001f5b1b800003eb0a9000007d562a00000fa960400001f4ff4800003e9a61000007d29a200000fa3cfc00001f44e3800003e8435000007cfd4200000f9e43400001f39bb800003e6deb000007cd0ba00000f98b2400001f2e9a800003e57b7000007ca44a00000f9328400001f2387800003e4187000007c77e600000f8d9c400001f1880800003e2b89000007c4c0e00000f8821c00001f0d7c800003e1583000007c1ff200000f82a4400001f0283800003dff79000007bf3da00000f7d17400001ef76d800003de94f000007bc7ae00000f7793c00001eec61800003dd345000007b9b9200000f7217c00001ee177800003dbd61000007b6fc200000f6c97400001ed66b800003da74f000007b43ae00000f6712c00001ecb66800003d914d000007b17a200000f6191c00001ec060800003d7b37000007aeb5e00000f5c0a400001eb555800003d652f
theorem check3 : Range 2011799 2057078 :=
  ticket 2048 6 data3 2011799 2057078 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := 0x7ee79200000fdb8a400001fb449800003f62fb000007ebace00000fd5f1c00001fa919800003f4c9d000007e8e0a00000fd05dc00001f9df1800003f364d000007e617600000fcaccc00001f92cb800003f200b000007e34ea00000fc536c00001f87a0800003f09a9000007e086200000fbfa6400001f7c85800003ef371000007ddbb600000fba12400001f715a800003edd2d000007daf2600000fb481400001f6638800003ec6ed
theorem check4 : Range 2057078 2079921 :=
  ticket 2048 5 data4 2057078 2079921 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := 0x7f9a3e00000ff1dfc00001fe0f8800003fbc4d000007f6dda00000fec56c00001fd5dd800003fa619000007f40f200000fe6bc400001fcaab800003f8fc5000007f144600000fe125400001fbf7b800003f7963
theorem check5 : Range 2079921 2091360 :=
  ticket 2048 4 data5 2079921 2091360 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := 0x7ff42a00000ffd1d400001ff767800003fe933000007fc71e00000ff77e400001fec2c800003fd2c1
theorem check6 : Range 2091360 2097108 :=
  ticket 2048 3 data6 2091360 2097108 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := 0x3fffa9
theorem check7 : Range 2097108 2097152 :=
  ticket 2048 0 data7 2097108 2097152 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2048 2097152 := (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7)))
end Middle
end PrimeWindows

namespace PrimeWindows
theorem low : Range 1 61 := merge (merge Short0.covers Short1.covers) (merge Short2.covers Short3.covers)
theorem middle : Range 63 677 := merge Short4.covers Short5.covers
theorem tall : Range 680 2097152 := merge Short6.covers Middle.covers
end PrimeWindows

/-- Graham's bound in the range through 2^21. The elements have no size bound. -/
theorem GrahamProof.graham_finite (n : ℕ) (hn : 2 ≤ n) (hU : n ≤ 2097152)
    (A : Finset ℕ) (hA : A.card = n) (hpos : ∀ a ∈ A, 0 < a) :
    ∃ a ∈ A, ∃ b ∈ A, a ≠ b ∧ n ≤ a / Nat.gcd a b :=
  graham_cover PrimeWindows.low PrimeWindows.middle PrimeWindows.tall n hn hU A hA hpos

#print axioms GrahamProof.graham_finite
