import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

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
#print axioms GrahamPairs.no_repeated_type
