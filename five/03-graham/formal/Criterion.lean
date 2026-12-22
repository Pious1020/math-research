import Ticket
import Normalize
import Forbidden
import Residues
import Pairs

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
#print axioms GrahamProof.graham_cover
