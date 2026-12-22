import Lean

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
    exact Nat.dvd_refl _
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
