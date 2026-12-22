import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! Finite layer-cake bound for directed cuts. -/

noncomputable section
open Finset
namespace BrouwerIntegral

variable {V : Type} [Fintype V] [DecidableEq V]

private theorem ly_cut_empty_nonpos (b : V → V → ℝ) (D : ℝ)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    D ≤ 0 := by
  have h0 := hcut ∅
  simpa using h0

private theorem ly_layer_bound_aux [DecidableEq ℝ] [DecidableLT ℝ] (b : V → V → ℝ) (D : ℝ)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    ∀ n : ℕ, ∀ (d : V → ℝ) (A : ℝ),
      0 ≤ A → (∀ i, 0 ≤ d i ∧ d i ≤ A) →
      ((univ.image d).filter (fun x => 0 < x)).card ≤ n →
      A * D ≤ ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j := by
  classical
  have hD : D ≤ 0 := ly_cut_empty_nonpos b D hcut
  intro n
  induction n with
  | zero =>
    intro d A hA hd hcard
    have hempty : (univ.image d).filter (fun x => 0 < x) = ∅ :=
      Finset.card_eq_zero.mp (Nat.eq_zero_of_le_zero hcard)
    have hd0 : ∀ i : V, d i = 0 := by
      intro i
      by_contra hne
      have hpos : 0 < d i := lt_of_le_of_ne (hd i).1 (Ne.symm hne)
      have hmem : d i ∈ (univ.image d).filter (fun x => 0 < x) :=
        mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hpos⟩
      rw [hempty] at hmem
      exact notMem_empty _ hmem
    have hsum : ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j = 0 := by
      simp [hd0]
    rw [hsum]
    exact mul_nonpos_of_nonneg_of_nonpos hA hD
  | succ n ih =>
    intro d A hA hd hcard
    let S : Finset ℝ := (univ.image d).filter (fun x => 0 < x)
    by_cases hne : S.Nonempty
    · let m : ℝ := S.max' hne
      have hm_mem : m ∈ S := S.max'_mem hne
      have hm_pos : 0 < m := (mem_filter.mp hm_mem).2
      have hm_le_A : m ≤ A := by
        obtain ⟨i₀, _, hi₀⟩ := mem_image.mp (mem_filter.mp hm_mem).1
        rw [← hi₀]
        exact (hd i₀).2
      let S' : Finset ℝ := S.erase m
      let m' : ℝ := if h' : S'.Nonempty then S'.max' h' else 0
      have hm'_nonneg : 0 ≤ m' := by
        dsimp [m']
        split_ifs with h'
        · have hmem : S'.max' h' ∈ S := mem_of_mem_erase (S'.max'_mem h')
          exact le_of_lt (mem_filter.mp hmem).2
        · exact le_rfl
      have hm'_lt_m : m' < m := by
        dsimp [m']
        split_ifs with h'
        · have hmem := S'.max'_mem h'
          have hne_m : S'.max' h' ≠ m := ne_of_mem_erase hmem
          have hle : S'.max' h' ≤ m := S.le_max' _ (mem_of_mem_erase hmem)
          exact lt_of_le_of_ne hle hne_m
        · exact hm_pos
      have h_le_m' : ∀ i : V, d i ≠ m → d i ≤ m' := by
        intro i hne_m
        by_cases hpos : 0 < d i
        · have hmem : d i ∈ S' :=
            mem_erase.mpr ⟨hne_m, mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hpos⟩⟩
          have h' : S'.Nonempty := ⟨d i, hmem⟩
          dsimp [m']
          rw [dif_pos h']
          exact S'.le_max' _ hmem
        · have h0 : d i = 0 := le_antisymm (not_lt.mp hpos) (hd i).1
          rw [h0]
          exact hm'_nonneg
      let d' : V → ℝ := fun i => min (d i) m'
      have hd' : ∀ i, 0 ≤ d' i ∧ d' i ≤ m' := fun i =>
        ⟨le_min (hd i).1 hm'_nonneg, min_le_right _ _⟩
      have hd'_eq_top : ∀ i, d i = m → d' i = m' := by
        intro i hi
        dsimp [d']
        rw [hi]
        exact min_eq_right (le_of_lt hm'_lt_m)
      have hd'_eq_bot : ∀ i, d i ≠ m → d' i = d i := by
        intro i hi
        dsimp [d']
        exact min_eq_left (h_le_m' i hi)
      have hsub : (univ.image d').filter (fun x => 0 < x) ⊆ S' := by
        intro x hx
        obtain ⟨hx_img, hx_pos⟩ := mem_filter.mp hx
        obtain ⟨i, _, rfl⟩ := mem_image.mp hx_img
        by_cases hi : d i = m
        · rw [hd'_eq_top i hi] at hx_pos ⊢
          have h' : S'.Nonempty := by
            by_contra hnot
            dsimp [m'] at hx_pos
            rw [dif_neg hnot] at hx_pos
            exact lt_irrefl _ hx_pos
          dsimp [m']
          rw [dif_pos h']
          exact S'.max'_mem h'
        · rw [hd'_eq_bot i hi] at hx_pos ⊢
          exact mem_erase.mpr ⟨hi, mem_filter.mpr ⟨mem_image_of_mem d (mem_univ i), hx_pos⟩⟩
      have hcard' : ((univ.image d').filter (fun x => 0 < x)).card ≤ n := by
        have h1 : ((univ.image d').filter (fun x => 0 < x)).card ≤ S'.card :=
          card_le_card hsub
        have h2 : S'.card = S.card - 1 := card_erase_of_mem hm_mem
        have h3 : S.card ≤ n + 1 := hcard
        omega
      have ih_res := ih d' m' hm'_nonneg hd' hcard'
      let M : Finset V := univ.filter (fun i => d i = m)
      have hpt : ∀ i j : V,
          max (d i - d j) 0 =
            max (d' i - d' j) 0 + (if i ∈ M ∧ j ∈ Mᶜ then m - m' else 0) := by
        intro i j
        have hi_mem : i ∈ M ↔ d i = m := by simp [M]
        have hj_mem : j ∈ Mᶜ ↔ d j ≠ m := by simp [M]
        by_cases hi : d i = m <;> by_cases hj : d j = m
        · have hj' : ¬ j ∈ Mᶜ := fun h => hj_mem.mp h hj
          simp [hi, hj, hj', hd'_eq_top]
        · have hi' : i ∈ M := hi_mem.mpr hi
          have hj' : j ∈ Mᶜ := hj_mem.mpr hj
          have hdj_le : d j ≤ m' := h_le_m' j hj
          have hdj_lt : d j < m := lt_of_le_of_lt hdj_le hm'_lt_m
          rw [if_pos ⟨hi', hj'⟩, hd'_eq_top i hi, hd'_eq_bot j hj, hi]
          rw [max_eq_left (sub_nonneg.mpr (le_of_lt hdj_lt))]
          rw [max_eq_left (sub_nonneg.mpr hdj_le)]
          linarith
        · have hi' : ¬ i ∈ M := fun h => hi (hi_mem.mp h)
          have hdi_le : d i ≤ m' := h_le_m' i hi
          have hdi_lt : d i < m := lt_of_le_of_lt hdi_le hm'_lt_m
          rw [if_neg (fun h => hi' h.1), add_zero, hd'_eq_bot i hi, hd'_eq_top j hj, hj]
          rw [max_eq_right (sub_nonpos.mpr (le_of_lt hdi_lt))]
          rw [max_eq_right (sub_nonpos.mpr hdi_le)]
        · have hi' : ¬ i ∈ M := fun h => hi (hi_mem.mp h)
          rw [if_neg (fun h => hi' h.1), add_zero, hd'_eq_bot i hi, hd'_eq_bot j hj]
      have hsum_eq :
          ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j =
            (∑ i : V, ∑ j : V, max (d' i - d' j) 0 * b i j) +
              (m - m') * ∑ i ∈ M, ∑ j ∈ Mᶜ, b i j := by
        have h1 :
            ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j =
              ∑ i : V, ∑ j : V,
                (max (d' i - d' j) 0 * b i j +
                  (if i ∈ M ∧ j ∈ Mᶜ then (m - m') * b i j else 0)) := by
          refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
          rw [hpt i j]
          split_ifs <;> simp [add_mul]
        rw [h1]
        simp_rw [sum_add_distrib]
        congr 1
        have h2 : ∀ i : V,
            (∑ j : V, (if i ∈ M ∧ j ∈ Mᶜ then (m - m') * b i j else 0)) =
              if i ∈ M then ∑ j ∈ Mᶜ, (m - m') * b i j else 0 := by
          intro i
          by_cases hi : i ∈ M
          · rw [if_pos hi]
            simp only [hi, true_and, sum_ite_mem, univ_inter]
          · simp [hi]
        simp_rw [h2, sum_ite_mem, univ_inter]
        rw [mul_sum]
        refine sum_congr rfl fun i _ => ?_
        rw [mul_sum]
      have hcutM : (m - m') * D ≤ (m - m') * ∑ i ∈ M, ∑ j ∈ Mᶜ, b i j :=
        mul_le_mul_of_nonneg_left (hcut M) (sub_nonneg.mpr (le_of_lt hm'_lt_m))
      have htop : (A - m) * D ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hm_le_A) hD
      rw [hsum_eq]
      linarith
    · have hcard' : ((univ.image d).filter (fun x => 0 < x)).card ≤ n := by
        change S.card ≤ n
        rw [not_nonempty_iff_eq_empty.mp hne, card_empty]
        exact Nat.zero_le n
      exact ih d A hA hd hcard'

/-- General finite layer-cake inequality for directed cuts. -/
theorem layer_bound (d : V → ℝ) (b : V → V → ℝ) (D : ℝ) (hd : ∀ i, 0 ≤ d i ∧ d i ≤ 1)
    (hcut : ∀ S : Finset V, D ≤ ∑ i ∈ S, ∑ j ∈ Sᶜ, b i j) :
    D ≤ ∑ i : V, ∑ j : V, max (d i - d j) 0 * b i j := by
  classical
  have h := ly_layer_bound_aux b D hcut
    ((univ.image d).filter (fun x => 0 < x)).card d 1 zero_le_one hd le_rfl
  simpa using h

end BrouwerIntegral
end
