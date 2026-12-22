import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.BooleanAlgebra
import Mathlib.Data.Finset.Card
import Mathlib.Tactic.NormNum

/-!
A projective cube uses all nonempty subset sums of an indexed sequence.
The generators need not be distinct. We prove the negation of Conjecture 2 in
Meng, arXiv:2311.12318v2, at d = 5 and N = 80 by reduction modulo 16.
-/
namespace Meng
open Finset

def HasCube {G : Type*} [AddCommMonoid G] (d : ℕ) (A : Finset G) : Prop :=
  ∃ x : Fin d → G, ∀ I : Finset (Fin d), I.Nonempty → ∑ i ∈ I, x i ∈ A

def ConjectureTwo : Prop :=
  ∀ (d N : ℕ), 2 ≤ d → 0 < N → d ∣ N → ∀ A : Finset (ZMod N),
    ¬ HasCube d A → d * A.card ≤ (d - 1) * N

/-- Homomorphisms send all witnesses, including every indexed sum, to witnesses. -/
theorem cube_image {G H : Type*} [AddCommMonoid G] [AddCommMonoid H]
    {d : ℕ} {A : Finset G} {B : Finset H} (f : G →+ H)
    (hf : ∀ a ∈ A, f a ∈ B) (h : HasCube d A) : HasCube d B := by
  obtain ⟨x,hx⟩ := h
  refine ⟨fun i => f (x i), fun I hI => ?_⟩
  rw [← map_sum]
  exact hf _ (hx I hI)

/-- The possible sums after committing to one generator a. -/
def restrictBy (p : ZMod 16 → Bool) (a : ZMod 16) (b : ZMod 16) : Bool :=
  p b && p (a+b)

def residues : List (ZMod 16) := List.ofFn (fun i : Fin 16 => i)

theorem mem_residues (x : ZMod 16) : x ∈ residues :=
  List.mem_ofFn.mpr ⟨x,rfl⟩

/-- A finite test. Zero remaining generators can always be chosen. -/
def avoid : ℕ → (ZMod 16 → Bool) → Bool
  | 0, _ => false
  | d+1, p => residues.all (fun a => !p a || avoid d (restrictBy p a))

def selected (p : ZMod 16 → Bool) : Finset (ZMod 16) := univ.filter (fun a => p a = true)

theorem mem_selected (p : ZMod 16 → Bool) (x : ZMod 16) : x ∈ selected p ↔ p x = true := by
  simp [selected]

theorem tail_cube {d : ℕ} (p : ZMod 16 → Bool) (x : Fin (d+1) → ZMod 16)
    (hx : ∀ I : Finset (Fin (d+1)), I.Nonempty → ∑ i ∈ I, x i ∈ selected p) :
    HasCube d (selected (restrictBy p (x 0))) := by
  refine ⟨fun i => x i.succ, fun I hI => ?_⟩
  let J := I.map (Fin.succEmb d)
  have h0 : 0 ∉ J := by simp [J]
  have he : ∑ i ∈ J, x i = ∑ i ∈ I, x i.succ := sum_map I (Fin.succEmb d) x
  have h1 := (mem_selected p _).mp (hx J hI.map)
  have h2 := (mem_selected p _).mp (hx (insert 0 J) (insert_nonempty _ _))
  rw [sum_insert h0] at h2
  rw [← he, mem_selected]
  exact Bool.and_eq_true_iff.mpr ⟨h1,h2⟩

theorem avoid_sound (d : ℕ) (p : ZMod 16 → Bool) (h : avoid d p = true) :
    ¬ HasCube d (selected p) := by
  induction d generalizing p with
  | zero => simp [avoid] at h
  | succ d ih =>
    rintro ⟨x,hx⟩
    have h0 : p (x 0) = true := by
      rw [← mem_selected]
      simpa using hx {0} (singleton_nonempty 0)
    rw [avoid, List.all_eq_true] at h
    have hr := h (x 0) (mem_residues _)
    simp only [h0, Bool.not_true, Bool.false_or] at hr
    exact ih _ hr (tail_cube p x hx)

def good (x : ZMod 16) : Bool := !(x == 0 || x == 4 || x == 12)
def reduce16 : ZMod 80 →+* ZMod 16 := ZMod.castHom (by decide : 16 ∣ 80) _
def witness : Finset (ZMod 80) := univ.filter fun a => good (reduce16 a) = true

set_option maxHeartbeats 0 in
theorem residue_check : avoid 5 good = true := by decide +kernel

theorem no_cube : ¬ HasCube 5 witness := by
  intro h
  apply avoid_sound 5 good residue_check
  apply cube_image reduce16.toAddMonoidHom _ h
  intro a ha
  exact (mem_selected _ _).mpr (mem_filter.mp ha).2

set_option maxHeartbeats 0 in
theorem size : witness.card = 65 := by decide +kernel

theorem counterexample : ¬ HasCube 5 witness ∧ 4 * 80 < 5 * witness.card :=
  ⟨no_cube, by rw [size]; decide⟩

theorem meng_false : ¬ ConjectureTwo := by
  intro h
  exact counterexample.2.not_ge (h 5 80 (by decide) (by decide) (by decide) witness no_cube)

end Meng
#print axioms Meng.meng_false
