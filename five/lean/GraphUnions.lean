import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Data.Set.Card

/-!
All unions of the closed neighborhoods of a finite simple graph, including
the empty union. Every vertex is abundant. The surplus is exactly the number
of sets which contain the vertex and omit a neighbor. It vanishes precisely
at the simplicial vertices. The independent-set variant is handled separately.
-/
namespace GraphUnions
open Set

variable {V : Type*} (G : SimpleGraph V)

/-- All unions of subfamilies. -/
def generated (A : Set (Set V)) : Set (Set V) :=
  {s | ∃ T ⊆ A, ⋃₀ T = s}

def closed (v : V) : Set V := {w | v = w ∨ G.Adj v w}

theorem symm_closed {v w : V} (h : w ∈ closed G v) : v ∈ closed G w := by
  rcases h with h | h
  · exact Or.inl h.symm
  · exact Or.inr h.symm

def expand (s : Set V) : Set V := {v | ∃ w ∈ s, v ∈ closed G w}

def family : Set (Set V) := Set.range (expand G)

theorem generated_closed : generated (Set.range (closed G)) = family G := by
  ext s
  constructor
  · rintro ⟨T, hT, rfl⟩
    refine ⟨{w | closed G w ∈ T}, ?_⟩
    ext v
    constructor
    · rintro ⟨w, hw, hv⟩
      exact Set.mem_sUnion.mpr ⟨closed G w, hw, hv⟩
    · intro hv
      obtain ⟨U, hU, hvU⟩ := Set.mem_sUnion.mp hv
      obtain ⟨w, rfl⟩ := hT hU
      exact ⟨w, hU, hvU⟩
  · rintro ⟨S, rfl⟩
    refine ⟨closed G '' S, Set.image_subset_range _ _, ?_⟩
    ext v
    simp only [Set.mem_sUnion, Set.mem_image, expand, Set.mem_ofPred_eq]
    constructor
    · rintro ⟨_, ⟨w, hw, rfl⟩, h⟩
      exact ⟨w, hw, h⟩
    · rintro ⟨w, hw, h⟩
      exact ⟨_, ⟨w, hw, rfl⟩, h⟩

theorem union_closed {s t : Set V} (hs : s ∈ family G) (ht : t ∈ family G) :
    s ∪ t ∈ family G := by
  obtain ⟨A, rfl⟩ := hs
  obtain ⟨B, rfl⟩ := ht
  refine ⟨A ∪ B, ?_⟩
  ext x
  simp only [expand, mem_ofPred_eq, mem_union]
  grind

def mate (s : Set V) : Set V := expand G sᶜ

lemma mate_mem (s : Set V) : mate G s ∈ family G := ⟨sᶜ, rfl⟩

lemma mate_covers {s : Set V} {v : V} (hv : v ∉ s) : v ∈ mate G s :=
  ⟨v, hv, Or.inl rfl⟩

/-- The reverse inclusion uses that s really is a union of neighborhoods. -/
theorem mate_twice {s : Set V} (hs : s ∈ family G) : mate G (mate G s) = s := by
  ext v
  constructor
  · rintro ⟨w, hw, h⟩
    by_contra hvs
    exact hw ⟨v, hvs, symm_closed G h⟩
  · obtain ⟨A, rfl⟩ := hs
    rintro ⟨w, hw, h⟩
    refine ⟨w, ?_, h⟩
    rintro ⟨u, hu, hwu⟩
    exact hu ⟨w, hw, symm_closed G hwu⟩

def hits (F : Set (Set V)) (v : V) := {s ∈ F | v ∈ s}

def paired (v : V) := {s ∈ family G | v ∈ mate G s}

theorem paired_count (v : V) : (paired G v).ncard = (hits (family G) v).ncard := by
  apply Set.ncard_congr (fun s _ => mate G s)
  · exact fun s h => ⟨mate_mem G s, h.2⟩
  · intro s t hs ht h
    simpa only [mate_twice G hs.1, mate_twice G ht.1] using congrArg (mate G) h
  · intro s hs
    exact ⟨mate G s, ⟨mate_mem G s, by rw [mate_twice G hs.1]; exact hs.2⟩,
      mate_twice G hs.1⟩

theorem covers (v : V) : hits (family G) v ∪ paired G v = family G := by
  ext s
  constructor
  · exact fun h => h.elim (fun hs => hs.1) (fun hs => hs.1)
  · intro hs
    by_cases hv : v ∈ s
    · exact Or.inl ⟨hs,hv⟩
    · exact Or.inr ⟨hs,mate_covers G hv⟩

theorem overlap_empty_iff (v : V) :
    hits (family G) v ∩ paired G v = ∅ ↔ G.IsClique (closed G v) := by
  constructor
  · intro h a ha b hb hab
    by_contra hn
    have hm : closed G a ∈ family G := by
      refine ⟨{a}, ?_⟩
      ext i
      simp [expand]
    have hx : closed G a ∈ hits (family G) v ∩ paired G v :=
      ⟨⟨hm, symm_closed G ha⟩, hm, b, fun hba => hba.elim hab hn, symm_closed G hb⟩
    rw [h] at hx
    exact hx
  · intro hc
    apply Set.eq_empty_iff_forall_notMem.mpr
    rintro s ⟨⟨⟨A, rfl⟩, a, ha, hva⟩, _, b, hb, hvb⟩
    apply hb
    refine ⟨a, ha, ?_⟩
    by_cases h : a = b
    · exact Or.inl h
    · exact Or.inr (hc (symm_closed G hva) (symm_closed G hvb) h)

section Finite
variable [Finite V]

theorem frequency_identity (v : V) :
    (family G).ncard + (hits (family G) v ∩ paired G v).ncard =
      2 * (hits (family G) v).ncard := by
  have h := Set.ncard_union_add_ncard_inter (hits (family G) v) (paired G v)
  rwa [covers G v, paired_count G v, ← two_mul] at h

theorem abundant (v : V) :
    (family G).ncard ≤ 2 * (hits (family G) v).ncard :=
  (Nat.le_add_right _ _).trans_eq (frequency_identity G v)

theorem half_iff (v : V) :
    (family G).ncard = 2 * (hits (family G) v).ncard ↔ G.IsClique (closed G v) := by
  rw [← frequency_identity G v, eq_comm, Nat.add_eq_left, Set.ncard_eq_zero,
    overlap_empty_iff]

theorem neighborhoods [Nonempty V] :
    ∃ v : V, (generated (Set.range (closed G))).ncard ≤
      2 * (hits (generated (Set.range (closed G))) v).ncard := by
  rw [generated_closed]
  exact ⟨Classical.arbitrary V, abundant G _⟩

end Finite

theorem independent_generates_all :
    generated {s : Set V | G.IsIndepSet s} = Set.univ := by
  apply Set.eq_univ_of_forall
  intro s
  refine ⟨(fun v : V => ({v} : Set V)) '' s, ?_, ?_⟩
  · rintro _ ⟨v, _, rfl⟩
    change G.IsIndepSet {v}
    simp [SimpleGraph.IsIndepSet]
  · ext x
    simp

theorem independent [Finite V] (v : V) :
    (generated {s : Set V | G.IsIndepSet s}).ncard =
      2 * (hits (generated {s : Set V | G.IsIndepSet s}) v).ncard := by
  have h : family (⊥ : SimpleGraph V) = Set.univ := by
    apply Set.eq_univ_of_forall
    intro s
    refine ⟨s, ?_⟩
    ext x
    simp [expand, closed]
  have hc : (⊥ : SimpleGraph V).IsClique (closed ⊥ v) := by
    have he : closed (⊥ : SimpleGraph V) v = {v} := by
      ext x
      simp [closed, eq_comm]
    rw [he]
    exact SimpleGraph.isClique_singleton v
  rw [independent_generates_all, ← h]
  exact (half_iff ⊥ v).mpr hc

end GraphUnions

#print axioms GraphUnions.neighborhoods
#print axioms GraphUnions.half_iff
#print axioms GraphUnions.independent
