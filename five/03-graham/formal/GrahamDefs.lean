import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.GCDMonoid.Finset
import Mathlib.Data.Nat.GCD.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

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
