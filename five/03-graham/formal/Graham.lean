import Criterion
import Covered

/-- Graham's bound in the entire finite range. The elements have no size bound. -/
theorem GrahamProof.graham_finite (n : ℕ) (hn : 2 ≤ n) (hU : n ≤ 2220000000000)
    (A : Finset ℕ) (hA : A.card = n) (hpos : ∀ a ∈ A, 0 < a) :
    ∃ a ∈ A, ∃ b ∈ A, a ≠ b ∧ n ≤ a / Nat.gcd a b :=
  graham_cover PrimeWindows.low PrimeWindows.middle PrimeWindows.tall n hn hU A hA hpos

#print axioms GrahamProof.graham_finite
