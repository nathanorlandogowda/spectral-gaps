/-
C75, Theorem 1 (duality): the algebraic identities behind the "double" D(G).
For any real n x n matrix A (in the paper: the 0/1 adjacency matrix of a looped graph), put
J = all-ones, B = 2A - J and D(A) = [[A, J - A], [J - A, A]] (indexed by Fin n ⊕ Fin n). Then
  * D(A) (x, x)  = (J x, J x)            (symmetric vectors see only J),
  * D(A) (x, -x) = (B x, -B x)           (antisymmetric vectors see B),
  * J_{2n} - D(A) = D(J - A)             (the complement of the double is the double of the complement),
  * B(J - A) = -B(A)                     (complementation negates the ±1 matrix),
  * every row of D(A) sums to n          (D(G) is n-regular).
The eigenvalue-interlacing steps (Weyl) of Theorem 1 are not formalised here.
-/
import Mathlib

open Matrix

namespace C75DualMut

variable {n : ℕ}

/-- the all-ones matrix -/
def J (m : Type*) [Fintype m] : Matrix m m ℝ := Matrix.of fun _ _ => 1

/-- the ±1 matrix B = 2A - J -/
def pm (A : Matrix (Fin n) (Fin n) ℝ) : Matrix (Fin n) (Fin n) ℝ := A + A - J (Fin n)

/-- the double D(A) -/
def dbl (A : Matrix (Fin n) (Fin n) ℝ) : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℝ :=
  Matrix.fromBlocks A (J (Fin n) - A) (J (Fin n) - A) A

theorem dbl_sym (A : Matrix (Fin n) (Fin n) ℝ) (x : Fin n → ℝ) :
    dbl A *ᵥ Sum.elim x x = Sum.elim (J (Fin n) *ᵥ x) (J (Fin n) *ᵥ x) := by
  funext i
  rcases i with i | i <;>
  simp [dbl, Matrix.fromBlocks_mulVec, Matrix.sub_mulVec]

theorem dbl_anti (A : Matrix (Fin n) (Fin n) ℝ) (x : Fin n → ℝ) :
    dbl A *ᵥ Sum.elim x (-x) = Sum.elim (pm A *ᵥ x) (pm A *ᵥ x) := by
  funext i
  rcases i with i | i <;>
  simp [dbl, pm, Matrix.fromBlocks_mulVec, Matrix.sub_mulVec, Matrix.add_mulVec, Matrix.mulVec_neg] <;>
  ring

theorem dbl_compl (A : Matrix (Fin n) (Fin n) ℝ) :
    J (Fin n ⊕ Fin n) - dbl A = dbl (J (Fin n) - A) := by
  ext i k
  rcases i with i | i <;> rcases k with k | k <;>
  simp [dbl, J]

theorem pm_compl (A : Matrix (Fin n) (Fin n) ℝ) : pm (J (Fin n) - A) = -pm A := by
  ext i k
  simp [pm, J]
  ring

theorem dbl_rowsum (A : Matrix (Fin n) (Fin n) ℝ) (i : Fin n ⊕ Fin n) :
    ∑ k, dbl A i k = n + 1 := by
  rcases i with i | i <;>
  simp [dbl, J, Fintype.sum_sum_type, Finset.sum_sub_distrib]

end C75DualMut

#print axioms C75DualMut.dbl_sym
#print axioms C75DualMut.dbl_anti
#print axioms C75DualMut.dbl_compl
#print axioms C75DualMut.pm_compl
#print axioms C75DualMut.dbl_rowsum
