import Mathlib

/-! Cleared identities for the marked-cover parameter map. -/
namespace AnnularGeometry
variable {R : Type*} [CommRing R]
def P (u : R) : R := u^4 + 6*u^3 - 6*u^2 + 6*u + 1

theorem marked_point_identity (u : R) :
    4 * (1 + u^4) - P u = 3 * (u - 1)^2 * (1 + u^2) := by
  dsimp [P]
  ring

theorem cusp_plus_one_factor (u : R) :
    P u - 8*u^2 = (u - 1)^2 * (u^2 + 8*u + 1) := by
  dsimp [P]
  ring

theorem cusp_minus_one_factor (u : R) :
    P u + 8*u^2 = (u^2 + 1) * (u^2 + 6*u + 1) := by
  dsimp [P]
  ring

theorem regular_ramification_square (u : R) :
    P u + 17*u^2 = (u^2 + 3*u + 1)^2 := by
  dsimp [P]
  ring
end AnnularGeometry
