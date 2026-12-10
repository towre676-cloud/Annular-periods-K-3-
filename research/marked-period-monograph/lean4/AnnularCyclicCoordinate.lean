import Mathlib

/-!
An exact algebraic conversion from v² = g² - 2 c g + 1
to the cyclic four-branch-point model
g (1 - t²) = 2 (t + c), where t = (v - 1)/g.
This does not assume the geometric topological equivalence.
-/
namespace AnnularCyclicCoordinate

variable {R : Type*} [CommRing R] [IsDomain R]

theorem cyclic_coordinate_identity (g c v t : R)
    (hg : g ≠ 0)
    (hv : v^2 = g^2 - 2*c*g + 1)
    (ht : v = 1 + t*g) :
    g*(1-t^2) = 2*(t+c) := by
  have hk : g*(g*(1-t^2)-2*(t+c)) = 0 := by
    calc
      g*(g*(1-t^2)-2*(t+c)) =
          (g^2 - 2*c*g + 1) - (1+t*g)^2 := by ring
      _ = v^2-v^2 := by rw [← hv, ← ht]
      _ = 0 := by ring
  exact sub_eq_zero.mp ((mul_eq_zero.mp hk).resolve_left hg)

end AnnularCyclicCoordinate
