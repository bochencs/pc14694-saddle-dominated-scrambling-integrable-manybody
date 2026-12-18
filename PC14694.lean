import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

/-! Exact lemmas for the scattering flow and transverse action estimates. -/

namespace PC14694

noncomputable section

open Real

def growing (y z v : ℝ) : ℝ := (y + z / v) / 2
def shrinking (y z v : ℝ) : ℝ := (y - z / v) / 2

theorem speed_identity (y z v : ℝ) (hv : v ≠ 0)
    (he : v^2 * (1 + y^2) = 1 + z^2) :
    v^2 * (1 + 4 * growing y z v * shrinking y z v) = 1 := by
  unfold growing shrinking
  calc
    _ = v^2 * (1 + y^2) - z^2 := by field_simp; ring
    _ = 1 := by rw [he]; ring

theorem incoming_jacobian (p c : ℝ) (v : ℝ → ℝ)
    (hc : c ≠ 0) (hv : v p ≠ 0)
    (he : v p ^ 2 = p ^ 2 + 1 / c ^ 2)
    (hd : HasDerivAt v (p / v p) p) (y : ℝ) :
    HasDerivAt (fun s => growing y (s * c) (v s)) (1 / (2 * c * v p ^ 3)) p := by
  have hh := (((hasDerivAt_id' p).mul_const c).div hd hv).const_add y
  convert hh.div_const 2 using 1
  · rfl
  field_simp
  nlinarith [show c ^ 2 * (v p ^ 2 - p ^ 2) = 1 by rw [he]; field_simp; ring]

def position (U V v s : ℝ) : ℝ := U * exp (v*s) + V * exp (-v*s)
def velocity (U V v s : ℝ) : ℝ := v * (U * exp (v*s) - V * exp (-v*s))

theorem initial_data (y z v : ℝ) (hv : v ≠ 0) :
    position (growing y z v) (shrinking y z v) v 0 = y ∧
    velocity (growing y z v) (shrinking y z v) v 0 = z := by
  simp only [position, velocity, growing, shrinking, mul_zero, exp_zero, mul_one]
  constructor
  · ring
  · field_simp
    ring

theorem flow_system (U V v s : ℝ) :
    HasDerivAt (position U V v) (velocity U V v s) s ∧
    HasDerivAt (velocity U V v) (v^2 * position U V v s) s := by
  have hp := (((hasDerivAt_id' s).const_mul v).exp).const_mul U
  have hm := (((hasDerivAt_id' s).const_mul (-v)).exp).const_mul V
  constructor
  · convert hp.add hm using 1
    · rfl
    unfold velocity
    ring
  · convert (hp.sub hm).const_mul v using 1
    · rfl
    unfold position
    ring

theorem stable_amplitude (c Uq Up aq ap slope F : ℝ)
    (hc : c ≠ 0) (hu : Uq + slope * Up = 0) (hp : Up = 1 / (2 * c))
    (ha : aq + slope * ap = c * F) :
    Uq * ap - Up * aq = -F / 2 := by
  calc
    _ = -Up * (aq + slope * ap) := by linear_combination ap * hu
    _ = _ := by rw [ha, hp]; field_simp

def sat (x : ℝ) : ℝ := x / (1 + x)

theorem action_tail (x a : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) (hx : a ≤ x) :
    a / 8 ≤ sat x / 4 := by
  have hx' := ha.trans hx
  unfold sat
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right ha' hx']

theorem single_remainder (x c S : ℝ) (hx : 0 ≤ x) (hS : x ≤ S)
    (hc : 0 ≤ c) (hc' : c ≤ 1 / 4) :
    0 ≤ c*x - c*sat x ∧ c*x - c*sat x ≤ (S/4)*x := by
  have hpos : 0 < 1+x := by linarith
  have he : c*x - c*sat x = c*x^2 / (1+x) := by
    unfold sat
    field_simp
    ring
  rw [he]
  constructor
  · positivity
  · calc
      _ ≤ c*x^2 := div_le_self (by positivity) (by linarith)
      _ ≤ (1/4)*x^2 := mul_le_mul_of_nonneg_right hc' (sq_nonneg x)
      _ ≤ (S/4)*x := by nlinarith

theorem cube_remainder {n : ℕ} (x c : Fin n → ℝ) (S : ℝ)
    (hS : S = ∑ j, x j) (hx : ∀ j, 0 ≤ x j)
    (hc : ∀ j, 0 ≤ c j) (hc' : ∀ j, c j ≤ 1 / 4) :
    let loss := sat S / 4 + ∑ j, c j * sat (x j)
    let lin := ∑ j, (1/4 + c j) * x j
    0 ≤ lin - loss ∧ lin - loss ≤ S^2 / 2 := by
  have hSn : 0 ≤ S := by rw [hS]; exact Finset.sum_nonneg (fun j _ => hx j)
  have hj (j : Fin n) := single_remainder (x j) (c j) S (hx j)
    (by rw [hS]; exact Finset.single_le_sum (fun i _ => hx i) (Finset.mem_univ j))
    (hc j) (hc' j)
  have hpos : 0 ≤ ∑ j, (c j*x j - c j*sat (x j)) :=
    Finset.sum_nonneg (fun j _ => (hj j).1)
  have hu : (∑ j, (c j*x j - c j*sat (x j))) ≤ ∑ j, S/4*x j :=
    Finset.sum_le_sum (fun j _ => (hj j).2)
  rw [Finset.sum_sub_distrib] at hpos hu
  rw [← Finset.mul_sum, ← hS] at hu
  have hb := single_remainder S (1/4) S hSn le_rfl (by norm_num) le_rfl
  dsimp only
  simp_rw [add_mul]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← hS]
  constructor <;> linarith [hb.1, hb.2]

end
end PC14694

#print axioms PC14694.speed_identity
#print axioms PC14694.incoming_jacobian
#print axioms PC14694.initial_data
#print axioms PC14694.flow_system
#print axioms PC14694.stable_amplitude
#print axioms PC14694.action_tail
#print axioms PC14694.single_remainder
#print axioms PC14694.cube_remainder
