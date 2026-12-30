import Mathlib

/-!
# Formalized Core Identities for 2D Massive Tilted Dirac Lifshitz Limit

Proves the algebraic completed-square identity, 2x2 spin-projection and
determinant identities, the codimension-1 intersection exclusion lemma on any
real inner product space, and the unit-square spectral count implications
for `g = 7, z = 1` and `g = 2` (with zero `sorry` and standard axioms only).
-/

namespace TiltedDirac

open scoped RealInnerProductSpace

theorem tilted_completed_square
    (t s kx ky D E : ℝ) (hs : s ≠ 0) (hs2 : s ^ 2 = 1 - t ^ 2) :
    (t * kx - E) ^ 2 - (kx ^ 2 + ky ^ 2 + D ^ 2) =
      -(s ^ 2 * (kx + t * E / s ^ 2) ^ 2 + ky ^ 2 + D ^ 2 - E ^ 2 / s ^ 2) := by
  have hs2_ne : s ^ 2 ≠ 0 := pow_ne_zero 2 hs
  field_simp [hs2_ne]
  have ht2 : t ^ 2 = 1 - s ^ 2 := by linarith
  rw [show (t * kx - E) ^ 2 = t ^ 2 * kx ^ 2 - 2 * t * kx * E + E ^ 2 by ring, ht2]
  calc ((1 - s ^ 2) * kx ^ 2 - 2 * t * kx * E + E ^ 2 - (kx ^ 2 + ky ^ 2 + D ^ 2)) * s ^ 2
      = -((kx * s ^ 2 + t * E) ^ 2 + ky ^ 2 * s ^ 2 + D ^ 2 * s ^ 2 - E ^ 2 * (s ^ 2 + t ^ 2)) := by ring
    _ = -((kx * s ^ 2 + t * E) ^ 2 + ky ^ 2 * s ^ 2 + D ^ 2 * s ^ 2 - E ^ 2) := by
          rw [hs2]; ring

theorem spin_projection_identity (D : ℝ) :
    D • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0]) =
        (2 * D) • ((1 / 2 : ℝ) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0])) ∧
      ((1 / 2 : ℝ) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0])) *
        ((1 / 2 : ℝ) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0])) =
        ((1 / 2 : ℝ) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0])) ∧
      Matrix.det (D • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - !![0, 1; 1, 0])) = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp <;> ring
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two] <;> norm_num
  · simp [Matrix.det_fin_two]

theorem const_spin_matrix_det
    (t s D E : ℝ) (hs : s ≠ 0) (hs2 : s ^ 2 = 1 - t ^ 2) :
    Matrix.det ((E / s ^ 2) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - t • !![0, 1; 1, 0]) +
        D • !![1, 0; 0, -1]) =
      E ^ 2 / s ^ 2 - D ^ 2 := by
  have hs2_ne : s ^ 2 ≠ 0 := pow_ne_zero 2 hs
  simp [Matrix.det_fin_two]
  field_simp [hs2_ne]
  nlinarith [hs2]

theorem const_spin_matrix_det_neg
    (t s D E : ℝ) (hs : s ≠ 0) (hs2 : s ^ 2 = 1 - t ^ 2) (hgap : E ^ 2 < D ^ 2 * s ^ 2) :
    Matrix.det ((E / s ^ 2) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) - t • !![0, 1; 1, 0]) +
        D • !![1, 0; 0, -1]) < 0 := by
  rw [const_spin_matrix_det t s D E hs hs2]
  have hs2_pos : 0 < s ^ 2 := sq_pos_of_ne_zero hs
  rw [sub_lt_zero, div_lt_iff₀ hs2_pos]
  exact hgap

theorem codim1_rank1_exclusion
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (W : Submodule ℝ H) (hW : 2 ≤ Module.finrank ℝ W)
    (v : H) (Q : H → ℝ) (c M : ℝ)
    (hQ : ∀ u : H, Q u ≤ c * (inner ℝ v u) ^ 2 + M * ‖u‖ ^ 2) :
    ∃ u ∈ W, ‖u‖ = 1 ∧ Q u ≤ M := by
  have : Module.Finite ℝ W := Module.finite_of_finrank_pos (by omega)
  let φ : W →ₗ[ℝ] ℝ :=
    { toFun := fun w => inner ℝ v (w : H)
      map_add' := fun x y => by simp [inner_add_right]
      map_smul' := fun r x => by simp [inner_smul_right] }
  have hrank : Module.finrank ℝ (LinearMap.range φ) ≤ 1 := by
    simpa [Module.finrank_self] using Submodule.finrank_le (LinearMap.range φ)
  have hker_pos : 0 < Module.finrank ℝ (LinearMap.ker φ) := by
    have hsum := LinearMap.finrank_range_add_finrank_ker φ
    omega
  obtain ⟨w, hw_ne⟩ := Module.finrank_pos_iff_exists_ne_zero.mp hker_pos
  have hw_mem : (w : W) ∈ LinearMap.ker φ := w.property
  have hw_ne_H : ((w : W) : H) ≠ 0 := by
    intro h0
    apply hw_ne
    exact Subtype.ext (Subtype.ext h0)
  have hnorm_pos : 0 < ‖((w : W) : H)‖ := norm_pos_iff.mpr hw_ne_H
  refine ⟨‖((w : W) : H)‖⁻¹ • ((w : W) : H), W.smul_mem _ (w : W).property, ?_, ?_⟩
  · rw [norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr hnorm_pos.le), inv_mul_cancel₀ hnorm_pos.ne']
  · have hinner0 : inner ℝ v (‖((w : W) : H)‖⁻¹ • ((w : W) : H)) = 0 := by
      rw [inner_smul_right]
      have hker : φ (w : W) = 0 := LinearMap.mem_ker.mp hw_mem
      have hvw : inner ℝ v ((w : W) : H) = 0 := hker
      simp [hvw]
    have hnorm1 : ‖‖((w : W) : H)‖⁻¹ • ((w : W) : H)‖ = 1 := by
      rw [norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr hnorm_pos.le), inv_mul_cancel₀ hnorm_pos.ne']
    have hbound := hQ (‖((w : W) : H)‖⁻¹ • ((w : W) : H))
    rw [hinner0, hnorm1] at hbound
    linarith

private lemma rpow_neg_half_gt_of_lt {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hab : a < b ^ 2) :
    1 / b < a ^ (-(1 / 2 : ℝ)) := by
  have ha_nonneg : 0 ≤ a := ha.le
  rw [Real.rpow_neg ha_nonneg, one_div, one_div, inv_lt_inv₀ hb (Real.rpow_pos_of_pos ha _)]
  have hsq : (a ^ (1 / 2 : ℝ)) ^ 2 = a := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul ha_nonneg]
    norm_num
  nlinarith [Real.rpow_pos_of_pos ha (1 / 2 : ℝ), hsq]

private lemma rpow_neg_half_lt_of_gt {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hab : b ^ 2 < a) :
    a ^ (-(1 / 2 : ℝ)) < 1 / b := by
  have ha_nonneg : 0 ≤ a := ha.le
  rw [Real.rpow_neg ha_nonneg, one_div, one_div, inv_lt_inv₀ (Real.rpow_pos_of_pos ha _) hb]
  have hsq : (a ^ (1 / 2 : ℝ)) ^ 2 = a := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul ha_nonneg]
    norm_num
  nlinarith [Real.rpow_pos_of_pos ha (1 / 2 : ℝ), hsq]

theorem unit_square_g7_count_implication
    (lam : ℕ → ℝ)
    (hbr : ∀ j : ℕ, 1 ≤ j →
      (((j : ℝ) * Real.pi) ^ 2 + 2) ^ (-(1 / 2 : ℝ)) ≤ lam j ∧
      lam j ≤ ((((j - 1 : ℕ) : ℝ) * Real.pi) ^ 2 + 2) ^ (-(1 / 2 : ℝ)))
    (N : ℕ)
    (hN_lo : ∀ j : ℕ, 1 ≤ j → j ≤ N → (1 / 7 : ℝ) < lam j)
    (hN_hi : ∀ j : ℕ, N < j → lam j ≤ (1 / 7 : ℝ)) :
    (1 / 7 : ℝ) < lam 2 ∧ lam 4 < (1 / 7 : ℝ) ∧ 2 ≤ N ∧ N ≤ 3 := by
  have hpi_lo : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have hpi_hi : Real.pi < 3.15 := Real.pi_lt_d2
  have h2_lo : (1 / 7 : ℝ) < lam 2 := by
    have hle := (hbr 2 (by norm_num)).1
    have ha_pos : (0 : ℝ) < ((2 : ℝ) * Real.pi) ^ 2 + 2 := by positivity
    have hab : ((2 : ℝ) * Real.pi) ^ 2 + 2 < (7 : ℝ) ^ 2 := by
      have hsq : Real.pi ^ 2 < (3.15 : ℝ) ^ 2 := sq_lt_sq' (by linarith) hpi_hi
      nlinarith
    have hlt := rpow_neg_half_gt_of_lt ha_pos (by norm_num : (0 : ℝ) < 7) hab
    have hnorm : (((2 : ℕ) : ℝ) * Real.pi) ^ 2 + 2 = ((2 : ℝ) * Real.pi) ^ 2 + 2 := by norm_num
    rw [hnorm] at hle
    linarith
  have h4_hi : lam 4 < (1 / 7 : ℝ) := by
    have hle := (hbr 4 (by norm_num)).2
    have ha_pos : (0 : ℝ) < ((3 : ℝ) * Real.pi) ^ 2 + 2 := by positivity
    have hab : (7 : ℝ) ^ 2 < ((3 : ℝ) * Real.pi) ^ 2 + 2 := by
      have hsq : (3 : ℝ) ^ 2 < Real.pi ^ 2 := sq_lt_sq' (by linarith) hpi_lo
      nlinarith
    have hlt := rpow_neg_half_lt_of_gt ha_pos (by norm_num : (0 : ℝ) < 7) hab
    have hnorm : ((((4 - 1 : ℕ) : ℝ) * Real.pi) ^ 2 + 2) = ((3 : ℝ) * Real.pi) ^ 2 + 2 := by norm_num
    rw [hnorm] at hle
    linarith
  have hN2 : 2 ≤ N := by
    by_contra hlt
    have hN_lt : N < 2 := Nat.lt_of_not_ge hlt
    have hle := hN_hi 2 hN_lt
    linarith
  have hN3 : N ≤ 3 := by
    by_contra hgt
    have h4_le : 4 ≤ N := Nat.lt_of_not_ge hgt
    have hlt := hN_lo 4 (by norm_num) h4_le
    linarith
  exact ⟨h2_lo, h4_hi, hN2, hN3⟩

theorem unit_square_g2_count_implication
    (z : ℝ) (hz : 0 < z) (lam : ℕ → ℝ)
    (hbr : ∀ j : ℕ, 1 ≤ j →
      lam j ≤ ((((j - 1 : ℕ) : ℝ) * Real.pi) ^ 2 + 2 * z) ^ (-(1 / 2 : ℝ)))
    (h1 : (1 / 2 : ℝ) < lam 1)
    (N : ℕ)
    (hN_lo : ∀ j : ℕ, 1 ≤ j → j ≤ N → (1 / 2 : ℝ) < lam j)
    (hN_hi : ∀ j : ℕ, N < j → lam j ≤ (1 / 2 : ℝ)) :
    lam 2 < 1 / Real.pi ∧ (1 / Real.pi : ℝ) < 1 / 2 ∧ N = 1 := by
  have hpi_lo : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have hpi_pos : 0 < Real.pi := by linarith
  have hlam2_lt : lam 2 < 1 / Real.pi := by
    have hle := hbr 2 (by norm_num)
    have ha_pos : (0 : ℝ) < Real.pi ^ 2 + 2 * z := by positivity
    have hab : Real.pi ^ 2 < Real.pi ^ 2 + 2 * z := by linarith
    have hlt := rpow_neg_half_lt_of_gt ha_pos hpi_pos hab
    have hnorm : ((((2 - 1 : ℕ) : ℝ) * Real.pi) ^ 2 + 2 * z) = Real.pi ^ 2 + 2 * z := by norm_num
    rw [hnorm] at hle
    linarith
  have hpi_inv : (1 / Real.pi : ℝ) < 1 / 2 := by
    rw [one_div_lt_one_div hpi_pos (by norm_num : (0 : ℝ) < 2)]
    linarith
  have hN1_ge : 1 ≤ N := by
    by_contra hlt
    have hN0 : N < 1 := Nat.lt_of_not_ge hlt
    have hle := hN_hi 1 hN0
    linarith
  have hN1_le : N ≤ 1 := by
    by_contra hgt
    have h2_le : 2 ≤ N := Nat.lt_of_not_ge hgt
    have hlt := hN_lo 2 (by norm_num) h2_le
    linarith
  exact ⟨hlam2_lt, hpi_inv, le_antisymm hN1_le hN1_ge⟩

end TiltedDirac
