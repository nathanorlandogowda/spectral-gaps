
/-! ## Root existence (intermediate value theorem) and the three gap inequalities -/

theorem r_cont (a b c d e j : ℝ) : Continuous (r a b c d e j) := by
  have : r a b c d e j = fun t => r a b c d e j t := rfl
  rw [this]; unfold r; fun_prop

theorem pK_cont (a b c d e j : ℝ) : Continuous (pK a b c d e j) := by
  have : pK a b c d e j = fun t => pK a b c d e j t := rfl
  rw [this]; unfold pK; fun_prop

theorem root_between_dec (f : ℝ → ℝ) (hf : Continuous f) (a b : ℝ) (hab : a < b)
    (ha : 0 < f a) (hb : f b < 0) : ∃ x, a < x ∧ x < b ∧ f x = 0 := by
  obtain ⟨x, ⟨hx1, hx2⟩, hfx⟩ := intermediate_value_Ioo' hab.le hf.continuousOn ⟨hb, ha⟩
  exact ⟨x, hx1, hx2, hfx⟩

theorem root_between_inc (f : ℝ → ℝ) (hf : Continuous f) (a b : ℝ) (hab : a < b)
    (ha : f a < 0) (hb : 0 < f b) : ∃ x, a < x ∧ x < b ∧ f x = 0 := by
  obtain ⟨x, ⟨hx1, hx2⟩, hfx⟩ := intermediate_value_Ioo hab.le hf.continuousOn ⟨ha, hb⟩
  exact ⟨x, hx1, hx2, hfx⟩

/-- the sum-zero block of G_j: eigenvalues 0 and -(c+d) -/
theorem block_G (c d t : ℝ) :
    Matrix.det (t • (1 : Matrix (Fin 2) (Fin 2) ℝ) - !![-c, d; c, -d]) = t * (t + (c + d)) := by
  simp [Matrix.det_fin_two]; ring

/-- the sum-zero block of the complement: eigenvalues 0 and c+d -/
theorem block_Gbar (c d t : ℝ) :
    Matrix.det (t • (1 : Matrix (Fin 2) (Fin 2) ℝ) - !![c, -d; -c, d]) = t * (t - (c + d)) := by
  simp [Matrix.det_fin_two]; ring

/-- Theorem A core: Q_j (e = e_A) has eigenvalues x1 < x2 above tau_A and the eigenvalue -(c+d);
    hence (lambda_2 + c + d)/W > (j+2)/(2j+3), with j = s^2+1. -/
theorem thmA (s : ℝ) : ∃ x1 x2, tauA s < x1 ∧ x1 < x2 ∧
    Matrix.det (x1 • (1 : Matrix (Fin 5) (Fin 5) ℝ) - Qm (pa s) (pb s) (pc s) (pd s) (eA s) (s^2+1)) = 0 ∧
    Matrix.det (x2 • (1 : Matrix (Fin 5) (Fin 5) ℝ) - Qm (pa s) (pb s) (pc s) (pd s) (eA s) (s^2+1)) = 0 ∧
    Matrix.det ((-(pc s + pd s)) • (1 : Matrix (Fin 5) (Fin 5) ℝ) - Qm (pa s) (pb s) (pc s) (pd s) (eA s) (s^2+1)) = 0 ∧
    (s^2+3)/(2*s^2+5) < (x1 + (pc s + pd s)) / WA s := by
  have hW := WA_pos s
  obtain ⟨x1, h1, h2, h3⟩ := root_between_dec _ (r_cont _ _ _ _ _ _) (tauA s) (WA s / 2)
    (by linarith [A_half_gt_tau s]) (A_r_tau_pos s) (A_r_half_neg s)
  obtain ⟨x2, h4, h5, h6⟩ := root_between_inc _ (r_cont _ _ _ _ _ _) (WA s / 2) (WA s)
    (by linarith) (A_r_half_neg s) (A_r_W_pos s)
  refine ⟨x1, x2, h1, by linarith, ?_, ?_, ?_, ?_⟩
  · rw [det_Qm, h3, mul_zero]
  · rw [det_Qm, h6, mul_zero]
  · rw [det_Qm, qA_zero, mul_zero]
  · rw [lt_div_iff₀ hW]; simp only [tauA] at h1; linarith

/-- Theorem B core: the complement quotient (e = e_B) has the eigenvalue c+d, an eigenvalue y > c+d and an
    eigenvalue z < -tau_B; hence (c + d - z)/W > (j+2)/(2j+3). -/
theorem thmB (s : ℝ) : ∃ y z, pc s + pd s < y ∧ z < -(tauB s) ∧
    Matrix.det (y • (1 : Matrix (Fin 5) (Fin 5) ℝ) - QK (pa s) (pb s) (pc s) (pd s) (eB s) (s^2+1)) = 0 ∧
    Matrix.det (z • (1 : Matrix (Fin 5) (Fin 5) ℝ) - QK (pa s) (pb s) (pc s) (pd s) (eB s) (s^2+1)) = 0 ∧
    Matrix.det ((pc s + pd s) • (1 : Matrix (Fin 5) (Fin 5) ℝ) - QK (pa s) (pb s) (pc s) (pd s) (eB s) (s^2+1)) = 0 ∧
    (s^2+3)/(2*s^2+5) < ((pc s + pd s) - z) / WB s := by
  have hW := WB_pos s
  have hcd := C_cd_pos s
  obtain ⟨y, h1, h2, h3⟩ := root_between_inc _ (pK_cont _ _ _ _ _ _) (2*(pc s + pd s)) (WB s)
    (by linarith [B_W_gt_2cd s]) (B_pK_2cd_neg s) (B_pK_W_pos s)
  obtain ⟨z, h4, h5, h6⟩ := root_between_inc _ (pK_cont _ _ _ _ _ _) (-(WB s)) (-(tauB s))
    (by linarith [B_W_gt_tau s]) (B_pK_mW_neg s) (B_pK_mtau_pos s)
  refine ⟨y, z, by linarith, h5, ?_, ?_, ?_, ?_⟩
  · rw [det_QK, h3]
  · rw [det_QK, h6]
  · rw [det_QK, pK_zero]
  · rw [lt_div_iff₀ hW]; simp only [tauB] at h5; linarith

/-- Theorem C core (Nordhaus–Gaddum): Q_j with e = e_B has two eigenvalues above tau_B;
    with thmB, lambda_2(G) + lambda_{j+2}(complement) > (j+2)/(2j+3) W. -/
theorem thmC (s : ℝ) : ∃ x1 x2, tauB s < x1 ∧ x1 < x2 ∧
    Matrix.det (x1 • (1 : Matrix (Fin 5) (Fin 5) ℝ) - Qm (pa s) (pb s) (pc s) (pd s) (eB s) (s^2+1)) = 0 ∧
    Matrix.det (x2 • (1 : Matrix (Fin 5) (Fin 5) ℝ) - Qm (pa s) (pb s) (pc s) (pd s) (eB s) (s^2+1)) = 0 ∧
    (s^2+3)/(2*s^2+5) < (x1 + (pc s + pd s)) / WB s := by
  have hW := WB_pos s
  obtain ⟨x1, h1, h2, h3⟩ := root_between_dec _ (r_cont _ _ _ _ _ _) (tauB s) (WB s / 2)
    (by linarith [C_half_gt_tau s]) (C_r_tau_pos s) (C_r_half_neg s)
  obtain ⟨x2, h4, h5, h6⟩ := root_between_inc _ (r_cont _ _ _ _ _ _) (WB s / 2) (WB s / 2 + pc s)
    (by linarith [pc_pos s]) (C_r_half_neg s) (C_r_halfc_pos s)
  refine ⟨x1, x2, h1, by linarith, ?_, ?_, ?_⟩
  · rw [det_Qm, h3, mul_zero]
  · rw [det_Qm, h6, mul_zero]
  · rw [lt_div_iff₀ hW]; simp only [tauB] at h1; linarith
