# Directed term B − B†: the Pauli-twist reformulation (Claude, 2 Dec)

## Setup
- C = UΣW'† (SVD, rank 2). Pauli twists: M_μ = U σ_μ Σ W'† for μ = 0..3, with M₀ = C.
  - All have rank ≤ 2 and ‖M_μ‖² = ‖C‖².
- q = Werner form at s = 2/5, and q'_V = the reversed-orientation form in logical frame V.
- Complete copositivity gives q'_V ≥ r^n‖C‖² = 3μ‖C‖² for every frame V.

## Exact identities (checked numerically at n = 1, 2)
- (I1) min_V q'_V(C) = T(C) − max_{n̂} q(U(n̂·σ)ΣW'†) = T − λ₁(G).
  - T = Tr[ΣW'† L^{⊗n}(P_U) W'Σ].
  - G_ij = Re⟨vec M_i, W^{⊗n} vec M_j⟩ for i, j = 1..3.
  - Derivation: the qubit identity X^{T_L} = (σ_y⊗I)(I⊗Tr_L X − X)(σ_y⊗I), plus V J V† = i n̂·σ.
  - Checked against brute-force minimisation over U(2).
- (I2) Σ_{μ=0}^{3} q(M_μ) = 2T.

## Consequences
- **Proved bound, rewritten:** q(C) + (λ₂ + λ₃ − λ₁) ≥ 6μ‖C‖².
- **CONJECTURE (PT):** 5q(C) ≥ λ₂ + λ₃ − λ₁ (eigenvalues of G).
  - Equivalently: 3q(C) ≥ min_V q'_V(C).
  - (PT) plus the proved bound gives 6q ≥ 6μ‖C‖², i.e. the full sharp target.
- **Numerics:**
  - n = 1: 20 L-BFGS starts give min gap ≈ 1e−12, always at the equality point.
  - n = 2: 12 starts give min gap ≈ 4e−10. Gap = 0 at MANY non-equality points (R/μ ≈ 1.4–1.67), so (PT) is tight on a large set.
  - Families at n = 2, 3 (frame.py): equality (tight), tilted (tight), GHZ±, random, the ua† + vb† killer, C₁₀, GSCI. All satisfy it.
- **Dead variant:** "some frame has dir ≥ −2μ‖C‖²" is FALSE at the tilted spectator.
