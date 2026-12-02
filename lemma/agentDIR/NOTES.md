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

## Update (same day)
- **T8 (T ≤ 8q) is FALSE from n = 5.** GHZ_n⁺ has T/q = (rⁿ + 1)/(rⁿ + (−s)ⁿ) = 8 (n = 3), 7.28 (n = 4), 15.96 (n = 5). It is too lossy because it averages over twist directions.
- **PT′ (λ_min(G) ≤ 5q) is FALSE.** The super agent has an exact n = 7 qubit-supported rank-2 operator with q(C_J) − 5q − (31/50)D_J > N/5000 for EVERY swap J. Its integer certificate covers the whole sphere of swap axes. The operator satisfies the Werner bound (q/N ≈ 0.061 vs μ₇ ≈ 0.0093).
- **Swap symmetrisation identity (super agent, PROVED).** q(C) + q(C_J) = 2[q(C₊) + q(C₋)] ≥ 2rⁿN, where C_± = (C ± C_J)/2 have rank ≤ 1. So q(C_J) ≤ 5q + θD_J with θ < 2 would suffice; θ ≤ 31/50 is refuted, and θ = 2 is equivalent to the target.
- **PT (5q ≥ λ₂ + λ₃ − λ₁) is still ALIVE.** GHZ_n^± satisfies it comfortably for n ≤ 7 (slack ≥ 4μ). Running adversarial searches on qubits at n = 4, 5 (ptq.py).

## PT REFUTED (agentPT, verified independently here)
- Exact qubit-supported rank-2 counterexamples at n = 4, 5, 6, 7, 9. Padding extends them to every n ≥ 4.
- **Verified here (verify_pt_cex5.py):** C = |v⟩⟨v| + |Fv⟩⟨Fv| at n = 5 has rank 2, R/μ = 4.045 (the target is fine), and PT slack (5q − (λ₂+λ₃−λ₁))/μN = −3.07.
- **Exact reformulation:** PT ⟺ λ_min(R) ≤ (3/2)q, where R is the real symmetric-block Gram of K.
- **The needed τ-weight c → 1 as n grows** (ρ₁₀₁ ≈ 59.8), so no fixed-weight frame inequality works.
- Violators are far from equality (q/μN grows like ≈ (√2)ⁿ). Their range and co-range sit in adjacent Hamming-weight sectors.
- **Conclusion:** the swap/twist route (frame choice, T8, PT′, PT, PT_c) is closed. Any replacement must be non-linear in (q, μN), or local to the equality set.
