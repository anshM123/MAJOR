# Smaller chats, round 5: L1 (H₂) and L3 (stability). Taken as given.

## L1: homogeneous H₂ [numerical]
- **Setup.** Frame V_ij ∈ ℂ^{4×2} with Σ V_ij†V_ij = I₂. After whitening, the target is Q̃_c ⪰ (r^c/3)I.
- **Tests.** 186 full-sector eigenvalue tests for n = 3…8. The minimum is 0.12 every time, attained by product-plane controls.
  - Minimum R/μ by c: 1, 5/3, 25/9, … (= r^{2−c}).
- **CONJECTURE (H2*).** Q̃_c ⪰ (3/25)I for 2 ≤ c ≤ n. This gives R ≥ r^{2−c}μ_n.

## L3: stability [proved + numerical]
- **Tilted-spectator benchmark [proved].** F_n(δ) ≤ f(δ) = 1 + (8/3)[√(1−δ²) − (1−δ²)] = 1 + (4/3)δ² − δ⁴/3 − … So any uniform quadratic coefficient is ≤ 4/3.
- **Exact normal Hessian, ALL n [proved].**
  - Expand around C₀ = (P/√2) ⊗ |0⟩⟨0|^{⊗(n−1)} via the rank-2 Schur chart. The quadratic coefficient h_n(E) includes the curvature term (2√2/μ)Re⟨(T^{⊗n}C₀)_{⊥⊥}, DB⟩.
  - Diagonalised with a_k = (5/3)^k, b_k = (2/3)^k. The spectator modes are a_k − 1 ± b_k, 5a_k − 1 ± b_k and 5a_k − 1 ± 4b_k.
  - The only zero modes are tangent to the equality cone.
  - **h_n(E) ≥ (4/3)‖E‖² on the normal space, uniformly in n** (Hessian eigenvalue 8/3).
- **Normal-slice distance theorem [proved].** If C = αC₀ + N with N normal to the cone and ‖N‖ = δ ≤ 1/2, then d(C, M_n) = δ exactly, at any rank and any n.
  - Key bound: ‖Π_normal(E − F·C₀)‖ ≤ √3(1 − F).
- **Search [numerical].** 1185 starts, n = 3…8, δ = 0.02…0.3. Nothing below 1. At n = 8: min R/μ = 1.000533 (δ = 0.02) and 1.11307 (δ = 0.3). Fitted c(n) ≈ 1.26–1.28.
- **New extremal family.** C = (P/√2) ⊗ |p⟩⟨q|, where p = Σ f_k D_{m,k} (Dicke) and q flips the sign of the odd-k amplitudes.
  - Three-component version [proved]: R/μ = 1 + (4/3)δ² − (7/6 − 5/(6(n−1)))δ⁴ + O_n(δ⁶).
- **CONJECTURE (uniform stability).** R_n ≥ μ_n(1 + c·d²), with c = 1 as the suggested target.
- **Next analytic target:** control the higher-order remainder uniformly in n. This would give a fixed-radius tube (earlier tubes shrank like (13/15)^n).
