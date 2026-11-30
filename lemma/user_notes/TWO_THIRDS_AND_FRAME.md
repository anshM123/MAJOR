# User's results, 30 Nov 2026: the 2/3 comparison theorem and the six-frame identity (taken as given)

Definitions: ℓ = inf_{n, 0 < rank C ≤ 2} q_n(C)/‖C‖²_F. The endpoint is equivalent to ℓ = 0, and −½ ≤ ℓ ≤ 0 holds unconditionally. β_N is the minimum of q_N(Π)/2 over real strongly balanced rank-two projectors.

1. Comparison theorem: liminf_{N odd → ∞} β_N ≥ (2/3)ℓ.
   - Step A, no-click contraction. Q_i = I − Ω_i/3 is separable across the replicas, so contracting any set S against Q_S gives a nonnegative mixture of rank-≤2 residuals. Hence ⟨ξ, Q_S H_{S^c} ξ⟩ ≥ ℓ⟨ξ, Q_S ξ⟩. Averaging over |S| = r with a_r(K) = C(N−K,r)/C(N,r) gives
     q_N(C)/‖C‖² ≥ ℓ E[a_r(K)] − r/(2N).
   - Step B, upper tail. E[C(K,k)] ≤ 2 C(N,k) 3^{−k}, so Pr(K/N ≥ c) → 0 for every c > 1/3, uniformly over rank-two C.
   - Step C. Strong balance gives E[K/N] = 1/9. The chord bound then gives limsup E[a_r(K)] ≤ 1 − 1/(9c), which tends to 2/3 as c ↓ 1/3.
   - Consequence: if some balanced sequence has β_N ≤ (2/3 + η)ℓ + o(1), then ℓ = 0. Even-length GHZ padding attains no-click probability 2/3, so the constant 2/3 is sharp for this method.
2. Six-frame identity.
   - Across one site, V = (1/√3) Σ_i |i⟩⊗U_i, and strong balance gives U_i†U_j = δ_ij I₂.
   - So U: ℂ³⊗ℂ² → (ℂ³)^{⊗(N−1)} is an isometry. Set X(A) = U(A⊗I₂)U†.
   - Put D = E_x q_{N−1}(X(xx†)) and O = E_{x⊥y} q_{N−1}(X(xy†)), with x, y Haar-random orthonormal in ℂ³.
   - Then q_N(Π) = O − D/6, so RI is equivalent to (FC): D < 6O.
3. Obstruction. The residual form L = (101/100)I − ½Ω₂ + ¼Ω₃ is strictly positive and strictly PPT, yet it gives O = 1/50 and D = 13/25, so O − D/6 = −1/15. It embeds into a real strongly balanced 7-qutrit code. It is not a Werner tensor power, so it is not a counterexample to RI. But it shows that (FC) must use the specific Werner tensor coefficients.

Open targets: (FC) D < 6O using the Werner structure, or a balancing construction that keeps more than 2/3 of the negativity.
