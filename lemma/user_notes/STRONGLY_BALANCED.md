# User's symbolic results on the strongly balanced reduction (30 Nov 2026)

Transcribed from the user's message; Claude checked the steps noted at the end.

Setup: Π is a real strongly balanced rank-two projector on (ℂ³)^{⊗N}. Put ξ = vec Π/√2 and P_i = Ω_i/3 (the normalised maximally entangled projector at site i). The X_i are the outcomes of the commuting measurements P_i on ξ, and K = Σ X_i. Then q_N(Π) = 2E[(−½)^K].

1. Moments and variance.
   - E X_i = 1/9 and E[X_iX_j] = (1 + b_ij)/81, where b_ij = ½Σ_{supp E={i,j}}‖ΠEΠ‖²_F.
   - Hence Cov(X_i,X_j) = b_ij/81 ≥ 0 and Var K = (8N + 2B_2)/81.
2. Decorrelated-subset theorem. Let w be a probability vector and D(w) = 8Σw_i² + 2Σ_{i<j}w_iw_j b_ij. Then
       q_N(Π) ≥ −D/(D + (1 − 9s‖w‖_∞)²) − 2^{−s}
   for every integer s with 9s‖w‖_∞ < 1 (proof via Cantelli's inequality).
   - Consequence: q_N ≥ −(1+o(1))κ_N with κ_N = min_w D(w).
   - So vanishing error holds for any family with subsets S_N, |S_N| → ∞, and Σ_{i<j∈S_N} b_ij = o(|S_N|²).
3. Logical-information compatibility. Let V be the isometry with VV† = Π and R_T(u) = Tr_{T^c}[V(u·σ)V†]. For disjoint T_i,
       ½Σ_i‖R_{T_i}(u_i)‖₁ ≤ max_{ε∈{±1}^m}‖Σ_iε_iu_i‖₂.
   - Matrix form: put (G_T)_{αβ} = ½Tr[R_T(e_α)R_T(e_β)]. Then Σ_i u_iᵀG_{T_i}u_i ≤ 1 for orthonormal u_i (m ≤ 3).
   - For example, λ₁(G_S) + λ₂(G_T) ≤ 1 when S and T are disjoint.
   - Two-site identity: b_ij − a_ij = (9/2)Tr G_{ij}, with a_ij = ¼Σ_{supp E={i,j}}|Tr ΠE|².
4. Cross-weight constraint. Take disjoint subsystems with Hermitian contractions O_i and put K_S = V†(∏_{i∈S}O_i)V = α_S I + b_S·σ. Then
       ‖Σ_S ε_S b_S‖₂ ≤ Σ_S ε_S α_S   for every ε,
   because V†∏_i(I + ε_iO_i)/2 V ⪰ 0.
5. Strongly balanced code with quadratic two-site correlations (|S|, |T| ≥ 3):
   - a = Σ_g|g^N⟩/√3 and b = Σ_g|g^{|S|}(g+1)^{|T|}⟩/√3;
   - b_ij = 2 for every pair, so κ_N = 2 + 6/N;
   - yet q_N = (4/3)(1 − 2^{−N}) > 0 for odd N.

Claude's check: the steps of 1–4 hold.
- Cantelli applies with λ = 1/9 − s‖w‖_∞.
- Odd K gives (−½)^K ≥ −½, so the K ≤ s part contributes at least −Pr(K ≤ s).
- ‖w‖_∞ ≤ √(D/8) because b_ij ≥ 0.
- (3): the commuting O_i have norm ≤ 1, and the norm of the joint-eigenspace sum is ‖Σε_iu_i‖.
- (4): ‖R‖_F² ≤ ½‖R‖₁² for traceless R. Rescale c_i = ‖R_i‖₁.
- (5): the product of commuting PSD factors is PSD, and a 2×2 matrix is PSD iff α ≥ |b|.
- In example 5, the one-site cross terms vanish because the strings cannot agree off one site.
- Var K matches agent RIasy's formula: 8N/81 + 2B_2/81.

Observation on the fake N = 9 LP point: it has B_2 = A_2 and B_4 = A_4. So every two-site and four-site G_T has zero trace, i.e. G_T = 0, and (4) restricted to those regions is vacuous there.
