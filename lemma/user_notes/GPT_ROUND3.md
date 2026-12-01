# Round 3 of the parallel chats, Dec 2026 (taken as given)

## B3₂: REFUTED [proved]
- **Schur reduction.** For a fixed anchor p, positivity of S_μ(p) on rank-one tests z⊗y (z ⊥ p), called B3₁, is EXACTLY equivalent to the sharp margin for all planes containing p. B3₂ is strictly stronger.
- **GHZ₂₁ complementary-word rank-2 truncations:** the exact minimum is 3/5 − μ₂₁ > 0.
- **B3₂ counterexample at n = 30** (exact rational, 29×29 symmetric-binary reduction).
  - Anchor p = (α₀ + α₊ + α₋)/√3, where α₀ = |00⟩a₀^{⊗28}, α₊ = |01⟩a₊^{⊗28}, α₋ = |10⟩a₋^{⊗28}, with a₀ = |0⟩ and a_± = (|0⟩ ± 2|1⟩)/√5.
  - Bob vectors β_j = |22⟩a_j^{⊗28}. Test vector v = P_p^⊥(α₀β₀ + α₊β₊), with Schmidt rank 2.
  - Value ∈ (−1162, −1161)·10⁻⁹.
- **Every-anchor failure at n = 31** on p ⊗ span{0,1}, where the sharp margin holds by factorisation.

## E3: hunt [numerical + exact]
- **Zero counterexamples.**
- **GHZ_m ⊗ qubit planes:** exact min R/μ = (r^{⌊m/2⌋} + r^{⌈m/2⌉})/(2r^m), which is large. Perturbations don't change it.
- **H₂.** Fixed frames give a minimum of 1.041 (n = 8). Adaptive searches converge to the equality cone (1 + 1e−10, at distance ~1e−6).
- **Three-component spans.** Optimisation reaches 1 + 2e−16 (exact, positive). Exact product-free family C_t = uu† + vv† (u = p₀ + tp₂, v = p₁ + tp₂) → equality as t → 0. So product-free planes have no uniform gap above μ.
- **Mixed GHZ/H₁:** minimum 1.0073 (n = 3).
- **Next:** a distance-constrained adversarial search, H₂ with high co-range charge.

## D3: physical-coefficient SCI certificate [proved + numerical]
- **Rank-restricted certificate (D3.1).** R_n ≥ m_i(1 − p_i/3) − b_i/15, with b_i = q_{n−1}(Tr_i C)/‖C‖². Uses I − P separable.
- **D3.2** uses the rank-2 supremum u_i^{(2)}.
- **Cross-site compatibility.** FC1 is the joint Gram hierarchy with low-rank extensions. FC2 gives H_i, N_i from the double-slice H_{ij}, N_{ij}. FC3 (n = 3): rank(N_i − H_i) ≤ 17.
- **Theorem D3-A.** At n = 3, if some p_i ≤ 9/20 then SCI holds with κ = 1. For general n: p_i ≤ 6/5 and b_i ≤ μ_{n−1}(6 − 5p_i).
- **Failures.** Original certificate: all-site failure on |0ⁿ⟩⟨0ⁿ| + |1ⁿ⟩⟨1ⁿ|. D3.1: all-site failure on open sets for every n ≥ 3, e.g. x = 10|000⟩ + |201⟩ + |120⟩ + |012⟩, y = |111⟩, C = xx† + 103yy†.
- **D3.3 [proved].** Physical contractions have coefficient Z = M ⊗ I₂ with M of rank 1. Let λ°_i be the minimum over traceless M of the 8-dimensional pencil (Ĥ_i, N̂_i). Then R_n ≥ max{m_i, λ°_i}(1 − p_i/3) − b_i/15.
  - It repairs the D3.1 counterexample: λ° ≥ 1/5 and R₃ ≥ 0.1007.
  - **Numerical:** κ_cert minima 0.966 (n = 3), 1.335 (n = 4), 1.422 (n = 5); 300/300 pass κ = 0.8. GSCI gives exactly 62/65.
- **CONJECTURE D3-F.** max_i[λ°_i(1 − p_i/3) − b_i/15] ≥ μ_n + (12/25)(m(C) − μ_{n−1}). This is SCI with κ = 4/5, so it would give the full sharp margin by induction.

## C3: K-component product spans [proved pieces]
- **Exact K²×K² Hadamard form.** G_i = A_i ⊗ B̄_i, H_i = G_i − (2/5)t_i t_i†. The rank-free version is FALSE: D = I₃ gives R₂ = −1367/12500.
- **Separation theorem (any K, arbitrary co-range, any rank).**
  - Let f(c) = (√(c⁴ + 7c² + 1) + 1 − c²)/3 ≤ (2 + c)/3.
  - Condition: λ_max(𝓡 + 𝓔/3) ≤ 2/3, with 𝓡_jl = Π_i f(c_{i,jl}) and 𝓔_jl = Π_i c_{i,jl}.
  - Simple sufficient form: T_n ≥ 3 log(2(K − 1)).
- **Common orthogonal marker site.** The exact rank-2 minimum is R/μ = 3 − 2r_* ≥ 1, with an extension to independent spectators.
- **Open:** generic unseparated K = 3. Note: all fixed K at all n would be the whole problem (K = 3ⁿ).

## A3: H_{≤2} [proved pieces + obstructions]
- **Numerical:** H₂ and H_{≤2} pass at n ≤ 6 (40/40).
- **Exact excitation expansion (A3.3).** Q̃ = Σ_{|J|≤k} F_J†(N^{⊗J} ⊗ I)F_J, with N = I₂ ⊗ D^{−1} − (2/3)|Ω₂⟩⟨Ω₂|, spec N = {−1/3, 1, 1, 1, 5/3, 5/3}.
- **Phase-absorption identity (A3.5):** the residual B has λ_min = −1/3.
  - Exact H₂ frame with a negative residual: −1165/3042.
  - n = 10 H_{≤4} frame where EVERY vacuum at the designated site leaves a negative residual (≤ −2503/421875).
- **Theorem A3-P.** If the co-range excitation patterns are separated (|B_α Δ B_β| > 2k), then R ≥ μ_n for k ≤ 2, and R ≥ 5^{−k}r^{n−k} for every k.
- **Homogeneous H₂ by Bob sector c.** c = 0 exact; c = 1 by the H₁ adjoint; c = n proved; separated patterns proved. Open: unrestricted patterns with 2 ≤ c ≤ n − 1.
- **Remaining target:** joint control of the mixed-sign pair terms −(1/3)(P_i ⊗ N_{+,j} + N_{+,i} ⊗ P_j).
