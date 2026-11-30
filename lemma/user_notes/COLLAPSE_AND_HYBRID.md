# User's results, 30 Nov 2026 (2): structure versus randomness — counterexample and robust collapse (taken as given)

Setting: Π = VV†, V†V = I₂, every vector of ran V has marginals I₃/3. N_ij(H) = Tr_{{i,j}^c}(V H V†).

## 1. Large pair correlations without one logical axis (exact)
- V_cat = (1/√6) Σ_{j=0..3} Σ_a |v_ja⟩^{⊗m} ⊗ |T_ja⟩⟨u_j|, where B_0..B_3 are four real qutrit bases (computational, and 45° rotations in the 01, 12, 02 planes), u_j ∈ {|0⟩,|1⟩,|+⟩,|−⟩}, and the T_ja are orthogonal tags built from real maximally entangled pairs. The whole plane is exactly balanced.
- B_j = (1/3) Σ_a |v_ja v_ja⟩⟨v_ja v_ja|, so ρ_ij = (1/4) Σ_j B_j, with spec (1/3, 5/24, 5/24, 1/12 ×3, 0 ×3).
- N_ij(Z) = (B_0 − B_1)/2 and N_ij(X) = (B_2 − B_3)/2, so ‖N(Z)‖² = 1/18, ‖N(X)‖² = 7/72, ⟨N(Z), N(X)⟩ = 0, on every bulk pair.
- So the common-direction conclusion needs a near-sharpness assumption.

## 2. Large correlations, yet no approximate flags
- Take a ternary linear code L ⊂ F_3^m of dimension m/2 with d(L), d(L^⊥) > m/10 (random subspace). χ_L is then ⌊m/10⌋-uniform.
- V_rand = |χ_L⟩ ⊗ (|T_13⟩⟨0| + |T_14⟩⟨1|) and V = (V_cat + V_rand)/√2, padded to odd length with a 3-qutrit balanced spectator.
- On bulk pairs: a_ij = 31/128, b_ij − a_ij = 11/128 and Cov(H_i, H_j) = 7/1728 > 0, using a_ij = 9 Tr ρ_ij² − 1 and b_ij − a_ij = (9/4) Σ_σ ‖N_ij(σ)‖².
- For any flag space of M product-over-blocks vectors (pair factors may be entangled), ½ Tr(P_flags Π) ≤ ½ + M/(2·3^{|A|}).
- So with M = e^{o(N)} branches the captured weight is ≤ ½ + o(1). The naive inverse lemma "large pair correlations ⇒ low-branch flag approximation" is false.

## 3. Robust collapse theorem
- Notation: M_s(X) = X − s Tr(X) I, so q_{N,s}(C) = ⟨C, M_s^{⊗N}(C)⟩.
- Flags: f_a = ⊗_j f_{a,j} for a = 1..M, with separation D = min_{a≠b} Σ_j (1 − |⟨f_{a,j}, f_{b,j}⟩|).
- Constants: η_s = (1 − |1−3s|)/(3 − |1−3s|), so η_{1/2} = 1/5 and η_{2/5} = 2/7; γ = (M−1)e^{−D}.
- **Theorem.** Suppose ran C and ran C† lie in H_R ⊗ span{f_a}, γ < 1, and q_{N,s}(C) ≤ −δ‖C‖². Then some rank-≤2 C_R on the residual sites satisfies
  q_{|R|,s}(C_R)/‖C_R‖² ≤ −δ(1−γ)² + (M²−1) e^{−η_s D}.   (A)
- Key step, uniform interference: z ≤ 1 − η_s(1 − c) for unit dyads (B). This gives the exact expansion q = Σ w_ab q(Z_ab) + R, with 0 < w_ab ≤ 1 and |R| ≤ (M²−1)e^{−η_s D}‖Z‖².
- Stability: if ℓ = ½ Tr[(I − P_flags)Π], then |q(Π) − q(P Π P)|/2 ≤ 2√(2ℓ), so δ is replaced by δ − 2√(2ℓ).

## 4. Hybrid flags
- A 2-uniform branch f_a against any f_b has p_i = 1/9 and p_ij = 1/81. Cantelli then gives
  ‖M_s^{⊗m}(|f_a⟩⟨f_b|)‖²_F ≤ 32/(m+32) + |1−3s|^{m/9}.   (C)
- This holds for the mapped dyad's norm, so it controls interference with every other dyad.
- Hybrid collapse: interference error ε_m = (M²−1) max{e^{−η_s D}, √(32/(m+32) + |1−3s|^{m/9})}, which is o(1) for fixed M, provided the flag Gram matrix is close to I.

## 5. Exact stabilizer-pair collapse
- An exact weight-two Weyl stabilizer pair is locally the repetition space E = span{|00⟩, |11⟩, |22⟩}.
- For s ≤ ½, W_E = Σ_{a≠b}|ab⟩⟨ab| + (1−s)² Σ_a |aa⟩⟨aa| + s² Σ_{a≠b}|aa⟩⟨bb| is separable with 0 ⪯ W_E ⪯ I.
- So for k disjoint exact pairs, q_N(C) = Σ_α q_{N−2k}(C_α) with Σ‖C_α‖² ≤ ‖C‖²: a lossless transfer.
- Approximate pairs: if |Tr(Π E_j)/2| ≥ 1 − ε_j, the escaped weight is ℓ ≤ (4/3) Σ ε_j.

## 6. Frontier
- Done: random-branch collapse (C); separated-flag collapse (A); stabilizer-pair removal.
- False: "large pair correlations ⇒ pure flag structure", in the vanishing-error, low-branch form.
- **Open:** a universal hybrid decomposition. Every exceptional balanced plane should split into a controlled number of separated flag branches plus branches with vanishing Werner-map norm, keeping rank-two residual contractions. The error control under iterated reductions is also open.
