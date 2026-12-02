# Super agent on SUPER_PROMPT_O1 (pasted by user). Full note and code stayed in the super agent's sandbox (not available here).

**PROVED (claimed):** for 0 ≤ t ≤ 1, if three of φ₀, φ₁, χ₀, χ₁ are sitewise products (the fourth arbitrary, entangled across
every cut), then |Z| ≤ B′_t + √(e₀₀e₁₁) (⇒ (O1)).
Proof sketch: relabel to φ₀ = ⊗a_j, φ₁ = ⊗b_j, χ₀ = ⊗c_j, χ₁ = d. Per site v_j = (⟨a_j|⊗I)G_j(|b_j⟩⊗|c_j⟩),
H_j = (⟨b_j|⊗I)(G_j−I)(|b_j⟩⊗I), e_j = ⟨a_jc_j|(G_j−I)|a_jc_j⟩, parity effects C_{j,r} (compressed against c_j), pattern
probabilities p_{j,r} of a_j⊗b_j. One-site (P1) holds uniformly in the fourth vector ⇒ (convex separation) decomposition
v_j = Σ_r β^r√p_{j,r} C_{j,r}^{1/2}ξ_{j,r} + √e_j H_j^{1/2}η_j, ‖ξ‖, ‖η‖ ≤ 1, independent of d. Tensor-expand; no-H terms ≤ B′_t;
rest by Cauchy–Schwarz: √(Π(1+e_j) − 1)·√(⟨d|⊗(I+H_j) − I|d⟩) = √(e₀₀e₁₁).
Also claimed: sharper version keeping local pattern weights; extension with anchored blocks ⊗ one internally entangled
half-spectator block.

**REFUTED (claimed, exact):** a "matching excitation patterns only" simplification for two product anchors + two entangled
one-states: m = d = 2, t = 2/3, φ₀ = (1,0,0,0), φ₁ = (1,−2,−2,0)/3, χ₀ = (48,36,20,15)/65, χ₁ = (−2,−1,0,−2)/3; squared gap
12464/426465. Not a counterexample to (O1)/TPA.

**Calibration:** anchored two-site GHZ: |Z| = 4/9 = B′_t, B_t = 31/36 — saturates (Pk)/TPA, (O1) slack 5/18.

**Claude's assessment:** the main theorem coincides with agentTPA Corollary 1.1 (φ₀, φ₁, χ₀ products ⇒ (P1) for every χ₁,
proved there by the same mechanism: agentTPA Lemma 2 support-function/separation form + Theorem 1 one-sided tensor
stability), so it is an independent re-derivation, not a new class. The half-spectator extension matches agentTPA Cor 1.2.
Remaining gap agreed: two product anchors with both one-states entangled (agentTPA gap; agentO1B Conjecture P is the
U-product analogue); and (O1) is only the orthogonal-support subcase of case (E).
