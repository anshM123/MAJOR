# Agent RS: proof of the refined star inequality (RS)

**Theorem RS (PROVED).** Let u₀, u₁ ∈ (ℂ²)^{⊗3} (sites A, B, C) be orthonormal, and put
ψ = (u₀⊗|0⟩_L + u₁⊗|1⟩_L)/√2, so that ρ_L = I/2.

For each site j choose its own orthonormal basis (u₊^j, u₋^j) of span{u₀, u₁}. Then

  Σ_{j∈{A,B,C}} [ τ_j + ¼ (C^j₊ − C^j₋)² ] ≤ 3,

where:
- τ_j = ‖T_j‖_F² and T_j = (⟨σ_b^{(j)}σ_c^{(L)}⟩_ψ)_{b,c=1..3};
- C^j_± = √(1 − |α^j_±|²) is the j|rest concurrence of u^j_±;
- α^j_± is the site-j Bloch vector of u^j_±.

These are the agentFOS definitions. RS is FOS Proposition B; the C^j_k there are taken in an arbitrary basis per site.

The proof gives something stronger: a basis-free inequality, **(QI)** below. QI is equivalent to FO♯ at u = v, given a closed form for g_j(U,U) that is NUMERICAL (see RESULTS.md).

**Checks.** Every step is checked numerically in `chk_proof.py` → `chk_proof.out`. The test set is 300 random frames plus GHZ, onesite, F2, the tight family |x⟩_B χ_x, and two W-type frames, with an independent random basis at each site. The algebraic identity of Step 6d is checked exactly in sympy (`sym_id.py` → `sym_id.out`), and its hand derivation in `chk_schouten.py` → `chk_schouten.out`.

## Notation

- Basis choice. A basis of the frame is a direction q ∈ S² on L: u_± = √2 (I⊗⟨±q|)ψ.
  - The site-j Bloch vectors of u_± are α_± = a_j ± T_j q, where a_j = ⟨σ^{(j)}⟩_ψ.
  - Every orthonormal basis of span U arises this way, up to phases, and phases do not enter RS.
- m_j = τ_j − |a_j|².
- θ(ρ) = σ_y ρ^T σ_y = (Tr ρ) I − ρ is the qubit spin flip.
- F(ρ,σ) = (Tr|√ρ√σ|)² is the (squared) Uhlmann fidelity. For qubits with Bloch vectors α, β:
  F = ½(1 + α·β + √(1−|α|²)√(1−|β|²)).
- Two-qubit objects:
  - ρ_jL is the (j, L) marginal of ψ, and ρ̃_jL = Σ ρ̄_jL Σ with Σ = σ_y⊗σ_y.
  - Ψ_j is ψ written as a 4×4 matrix, rows (j, L) and columns (k, l), where {k, l} = {A,B,C}∖{j}. So ρ_jL = Ψ_jΨ_j†.
  - τ̂_j := Ψ_jᵀ Σ Ψ_j, a 4×4 complex symmetric matrix, and Y_j := τ̂_j Σ.
- H := ψᵀ σ_y^{⊗4} ψ, the 4-qubit "n-tangle" amplitude. For the frame, H = −i u₀ᵀ σ_y^{⊗3} u₁.
- e₂(M) := ½[(Tr M)² − Tr M²], the second elementary symmetric function of the eigenvalues of M.

---

## Step 1 (per-site identity; any q)

  τ_j + ¼(C₊ − C₋)² = m_j + 1 − F(θρ_j^₊, ρ_j^₋),

where ρ_j^± = Tr_{¬j} u_±u_±† (Bloch vectors α_±).

*Proof.*
1. θρ₊ has Bloch vector −α₊, so F(θρ₊, ρ₋) = ½(1 − α₊·α₋ + C₊C₋).
2. Use α₊·α₋ = |a|² − |Tq|² and ½(C₊² + C₋²) = 1 − |a|² − |Tq|².
3. Then ¼(C₊ − C₋)² = ½(1 − |a|² − |Tq|²) − ½C₊C₋, and both sides equal τ + ½(1 − |a|² − |Tq|² − C₊C₋). ∎

Check S1: error 4·10⁻¹⁶.

## Step 2 (global identity)

  Σ_j m_j = 1 + 2|H|².

*Proof.* Let ρ = Tr_L ψψ† = ½Π_{span U} on ABC, and set A_w = Σ_{wt P = w} (Tr ρP)², summed over 3-qubit Pauli strings.

1. **Purity.** Tr ρ² = ½, which gives 1 + A₁ + A₂ + A₃ = 4.
2. **Spin flip.** With ρ̃ = σ_y^{⊗3} ρ̄ σ_y^{⊗3} = (1/8)Σ_P (−1)^{wt P} r_P P, we get Tr ρρ̃ = (1/8)(1 − A₁ + A₂ − A₃).
   - Also Tr ρρ̃ = ¼ Σ_{k,l} |u_kᵀ σ_y^{⊗3} u_l|² = ½|H|². The diagonal terms vanish because σ_y^{⊗3} is antisymmetric.
   - Hence 1 − A₁ + A₂ − A₃ = 4|H|².
3. **Cut jL | kl.** Since ρ_L = I/2, Tr ρ_jL² = Tr ρ_kl² gives τ_j + |a_j|² = |a_k|² + |a_l|² + ‖T_kl‖². So Σ_j m_j = Σ_{k<l} ‖T_kl‖² = A₂.
4. Adding 1 and 2 gives A₂ = 1 + 2|H|². ∎

Check S2: error 1·10⁻¹⁵.

## Step 3 (reformulation)

By Steps 1–2, RS is equivalent to

  Σ_j F(θρ_j^{+q_j}, ρ_j^{−q_j}) ≥ 1 + 2|H|²  for all q_A, q_B, q_C.   (3.1)

## Step 4 (data processing; removes the basis)

  F(θρ_j^₊, ρ_j^₋) ≥ F(ρ_jL, ρ̃_jL).

*Proof.* Let ℳ_q be the channel on jL that measures L in the basis {|±q⟩} and records the outcome.

1. ℳ_q(ρ_jL) = ½ρ_j^₊⊗|+⟩⟨+| + ½ρ_j^₋⊗|−⟩⟨−|.
2. Up to phases, σ_y|±q⟩ is the complex conjugate of |∓q⟩. Hence ℳ_q(ρ̃_jL) = ½θρ_j^₋⊗|+⟩⟨+| + ½θρ_j^₊⊗|−⟩⟨−|.
3. For block-diagonal states, √F(ℳρ, ℳρ̃) = ½√F(ρ₊, θρ₋) + ½√F(ρ₋, θρ₊) = √F(θρ₊, ρ₋). The last equality holds because θ is an antiunitary conjugation.
4. Fidelity does not decrease under a channel. ∎

Check S4: the measurement formula holds to 5·10⁻⁹, and the inequality holds with min slack −1·10⁻⁸ (sqrtm roundoff on singular matrices).

**Remark (NUMERICAL, `chk_minq.py`).** The inequality is attained: min_q F(θρ₊, ρ₋) = F(ρ_jL, ρ̃_jL) to 3·10⁻¹³ on 180 sectors. So RS and the basis-free QI below are equivalent; only RS ⇐ QI is needed here.

An Uhlmann alternative to Step 4 also works. F(θρ₊, ρ₋) = max_{W∈U(kl)} |u₊ᵀ(σ_y^{(j)}⊗W)u₋|². Restricting W to symmetric unitaries gives the bound ‖Sym(M₊ᵀσ_yM₋)‖₁², and that symmetric part equals i τ̂_j. This is how QI was found.

## Step 5 (Wootters form)

  F(ρ_jL, ρ̃_jL) = ‖τ̂_j‖₁² = (Σ_i λ_i)²,

where λ_i are the Wootters numbers of ρ_jL (square roots of the eigenvalues of ρρ̃).

*Proof.*
1. Write the polar form Ψ = √ρ V, with VV† the projector onto supp ρ.
2. Then τ̂ = Vᵀ X V with X = √ρ̄ Σ √ρ.
3. Hence τ̂τ̂† = Vᵀ XX† V̄, which has the same nonzero eigenvalues as XX†.
4. So ‖τ̂‖₁ = ‖√ρ Σ √ρ̄‖₁ = ‖√ρ √ρ̃‖₁. ∎

Check S5: error 1·10⁻⁸ (sqrtm).

## Step 6 (QI): Σ_j ‖τ̂_j‖₁² ≥ 1 + 2|H|²

Let s(τ̂_j) be the singular values of τ̂_j.

**6a.** ‖τ̂‖₁² = ‖τ̂‖_F² + 2 e₂(s(τ̂)).

**6b.** ‖τ̂_j‖_F² = Tr(ρ_jL ρ̃_jL) = ¼(1 − |a_j|² + τ_j), using L's Bloch vector = 0.
- So Σ_j ‖τ̂_j‖_F² = ¼(3 + Σm_j) = 1 + ½|H|², by Step 2.
- Check S6b: error 4·10⁻¹⁶.

**6c.** e₂(s(τ̂_j)) ≥ |e₂(Y_j)|.
- e₂(eig M) = Tr Λ²M, and Λ²(τ̂Σ) = Λ²τ̂ · Λ²Σ.
- Λ²Σ is unitary, so |Tr(Λ²τ̂ · U)| ≤ ‖Λ²τ̂‖₁ = Σ_{a<b} s_a s_b.
- Check S6c: min slack 0.

**6d (4-qubit invariant identity).** For every ψ ∈ (ℂ²)^{⊗4}, normalised or not:

  Tr Y_j = H for each j,  and  Σ_{j∈{A,B,C}} Tr(Y_j²) = (3/2) H²,

hence **Σ_j e₂(Y_j) = ¾ H²**. This is verified exactly in sympy as a polynomial identity in 16 variables (`sym_id.out`: the difference expands to 0).

*Hand derivation (Schouten).*
1. **Notation.** Write σ_y = −iε with ε₀₁ = 1. Take four identical copies ψ⁽¹⁾…ψ⁽⁴⁾. At each site s choose a pairing of the copies:
   - α = ε(x¹,x²)ε(x³,x⁴);
   - β = ε(x²,x³)ε(x⁴,x¹);
   - γ = ε(x¹,x³)ε(x²,x⁴).
   Let I(π_A, π_B, π_C, π_L) be the full contraction.
2. **Translation.** H² = I(αααα). Tr Y_A² = I(αββα), Tr Y_B² = I(βαβα), Tr Y_C² = I(ββαα): pairing α on {j, L} and β on {k, l}. The factors of −i cancel because there are 8 ε's.
3. **Schouten identity.** In two dimensions, α − γ − β = 0 at every site, and I is multilinear in the site tensors.
4. **Copy relabelling.** Relabelling copies leaves I invariant:
   - the 4-cycle swaps α ↔ β (with γ → −γ);
   - (12) maps (α, β, γ) → (−α, −γ, −β);
   - (23) maps (α, β, γ) → (γ, −β, α).
5. **Single-β terms.** Write β_S for "β on the sites in S, α elsewhere". By (12), I(β_s) = I(γ_s) = H² − I(β_s), so I(β_s) = H²/2 for every single site s.
6. **Expand.** By (23) and Schouten, H² = I(γγγγ) = Σ_{S ⊆ sites} (−1)^{|S|} I(β_S).
7. **Collect terms.** The 4-cycle gives I(β_S) = I(β_{Sᶜ}). So the right side is 2H² − 2·4·(H²/2) + 2 Σ_j Tr Y_j².
8. **Conclude.** H² = 2H² − 4H² + 2 Σ_j Tr Y_j², so Σ_j Tr Y_j² = (3/2)H².

Checked in `chk_schouten.py`, where every relation holds to 10⁻¹⁴.

**6e (combine).** By 6a–6d:

  Σ_j ‖τ̂_j‖₁² ≥ (1 + ½|H|²) + 2 Σ_j |e₂(Y_j)| ≥ 1 + ½|H|² + 2·|¾H²| = 1 + 2|H|². ∎

Checks: QI min slack −9·10⁻¹⁶, with equality at GHZ, onesite, F2 and W/flip. An adversarial search (`adv_qi.py`, 20 L-BFGS starts) gives min 0.

## Conclusion

By Steps 4–6, Σ_j F(θρ_j^{+q_j}, ρ_j^{−q_j}) ≥ Σ_j F(ρ_jL, ρ̃_jL) ≥ 1 + 2|H|². By Step 3 this is RS. ∎

The basis-free form, equivalent to QI:

  **(RS\*)** Σ_j [ τ_j − |a_j|² + 1 − F(ρ_jL, ρ̃_jL) ] ≤ 3,  i.e.  Σ_j F(ρ_jL, ρ̃_jL) ≥ Σ_j m_j = 1 + 2|H|².

Check RS: with a random basis per site, the min slack is 0 over all test frames.

**Equality.** Equality requires all of the following:
- (i) the chosen q_j attain min_q F(θρ₊, ρ₋);
- (ii) Λ²τ̂_j is aligned with Λ²Σ in trace norm;
- (iii) the three numbers e₂(Y_j) share the phase of H².

GHZ, onesite and F2 satisfy all three. In the tight family u_x = |x⟩_B χ_x (agent run `adv_rs2.py`), aligned χ_x also saturate.
