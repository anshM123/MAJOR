# Agent CCKW: proofs

Setting: ψ is a pure state on L ⊗ B₁ ⊗ … ⊗ B_n (⊗ E), where L = C² is the logical qubit and E is an optional extra environment. Each site B_j = C^{d_j} has a fixed orthonormal basis. Its planes are π = {a,b}, a < b, and P_π is the projector onto span{|a⟩,|b⟩}.

Notation:
- ρ^π_{jL} = (I_L⊗P_π)ρ_{jL}(I_L⊗P_π) is a 2⊗2 PSD matrix, unnormalised.
- C is Wootters' concurrence, convex and homogeneous of degree 1.
- T(ψ) = 4 det ρ_L.
- S(ψ) = Σ_j Σ_{π⊂B_j} C(ρ^π_{jL})². The cCKW conjecture is S ≤ T.

This is exactly Σ_j τ_OFF(ρ_{L B_j}), where τ_OFF is the Chen–Albeverio–Fei / Ou–Fan–Fei lower bound of the squared concurrence (for a qubit A it is the sum over B-planes of 2⊗2 concurrences). Ou, Fan and Fei (PRA 78, 012311 (2008), arXiv:0711.2865) state the n-party inequality as "Corollary 3". They prove only the tripartite case (Theorem A below). The n-party case is not proved there.

Every step below is checked numerically: `proofchk.py` (output `proofchk.out`) and `symchk.py` (output `symchk.out`). Run them with `python3 -I` from this directory.

---

## Theorem A (n = 2, exact, any local dimensions) — PROVED

For pure ψ on L⊗B₁⊗B₂ (any d₁, d₂):

  Σ_{π⊂B₁} C(ρ^π_{1L})² + Σ_{π⊂B₂} C(ρ^π_{2L})² ≤ 4 det ρ_L.

**Proof.**

1. **Write T as a norm.** Write ψ = |0⟩_L u + |1⟩_L v with u, v ∈ H = B₁⊗B₂. Put Θ = u⊗v − v⊗u ∈ H⊗H. Then T = 4(‖u‖²‖v‖² − |⟨u,v⟩|²) = 2‖Θ‖².
2. **Split Θ.** Let F_j swap the two copies of B_j. Θ is odd under F₁F₂, so
   Θ = Θ_{AS} + Θ_{SA},  with Θ_{AS} = ½(1−F₁)Θ = ½(1+F₂)Θ and Θ_{SA} = ½(1+F₁)Θ = ½(1−F₂)Θ.
   The two pieces are orthogonal, so T = 2‖Θ_{AS}‖² + 2‖Θ_{SA}‖².
3. **Site 1 in terms of Θ_{AS}.** Write ρ^π_{1L} = Σ_c w_c w_c†, with w_c = (I⊗P_π⊗⟨c|)ψ and c an orthonormal basis of B₂.
   - Wootters' λ_i(ρ^π) are the Takagi values of the symmetric matrix τ^π_{cc'} = w_cᵀ(σ_y⊗σ_y)w_{c'}.
   - Writing it out with u_a = (⟨a|⊗I)u, and similarly for v: τ^{ab} = ±(Θ_{ab} + F Θ_{ab}), where Θ_{ab} = u_a⊗v_b − v_a⊗u_b ∈ B₂⊗B₂.
   - That is, τ^{ab} is (twice) the (a∧b)-component of Θ_{AS}. Hence Σ_π ‖τ^π‖_F² = 2‖Θ_{AS}‖².
4. **Bound site 1.** C(ρ^π) = max(0, λ₁ − λ₂ − λ₃ − λ₄) ≤ λ₁ ≤ ‖τ^π‖_F. So
   Σ_{π⊂B₁} C(ρ^π_{1L})² ≤ Σ_π Tr(ρ^π ρ̃^π) = 2‖Θ_{AS}‖².
5. **Bound site 2 and add.** Symmetrically, site 2 gives ≤ 2‖Θ_{SA}‖². Add the two bounds and use step 2. ∎

**Check (proofchk.py, Step N2).** The identity Σ_{sites}Σ_π Tr(ρ^πρ̃^π) = 4det ρ_L holds to 8·10⁻¹⁶ over 800 random states with (d₁,d₂) = (3,3), (3,4), (2,5), (4,4).

**Why this does not extend.** For n ≥ 3 the same bookkeeping overcounts. The components of Θ that are antisymmetric at k ≥ 3 sites are counted k times. Any further progress needs the λ₂…λ₄ subtraction inside C.

---

## Theorem B (all n, constant 4/3) — PROVED

For every pure ψ on L⊗(C³)^{⊗n}:

  Σ_j Σ_π C(ρ^π_{jL})² ≤ (4/3) · 4 det ρ_L.

More generally, with local dimensions d_j the constant is max_j 2(d_j−1)/d_j. For d = 2 this is 1, which is Osborne–Verstraete.

### B1. The steering functional V

Let σ be PSD on L⊗B. For a POVM {E_k} on B, put:
- p_k = Tr[(I⊗E_k)σ];
- s_k ∈ R³, the Bloch vector of the unnormalised steered state Tr_B[(I⊗E_k)σ];
- f_σ(E) = |s(E)|²/p(E). This is convex and homogeneous of degree 1 in E, hence subadditive.

Define

  V(σ) = Tr σ · sup_{POVM} Σ_k f_σ(E_k) − |s(I)|².

Refining a POVM element never decreases Σf, so the supremum is attained on rank-one POVMs. V is homogeneous of degree 2 in σ.

**(V = T − R.)** Let σ = ρ_{LB} be normalised and ψ a purification on L⊗B⊗C. Rank-one POVMs on B correspond exactly to pure-state decompositions of ρ_{LC} (Hughston–Jozsa–Wootters), with τ̂_k = 1 − |s_k|²/p_k². Hence

  V(ρ_{LB}) = 4det ρ_L − τ_roof(ρ_{LC}),

where τ_roof is the convex roof of the tangle 4det ρ_L. In particular 0 ≤ V ≤ T.

### B2. Osborne–Verstraete lemma (qubit B)

For σ on C²_L⊗C²_B: **C(σ)² ≤ V(σ).**

This is the key lemma of OV (PRL 96, 220503): C²(ρ_AB) + τ_roof(ρ_AC) ≤ 4det ρ_A for pure 2⊗2⊗N states, written with B1. It extends to unnormalised σ by homogeneity.

Check (Step OV): max C² − V = −2·10⁻¹⁰ over 40 random states. V here is an optimisation lower bound.

### B3. Branching inequality

Let {K_o : B → B_o} be Kraus operators with Σ K_o†K_o = I, and put σ_o = (I⊗K_o)σ(I⊗K_o)†. Then

  V(σ) ≥ Σ_o (Tr σ / Tr σ_o) · V(σ_o).

*Proof.*
1. Take near-optimal POVMs {F^o_k} for each σ_o. Then {K_o†F^o_kK_o} is a POVM on B.
2. Its statistics are s_σ(K_o†FK_o) = s_{σ_o}(F) and p_σ(K_o†FK_o) = p_{σ_o}(F).
3. Therefore
   V(σ) ≥ Tr σ Σ_{o,k} f_{σ_o}(F^o_k) − |s(I)|²
        = Σ_o (Trσ/Trσ_o) V(σ_o) + [Tr σ Σ_o f_σ(K_o†K_o) − |s(I)|²].
4. The bracket is ≥ 0 by subadditivity of f (f_σ(I) = |s(I)|²/Trσ). ∎

Check (Step BR): min of the slack V(ρ) − Σ_π V(σ_π)/p_π = +0.09 over 41 states, including the saved near-tight adversarial ones.

### B4. Filtering scales the concurrence

For a 2×2 matrix D acting on B: C((I⊗D)σ(I⊗D)†) = |det D| · C(σ). This holds because Dᵀσ_yD = (det D)σ_y.

Check (Step F): error ≤ 7·10⁻⁷, coming from square-root clamping at rank-deficient σ.

### B5. One-step lemma with constant 4/3

For ρ on L⊗C³:

  Σ_π C(ρ^π)² ≤ (4/3) · V(ρ).

*Proof.*
1. **Weights.** Let m_a = ⟨a|ρ_B|a⟩, so Σ m_a = 1. For the plane π = {a,b}, set x_{π,a} = m_b + m_a/2 and x_{π,b} = m_a + m_b/2.
2. **Kraus operators.** Let K_π = √x_{π,a}|a⟩⟨a| + √x_{π,b}|b⟩⟨b|, viewed as a map C³ → C². At each vertex a: Σ_{π∋a} x_{π,a} = m_b + m_c + m_a = 1. So Σ_π K_π†K_π = I.
3. **Branch states.** σ_π = (I⊗K_π)ρ(I⊗K_π)† is the filtered compression. By B4, C(σ_π)² = x_{π,a}x_{π,b} C(ρ^π)². Also Tr σ_π = x_{π,a}m_a + x_{π,b}m_b.
4. **Combine.** B3, then B2 on each branch, give
   V(ρ) ≥ Σ_π C(ρ^π)² / (m_a/x_{π,b} + m_b/x_{π,a}).
5. **Bound the denominator.** With u = m_a and v = m_b:
   m_a/x_b + m_b/x_a = 2u/(2u+v) + 2v/(2v+u) = 4/3 − 2(u−v)²/(3(2u+v)(u+2v)) ≤ 4/3.
   Planes with m_a = m_b = 0 have ρ^π = 0 and drop out. ∎

Checks:
- symchk.py: the closed form of the gap.
- proofchk.py Step W: 10⁵ random weight vectors, max value 4/3.
- proofchk.py Step BR + main: min [V − ¾Σ_πC²] = +0.14.

**General d.** With k = d − 1, take x_{π,a} = m_b + m_a/k. Then Σ_{b≠a} x_{π,a} = 1. sympy gives

  m_a/x_b + m_b/x_a = 2k/(k+1) − k(k−1)(u−v)²/((k+1)(ku+v)(kv+u)),

so the constant is 2(d−1)/d.

### B6. Induction

Claim P(n): S(ψ) ≤ (4/3)T(ψ) for all pure ψ on L⊗B₁…B_n⊗E.

1. **Mixed states.** Suppose P(n−1) holds. For any mixed ρ on L⊗B₂…B_n⊗E, take a decomposition ρ = Σ q_k φ̂_k into normalised pure states.
   - Each (L, B_j) marginal is Σ q_k ρ̂_k. C is convex and homogeneous, so C(ρ^π) ≤ Σ q_k C(ρ̂^π_k).
   - By Jensen, (Σ q_k c_k)² ≤ Σ q_k c_k².
   - Hence S(ρ) ≤ Σ q_k S(φ̂_k) ≤ (4/3)Σ q_k T(φ̂_k). Minimising over decompositions: S(ρ) ≤ (4/3)τ_roof(ρ).
2. **Step.** For pure ψ, apply this to ρ_{L,B₂…B_nE}, whose purifying system is B₁. With B1 and B5:
   S(ψ) = Σ_{π⊂B₁}C(ρ^π_{1L})² + S(ρ_{L,B₂…B_nE})
        ≤ (4/3)[T − τ_roof(ρ_{L,B₂…B_nE})] + (4/3)τ_roof(ρ_{L,B₂…B_nE}) = (4/3)T. ∎

### Corollary (G₁ at d = 3, all n) — PROVED

agentCG3 PROOF §6 (6.1) gives g(P_j) ≥ −½Σ_πC(ρ^π_{jL})C(σ^π_{jL}). Combined with Cauchy–Schwarz and Theorem B for ψ and for φ:

  Σ_j g(P_j) ≥ −½ · (4/3)·2D_U · 2D_V = −(8/3) D_U D_V.

The target is −2D_UD_V, which needs constant 1 in Theorem B.

### Why this method stops at 4/3

B5 keeps only the plane branches. It then (a) applies OV branch-wise and (b) discards the between-branch term of B3.

- Over all diagonal plane instruments, the best constant from this is 1/κ(m) with κ(m) = max_x min_π c_π. Here c_π = 1/(m_a/x_{π,b} + m_b/x_{π,a}).
- κ(m) ≥ 3/4, with equality only at m = (⅓,⅓,⅓) (kappa.py, kappa3.py).
- So 4/3 is optimal for this argument.
- Closing to 1 requires keeping the between term or the OV slack. RESULTS.md §3 records that the natural ways of doing so are numerically false.
