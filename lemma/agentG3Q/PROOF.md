# Agent G3Q: proofs of the partial results (qubit sites, n = 3)

**G₃ itself is NOT proved here.** This file proves the structural statements in RESULTS.md that are labelled PROVED.

Every step was checked numerically:
- `checks.py` checks [R1] [R2] [P1] [P2] [P4];
- `pauli.py`, `t13.py` and `dualcert.py` cover the rest.

Run them as `python3 -I <script>` from `lemma/agentG3Q/`. Each check is tagged in brackets after the step it verifies.

## 0. Notation

| Symbol | Meaning |
|---|---|
| H | (C²)^{⊗3}, sites 1, 2, 3 |
| U = (u₀,u₁), V = (v₀,v₁) | frames in H |
| L_S | Π_{j∈S}(I − F_j) on H_u⊗H_v, with L_∅ = I |
| P_S | (U⊗V)†L_S(U⊗V), indexed by (k,l) |
| g(P) | r₂ + r₃ + r₄ − r₁ (signed Wootters concurrence); g(P) = inf_{\|det M\|=1}⟨M\|P^Γ\|M⟩ (agentCGSL/lemma_check.py) |
| ε | [[0,1],[−1,0]] = iσ_y |
| s | singlet, whose coefficient matrix is ε/√2 |
| W_S ⊂ H_u⊗H_v | vectors that are singlets on the site pairs in S |
| L | the logical qubit |
| ψ, φ ∈ H⊗L | ψ = Σ_k u_k⊗\|k⟩, φ = Σ_l v_l⊗\|l⟩ |
| D_U | ‖u₀∧u₁‖ |

**Target.** G₃: Σ_{S≠∅} g(P_S) ≥ −2 for orthonormal frames.

## 1. Homogeneous form

**Lemma 1.**
- (a) g(P_∅) = 2D_U D_V.
- (b) g((A⊗B)†P(A⊗B)) = |det A det B|·g(P).
- (c) Hence G₃ ⟺ Σ_{S⊆[3]} g(P_S) ≥ 0 for all frames, orthonormal or not.

*Proof.*
- (b): J = σ_y⊗σ_y satisfies (A⊗B)J(A⊗B)ᵀ = det A det B·J. So the spectrum of PJP̄J is multiplied by |det A det B|².
- (a): P_∅ = G_U⊗G_V, a product of two Gram matrices. For 2×2 PSD A we have σ_y Āσ_y = det(A)A⁻¹ (continuity covers singular A). So √P J P̄ J √P = det G_U det G_V·I, all four r_i equal √(det G_U det G_V) = D_U D_V, and g = 2D_U D_V.
- (c): P_S(UA, VB) = (A⊗B)†P_S(U,V)(A⊗B), so every frame reduces to an orthonormal one. ∎

[checked in lib.py/t0.py: g(P_∅) = 2 for orthonormal frames; Σ_S g(P_S) = Σ_{S≠∅} g(P_S) + 2 on the families]

## 2. Bell-pattern (Pauli) form [R1]

**Lemma 2.** Define, for Pauli strings β ∈ {0,x,y,z}³:
- K_β := Uᵀσ_βV, with entries [k,l] = u_kᵀσ_βv_l;
- T_{ββ′} := 2det(K_β, K_β′) = TrK_β TrK_β′ − Tr(K_βK_β′), the polarised 2·det.

Then T is complex symmetric of rank 4, with all four Takagi values equal to 8 for orthonormal frames, and

  g(P_S) = 2^{|S|−3}(‖T_S‖₁ − 2‖T_S‖_op),

where T_S is the principal submatrix on {β : β_j = y for all j ∈ S}.

*Proof.*
1. By agentCG3 §3(a), g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖) with τ_S[w,w′] = vec(w)ᵀΨvec(w′) over an orthonormal basis of W_S, where Ψ is the realigned ω_U⊗ω_V.
2. Take the basis vec(w) ↔ (σ_y^{⊗S}⊗σ_α)/√8, with α a Pauli string on S^c.
   - At one site, σ_y = −iε, so σ_y/√2 is the singlet up to a phase.
   - The single-site Paulis are orthonormal after the 1/√2 normalisation.
3. vec(W)ᵀΨvec(W′) = 2det(UᵀWV, UᵀW′V) (polarised). So τ_S = D T_S D/8 with D a diagonal matrix of phases, and the singular values agree.
4. T = 𝒦ᵀ(ε⊗ε)𝒦, where 𝒦 = (vec K_β)_β satisfies 𝒦𝒦† = 8I. ∎

[R1: max error 7.6·10⁻⁹; T has rank 4 with values 8]

**Remark (Bell patterns).** The four Paulis at a site are the four Bell states of the pair (u_j, v_j): y ↔ singlet, and {0, x, z} ↔ triplets. So P_S = 2^{|S|−3} Σ_{β: β_S = y^S} k_βk_β† is a sum of rank-one swap outcomes.

## 3. Reduction-map form [R2]

Let 𝒯(X) = Tr(X)·I and 𝓡 = 𝒯 − id. 𝓡(X) = Tr(X)I − X is the reduction map.

**Lemma 3.** For every M with |det M| = 1:

  ⟨M|P_S^Γ|M⟩ = Tr[ρ^{A}_{SL}·(𝓡^{⊗S}⊗id_L)(σ_{SL})],  with A = Mᵀ, ρ^A = (I⊗A)ψψ†(I⊗A)†, σ = φφ†.

Hence

  g(P_S) = inf_{|det A|=1} Tr[ρ^A_{SL}(𝓡^{⊗S}⊗id)(σ_{SL})],

and G₃ ⟺ for every 8-tuple (A_S): Σ_S Tr[ρ^{A_S}·(𝓡^{⊗S}⊗𝒯^{⊗S^c}⊗id)(σ)] ≥ 0.

*Proof.*
1. agentCG3 PROOF §1 gives ⟨M|P_S^Γ|M⟩ = ⟨ψ^Mφ|L_S⊗F_L|ψ^Mφ⟩ with ψ^M = (I⊗Mᵀ)ψ.
2. Expand L_S = Σ_{K⊆S}(−1)^{|K|}F_K and use Tr[(F_K⊗F_L)(X⊗Y)] = Tr(X_{KL}Y_{KL}).
3. This gives Σ_K(−1)^{|K|}Tr(ρ^A_{KL}σ_{KL}) = Tr[ρ^A_{SL}·Σ_K(−1)^{|K|}σ_{KL}⊗I_{S∖K}].
4. The last operator is (𝒯 − id)^{⊗S}(σ_{SL}). ∎

[R2: error 7·10⁻¹⁵]

**Corollary 3′ (G₃ is trivial with one common A).**
- 𝒯 + 𝓡 = 2𝒯 − id = Σ_{a=x,y,z} Ad_{σ_a}, which is completely positive.
- So Σ_S 𝓡^{⊗S}⊗𝒯^{⊗S^c} = (Σ_a Ad_{σ_a})^{⊗3} is CP. With A_S ≡ A the sum is ⟨ψ_A|(CP map)(σ)|ψ_A⟩ ≥ 0.
- The whole content of G₃ is that **independent** SL(2) choices per sector cannot drive the sum negative.
- In Pauli form, the common-A sum equals 4³·Σ_{α full weight}|c_α|² for C = UMV†.

## 4. Mixed-state extension and ancilla corollaries [P2]

**Lemma 4.** For PSD ρ, σ on H⊗L, put P_S(ρ,σ)[(k,l),(k′,l′)] := Tr[L_S(ρ_{k′k}⊗σ_{l′l})], where ρ_{k′k} = ⟨k′|_Lρ|k⟩_L. Then:
- for ρ = ψψ† and σ = φφ† this is P_S [P2: error 4·10⁻¹⁶];
- if Σ_S g(P_S) ≥ 0 holds for all frames, then Σ_S g(P_S(ρ,σ)) ≥ 0 for all PSD ρ, σ.

The same holds for every n and every local dimension.

*Proof.*
1. Fix (M_S). Then Λ(ρ,σ) := Σ_S⟨M_S|P_S(ρ,σ)^Γ|M_S⟩ is real and bilinear in (ρ,σ).
2. For rank-one ρ = ψψ†, σ = φφ†, the vectors ψ, φ define frames, possibly non-orthonormal or degenerate.
3. For those, Λ ≥ Σ_S g(P_S) ≥ 0 by Lemma 1(c) (degenerate frames by continuity).
4. Write ρ = Σψ_iψ_i† and σ = Σφ_tφ_t†. Then Λ(ρ,σ) = Σ_{i,t}Λ(ψ_iψ_i†, φ_tφ_t†) ≥ 0.
5. Take the infimum over (M_S) sector by sector. ∎

**Corollary 4a (CGSL₂ with a passive ancilla).** Assume CGSL₂(1) at qubit sites (agentP1X, GSL′; audited). Then for frames in (C²)^{⊗2}⊗C^m:

  g(P_∅) + g(P_1) + g(P_2) + g(P_{12}) ≥ 0.

*Proof.* Here P_S = P_S(Tr_R ψψ†, Tr_R φφ†) for S ⊆ {1,2}. Apply Lemma 4 at n = 2. ∎

[adv.py via t1.py: min 8.6·10⁻⁹]

So in G₃ = A(12) + B(12|3), the part A(12) = Σ_{S⊆{1,2}} g(P_S) ≥ 0 is proved (conditional on P1X). The other part B(12|3) = Σ_{S⊆{1,2}} g(P_{S∪3}) can be −2 (GHZ).

## 5. The (∅, 123) pair [P1]

**Lemma 5.** g(P_{123}) = −2|det(Uᵀε^{⊗3}V)| ≥ −2D_UD_V = −g(P_∅).

*Proof.*
1. L_{123} = 8|s^{⊗3}⟩⟨s^{⊗3}|, and the coefficient matrix of s^{⊗3} is ε^{⊗3}/√8.
2. So P_{123} = mm† with m = vec(Uᵀε^{⊗3}V).
3. For rank-one P, g = −r₁ = −|mᵀJm| = −2|det(Uᵀε^{⊗3}V)|.
4. Cauchy–Binet: det(UᵀEV) = ⟨Λ²U, Λ²(E)Λ²V⟩, and Λ²(E) is orthogonal because E = ε^{⊗3} is. So |det| ≤ D_UD_V. ∎

[P1: formula error < 10⁻⁶; min of g(P_∅)+g(P_{123}) over 2000 random frames is +0.95; adversarial min 8.8·10⁻⁹ (t1.py)]

**Consequence.** G₃ ⟺ M₆ := Σ_{1≤|S|≤2} g(P_S) ≥ −2(D_UD_V − |det Uᵀε^{⊗3}V|).

## 6. The linear (two-vector) form, and its dual

Let 𝒱 := Λ²H⊗Λ²H. Read each Ψ ∈ 𝒱, after realignment, as a complex symmetric bilinear form on H_u⊗H_v: Ψ[(h₁,h₁′),(h₂,h₂′)] = Y[h₁,h₂,h₁′,h₂′], with Y antisymmetric in (h₁,h₂) and in (h₁′,h₂′). Define

  F(Ψ) := Σ_{S⊆[3]} 2^{|S|}(‖Ψ|_{W_S}‖₁ − 2‖Ψ|_{W_S}‖_op).

**Lemma 6a.** F(ω_U⊗ω_V) = Σ_S g(P_S), with ω_U = u₀⊗u₁ − u₁⊗u₀.

*Proof.* This is agentCG3 §3(a). [t13.py: agreement to 10⁻⁸]

So G₃ is F ≥ 0 on the decomposable rank-one elements Ψ = ω_U⊗ω_V of 𝒱.

**Lemma 6b (duality).** F ≥ 0 on all of 𝒱 if and only if the following holds. For every choice of unit vectors x_S ∈ W_S (S ⊆ [3]) there are complex symmetric Z_S on W_S with ‖Z_S‖_op ≤ 1 and

  Π_𝒱[Σ_S 2^{|S|}(Z_S − 2x_Sx_Sᵀ)] = 0.

Here:
- forms on W_S are embedded in Sym²(H_u⊗H_v);
- Π_𝒱 is the projection onto 𝒱 = Λ²⊗Λ², the −1 eigenspace of the u-leg swap. Its complement Sym²H_u⊗Sym²H_v is the kernel of the pairing with 𝒱.

Equivalently, Σ_S 2^{|S|}(Z_S − 2x_Sx_Sᵀ) must be symmetric under the swap u₁ ↔ u₂ of the u-legs.

*Proof.*
1. Since ‖X‖_op = max_{‖x‖=1}|xᵀXx| for complex symmetric X, F ≥ 0 on 𝒱 ⟺ for all (x_S) and all phases θ_S, ℓ(Ψ) := 2Σ_S 2^{|S|}Re(e^{iθ_S}x_SᵀΨx_S) ≤ N(Ψ) := Σ_S 2^{|S|}‖Ψ|_{W_S}‖₁ for every Ψ ∈ 𝒱.
2. N is a sum of seminorms, so its dual unit ball is the Minkowski sum of the images of the op-norm unit balls. Symmetric Z_S suffice because each Ψ|_{W_S} is symmetric.
3. A linear functional is ≤ N if and only if it lies in that dual ball.
4. The phases are absorbed by x_S ↦ e^{iθ_S/2}x_S. ∎

[dualcert.py at n = 2: random x-tuples give t* ≈ 0.71–0.75 < 1; x-tuples taken from tight points give t* = 1.00000000 (t21.py). n = 3: a random tuple gives t* = 0.574 (t22.py).]

At a site, the antisymmetric u-leg projection of xxᵀ is the second compound: 2Π_𝒱(xxᵀ) = Λ²(X), with X the 8×8 coefficient matrix of x. So the certificate condition reads:

  Σ_S 2^{|S|}·(capacity element of sector S) = 2Σ_S 2^{|S|}Λ²(X_S)  in End(Λ²H),

where a capacity element is Σ_i c_iΛ²(Y_i) over an orthonormal set {Y_i} ⊂ W_S with |c_i| ≤ 1.

## 7. Single-component cases of the linear form [P4]

Let E = ε⊗ε be site j's 1-dimensional Λ²⊗Λ² piece, and let Ψ′ ∈ Sym²⊗Sym² on the two other sites (any element). For Ψ = E_j⊗Ψ′:

  F(Ψ) = 6 Σ_{S′⊆[3]∖j} 2^{|S′|}(‖Ψ′_{S′}‖₁ − ‖Ψ′_{S′}‖) ≥ 0.

*Proof.*
1. The realigned E has four Takagi values equal to 1, and |E(s,s)| = 1.
2. For j ∉ S, Ψ|_{W_S} = E⊗Ψ′_{S∖j}, so the singular values are (1,1,1,1)⊗σ(Ψ′) and f = 4‖Ψ′‖₁ − 2‖Ψ′‖.
3. For j ∈ S, Ψ|_{W_S} = ±Ψ′_{S∖j}, so f = ‖Ψ′‖₁ − 2‖Ψ′‖.
4. Add with weights 2^{|S′|} and 2^{|S′|+1}. ∎

[P4: relative error 4·10⁻¹⁶]

These are exactly the parity components K_u = K_v = {j}. On decomposable elements they are the frames u_k = |k⟩_j⊗a, v_l = |l⟩_j⊗b, with a, b arbitrary (possibly entangled) on the other two sites, where F = 0. The K = {123} component is one-dimensional and has F > 0.
