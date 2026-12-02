# Agent P1X: proofs of P1× and of AH₂ for qubit and qutrit sites

Each step below was checked numerically. The scripts are in this folder; run them as `python3 -I <script>` from inside `lemma/agentP1X/`. The checks are listed in §9.

**Dependencies.** The proof cites only two earlier results, both from `lemma/agentAH2/PROOF.md`:
- Lemma 1.1 and Corollary 1.2 there (AH₂(t) is affine in t);
- Corollary 2.1 there (AH₂(0) holds in every dimension).

The two facts taken from agentPL1 (the 2×2 AB bound, and GSL′ ⇒ AH₂(1)) are re-proved here, in §7.

---

## 0. Notation

- Sites A and B, logical register L = C².
- C = XY†, where X = [u₀ u₁] and Y = [v₀ v₁] have columns in A⊗B.
- ψ_{abk} := (u_k)_{ab} and φ_{abk} := (v_k)_{ab}.
- ℓ_S(C) = Σ_{K⊆S} (−1)^{|K|} ‖Tr_K C‖².
- Polarised form (agentAH2 (0.1)): ℓ_S(C) = Σ_{k,l} ⟨u_k v_l | L_S | u_l v_k⟩, with L_A = 1 − F_A and L_AB = (1 − F_A)(1 − F_B).
- ε = [[0,1],[−1,0]].
- For 2×2 matrices: adj M = Tr(M)·1 − M, and δ(M,N) := Tr(adj(N) M). This is the polarised determinant: det(M+N) = det M + det N + δ(M,N).
- ⟨S,S′⟩_det := Tr S Tr S′ − Tr(SS′) = Tr(S adj S′).

When d_A = 2:
- T_X ∈ Sym²B is defined by (T_X)_{bb′} = Σ ε_{aa′} ε_{kk′} ψ_{abk} ψ_{a′b′k′}. Equivalently, T_X = U₀ᵀεU₁ − U₁ᵀεU₀ with U_k = ψ_{··k}.
- ‖T_X‖ = 2D^A_X.

When d_B = 2:
- S_X ∈ Sym²A is defined by (S_X)_{aa′} = Σ ε_{bb′} ε_{kk′} ψ_{abk} ψ_{a′b′k′}. Equivalently, S_X = U₀εU₁ᵀ − U₁εU₀ᵀ.
- ‖S_X‖ = 2D^B_X.

When d_A = d_B = 2:
- The B-slices are X_b := (ψ_{abk})_{a,k}, which are 2×2 matrices (A×L).
- Then (T_X)_{bb′} = δ(X_b, X_b′).
- E := ε⊗ε, and C̃ := (σ_y⊗σ_y)Cᵀ(σ_y⊗σ_y) = ECᵀE.

---

## 1. Statement (d_A = d_B = 2)

**Theorem 1 (W2).** For all X, Y ∈ C⁴⊗C², let λ₁ ≥ λ₂ be the singular values of T_X/2 and μ₁ ≥ μ₂ those of T_Y/2. Then

  ℓ_A(XY†) ≥ −2(λ₁μ₁ + λ₂μ₂) + ½|⟨S_X, S_Y⟩_det|,       (W2)
  ℓ_A(XY†) ≥ −2(λ₁μ₁ + λ₂μ₂) + ½|Tr(C C̃)|.             (W2d)

**Corollary 1 (P1×, d = 2).**
- λ₁μ₁ + λ₂μ₂ ≤ ‖λ‖‖μ‖ = ¼‖T_X‖‖T_Y‖, so
  ℓ_A(C) ≥ −½‖T_X‖‖T_Y‖ + ½|⟨S_X, S_Y⟩_det|.  (P1×_A)
- The same holds with ½|Tr(CC̃)| as the correction term.
- Swap A and B: U_k ↦ U_kᵀ exchanges T and S exactly. This gives
  ℓ_B(C) ≥ −½‖S_X‖‖S_Y‖ + ½|⟨T_X, T_Y⟩_det|.  (P1×_B)

---

## 2. Symmetries

**Lemma 2.1.** Let M ∈ GL(2)_A, W, W′ ∈ U(2)_B and G ∈ GL(2)_L act by

  X ↦ (M⊗W)XG,  Y ↦ (M⊗W′)YG^{−†},

so that C ↦ (M⊗W)C(M⊗W′)†. Then:
- every term of (W2) and (W2d) is multiplied by |det M|²;
- (λ, μ) ↦ |det M|·(|det G|λ, |det G|^{−1}μ).

So both inequalities are invariant under the action.

*Proof.*

1. **ℓ_A.**
   - B-unitaries: ‖C‖ is unchanged, and Tr_A C ↦ W(Tr_A C)W′†.
   - M: at d_A = 2 we have L_A = |ε⟩⟨ε|_{AA′} ⊗ 1, where |ε⟩ = Σ ε_{aa′}|aa′⟩. Also ⟨ε|(M⊗M) = det(M)⟨ε|. The polarised form therefore gives the factor |det M|².
   - G: C does not change.
2. **T.** T_X contracts A with ε_A and L with ε_L. Since Σ ε_{kk′} G_{jk} G_{j′k′} = det(G) ε_{jj′}, this gives
   - T_X ↦ det(M) det(G) · W T_X Wᵀ,
   - T_Y ↦ det(M) · conj(det G)^{−1} · W′ T_Y W′ᵀ.
3. **S.** In the same way,
   - S_X ↦ det(W) det(G) · M S_X Mᵀ,
   - S_Y ↦ det(W′) · conj(det G)^{−1} · M S_Y Mᵀ.
   Also ⟨MSMᵀ, MS′Mᵀ⟩_det = det(M)²⟨S,S′⟩_det, because Mᵀ adj(Mᵀ) = adj(M) M = det(M)·1.
4. **Tr(CC̃).** Tr(CC̃) = Tr(R_X R̄_Y), with R_X := XᵀEX (§4). R_X ↦ det(M) det(W) · GᵀR_X G and R_Y ↦ det(M) det(W′) · Ḡ^{−1} R_Y G^{−†}. So Tr(R_X R̄_Y) changes only by the factor |det M|² and a phase.

Every remaining factor is a phase, which the absolute values remove. ∎

---

## 3. Normal form

**Lemma 3.1.** Suppose X is generic, in the sense that the Cayley hyperdeterminant of ψ is nonzero (a dense open set). Then some (M, W, G) maps X to a multiple of X_c, where

  ψ_c = |0⟩_A|e₀⟩_B|0⟩_L + |1⟩_A|m₁⟩_B|1⟩_L,  m₁ = (c, s),  c ∈ [0,1),  s = √(1−c²).

*Proof.*
1. det(U₀ + zU₁) has discriminant equal to the hyperdeterminant, which is nonzero. So the pencil span{U₀, U₁} contains two independent rank-one matrices a_j b_jᵀ.
   - Choose G so that the new L-slices are a₀b₀ᵀ and a₁b₁ᵀ.
   - Nonzero hyperdeterminant forces a₀, a₁ to be independent, and likewise b₀, b₁.
2. Choose M with M a_j = e_j.
3. Rescale and rephase the L-basis vectors so that ‖b_j‖ = 1 and ⟨b₀, b₁⟩ = c ≥ 0.
4. Choose W ∈ U(2) with W b₀ = e₀ and W b₁ = (c, s).

(nform.py constructs (M, W, G) explicitly. Over 200 random samples, it matches every term to within relative error 1.5·10⁻¹⁴.) ∎

Every term of (W2) and (W2d) is continuous in (X, Y), and generic X are dense. By Lemmas 2.1 and 3.1, it therefore suffices to prove (W2) and (W2d) for X = X_c and arbitrary Y.

---

## 4. Normal-form formulas

Write the B-slices of Y (as A×L matrices) as Y_t = [[p_t, q_t], [r_t, u_t]], for t = 0, 1. Set P = (p₀, p₁) and define Q, R, U in the same way, all in C². Write ⟨P,U⟩ = P†U and P∧U := p₀u₁ − p₁u₀.

**Lemma 4.1.**
- (i) ℓ_A(X_c Y†) = ‖Q‖² + ‖R‖² − 2c Re⟨P,U⟩.
- (ii) T_{X_c}/2 = [[c, s/2], [s/2, 0]]. Its singular values are λ = ((1+c)/2, (1−c)/2).
- (iii) T_Y/2 = G_Y := sym(PUᵀ − QRᵀ), where sym(N) := (N + Nᵀ)/2.
- (iv) ½|⟨S_{X_c}, S_Y⟩_det| = s|P∧U − Q∧R|.
- (v) ½|Tr(CC̃)| = s|P∧U + Q∧R|.

*Proof.*

(i) The columns of X_c are the orthonormal product vectors u₀ = |0,e₀⟩ and u₁ = |1,m₁⟩.
- So ‖C‖² = ‖v₀‖² + ‖v₁‖² = ‖P‖² + ‖R‖² + ‖Q‖² + ‖U‖².
- Tr_A C = |e₀⟩⟨P| + |m₁⟩⟨U|, so ‖Tr_A C‖² = ‖P‖² + ‖U‖² + 2c Re(U†P).

(ii) The slices are X_b = diag(m₀_b, m₁_b). So δ(X_b, X_b′) = m₀_b m₁_b′ + m₁_b m₀_b′, which gives T_X = m₀m₁ᵀ + m₁m₀ᵀ.

(iii) δ(Y_t, Y_t′) = p_t u_t′ + u_t p_t′ − q_t r_t′ − r_t q_t′.

(iv) Here S_{X_c} = X₀εX₁ᵀ − X₁εX₀ᵀ = sσ_x. So ⟨S_{X_c}, S_Y⟩_det = −2s(S_Y)₀₁. Also (S_Y)₀₁ = Σ ε_{bb′} ε_{kk′} φ_{0bk} φ_{1b′k′} = P∧U − Q∧R.

(v) Tr(CC̃) = Tr(E C E Cᵀ) = Tr(Xᵀ E X · Y† E Ȳ) = Tr(R_X R̄_Y), where R_X = XᵀEX is L×L.
- For X_c: R_X = sσ_x.
- For Y: (R_Y)₀₁ = P∧U + Q∧R. ∎

(All five formulas were checked against direct computation in nform.py: worst relative error 1.5·10⁻¹⁴ over 200 samples.)

---

## 5. Key lemma

**Lemma 5.1.** Let P, Q, R, U ∈ C², c ∈ [0,1] and s = √(1−c²). Let G = sym(PUᵀ) − sym(QRᵀ), with singular values μ₁ ≥ μ₂. Then

  ‖Q‖² + ‖R‖² − 2c Re⟨P,U⟩ + (1+c)μ₁ + (1−c)μ₂ ≥ s(|P∧U| + |Q∧R|).

*Proof.*

(a) **Φ_c is a norm.** Define Φ_c(G) := (1+c)μ₁ + (1−c)μ₂, and Λ = diag(1+c, 1−c). Then

  Φ_c(G) = max_{V ∈ U(2)} Re Tr(Λ VᵀGV).

- "≤" in |Tr(ΛVᵀGV)| ≤ Φ_c(G) is von Neumann's trace inequality, since VᵀGV has singular values μ.
- Equality holds for V from the Takagi factorisation G = V̄ diag(μ) V†.

So Φ_c is a maximum of real-linear functionals, i.e. a seminorm. Hence Φ_c(G₁ − G₂) ≥ Φ_c(G₁) − Φ_c(G₂).

(b) **Singular values of a rank-two symmetric part.** Let G = sym(PUᵀ). Then
- ‖G‖² = ½(‖P‖²‖U‖² + |⟨P,U⟩|²),
- |det G| = ¼|P∧U|².
Combined with the Lagrange identity ‖P‖²‖U‖² = |⟨P,U⟩|² + |P∧U|², these give

  μ₁ + μ₂ = ‖P‖‖U‖  and  μ₁ − μ₂ = |⟨P,U⟩|.

So Φ_c(sym PUᵀ) = ‖P‖‖U‖ + c|⟨P,U⟩|, and likewise Φ_c(sym QRᵀ) = ‖Q‖‖R‖ + c|⟨Q,R⟩|.

(c) **Cauchy–Schwarz.** For (c, s) a unit vector, ‖P‖‖U‖ = √(|⟨P,U⟩|² + |P∧U|²) ≥ c|⟨P,U⟩| + s|P∧U|. The same holds for (Q, R).

(d) **Combine.** By (a) and (b), and using Re⟨P,U⟩ ≤ |⟨P,U⟩|, the left side is at least

  [‖P‖‖U‖ − c|⟨P,U⟩|] + [‖Q‖² + ‖R‖² − ‖Q‖‖R‖ − c|⟨Q,R⟩|].

- The first bracket is ≥ s|P∧U| by (c).
- In the second bracket, ‖Q‖² + ‖R‖² − ‖Q‖‖R‖ ≥ ‖Q‖‖R‖, so it is ≥ s|Q∧R| by (c). ∎

(verify_chain.py checks each of (a)–(d) on 20 000 samples spread over six orders of magnitude. Every gap is ≥ 0.)

---

## 6. Proof of Theorem 1

In normal form, 2(λ₁μ₁ + λ₂μ₂) = (1+c)μ₁ + (1−c)μ₂ with μ = sv(G_Y); the λ order is correct because c ≥ 0.

By Lemma 4.1, the left side of (W2) plus 2λ·μ is exactly the left side of Lemma 5.1. That lemma gives

  ≥ s(|P∧U| + |Q∧R|) ≥ s|P∧U ∓ Q∧R|.

By Lemma 4.1 (iv) and (v), s|P∧U ∓ Q∧R| is ½|⟨S,S⟩_det| for one choice of sign and ½|Tr CC̃| for the other. Lemmas 2.1 and 3.1, together with continuity, finish the proof. ∎

*Remark.* In normal form the proof actually gives the stronger bound ℓ_A ≥ −2λ·μ + s(|P∧U| + |Q∧R|).

---

## 7. Consequences at d = 2

**Lemma 7.1 (AB term, re-derived from agentPL1).** Let N := (XW)ᵀ E Y. Then ℓ_AB(XWY†) = Σ_{kl} N̄_{kl} N_{lk} = ⟨N, Nᵀ⟩, because L_AL_B = |ε_Aε_B⟩⟨ε_Aε_B| at d = 2.

Write N = N_s + mε. Then ⟨N, Nᵀ⟩ = ‖N_s‖² − 2|m|² and det N = det N_s + m². Since 2|det N_s| ≤ ‖N_s‖²,

  ℓ_AB ≥ −2|det N|.

For W ∈ SL(2), Cauchy–Binet gives

  det N = det(XᵀEY) = ¼(⟨T_X, T_Y⟩_det + ⟨S_X, S_Y⟩_det).

To see this:
- Λ²E preserves the splitting Λ²(A⊗B) = Λ²A⊗Sym²B ⊕ Sym²A⊗Λ²B.
- On a symmetric S it acts as S ↦ εSεᵀ, and Tr(S εS′ᵀεᵀ) = ⟨S,S′⟩_det.
- The constants ¼ and ¼ were fitted on 10 random points (residual 5·10⁻²⁸, ab.py).

**Theorem 1′ (GSL′, d = 2).** For W_A, W_B, W_AB ∈ SL(2),

  ℓ_A(XW_AY†) + ℓ_B(XW_BY†) + ℓ_AB(XW_ABY†) ≥ −2(D^A_X D^A_Y + D^B_X D^B_Y).

*Proof.* T and S are unchanged under X ↦ XW with det W = 1. Add P1×_A, P1×_B and Lemma 7.1, then use |⟨T,T⟩ + ⟨S,S⟩| ≤ |⟨T,T⟩| + |⟨S,S⟩|. ∎

**GSL′ ⇒ AH₂(1).** Use agentAH2, Lemma 1.1. Write C_S = X diag(α, λ_Sβ) Y† = λ_S^{1/2} · X′ W_S Y†, where X′ = X diag(α, β) and W_S = diag(λ_S^{−1/2}, λ_S^{1/2}) ∈ SL(2). The phases drop out of ℓ_S.

Since (D^A)² + (D^B)² = D², Cauchy–Schwarz gives D^A D^A + D^B D^B ≤ D_{X′} D_Y = |αβ| D_U D_V = σ₁σ₂. So AH₂(1) holds.

Then agentAH2 Corollaries 1.2 and 2.1 give **AH₂(t) for all t ∈ [0,1] at d = 2.**

---

## 8. Qutrit sites (d_A = d_B = 3)

### 8.1 Plane decompositions

Every unit vector in Λ²C³ is decomposable, i.e. it is the 2-vector of a plane.

Take any orthonormal bases {ω_α} of Λ²A and {ν_β} of Λ²B. Write P_α and P_β for the projections onto the corresponding planes. Then:

- (P_α⊗1) acting on the A copies gives ℓ_A(C) = Σ_α ℓ_A(C_α), where C_α := (P_α⊗1)C(P_α⊗1).
  - This follows from L_A = 2P^a_A⊗1 = 2Σ_α|ω_α⟩⟨ω_α|⊗1 and ω_α ∈ (plane α)^{⊗2}.
  - In the same way, (D^A_X)² = Σ_α (D^A_{X_α})², where X_α := (P_α⊗1)X and D^A_{X_α} = ½‖T_{X_α}‖.
- The B versions of both statements hold in the same way.
- ℓ_AB(C) = Σ_{α,β} ℓ_AB(C_{αβ}), where C_{αβ} = (P_α⊗P_β)C(P_α⊗P_β).

(red3.py and gsl3_chain.py check these identities to 10⁻¹⁵.)

### 8.2 AB term in a Schmidt-adapted basis

**Lemma 8.2.** Let C = X′Y† with X′ = XW_AB.

- Set N_{αβ} := 2⟨ω_α⊗ν_β | x′_k ⊗ y_l⟩, a 2×2 matrix indexed by (k, l). Then ℓ_AB(C) = Σ_{αβ} ⟨N_{αβ}, N_{αβ}ᵀ⟩, and ⟨N_{αβ}, N_{αβ}ᵀ⟩ = ℓ_AB(C_{αβ}).
- Its L-antisymmetric part is m_{αβ} = ⟨ω_α⊗ν_β | Ξ⟩, where Ξ is the Λ²A⊗Λ²B component of x′₀⊗y₁ − x′₁⊗y₀.

Choose {ω_j}, {ν_j} to be a **Schmidt basis of Ξ**. Then m_{αβ} = 0 for α ≠ β, so those blocks satisfy ⟨N, Nᵀ⟩ = ‖N_s‖² ≥ 0. By Lemma 7.1 applied to the three diagonal blocks J_j = (ω_j, ν_j),

  ℓ_AB(C) ≥ −2 Σ_{j=1}^{3} |det N_{J_j}| = −½ Σ_j |⟨T_{J_j}⟩ + ⟨S_{J_j}⟩|,

where T_J := ⟨T_{X_J}, T_{Y_J}⟩_det, X_J := (P_α⊗P_β)X, and S_J is defined in the same way.

(red3.py: in the adapted bases the off-diagonal entries of m are 0. gsl3_chain.py: the det identity holds to 3·10⁻¹⁶, and the AB block bound has gap ≥ 0 on 400 instances.)

### 8.3 Two-point decomposition

**Lemma 8.3.** Let G be a 3×3 complex symmetric matrix, written in a B-frame whose first two vectors span a given plane ω. Write g₀₂, g₁₂, g₂₂ for the entries G₀₂, G₁₂, G₂₂, and G₀₁ for the top-left 2×2 block.

Then there are V_± ∈ C^{3×2} such that

  V₊V₊† + V₋V₋† = 1₃,  Λ²V₊ + Λ²V₋ = e₀∧e₁,  ‖V₊ᵀGV₊‖ + ‖V₋ᵀGV₋‖ ≤ ‖G‖.

*Proof.* Take V_± = 2^{−1/2}[e₀ ± αe₂, e₁ ± βe₂] with |α|² + |β|² = 1.

1. **The two constraints** hold because the cross terms cancel and αβ e₂∧e₂ = 0.
2. **The two pieces.** V_±ᵀGV_± = ½(M₀ ± L), where
   - M₀ = G₀₁ + g₂₂ wwᵀ with w = (α, β), and
   - L = [[2αg₀₂, αg₁₂ + βg₀₂], [αg₁₂ + βg₀₂, 2βg₁₂]].
   By the parallelogram law and the inequality between arithmetic and quadratic means,

     ½(‖M₀+L‖ + ‖M₀−L‖) ≤ √(‖M₀‖² + ‖L‖²).

3. **Bound on ‖M₀‖².** ‖M₀‖² = ‖G₀₁‖² + |g₂₂|² + 2Re(g₂₂ wᵀḠ₀₁w). Choose the overall phase of w to make the last term ≤ 0.
4. **Bound on ‖L‖².** Write a = |g₀₂| and b = |g₁₂|. Choose the relative phase so that αg₁₂ and βg₀₂ point in opposite directions. Then

     ‖L‖² = (4a² + 2b²)|α|² + (4b² + 2a²)|β|² − 4ab|α||β|.

   This quadratic form in (|α|, |β|) has smallest eigenvalue exactly 2(a² + b²), attained at (|α|, |β|) ∝ (b, a).
5. **Total.** The bound is ‖G₀₁‖² + |g₂₂|² + 2|g₀₂|² + 2|g₁₂|² = ‖G‖². ∎

(twopoint.py implements this construction:
- on 3000 random cases, the resolution of the identity and the wedge condition are exact to 10⁻¹⁵;
- the largest relative excess over ‖G‖ is −3.7·10⁻⁸;
- adversarial Nelder–Mead in advP.py, over 20 starts, gives at most −1·10⁻¹⁵.)

### 8.4 Single-plane P1× at (d_A, d_B) = (2, 3)

**Proposition 8.4.** Let d_A = 2 and d_B = 3. For any planes ω, ω′ ⊂ B, write S_{X,ω} for the S-matrix of X compressed to ω. Then

  ℓ_A(XY†) ≥ −½‖T_X‖‖T_Y‖ + ½|⟨S_{X,ω}, S_{Y,ω′}⟩_det|.

*Proof.*

1. **Rotate.** Rotate B separately on the two sides (Lemma 2.1) so that ω = ω′ = e₀∧e₁.
2. **Split.** Take V_± from Lemma 8.3 with G = T_X, and V′_± from Lemma 8.3 with G = T_Y. Set
   - K_± := V_±ᵀ and K′_± := V′_±ᵀ, which satisfy Σ K_±†K_± = 1;
   - X_± := (1⊗K_±)X and Y_± := (1⊗K′_±)Y, which are tensors with two B-slices.
3. **ℓ_A splits exactly.** In the polarised form ℓ_A = Σ⟨u_k v_l|L_A⊗1_{BB′}|u_l v_k⟩, insert 1_B = ΣK_i†K_i on each copy. This gives

     ℓ_A(XY†) = Σ_{±,±′} ℓ_A(X_± Y_{±′}†).

4. **Apply d = 2 to each pair.** Theorem 1 (P1×_A at d = 2) applies to each pair. Use the following facts:
   - T_{X_±} = V_±ᵀ T_X V_±.
   - S is antisymmetric-bilinear in the slices, so S_{X_±} = Σ_{b<b′}(Λ²V_±)_{bb′} S(x_b, x_{b′}).
   - Hence Σ_± S_{X_±} = S_{X,ω}.
5. **Sum.** Summing the four bounds gives

     ℓ_A ≥ −½(Σ_±‖T_{X_±}‖)(Σ_{±′}‖T_{Y_{±′}}‖) + ½|⟨Σ S_{X_±}, Σ S_{Y_{±′}}⟩_det| ≥ −½‖T_X‖‖T_Y‖ + ½|⟨S_{X,ω}, S_{Y,ω′}⟩_det|. ∎

(twopoint.py on 3000 cases: the ℓ_A split is exact to 3·10⁻¹⁵, and both links of the chain have gap ≥ 0.01. Adversarial L-BFGS in mono.py on the proposition gives a minimum normalised slack of +8·10⁻¹⁰ over 10 starts and +2.6·10⁻⁸ over 12 starts.)

**Mirror.** The A↔B swap gives the (3, 2) version for ℓ_B: the correction is ½|⟨T_{X,ω}, T_{Y,ω′}⟩_det| for planes ω, ω′ ⊂ A, and the P1 term is −½‖S_X‖‖S_Y‖.

### 8.5 Theorem 2 (GSL′ at d = 3)

For X, Y ∈ C³⊗C³⊗C² and W_A, W_B, W_AB ∈ SL(2),

  ℓ_A(XW_AY†) + ℓ_B(XW_BY†) + ℓ_AB(XW_ABY†) ≥ −2(D^A_X D^A_Y + D^B_X D^B_Y).

*Proof.* Take the Schmidt planes (α_j, β_j), j = 1, 2, 3, of Lemma 8.2 for C_AB.

1. **ℓ_A.** By §8.1, ℓ_A(C_A) = Σ_j ℓ_A(C_{A,α_j}). Proposition 8.4, applied to (X_{α_j}W_A, Y_{α_j}) with ω = ω′ = β_j, gives
   ℓ_A(C_A) ≥ Σ_j [−2 D^A_{X_{α_j}} D^A_{Y_{α_j}} + ½|S_{J_j}|].
2. **ℓ_B.** The mirror of Proposition 8.4 gives
   ℓ_B(C_B) ≥ Σ_j [−2 D^B_{X^{β_j}} D^B_{Y^{β_j}} + ½|T_{J_j}|].
3. **ℓ_AB.** Lemma 8.2 gives
   ℓ_AB ≥ −½ Σ_j (|T_{J_j}| + |S_{J_j}|).
4. **Add.** The correction terms cancel, leaving −2 Σ_j (D^A_{α_j} D^A_{α_j} + D^B_{β_j} D^B_{β_j}).
5. **Cauchy–Schwarz.** Since Σ_j (D^A_{X_{α_j}})² = (D^A_X)² (§8.1), Cauchy–Schwarz gives the result. ∎

Exactly as in §7, this yields **AH₂(1) at d = 3**, and then, with agentAH2 Corollaries 1.2 and 2.1, **AH₂(t) for all t ∈ [0,1] at d = 3, in particular t = 2/3.**

(gsl3_chain.py checks every link of this proof on 400 random instances with random W_S ∈ SL(2). The smallest gaps are:
- A-plane step: 0.023;
- B-plane step: 0.032;
- AB block bound: 0.12;
- the total versus the chain: 1.01;
- the chain versus −2(DD + DD): 4.5·10⁻⁴.

Adversarial GSL′ at d = 3, run in gslp3.py over 12 starts, gives a minimum normalised slack of 2.5·10⁻¹⁰.)

---

## 9. Verification scripts

| Script | What it checks |
|---|---|
| chk1.py | T and S against agentPL1's definitions; ℓ_A = Σf(X_sY_t†) = Tr(ρ_A adj σ_A) − ‖T(ψ,φ)‖²; det S = det T = det R |
| nform.py | Explicit normal form, Lemma 2.1 scaling, Lemma 4.1 (i)–(v) |
| verify_chain.py | Lemma 5.1, steps (a)–(d) |
| candW2.py, candV.py | Adversarial checks of W2 and W2d (min ≈ 10⁻¹¹) |
| ab.py | Mirror P1×_B; ℓ_AB = ⟨N, Nᵀ⟩; det β identity; adversarial GSL′ at d = 2 |
| red3.py, chkDB.py | Plane decompositions at d = 3 (ℓ and D^A, D^B to 10⁻¹⁵); Schmidt-adapted m |
| twopoint.py, advP.py | Lemma 8.3 and Proposition 8.4 chain |
| mono.py | Adversarial check of Proposition 8.4 |
| gsl3_chain.py | Every link of Theorem 2 |
| gslp3.py | Adversarial GSL′ and GSL at d = 3 |
