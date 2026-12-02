# Agent POL: proofs

What this file proves:
- **Theorem 1.** (D1) and the closed form g_j(U,U) = 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL), for **every** frame and site.
- **Corollary 1.** With agentRS's QI, this gives FO♯(U,U) unconditionally (u = v, full CGSL form, independent SL(2) per site).
- **Theorem 2 (MID).** g_j(U,V) ≥ ½[g_j(U,U) + g_j(V,V)] for all frames, from an exact "split identity".
- **Corollaries 2a–2c.** FO♯(U,V) for every pair with equal Wootters-norm profiles, and a single-frame sufficient condition in general.
- **Proposition 3.** The polarised 4-qubit identities (exact, symbolic).
- **Proposition 4.** A closed form for jointly Bell-diagonal pairs, which proves GEOM for them.

**FO♯ for general u ≠ v is NOT proved.** See RESULTS.md for what remains.

Run every check from `lemma/agentPOL/` with `python3 -I <script>`; outputs are saved as `*.out`.

## Conventions

These are the agentFOS/agentRS conventions.
- ψ = (u₀|0⟩_L + u₁|1⟩_L)/√2 on sites A, B, C, L. For a frame, ρ := ρ_jL = Tr_{kl}ψψ†, so Tr_jρ = I/2.
- σ := ρ_jL for the frame V.
- R_j(X) := I_j ⊗ Tr_j X − X is the reduction map on site j.
- Σ := σ_y⊗σ_y and X̃ := ΣX̄Σ.
- λ(ρ) are the Wootters numbers of ρ; F(ρ, ρ̃) = (Σλ)² and t := Tr ρρ̃ = Σλ².
- ρ^A := (I⊗A)ρ(I⊗A)† for A ∈ SL(2,ℂ), acting on L.
- FO♯ (CGSL form): exc(U,V) := Σ_j g_j(U,V) + 2Σ_j D^j_U D^j_V − 6X_UX_V ≥ 0, where g_j = inf over SL(2) of the FOS Lorentz functional 𝒱_j (FOS Lemma 1).

---

## Lemma 0 (two-qubit form of every sector value)

For all frames U, V and every site j:

  g_j(U,V) = inf_{A∈SL(2,ℂ)} 4 Tr[ρ^A R_j(σ)] = inf_A [ 2Tr ρ^A − 4Tr(ρ^A σ) ],  with R_j(σ) = ½I − σ.

*Proof.*
1. ρ^A has Bloch matrix RΛ_Aᵀ (FOS Lemma 1, step 3), and R_{0ν} = S_{0ν} = δ_{ν0}. So Tr ρ^A = Λ₀₀ and 4Tr(ρ^Aσ) = Σ_{μν}(RΛᵀ)_{μν}S_{μν}.
2. FOS's 𝒱_j(Λ) = Σ_μη_μΣ_ν(RΛᵀ)_{μν}S_{μν} = 2Λ₀₀ − Σ_{μν}(RΛᵀ)_{μν}S_{μν}.
3. Finally R_j(σ) = I⊗σ_L − σ = ½I − σ. ∎

Checks:
- `chk_D1.py` S0: Lorentz form = trace form for random A, error 4·10⁻¹⁵.
- `t0.py` → `t0.out`: the infimum equals CG3's r₂ + r₃ + r₄ − r₁ on 12 random sectors (8 digits).

**Useful identities (all checked in `chk_D1.py` S1).**
- R_j(σ) = (σ_y⊗I)σ^{T_j}(σ_y⊗I).
- R_j((B⊗C)X(B⊗C)†) = (B^{−†}⊗C) R_j(X) (B^{−†}⊗C)† for B, C ∈ SL(2).

## Theorem 1 ((D1) and the closed form at u = v)

For every 2-qubit PSD ρ on (j, L) define h(ρ) := inf_{A∈SL(2)} Tr[ρ^A R_j(ρ)].

(a) h(ρ) = ½(Σλ)² − Σλ² whenever ρ has full rank, and h(ρ) ≥ ½(Σλ)² − Σλ² always.

(b) For every frame and site:
  g_j(U,U) = 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL);
  (D1) holds: the minimum in FOS (2.1) is attained at O = I;
  and min_q F(θρ_j^{+q}, ρ_j^{−q}) = F(ρ_jL, ρ̃_jL). This last statement is agentRS's numerical "attainment" remark, now PROVED.

*Proof of (a).*

**Step 1 (invariance).** h((B⊗C)ρ(B⊗C)†) = h(ρ) for all B, C ∈ SL(2).
- The B part: by the covariance of R_j, Tr[(B⊗A)ρ(B⊗A)†(B^{−†}⊗I)R(ρ)(B^{−1}⊗I)] = Tr[ρ^A R(ρ)].
- The C part: R_j(ρ^C) = (I⊗C)R_j(ρ)(I⊗C)†, so Tr[(ρ^C)^A R(ρ^C)] = Tr[ρ^{C†AC} R(ρ)]. The map A ↦ C†AC is a bijection of SL(2).
- The right side of (a) is also invariant, since ρρ̃ ↦ (B⊗C)ρρ̃(B⊗C)^{−1}.
- Check S2: error 1·10⁻¹².

**Step 2 (normal form).** Let ρ have full rank.
- f(B,C) = Tr[(B⊗C)ρ(B⊗C)†] ≥ λ_min(ρ)Tr(B†B)Tr(C†C) is coercive on SL(2)², so it has a minimiser.
- Stationarity under B ↦ e^{εX}B (X traceless) gives Tr[(X + X†)ρ′_j] = 0, so ρ′_j ∝ I. Likewise ρ′_L ∝ I.
- A state with both marginals ∝ I is a T-state. Local unitaries (which lie in SL(2)) diagonalise T by a signed SVD.
- Hence ρ′ = Σ_i μ_i|Φ_i⟩⟨Φ_i| is Bell-diagonal, with Φ_i = (I⊗σ_i)Φ⁺ and s := Σμ_i.
- Bell states are invariant up to sign under Σ·conjugation, so ρ̃′ = ρ′ and λ = μ.
- Check S3: marginals ∝ I to 2·10⁻⁸; λ(ρ) = λ(ρ′) = eig(ρ′) to 4·10⁻¹⁵.

**Step 3 (Bell-diagonal computation).** Write A = Σ_m a_mσ_m, with det A = a₀² − a₁² − a₂² − a₃² = 1. Put x_m := |a_m|² and S := Σx_m.
- ⟨Φ_k|(I⊗A)|Φ_i⟩ = ½Tr(σ_kAσ_i), which has modulus |a_{k⊕i}|. Here ⊕ is the Klein-group product: σ_kσ_mσ_i ∝ I iff m = k⊕i.
- So with Q_m := μᵀP_mμ, where P_m is the Klein permutation matrix (P₀ = I), we get Tr(ρ′^Aρ′) = Σ_m x_mQ_m.
- Also Tr ρ′^A = sS, and R_j(ρ′) = (s/2)I − ρ′. Since Σ_mQ_m = s²:

  Tr[ρ′^A R(ρ′)] = Σ_m x_m w_m,  with w_m := ½Σ_nQ_n − Q_m.

- Check S4: error 7·10⁻¹⁵.

**Step 4 (linear minimisation).**
- *Constraints.* From Σ±a_m² = 1 and the triangle inequality, x lies in 𝒫 = {x ≥ 0 : S ≥ 1, x_m ≤ 1 + Σ_{n≠m}x_n}.
- *Facts about w.* Let M = argmin_m w_m.
  - w_n + w_M = Q_k + Q_l ≥ 0 for n ≠ M, where {k, l} is the complementary pair. This holds because μ ≥ 0.
  - Σx_mw_m − w_M = Σ_m x_m(w_m − w_M) + (S − 1)w_M.
- *If w_M ≥ 0*, both terms are ≥ 0.
- *If w_M < 0*, use S − 1 ≤ 2Σ_{n≠M}x_n (from x_M ≤ 1 + Σ_{n≠M}x_n). This gives ≥ Σ_{n≠M}x_n(w_n + w_M) ≥ 0.
- Hence inf_A = min_m w_m. Here Q₀ = Σμ² ≥ μᵀP_mμ = Q_m (Cauchy–Schwarz), so the minimum is w₀ = ½s² − Σμ², attained at A = I.
- Check S5: the linear bound and the facts hold on 200 random (μ, A), min slack 3·10⁻⁶ ≥ 0.

**Step 5 (full rank).** By Steps 1–4, h(ρ) = h(ρ′) = ½(Σμ)² − Σμ² = ½(Σλ)² − Σλ².
- *Optimiser.* If ρ = (B⊗C)ρ′(B⊗C)†, the optimum is at C†AC = I, i.e. A* = (CC†)^{−1}. This is Hermitian positive, so Λ_{A*} is a pure boost.

**Step 6 (all ρ).** h is an infimum of continuous functions of ρ, so it is upper semicontinuous.
- With ρ_n = (1 − 1/n)ρ + I/(4n) (full rank): h(ρ) ≥ limsup h(ρ_n) = ½(Σλ)² − Σλ², by continuity of λ. ∎(a)

*Proof of (b).*

1. **Closed-form lower bound.** For a frame, ρ_L = I/2 and g_j(U,U) = 4h(ρ) (Lemma 0). So g_j(U,U) ≥ 2F(ρ,ρ̃) − 4t, with equality for full-rank ρ_jL.

2. **Identity at O = I.** Combine three known facts:
   - agentRS Step 1: τ + ¼(C₊ − C₋)² = m + 1 − F(θρ₊, ρ₋);
   - agentFOS Prop. B: 2t_⊥ − α₊·α₋ − C₊C₋ = 2τ − 1 + ½(C₊ − C₋)², and m = t_⊥ − α₊·α₋;
   - 4t = 1 + m.

   Together they give: **C₊C₋ − t_⊥ = 2F(θρ₊^q, ρ₋^q) − 4t** for every q. This is the value of FOS (2.1) at O = I after the rapidity minimisation.

3. **Full rank.** The optimiser A* of Step 5 is a pure boost, so it is one of the O = I candidates. Hence
   g = min_q[C₊C₋ − t_⊥] = 2min_qF(θρ₊, ρ₋) − 4t.
   Comparing with 1: min_qF(θρ₊, ρ₋) = F(ρ, ρ̃) when ρ_jL has full rank.

4. **Density.** Both sides of that equality are continuous in ψ: the left is a minimum over compact S² of a continuous function. Frames with full-rank ρ_jL are dense. So the equality holds for every frame.

5. **Conclusion.** For any frame, FOS Prop. B step 1 gives g ≤ min_q[C₊C₋ − t_⊥] = 2F(ρ,ρ̃) − 4t, and 1 gives ≥. So the closed form is exact, and the minimum of (2.1) is attained at O = I (D1). ∎

**Checks** (`chk_D1.py` → `chk_D1.out`, `chk_mid.py` → `chk_mid.out`):
- S6: g(U,U) − (2F − 4t) ≥ −1.5·10⁻¹⁴ by direct SL(2) minimisation, including GHZ, onesite and W/flip.
- The closed form against CG3's r-formula on families and 100 random frames: 3.5·10⁻⁸.
- Attainment min_qF(θρ₊, ρ₋) = F(ρ, ρ̃) on 20 random frames plus all families: 6·10⁻⁹.

### Corollary 1 (FO♯ at u = v, unconditional)

Σ_j g_j(U,U) = Σ_j(2F_j − 4t_j) ≥ 2(1 + 2|H|²) − 4(1 + ½|H|²) = Σ_jm_j − 3. The inequality uses agentRS QI and Step 6b.

This is FO♯(U,U) (agentFOS Prop. B form), with arbitrary independent SL(2) in every sector. ∎

Two by-products:
- The u = v excess is exactly exc(U,U) = 2(Σ_jF_j − 1 − 2|H|²), i.e. twice the QI slack.
- At u = v, agentFOS's Δ_j = 2(F_j − 1) ≤ 0.

---

## Theorem 2 (MID: the cross sector dominates the mean of the diagonal sectors)

For all frames U, V and every site j:

  g_j(U,V) ≥ ½[g_j(U,U) + g_j(V,V)].

More precisely, write C ∈ SL(2) in polar form C = W Q, with W ∈ SU(2) and Q > 0, det Q = 1. Put σ′ := σ^{W†} and val_{ρσ}(C) := 2Tr ρ^C − 4Tr(ρ^Cσ). Then there is an **exact split identity**:

  val_{ρσ}(C) = ½val_{ρρ}(Q) + ½val_{σ′σ′}(Q) + 2‖(I⊗Q^{1/2})(ρ − σ′)(I⊗Q^{1/2})‖_F².   (S)

*Proof.*
1. **Factorise C.** Set A₁ = Q^{1/2} and A₂ = Q^{1/2}W†. Then C = A₂†A₁, and both lie in SL(2).
2. **Cross term.** Tr(ρ^Cσ) = Tr(XY) with X = ρ^{A₁}, Y = σ^{A₂}. (Expand Tr[(I⊗A₂†A₁)ρ(I⊗A₁†A₂)σ].)
3. **Polarise.** −4Tr(XY) = −2TrX² − 2TrY² + 2‖X − Y‖².
4. **Diagonal terms.**
   - TrX² = Tr(ρ^{A₁†A₁}ρ) = Tr(ρ^Qρ).
   - TrY² = Tr(σ^{WQW†}σ) = Tr(σ′^Qσ′).
   - Since ρ_L = σ′_L = I/2: 2Tr ρ^C = Tr(C†C) = TrQ² = 2Tr ρ^Q = 2Tr σ′^Q. Hence val_{ρρ}(Q) = TrQ² − 4TrX² and val_{σ′σ′}(Q) = TrQ² − 4TrY².
   - Also Y = (σ′)^{A₁} and X − Y = (ρ − σ′)^{A₁}.

   So val_{ρσ}(C) = TrQ² − 2TrX² − 2TrY² + 2‖X − Y‖², which is (S).
5. **Bound.** val_{ρρ}(Q) ≥ g(ρ,ρ), and val_{σ′σ′}(Q) ≥ g(σ′,σ′) = g(σ,σ) by unitary invariance. Taking the infimum over C in (S) gives MID. ∎

**Checks** (`chk_mid.py` → `chk_mid.out`):
- factorisation: 5·10⁻¹⁵;
- trace identities: 5·10⁻¹⁵;
- (S): 1.2·10⁻¹⁴ (300 random C, including large boosts);
- MID with exact g on 300 random pairs plus families: min −2·10⁻¹⁶.

### Corollary 2a (exact reduction of FO♯)

Summing MID and using exc(U,U) from Corollary 1:

  exc(U,V) = Σ_j β_j + ½[exc(U,U) + exc(V,V)] − R(U,V),

where:
- β_j := g_j(U,V) − ½[g_j(U,U) + g_j(V,V)] ≥ 0;
- R(U,V) := Σ_j(D^j_U − D^j_V)² − 3(X_U − X_V)².

R depends **only on the Wootters-norm profiles** t_j = Tr ρ_jρ̃_j and t′_j:
- X² = (Σ_jt_j − 1)/2;
- (D^j)² = t_j − X² = (1 + t_j − t_k − t_l)/2.

The second follows from Σm = 1 + 2|H|² and 4t = 1 + m.

### Corollary 2b (FO♯ for equal profiles; PROVED)

If t_j(U) = t_j(V) for j = A, B, C, then R = 0. Hence exc(U,V) ≥ ½[exc(U,U) + exc(V,V)] ≥ 0, so FO♯(U,V) holds.

This covers:
- every pair V = (W_A⊗W_B⊗W_C)U·M, with local unitaries W and logical unitary M;
- in particular F4, F4ψ and the Bell family;
- and any pair of frames with the same t-profile.

Check: 200 random locally-unitarily related pairs give min exc(U,V) − ½(exc_UU + exc_VV) = +0.12.

### Corollary 2c (single-frame sufficient condition; PROVED)

FO♯(U,V) holds whenever R(U,V) ≤ (ΣF_j − 1 − 2|H_U|²) + (ΣF′_j − 1 − 2|H_V|²). The right side is the sum of the two QI slacks.

---

## Proposition 3 (polarised 4-qubit identities; PROVED exactly)

For arbitrary ψ_U, ψ_V ∈ (ℂ²)^{⊗4} define:
- Y_{XY}^j := Ψ_X^{jT}ΣΨ_Y^jΣ, where Ψ is written as rows (j, L) by columns (k, l);
- H_{XY} := ψ_Xᵀσ_y^{⊗4}ψ_Y;
- N := Ψ_Uᵀσ_y^{⊗3}Ψ_V, the 2×2 matrix with rows L_U and columns L_V;
- e₂(X,Z) := ½(TrX TrZ − TrXZ).

Then:
- (I1) Σ_j Tr(Y_U^jY_V^j) = ½H_UH_V − 4det N;
- (I2, POL-ID) Σ_j[e₂(Y_UV^j + Y_VU^j) + 2e₂(Y_U^j, Y_V^j)] = 3H_UV² + (3/2)H_UH_V;
- (I3) Σ_j e₂(Y_U^j, Y_UV^j + Y_VU^j) = (3/2)H_UH_UV;
- (I4) Σ_j e₂(Y_U^j, Y_V^j) = (5/4)H_UH_V + 2det N.

*Proof.*
- (I2) and (I3) are the s²t² and s³t coefficients of agentRS's identity Σ_je₂(Y_j) = ¾H² evaluated at ψ = sψ_U + tψ_V.
- (I4) follows from (I1) and Tr Y_U^j = H_U.
- All four are verified as polynomial identities by full sympy expansion in 32 variables (`sym_inv.py` → `sym_inv.out`: every difference expands to 0). They are also verified in exact Gaussian-integer arithmetic (`chk_inv.py` → `chk_inv.out`).

**Hand derivation of (I1), up to the overall sign (fixed by the expansion).**
- Use copies (U, U, V, V) and agentRS's Schouten notation.
- The L pairing must be α = (UU)(VV).
- The relabelling (12) gives I(β_s) = ½H_UH_V.
- Schouten at A, B, C gives Σ_jJ_j = 2K + ½H_UH_V, where:
  - J_j = Tr(Y_U^jY_V^j);
  - K = I(βββα) is the full ε-contraction of N, ∝ det N.

**Invariance.** H_UH_V, det N and Σ_je₂(Y_U, Y_V) are invariant under independent SL(2) on the two L's. The cross terms H_UV and Y_UV are not.

---

## Proposition 4 (jointly Bell-diagonal pairs; PROVED)

Let ρ = Σμ_i|Φ_i⟩⟨Φ_i| and σ = Σν_i|Φ_i⟩⟨Φ_i|, with s = Σμ and s′ = Σν. Then

  inf_A 4Tr[ρ^A(I⊗σ_L − σ)] = 2ss′ − 4 max_m μᵀP_mν.

*Proof.* Steps 3–4 of Theorem 1 apply verbatim with Q_m := μᵀP_mν ≥ 0 (so Σ_mQ_m = ss′). The w_M < 0 case uses w_n + w_M = Q_k + Q_l ≥ 0. ∎

**Consequence.** By SL(2)³-invariance of g (shared B on j; separate C_U, C_V on L) and λ = μ, λ′ = ν, every pair that is jointly SLOCC-equivalent to such a pair satisfies

  g = 2√(FF′) − 4max_m λᵀP_mλ′ ≥ 2√(FF′) − 4√(tt′)   (GEOM, by Cauchy–Schwarz).

Check: `chk_bellpair.py`, closed form 7·10⁻⁹ on 40 random pairs; GEOM slack ≥ 0.
