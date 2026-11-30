# TRANSFERS48: proof structure of the two-copy endpoint (rank-two partial-trace inequality)

Date: 2026-11-30. Target: for rank C ≤ 2 on C^d ⊗ C^d,
  ‖Tr₁C‖² + ‖Tr₂C‖² ≤ 2‖C‖² + ½|Tr C|²,  equivalently q₂(−½, C) ≥ 0,
where q₂(α,C) = ‖C‖² + α(‖Tr₁C‖² + ‖Tr₂C‖²) + α²|TrC|².

## Method and status
- All four sources fetched from ar5iv HTML (HTTP 200): 2607.24479, 2607.23416, 2607.21367, 2607.24309. Saved under /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit48/ (ar5iv_*.html, txt_*.txt). PDFs were not fetched.
- Equations were read from the text conversion. Display math was flattened, so constants were checked by re-deriving where possible.
- Not checked line by line: Bharti eq. (45) (alternating-tensor bound), Song–Chen Prop. 2 / Appendix A, Fraser et al. Lemma 7.1 and eq. (27), Fu–Gao–Park's final step ‖Qψ_ϕ‖² ≤ ½ and the ‖𝒬_V‖ constant. These are marked below.
- BLOCKED: none.

## 1. Bharti, Gajjala, Haug, arXiv:2607.24479

**(a) Statements.** Thm 1.1 (eq. 2): for rank C ≤ 2 on U⊗V, ‖Tr_U C‖² + ‖Tr_V C‖² ≤ 2‖C‖² + ½|TrC|², sharp (constants jointly sharp for dim ≥ 2). Thm 6.1 (eq. 69) is the same statement. Cor. 6.3 is the traceless version with coefficient (½ − 1/m − 1/n).

**Thm 8.3 (precise hypothesis).** C ≠ 0, rank C ≤ 2, and C = C_{B₁}⊗…⊗C_{B_m} for a partition {B_r} of [k] (eq. 77). Hypothesis: every factor of rank two satisfies |B_r| ≤ 2. Conclusion: q_k(α,C) ≥ 0 for all α ∈ [−½, 1] (eq. 79).

**(b) Proof steps.**
1. Thm 6.1: C = Σ_{r=1}^{2} |e_r⟩⟨d_r| with e_r orthonormal and d_r = C*e_r.
2. Purify: ψ = (e₁⊗q₁ + e₂⊗q₂)/√2 on U⊗V⊗Q, Q = C², δ = Σ d_r⊗q_r (eq. 25). The qubit marginal is I/2.
3. Lemma 3.2 (eq. 26): ⟨δ,(ρ_{JQ}⊗I)δ⟩ = ½‖Tr_J C‖². Hence ⟨δ,H₂(ψ)δ⟩ = q₂(−½,C) (eq. 28).
4. Prop. 5.1 (eq. 54): for any ψ with maximally mixed qubit marginal, H_ψ = I + ½ρ − ρ_{UQ}⊗I − I⊗ρ_{VQ} ⪰ 0.
   - Key identity (56): H_ψ = Φ(ρ^{T_UV}) + ½(I − ρ), with Φ = Λ_U⊗Λ_V⊗id and Λ_E(X) = Tr(X)I − Xᵀ, which is completely positive via skew Kraus operators L_ij.
   - Schmidt form ψ = (e₁⊗q₁+e₂⊗q₂)/√2 gives ρ^{T_UV} = ½P₊ − ½P₋ (eq. 59). So H_ψ = ½Φ(P₊) + ½(I − ρ − Φ(P₋)).
   - Key inequality: Φ(P₋) ⪯ I − ρ. Write Φ(P₋) = 𝒯𝒯*, with 𝒯c = Σ c_{αβ}(L_α⊗M_β⊗I)η. Then ‖𝒯c‖² = ½(‖K_cē₁‖² + ‖K_cē₂‖²) ≤ ¼‖K_c‖² = ‖c‖² (using ‖K_c‖² = 4‖c‖², eq. 66, and eq. 45). So 0 ⪯ Φ(P₋) ⪯ I. Also ⟨ψ,𝒯c⟩ = 0 (eq. 68), so ran 𝒯 ⊆ ψ^⊥ and 𝒯𝒯* ⪯ I − ρ.
5. ⟨δ,H_ψδ⟩ ≥ 0 with Lemma 3.2 gives 0 ≤ N − ½S + ¼T, which rearranges to eq. (69). Here N = ‖C‖², S = the two partial-trace norms, T = |TrC|².
6. Sharpness: C = P⊗|v⟩⟨w| with P a rank-2 projector.

**(c) Local?** No. The proof uses the whole rank-2 bipartite operator, through its Schmidt-type purification on U⊗V⊗Q. The two partial traces enter only as Lemma 3.2 identities. Nothing is reduced to two-site partial traces of a larger object.

**(d) Extension.** Pure tensor products extend exactly (Prop. 8.2: q_k(α, ⊗C_{B_r}) = ∏ q_{|B_r|}(α, C_{B_r})). Thm 8.3 is the only extension and covers only product C with a rank-two block of size ≤ 2. Sums of pieces are not covered, because q_k is quadratic and cross terms do not factor. The paper states that the k ≥ 3 endpoint is open (eq. 103). It says that tensoring 2-positivity "cannot be assumed" (near line 2370 of the text).

**Thm 8.3 proof idea.**
- Ranks multiply, so all block factors have rank 1 except possibly one of rank 2.
- Rank-one blocks: Lemma 8.1 gives q_k ≥ 0 for any rank ≤ 1 operator and α ∈ [−1,1], via block positivity of ⊗(I + αF_i)^Γ.
- Rank-two block on one copy: q₁(α,D) = ‖D‖² + α|TrD|² ≥ 0 for α ≥ −½, using |TrD|² ≤ rank(D)‖D‖² (eq. 18).
- Rank-two block on two copies: Thm 6.1 gives q₂ ≥ 0 for α ∈ [−½, 0]. Eqs. (74)–(75) give q₂ ≥ (1+α)(1+2α)N. For α ≥ 0 the claim is trivial.
- The product of nonnegative factors (eq. 78) is nonnegative.

## 2. Song and Chen, arXiv:2607.23416

**(a) Statement.** Thm 5 (eq. 29): for C on C^m⊗C^n with rank ≤ 2, ‖Tr_A C‖_F² + ‖Tr_B C‖_F² ≤ 2‖C‖_F² + ½|TrC|². This is q^{(2)}_{−1/2}(C) ≥ 0. Prop. 8 (eq. 38) gives q^{(n)}_{−1/2}(C) ≥ 2^{−n}‖C‖² for rank one and all n. Sec. IV says the general-n rank-two case is open.

**(b) Proof steps.**
1. Eq. (14): C = |x₁⟩⟨e₁| + |x₂⟩⟨e₂|. Define w = e₁⊗x₂ − e₂⊗x₁ (eq. 15) and S = span{e₁,e₂}.
2. Prop. 2 (eq. 16; Appendix A not read): q^{(2)}_{−1/2}(C) = 2‖P₋₋(e₁⊗x₁)‖² + ‖P₋₋(e₁⊗x₂ + e₂⊗x₁)‖² + 2‖P₋₋(e₂⊗x₂)‖² + ‖P₊₊w‖² − ½‖P_{Sym²S}w‖². Here P_{±±} are projectors onto symmetric/antisymmetric parts under the two copy swaps.
3. Lemma 3 (eq. 18): for z in Ran P₋₋ with coefficient matrix Z (Zᵀ = Z), ⟨z|(Q⊗I + I⊗Q)z⟩ ≤ 2(σ₁² + σ₂²) ≤ ‖Z‖_F² = ‖z‖². Proof: Ky Fan's principle, then a Schmidt-type decomposition (eq. 20) and the projection estimate (eqs. 21–24).
4. Lemma 4 (key, eq. 25): for ξ ∈ R⊗H with R two-dimensional, ‖P_{Sym²R}ξ‖² ≤ 2‖P₊₊ξ‖². Proof: split ξ₀ = y + u, with N = P_R⊗I + I⊗P_R, Ny = 2y, Nu = u. Then ‖P₋₋ξ₀‖² ≤ ½‖y‖² + ‖u‖² by Cauchy–Schwarz and Lemma 3. Combined with ‖P₊₊ξ‖² = ‖ξ₀‖² − ‖P₋₋ξ₀‖², this gives ‖P₊₊ξ‖² ≥ ½‖y‖².
5. Thm 5: apply Lemma 4 to |w⟩ with R = S. The remaining terms of eq. (16) are nonnegative. The paper's written argument for this step is three lines and is only sketched.

**(c) Local?** No. It uses the rank-2 decomposition of the whole operator and works on two copies of the bipartite space, with swap operators F_A and F_B. It does not reduce to partial traces.

**(d) Extension.** The paper says the n-copy case needs control of 2^{n−1} even-parity sectors, which gives "several coupled obstruction terms rather than the single term controlled by Lemma 4" (Sec. IV). Only the rank-one case extends to all n. Lemma 4's two-dimensional subspace S is specific to rank two on a pair.

## 3. Fu, Gao, Park, arXiv:2607.21367 (Sec. 3)

**(a) Statement.** Thm 1.1: the Werner state ρ_{−1/2} in any dimension d is 2-copy undistillable. Equivalently, its 2-copy threshold equals its 1-copy threshold. The matrix inequality is Lemma 3.1 (9): for Hilbert–Schmidt orthonormal V₁, V₂ and any W ∈ 𝒦, ‖Σ V_i*W_i‖² + ‖Σ W_iV_i*‖² ≤ 2Σ‖W_i‖² + ½|Σ Tr(V_i*W_i)|². This is the Thm 1.1 inequality written in V, W coordinates.

**(b) Proof steps.**
1. Lemma 3.1 (1)⇔(2): expand (ρ^Γ_{−1/2})^{⊗2} = (1/(2(d²−d/2)²))[2I − (P_Ω^{(13)}⊗I + I⊗P_Ω^{(24)}) + ½P_Ω⊗P_Ω] and evaluate on ψ = ψ_{V,W}.
2. Lemma 3.1 (3)⇔(4): block form (eq. 12) of 2I + P_V − S*S, and a Schur complement. The conditions are h_V ≤ 3, 2I − K_V ≥ 0, and |g_V⟩⟨g_V| ≤ (3 − h_V)(2I − K_V).
3. Lemma 3.3 (eq. 17): ⟨𝒬_V, D𝒬_V[W]⟩ = −(1/√2)⟨g_V,W⟩.
4. Lemma 3.4 (eqs. 18–19): ‖D𝒬_V[W]‖² ≤ ⟨W,(2I − K_V)W⟩. The proof uses ψ_{V,W} and I + F^{(13)} + F^{(24)} − F^{(13)}F^{(24)} = 2(I − 2Q), with Q = Π_A^{(13)}⊗Π_A^{(24)}.
5. Thm 2.4 (eq. 6): for states with Schmidt rank ≤ 2 across 12:34, ⟨ψ|Q|ψ⟩ ≤ ½. Proof: reduce to ϕ ∈ Ran Q, which is flip-symmetric across 12:34. Its Schmidt coefficients s_i give max overlap with Schmidt-rank-2 states equal to s₁² + s₂² (JK10, Thm 3.3). The optimal state lies in span{v₁,v₂}, and the displayed chain ends with ‖Qψ_ϕ‖² ≤ ½. That last inequality is asserted in the chain and was not reconstructed.
6. Main proof: |⟨g_V,W⟩|² ≤ 2‖𝒬_V‖²‖D𝒬_V[W]‖² ≤ (3 − h_V)⟨W,(2I − K_V)W⟩. The constant in ‖𝒬_V‖² was not re-derived. Lemma 3.1 (4) then closes the proof.

**(c) Local?** No. The argument is a 4-fold antisymmetric projector on two copies, applied to the full pair (V, W). It is not a two-site partial-trace argument.

**(d) Extension.** Two copies only. Thm 2.4 is dimension-free but is a two-copy Schmidt-rank statement. The paper gives no multi-copy or tensorization statement.

## 4. Fraser, Huber, Pozsgay, Vona, arXiv:2607.24309

**(a) Statement.** Thm A (eq. 4): for rank C ≤ r on C^{d₁}⊗C^{d₂}, ‖tr₁C‖² + ‖tr₂C‖² ≤ r‖C‖² + (1/r)|trC|². At r = 2 this is exactly Bharti Thm 1.1. Cor. B: the two-ququart Werner state at α = −½ is not 2-copy distillable. Cor. C: 2-copy undistillability holds iff α ≥ −½.

**(b) Proof steps (Sec. 8).**
1. Balanced rank-r decomposition (Lemma 7.1, not read in detail): C = Σ x_i y_i*, with Gram conditions x_i*x_j = y_i*y_j = g_ij, y_i*x_i = τ = trC/r, and δ_i = g_ii.
2. ‖Φ(C)‖² equals the left side (eq. 27, not inspected), so the left side is ‖Φ(C)‖² = Σ_{i,j} ⟨Φ(x_iy_i*),Φ(x_jy_j*)⟩ (eq. 55).
3. Diagonal (Lemma 6.4, eq. 31, the rank-one inequality): ‖Φ(xy*)‖² ≤ ‖x‖²‖y‖² + |y*x|². So ‖Φ(x_iy_i*)‖² ≤ δ_i² + |τ|² (eq. 56).
4. Cross terms: ⟨Φ(x_iy_i*),Φ(x_jy_j*)⟩ = ⟨Φ(y_jy_i*),Φ(x_jx_i*)⟩ (eq. 57, Cor. 6.7). Cauchy–Schwarz, then ‖Φ(y_jy_i*)‖² ≤ δ_iδ_j + |g_ij|² and the same for x_jx_i*. So |cross| ≤ δ_iδ_j + |g_ij|² (eq. 63).
5. Sum: ‖Φ(C)‖² ≤ (Σδ_i)² + r|τ|² + 2Σ_{i<j}|g_ij|² (eq. 65).
6. Gram identities: ‖C‖² = tr G² = Σδ_i² + 2Σ_{i<j}|g_ij|² (eq. 69), and (1/r)|trC|² = r|τ|² (eq. 70).
7. The difference is r‖C‖² + (1/r)|trC|² − ‖Φ(C)‖² ≥ Σ_{i<j}(δ_i−δ_j)² + 2(r−1)Σ_{i<j}|g_ij|² ≥ 0 (eqs. 71–73, Lagrange identity).

**(c) Local?** No. It uses the balanced decomposition of the whole operator. The bound is a function of its Gram matrix.

**(d) Extension.** Thm A is for two tensor factors only. No multi-party statement is given.

## 5. Does Bharti Thm 8.3, or its proof, imply Lemma M?

**Observation 1 (my derivation from the sources' identities).** If Tr_J C = 0 for all |J| ≥ 2, then TrC = 0 for n ≥ 2. The q_n sum then reduces to q_n(−½, C) = ‖C‖² − ½Σ_i‖Tr_iC‖². So Lemma M, with Σ over the single-click terms, is equivalent to q_n(−½, C) ≥ 0 for slice-satisfying rank-2 C. The identity is mine. The sum index i should be fixed: all sites, or only matched sites.

**Observation 2 (my derivation).** Thm 1.1 with U = {i}, V = rest is valid. For n ≥ 3 the slice gives Tr_rest C = 0, so ‖Tr_iC‖² ≤ 2‖C‖². That is a per-site bound with constant 2. Summing over the two sites of a matched edge gives 4, not 2. A joint two-site bound is needed.

**Observation 3 (checked).** The n = 2 case of Lemma M is exactly Thm 1.1 with TrC = 0. So one edge is covered by the source.

**Observation 4.** The user's example C = zz† − aa† with z = (√99|00⟩ + |22⟩)/10, a = |11⟩ is not a product across any split of its two sites. Its range is span{z, |11⟩}. A product D⊗|e⟩⟨f| would need both range vectors to share one site-2 factor, but z's site-2 components span |0⟩ and |2⟩. So Thm 8.3 does not apply to it. Thm 1.1 does, since it needs no product structure.

**Answer.** No. Thm 8.3 applies only to C = ⊗C_{B_r} with a rank-two block of size ≤ 2. Lemma M's C is a general rank-2 operator, and for a matching with n ≥ 3 it need not factor over the edges. Prop. 8.2 is exact only for products. The paper explicitly does not assume tensorization. The building block is Thm 1.1, which applies to each edge's two-site contraction. Contracting the other sites of a rank-2 C with product vectors gives a rank ≤ 2 two-site operator, as I checked. But no source proves that its partial traces reproduce the single-click sums Tr_iC. That gluing step is the gap in Lemma M. Lemma M is not implied by Thm 8.3. It is close in spirit: both are built on Thm 1.1 and on rank-one positivity.

## Sources
- arXiv:2607.24479 (Bharti, Gajjala, Haug): https://arxiv.org/abs/2607.24479 (fetched via ar5iv)
- arXiv:2607.23416 (Song, Chen): https://arxiv.org/abs/2607.23416
- arXiv:2607.21367 (Fu, Gao, Park): https://arxiv.org/abs/2607.21367
- arXiv:2607.24309 (Fraser, Huber, Pozsgay, Vona): https://arxiv.org/abs/2607.24309
