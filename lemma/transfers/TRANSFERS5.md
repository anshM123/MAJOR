# TRANSFERS5: literature extraction for the Werner endpoint and M_k (2026-11-29)

Scope: extraction of exact statements and proof mechanisms only. No proofs, no calculations. Quotes are from the pdftotext output of the fetched PDFs; formulas whose coefficients matter were checked against rendered page images where marked [IMG].

Target (Conjecture M_k): for rank-≤2 C on (ℂ^d)^{⊗k} and 0 ≤ t ≤ ½,
q_k(t,C) = Σ_{J⊆[k]} (−t)^{|J|} ‖Tr_J C‖²_F ≥ (1−2t)(1−t)^{k−1} ‖C‖²_F.

## 0. Sources, files, checks

| Item | Identifier | Local file (scratchpad lit/) | Notes |
|---|---|---|---|
| Bharti–Gajjala–Haug | arXiv:2607.24479 v1 (26/27 Jul 2026) | /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/2607.24479.pdf (+ .txt) | Pages 2, 10 rendered. |
| Fraser–Huber–Pozsgay–Vona | arXiv:2607.24309 v1 (27/28 Jul 2026) | .../lit/2607.24309.pdf (+ .txt) | Pages 3, 11 rendered. |
| Song–Chen | arXiv:2607.23416 v1 (26 Jul 2026) | .../lit/2607.23416.pdf (+ .txt) | Pages 3, 4, 7 rendered. |
| Tomar (v5 of concept 23604343) | Zenodo record 23992387 (2026-11-05) | .../lit/tomar_werner_copies.pdf (15 pp), .../lit/tomar_werner_supp.pdf (7 pp), plain text .../lit/tomar_plain.txt | md5 of main PDF 4712a821bd0c09d3c534567a8d90f914 and supplement 1e83458a56ad9fc478d5de15ca24471f match the Zenodo file checksums. Pages 2, 12 rendered. Record metadata in .../lit/zen_v5_meta.json. |
| Nov 2026 preprint (new) | arXiv:2611.34921 v1 (25 Nov 2026) | .../lit/2611.34921.pdf, .../lit/2611.34921.txt | Single author, unrefereed. See §5. Not verified. |

Numbering corrections against the request:
- BGH: the double-skew Ky Fan inequality is Thm 4.2 (not 6.1). Thm 6.1 is the rank-two partial-trace inequality (their Eq. (2)/(69)). Thm 3.1 is the map formulation; Thm 3.3 is the qubit-marginal (H_k) formulation.
- Tomar: the three-copy quartic relaxation is in Sec. 3; the three-copy theorem is Thm 1.1 (equivalent to Thm 1.2 = q_3 ≥ 0); four copies at d=3 is Prop 8.1; the k ≥ 6 bound is Thm 1.5 with proof Thm 9.2 and the profile LP in Sec. 9.

Search for new preprints (25–29 Nov 2026): arXiv API queries (Werner with distillability / partial trace / bound entanglement / partial transpose / NPT; rank two with partial trace), sorted by submission date, and Zenodo full-text queries (Werner distillability; bound entanglement NPT Werner). One hit in the window: §5. Zenodo returned no Werner-related items in the window.

## 1. Bharti–Gajjala–Haug, arXiv:2607.24479

Title: "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions". Authors: Kishor Bharti, Rishikesh Gajjala, Tobias Haug.

### 1.1 Statements

- Notation: q_k(α,C) = Σ_J α^{|J|} ‖Tr_J C‖²₂ (Eq. (3), (15)). Costa Rico criterion (Prop 2.2): ρ_α is k-copy distillable iff q_k(α,C) < 0 for some rank-≤2 C.
- Eq. (4): conjecture q_k(−½, C) ≥ 0 for all k and all rank C ≤ 2.
- Thm 1.1 / Eq. (2) [IMG, p.2 confirmed]: ‖Tr_U C‖²₂ + ‖Tr_V C‖²₂ ≤ 2‖C‖²₂ + ½|Tr C|² for rank C ≤ 2; the two constants are jointly sharp when dim U, dim V ≥ 2.
- Cor 1.2 / Thm 7.1: ρ_α two-copy undistillable iff α ≥ −½ (all d ≥ 2).
- Thm 3.1 (map formulation): for α ∈ [−1,1], TFAE: (1) ρ_α k-copy undistillable; (2) Φ_{α,d}^{⊗k} is 2-positive, with Φ_{α,d}(X) = Tr(X) I_d + αX; (3) q_k(α,C) ≥ 0 for all rank-≤2 C. At α = −½: Φ_d(X) = Tr(X) I_d − X/2.
- Lemma 3.2 (marginal contraction): for C = Σ_{r=1,2} |e_r⟩⟨d_r|, ψ = (1/√2) Σ_r e_r ⊗ q_r, δ = Σ_r d_r ⊗ q_r (q_r orthonormal in Q = ℂ²), one has ⟨δ,(ρ_{JQ}⊗I_{J^c})δ⟩ = ½‖Tr_J C‖²₂ for every J ⊆ [k].
- Thm 3.3 (qubit-marginal formulation): for fixed U_1..U_k, TFAE: (1) q_k(−½,C) ≥ 0 for all rank-≤2 C on U_1⊗…⊗U_k; (2) H_k(ψ) ⪰ 0 for every unit ψ on U_1⊗…⊗U_k⊗Q with ρ_Q = I/2. Identity: ⟨δ,H_k(ψ)δ⟩ = q_k(−½, C) (Eq. (28)).
- H_k(ψ) displayed values [IMG, p.2 confirmed]: H_1 = I − ρ; H_2 = I − ρ_{1Q} − ρ_{2Q} + ½ρ; H_3 = I − Σ_i ρ_{iQ} + ½ Σ_{i<j} ρ_{ijQ} − ¼ρ. The general Eq. (23) is garbled in extraction; the displayed H_1..H_3 fix the pattern as (identity) + Σ_{∅≠J} 2(−½)^{|J|} ρ_{JQ} ⊗ I_{J^c} (reading consistent with Eq. (28)). Treat the general form as an interpretation, not a quote.
- Lemma 4.1 (symmetric rank-two projection bound): for Z = Z^T with rank Z ≤ 2, ‖P_aa J_H(Z)‖₂ ≤ ½‖Z‖²₂, where P_aa = ¼(I − F_U)(I − F_V) and J_H is the coefficient isometry (Eq. (34)).
- Thm 4.2 (double-skew Ky Fan): for K ∈ Alt(U) ⊗ Alt(V): s₁(K)² + s₂(K)² ≤ ½‖K‖²₂ (Eq. (44)); consequently ‖Kf₁‖₂ + ‖Kf₂‖₂ ≤ ½‖K‖²₂ for orthonormal f₁, f₂ (Eq. (45)). Sharp for dim ≥ 2.
- Cor 4.3: ‖P_aa‖_{S(2)} = ½ (sup over Schmidt-rank-≤2 unit vectors).
- Prop 5.1 (qubit-marginal operator inequality, Eq. (54)): for unit ψ ∈ U⊗V⊗Q with ρ_Q = I/2, H_ψ = I + ½ρ − ρ_{UQ}⊗I_V − I_U⊗ρ_{VQ} ⪰ 0. (Eq. (54) text-checked; its coefficient is consistent with the rendered H_2 on p.2. Eq. (49) rendered on p.10.)
- Thm 6.1 (= Thm 1.1 restated): rank-≤2 C satisfies ‖Tr_U C‖² + ‖Tr_V C‖² ≤ 2‖C‖² + ½|Tr C|², sharp.
- Cor 6.3 (Eq. (71)): traceless version obtained by projecting out the scalar parts of both partial traces; not needed for M_k.
- Thm 7.1: proof of two-copy threshold. Uses Thm 6.1 (as S ≤ 2N + T/2 with N = ‖C‖², S = ‖Tr₁C‖² + ‖Tr₂C‖², T = |Tr C|²), then for −½ ≤ α ≤ 0 the rank bound |Tr C|² ≤ rank(C)‖C‖² (Eq. (18)) closes the estimate (Eqs. (74)–(75)).
- Lemma 8.1: for every k, every α ∈ [−1,1], and rank-≤1 C: q_k(α,C) ≥ 0. Proof uses block-positivity of partial transposes of I + αF_i across the regrouped cut.
- Prop 8.2 (exact block factorization): if C = C_{B_1}⊗…⊗C_{B_m} for a partition P of [k], then q_k(α,C) = Π_r q_{|B_r|}(α, C_{B_r}) (Eq. (78)).
- Thm 8.3 (rank-two cores on ≤2-copy blocks): if C ≠ 0, rank C ≤ 2, admits a factorization (77), and every rank-two factor lives on a block of cardinality ≤ 2, then q_k(α,C) ≥ 0 for every α ∈ [−½, 1] (Eq. (79)).
- Cor 8.4 (copy-irreducibility): if q_k(−½,C) < 0 for some rank-two C, then no tensor decomposition of C consists of rank-one factors only, nor localizes the unique rank-two factor to one or two copy blocks. The paper states: "No canonical finest tensor factorization is asserted."
- Thm 9.1 (complement-pair lower bound): for k ≥ 2, 0 ≤ a ≤ ½, rank-≤2 C: q_k(−a,C) ≥ p_k(a)‖C‖²₂, with p_k given by Eqs. (85) (k odd) and (86) (k even). Examples: p_2 = (1−a)(1−2a); p_3 = 1 − 6a; p_4 = 1 − 8a − 4a³ + 2a⁴; p_5 = 1 − 10a − 20a³.
- Def 9.2: γ_k = unique zero of p_k in (0, ½]. Values: γ_2 = ½, γ_3 = 1/6, γ_4 ≈ 0.1241036, γ_5 ≈ 0.0981112 (Table 1 gives γ_4 = 0.124103599697, γ_5 = 0.098111200886).
- Cor 9.3: α ≥ −γ_k ⇒ ρ_α k-copy undistillable in every dimension. Cor 9.4: kγ_k → arsinh(½) = log φ. Cor 9.5: if d > 1/γ_k, the interval [−γ_k, −1/d) is NPT and k-copy undistillable.
- Eq. (87): p_k(a) − r_k(a) ≥ 0 with r_k(a) = 1 + (1−a)^k − (1+a)^k (Qi–Gupur–Wu–Guo bound), giving γ_k > η_k.
- Eq. (8) / Cor 10.1–10.2 (Kronecker-sum form, dim 4): s₁(A⊗I₄ + I₄⊗B)² + s₂(...)² ≤ 2‖A‖² + ‖B‖² for traceless A, B. Not used for M_k.

### 1.2 Proof mechanism (Sec. 4–6, Sec. 11 summary)

The paper states the chain (Sec. 11): rank-two symmetric projection bound (Lemma 4.1) ⇒ double-skew Ky Fan (Thm 4.2) ⇒ maximally mixed qubit positivity (Prop 5.1) ⇒ rank-two partial-trace inequality (Thm 6.1).

Key steps:
1. Lemma 4.1. Takagi: Z = a xx^T + b yy^T with x = vec X, y = vec Y. Then ⟨z, F_U z⟩ = a²p_X + b²p_Y + 2ab Re t with p_X = Tr((X*X)²), t = Tr((X*Y)²), and |t|² ≤ p_X p_Y (via |Tr M²| ≤ ‖M‖²₂ for M = X*Y, and Cauchy–Schwarz on XX*, YY*). This makes ⟨z,F_U z⟩ ≥ 0 and yields ‖P_aa z‖ ≤ ½‖z‖.
2. Thm 4.2. Takagi of K with K^T = K (complex symmetry from Alt⊗Alt); take Z = (s₁u₁u₁^T + s₂u₂u₂^T)/s with s² = s₁² + s₂²; then s = ⟨P_aa J(Z), J(K)⟩ ≤ ½^{1/2}‖K‖₂ by Lemma 4.1 and Cauchy–Schwarz. Sharpness from L⊗L with L = [[0,1],[−1,0]].
3. Prop 5.1. Co-reduction map Λ_E(X) = Tr(X)I − X^T is completely positive: Λ_E = Σ_{i<j} L_ij X L_ij^* with L_ij = |e_i⟩⟨e_j| − |e_j⟩⟨e_i| (Eq. (49)–(51)). Reduction map R_E = Λ_E ∘ T (Eq. (52)). Then H_ψ = Φ(ρ^{T_UV}) + ½(I − ρ) with Φ = Λ_U⊗Λ_V⊗id (Eq. (55)–(56)).
4. Schmidt form ψ = (e₁⊗q₁ + e₂⊗q₂)/√2 and η = (e₁⊗q₂ − e₂⊗q₁)/√2, so ρ^{T_UV} = ½P₊ − ½P₋ (Eq. (57)–(59)). Reduces to Φ(P₋) ⪯ I − ρ (Eq. (61)).
5. Write T_c = Σ c_αβ (L_α⊗M_β⊗I)η; then Φ(P₋) = TT*; ‖T_c‖² = ½(‖K_c e₁‖² + ‖K_c e₂‖²) with K_c = Σ c_αβ L_α⊗M_β; ‖K_c‖²₂ = 4‖c‖²; dual double-skew bound (45) gives ‖T‖ ≤ 1 (Eq. (65)–(67)).
6. Support: ⟨ψ, T_c⟩ = 0 (Eq. (68)), so ran T ⊆ ψ^⊥ and TT* ⪯ I − ρ. This is the step that closes Eq. (61).
7. Thm 6.1: pick orthonormal e₁, e₂ spanning ran C, form ψ, δ with d_r = C*e_r; the identity ⟨δ,H_2(ψ)δ⟩ = q_2(−½,C) (Eq. (28), Thm 3.3) and Prop 5.1 give q_2(−½,C) ≥ 0.
8. Sharpness: C = P ⊗ |v⟩⟨w| with P a rank-2 projector, v ⊥ w (Eq. (70)); the traceless version (Cor 6.3).

### 1.3 Why the proof does not induct (every statement in the paper)

- Intro: "The two-copy proof does not formally induct, because partial trace can increase rank and 2-positivity is not generally preserved by tensor products."
- Sec. 3.1: "There is no general principle asserting that the tensor product of two 2-positive maps is again 2-positive." Tensor-stability is framed as belonging to the circle of questions of [16, 4].
- Sec. 3.3, recursion: q_{[k]}(α,C) = q_{[k−1]}(α,C) + α q_{[k−1]}(α, Tr_k C) (Eq. (32)). Three obstructions named: (i) at α = −½ the second term has the unfavourable sign; (ii) "partial trace does not preserve the rank-two class: already a rank-one maximally entangled projection can have a full-rank partial trace"; (iii) the first term keeps the last system as a spectator. In the map language, the obstruction is "the absence of a general tensor-product closure law for 2-positive maps."
- Thm 3.3 remark: H_3 ⪰ 0 for all admissible ψ is "already equivalent to the unresolved three-copy endpoint"; the proof establishes only H_2 ⪰ 0.
- Remark 7.3: two-copy undistillability is not the same as bound entanglement; the higher-copy endpoint asks for tensor-stable 2-positivity of Φ_d or positivity of all H_k(ψ).
- Sec. 11: "tensoring Φ_d^{⊗2} with another copy of Φ_d is precisely the new assertion to be proved; it cannot be assumed. Likewise, the recursion for q_k applies the lower-copy form to partial traces whose rank may be arbitrarily larger than two."
- Sec. 11: H_k has "a full alternating hierarchy of marginals, rather than the single double-antisymmetric sector controlled at k = 2."
- Sec. 8 (what does survive): "the partial-trace form itself factorizes exactly on tensor-factorized operators"; "unrestricted 2-positivity is not stable under tensor products".

### 1.4 Factorized witnesses (Sec. 8) and finite-copy bounds (Sec. 9): statements to reuse

- Prop 8.2 and Thm 8.3 as in §1.1. The rank-two-on-≤2-copies case at α ∈ [−½, 0] uses Thm 6.1 and the Eqs. (74)–(75) argument; the one-copy case uses ‖D‖² + α|Tr D|² ≥ 0 for α ≥ −½.
- Thm 9.1 proof device: pair each subset J with its complement; the complement-pair estimates Eqs. (81)–(82): A_J + A_{J^c} ≤ 2N + T/2 and |A_J − A_{J^c}| ≤ 2N − T/2, with N = ‖C‖², T = |Tr C|², A_J = ‖Tr_J C‖²; for rank ≤2, these are the sum and difference forms of the two-party bound.
- Eq. (84): w A_J + v A_{J^c} ≤ 2wN + (v/2)T for 0 ≤ v ≤ w.

## 2. Fraser–Huber–Pozsgay–Vona, arXiv:2607.24309

Title: "On the two-copy distillability of Werner states and a new partial trace inequality". Authors: Thomas C. Fraser, Felix Huber, Balázs Pozsgay, István Vona.

### 2.1 Statements (coefficients rendered and checked)

- Thm A (rank-constrained partial-trace inequality), Eq. (4) [IMG, p.3 confirmed]: for d₁, d₂, r ≥ 1 with 1 ≤ r ≤ d₁d₂ and C ∈ M_{d₁d₂}(ℂ) of rank ≤ r,
  ‖tr₁ C‖²_F + ‖tr₂ C‖²_F ≤ r ‖C‖²_F + (1/r) |tr C|².
  No assumption of positivity, hermiticity or normality. The coefficient of ‖C‖²_F is r, and the coefficient of |tr C|² is 1/r.
- Thm 2.1 (Costa Rico; Costa Rico–Wolf norm form), Eq. (3): for α ∈ [−1, 0), ϱ(d,α) is two-copy undistillable iff every rank-≤2 C satisfies ‖tr₁C‖² + ‖tr₂C‖² ≤ (1/|α|)‖C‖² + |α| |tr C|². Dictionary: r ↔ 1/|α| and 1/r ↔ |α| (so at α = −½, r = 2 and the coefficients are 2 and ½).
- Cor B: ϱ(4,−½) is not two-copy distillable (Problem 5 of Horodecki–Rudnicki–Życzkowski).
- Cor C: for all d ≥ 2, ϱ(d,α) is two-copy undistillable iff α ≥ −½.
- Costa Rico (LMP 2025) states the criterion for n copies, but "only n = 2 is used here" (FHPV Sec. 2). FHPV do not treat k ≥ 3.

### 2.2 Proof mechanism (Sec. 6–8)

- Lemma 6.1 (Parker–Fillmore): for K ∈ M_r there is a unitary Q with all diagonal entries of Q*KQ equal to tr(K)/r.
- Lemma 6.2 (SVD) and Lemma 7.1 (balanced rank-r decomposition): for rank C ≤ r ≤ N there are x_i, y_i ∈ ℂ^N and PSD G = (g_ij) with C = Σ_{i=1}^r x_i y_i* (Eq. (41)), x_i*x_j = y_i*y_j = g_ij (Eq. (42)), and y_i*x_i = tr(C)/r for every i (Eq. (43)). Construction: X = UΣ^{1/2}, Y = VΣ^{1/2}, then rotate by a unitary Q that makes the diagonal of Q*Y*XQ constant.
- Lemma 6.3 (Lagrange identity): r Σδ_i² − (Σδ_i)² = Σ_{i<j}(δ_i − δ_j)².
- Lemma 6.4 (rank-one partial-trace inequality [Costa Rico; Costa Rico–Wolf]): ‖Φ(xy*)‖² ≤ ‖x‖²‖y‖² + |y*x|², where Φ(X) = (tr₁X, tr₂X) into a direct sum. Its defect is a sum over antisymmetric projections P_A^− ⊗ P_B^− (Eq. (33)).
- Lemma 6.6 (four-state identity, Eltschka–Siewert): for u, v, s, t: ⟨tr₁(uv*), tr₁(st*)⟩ = ⟨tr₂(tv*), tr₂(su*)⟩ (Eq. (37)), and the same with the tensor factors exchanged (Eq. (38)).
- Cor 6.7 (crossed polarization), Eq. (39): ⟨Φ(uv*), Φ(st*)⟩ = ⟨Φ(tv*), Φ(su*)⟩ (sum of (37) and (38) in the direct-sum inner product).
- Proof of Thm A (Sec. 8), with the steps:
  - Step 1: balanced decomposition (Lemma 7.1), so Φ(C) = Σ_i Φ(x_i y_i*) and δ_i := g_ii = ‖x_i‖² = ‖y_i‖², τ = tr C / r.
  - Step 2 (diagonal): ‖Φ(x_i y_i*)‖² ≤ δ_i² + |τ|² (Lemma 6.4 with y_i*x_i = τ).
  - Step 3 (cross terms): ⟨Φ(x_iy_i*), Φ(x_jy_j*)⟩ = ⟨Φ(y_jy_i*), Φ(x_jx_i*)⟩ (crossed polarization), then Cauchy–Schwarz and Lemma 6.4 with ‖y_jy_i*‖²_F = δ_iδ_j and tr(y_jy_i*) = g_ij, giving ≤ δ_iδ_j + |g_ij|².
  - Step 4: expand ‖Φ(C)‖² ≤ Σ_i δ_i² + r|τ|² + 2Σ_{i<j}(δ_iδ_j + |g_ij|²) = (Σδ_i)² + r|τ|² + 2Σ_{i<j}|g_ij|² (Eq. (65)).
  - Step 5: ‖C‖²_F = Σ_i δ_i² + 2Σ_{i<j}|g_ij|² (Eq. (69), via ‖C‖² = tr(G²)).
  - Step 6: r‖C‖² + (1/r)|tr C|² − ‖Φ(C)‖² ≥ r(Σδ_i² + 2Σ|g_ij|²) + r|τ|² − [(Σδ_i)² + r|τ|² + 2Σ|g_ij|²] = Σ_{i<j}(δ_i − δ_j)² + 2(r−1)Σ_{i<j}|g_ij|² ≥ 0 (Eq. (71)–(73), rendered [IMG, p.11]).
- Cor C, Case 2 (Sec. 9) [IMG, p.11]: with a = ‖C‖², b = |tr C|², t = −α ∈ (0, ½], one has (a/t + tb) − (2a + b/2) = (1−2t)(a/t − b/2) ≥ 0 (Eq. (76)). First factor ≥ 0 because t ≤ ½; second factor ≥ 0 by b ≤ 2a (from the rank bound). Note the explicit (1−2t) factor.
- Remark 6.8: Cor 6.7 with (u,v,s,t) = (x_i, y_i, x_j, y_j) is the form used in Step 3.

## 3. Song–Chen, arXiv:2607.23416

Title: "A partial-trace matrix inequality and Werner-state distillability". Authors: Zhiwei Song, Lin Chen.

### 3.1 Statements

- Eq. (1)–(2): ρ_{α,d} on ℂ^d⊗ℂ^d, multipartite form Thm 1 (Costa Rico, QGWG24 Thm V.1): q_α^{(n)}(C) = Σ_J α^{|J|}‖Tr_J C‖²_F; ρ_α n-copy distillable iff some rank-≤2 C has q^{(n)}_α(C) < 0.
- Eq. (6)–(7): swaps F_A, F_B on H⊗H with H = A⊗B; projections P^±_A = (I ± F_A)/2, P^±_B, P_{++} = P⁺_A P⁺_B, P_{−−} = P⁻_A P⁻_B; P_Sym2H = (I + F_AF_B)/2; Ran P_{Sym2H} = Ran P_{++} ⊕ Ran P_{−−} (Eq. (9)).
- Eq. (10)–(12): ⟨a|⊗⟨b| F_A |a'⟩⊗|b'⟩ = Tr(A*B'B*A'), F_B version Tr(A*A'B*B'), and F_AF_B version ⟨a|b'⟩⟨b|a'⟩.
- Eq. (14)–(15): C = |x₁⟩⟨e₁| + |x₂⟩⟨e₂| with orthonormal e_i spanning ran C*; S = span{e₁,e₂}; |w⟩ = |e₁⟩⊗|x₂⟩ − |e₂⟩⊗|x₁⟩.
- Prop 2 (Eq. (16)) [IMG, p.3 confirmed]:
  q^{(2)}_{−½}(C) = 2‖P_{−−}(e₁⊗x₁)‖² + ‖P_{−−}(e₁⊗x₂ + e₂⊗x₁)‖² + 2‖P_{−−}(e₂⊗x₂)‖² + ‖P_{++} w‖² − ½‖P_{Sym²S} w‖².
  The subtracted term carries the coefficient ½. Appendix A: ‖P_{Sym²S} w‖² = ‖G‖²_F − ½|Tr G|² (Eq. (A5)), with G the Gram matrix G_ij = ⟨e_i|x_j⟩.
- Lemma 3 (Eq. (18)) [IMG, p.4 confirmed]: Q rank-2 projection, z ∈ Ran P_{−−}, z = Σ Z_ij |h_i⟩|h_j⟩. Then ⟨z|(Q⊗I + I⊗Q)|z⟩ ≤ 2(σ₁(Z)² + σ₂(Z)²) ≤ ‖Z‖²_F = ‖z‖².
  Proof: Ky Fan's maximum principle (19); Schmidt-type decomposition |z⟩ = Σ_p σ_p(Z)|u_p⟩|u_p⟩ (20); sign bound (21)–(24) using |Tr(R²)| ≤ Tr(R*R) and Cauchy–Schwarz.
- Lemma 4 (Eq. (25)) [IMG, p.4 confirmed]: R ⊂ H two-dimensional, ξ ∈ R⊗H. Then ‖P_{Sym²R} ξ‖² ≤ 2‖P_{++} ξ‖².
  Proof: ‖P_{++}ξ‖² = ‖ξ₀‖² − ‖P_{−−}ξ₀‖² (27) with ξ₀ = P_{Sym²H}ξ; decompose ξ₀ = y + u with y = P_{Sym²R}ξ (26); N := P_R⊗I + I⊗P_R has N y = 2y, N u = u; Cauchy–Schwarz and Lemma 3 give ‖P_{−−}ξ₀‖² ≤ ½‖y‖² + ‖u‖² (28), hence the bound.
- Thm 5 (Eq. (29)): ‖Tr_A C‖² + ‖Tr_B C‖² ≤ 2‖C‖² + ½|Tr C|² for rank-≤2 C. Proof: the bracket in Prop 2 is nonnegative by Lemma 4 applied to |w⟩ ∈ R⊗H with R = S.
- Consequence: two-copy undistillability of ρ_α for α ≥ −½, all d.
- Cor 6 (singular-value maximization for 4×4): resolves the Ref. [42] problem. Cor 7: two-parameter extension (no mutual one-copy activation).

### 3.2 Outlook (Sec. IV) — the k ≥ 3 obstruction, verbatim

- Prop 8 [IMG, p.7 read]: rank-one C on H₁⊗…⊗H_n: q^{(n)}_{−½}(C) ≥ 2^{−n}‖C‖²_F > 0. Proof: swap trick ‖Tr_J C‖² = ⟨x⊗y|F_J|x⊗y⟩, so q = ⟨x⊗y| Π_k (I − F_k/2) |x⊗y⟩ ≥ 2^{−n}‖C‖².
- "The two-copy proof does not extend directly because the simultaneous parity decomposition becomes more complicated. For n = 3, the even-parity sectors are (+++), (+−−), (−+−), (−−+)."
- "For general n, there are 2^{n−1} even-parity sectors, producing several coupled obstruction terms rather than the single term controlled by Lemma 4. A proof for arbitrary n should therefore control these sectors collectively in a spectator-stable way." [IMG, p.7 confirmed the 2^{n−1}.]
- Authorship note from the paper's AI declaration: "The initial formulation and proof of Proposition 2 were generated with GPT-5.5 Pro. The authors subsequently checked the argument in full."

## 4. Tomar, Zenodo 23992387 (concept 23604343, v5)

Title: "Undistillability of Werner states from three, four and five copies". Author: Tejasvi Singh Tomar. Main paper (15 pp) and supplement (7 pp).

### 4.1 Statements [IMG, p.2 confirmed for Thms 1.1–1.5 and Table 1]

- Thm 1.1: for d ≥ 3 and α ∈ [−1,1], ρ(d,α) is three-copy distillable iff α < −½.
- Thm 1.2 (matrix form): for C on H₁⊗H₂⊗H₃ of rank ≤ 2, q₃(C) := Σ_{J⊆{1,2,3}} (−½)^{|J|} ‖Tr_J C‖²_F ≥ 0. The constant ½ cannot be increased when every H_i has dim ≥ 2 (sharpness via P⊗|u₂⟩⟨v₂|⊗|u₃⟩⟨v₃|, rank-2 projector P, with u_i ⊥ v_i).
- Thm 1.3: ρ(d,α) four-copy undistillable for α ∈ [−79/160, 1] and five-copy undistillable for α ∈ [−9/20, 1], all d ≥ 2.
- Thm 1.4: qutrit ρ(3,α) four-copy undistillable for α ∈ [−0.4979, 1]; five-copy for α ∈ [−0.47, 1].
- Thm 1.5: for k ≥ 6, α ∈ [−11/(5k), 1]; for k ≥ 9, α ∈ [−56/(25k), 1].
- Table 1 (every d ≥ 2 / qutrits): k=1,2,3: −½ / −½; k=4: −79/160 / −0.4979; k=5: −9/20 / −0.47; k=6: −11/30 / −11/30; k=7,8: −11/(5k) / —; k ≥ 9: −56/(25k) / —. Section 9 improves k = 6, 7 and k ≥ 47 (Prop 9.3).

### 4.2 Reduction (Sec. 2)

- Thm 2.1 (Costa Rico; QGWG24 Thm V.1): ρ(d,α) k-copy distillable iff some rank-≤2 C on (ℂ^d)^{⊗k} has q_k(−α, C) < 0.
- Lemma 2.2(a) (products): q_k(t, ⊗_m C_m) = Π_m q₁(t, C_m) with q₁(t,X) = ‖X‖² − t|Tr X|². (b) α < −½ ⇒ three-copy distillable. (c) EP3(d) ⇒ three-copy undistillable for α ∈ [−½, 1].
- Lemma 2.3(a) (dimension monotonicity): if q_k(t,·) ≥ 0 on (ℂ^D)^{⊗k} then q_k(t,·) ≥ 0 on (ℂ^d)^{⊗k} for every d ≤ D (isometry ι, q_k(t, ι^{⊗k}Cι^{*⊗k}) = q_k(t,C)).
- Lemma 2.3(b) (parameter and copy monotonicity), two parts:
  (i) "For a unit vector u, the operator C ⊗ |u⟩⟨u|^{⊗(k−j)} has rank at most two, and the argument of Lemma 2.2(a) shows that its value of q_k(t,·) is q_j(t,C)(1−t)^{k−j}. Hence q_j(t,·) ≥ 0 for j ≤ k." [This gives the (1−t)^{k−j} factor directly.]
  (ii) For t' < t: write I − t'Φ = (t'/t)(I − tΦ) + (1 − t'/t) I and expand the j-fold tensor power; each term is a positive multiple of Σ_{x,y} q_{|S|}(t, C_xy) with C_xy rank ≤ 2, hence nonnegative. Here Φ = Σ_{i,j}|ii⟩⟨jj| and q_k(t,C) = ⟨ψ_C|(I − tΦ)^{⊗k}|ψ_C⟩ with ψ_C = vec C.
- Cor 2.4: if q_k(t,C) ≥ 0 for some t ∈ [0,1) and all rank-≤2 C, then ρ(d,α) is k-copy undistillable for α ∈ [−t, 1].

### 4.3 Three copies: quartic moment relaxation (Sec. 3)

- Lifting (Sec. 3.1): by homogeneity take ‖C‖² = ½. Choose isometry A: ℚ → H (ℚ = ℂ²) with ran C ⊆ ran A; B = 2C*A; then C = AB*/2, ‖B‖² = 2. Vectors a = ½ Σ A_xr |x⟩|r⟩, b = ½ Σ B_xr |x⟩|r⟩ in V = H⊗ℚ satisfy ‖a‖ = ‖b‖ = 1, Tr_H|a⟩⟨a| = I_ℚ/2, and C_xy = Σ_r a_xr b_yr. The pair (a,b) is a "physical pair".
- Moments (Sec. 3.2): on V^{⊗4}, letter strings ℓ ∈ {a,b}⁴, Y_ℓ = |ℓ⟩⟨ℓ|. Families: Y31 = Yaaab, Y22 = Yaabb, Y13 = Ybbba; for four copies also Y40 = Yaaaa, Y04 = Ybbbb. Physical moments X_f = L · E_{g∈G} Y_f(ga, gb), L = (2d^k)⁴; G generated by local unitaries U_i⊗R, site permutations and complex conjugation.
- Source space S_f: real span of orbit sums of words w ∈ S_{4k+1} under (i) w ↦ g w h with g, h ∈ G_f (stabilizer of f), (ii) site permutations, (iii) w ↦ w⁻¹. Lemma 3.1: X_f ∈ S_f (Schur–Weyl duality plus averaging).
- Positive blocks (Lemma 3.2): for F ⊆ {1,2,3,4} and letter strings x^{(r)} with the same s(x) = #a(x|F^c) − #a(x|F), the block operator M(X) = [R_rs(X_f)]_{r,s} is PSD on physical moments. Four classes of Gram blocks:
  1. Partial transposes of whole-replica cuts T: X_f^{Γ_T} ⪰ 0 (cuts {∅,{4},{1},{1,2}} for X31, X13; {∅,{1},{3},{1,2},{1,3}} for X22).
  2. Coupled Gram block (Ano26): F = {4}, rows aaba and bbab; diagonal from X31, X13, off-diagonal from X22.
  3. Second coupled Gram block (new in this paper): F = {3,4}, rows u′ = aaab and v″ = abbb, with explicit index maps A′(X)[i;j] = X31[i₁i₂j₃j₄; j₁j₂i₃i₄], B′(X)[i;j] = X22[i₁i₂j₃j₄; i₃j₁i₄j₂], D′(X)[i;j] = X13[i₂j₃j₄i₁; j₂i₃i₄j₁].
  4. Four-copy classes (Sec. 8 only): partial-transpose blocks of X40, X04 and coupled blocks with F = {4} or {3,4}.
  Numerical remark (Sec. 3.3): the relaxation of [Ano26] with only classes 1–2 has value zero for d = 3, 4, zero to within 2×10⁻⁹ at d = 5, and −2.85×10⁻⁷ at d = 6; class 3 is violated by the optimal pseudo-moment at d = 6.
- Equalities (Sec. 3.4): Stiefel contrasts S_r(X) = Tr_{H,r}X − (I_ℚ/2)_r ⊗ Tr_{V,r}X vanish on families carrying a at replica r (r = 1 for X31, X22, X40; r = 4 for X13). Common marginals: Tr₃X31 = Tr₃X22 (replicas 1,2,4), Tr₂X22 = Tr₂X13 (replicas (1,3,4) vs (4,1,3)), plus Tr₄X31 = Tr₄X40 and Tr₄X13 = Tr₄X04 for four copies.
- Objective (Sec. 3.5, Lemma 3.3 swap identity): for a physical pair, ⟨a⊗b|F_Q F_S|a⊗b⟩ = ‖Tr_S C‖²_F, with F_S swapping the sites in S between two copies and F_Q the auxiliary swap. This is how the J-terms of q_k are realized as linear functionals of moments.
- Certificates (Def 3.4, Thm 3.5): blocks H_b(X) = K_b* M_b(X) K_b, real symmetric Z_b ⪰ 0, equality functionals E_e with coefficients λ_e, and the identity c_t(X) = Σ_b Tr(Z_b H_b(X)) + Σ_e λ_e E_e(X) on ∏_f S_f. Then q_k(t,C) ≥ 0 for all rank-≤2 C. For k = 3, t = ½ this is EP3(d).
- Slack form (Lemma 3.6): residual ρ(X) = c_t(X) − ν τ(X) − Σ Tr(Z_bH_b(X)) − Σ λ_e E_e(X), with τ(X) = L⁻¹ Tr X31 (= 1 on physical moments). If ν ≥ L K Σ_f Σ_o |R_f(o)| (R_f(o) = residual on orbit sum o), then q_k(t,C) ≥ 0. K = Π_l ‖G_l⁺‖_∞ (pseudo-inverse of the replica Gram matrices G_l with entries n_l^{κ(p⁻¹q)}). The inequality is verified in exact rational arithmetic (CRT over several primes).
- Fixed-d method (Sec. 4): a numerical interior-point solution is rounded to rationals; equality coefficients solved exactly; zeros of q₃ force Z_tH_t(X) = 0 (Sec. 4 first paragraph), so ranges are restricted to orthogonal complements of zero modes.
- All-d method (Sec. 5): entries of the reduced blocks are polynomials in s = 1/d (Lemma 5.1 loop counting: ⟨D_i|V_p^Γ|D_j⟩ = ε d^κ; Cor 5.2 interpolation of degree ≤ 4). Lemma 5.3 (Neumann correction, ‖δ‖ ≤ (‖BrR‖ + ‖B‖θ‖rR‖/(1−θ))) and Prop 5.4: for every d ≥ 9 the system A(1/d)x = c(1/d) has a rational solution with PSD multipliers. Thm 5.5: EP3(d) for all d ≥ 9; Thm 1.1 and Thm 1.2 for all d via Lemma 2.3(a) (a bound at dimension 9 gives all d ≤ 9).

### 4.4 Four copies in every dimension (Sec. 6) and five copies (Sec. 7)

- Sec. 6: t₀ = 79/160, n₀ = 1.25×10⁹. Relaxation: X31, X22, X13, cut blocks, both coupled blocks, one slack certificate. Residual ρ^{(n)}(V_w) = R₀(w) + s R₁(w) + r₂(w;s) with |r₂| ≤ s² B₂(w); condition ν ≥ L K(n)(S₀ + s S₁ + s² S₂). LK(n) = 16 (n⁴‖G_n⁻¹‖_∞)⁴‖G₂‖_∞ with ‖G₂‖_∞ = 31/180; Neumann bound LK(n) ≤ 16·(31/180)(1 − 6/n − 11/n² − 6/n³)^{−4} for n ≥ 12. Certificate obtained from the limiting relaxation at s = 0 with slack ν = 10⁻⁴; relaxation at s = 0 strictly feasible for t ≤ 79/160 and negative at t = 0.495.
- Prop 6.1: ν − LK(n₀)(S₀ + s₀S₁ + s₀²S₂) ≥ 7.94×10⁻⁵ > 0.
- Sec. 7 (five copies): same argument with t₀ = 9/20, n₀ = 1010, five site factors (exponent 4 → 5). Only X31, X22, X13 and partial-transpose blocks; the coupled blocks are not needed. The cut {1,3} of X22 enters only through 465 block types (cutting planes). Without them the relaxation is negative at t₀; with them strictly feasible at t₀ and negative at t = 0.46. Slack ν = 10⁻³.

### 4.5 Qutrit four and five copies (Sec. 8): Prop 8.1 [IMG, p.2 confirmed via Thm 1.4]

- Prop 8.1: for every rank-≤2 C, q₄(4979/10000, C) ≥ 0 on (ℂ³)^{⊗4} and q₅(47/100, C) ≥ 0 on (ℂ³)^{⊗5}.
- Four copies: complete four-replica relaxation (families X40, X31, X22, X13, X04; all Gram classes; equalities). Slack ν = 1.148×10⁻⁵ versus LK Σ|R_f(o)| = 1.86×10⁻¹², with L = (2·3⁴)⁴ and K = (131/1440)⁴(31/180). Relaxation threshold ≈ 0.49793; without X40, X04 and their Gram classes ≈ 0.49701.
- Five copies: only the coupled Gram class plus equalities. Slack ν = 2.006×10⁻³ versus LK Σ = 3.51×10⁻⁹, with L = (2·3⁵)⁴ and K = (131/1440)⁵(31/180).

### 4.6 k ≥ 6: the mechanism (Sec. 9), with statements

- Averaged profile: for rank-≤2 C put a_j(C) = C(k−1, j)⁻¹ Σ_{|J|=j} ‖Tr_J C‖² / ‖C‖². Then a_0 = 1, q_k(t,C) = ‖C‖² Σ_j C(k,j)(−t)^j a_j(C) ("profile" (a_0,...,a_k)).
- Lemma 9.1 (a) (blocking): if f(X) = Σ_J c_J ‖Tr_J X‖² ≥ 0 on all rank-≤2 operators on all product spaces, then for disjoint nonempty groups g_1..g_m ⊆ [k] and g_J = ∪_{i∈J} g_i: Σ_J c_J ‖Tr_{g_J} C‖² ≥ 0. Proof: factor out the complement of the groups into an index W, write C = Σ C_ww' ⊗ |w⟩⟨w'|; each C_ww' has rank ≤ 2 and no factor in W is traced.
- Lemma 9.1 (b) (rank-preserving random contraction): with R disjoint from the groups, Σ_J c_J (‖Tr_{g_J} C‖² + ‖Tr_{g_J ∪ R} C‖²) ≥ 0. Proof: for unit ξ ∈ ℂ^D (D = dim of R), set C_ξ = (⟨ξ|⊗I) C (|ξ⟩⊗I). It has rank ≤ 2 (contraction with a vector on both sides preserves the rank bound, unlike partial trace). Averaging with E[ξ_x ξ̄_y ξ_{x'} ξ̄_{y'}] = (δ_xy δ_{x'y'} + δ_{xx'}δ_{yy'})/(D(D+1)) gives the identity
  D(D+1) E ‖Tr_S C_ξ‖² = ‖Tr_{S∪R} C‖² + ‖Tr_S C‖²   [IMG, p.12 confirmed].
  Hence (b) can be applied repeatedly with disjoint R_1..R_p.
- Profile LP: placing groups g_i (sizes r_i) and sets R_l (sizes s_l) uniformly at random among disjoint subsets gives Σ_j row_j a_j(C) ≥ 0, where row(S) = (Σ_J c_J S^{Σ_{i∈J} r_i}) Π_l (1 + S^{s_l}) and row_j is the coefficient of S^j. The size of a row is Σ r_i + Σ s_l ≤ k.
- Inputs (I1)–(I6) (Sec. 9): (I1) |Tr X|² ≤ 2‖X‖²; (I2) the two-copy inequality ‖Tr₁X‖² + ‖Tr₂X‖² ≤ 2‖X‖² + ½|Tr X|² (= q₂(½,X) ≥ 0); (I3) Costa Rico difference ‖Tr₁X‖² − ‖Tr₂X‖² ≤ 2‖X‖² − ½|Tr X|²; (I4) q₃(½,X) ≥ 0 (Thm 1.2); (I5) q₄(79/160,X) ≥ 0 (Sec. 6); (I6) q₅(9/20,X) ≥ 0 (Sec. 7). Base polynomials on group sizes r₁, r₂: 2 − S^{r₁}; 2 − S^{r₁} − S^{r₂} + ½S^{r₁+r₂}; 2 − S^{r₁} + S^{r₂} − ½S^{r₁+r₂}; Π_i(1 − tS^{r_i}) with t = ½, 79/160, 9/20. By (I1) and Lemma 9.1(a), 0 ≤ a_j ≤ 2.
- Certificate form: for fixed k and X > 0, b_j = C(k,j)(−X/k)^j; rows row^{(i)} and rationals y_i ≥ 0; slack r = b − Σ y_i row^{(i)}; Σ_j b_j a_j ≥ r₀ + 2Σ_{j≥1} min(0, r_j), using 0 ≤ a_j ≤ 2 and a_0 = 1. If the slack is nonnegative, q_k(X/k, C) ≥ 0.
- Thm 9.2: q_k(11/(5k), C) ≥ 0 for k ≥ 6, and q_k(56/(25k), C) ≥ 0 for k ≥ 9 (bracketed numbers). Proof: exact certificates for 6 ≤ k ≤ 11 [9 ≤ k ≤ 13]; for 12 ≤ k ≤ 1010 [14 ≤ k ≤ 5450], rows of size ≤ J = 12 [14] (valid for every k ≥ J by Lemma 9.1(a)), with a limit certificate for the truncated objective Σ_{j≤J} (−X)^j/j! = lim_k b_j; for k > K, the error |C(k,j)(X/k)^j − X^j/j!| is bounded by (X^j/j!)·j(j−1)/(2k) (the paper's bound, with a favourable sign for odd j), giving an error term E₂/k with E₂ = Σ_{2≤j≤J, j even} X^j/(j−2)!. Smallest slack 1.80×10⁻⁵ [8.8×10⁻⁷].
- For k = 6, 7 the LP gives thresholds 0.368683… and 0.318076… (roots of explicit polynomials, exact certificates).
- Remark: the constant 11/5 is about 4.6 times log φ ≈ 0.481. The paper states that as k grows the constants of Thm 9.2 can be pushed up to 9/4, "a limit set by the five-copy input, but not beyond" (the extracted text of this line is garbled; check the rendered page before quoting).
- Prop 9.3 (a) [IMG-level text]: for every ε ∈ (0, 1/200] there is K_ε such that q_k(t,C) ≥ 0 for every k ≥ K_ε, every t ∈ [0, 9(1−ε)/(4k)], every d and every rank-≤2 C. For 10⁻⁴ ≤ ε ≤ 1/200 one can take K_ε = 47. Proof sketch in the paper: formal power series in S with x = 5τρ, τ = 9/20, ρ = 1−ε; the function E_k(S) is written as a mixture of products Π_r (1+S^r)^{i_r} with nonnegative weights (Poisson/Chernoff), with a Chernoff bound on the remainder.
- Prop 9.3 (b) (obstruction): no certificate built from the rows of Lemma 9.1 and the inputs (I1)–(I6) proves q_k(t,·) ≥ 0 for any t > 9/(4k): the profile a = (1, 4/9, 0, ..., 0) satisfies every row (paper's statement), but Σ_j b_j a_j = 1 − (4/9)kt < 0 for t > 9/(4k).

### 4.7 Discussion and remarks (Sec. 10)

- Lifting context: Wang's dimension lifting (Wan26) transfers k-copy undistillability at dimension m to all d ≥ m at parameter Λ_{m,d}(½) → (m−2)/(2m−1) as d → ∞. Lifting the qutrit result of Thm 1.4 gives 4937/25021 ≈ 0.197 as d → ∞; Thm 1.3 reaches 79/160 in every dimension.
- "From four copies on the copy thresholds remain open. For k copies the open range runs from −½ to the bound of Table 1."
- Remark 10.1 (endpoint, four copies) [text-checked]: at t = ½ and d = 3 the four-copy relaxation, computed in floating point, has values −2.61×10⁻³ (three families of Sec. 3), −1.87×10⁻³ (with the second coupled Gram block), −1.31×10⁻³ (complete four-replica relaxation). So it cannot certify q₄(½,·) ≥ 0. The optimal pseudo-moment's two-replica profile is within 1.03×10⁻³ of the profile of a physical zero P⊗|u⟩⟨v|, and local minimization of q₄(½,·) from there finds no negative value; the paper concludes the negative values most likely come from a gap of the relaxation. A six-replica relaxation (about 10⁹ orbit coordinates at d = 3) is out of reach.

## 5. New preprint in the window: arXiv:2611.34921 (Islam Faisal, v1, 25 Nov 2026)

Title: "Bound Entanglement with Negative Partial Transpose Exists". Single author (Boston University). The paper's own AI disclosure states AI assistance in finding the state and writing the paper, and "Another version of this paper will be posted soon, with further edits and verification code." Not verified here: no calculations were performed. Treat as an unrefereed claim.

Claim (Thm 1): the Werner state ρ = (23 I − 3 SWAP)/1448 on ℂ⁸⊗ℂ⁸ is NPT and bound entangled: no LOCC protocol distills from any number of copies; separable operations applied to ρ^{⊗n} give two-qubit output with Bell fidelity at most (1+√2)/4 ≈ 0.604. In the Werner notation (I + αF)/(d²+αd): d = 8, α = −3/23 ≈ −0.130, which is below −1/8 (NPT) and above −½ (not one-copy distillable). Normalization 23·64 − 3·8 = 1448 is consistent. This α is in the k = 4, 5 intervals of Tomar Thm 1.3 (−79/160, −9/20) and is not in conflict with them; the claim is for all k and would be a resolution of the open question.

Mechanism (relevant to iteration in k):
- Lemma 2: ρ^{⊗n} = C^n(|u_n⟩⟨u_n|)/(37·1448)^n with C = L ⊗ M, L(X) = 5Tr(X)I − 3X^T, M(X) = 18Tr(X)I + 37X, |u⟩ = Σ_i |i,i⟩.
- Lemma 3: an explicit Hermitian Q on (ℂ⁸)^{⊗4} (Choi matrix of a map S on 64×64 matrices) with conditions (2a) J + Q ⪰ 0, (2b) J − Q ⪰ 0, (2c) Q^{Γ_in} ⪰ 0, (2d) (J − Q)(|u⟩⊗I) = 0. "Only the proof of Lemma 3 relies on a computation; it is in Appendix A."
- Lemma 4 (from one copy to all copies): for every n ≥ 1 and |v⟩ + |w⟩ = |u_n⟩, the block matrix Ω_{v,w} = [[C^n(|w⟩⟨w|), C^n(|v⟩⟨w|)], [C^n(|w⟩⟨v|), C^n(|v⟩⟨v|)]] is PSD (Eq. (3)). Proof device: J^{⊗n} − Q^{⊗n} = 2 Σ_{c: m(c) odd} J_{c_1}⊗…⊗J_{c_n}, using J = J₊ + J₋ and Q = J₊ − J₋ with J_± = (J ± Q)/2 ⪰ 0; the terms with even m(c) cancel. This gives S^n ∘ T completely positive and C^n − S^n completely positive. Then the agreement S^n = C^n on |z⟩⟨u_n| and |u_n⟩⟨z| (from (2d) at n = 1 and tensor products) plus the block-positivity bookkeeping gives Ω_{v,w} ⪰ 0.
- The paper notes that C^n is not completely copositive (the Choi matrix of C^n ∘ T has eigenvalues involving −19 times positive factors), so Lemma 4 is a genuinely new ingredient: it uses the sign-split identity, not complete copositivity.
- Lemma 5 (coherence bound): for states of the form C^n(|u_n⟩⟨u_n|), K ≤ (p₀₀p₀₁p₁₀p₁₁)^{1/4} for the coherence K of a two-qubit output; adapted from [24] with Lemma 4 in place of complete copositivity.
- Lemma 6: fidelity bound and the separable-operation contradiction.

## 6. Mechanisms that might iterate in k (summary and obstacles)

Each item: source, what it does, why it might iterate, and the obstacle stated in the source.

M1. Tomar Lemma 9.1(b): rank-preserving random-vector contraction, D(D+1)E‖Tr_S C_ξ‖² = ‖Tr_{S∪R}C‖² + ‖Tr_S C‖².
- Iterates because: contraction with a random product vector keeps rank ≤ 2, so a (k−1)-copy form applied to C_ξ produces a k-copy-type averaged identity. It is the only rank-preserving copy-adding device stated in the surveyed papers, and it targets the "partial trace raises rank" obstruction of BGH §3.3.
- Obstacle in source: used only inside the profile LP; the LP with inputs (I1)–(I6) cannot certify beyond t = 9/(4k) (Prop 9.3(b)). The weights from repeated application are not the symmetric (−t)^{|J|} weights, so one does not get M_k directly.

M2. Tomar Lemma 2.2(a) with the rank-one tensor factor, and Lemma 2.3(b)(i): q_k(t, C⊗|u⟩⟨u|^{⊗(k−j)}) = (1−t)^{k−j} q_j(t,C). Also Lemma 2.3(b)(ii) (t-monotonicity via I − t'Φ = (t'/t)(I − tΦ) + (1 − t'/t)I).
- Iterates because: it gives the explicit (1−t)^{k−j} factor appearing in M_k, and it lets the lower-copy inequality be used for every j ≤ k at the same t. Note that the reverse direction (lift j-copy to k-copy with full (1−2t)(1−t)^{k−1}) is not stated in the source.
- Obstacle in source: none stated for this lemma; the paper notes that the parity structure becomes "more complicated" for n ≥ 3 (Song–Chen).

M3. BGH Prop 8.2 / Thm 8.3 / Cor 8.4: exact multiplicative factorization of q_k over block decompositions; rank-two factors on ≤ 2 copies are controlled; hence any minimal counterexample at α = −½ must be copy-irreducible.
- Iterates because: an inductive argument could be run on the minimal-counterexample class, and the factorization identity is exact.
- Obstacle in source: "No canonical finest tensor factorization is asserted"; a counterexample may be copy-irreducible; the theorem excludes only padded witnesses.

M4. FHPV Theorem A: balanced rank-r decomposition (Lemma 7.1: C = Σ_{i≤r} x_i y_i* with Gram matrices x_i*x_j = y_i*y_j = g_ij and constant y_i*x_i = tr C/r, via Parker–Fillmore), crossed polarization (Cor 6.7: ⟨Φ(uv*),Φ(st*)⟩ = ⟨Φ(tv*),Φ(su*)⟩), and the Lagrange identity. Statement: ‖tr₁C‖² + ‖tr₂C‖² ≤ r‖C‖² + (1/r)|tr C|².
- Iterates because: it is for arbitrary d₁, d₂ (so applies to any bipartition J | J^c of (ℂ^d)^{⊗k}), with the rank-r coefficient r on ‖C‖². Sum-of-squares structure (Step 6) is explicit; the Step-3 crossed-polarization identity is the cross-term control that a multi-party version would need. Also the (1−2t) factor in Eq. (76) matches the (1−2t) in M_k.
- Obstacle in source: FHPV use only n = 2 copies (Costa Rico's n-copy criterion is not used).

M5. Song–Chen Lemma 4 (projection bound ‖P_{Sym²R}ξ‖² ≤ 2‖P_{++}ξ‖² for ξ ∈ R⊗H, dim R = 2) and Prop 2 (Eq. (16)), with the appended term −½‖P_{Sym²S}w‖² controlled by the 2-dimensional S = span{e₁,e₂}.
- Iterates because: the k-copy analogue would be a projection bound for a 2-dimensional subspace on a k-copy symmetric sector, with the sector decomposition controlled "collectively".
- Obstacle in source (Sec. IV, verbatim): for n = 3 there are four even-parity sectors (+++), (+−−), (−+−), (−−+); for general n there are 2^{n−1} even-parity sectors, "producing several coupled obstruction terms rather than the single term controlled by Lemma 4". Prop 8 gives the rank-one case q^{(n)}_{−½}(C) ≥ 2^{−n}‖C‖² for all n.

M6. arXiv:2611.34921 Lemma 4 (unverified): sign-splitting identity J^{⊗n} − Q^{⊗n} = 2 Σ_{m(c) odd} ⊗J_{c_i}, which gives one-copy certificate (J ± Q ⪰ 0, Q^{Γ_in} ⪰ 0, (J−Q)(|u⟩⊗I) = 0) ⇒ all-n positivity on pairs with v + w = u_n.
- Iterates because: an explicit one-copy certificate is lifted to all tensor powers by an algebraic identity, not a rank-based induction. It is the same parity structure as Song–Chen's 2^{n−1} sectors, but used with the opposite sign pattern.
- Obstacle: the paper's own Lemma 3 is a computer-verified 64×64 matrix; the argument is single-author, unrefereed, and not verified here. The author notes verification code is still to be posted.

Other notes:
- The BGH chain (Lemma 4.1 → Thm 4.2 → Prop 5.1 → Thm 6.1) is the dual/positive-operator route. Its k-generalization is H_k(ψ) ⪰ 0 with the full alternating marginal hierarchy (BGH Sec. 11). The k = 3 case H_3 ⪰ 0 is named as the open next target (BGH Cor 8.4 discussion; Sec. 11).
- Tomar's k ≥ 6 bounds are not an induction on k: they come from an LP over averaged profiles with fixed input rows (I1)–(I6), capped at t = 9/(4k) (Prop 9.3(b)). So the k-iteration obstacle is structural in that route.
- Tomar Prop 8.1 and Thm 1.3–1.4 are all fixed-k certificates; for k ≥ 6 nothing is proven at t = ½.

## 7. Verification gaps and open flags

- BGH eq. (23) (general H_k) and eq. (54) (Prop 5.1) are text-checked; their coefficients agree with the rendered H_2, H_3 display (p.2) and with Eq. (28). Not rendered at full size.
- Tomar Prop 9.3 proof and Thm 9.2 certificate numbers are taken as stated (†-marked computer checks not re-run).
- Tomar Lemma 2.3(b) and Lemma 9.1(b) identities: Lemma 9.1(b) rendered [IMG p.12]; Lemma 2.3(b) text-checked.
- 2611.34921: not verified; only the structure and the claimed lemmas are recorded.
- The Zenodo record used is 23992387 as instructed; the concept listing returned other versions (23604344, 23682914, 23718035, 23642736); the 23992387 record is the latest of those in the listing.
