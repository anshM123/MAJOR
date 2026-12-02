# Agent OVL: proof of the overlap-site step for small overlap

This file proves **Theorem OVL**. It is the overlap-site lifting for anchors that are a product at the peeled site, valid whenever the overlap satisfies γ² ≤ 1 − t, i.e. γ ≤ 1/√3 at t = 2/3.

- It reduces to Theorem B (LIFT) at γ = 0.
- It needs only AH_{n−1} + H_{n−1} when the site is a qubit, or more generally when u₁, v₁ are supported on span{a, b} at c.
- It needs AMAH_{n−1} (families of 2 members) in general.

Every displayed inequality was checked numerically, step by step. The scripts are `ovlproof.py`, `t_verify.py`, `t_vadv.py`, `t_family.py`, `t_killers.py` and `t_check.py`; the numbers are in RESULTS.md §2.

Notation follows agentLIFT/PROOF.md §0:
- t ∈ (0, 1], with t = 2/3 in the application;
- z^A_S(a₀, a₁, b₀, b₁) = t^{|S|}⟨a₀⊗b₁|L_S|a₁⊗b₀⟩;
- e_A(x, y) = ⟨xy|Ẽ_A|xy⟩;
- ‖w‖²_H = ⟨w|H_A|w⟩ = ‖w‖² + ‖w‖²_Ẽ, where ‖w‖²_Ẽ := ⟨w|Ẽ_A|w⟩;
- e_A(R, S) := Tr[Ẽ_A(R⊗S)] is the bilinear extension to PSD R, S.

## 0. Set-up and normal form

The peeled site is c, and A = [n] ∖ {c} (n − 1 sites, local dimension d = 3, though everything below holds for any d ≥ 2).

**Anchors.** u₀ = a⊗α and v₀ = b⊗β, with ‖a‖ = ‖b‖ = ‖α‖ = ‖β‖ = 1. This is allowed by (F1) homogeneity. Rephasing b, also by (F1), makes the overlap real: γ := ⟨a, b⟩ ∈ [0, 1). Set s := √(1 − γ²).

**Basis at c.** Choose an orthonormal basis of C^d adapted to the anchors:
- e is the unit vector in span{a, b} with b = γa + s e;
- R := span{a, b}^⊥, with orthonormal basis {r_m};
- q := s a − γ e, which is a unit vector orthogonal to b.

The following identities hold:

e = s b − γ q,  a = γ b + s q,  ⟨q, e⟩ = −γ.

Then {a, e, r_m} and {b, q, r_m} are two orthonormal bases of C^d.

**Slices.** For x ∈ C^d⊗H_A and a unit vector f ∈ C^d, write x_f := (⟨f|⊗I)x ∈ H_A. For the pair-1 vectors u₁, v₁ this gives the slices u_a, u_e, u_q, u_{r_m} and v_b, v_q, v_e, v_{r_m}. They are related by

u_q = s u_a − γ u_e,  v_e = s v_b − γ v_q.

The r-letters are collected into R_r := Σ_m u_{r_m}u_{r_m}* and S_r := Σ_m v_{r_m}v_{r_m}*.

**Scalars.** Further write:
- ε := e_A(α, β);
- Δ := ‖α∧u_a‖ and Δ' := ‖β∧v_b‖;
- P := ‖u_q‖‖v_e‖ and Q := ‖u_e‖‖v_q‖.

## 1. Exact identities (PROVED; checked to 10⁻¹⁵ by t_check.py)

**Lemma 1 (sector formula).** For every S' ⊆ A:

z_{S'} = z^A_{S'}(α, u_a, β, v_b),
z_{S'∪{c}} = t·[ z^A_{S'}(α, u_q, β, v_e) − γ Σ_m z^A_{S'}(α, u_{r_m}, β, v_{r_m}) ].

*Proof.*
1. By the reduction-map form (LIFT §4), z_S = (−t)^{|S|}⟨v₁|R_S(|v₀⟩⟨u₀|)|u₁⟩. Here R_{S'∪c} = R_c⊗R_{S'} and |v₀⟩⟨u₀| = |b⟩⟨a|⊗|β⟩⟨α|.
2. At c, R_c(|b⟩⟨a|) = γI − |b⟩⟨a|.
3. We claim |b⟩⟨a| − γI = |e⟩⟨q| − γP_R. Check it on the basis {a, e, r_m}:
   - on a: both sides give s e;
   - on e: both sides give −γ e;
   - on each r_m: both sides give −γ r_m.
4. Finally use ⟨v₁|(|f⟩⟨g|⊗M)|u₁⟩ = ⟨v_f|M|u_g⟩ and (−t)^{|S'|}⟨y|R_{S'}(βα*)|x⟩ = z^A_{S'}(α, x, β, y). ∎

The 2×2 block of the c-operator is the rank-one map |e⟩⟨q|. This is why the c-sectors see the pair (u_q, v_e), the "cross-orthogonal" slices: u is contracted with b^⊥ and v with a^⊥.

**Lemma 2 (right-hand side).**

- D_U² = Δ² + ‖u_e‖² + Tr R_r.
- D_V² = Δ'² + ‖v_q‖² + Tr S_r.
- e₀ = (1 + ts²)ε + ts².
- For any orthonormal bases 𝔅_u, 𝔅_v, 𝔅 of C^d,
  e₁ = Σ_{f∈𝔅_u, g∈𝔅_v} e_A(u_f, v_g) + t Σ_{f<f'∈𝔅} ‖u_f⊗v_{f'} − u_{f'}⊗v_f‖²_H.

*Proof.*
- **D_U, D_V.** These follow from ⟨u₀, u₁⟩ = ⟨α, u_a⟩, and likewise for v.
- **e₀.** By (F2), e₀ = ⟨ab|ab⟩ε + t⟨αβ|H_A|αβ⟩⟨ab|(I−F)|ab⟩ = ε + t(1+ε)(1−γ²).
- **e₁.** By (F2), the first sum is ⟨Ẽ_A⊗I_c⟩ = e_A(Tr_c u₁u₁*, Tr_c v₁v₁*), which does not depend on the bases. The second sum is t⟨H_A⊗(I−F_c)⟩, which is invariant under U⊗U at c. ∎

**Lemma 3 (A-level Plücker identity).** Put W := u_a⊗v_e − u_e⊗v_a ∈ H_A⊗H_A. Then

Z := u_q⊗v_e − u_e⊗v_q = s·W.

*Proof.* For real f, g, the map (f, g) ↦ u_f⊗v_g − u_g⊗v_f is bilinear and antisymmetric. Since q∧e = (s a − γ e)∧e = s a∧e, the identity follows. ∎

This is the A-level form of the Plücker step in the proof of AMAH₁ (LIFT Theorem 1). It holds for tensors only. It does **not** hold for the sesquilinear quantities z^A_{S'}(α, ·, β, ·) with S' ≠ ∅. So below it is applied only to the right-hand sides of the hypotheses, which are functions of the tensors x⊗y, and to the energies.

## 2. The energy lemma (PROVED, uses H_{n−1}; sharp threshold γ² = 1 − t)

**Lemma 4 (hybrid energy lemma, HEL).** Assume H_{n−1} for all frames on A, and γ² ≤ 1 − t. Then

e₁ ≥ E_{0r} + (t/s²)·[ e_A(u_q, v_e) + (P − Q)² ],   (HEL)

where E_{0r} := e_A(u_a u_a* + tγR_r, v_b v_b* + tγS_r).

*Proof.*

1. **Split e₁.** Use Lemma 2 with 𝔅_u = {a, e, r_m}, 𝔅_v = {b, q, r_m} and 𝔅 = {a, e, r_m}. Drop the nonnegative terms e_A(u_e, S_r), e_A(R_r, v_q), and the c-swap terms involving the r_m. This gives

   e₁ ≥ e_A(u_a, v_b) + A² + B² + C² + [e_A(u_a, S_r) + e_A(R_r, v_b) + e_A(R_r, S_r)] + t‖W‖²_H,

   with A² := e_A(u_a, v_q), B² := e_A(u_e, v_b) and C² := e_A(u_e, v_q). By Lemma 3, t‖W‖²_H = (t/s²)‖Z‖²_H.

2. **Plain part of ‖Z‖².** We have ‖Z‖² = P² + Q² − 2Re⟨u_q, u_e⟩⟨v_e, v_q⟩. The 2-dimensional Cauchy–Schwarz inequality gives

   |⟨u_q, u_e⟩||⟨v_q, v_e⟩| + W_D ≤ ‖u_q‖‖u_e‖‖v_q‖‖v_e‖ = PQ,

   with W_D := ‖u_q∧u_e‖‖v_q∧v_e‖. Hence ‖Z‖² ≥ (P − Q)² + 2W_D.

3. **Ẽ-part of ‖Z‖².** We have ‖Z‖²_Ẽ = e_A(u_q, v_e) + C² − 2Re⟨u_q v_e|Ẽ_A|u_e v_q⟩. The last term is the total cross term of the frame (u₀, u₁, v₀, v₁) = (u_q, u_e, v_q, v_e) on A. So H_{n−1} gives

   |⟨u_q v_e|Ẽ_A|u_e v_q⟩| ≤ t W_D + √(e_A(u_q, v_q) e_A(u_e, v_e)).

4. **Triangle inequality in the seminorm ‖·‖_Ẽ.** We have u_q⊗v_q = s u_a⊗v_q − γ u_e⊗v_q and u_e⊗v_e = s u_e⊗v_b − γ u_e⊗v_q. Therefore

   √e_A(u_q, v_q) ≤ sA + γC,  √e_A(u_e, v_e) ≤ sB + γC.

5. **Collect terms.**

   e₁ − RHS(HEL) ≥ [E_r-bracket] + 2t(1−t)W_D/s² + 𝒬(A, B, C).

   - The E_r-bracket is e_A(u_a, S_r) + e_A(R_r, v_b) + e_A(R_r, S_r) − tγ[e_A(u_a, S_r) + e_A(R_r, v_b)] − t²γ²e_A(R_r, S_r). It is ≥ 0 because tγ ≤ 1.
   - The middle term is ≥ 0 because t ≤ 1.
   - The last term is 𝒬(A, B, C) := A² + B² + (1 + t/s²)C² − (2t/s²)(sA + γC)(sB + γC).

6. **𝒬 is PSD.** Its matrix is [[1, −t, −tγ/s], [−t, 1, −tγ/s], [−tγ/s, −tγ/s, 1 + t(1−2γ²)/s²]].
   - The antisymmetric vector (1, −1, 0) is an eigenvector with eigenvalue 1 + t.
   - On span{(1,1,0)/√2, (0,0,1)} the matrix is [[1−t, −√2tγ/s], [−√2tγ/s, 1 + t(1−2γ²)/s²]]. Its determinant is ≥ 0 iff (1−t)(s² + t − 2tγ²) ≥ 2t²γ², i.e. iff (1−t)(1+t) ≥ γ²(1+t), i.e. iff γ² ≤ 1 − t. ∎

**Remarks.**

- **γ = 0.** Here u_q = u_a, v_e = v_b and the r-weight vanishes. (HEL) becomes e₁ ≥ (1+t)e_A(u_a, v_b) + t(P − Q)², which is (E*) of LIFT Lemma 4 for a one-slice anchor. The proof is different: it uses the crossed frame (u_q, u_e; v_q, v_e) instead of (u_i, u₂; v_i, v₂), and it needs only t ≤ 1, not t ≤ 1/√2.
- **Threshold.** HEL fails for γ² > 1 − t: at n = 2 the relative deficit is −6.5·10⁻³ at γ = 0.6 and −7.7·10⁻² at γ = 0.7 (t_hel.py). So the threshold of Lemma 4 is sharp.
- **Weaker requirement.** The proof chain below only needs the weaker "sharp" form

  e₁ ≥ (√E_{0r} + t√e_A(u_q, v_e))²/(1+ts²) + (t/s²)(P − Q)₊².   (HEL*)

  HEL* is NUMERICAL up to γ ≈ 0.95 (t_hels.py). But any proof of HEL* for γ ≳ 0.6 must use more than the Ẽ-Gram geometry plus all crossed-frame H_{n−1} constraints in the c-letter plane: that relaxation fails at γ ≈ 0.6 (t_geo.py, t_geo2.py).

## 3. Theorem OVL (PROVED)

**Theorem OVL.** Let 0 < t ≤ 1 and 0 ≤ γ = |⟨a, b⟩| with γ² ≤ 1 − t (at t = 2/3: γ ≤ 1/√3 ≈ 0.577). Let u₀ = a⊗α and v₀ = b⊗β. Assume:

- AMAH_{n−1} for the pair (α, β), used only for families of the form {(x_k, y_k)} ∪ {(√(tγ) x'_k, √(tγ) y'_k)};
- H_{n−1} for all frames on A.

Then AMAH_n, and in particular AH_n, holds for (u₀, v₀) and all pair-1 families.

If u₁, v₁ are supported on span{a, b}⊗H_A (always the case when d = 2 at c), AH_{n−1}(α, β) suffices in place of AMAH_{n−1} for AH_n.

*Proof for a single member, i.e. AH_n.*

1. **(T1) Triangle inequality at c, along the SVD of the c-operator.** By Lemma 1,

   LHS ≤ Σ_{S'≠∅}|z^A_{S'}(α, u_a, β, v_b)| + t Σ_{all S'}|z^A_{S'}(α, u_q, β, v_e)| + tγ Σ_{all S'}|Σ_m z^A_{S'}(α, u_{r_m}, β, v_{r_m})|.

2. **(Hyp-1) AMAH_{n−1} for the "member 0 + r" family.** The family is {(u_a, v_b)} ∪ {(√(tγ) u_{r_m}, √(tγ) v_{r_m})}_m. This bounds

   Σ'|z(α, u_a, β, v_b)| + tγΣ'|Σ_m z(α, u_{r_m}, β, v_{r_m})| ≤ t√(𝒟_l𝒟_r) + √(ε E_{0r}),

   where 𝒟_l = Δ² + tγΣ‖α∧u_{r_m}‖² and 𝒟_r = Δ'² + tγΣ‖β∧v_{r_m}‖². Here the coherent sum over m is bounded by the sum of absolute values. In the 2-letter case there are no r-letters, and this step is AH_{n−1}.

3. **(Hyp-2) AH_{n−1} for the c-member (α, u_q, β, v_e), including the empty sector.**

   Σ_{all S'}|z(α, u_q, β, v_e)| ≤ t‖α∧u_q‖‖β∧v_e‖ + |⟨α, u_q⟩||⟨β, v_e⟩| + √(ε e_A(u_q, v_e)) ≤ P + √(ε e_A(u_q, v_e)).

   The second inequality is the 2-dimensional Cauchy–Schwarz inequality together with t ≤ 1.

4. **(r, empty sector).** The remaining empty-sector r-terms are at most tγ Σ_m|⟨α, u_{r_m}⟩||⟨β, v_{r_m}⟩|.

5. **(D-part).** Write d_m = ‖α∧u_{r_m}‖ and a_m = |⟨α, u_{r_m}⟩|, so that d_m² + a_m² = ‖u_{r_m}‖². Then, by Cauchy–Schwarz and tγ ≤ 1, γ ≤ 1,

   √(𝒟_l𝒟_r) + γΣ_m a_m b_m ≤ √(Δ² + Tr R_r)·√(Δ'² + Tr S_r).

   Together with Lemma 2 and Cauchy–Schwarz once more, this gives

   t√(𝒟_l𝒟_r) + tγΣ a_m b_m + tP ≤ t D_U D_V + t(P − Q).

6. **(Energy).** Split the ε-coefficient as 1 + ts²:

   √(ε E_{0r}) + t√(ε e_A(u_q, v_e)) ≤ √((1+ts²)ε)·√(E_{0r} + t e_A(u_q, v_e)/s²).

   Also t(P − Q) ≤ √(ts²)·√((t/s²)(P − Q)²).

   By the two-term Cauchy–Schwarz inequality and e₀ = (1+ts²)ε + ts², the total is

   ≤ √( e₀·[E_{0r} + (t/s²)(e_A(u_q, v_e) + (P − Q)²)] ) ≤ √(e₀e₁),

   where the last step is Lemma 4.

Adding steps 1–6 gives LHS ≤ t D_U D_V + √(e₀e₁). ∎

*Family version, i.e. AMAH_n.* Index the pair-1 family by k. The changes are:

- **(Hyp-1)** Apply AMAH_{n−1} once to the union over k of the families in step 2.
- **(Hyp-2)** Apply AMAH_{n−1} to {(u_q^k, v_e^k)}_k and add the empty sectors. Then

  t√(Σ‖α∧u_q^k‖²·Σ‖β∧v_e^k‖²) + Σ_k|⟨α, u_q^k⟩||⟨β, v_e^k⟩| ≤ 𝒫 := √(Σ‖u_q^k‖²)·√(Σ‖v_e^k‖²).

- **(D-part)** The same Cauchy–Schwarz steps go through with ℓ²-norms over k, giving t D_U D_V + t(𝒫 − 𝒬), where 𝒬 := √(Σ‖u_e^k‖²)·√(Σ‖v_q^k‖²).
- **(Energy)** Apply Lemma 4 to every pair (u₁^k, v₁^l) and sum over (k, l). The energies are bilinear, so they add up to ℰ_{0r} and ℰ_θ. Also

  Σ_{kl}(P_{kl} − Q_{kl})² = ‖p p'ᵀ − q q'ᵀ‖_F² ≥ (𝒫 − 𝒬)²,

  where P_{kl} = ‖u_q^k‖‖v_e^l‖ = (p p'ᵀ)_{kl} and Q_{kl} = (q q'ᵀ)_{kl}. ∎

(Checked: t_family.py, K = 2, n = 2. The family chain has minimum relative slack ≥ 0 at γ = 0.1, 0.3, 0.5 and 1/√3; the family energy lemma also has minimum relative slack ≥ 0.)

## 4. Corollaries (PROVED)

**Corollary 1 (n = 2, unconditional).** AH₂, and indeed AMAH₂, holds for product anchors u₀ = a⊗a' and v₀ = b⊗b' whenever one of the two sites has overlap |⟨·,·⟩| ∈ [0, 1/√3] ∪ {1}. The pair-1 vectors are arbitrary.

*Proof.* Peel that site. The hypotheses AMAH₁ (LIFT Theorem 1, any d) and H₁ hold; γ = 0 is Theorem B and γ = 1 is Theorem A. ∎

**Corollary 2 (extended unconditional class, all n).** Let 𝒦' be generated from all single-site pairs by three rules:

1. appending common-product sites (LIFT Theorem A);
2. the orthogonal-site rule (LIFT Theorem B, family version), used while the pair has at most 3 sites;
3. the overlap-site rule (Theorem OVL, family version) with γ ≤ 1/√3, used while the pair has at most 3 sites.

Then AMAH_n, and hence AH_n and H_n, holds for every n, for anchors (𝒦'-pair)⊗(common product) and arbitrary pair-1 vectors.

*Proof.* Rules 2 and 3 use H_{m−1} with m ≤ 3, which is H₁ or H₂; both are proved (H₂ via SV₂). Rule 1 needs only AMAH of the block. ∎

**Example.** Take product anchors p = ⊗p_j and q = ⊗q_j on a 3-site block, times any common product on the remaining sites. Then AH_n holds if at least two of the three overlaps |⟨p_j, q_j⟩| lie in [0, 1/√3] ∪ {1}; the third overlap is arbitrary. Before this result, a 3-site product block was covered only when every block site was orthogonal (p_j ⊥ q_j), or by the one-mismatch theorem.
