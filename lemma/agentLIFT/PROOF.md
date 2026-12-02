# Agent LIFT: proofs

Two lifting theorems that remove the product-anchor assumption, and the tools behind them.

- **Theorem A (spectator lifting, arbitrary block anchors).** The old lifting theorem needed anchors that were orthogonal products on the active block A. Here the anchors on A are arbitrary.
- **Theorem B (orthogonal-site lifting).** The anchors may be entangled across every cut. The only requirement is that, at one site c, the anchors' marginals have orthogonal supports.

Theorem B needs only AH_{n−1}/H_{n−1}. Theorem A needs a mixed ("absolute-mixed") strengthening, AMAH, of the smaller statement. AMAH is proved here at one site and is preserved by both liftings. Section 6 collects the unconditional consequences, valid for all n.

Every inequality below was also checked numerically. The scripts are listed in RESULTS.md.

## 0. Notation and elementary facts

- t = 2/3 throughout. The proofs use only t ≤ 1, plus t ≤ 1/√2 in Lemma 4.
- H = (C³)^{⊗n}. The two copies are written H ⊗ H. F_j swaps site j. L_S = Π_{j∈S}(I − F_j) ⪰ 0, and H_n := ⊗_j((1+t)I − tF_j) = I + Ẽ_n ⪰ I.
- For vectors on a block A: e_A(x, y) := ⟨x⊗y|Ẽ_A|x⊗y⟩ ≥ 0, ‖w‖_H² := ⟨w|H_A|w⟩, and z^A_S(a0, a1, b0, b1) := t^{|S|}⟨a0⊗b1|L_S|a1⊗b0⟩ for S ⊆ A. The case S = ∅ gives z^A_∅ = ⟨a0,a1⟩⟨b1,b0⟩.
- AH_n(u0,u1,v0,v1): Σ_{S≠∅}|z_S| ≤ t‖u0∧u1‖‖v0∧v1‖ + √(e0 e1).
- **(F1) Homogeneity and symmetry.** Both sides of AH are homogeneous of degree 1 in each of the four vectors. They are invariant under a common local unitary at any site, and under each of (u0,u1,v0,v1) → (u1,u0,v1,v0) and (u0,u1,v0,v1) → (v0,v1,u0,u1), which conjugate z.
- **(F2) One-site split.** Write a site c first: x = Σ_a |a⟩_c ⊗ x_a. Then
  Ẽ_n = Ẽ_A ⊗ I_c + t H_A ⊗ (I − F_c),
  ⟨x y|H_A⊗(I−F_c)|x y⟩ = Σ_{a<b} ‖x_a⊗y_b − x_b⊗y_a‖_H²,
  ⟨x y|Ẽ_A⊗I_c|x y⟩ = Σ_{a,b} e_A(x_a, y_b).
  (Proof: expand H_A⊗((1+t)I − tF_c) − I.)
- **(F3) Minkowski.** For 2×2 PSD matrices, M ↦ √det M is concave and 1-homogeneous, hence superadditive. In particular, for x = Σ_i|i⟩x_i and y = Σ_i|i⟩y_i,
  Σ_i ‖x_i∧y_i‖ ≤ ‖x∧y‖.
- **(F4) Inert ancillas.** Suppose AH_m holds and the four vectors live on A ⊗ K, with swaps acting only on A. Then the inequality still holds. That is,
  Σ_{S≠∅}|Σ_{i,j} z^A_S(u0_i,u1_i,v0_j,v1_j)| ≤ t‖u0∧u1‖‖v0∧v1‖ + √(B0B1), with B_a = Σ_{ij} e_A(u_{a,i}, v_{a,j}).
  Proof: apply the triangle inequality, then AH_m per (i,j), then Cauchy–Schwarz over (i,j), then (F3). The same proof works for H_m.

## 1. AMAH, and its one-site case

**Definition (AMAH_m).** Fix anchors u0, v0 on m sites. For every finite family (u^k, v^k)_k of pair-1 vectors:

Σ_k Σ_{S≠∅} |z_S(u0,u^k,v0,v^k)| ≤ t √(Σ_k‖u0∧u^k‖²) √(Σ_k‖v0∧v^k‖²) + √( e(u0,v0) · Σ_{k,l} e(u^k, v^l) ).   (AMAH)

- With one family member (K = 1), this is AH_m.
- It is "mixed": the absolute values sit outside the sum over k, while the energy contains all cross pairs (k,l).
- The left side is ≥ that of MAH, the coherent version (Σ_S|Σ_k z_S(k)|).

**Theorem 1 (AMAH_1, PROVED for any local dimension).** AMAH holds at m = 1, for all single-site anchors.

*Proof.* At one site, e(x,y) = t‖x∧y‖², and z(u0,u,v0,v) = t⟨v|G|u⟩ with G = |v0⟩⟨u0| − cI, where c = ⟨u0,v0⟩ and u0, v0 are unit. Put R = Σ_k u^k u^{k*} and S = Σ_k v^k v^{k*}.

1. **Left side.** Let W = Σ_k ε_k a_k b_k^*, with u^k = R^{1/2}a_k, v^k = S^{1/2}b_k and suitable phases ε_k; then ‖W‖ ≤ 1. Hence Σ_k|⟨v^k|G|u^k⟩| = Tr[S^{1/2}GR^{1/2}W] ≤ ‖S^{1/2}GR^{1/2}‖_1.
2. **Structure of G.** Let s = √(1−|c|²) > 0 (the case s = 0 is the zero-excess case). Put e = (v0 − c u0)/s ⊥ u0 and β = (u0 − c̄ v0)/s ⊥ v0. Both are unit, and ⟨β, e⟩ = −c. Then
   G = |e⟩⟨β| − c P_3, where P_3 projects onto span{u0, v0}^⊥.
   (Check: G u0 = s e, G v0 = 0, and G e = −c e.)
3. **Triangle and Hölder.**
   ‖S^{1/2}GR^{1/2}‖_1 ≤ √(⟨e|S|e⟩⟨β|R|β⟩) + |c|√(Tr P_3S · Tr P_3R).
4. **Mixed Plücker step.** For vectors x, y:
   ⟨e,y⟩⟨β,x⟩ − ⟨e,x⟩⟨β,y⟩ = ⟨e∧β, y∧x⟩, and ‖e∧β‖ = s.
   So |⟨e,v^l⟩||⟨β,u^k⟩| ≤ |⟨e,u^k⟩||⟨β,v^l⟩| + s‖u^k∧v^l‖. Taking the ℓ² norm over (k,l) and using Minkowski:
   √(⟨e|S|e⟩⟨β|R|β⟩) ≤ √(⟨e|R|e⟩⟨β|S|β⟩) + s√(Σ_{kl}‖u^k∧v^l‖²).
5. **Combine.** P_{u0}^⊥ = |e⟩⟨e| + P_3 and P_{v0}^⊥ = |β⟩⟨β| + P_3. By Cauchy–Schwarz,
   √(⟨e|R|e⟩⟨β|S|β⟩) + √(TrP_3R·TrP_3S) ≤ √(Tr R P_{u0}^⊥ · Tr S P_{v0}^⊥).
   Also Σ_{kl}‖u^k∧v^l‖² = Σ_{kl} e(u^k,v^l)/t and s = √(e(u0,v0)/t). Multiplying by t gives AMAH_1. ∎

(Checked: t_i1.py with 2·10⁴ random samples; t_i1adv.py adversarially, minimum relative slack of the step-3 bound −7·10⁻¹³, i.e. tight but not violated.)

## 2. Theorem A: spectator lifting with arbitrary block anchors

**Theorem A (PROVED, conditional on AMAH_m for the block anchors).** Let [n] = A ⊔ B with |A| = m, and let w = ⊗_{j∈B} w_j be a product on B. Suppose AMAH_m holds for the pair (u0', v0') on A. Then AMAH_n, and in particular AH_n, holds for the anchors

u0 = u0'⊗w, v0 = v0'⊗w,

for every u1, v1 (or family) on [n], entangled across A|B arbitrarily.

*Proof.* Normalise u0' and v0'. At each j ∈ B, fix an orthonormal basis {w_j, f_j^1, f_j^2}. Let x run over the B-words, let exc(x) = {j : x_j ≠ w_j}, and write u1 = Σ_x u_x⊗|x⟩ (and likewise for v1).

1. **Lemma A1 (pattern formula).** For S = S_A ∪ T, with S_A ⊆ A and T ⊆ B:
   z_S = (−t)^{|T|} Σ_{x : exc(x)=T} z^A_{S_A}(u0', u_x, v0', v_x).
   Proof: at j ∈ T, ⟨w y|(I−F)|x w⟩ = −δ_{xy}[x ≠ w]; at j ∈ B∖T, ⟨w y|x w⟩ = δ_{xw}δ_{yw}.
2. **Lemma A2.** D_U² = ‖u0'∧u_w‖² + Σ_{x≠w}‖u_x‖², where u_w is the component on the all-w word. Likewise for D_V.
3. **Lemma A3.** e0 = e_A(u0',v0'), because ⟨ww|H_B|ww⟩ = Π_j⟨w_jw_j|(1+t)I − tF|w_jw_j⟩ = 1. Also e1 ≥ Σ_{x,y} e_A(u_x, v_y), because Ẽ_{AB} − Ẽ_A⊗I = H_A⊗Ẽ_B ⪰ 0.
4. **Main estimate.** Put ω_x = t^{|exc(x)|} ≤ 1, with ω_w = 1.
   - By Lemma A1 and the triangle inequality, LHS ≤ Σ_x ω_x Σ'_{S_A}|z^A_{S_A}(x)|. Here Σ' excludes S_A = ∅ only when x = w.
   - Split off the S_A = ∅ terms: Σ_{x≠w} ω_x|⟨u0',u_x⟩||⟨v_x,v0'⟩|.
   - Apply AMAH_m to the scaled family (√ω_x u_x, √ω_x v_x)_x.
   - Energy: Σ_{x,y} √(ω_xω_y) e_A(u_x,v_y) ≤ e1, by A3.
   - D-part: t·√(Σ_xω_x‖u0'∧u_x‖²)·√(⋯) + t Σ_{x≠w}|⟨u0',u_x⟩||⟨v_x,v0'⟩| ≤ t D_U D_V. Use Cauchy–Schwarz in ℓ² of (‖u0'∧u_x‖√ω_x ; |⟨u0',u_x⟩|), then ω_x ≤ 1, ‖a∧b‖² + |⟨a,b⟩|² = ‖b‖², and A2.
5. For families, add an index k throughout. Lemma A3 is applied to each pair (u^k, v^l). ∎

(Checked: t_liftchain.py, every step on random configurations with (n,m) = (3,1), (3,2), (4,2), (4,3); the pattern formula holds to 10⁻¹⁶.)

**Corollary A′ (the old lifting theorem recovered).** If u0' = p and v0' = q are products with p_j ⊥ q_j at every site of A, then AMAH_m ⟸ AH_m for that pair. So Theorem A contains the old lifting theorem.

*Proof.* Here z^A_S(p,u,q,v) = t^{|S|}⟨p,u⟩⟨v,q⟩. So
LHS(AMAH) = E_m Σ_k|⟨p,u^k⟩||⟨v^k,q⟩| ≤ E_m √(⟨p|R|p⟩⟨q|S|q⟩), with E_m = (1+t)^m − 1.
The right side is concave in R on {R ⪰ 0 : Tr R and ⟨p|R|p⟩ fixed}, and the left side is constant there. The extreme points of that set have rank one, and likewise for S. At rank one this is AH_m. ∎

**Corollary A″ (one-mismatch theorem, new proof).** Take m = 1 in Theorem A and use Theorem 1. Then AH_n, and indeed AMAH_n, holds for u0 = a⊗w and v0 = b⊗w with a, b arbitrary single-site vectors.

## 3. Theorem B: orthogonal-site lifting

**Theorem B (PROVED, given AH_{n−1} and H_{n−1}).** Assume the following at a site c of [n] = {c} ⊔ A:

- the c-marginals of the anchors have orthogonal supports, i.e. u0 ∈ P⊗H_A and v0 ∈ Q⊗H_A with P ⊥ Q ⊂ C³;
- AH_{n−1} holds for the slice anchors defined below, and H_{n−1} holds for all frames on A.

Then AH_n(u0,u1,v0,v1) holds for all u1, v1. The anchors may be entangled across every cut, including across c|A.

**Family version.** If AMAH_{n−1} holds for the slice anchors, then AMAH_n holds for (u0, v0).

**Normal form.** By (F1) and a local unitary at c, we may take u0 = |0⟩α_0 + |1⟩α_1 and v0 = |2⟩β, with ‖α_0‖² + ‖α_1‖² = ‖β‖² = 1. The slice anchors are the pairs (α_0, β) and (α_1, β) on A.

**Notation.** Write u1 = Σ_a|a⟩u_a and v1 = Σ_a|a⟩v_a. Set:

- 𝐮 = (u_0,u_1) and α = (α_0,α_1);
- a = ⟨u0,u1⟩ = ⟨α,𝐮⟩ and b = ⟨v1,v0⟩ = ⟨v_2,β⟩;
- Δ = ‖α∧𝐮‖ and Δ' = ‖β∧v_2‖;
- ε0 = Σ_i e_A(α_i,β) and ε1 = Σ_i e_A(u_i,v_2);
- P = ‖𝐮‖‖v_2‖ and Q = ‖u_2‖√(‖v_0‖²+‖v_1‖²).

**Step 1 (sectors).** For S' ⊆ A:

- z_{S'} = Σ_{i∈{0,1}} z^A_{S'}(α_i,u_i,β,v_2);
- z_{S'∪{c}} = t·z_{S'}, where z_∅ = a·b;
- hence LHS_n = (1+t)L + t|a||b|, with L := Σ_{∅≠S'⊆A}|z_{S'}|.

*Proof.* At c, the bra letters are i ∈ {0,1} (copy 1) and l (copy 2), and the ket letters are k (copy 1) and 2 (copy 2). Then ⟨i l|F|k 2⟩ = δ_{i2}δ_{lk} = 0, so I − F acts as I. ∎

**Step 2 (Lemma I).** L ≤ tΔΔ' + √(ε0ε1).

*Proof.* Use the triangle inequality over i, then AH_{n−1} for the slices (α_i, u_i, β, v_2), then Cauchy–Schwarz over i, then (F3): Σ_i‖α_i∧u_i‖ ≤ Δ. ∎

**Step 3 (anchor energy).** e0 = (1+t)ε0 + t.

*Proof.* By (F2), ⟨Ẽ_A⊗I⟩ = ε0. In the pair term, only the pairs (i,2) contribute, and they give Σ_i‖α_i⊗β‖_H² = 1 + ε0. ∎

**Step 4 (Lemma 4: energy lemma, uses H_{n−1} and t ≤ 1/√2).**

e1 ≥ (1+t)ε1 + t(P − Q)².   (E*)

*Proof.* Write e_{ab} := e_A(u_a, v_b), X_i := u_i⊗v_2 and Y_i := u_2⊗v_i. By (F2), dropping e_{01}, e_{10} and the (0,1) pair term:

e1 ≥ Σ_i(e_{i2} + e_{2i}) + e_{00} + e_{11} + e_{22} + t Σ_i ‖X_i − Y_i‖_H².

Next,

‖X_i − Y_i‖_H² = ‖X_i − Y_i‖² + e_{i2} + e_{2i} − 2Re⟨u_i v_2|Ẽ_A|u_2 v_i⟩.

The last bracket is the H-cross term z of the frame (u_i, u_2; v_i, v_2). So by H_{n−1},

|⟨u_i v_2|Ẽ_A|u_2 v_i⟩| ≤ t W_i + √(e_{ii}e_{22}), where W_i := ‖u_i∧u_2‖‖v_i∧v_2‖.

Hence

e1 − (1+t)ε1 ≥ (1+t)Σ_i e_{2i} + [e_{00}+e_{11}+e_{22} − 2t√e_{22}(√e_{00}+√e_{11})] + t[Σ_i‖X_i − Y_i‖² − 2tΣ_iW_i].

- **Middle bracket.** It is the quadratic form of [[1,0,−t],[0,1,−t],[−t,−t,1]], which is PSD iff 2t² ≤ 1.
- **Last bracket.** Σ_i‖X_i−Y_i‖² = P² + Q² − 2Re Σ_i⟨u_i,u_2⟩⟨v_2,v_i⟩. Cauchy–Schwarz, first in R² for each i and then over i, gives Σ_i(|⟨u_i,u_2⟩||⟨v_2,v_i⟩| + W_i) ≤ Σ_i‖u_i‖‖u_2‖‖v_i‖‖v_2‖ ≤ PQ. Hence Σ_i‖X_i−Y_i‖² ≥ (P−Q)² + 2ΣW_i, and the bracket is ≥ (P − Q)² + 2(1−t)ΣW_i. ∎

**Step 5 (D-part).** D_U² = Δ² + ‖u_2‖² and D_V² = Δ'² + ‖v_0‖² + ‖v_1‖². Hence D_U D_V ≥ ΔΔ' + Q.

**Step 6 (combine).**

- Cauchy–Schwarz on ((1+t)ε0 + t)((1+t)ε1 + t(P−Q)²) gives √(e0e1) ≥ (1+t)√(ε0ε1) + t|P−Q|.
- Therefore

  RHS − LHS ≥ t[Q + |P−Q| − tΔΔ' − |a||b|] ≥ t[P − ΔΔ' − |a||b|] + t(1−t)ΔΔ' ≥ 0,

  because P = √(Δ²+|a|²)·√(Δ'²+|b|²) ≥ ΔΔ' + |a||b|. ∎

**Family version.** Run the same proof with an index k. The changes are:

- **Lemma I.** Use AMAH_{n−1} per slice i. To combine over i, use the two-slice inequality
  Σ_i √(φ_i) ≤ √Φ, with φ_i = Σ_k‖α_i∧u_i^k‖² and Φ = Σ_k‖α∧𝐮^k‖².
  Proof: Φ ≥ (a_0+a_1)(T_0+T_1) − (√x_0+√x_1)², because |⟨α_0|R_{01}|α_1⟩| ≤ √(x_0x_1). Then use Cauchy–Schwarz and AM–GM. Here a_i = ‖α_i‖², T_i = Σ_k‖u_i^k‖² and x_i = Σ_k|⟨α_i,u_i^k⟩|².
- **(E\*).** Apply it to every pair (u^k, v^l).
- **D-part.** Use √(Σ_{kl}(P_{kl}−Q_{kl})²) ≥ ‖U‖‖V‖ − ‖X‖‖Y‖ (the ℓ² triangle inequality; U, V, X, Y are the vectors of norms ‖𝐮^k‖, ‖v_2^k‖, ‖u_2^k‖, ‖v_⊥^k‖), then Cauchy–Schwarz.

(Checked: t_orthc*.py and t_estar.py at |A| = 1, 2. (E\*) is tight at u_2 = 0 = v_{0,1}, and the minimum relative slack is ~10⁻¹⁵ ≥ 0 over 8+8 adversarial runs. t_osl_amah.py checks the family bound, and t_killers_orth.py the killer families.)

**Remark (what the hypothesis of Theorem B really is).** The condition "orthogonal supports at c" is equivalent to Tr_c(|v0⟩⟨u0|) = 0.

*Proof.* Write the Schmidt form u0 = Σ_k λ_k|κ_k⟩|a_k⟩. Then Tr_c(|v0⟩⟨u0|) = 0 forces ⟨κ_k|_c v0 = 0 for every k with λ_k ≠ 0, i.e. v0 is orthogonal to the support of u0's c-marginal. ∎

In the operator basis {I/√3} ∪ {traceless} at c, the condition says that the anchor dyad Ω0 = |v0⟩⟨u0| has no identity component at c. That is exactly the component on which the one-site map 𝒢_c = (1+t)id − tTr(·)I has its negative eigenvalue 1 − 2t = −1/3. All other components have eigenvalue 1 + t. This is why, under the hypothesis, the c-sectors are coherent (z_{S∪c} = t·z_S) and e0 = (1+t)ε0 + t. The remaining difficulty of the general step is therefore concentrated in the identity component of Tr_c(|v0⟩⟨u0|).

The spectator case of Theorem A is the special case where that component comes from a common rank-one projector |w⟩⟨w| ⊗ (·).

## 4. Other proved facts used or noted

- **Reduction-map form.** z_S = (−t)^{|S|}⟨v1|R_S(|v0⟩⟨u0|)|u1⟩, where R_S is the reduction map X ↦ Tr_j(X)⊗I_j − X at the sites of S. Equivalently, z_S = t^{|S|}Q_S(X0,X1), with X_a = v_a u_a^* and the Hermitian form Q_S(X,Y) = (−1)^{|S|}Tr[R_S(X)Y^*]. Each Q_S is ≥ 0 on rank-one operators but indefinite in general.
- **Separate concavity in per-site weights.** Replace t^{|S|} by Π_{j∈S}t_j and keep the D-coefficient κ fixed. Then RHS − LHS is concave in each t_j separately, because e_a is affine in t_j with nonnegative coefficients and the left side is affine. So over a box [0,τ]^n the minimum is attained at vertices. Vertices with t_j = 0 reduce to fewer sites, by (F4).

## 5. What the proofs use

- **Theorem B** uses H_{n−1} on arbitrary frames: the pieces (u_i, u_2; v_i, v_2) of pair 1. It uses AH_{n−1} (or AMAH_{n−1}) only for the slice anchors (α_i, β). It also uses that Ẽ is PSD and the cross-term structure. The mechanism is that the c-site sectors are exact multiples, z_{S'∪c} = t z_{S'}. The missing energy is supplied by the c-swap term of e1, which H_{n−1} controls.
- **Theorem A** needs a joint budget across pair-1 slices with independent phases. That is AMAH, and it cannot be obtained by applying AH slice by slice (see RESULTS.md, obstruction O3).

## 6. Unconditional consequences (PROVED for every n)

Let 𝒦 be the smallest class of anchor pairs (on finitely many sites) such that:

1. 𝒦 contains every single-site pair (a, b).
2. 𝒦 is closed under appending common-product sites (anchor ⊗ w, ⊗ w).
3. If (u0, v0) is orthogonally supported at a site c (normal form as in §3), its slices (α_i, β) are in 𝒦, and the total number of sites is ≤ 3, then (u0, v0) ∈ 𝒦.

The bound of 3 sites in rule 3 comes from Lemma 4, which needs H_{N−1}, known for N − 1 ≤ 2 (H_1, and H_2 via SV_2).

**Theorem C.** For every (u0', v0') ∈ 𝒦 and every n, AMAH_n, and hence AH_n and H_n, holds for u0 = u0'⊗p, v0 = v0'⊗p (p a common product), with arbitrary pair-1 vectors.

*Proof.* Induction along the construction. The base case is Theorem 1. Rule 3 is Theorem B (family version). Rule 2 and the final spectator extension are Theorem A. ∎

**Examples of entangled anchors covered, for all n and arbitrary u1, v1:**

- u0 = X⊗p and v0 = |22⟩⊗β⊗p, with X ∈ span{|0⟩,|1⟩}^{⊗2}⊗C³ arbitrary.
  In particular X can be a GHZ state on letters {0,1} at three sites, with v0 = |222⟩⊗p.
- u0 = (|0⟩α_0 + |1⟩α_1)⊗p and v0 = |2⟩β⊗p, with α_i, β ∈ C³ arbitrary.
- The conjugate and u↔v versions of the above.

None of these anchors is a product. The second family has u0 of Schmidt rank 2 across the cut at c.
