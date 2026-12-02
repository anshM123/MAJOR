# Agent AMAH2: proofs (partial results toward AMAH₂ at d = 3)

**This file does not contain a proof of AMAH₂.** It proves:

- a reduction of AMAH₂ to two endpoint statements;
- the answer to the brief's key question, which is **no**;
- a weak form of AMAH₂, with constant K/m_K;
- a reduction of the t = 0 endpoint to one explicit lemma, family-P1;
- an obstruction showing that the P1 proof cannot be lifted to families as it stands.

Every step was checked numerically. Run the scripts as `python3 -I <script>` from inside `lemma/agentAMAH2/`.

---

## 0. Definitions (agentLIFT, re-checked)

**Sites and swaps.**
- Two sites A, B, each with local dimension d = 3.
- F_A and F_B swap the A-sites (respectively the B-sites) of the two copies, and L_S = Π_{j∈S}(I − F_j).
- H = ⊗_j((1+t)I − tF_j), and Ẽ = H − I.

**Basic quantities.**
- e(x,y) = ⟨x⊗y|Ẽ|x⊗y⟩.
- z_S(u0,u,v0,v) = t^{|S|}⟨u0⊗v|L_S|u⊗v0⟩. It is linear in u and antilinear in v.
- ζ_S = z_S / t^{|S|}.
- E^S(x,y) = ⟨xy|L_S|xy⟩ ≥ 0, so that e = tE^A + tE^B + t²E^{AB}.
- D(x,y)² = ‖x∧y‖² = ‖x‖²‖y‖² − |⟨x,y⟩|².
- D^A(x,y)² = ½⟨xy|(I−F_A)(I+F_B)|xy⟩, and D^B is defined symmetrically. Then D^A² + D^B² = D² (checked in t11_checks.py (2)).

**AMAH₂(t).** Fix anchors u0, v0 ∈ C³⊗C³ and a family (u^k, v^k), k = 1..K. Write z_S(k) := z_S(u0,u^k,v0,v^k). The statement is

  Σ_k Σ_{S≠∅} |z_S(k)| ≤ t·√(Σ_k D(u0,u^k)²)·√(Σ_k D(v0,v^k)²) + √(e(u0,v0) · Σ_{k,l} e(u^k,v^l)).

This is exactly agentLIFT's definition (PROOF.md §1).

I also re-checked it against how it is used in Theorem A:
- Theorem A applies AMAH_m to the family (√ω_x u_x, √ω_x v_x)_x, where x runs over the spectator words.
- It uses e1 ≥ Σ_{x,y} e_A(u_x, v_y), which needs exactly the cross-pair energy Σ_{k,l}.
- The S_A = ∅ terms are handled separately, in the D-part.

So the definition is the right one. In particular, **AH₃ for anchors (2-site core)⊗w needs AMAH₂ only with K = 3**, one family member per letter of the spectator site.

The torch evaluator core.py agrees with a brute-force implementation from explicit swap matrices to 4·10⁻¹⁶ (t0_check.py).

---

## 1. Proposition 1: affinity in t (PROVED)

**Statement.** For every d, AMAH₂(t) holds for all t ∈ [0,1] if and only if both of the following hold:

- **AMAH₂(0):** Σ_k(|ζ_A(k)| + |ζ_B(k)|) ≤ D_U·D_V + √((E^A_0 + E^B_0)(E^A_1 + E^B_1));
- **AMAH₂(1):** the case t = 1.

Here:
- D_U² = Σ_k D(u0,u^k)², and D_V² likewise;
- E^S_0 = E^S(u0,v0);
- E^S_1 = Σ_{k,l} E^S(u^k,v^l).

**Proof.**

1. **Quadratic-form version.** For α, β ≥ 0 and unimodular phases θ_{S,k}, set

   Q_t = α²e0 + β²E1 − 2αβ Σ_{S,k} Re(θ_{S,k} z_S(k)) + 2αβ t D_U D_V.

   Minimising over the phases gives α²e0 + β²E1 − 2αβ(LHS − tD_UD_V). This is ≥ 0 for all α, β ≥ 0 exactly when LHS − tD_UD_V ≤ √(e0E1). So AMAH₂(t) holds if and only if Q_t ≥ 0 for all α, β, θ.

2. **Affinity.** Divide by t, using z_S = t^{|S|}ζ_S and e = t(E^A + E^B) + t²E^{AB}:

   Q_t/t = α²(E^A_0+E^B_0) + β²(E^A_1+E^B_1) − 2αβ Σ_k Re(θ_{A,k}ζ_A(k) + θ_{B,k}ζ_B(k)) + 2αβD_UD_V
       + t·[α²E^{AB}_0 + β²E^{AB}_1 − 2αβ Σ_k Re θ_{AB,k}ζ_{AB}(k)].

   For fixed (family, α, β, θ) this is affine in t.

3. **Endpoints.** Its value at t = 0 is the quadratic form of AMAH₂(0), and its value at t = 1 is Q_1. An affine function that is ≥ 0 at both ends of [0,1] is ≥ 0 on the whole interval.

4. **Converse.** AMAH₂(1) is the case t = 1. AMAH₂(0) is the limit t → 0 of Q_t/t ≥ 0. ∎

This is the family version of agentAH2 Corollary 1.2. **t = 1 is sharp**: AH₂, which is the case K = 1, already fails for t > 1.

(Check: t11_checks.py (1). The deviation of Q_t/t from its affine fit is 4·10⁻¹².)

---

## 2. The key question: AMAH₂ is not AH₂ applied to a dilated frame (PROVED)

### Lemma 2.1 (sector independence)

**Setting.** Consider any inert-ancilla dilation, as in agentLIFT (F4):
- the four vectors live on (A⊗B)⊗𝒦;
- the swaps act only on A and B;
- the anchors are Û0 = u0⊗α and V̂0 = v0⊗β;
- the pair-1 vectors are Û1 = Σ_k u^k⊗a_k and V̂1 = Σ_l v^l⊗b_l, for any ancilla vectors α, β, a_k, b_l.

**Statement.** Then

  ẑ_S = Σ_{k,l} C_{kl} z_S(u0,u^k,v0,v^l),  with C_{kl} = ⟨α,a_k⟩⟨b_l,β⟩.

C has rank one and does not depend on S. More generally, every frame whose pair-1 vectors are fixed linear combinations of the family produces an S-independent coefficient matrix C.

**Proof.** L_S⊗I_𝒦 contracts the ancilla of copy 1 (⟨α| against a_k) and of copy 2 (⟨b_l| against β) independently of S. ∎

**Consequence.**
- AMAH's left side is the maximum over **S-dependent, diagonal** unimodular coefficient matrices C^{(S)} = diag(θ_{S,k}).
- One AH instance controls Σ_S|Σ_{kl} C_{kl} z_S(k,l)| for a single rank-one C.
- So no dilation identity exists.

Even the best coherent version (C diagonal and unimodular, but the same for every S) is strictly smaller. On random K = 3 families, the AMAH left side vs. the best coherent left side are 12.35 vs 9.95, 10.38 vs 8.25, and 9.15 vs 7.83 (t12_dilation.py (a)).

A mixed anchor u0v0†⊗M with M diagonal does produce diagonal coupling. However, it multiplies the anchor energy by ‖M‖²_F, which is K for unimodular weights.

### Lemma 2.2 (no-go for averaging AH₂ over superpositions)

**Setting.**
- Let μ be a probability measure on coefficient pairs (a,b) ∈ C^K × C^K.
- Put u(a) = Σ_k a_k u^k and v(b) = Σ_l b_l v^l.
- Average AH over the frames (u0, u(a), v0, v(b)), with test phases |c_S(a,b)| ≤ 1.
- Require the averaged energy to equal the AMAH energy Σ_{kl} e_{kl} for every family. This means E[ā_k a_{k'} b̄_l b_{l'}] = δ_{kk'}δ_{ll'}.

**Statement.** If E[c_S a_k b̄_l] = λ θ_k δ_{kl} with |θ_k| = 1, then λ ≤ 1/√K. So this route gives at best AMAH with constant √K.

**Proof.**
1. Let Y = Σ_k θ̄_k a_k b̄_k.
2. Then λK = E[c_S Y] ≤ E|Y| ≤ √(E|Y|²).
3. By the moment condition, E|Y|² = Σ_{kk'} θ̄_k θ_{k'} E[a_k ā_{k'} b̄_k b_{k'}] = K. ∎

### Proposition 2.3 (weak AMAH₂, PROVED)

**Statement.** For every n and anchors where AH_n holds for all pair-1 vectors (in particular n = 2, d ≤ 3, t ∈ [0,1]):

  Σ_k Σ_{S≠∅}|z_S(k)| ≤ (K/m_K)·[t D_U D_V + √(e0 Σ_{kl} e_{kl})],  where m_K := E|Σ_{j=1}^K e^{iφ_j}|,

with the φ_j i.i.d. uniform. For example m_1 = 1 and m_2 = 4/π. Numerically K/m_K = 1.572, 1.904, 2.222, 3.357 for K = 2, 3, 4, 9, against √K = 1.414, 1.732, 2, 3.

**Proof.**

1. **Setup.** Take independent uniform phase vectors ω, ω' ∈ T^K, and put u = Σ_k ω_k u^k, v = Σ_l ω'_l v^l. Apply AH to (u0, u, v0, v) and take expectations.

2. **D-term.** By independence, E[D(u0,u)D(v0,v)] = E[D]·E[D'] ≤ √(E D²)·√(E D'²) = D_U D_V, because E D(u0,u)² = Σ_k D(u0,u^k)².

3. **Energy.** By Jensen, E√(e0 e(u,v)) ≤ √(e0 E e(u,v)) = √(e0 Σ_{kl} e_{kl}), since independent phases kill every non-diagonal 4th moment.

4. **Left side.**
   - Let θ_{S,k} be the phase with θ_{S,k} z_S(k) = |z_S(k)|. Put Y_S = Σ_j θ_{S,j} ω̄_j ω'_j and c_S = Y_S/|Y_S|.
   - Then E Σ_S|z_S(u,v)| ≥ Σ_S Re E[c_S z_S(u,v)], and E[c_S z_S(u,v)] = Σ_{kl} E[c_S ω_k ω̄'_l] z_S(k,l).
   - For k ≠ l the coefficient vanishes. The reason: (ω_k, ω'_k) → e^{iφ}(ω_k, ω'_k) fixes Y_S and rotates ω_k ω̄'_l.
   - For k = l, write X_j = θ_{S,j} ω̄_j ω'_j. These are i.i.d. uniform phases. Then E[c_S ω_k ω̄'_k] = θ_{S,k} E[Y X̄_k/|Y|] = θ_{S,k} m_K/K, by symmetry and Σ_k Y X̄_k = |Y|². ∎

(Check: t13_avg.py. Monte Carlo of the whole chain at K = 3: the left-side average is 89.25 against (m_K/K)·LHS_AMAH = 88.33, within Monte Carlo noise. The D-average is 702 ≤ 718, and the energy average is 1262 ≤ 1290.)

**Conclusion for the key question.**
- AMAH₂ is **not** AH₂ on a dilated frame.
- Within "AH₂ on superpositions, then averaging", the constant cannot go below √K (Lemma 2.2).
- So AMAH₂ needs a genuinely mixed argument, as Theorem 1 (AMAH₁) did with its trace-norm and mixed-Plücker steps.

---

## 3. The t = 0 endpoint reduces to family-P1

**Definition (FP1).** Fix anchors u0, v0 ∈ A⊗B, of any dimensions. FP1 is the statement

  Σ_k |ζ_A(k)| ≤ √(Σ_k D^A(u0,u^k)²)·√(Σ_k D^A(v0,v^k)²) + √(E^A(u0,v0)·Σ_{k,l} E^A(u^k,v^l)).   (FP1)

FP1_B is the mirror statement at site B. With K = 1, FP1 is exactly P1 (agentAH2 Theorem P1, proved).

### Proposition 3.1 (PROVED)

**Statement.** FP1_A and FP1_B together imply AMAH₂(0).

**Proof.**
1. Add the two bounds.
2. Apply Cauchy–Schwarz twice:
   - √(ab) + √(cd) ≤ √((a+c)(b+d));
   - Σ_k(D^A(u0,u^k)² + D^B(u0,u^k)²) = Σ_k D(u0,u^k)² = D_U². ∎

### Proposition 3.2 (reductions of FP1, PROVED)

**(a) Pair compression.** Write P^a_A = Σ_{i<j}|ω_{ij}⟩⟨ω_{ij}|. Then ζ_A(k), E^A and D^A² each split exactly as sums over the planes span{e_i, e_j}, evaluated on the compressed vectors (Π_{ij}⊗I)x. This holds because L_A = 2P^a_A⊗I and ⟨ω_{ij}| sees only those compressions.

Apply FP1 for d_A = 2 to each plane, then Cauchy–Schwarz over the planes. Therefore FP1 for d_A = 2 implies FP1 for every d_A.

(Check: t11_checks.py (3), error 10⁻¹⁴.)

**(b) Support restriction.** L_A acts as the identity on B. So ζ_A pairs:
- the B-index of u0 with that of u^k (copy 1);
- the B-index of v^k with that of v0 (copy 2).

Components of u^k outside supp_B(u0), and of v^k outside supp_B(v0), therefore do not enter ζ_A. They enter D^A² and E^A only through additional nonnegative terms: the cross terms vanish by B-orthogonality, and δ(·,·) ≥ 0 on PSD pairs. Hence it suffices to prove FP1 with u^k ∈ A⊗supp_B(u0) and v^k ∈ A⊗supp_B(v0), which have dimension ≤ 2 when d_A = 2.

(Check: t11_checks.py (4). ζ_A is unchanged exactly, and every RHS piece decreases.)

**(c) Normal form.** At d_A = 2:
- every term of FP1 is multiplied by |det M|² under (M⊗I) applied to all vectors, because ⟨ε|(M⊗M) = det M⟨ε|;
- every term is invariant under separate B-unitaries on the u-side and on the v-side.

Simultaneous congruence of the PD matrices U0U0† and V0V0† then gives the normal form

  u0 = v0 = √p0|00⟩ + √p1|11⟩  (p_i > 0).

The rank-deficient case follows by continuity. So **FP1 is equivalent to a statement about families of 2×2 matrices with one parameter p.**

**(d) Matrix form.** Identify u ∈ C²⊗C² with the 2×2 matrix U (rows = A, columns = B), and put δ(Y,Z) = TrY·TrZ − Tr(YZ). Then:
- ζ_A = δ(UU0†, V0V†);
- E^A(u,v) = δ(UU†, VV†);
- D^A(u0,u)² = ½[δ(U0U0†, UU†) − δ(U0U†, UU0†)].

(Check: t4_fp1q.py `check`, against brute-force operators.)

At p0 = p1, put W := adj V = Tr(V)·I − V. Then FP1 is equivalent to

  (MX)  Σ_k |⟨W_k, U_k⟩| ≤ √(Σ_k‖U_k⁰‖²)·√(Σ_k‖W_k⁰‖²) + √(2 Σ_{k,l} ‖W_l U_k‖²),

where X⁰ is the traceless part of X. This uses:
- ⟨adj V, U⟩ = δ(U, V†);
- ‖adj(V)U‖² = δ(UU†, VV†);
- ‖(adj V)⁰‖ = ‖V⁰‖.

(Check: t5_mx.py, which confirms the equivalence to 10⁻¹⁵.)

**Fidelity form of (MX).** Taking the supremum over decompositions (Uhlmann), (MX) for all K is equivalent to the following: for PSD R, S on C²⊗C²,

  ‖√S √R‖₁ ≤ √(⟨P_Φ^⊥, R⟩⟨P_Φ^⊥, S⟩) + √(2 Tr[(Tr_A S)ᵀ · Tr_B R]),  where Φ = (|00⟩+|11⟩)/√2.

### Proposition 3.2′ (weak FP1, PROVED for all anchors and dimensions)

**Statement.**

  Σ_k |ζ_A(k)| ≤ D_U·D_V + √(E^A_0 · Σ_{kl} E^A_{kl}),

where D_U, D_V are the **full** family wedges √(Σ_k‖u0∧u^k‖²) and √(Σ_k‖v0∧v^k‖²).

Since D² = D^A² + D^B² ≥ D^A², this is weaker than FP1. At the maximally entangled normal form it is FP1 with the D-term doubled.

**Proof.**
1. **Slicing.** Slice over B (inert), as in agentLIFT (F4): u0 = Σ_i u0_i⊗|i⟩, and so on. Then ζ_A(k) is the sum over (i,j) of the one-site cross terms of (u0_i, u^k_i, v0_j, v^k_j).
2. **Per-slice bound.** Apply the triangle inequality, then AMAH₁ (Theorem 1, divided by t) for each (i,j).
3. **Energy.** Sum over (i,j) with Cauchy–Schwarz. Here Σ_{ij}‖u0_i∧v0_j‖² = E^A_0 and Σ_{ij,kl}‖u^k_i∧v^l_j‖² = E^A_1.
4. **D-part: family Minkowski.** Let a_i = √(Σ_k‖u0_i∧u^k_i‖²). Then Σ_i a_i ≤ D_U, for the following reason.
   - a_i² = det M_i, where M_i = [[‖u0_i‖², ‖w_i‖], [‖w_i‖, Σ_k‖u^k_i‖²]] and w_i = (⟨u0_i,u^k_i⟩)_k.
   - By Minkowski's determinant inequality, Σ_i √det M_i ≤ √det(Σ_i M_i).
   - det(Σ_i M_i) = ‖u0‖²Σ_k‖u^k‖² − (Σ_i‖w_i‖)² ≤ ‖u0‖²Σ_k‖u^k‖² − ‖Σ_i w_i‖² = D_U². ∎

**Corollary (PROVED).** AMAH₂(0) holds with D-coefficient 2:

  Σ_k(|ζ_A(k)| + |ζ_B(k)|) ≤ 2D_UD_V + √((E^A_0+E^B_0)(E^A_1+E^B_1)).

(Check: t15_weakfp1.py. On 300 random families with K ≤ 4, every link has a nonnegative gap: ≥ 0.28, ≥ 0.56 and ≥ 0.04 relative. The slice energy identity is exact.)

### Proposition 3.3 (the P1 proof does not lift as it stands, PROVED)

**How the P1 proof would lift.** P1's proof (agentAH2 §2) has three ingredients:
1. a logical register;
2. the pure case;
3. the Uhlmann–Wootters decomposition: every PSD ρ on C²_A⊗C²_L has a pure decomposition with Σ_s √Q(x_s) ≤ √Q(ρ).

For families, use the register L = C^{1+K}, with ψ = u0⊗|0⟩ + Σ_k u^k⊗|k⟩ and the copy permutation G on L⊗L that:
- fixes |00⟩;
- exchanges |0k⟩ ↔ |k0⟩;
- fixes |kl⟩ for k, l ≥ 1.

Then 𝔅_G(ρ,σ) = Tr[(L_A⊗G)(ρ⊗σ)] reproduces exactly the anchor energy, the diagonal cross terms Σ_k ζ(k), and the family energy Σ_{kl} E_{kl}. Likewise Q_Π(ρ) = Tr[(P^a_A⊗Π_L)(ρ⊗ρ)] with Π_L = Σ_k|χ_k⟩⟨χ_k| and χ_k = (|0k⟩ − |k0⟩)/√2 reproduces Σ_k D^A(u0,u^k)².

The pure case (d_B = 1) is Theorem 1 at d = 2. So FP1 would follow from the **multi-form roof inequality**: every ρ has a pure decomposition with Σ_s √Q_Π(x_s) ≤ √Q_Π(ρ).

**Statement.** The multi-form roof inequality is false for K = 3.

**Counterexample.** Take

  u0 = |00⟩ + |11⟩, u^1 = |10⟩ − |01⟩, u^2 = −2|00⟩, u^3 = |10⟩ + |01⟩  (in A⊗B, with d_B = 2)

and ρ = Tr_B ψψ†. Write ρ = w₁w₁† + w₂w₂†. Then the three symmetric forms τ_k(i,j) = c_k(w_i, w_j) equal (I, σ_x, σ_z). Every pure x = h₁w₁ + h₂w₂ has

  Q_Π(x) = |h₁²+h₂²|² + 4|h₁h₂|² + |h₁²−h₂²|² = 2‖h‖⁴.

So every decomposition (x_s = Σ_i U_{si} w_i with U†U = I₂) has Σ_s √Q_Π(x_s) = √2·Tr(U†U) = 2√2, while √Q_Π(ρ) = √(Σ_k‖τ_k‖²_F) = √6. The ratio is 2/√3 ≈ 1.155 > 1. ∎

(Check: t3b_roofcex.py. FP1 itself still holds for this u-family, with relative slack ≥ 0.18 over adversarial v-sides; see t14_roofcase.py. For K ≤ 2, random tests of the roof inequality gave ratios ≤ 0.98 (t3_roof.py), but this was not proved.)

So FP1 needs an argument that treats ρ and σ jointly, unlike P1's product decomposition.

The other natural decomposition would split ρ into "family-rank-one" pieces: pieces with L-support in span{|0⟩, |φ⟩}, possibly mixed on A, to which the K = 1 mixed form of P1 applies with the cross term scaled by ⟨φ,ψ⟩. No such decomposition exists for this ρ. The only family-rank-one vectors in its range are the multiples of w₂: the family matrix of h₁w₁ + h₂w₂ is [[−h₂, −2h₁, h₂], [h₁, 0, h₁]], which has rank ≤ 1 only when h₁ = 0.

---

## 4. Anchor classes where AMAH₂ is already PROVED (restated from agentLIFT, valid at t = 2/3)

- **Orthogonal support at a site c**, i.e. Tr_c(|v0⟩⟨u0|) = 0. This is Theorem B, family version, with n = 2. It needs AMAH₁ (Theorem 1) for the slices, H₁, and t ≤ 1/√2.
- **Common line at a site**: u0 = a⊗w and v0 = b⊗w, or the mirror. This is Theorem A with m = 1, together with Theorem 1.

Every other anchor pair is open, including product anchors a⊗a′, b⊗b′ with 0 < |⟨a,b⟩|, |⟨a′,b′⟩| < 1.
