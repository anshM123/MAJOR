# Agent TRI: proofs (partial results towards (⋆) in the triangle case)

The setting and notation are those of lemma/agentCCKW/PROOF.md and lemma/agentSTAR/PROOF.md:
- σ ≥ 0 on L⊗B, L = C², B = C³ with a fixed orthonormal basis e_0, e_1, e_2.
- σ = Σ_k w_k w_k† with w_k = |0⟩⊗U_k + |1⟩⊗V_k, where U_k, V_k ∈ C³. Equivalently Ψ[l,a,k] is a purification on L⊗B⊗C.
- h(n) = C(σ_{n⊥})², where σ_{n⊥} is the compression of σ to L⊗n^⊥. The LHS of (⋆) is Σ_c h(e_c).
- p(n) = ⟨n|ρ_B|n⟩, V₂(n) is the variance of {nn†, I − nn†}, and V is the full steering variance. For Trσ = 1, V = 4detρ_L − τ_roof(ρ_LC).
- C_roof(σ) = min over decompositions σ = Σ_k y_ky_k† of Σ_k C(y_k), with C(y) = 2√det(Tr_B yy†) for unnormalised pure y ∈ C²⊗C³. This is the 2⊗3 convex-roof concurrence. It is homogeneous of degree 1.

**What is proved here does not close (⋆).** It gives:
- a linear-pencil description of h;
- a frame version of the Chen–Albeverio–Fei bound, which reduces (⋆) and conjecture (Q) to the basis-free statement (OV3): C_roof(σ)² ≤ V(σ);
- (OV3) for rank ≤ 2 and on the Prop-2 family;
- two structural facts (P3 ≡ T on pure states, and the rank-3 normal form).

Every step is checked by `proofchk.py`, with output in `proofchk.out`. Run `python3 -I proofchk.py` from this directory. The check steps are named in brackets.

---

## Lemma T (h comes from a linear pencil of symmetric matrices) — PROVED

Define r×r complex symmetric matrices M_1, M_2, M_3 by

  (M_j)_{kl} = [U_k × V_l + U_l × V_k]_j,

and set τ(n) = Σ_j n_j M_j. For unit n, the Wootters values λ_1 ≥ λ_2 ≥ … of σ_{n⊥} are the singular values of τ(n). Hence

  h(n) = (λ_1 − λ_2 − λ_3 − λ_4)_+²  of the linear pencil n ↦ τ(n).

*Proof.*
1. Let f_1, f_2 be an orthonormal basis of n^⊥. The compressed vectors have B'-coordinates f_i†U_k and f_i†V_k.
2. Wootters' matrix is τ_{kl} = w_k'^T(σ_y⊗σ_y)w_l' = −[ε(f†U_k, f†V_l) + ε(f†U_l, f†V_k)], with ε(x,y) = x_0y_1 − x_1y_0.
3. By Binet–Cauchy, ε(f†x, f†y) = (f̄_1 × f̄_2)·(x × y).
4. f̄_1 × f̄_2 is bilinear-orthogonal to f̄_1 and f̄_2, so it is Hermitian-orthogonal to f_1 and f_2. It is therefore a unimodular multiple of n.
5. So τ_{kl} = (phase)·n·(U_k×V_l + U_l×V_k), and the phase does not change singular values. ∎

The same formula, with det(n, x, y) in place of n·(x × y), shows that the compression enters only through the linear form n. Here P_{n⊥} = I − nn† drops out because det(n, n, ·) = 0.

[Step T: the singular values of n·M agree with Wootters' λ of σ_{n⊥} to 2·10⁻¹⁵, and h(n) agrees with the direct computation.]

**Consequences.**
- h is the square of a difference of convex functions of n (λ_1 is convex, Σ_{i≤4}λ_i is convex). It is neither convex nor concave along great circles; see RESULTS §2.
- For pure y (r = 1), τ(n) = n·m(y) is a scalar, so h_y(n) = |n·m(y)|² is a rank-one Hermitian form.

---

## Lemma B (pure-state identities) — PROVED

For pure y ∈ C²⊗C³ with coefficient matrix Y (2×3), let m(y) ∈ C³ have components m_j = y^T(ε_L⊗ε_{e_j})y, i.e. m(y) is the 1×1 τ of y. Then:

  (i) C(P_{n⊥}y) = |n·m(y)| for unit n;
  (ii) ‖m(y)‖ = C(y) = 2√det(YY†).

*Proof.*
- (i) is Lemma T with r = 1, together with Wootters' formula for pure states, C(φ) = |φ^T(σ_y⊗σ_y)φ|.
- (ii) m_j = ±2·det Y_{π_j}, where π_j is the plane not containing j. Cauchy–Binet gives Σ_π|det Y_π|² = det(YY†). ∎

[Step B: errors 8·10⁻¹⁵ and 2·10⁻¹⁴.]

---

## Lemma FC (frame Chen–Albeverio–Fei bound) — PROVED

Take any decomposition σ = Σ_k y_ky_k† and any rank-one POVM {w_j e_je_j†} on B (Σ_j w_j e_je_j† = I, ‖e_j‖ = 1). Then

  Σ_j w_j h(e_j) ≤ (Σ_k C(y_k))².

Hence **Σ_j w_j h(e_j) ≤ C_roof(σ)²** for every rank-one POVM. In particular:
- Σ_c h(e_c) ≤ C_roof(σ)² (the CAF bound) in every orthonormal basis;
- the quantity sup_POVM Σ_j w_j h(e_j) in conjecture (Q) is at most C_roof(σ)².

Explicitly, H = Σ_k m̄_k m_k^T/q_k with q_k = ‖m_k‖/Σ_l‖m_l‖ is a Hermitian quadratic majorant: h(n) ≤ n†Hn for all unit n, and Tr H = (Σ_k C(y_k))².

*Proof.* Write m_k = m(y_k).
1. **Roof step.** {P_{n⊥}y_k} is a decomposition of σ_{n⊥}, and Wootters' C is the convex roof of the pure-state concurrence. By Lemma B(i), C(σ_{n⊥}) ≤ Σ_k C(P_{n⊥}y_k) = Σ_k |n·m_k|. [Step R: max of LHS − RHS is −3.9·10⁻³ over 300 random decompositions.]
2. **Cauchy–Schwarz.** For weights q_k > 0 with Σq_k = 1 (drop k with m_k = 0), h(n) ≤ (Σ_k|n·m_k|)² ≤ Σ_k |n·m_k|²/q_k. The right side is a Hermitian form in n.
3. **Frame average.** Σ_j w_j |e_j·m|² = m^T(Σ_j w_j e_je_j†)m̄ = ‖m‖², so Σ_j w_j h(e_j) ≤ Σ_k ‖m_k‖²/q_k.
4. **Optimise the weights.** With q_k ∝ ‖m_k‖ the bound becomes (Σ_k‖m_k‖)² = (Σ_k C(y_k))², by Lemma B(ii). ∎

[Step L2: max of Σ_j w_jh(e_j) − (Σ_kC(y_k))² is −0.068 over random POVMs and decompositions. The frame trace of the majorant equals (ΣC)² to 4·10⁻¹⁶.]

### Corollary (reduction) — PROVED

Consider the following conjecture.

  **(OV3)** C_roof(σ)² ≤ V(σ) for every σ on C²⊗C³.

(OV3) implies conjecture (Q), and (Q) implies (⋆). With a purification ψ on L⊗B⊗C and Trσ = 1, (OV3) reads

  C_roof(ρ_LB)² + τ_roof(ρ_LC) ≤ τ(ψ_{L|BC}).

This is the qutrit-B version of the Osborne–Verstraete lemma: for qubit B, C_roof is Wootters' C and (OV3) is CCKW B2.

---

## Proposition OV≤2 ((OV3) for rank ≤ 2, any d) — PROVED

If rank σ ≤ 2 (σ on C²⊗C^d, d arbitrary), then C_roof(σ)² ≤ V(σ).

*Proof.* Normalise Trσ = 1 and purify with C = C², so ρ_LC is a two-qubit state.
1. Jensen gives C_roof(ρ_LB)² ≤ τ_roof(ρ_LB).
2. B2 (OV) with the qubit C in the role of B gives C(ρ_LC)² ≤ T − τ_roof(ρ_LB). B1 holds for any dimensions.
3. For two qubits, τ_roof = C² (Wootters: there is an optimal decomposition with equal concurrences).
4. Hence C_roof(ρ_LB)² ≤ T − C(ρ_LC)² = T − τ_roof(ρ_LC) = V(σ). ∎

Combined with Lemma FC, this re-proves Prop. 1 of agentSTAR in the stronger form sup_POVM Σw h ≤ C_roof² ≤ V.

[Step OV2: C_roof,found² − (T − C(ρ_LC)²) ≤ −0.088. The optimised V agrees with the closed form T − C(ρ_LC)² to 1.6·10⁻⁷.]

**Prop-2 family.** If σ is supported on L⊗F with dim F = 2, then every decomposition lives in L⊗F, so C_roof(σ) = C(σ_F). Also V(σ) = V(σ_F) (agentSTAR Prop. 2, step 3). So (OV3) is OV itself there.

---

## Proposition P3₀ (the Prop-3 bound is flat on pure states) — PROVED

Let P3(n) = h(n)/(1 − p(n)) + V₂(n), the lower bound on V from agentSTAR Prop. 3. For Trσ = 1 it can be rewritten as

  P3(n) = T − t(n) − [T(σ_{n⊥}) − h(n)]/(1 − p(n)),

where t(n) = 4det X(n)/p(n) is the tangle of the steered state at n, and T(σ_{n⊥}) = 4det ρ_L(σ_{n⊥}).

*Proof of the rewriting.*
1. V₂(n) = Σ_o|s_o|²/p_o − |s|² = T − Σ_o 4det X_o/p_o.
2. The I − nn† branch has X = ρ_L(σ_{n⊥}). ∎

**For pure σ, P3(n) = T for every n with p(n) < 1:**
- X(n) has rank 1, so t(n) = 0;
- σ_{n⊥} is pure, so T(σ_{n⊥}) = C(σ_{n⊥})² = h(n).

[Step P3: error 10⁻¹⁵.] So near pure states the maximiser of P3 is fixed only by first-order terms. This explains why it lies far from the kernel direction of ρ_B (RESULTS §3).

**Prop-2 family.** For σ on L⊗F, P3(F^⊥) = C(σ_F)² = Σ_ch(e_c), and P3(f) = V₂(f) for f ∈ F. Hence sup_n P3 ≥ V(σ_F) = V(σ), so sup_n P3 = V there.

[Numerical: t_p3F.py, supP3 = V_q(σ_F) to 10⁻⁹ on generic and W-class σ_F.]

So conjecture (P3*) (RESULTS §1) is tight exactly where (⋆) is tight on this family: on the OV-tight σ_F.

---

## Lemma N3 (rank-3 normal form) — PROVED (structure only)

A generic pure ψ ∈ C²⊗C³⊗C³ (rank σ = 3) is SLOCC-diagonalisable (Kronecker form of a generic 3×3 pencil):

  ψ = Σ_{i=1}^{3} a_i⊗b_i⊗c_i,

with b_i a basis of B and c_i a basis of C.

Hence range(σ) = span{a_i⊗b_i} is spanned by three product vectors, and so is range(ρ_LC) = span{a_i⊗c_i}, with the same a_i. In this form

  τ(n) = cᵀ D(n) c,  D_ii = 0,  D_ij = det(a_i,a_j)·det(n,b_i,b_j),

where c is the 3×3 matrix with rows c_i. If the b_i are orthonormal (the coordinate basis), then:
- C_π = 2|det(a_i,a_j)|·|⟨c_i,c_j⟩| for π = {i,j};
- ρ_LC is separable, so V = T;
- (⋆) follows termwise from |⟨c_i,c_j⟩|² ≤ ‖c_i‖²‖c_j‖², since T = 4Σ_{i<j}‖c_i‖²‖c_j‖²|det(a_i,a_j)|².

[Step N3: relative error 8·10⁻¹⁶ and 2·10⁻¹⁴.]

---

## Summary of what is proved

- Lemma T: h is the Wootters functional of a linear pencil n ↦ n·M.
- Lemma FC: Σ_j w_j h(e_j) ≤ C_roof(σ)² for every rank-one POVM. So **(OV3) ⇒ (Q) ⇒ (⋆)**.
- (OV3) holds for rank ≤ 2 (any d) and for the Prop-2 family.
- P3 ≡ T on pure states. On the Prop-2 family, sup P3 = V.
- The rank-3 normal form, and (⋆) for the trivial "classical-B" rank-3 family.

(⋆) in the triangle case, (OV3), and (P3*) remain open. See RESULTS.md for the numerical status.
