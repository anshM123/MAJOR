# Agent STAR: proofs (partial results towards (⋆))

The setting and tools are those of lemma/agentCCKW/PROOF.md:
- σ ≥ 0 on L⊗B with L = C², B = C^d (d = 3 unless stated), and a fixed orthonormal basis of B.
- Planes are π = {a,b}. The compression ρ^π = (I⊗P_π)σ(I⊗P_π) is a 2⊗2 matrix, and C is Wootters' concurrence (degree-1 homogeneous).
- m_a = ⟨a|ρ_B|a⟩, with ρ_B = Tr_L σ.
- V(σ) = Trσ · sup_POVM Σ_k |s_k|²/p_k − |s|², which is degree-2 homogeneous. For Trσ = 1, V = 4detρ_L − τ_roof(ρ_LC) (CCKW B1).
- Tools used, all proved in CCKW:
  - **B2 (OV):** C(σ)² ≤ V(σ) for qubit B.
  - **B3 (branching):** V(σ) ≥ Σ_o (Trσ/Trσ_o) V(σ_o) for σ_o = (I⊗K_o)σ(I⊗K_o)†, ΣK_o†K_o = I. The K_o may have any output dimension.
  - **B4 (filters):** C((I⊗D)σ(I⊗D)†) = |det D|·C(σ) for 2×2 matrices D.

Target **(⋆)**: Σ_π C(ρ^π)² ≤ V(σ) for d = 3. This is **not proved** here. Below are the special cases and reductions that are proved.

Every step is checked numerically by `proofchk.py`, with output in `proofchk.out`. Run `python3 -I proofchk.py` from this directory. The check steps are named in brackets.

---

## 0. Notation for the purification

Take a purification Ψ of σ on L⊗B⊗C (r = dim C = rank σ). Write F_B = Σ_{π⊂B} Tr(ρ^π ρ̃^π), and F_C for the same sum over the C-planes of ρ_LC (in any basis of C).

**Identity (Theorem A bookkeeping).** T := 4detρ_L = F_B + F_C. This holds for every r, and F_B and F_C do not depend on the bases. [Step I: error 5·10⁻¹⁶ over 200 states.]

**Corollary (exact reformulation).** Using V = T − τ_roof(ρ_LC), (⋆) is equivalent to

  τ_roof(ρ_LC) ≤ F_C + Σ_π [Tr(ρ^πρ̃^π) − C(ρ^π)²].

The bracket is the "plane slack" Σλ_i² − (λ₁−λ₂−λ₃−λ₄)₊² ≥ 0. The decoupled bound τ_roof ≤ F_C is false in general (CCKW §3), so the plane slack is needed.

---

## Proposition 1 (rank σ ≤ 2) — PROVED

If rank σ ≤ 2, then Σ_π C(ρ^π)² ≤ V(σ).

*Proof.*
1. The purification can be chosen with C = C². Then ρ_LC is a two-qubit state.
2. By Wootters, τ_roof(ρ_LC) = C(ρ_LC)².
3. Apply Theorem A of CCKW to the pure state on L⊗B⊗C (sites B and C, n = 2): Σ_{π⊂B} C(ρ^π_{LB})² + C(ρ_LC)² ≤ T.
4. By B1, T − C(ρ_LC)² = T − τ_roof(ρ_LC) = V(σ). ∎

Equivalently, at r = 2 both decoupled bounds hold: ΣC² ≤ F_B, and C(ρ_LC)² = (μ₁−μ₂−μ₃)₊² ≤ Σμ_i² = F_C.

[Step P1: max(ΣC² − F_B) = −0.088 and max(C_LC² − F_C) = −0.087 over r = 2 states. Step P1b: T − C_LC² agrees with the optimised V to 4·10⁻⁸.]

---

## Proposition 2 (σ supported on L⊗F, dim F = 2, F arbitrary) — PROVED

Let Φ: C² → B be an isometry onto F, and let σ = (I⊗Φ)σ_F(I⊗Φ)†. Then Σ_π C(ρ^π)² = C(σ_F)² ≤ V(σ).

*Proof.*
1. **Each plane is a filter of σ_F.** ρ^π = (I⊗P_πΦ)σ_F(I⊗P_πΦ)†, and P_πΦ is the 2×2 minor Φ_π of Φ on rows π. By B4, C(ρ^π) = |det Φ_π|·C(σ_F).
2. **Cauchy–Binet.** Σ_π |det Φ_π|² = det(Φ†Φ) = 1, so Σ_π C(ρ^π)² = C(σ_F)².
3. **Restriction.** A POVM {E_k} on B restricts to the POVM {Φ†E_kΦ} on F, with the same statistics. Conversely, a POVM on F extends to B by adding I − ΦΦ†. Hence V(σ) = V(σ_F).
4. **OV.** B2 gives C(σ_F)² ≤ V(σ_F). ∎

[Step P2: |ΣC² − C(σ_F)²| ≤ 2·10⁻¹⁵ and |Σ|detΦ_π|² − 1| ≤ 10⁻¹⁵ over 100 states. OV slack min −9·10⁻¹⁴, which is rounding.]

Equality holds in (⋆) for all OV-tight σ_F (W-class two-qubit marginals) embedded in any F. So (⋆) is tight on a positive-dimensional family that is generically not aligned with the planes (see t_embW.py).

---

## Lemma K (kernel formula) — PROVED

For any rank-2 K: C³ → C² with kernel spanned by n:

  C((I⊗K)σ(I⊗K)†) = √det(KK†) · C(σ_{n⊥}),

where σ_{n⊥} is the compression of σ to n^⊥.

*Proof.* Write K = GΦ†, with Φ an isometry onto n^⊥ and G = KΦ a 2×2 matrix. Then apply B4, using |det G|² = det(KK†). ∎ [Step K: error 3·10⁻¹⁴.]

**Consequence.** Define h(e) := C(σ_{e⊥})². For an orthonormal basis, the LHS of (⋆) is Σ_c h(e_c), because ρ^{π} is the compression to e_c^⊥ for the vertex c ∉ π. Any rank-2 branch of any instrument sees σ only through the value of h at its kernel direction.

---

## Proposition 3 (single-direction bound) — PROVED

For every unit e ∈ C³, with p(e) = ⟨e|ρ_B|e⟩ (Trσ = 1):

  V(σ) ≥ h(e)/(1 − p(e)) + V₂(e) ≥ h(e),

where V₂(e) is the variance of the two-outcome measurement {ee†, I − ee†}.

*Proof.*
1. Apply B3 with K₁ = projection onto e^⊥ (into C²) and K₂ = ⟨e| (into C¹), and keep the between term, which equals V₂(e). The branch-2 state is 1-dimensional on B, so its V is 0.
2. Apply B2 to branch 1. ∎

[Step S: min slack +0.19 against optimised V.]

In particular, (⋆) holds whenever at most one plane has C_π > 0. This is a special case of Theorem F.

---

## Theorem F (forest theorem, any d) — PROVED

Let B = C^d with a fixed basis, and let 𝓕 be any set of planes that forms a forest, viewed as a graph on the basis vectors. Then

  Σ_{π∈𝓕} C(ρ^π)² ≤ V(σ).

In particular:
- (⋆) holds whenever the graph of entangled planes {π : C(ρ^π) > 0} is a forest.
- For d = 3, (⋆) holds whenever at least one plane is unentangled, and in general

  **Σ_π C(ρ^π)² − min_π C(ρ^π)² ≤ V(σ).**

*Proof.* Normalise Trσ = 1.

1. **Restrict to the masses that matter.** Each tree component 𝒯 of 𝓕 has mass M_𝒯 = Σ_{a∈𝒯} m_a ≤ 1. Discard edges with m_a m_b = 0: there ρ^π is a product, so C_π = 0.
2. **Weights.** Removing an edge π = {a,b} of 𝒯 splits 𝒯 into A ∋ a and B ∋ b, with masses M_A + M_B = M_𝒯. Set

     x_{π,a} = M_B/(M_𝒯 − m_a),  x_{π,b} = M_A/(M_𝒯 − m_b).

3. **Vertex sums.** The subtrees hanging off a partition 𝒯∖{a}, so Σ_{π∋a, π∈𝓕} x_{π,a} = (M_𝒯 − m_a)/(M_𝒯 − m_a) = 1 for every non-isolated vertex a.
4. **Kraus operators.** Take K_π = √x_{π,a}|0⟩⟨a| + √x_{π,b}|1⟩⟨b| for π ∈ 𝓕, and K_a = ⟨a| (into C¹) for isolated vertices. Then Σ K†K = I.
5. **Edge bound.** Write M_A = m_a + α and M_B = m_b + β, so M_𝒯 = m_a + m_b + α + β. Then

     m_a/x_{π,b} + m_b/x_{π,a} = m_a(M_A+β)/M_A + m_b(M_B+α)/M_B = m_a + m_b + m_aβ/M_A + m_bα/M_B ≤ m_a + m_b + α + β = M_𝒯 ≤ 1.

6. **Branching.** By B3, then B2 per branch, then B4 (C(σ_π)² = x_{π,a}x_{π,b}C_π² and Trσ_π = x_{π,a}m_a + x_{π,b}m_b):

     V(σ) ≥ Σ_{π∈𝓕} V(σ_π)/Trσ_π ≥ Σ_{π∈𝓕} C_π²/(m_a/x_{π,b} + m_b/x_{π,a}) ≥ Σ_{π∈𝓕} C_π².

7. **The d = 3 corollary.** The two planes with the largest C form a path. ∎

Checks:
- Step F1: 3000 random forests with d = 3…7 give vertex sums 1 (error ≤ 10⁻⁷, from cancellation at tiny masses) and max[m_a/x_b + m_b/x_a − 1] = 4·10⁻¹⁶.
- Step F2: the whole chain at d = 3, with every inequality non-negative up to 10⁻¹³ and ΣK†K = I to 6·10⁻¹⁶.
- Step F3: V − (ΣC² − minC²) ≥ +0.23 on random states.

**Remarks.**
- The triangle is the only obstruction at d = 3. For a 3-cycle, no diagonal weights make all three c_π ≥ 1. The best common value is 3/4, at m = (⅓,⅓,⅓) (CCKW kappa analysis), which is Theorem B's 4/3.
- For general d, Theorem F gives V ≥ (maximum-weight spanning tree of K_d with weights C_π²).

---

## Proposition L (shift invariance; reduction to singular σ) — PROVED

For δ ∈ R³, put σ_δ = σ + ½(δ·σ⃗)⊗ρ_B, where the Pauli matrices act on L. Then V(σ_δ) = V(σ) whenever σ_δ ≥ 0, while Σ_π C(ρ_δ^π)² is convex in δ. Hence it suffices to prove (⋆) for singular σ (rank ≤ 5).

*Proof.*
1. **Statistics.** For a POVM element E on B, p_δ(E) = p(E) and s_δ(E) = s(E) + δp(E).
2. **Invariance.** Σ_k|s_k + δp_k|²/p_k − |s + δ|² = Σ_k|s_k|²/p_k − |s|², using Σp_k = 1 and Σs_k = s.
3. **Convexity.** σ_δ is affine in δ, and C_π is convex and non-negative, so Σ_πC_π² is convex in δ.
4. **Extreme points.** The admissible set {δ : σ_δ ≥ 0} is compact and convex. For ρ_B of full rank and δ ≠ 0, (δ·σ⃗)⊗ρ_B is invertible. So the perturbation cannot vanish on ker σ_δ, and every boundary point is extreme. The maximum of the convex LHS over the set is therefore attained where σ_δ is singular.
5. **Singular ρ_B.** If ρ_B is singular, σ is supported on L⊗F with dim F ≤ 2, which is Proposition 2. ∎

[Step L: V(σ_δ) − V(σ) ∈ [−4·10⁻⁸, 10⁻⁸] with optimised V. Midpoint-concavity defect of ΣC² ≤ 5·10⁻¹⁶.]

---

## Summary of what is proved

- (⋆) holds if rank σ ≤ 2, if σ lives on L⊗(2-dim subspace), or if some plane has C_π = 0.
- In general, ΣC² ≤ min{(4/3)V, V + min_π C_π²}.
- The open case is σ singular (WLOG), of rank 3 to 5, with all three plane compressions entangled.
