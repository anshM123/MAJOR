# Agent STAR: the finite 2⊗3 lemma (⋆): results

Labels:
- **PROVED** means written out in PROOF.md, with every step checked numerically (proofchk.py → proofchk.out).
- **NUMERICAL** means search or adversarial optimisation only.
- **CONJECTURE** means open.
- **REFUTED (num.)** means a saved state violates the statement and a dense re-check confirms it.

Target (⋆), for σ on C²_L⊗C³_B with a fixed basis of B:

  Σ_π C(ρ^π)² ≤ V(σ) = 4detρ_L − τ_roof(ρ_LC).

The definitions are those of agentCCKW.

## Verdict

**(⋆) is not proved in general.** It stays a CONJECTURE, but numerics support it well: no violation in any search, including the new near-pure searches (min normalised gap > 0).

It is proved in every case except the "frustrated triangle", where all three plane compressions are entangled. Two natural proof routes are now numerically refuted:
- two-outcome measurements;
- all branchings into coordinate-plane qubits, even with exact branch V and the between term.

## 1. Proved results (PROOF.md)

| result | statement | proof idea |
|---|---|---|
| Identity | T = F_B + F_C for every rank. Hence (⋆) ⇔ τ_roof(ρ_LC) ≤ F_C + Σ_π[Trρ^πρ̃^π − C(ρ^π)²] | Theorem A bookkeeping with C as second site |
| **Prop. 1** | (⋆) holds if rank σ ≤ 2 | Theorem A with C = C²; Wootters gives τ_roof(ρ_LC) = C(ρ_LC)² |
| **Prop. 2** | (⋆) holds if σ is supported on L⊗F, dim F = 2, F any subspace. Then ΣC² = C(σ_F)², with equality in (⋆) for OV-tight σ_F | B4 filters, Cauchy–Binet Σ\|detΦ_π\|² = 1, V(σ) = V(σ_F), then OV |
| Lemma K | C((I⊗K)σ(I⊗K)†) = √det(KK†)·C(σ_{n⊥}), with n = ker K | any rank-2 branch sees only h(n) := C(σ_{n⊥})². The LHS of (⋆) is Σ_c h(e_c) |
| **Prop. 3** | V ≥ h(e)/(1−p(e)) + V₂(e) for every direction e | branching {e^⊥, e} + OV |
| **Thm F (forest, any d)** | Σ_{π∈𝓕} C(ρ^π)² ≤ V for every forest 𝓕 of planes. So (⋆) holds whenever the entangled-plane graph is a forest; at d = 3, whenever **some plane has C_π = 0**. In general **ΣC² − min_πC_π² ≤ V** | B3 + OV with tree weights x_{π,a} = M_B/(M_𝒯 − m_a), where M_B is the mass of the far side. Then m_a/x_b + m_b/x_a ≤ M_𝒯 ≤ 1, so there is no 4/3 loss on trees |
| **Prop. L** | V is invariant under σ → σ + ½(δ·σ⃗_L)⊗ρ_B, and ΣC² is convex along this shift. **WLOG σ is singular** (rank ≤ 5) | variance is translation invariant; all boundary points of the admissible slice are extreme |

Together with CCKW Theorem B:

  ΣC² ≤ min{ (4/3)V, V + min_π C_π² }.

**Open case:** σ singular, rank 3–5, and all three C_π > 0. At d = 3 the only obstruction for diagonal plane instruments is the 3-cycle of planes.

## 2. Numerical findings

| statement | result | files |
|---|---|---|
| **Two-outcome projective measurements suffice** (CCKW conjectured this) | **REFUTED (num.)**. A near-pure rank-3 state has ΣC² = 0.195753 > max_e V₂ = 0.195190: a 36⁴ grid over CP² plus BFGS refinement gives the gap 5.6·10⁻⁴. Orthonormal-basis measurements still suffice: V₃ = 0.196535 ≥ ΣC², and V = 0.196598. | twoout_counter.npy, chk_v2grid.py, chk_state.py → twoout_counter.out; found by adv_np.py |
| (⋆_A): branch-wise OV on diagonal plane filters with optimised weights x **plus** the between term | **REFUTED (num.)**. ΣC² = 0.150034 > V_A = 0.137696 (ratio 1.09), while V = 0.4267 | starA_counter.npy, chk_A.py → starA_counter.out; advA.py → advA_*.out |
| (⋆_plane): ΣC² ≤ V_plane = sup over POVMs whose elements lie in coordinate planes. This is exact qubit V per plane branch (closed form) plus the between term, with x optimised | **REFUTED (num.)**. ΣC² = 0.898582 > V_plane = 0.898243 (dense grid plus refinement, gap 3.4·10⁻⁴), while V = 0.9368. Any proof must use POVM elements **outside the coordinate planes**. | plane_counter.npy, chk_P.py → plane_counter.out; advP.py → advP_*.out |
| (⋆) near pure states: adversarial min of (V − ΣC²)/(εT) at σ = (1−ε)ψψ† + εΔ, with V over 9-outcome rank-1 POVMs | min **+0.0043** (r = 3) and +0.019 (r = 4); no violation. The near-tight states are close to the tight family of Prop. 2 (B-support nearly 2-dimensional). | adv_npT.py → npT_r3.out, npT_r4.out; adv_np3.py |
| (Q), a basis-free strengthening: Σ_k w_k h(e_k) ≤ V for every rank-1 POVM {w_k e_ke_k†}. Equivalently, h has a quadratic majorant e†He with Tr H ≤ V | holds on all ~30 states tested, both adversarial and random. Sometimes the POVM supremum exceeds the basis supremum, by up to 2%, but it stays ≤ V. **CONJECTURE** | t_quad.py, t_quad2.py |
| (⋆_plane) and (⋆_A) on OV-tight states embedded in a generic F | equality, V_A = V_plane = ΣC² | t_embW.py |

## 3. What the results say about a proof

1. **Plane branchings cannot work.**
   - Lemma K: any rank-2 branch sees only h at its kernel direction.
   - Plane-element POVMs are exactly the diagonal plane instruments (Σ_πA_π = I forces A_π diagonal).
   - Even with the exact branch V and the optimal between term, they fail ((⋆_plane) refuted).
   - So a proof of (⋆) must use POVM elements that mix all three basis vectors. Equivalently, it must control h at non-basis directions, which the plane data do not determine.
2. **Two outcomes are not enough**, but orthonormal bases appear to be (V₃ ≥ ΣC² in every test).
3. **The hard regime is near-pure, all three planes entangled, close to the Prop. 2 equality family.**
   - The first-order (ε) version is a well-posed finite problem: a pure X ∈ C^{2×3} plus perturbation D_c.
   - Write S^{0c} for the C-plane {0,c} matrices of ρ_LC, Schur_π for the Schur complement of τ^π, and g for the first-order tangle of a POVM element.
   - Expanding gives T − ΣC² = Σ_c‖S^{0c}‖² + 2Σ_π|t_π|‖Schur_π‖_* + O(ε^{3/2}), and τ_roof = min_POVM Σ g(e_k) + O(ε²).
   - This may be a tractable next target. It is not written up as proved.
4. **Suggested next routes.**
   - (a) Prove (Q) or (⋆) for orthonormal-basis measurements (V₃). Use a basis adapted to ker X or ρ_B, mixing all three coordinates.
   - (b) Prove the first-order near-pure inequality.
   - (c) Combine Prop. L with an extremal argument over a larger V-preserving family (OV's route: V depends only on (ρ_B, ℓ mod shifts)).

## Files (run `python3 -I <script>` from lemma/agentSTAR/)

- **Helpers.** slib.py (numpy: τ^π, C, V₂, compressions), tl.py (torch), vplane.py (closed-form qubit V, V_coarse, V_plane), vplaneA.py (V_A).
- **Proof checks.** proofchk.py → proofchk.out.
- **Counterexamples** (all < 1 KB):
  - twoout_counter.npy (two-outcome)
  - starA_counter.npy (⋆_A)
  - plane_counter.npy (⋆_plane)
  - Re-check scripts: chk_v2grid.py, chk_state.py, chk_A.py, chk_P.py. Saved states are Ψ arrays of shape (2,3,r), with σ = sigma(Ψ).
- **Adversarial searches.**
  - adv_np.py: two-outcome, near pure.
  - adv_np3.py, adv_npT.py: K-outcome POVM, near pure, normalised gap.
  - advA.py: (⋆_A).
  - advP.py: (⋆_plane).
  - Outputs are in *.out.
- **Exploration.** t_ident.py, t_ovsub.py, t_nearpure.py, t_quad.py, t_quad2.py, t_embW.py, t_vq.py, t_advP_consistency.py, insp.py.
