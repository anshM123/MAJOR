# Agent CCKW: compressed CKW (cCKW): results

Labels: **PROVED** means written out in PROOF.md, with every step checked numerically. **NUMERICAL** means adversarial or random search only. **CONJECTURE** means unproved. **REFUTED (num.)** means numerically false. Those refutations rely on optimised tangle roofs, which are upper bounds, so they are strong evidence but not certificates.

Target (cCKW): Σ_j Σ_{π⊂B_j} C(ρ^π_{jL})² ≤ 4 det ρ_L for ψ on L⊗(C³)^{⊗n}, with a fixed basis at each site.

## Verdict

cCKW is **not fully proved**. What is proved:

1. **PROVED: cCKW at n = 2, exactly, for any local dimensions** (PROOF.md, Theorem A). The proof takes two lines:
   - Decompose Θ = u∧v ∈ Λ²(B₁⊗B₂) = (Λ²B₁⊗S²B₂) ⊕ (S²B₁⊗Λ²B₂).
   - The site-j plane sum of Tr(ρ^πρ̃^π) equals 2‖component antisymmetric at j‖². The two components add up exactly to 4det ρ_L. Then use C ≤ λ₁.
   - This is Ou–Fan–Fei's tripartite Theorem 3 (PRA 78, 012311 (2008)).
2. **PROVED: cCKW for all n up to a constant 4/3:** Σ_jΣ_πC² ≤ (4/3)·4det ρ_L (Theorem B). For local dimension d the constant is 2(d−1)/d; d = 2 recovers Osborne–Verstraete. The old Kraus reduction lost a factor 4. The proof is a one-step lemma Σ_πC(ρ^π)² ≤ (4/3)·[4detρ_L − τ_roof(ρ_LC)], obtained from:
   - **an exact steering-variance form** of OV's 2⊗2⊗N lemma: V(σ) := T − τ_roof is a maximal steering variance over B-POVMs;
   - **a branching inequality** V(σ) ≥ Σ_o (Trσ/Trσ_o)V(σ_o). The factor Trσ/Trσ_o ≥ 1 is what the old Kraus reduction missed;
   - **plane filters with weights** x_{ab,a} = m_b + m_a/2, giving the sharp algebraic bound 2u/(2u+v) + 2v/(2v+u) ≤ 4/3.
   - Then OV induction with the tangle roof.
   - Consequence: **G₁ at d = 3 for all n with −(8/3)D_UD_V** instead of −2D_UD_V.
3. **Literature:** for a qubit A, cCKW is exactly the n-party "Corollary 3" of Ou–Fan–Fei 2008 (arXiv:0711.2865). That paper proves only the tripartite case. Its n-party claim has no proof, and the trace argument cannot give it (PROOF.md, end of Theorem A).

**Remaining CONJECTURE.** This one-step lemma would close cCKW for all n by the same induction (B6):

  **(⋆)** for every state ρ on C²_L⊗C³_B: Σ_π C(ρ^π)² ≤ V(ρ) = 4det ρ_L − τ_roof(ρ_LC).

## 1. Numerics for the one-step lemma (⋆) and its strengthenings

| statement | script | result |
|---|---|---|
| (⋆), random states, ranks 1–6 | test1.py | holds; large slack except near pure states (identity at rank 1) |
| (⋆), adversarial ratio Σ C²/V, ranks 6 and 3 | adv1.py (adv1_3Ar*.out) | max 0.9999, approached only near pure states. **NUMERICAL** |
| (⋆) with V replaced by the best **two-outcome** projective measurement V₂ ≤ V | adv3.py (adv3_2_r*.out) | max ratio 0.99979 (rank 2 and rank 6). **NUMERICAL**. Two-outcome measurements seem to suffice. |
| stronger: Ĉ²_{L\|B} ≤ V, with Ĉ the I-concurrence roof (2⊗3 CKW with a mixed remainder; implies (⋆) by Minkowski) | adv2.py (adv2_3.out) | max ratio 0.9907. **NUMERICAL** |
| qubit B (OV lemma, d = 2) | test1.py, adv1.py | holds (sanity check) |

Tight non-pure cases exist: for example, the marginal of an embedded qubit W state, which has ratio exactly 1.

## 2. Structural facts (PROVED)

- **V = T − τ_roof = max_{POVM on B} [Σ_k |s_k|²/p_k − |s|²].** This is the maximal variance of the steered L-Bloch vectors. It depends only on ρ_{LB}, is monotone under channels on B, and is attained by rank-one POVMs.
- **For qubit B the optimum is a projective two-outcome measurement:**
  V = max_m |(T − abᵀ)m|²/(1 − (b·m)²)
  in the Bloch/correlation notation (a, b, T). The tangle on a 2-dimensional range is a quadratic on the Bloch sphere, so the roof is attained on a chord. So OV's key lemma is equivalent to C²(ρ_AB) ≤ max_m |(T−abᵀ)m|²/(1−(b·m)²).
- **Additivity identity (fixed basis):** Σ_π (in-plane two-outcome variance along the basis) = (three-outcome variance in the basis). This is exact, but the fixed basis is not optimal per plane (it fails on W marginals).
- **Λ² decomposition for general n:** Θ = u∧v splits over subsets S of antisymmetric sites (|S| odd), with T = 2Σ_S‖Θ_S‖². The site-j λ-sum is 2Σ_{S∋j}‖Θ_S‖², so the components with |S| ≥ 3 are overcounted. The λ₂–λ₄ subtraction in C must absorb this. At n = 3 qubits this is the refuted "strengthened CKW" of agentCG3.

## 3. Refuted routes (all REFUTED (num.))

| candidate intermediate | why it would help | result |
|---|---|---|
| Σ_πλ₁(ρ^π)² ≤ V (C replaced by λ₁) | drop the roof subtraction | **false**: 0.28 vs V ≈ 0.14 (adv1.py mode B, verifyD.out) |
| Σ_π(λ₁² − λ₂² − λ₃² − λ₄²)₊ ≤ V (the qubit-OV route via C² ≤ λ₁² − Σλ_i²) | per-plane OV-type bound | **false**: ratio up to 3.6 (adv1.py mode D, verifyD.out) |
| PV: Σ_π t_π G(P_π) ≤ G(I) (sum of per-plane OV bounds ≤ V) | (⋆) from OV per plane | **false**: 0.5859 > V = 0.5781 (pv.py, pv_counter.npy). So any proof must use the slack of the per-plane OV bounds. |
| BT: Σ_πC² ≤ Σ_πV(σ_π)/p_π + between-term, with weights x = ½ or x = √m rules | keep the between term of B3 | **false** by 7·10⁻⁴ (bt.py, btchk.py on adv3_2_2_1.npy) |
| OV-dominance by isometries W: C³ → (C²)^{⊗k}⊗anc, max_W Σ_iC²(ρ_{LB'_i}) ≥ Σ_πC² | (⋆) from OV as a black box | **false** at k = 1, 2: plane filters can activate concurrence that no channel to qubits preserves (wdom.py) |
| decoupled bounds τ_roof(ρ_LC) ≤ 2‖Θ_S‖² (B-symmetric part) | split T as in Theorem A | **false**: it would imply the λ₁-version above (V ≥ Σ_πΣ_iλ_i² ≥ Σ_πλ₁²) |
| phase-random or ±1 ensembles in the ρ_B eigenbasis as decompositions for τ_roof | explicit upper bound on τ_roof | overshoots by 4Σ_{j<k}‖Θ_S[j,k]‖² (algebra), so too weak |

## 4. Recommendations

1. **Prove (⋆) directly.** It is a finite-dimensional 2⊗3 statement, and two-outcome B-measurements appear to suffice numerically. That means Σ_πC(ρ^π)² ≤ max_P |s(P) − p(P)a|²/(p(P)(1−p(P))) over rank-1 projectors P.
   - Natural attack: the Wootters decomposition of each ρ^π, plus a choice of P adapted to the top Takagi vectors of the three τ^π. The three plane problems must share one measurement; the λ-only and per-plane-OV relaxations are false (§3).
2. Theorem B is already enough for any downstream use that tolerates the constant 4/3 (G₁ ≥ −8/3 at d = 3).

## Files (run with `python3 -I <script>` from lemma/agentCCKW/)

- **Helpers.** lib.py, tlib.py: concurrence, compressions, T. roof.py: tangle roof R via POVM optimisation.
- **Proof checks.** proofchk.py → proofchk.out; symchk.py → symchk.out.
- **(⋆) tests.** test1.py; adv1.py (modes A, B, D, ratio) → adv1_3*.out; adv2.py → adv2_*.out; adv3.py → adv3_2_r*.out; vproj.py; verify1.py, verifyD.py → verifyD.out.
- **Refutations.** pv.py, pvchk.py (pv_counter.npy); bt.py, btchk.py; wdom.py.
- **Weight optimisation.** kappa.py, kappa2.py, kappa3.py, kappa4.py.
- **Saved states.** adv*_*.npy (all < 2 KB).
