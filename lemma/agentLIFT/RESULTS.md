# Agent LIFT: results

**Status in one line.** The general inductive step AH_{n−1} ⇒ AH_n for arbitrary anchors is **not** proved. Two new liftings remove the product-anchor assumption in two different directions:

- **Orthogonal-site lifting.** Anchors entangled across every cut, needing only AH_{n−1} and H_{n−1}.
- **Spectator lifting.** Arbitrary anchors on the active block, needing a mixed strengthening AMAH.

Together they give a new unconditional class of entangled anchors for which AH holds at every n. The obstruction that remains is pinned down to a single local configuration: one site where the anchors' supports overlap but do not coincide. Five natural ways around it are refuted with explicit numbers.

Full proofs are in PROOF.md. Labels: **PROVED**, **NUMERICAL**, **CONJECTURE**, **REFUTED**.

## 1. Main results

### Theorem B: orthogonal-site lifting (PROVED, given AH_{n−1} and H_{n−1})

**Statement.** Suppose that at some site c the anchors' c-marginals have orthogonal supports: u0 ∈ P⊗H_A and v0 ∈ Q⊗H_A with P ⊥ Q. Then AH_n holds for (u0, u1, v0, v1) for all u1, v1. In normal form, u0 = |0⟩α_0 + |1⟩α_1 and v0 = |2⟩β, with α_0, α_1, β arbitrary (entangled) vectors on the other n − 1 sites.

**What it needs.**

- AH_{n−1}, only for the slice anchors (α_i, β).
- H_{n−1}, for arbitrary frames.
- t ≤ 1/√2.

**Proof idea.**

1. The c-sectors are exact multiples of the others: z_{S∪c} = t·z_S. So the left side equals (1+t)L + t|z_∅|.
2. L is bounded by AH_{n−1} slice by slice, using Minkowski's determinant inequality.
3. The anchor energy is exactly e0 = (1+t)ε0 + t.
4. **New tool, the energy lemma (E\*).** It states e1 ≥ (1+t)ε1 + t(P − Q)². It comes from writing the c-swap part of e1 as Σ‖u_iv_2 − u_2v_i‖²_H and bounding the crossed energies ⟨u_iv_2|Ẽ|u_2v_i⟩ with H_{n−1} applied to the frames (u_i, u_2; v_i, v_2). It is exactly tight at u_2 = 0 = v_0 = v_1.
5. One 2-dimensional Cauchy–Schwarz step finishes the proof.

**Family version.** The same proof gives the family version: AMAH_{n−1} for the slices implies AMAH_n.

**Equivalent hypothesis.** The hypothesis is equivalent to Tr_c(|v0⟩⟨u0|) = 0: the anchor dyad has no identity component at c. That is exactly the component carrying the negative eigenvalue 1 − 2t of the one-site map (PROOF.md §3, Remark). The remaining difficulty of the general step is concentrated in the identity component of Tr_c(|v0⟩⟨u0|).

### Theorem A: spectator lifting with arbitrary block anchors (PROVED, conditional on AMAH_m for the block anchors)

**Statement.** Let u0 = u0'⊗w and v0 = v0'⊗w, where w is a common product on n − m sites and u0', v0' are arbitrary on m sites. Then AMAH_m for (u0', v0') implies AMAH_n, and hence AH_n, for all u1, v1.

**Proof idea.** Use the exact excitation-pattern formula on the spectators, apply AMAH_m to the slices scaled by t^{|x|/2}, use e1 ≥ Σ_{x,y} e_A(u_x, v_y), and finish with one Cauchy–Schwarz step on the D-part.

**AMAH, the mixed hypothesis.** For a family (u^k, v^k):

Σ_k Σ_S |z_S(u0,u^k,v0,v^k)| ≤ t √(Σ_k‖u0∧u^k‖²) √(Σ_k‖v0∧v^k‖²) + √(e0 · Σ_{k,l} e(u^k, v^l)).

With one family member it is AH. The absolute values sit outside the sum over k, while the energy includes all cross pairs.

**Special cases recovered.**

- When the block anchors are orthogonal products, AMAH_m follows from AH_m by the old extreme-point argument. So Theorem A contains the old lifting theorem.
- For m = 1 it reproves the one-mismatch theorem, with no Ptolemy step.

### Theorem 1: AMAH_1 (PROVED, any local dimension)

**Statement.** AMAH holds for all single-site anchors.

**Proof idea.** Write the cross operator as G = |e⟩⟨β| − cP_3, with e ⊥ u0 and β ⊥ v0. Take the trace norm, then apply a mixed Plücker inequality: the Plücker relation slice by slice, combined with Minkowski in ℓ².

### Theorem C: unconditional class, all n (PROVED)

**Statement.** Let 𝒦 be generated from all single-site pairs by two rules:

1. appending common-product sites;
2. the orthogonal-site rule of Theorem B, used while the pair has at most 3 sites (this needs H_2, which is proved through SV_2).

Then AH_n, and indeed AMAH_n, holds for all n, for every frame whose anchors are (a 𝒦-pair) ⊗ (a common product), with u1 and v1 arbitrary.

**Examples, none of them product anchors:**

- u0 = (|0⟩α_0 + |1⟩α_1)⊗p and v0 = |2⟩β⊗p, with α_i, β ∈ C³ arbitrary;
- u0 = X⊗p, with X ∈ span{|0⟩,|1⟩}^{⊗2}⊗C³ arbitrary (for instance a three-site GHZ state on the letters {0,1}), and v0 = |22⟩β⊗p.

**Corollary.** AH_2 holds, unconditionally, for every frame whose anchors are orthogonally supported at one of the two sites. AH_2 in general is still only NUMERICAL.

### Smaller PROVED facts (PROOF.md §0, §4)

- **Inert ancillas.** AH_m and H_m imply the same inequality for vectors carrying an inert ancilla. The proof uses slicing and Minkowski's determinant inequality.
- **Reduction-map form of the sectors.** z_S = (−t)^{|S|}⟨v1|R_S(|v0⟩⟨u0|)|u1⟩, with R the reduction map. Equivalently, z_S = t^{|S|}Q_S(X0, X1) for the Hermitian forms Q_S, which are ≥ 0 on rank one and indefinite in general.
- **Separate concavity in per-site weights.** With per-site weights t_j and a fixed D-coefficient, RHS − LHS is concave in each t_j separately. So the minimum over a box is attained at its vertices, and vertices with t_j = 0 reduce to fewer sites.

## 2. Numerical evidence (NUMERICAL; torch L-BFGS with relative slack and fixed nonzero overlap angles)

| Statement | Sizes tested | Minimum relative slack |
|---|---|---|
| AMAH | n = 1, 2 (K = 2, 3); n = 3 (K = 2, 3) | 0 at n = 1, 2 (tight at boundary or K = 1 points); 0.08 and 0.14 at n = 3 |
| AMAH on killer anchors (Bell, φ⁺φ⁺, block, C_k) | n = 2, 3 | ≥ 0.055 |
| FD (strongest mixed form, depends only on R, S): Σ_S‖S^{1/2}Z_SR^{1/2}‖_1 ≤ RHS | n = 2 | ≈ 0 (tight) |
| FD on killer anchors (Bell, GHZ±, qutrit GHZ, block, C_k, GSCI) | n = 2, 3 | ≥ 0.05 |
| MAH (coherent mixed) | n = 1, 2 | tight, no violation |
| DMAH (both pairs mixed, cross-copy contraction) | n = 1, 2 | tight, no violation |
| Energy lemma (E\*) | \|A\| = 1, 2 | 0 to 10⁻¹⁵ (tight) |
| (E\*) and the Theorem B bound on Bell, GHZ, block, C_k, swapped C_k, product-swap, tilted, GSCI families (all relabelings) | n = 3 | all ≥ 0 |
| Theorem B combined bound | \|A\| = 2, overlap angles 0.5, 1.2, π/2 | 0.0135, 0.046, 0.052 |
| Theorem A chain, step by step on random spectator configurations | (n, m) = (3,1), (3,2), (4,2), (4,3) | every step ≥ 0; pattern formula exact to 10⁻¹⁶ |
| Adversarial AH on the Theorem C class (u0 = X⊗p, v0 = \|22⟩β⊗p) (t_classC.py) | n = 3, 4 | 0.198, 0.242, 0.198 |
| Theorem B identities: LHS = (1+t)L + t\|ab\| and e0 = (1+t)ε0 + t (t_stepB.py) | random | exact to 10⁻¹⁵ |

**AH with per-site weights.** With D-coefficient max_j t_j, the inequality holds (tight) at n = 2 for weights (2/3, 0), (2/3, 1/3), (1/3, 1/3), (2/3, 1) and (1, 1). It fails for (2/3, 2), with relative deficit −0.24. It also fails for (2/3, 1) when the D-coefficient is kept at 2/3 (−0.50).

**No counterexample to AH was found.** The tight points found are boundary points: D = 0, e0e1 = 0, or one-sector Ptolemy-tight factorised points.

## 3. Obstructions (REFUTED, exact or reproducible numbers)

- **O1. Splitting the anchor.**
  - Example: n = 2, u0 = |0⟩⊗(|0⟩+|1⟩)/√2, v0 = (0.6|0⟩ + 0.8|1⟩)⊗|0⟩, and u1 = v1 = v0.
  - Here the true LHS and RHS are both 0. Bounding the spectator part and the orthogonal part of v0 separately gives 0.362 > 0.
  - The pieces cancel exactly. Any argument that applies AH/AMAH to the pieces of a superposed anchor fails, whatever budget split it uses (t_obstr.py).
- **O2. AMAH applied to an orthogonal site.**
  - Example: n = 2, u0 = u1 = |00⟩, v0 = v1 = |11⟩.
  - The true LHS and RHS are both 16/9. AMAH applied to the slices (weights 1, t) gives (1+√t)t + t = 1.8777 > 16/9.
  - An orthogonal site must be treated coherently, as in Theorem B, and not as two slices.
- **O3. Slice-wise AH (or MAH) for a spectator site.**
  - Example: n = 3, u0 = |0⟩|11⟩, v0 = |0⟩|00⟩, u1 = (|000⟩ + |111⟩)/√2, v1 = (|011⟩ + |100⟩)/√2.
  - AH per slice gives the bound 58/27 = 2.14815. The true RHS is 2/3 + 4√11/9 = 2.14072, and the true LHS is 25/27.
  - So the spectator site needs a joint budget, AMAH. This is why the old lifting needed mixed marginals (t_obstr3.py).
- **O4. Extreme points cannot reduce mixed statements to pure ones for non-orthogonal block anchors.**
  - The supremum over decompositions of the mixed LHS is concave in R (merging two decompositions is a decomposition). The RHS is concave too.
  - The old trick, which keeps only the scalars ⟨p|R|p⟩ and ⟨q|S|q⟩, works only because for orthogonal product anchors every Z_S is proportional to one rank-one operator |q⟩⟨p|, so all sectors have the same phase.
  - For general anchors the Z_S = (−t)^{|S|}R_S(|v0⟩⟨u0|) differ. That is the phase-alignment obstruction.
- **O5. Overlap site.**
  - Setting: product-at-c anchors u0 = a⊗α and v0 = b⊗β with 0 < ⟨a,b⟩ = γ < 1. Then z_{S∪c} = t(ζ_N − γζ_I), where ζ_N is the (a,b)-slice term and ζ_I the inert-c term.
  - Splitting it sector-wise as (1−γ)·(orthogonal-type) + γ·(spectator-type) fails:
    - with the ∅-sector also split, by orders of magnitude at degenerate points;
    - with the ∅-sector kept exact, by −0.024%, −1.2% and −5.0% relative at γ = 0.3, 0.7, 0.9 (n = 2).
  - The "AMAH on all three letter-slices" bound also fails, by −5.6% to −1.3% for γ ∈ [0, 0.95]. It holds only at γ = 1 (t_prodc.py, t_convsplit2.py).

## 4. What is left (the single gap)

Every one-site step is now settled in two extreme cases:

| Anchors' supports at the peeled site c | Status |
|---|---|
| Orthogonal | PROVED from AH_{n−1} and H_{n−1} (Theorem B) |
| A common line (spectator) | PROVED from AMAH_{n−1} (Theorem A) |

AMAH itself is **CONJECTURE** for m ≥ 2. It is supported numerically and proved at m = 1.

The gap is a site where the supports overlap without coinciding. Its minimal instance is u0 = a⊗α and v0 = b⊗β with 0 < |⟨a,b⟩| < 1 and (α, β) arbitrary. When (α, β) is a common product, this is the one-mismatch theorem. In the sector picture the gap is the inequality

Σ_{S'≠∅}|ζ_N| + t Σ_{S'}|ζ_N − γζ_I| ≤ t D_U D_V + √(e0e1), with e0 = (1 + t(1−γ²))ε + t(1−γ²).

This inequality must use the phase relation between ζ_N and ζ_I inside each sector: by O5, any sector-wise convex splitting fails. By O1, it must also keep the anchor coherent.

**CONJECTURE (hybrid lemma).** There is an energy lemma interpolating between (E\*) (γ = 0) and the AMAH accounting (γ = 1). In it, the c-swap part of e1 is bounded below via H_{n−1} on crossed frames, exactly as in (E\*). Together with AMAH_{n−1}, this would give the overlap case. Since a general anchor is a coherent superposition over c-letters, the general step would then reduce to AMAH_{n−1} ⇒ AMAH_n.

## 5. Relation to the brief's plan

- **Plan 1 (generalise the mixed-marginal extension).**
  - Done for arbitrary block anchors, via the absolute-mixed hypothesis AMAH (Theorem A).
  - The old (R, S)-only extreme-point reduction provably cannot handle non-orthogonal block anchors (O4).
  - AMAH is proved for one site (Theorem 1) and preserved by both liftings.
- **Plan 2 (one-site induction with the cut expansion).**
  - Theorem B closes the one-site step (TC) whenever the anchors are orthogonally supported at the peeled site. This includes anchors entangled across that site.
  - The new ingredient is the energy lemma (E\*). It applies H_{n−1} to the crossed frames (u_i, u_2; v_i, v_2) that sit inside the c-swap part of e1. This is how the diagonal energy is moved across slices, which the brief identified as necessary.
- **Plan 3 (killer families).** Every intermediate inequality used in Theorems A and B was run on the Bell frame, GHZ±, qutrit GHZ, GSCI, C_k, the block family, the product-swap family and tilted spectators. All pass. The refuted alternatives O1–O5 are listed with their failing examples.

## 6. Files (all in lemma/agentLIFT/; run with python3 -I from this folder)

- **Evaluators.** ahcore.py (numpy) and aht.py (torch, autograd).
- **Killer families.** killers.py (anchors) and t_killers_orth.py (structured families).
- **Theorem B.** t_orthc.py and t_orthc2.py (combined bound), t_estar.py and t_estar2.py (energy lemma), t_osl_amah.py (family version), t_stepB.py (identities), t_classC.py (Theorem C class).
- **Theorem A.** t_liftchain.py (step-by-step chain), t_lift1.py.
- **AMAH and other mixed forms.** t_amah*.py, t_fd*.py, t_fdk.py, t_mah*.py, t_dmah.py.
- **Theorem 1.** t_i1.py and t_i1adv.py.
- **Obstructions.** t_obstr.py, t_obstr3.py, t_prodc.py, t_convsplit*.py, t_split.py.
- **Per-site weights.** t_tvec.py.
- **Saved run logs.** amah_runs.out, bg_runs2.out, fdk_runs.out, orthc_runs.out.
