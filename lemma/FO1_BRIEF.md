# Lemma FO1 (exclusive-click bound): self-contained brief

## Setting
- Work in qutrits, d = 3. Take C to be any complex operator on (ℂ³)^{⊗n} with **rank C ≤ 2**.
- **Site decomposition.** On each site, split M₃ = span{I} ⊕ sl₃, where sl₃ is the set of traceless 3×3 matrices.
  - Tensoring these splittings over the n sites decomposes the operator space into 2^n orthogonal sectors, labelled by S ⊆ [n]: the sector is traceless on the sites in S and proportional to the identity on the sites outside S.
  - W_S(C) is the squared Frobenius norm of C's component in sector S, so Σ_S W_S(C) = ‖C‖²_F.
- **Click picture.** In the click picture (ψ = vec C, measure {Φ_i, I − Φ_i} on each site, Φ_i the normalised maximally entangled projector):
  - P(click set = K) = W_{[n]∖K}(C)/‖C‖²;
  - the Werner score is q_{n,s}(C) = Σ_J (−s)^{|J|}‖Tr_J C‖² = ‖C‖²·E[(1−3s)^{|K|}].

## Statement (FO1)
For every n and every C with rank ≤ 2,

    Σ_{i=1}^n W_{[n]∖{i}}(C) ≤ (2/3)·‖C‖²_F,

i.e. P(exactly one click) ≤ 2/3.

## Equivalent forms
1. **Matrix form.** Take any Z = Σ_i I_{(i)} ⊗ X_i, where X_i acts on the other n−1 sites and is **fully traceless** (traceless on every one of those sites; the identity sits on site i). Then

       s₁(Z)² + s₂(Z)² ≤ (2/3)·‖Z‖²_F,

   where s₁ ≥ s₂ are the two largest singular values of Z. This follows because max over rank-2 C of ‖Π₁C‖²/‖C‖², with Π₁ the projector onto the single-click sectors, equals max_Z (s₁² + s₂²)/‖Z‖².
2. **Slope form.** The slope of t ↦ ⟨vec C|(I − 3tΦ)^{⊗n}|vec C⟩ at the PPT point t = 1/3 is ≥ −2‖C‖².
3. **Witness form.** ⟨ψ|M₁|ψ⟩ ≤ 2/3 for Schmidt-rank-two ψ, where M₁ = Σ_i Φ_i ⊗_{j≠i}(I − Φ_j).
4. **Slice version.** Suppose Tr_J C = 0 for every |J| ≥ 2 (the "single-click slice"). Then FO1 reads Σ_i‖Tr_i C‖² ≤ 2‖C‖², which is exactly q_{n,s}(C) ≥ (1 − 2s)‖C‖² ≥ 0 for s ≤ ½.

## Known facts
- **EP ⟹ FO1.** Write (2/3)I − M₁ = (2/3)(ρ^Γ)^{⊗n} + D, with D = Σ_{|S|≥2}(2/3)(1 − (−½)^{|S|})M_S ⪰ 0. So FO1 follows from the endpoint conjecture.
- **Proved for n ≤ 3**, via the three-copy endpoint theorem. The n = 2 case is the rank-two inequality ‖Tr₁C‖² + ‖Tr₂C‖² ≤ 2‖C‖² + ½|Tr C|² (Bharti–Gajjala–Haug, arXiv:2607.24479, Thm 1.1; Song–Chen, arXiv:2607.23416, Thm 5). Their proofs are the natural template.
- **Numerics.** The maximum is exactly 2/3 for n = 2,…,6.
- **Tight families:**
  - P₂ ⊗ |0…0⟩⟨1…1|, where P₂ is a rank-2 projector on site 1. The click is always at site 1, with probability 2/3.
  - (|W⟩⟨1…1| + |0…0⟩⟨W′|)/√n, with W, W′ W-type states. This lies on the slice and the click is spread uniformly.
- **Dimension dependence.**
  - At (n, d) = (2, 4) the maximum is 2/d = 1/2.
  - FO1 FAILS at d = 5: P₂ ⊗ |u⟩⟨u| gives 0.44 > 2/5.
  - So any proof must use d ≤ 4. The traceless structure of 3×3 matrices has to enter.
- **What fails:**
  - Versions without the rank bound, and trace-norm versions, already fail for a rank-one product at n = 2.
  - At n = 2, (2/3)I − M₁ is not a nonnegative combination of single-copy witnesses ⊗ (I − Φ), of (2/9)I − Φ₁Φ₂, and of the M_S.
  - So there is no naive "sum of local witnesses" proof; two copies already need genuinely two-copy input.

## Why it matters
- FO1 excludes every "delocalised single-click" obstruction to the endgame.
- Any click law with K ≤ 1 has score 1 − (1+r)P₁, with r = 3s − 1. This is ≥ 1/5 at s = 2/5 and ≥ 0 at s = ½ exactly when P₁ ≤ 2/3.
- Note that FO1 is necessary for the endpoint conjecture but not sufficient: multi-click laws need separate input.

## Suggested lines of attack
- **(a) Matrix form plus rank 2.** Write the top-2 singular subspace as a rank-2 projector Π_L on the left and Π_R on the right. Then s₁² + s₂² = ‖Π_L Z Π_R‖². Expand Z = Σ_i I_{(i)} ⊗ X_i and bound the cross terms ⟨I_{(i)}⊗X_i, Π_L(I_{(j)}⊗X_j)Π_R⟩ for i ≠ j. Full tracelessness of X_i kills many of them. Check whether the i ≠ j cross terms vanish after compression, or are bounded by the diagonal ones.
- **(b) One term is trivial; the content is the interference.**
  - If Z = I_{(i)} ⊗ X has a single term, its singular values are those of X, each with multiplicity 3. So s₁² + s₂² = 2s₁(X)², while ‖Z‖² = 3‖X‖². The ratio 2s₁(X)²/(3‖X‖²) is ≤ 2/3, with equality when X has rank 1; this is the P₂ ⊗ |0…0⟩⟨1…1| family.
  - With several terms the factor 3 can be shared, and the W-type family attains 2/3 with every site contributing equally.
  - The lemma therefore says the interference between the i and j terms can never push the rank-2 capture above the one-term value. A Gram-matrix or Cauchy–Schwarz argument over sites i, using full tracelessness to control ⟨I_{(i)}⊗X_i, A(I_{(j)}⊗X_j)B⟩, is the natural shape. The d = 3 failure at d = 5 says the factor (d−1)/… bookkeeping matters.
- **(c) Induction on n.** Use the one-site recursion. Split on site 1 and write C = Σ_{ab}|a⟩⟨b| ⊗ C_ab. Express P(K=1) as (click at site 1, none elsewhere) + (no click at 1, one click elsewhere), and use the separable decomposition of the no-click projector Q = I − Φ to reduce the second term to FO1_{n−1} for rank-2 residuals.
- **(d) Extend the n = 2 proof.** Adapt the Bharti–Gajjala–Haug / Song–Chen argument to n copies on the single-click slice, version 4. That slice is the case the endgame actually needs.

## Deliverable
Give either a proof of FO1 for all n (or of the slice version 4 for all n), or a rank-2 counterexample at some n ≥ 4. Mark each step as proved, numerical or conjectural.
