# Agent AH3: prove AH₃ directly (d = 3) by extending the AH₂ method. Test: does the global method generalise?

READ FIRST: lemma/agentP1X/PROOF.md and lemma/agentAUDIT/AUDIT.md (the audited AH₂ proof: rank-one/phase reformulation, P1, W2/P1×, the two-point lemma, the AB bound, GSL′); lemma/agentAH2/PROOF.md (reformulation; affinity in t at n = 2); lemma/agentCASEE/RESULTS.md (why single-site peeling cannot handle generic anchors; the face u₁ = u₀ condition); lemma/agentSV/NOTES.md.

## Target
AH₃ at d = 3, t = 2/3: for arbitrary u0, u1, v0, v1 ∈ (C³)^{⊗3},
  Σ_{S≠∅} |z_S| ≤ t·D_U·D_V + √(e0·e1).
(This is a 3-copy theorem: with a known chain it gives SV₃, hence the sharp 3-copy Werner bound. That already follows from known results, but AH₃ is stronger and the METHOD is the point.)

## Plan
1. Reformulate AH₃ as in agentAH2 Lemma 1.1: rank-one A, B with independent phases λ_S per sector (7 sectors). The inequality becomes Σ_S t^{|S|}ℓ_S(A + λ_S B) ≥ −2t·σ₁σ₂ (check the exact form). It is now a polynomial in t of degree 3, not affine. Determine its structure: is it convex/concave in t, and does checking finitely many t-values suffice?
2. Generalise GSL′. At n = 2, ℓ_A, ℓ_B and ℓ_AB were bounded via P1× at each site plus the AB plane bound. At n = 3, find the analogous decomposition: single-site P1× terms, pair terms, and the triple term ℓ_ABC. Look for a "GSL′₃" bound of the form −2(Σ_sites D^site_X D^site_Y + …) that sums to the right-hand side, and test it numerically FIRST, adversarially, at d = 2 and then d = 3.
3. Identify which new local lemmas are needed (e.g. a pair-block P1× with the third site as an ancilla). Test each one, then prove what survives.
4. If the method generalises cleanly to n = 3, describe the general-n structure (subset sums, inclusion–exclusion) that would give AH_n for all n. That would be the global argument case (E) needs.

## Rules
- Test every candidate adversarially (fixed nonzero overlap angles; Bell/GHZ/C_k/product-spectator families; the face u₁ = u₀).
- Work only in lemma/agentAH3/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
