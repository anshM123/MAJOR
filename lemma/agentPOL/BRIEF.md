# Agent POL: FO♯ for u ≠ v via a polarised version of the 4-qubit invariant identity

READ FIRST: lemma/agentRS/PROOF.md and RESULTS.md (the QI/RS proof: fidelity identity, data processing, Wootters form, Frobenius + 2e₂ split, and the identity Σ_j e₂(Y_j) = ¾H² with H = ψᵀσ_y^{⊗4}ψ; why it stops at u ≠ v; the GEOM conjecture; refuted routes); lemma/agentFOS/RESULTS.md and PROOF.md (FO♯, (D1), the general identity excess = Σ_jΔ_j + S, Theorem A); lemma/agentSV/NOTES.md.

## Targets
1. Prove (D1), FOS's numerical fact that the u = v minimum in Lemma 2 is attained at O = I. With RS this completes FO♯(U,U).
2. FO♯ for general u ≠ v (CGSL form, d = 2, n = 3).
   - The degree-4 identity Σ_j e₂(Y_j) = ¾H² is a polynomial identity in ψ. POLARISE it: write the multilinear form in four copies (ψ₁, ψ₂, ψ₃, ψ₄), set copies (U, V, U, V) or the relevant pattern, and derive the bilinear identity relating cross terms H_UV, H_U·H_V and the mixed e₂-terms.
   - Then try to run the QI argument bilinearly: fidelities F(ρ^U, ρ̃^V), with Cauchy–Schwarz/AM–GM to combine.
   - Test the GEOM per-site conjecture g_j(U,V) ≥ 2√(F^UF^V) − 4√(t^Ut^V) more widely, and find what extra joint inequality makes its sum work.
Test every candidate numerically first (adversarial with fixed overlap angles; GHZ, F2, F4, onesite, W-core, tightfam).

## Rules
- Work only in lemma/agentPOL/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
