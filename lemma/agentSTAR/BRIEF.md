# Agent STAR: prove the finite 2⊗3 lemma (⋆)

READ FIRST: lemma/agentCCKW/RESULTS.md and PROOF.md (the setting; Theorems A and B; the branching inequality; the steering-variance form of Osborne–Verstraete; the exact definition of the plane compressions ρ^π; the refuted routes). Reuse lemma/agentCCKW's scripts.

## Target (⋆)
For every pure state on L⊗B⊗C with L = C², B = C³ and C arbitrary (equivalently, every mixed state σ on L⊗B):
  Σ_{planes π of B} C(ρ^π_{LB})² ≤ 4·det ρ_L − τ_roof(ρ_{LC}).
Equivalently, in agentCCKW's steering form: Σ_π C(ρ^π)² ≤ V(σ), where V is the maximal steering variance over measurements on B. Check the precise statement in agentCCKW.
- (⋆) ⇒ compressed CKW for all n ⇒ G₁ at d = 3 with the sharp constant −2.
- Numerically the max ratio is 0.9999 (near pure states). Two-outcome projective measurements on B appear to suffice.

## Ideas
- Pick the two-outcome measurement on B from the top Takagi vectors of the three plane matrices τ^π.
- Reduce by symmetry (local unitaries on L and B, the GL action) to a small-parameter family, then prove it with an exact algebraic certificate.
- Mimic the Osborne–Verstraete key-lemma proof for 2⊗2⊗N, with B a qutrit and planes in place of the qubit.
Test every intermediate statement numerically first.

## Rules
- Work only in lemma/agentSTAR/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
