# Agent AUDIT2: hostile, independent audit of the AMAH₂ proof (FS lemma, Theorem 2)

You are a skeptical referee. FIND ERRORS. Earlier proofs in this project died on: relaxations larger than the proof uses, wrong conjugations, numerically fixed constants, hidden rank or normality assumptions, and sign conventions.

## Audit target
- lemma/agentAMAH3d/PROOF.md: Theorem 1 (FS), Theorem 2 (strong split form), Corollary 3 (AMAH₂(t) for all t, d, K).
- Dependencies it cites but did not re-check:
  - lemma/agentAMAH2/PROOF.md, Prop. 1 (AMAH₂ affine in t);
  - lemma/agentMX/PROOF.md, Cor. 2.4 (AMAH₂(0), FP1).
  AUDIT THESE TOO.
- The definition of AMAH is in lemma/agentLIFT/RESULTS.md and PROOF.md. Check that the statement proved is exactly the one Theorem A needs.
- Context: lemma/agentSV/NOTES.md; the earlier audit of AH₂ is lemma/agentAUDIT/AUDIT.md (use it as a model).

## Do
1. Check every step line by line. Flag numerically-supported-only steps, unproved identities (prove them symbolically with sympy where possible), normal-form or covariance gaps, and the rank-deficient continuity argument.
2. Independently re-implement, from the DEFINITIONS (not their code):
   - AMAH₂ (K = 1, 2, 3; d = 2, 3, 4);
   - FS;
   - the Theorem 2 split form.
   Run strong adversarial searches with fixed nonzero overlap angles and structured families (Bell, GHZ, product/overlap anchors, near u₀, the face u₁ = u₀).
3. Check the affinity in t and the t = 0 endpoint independently.
4. Verdict: PROVED, PROVED modulo listed gaps, or BROKEN (with the exact error).

## Rules
- Work only in lemma/agentAUDIT2/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Write AUDIT.md and return a concise verdict.
