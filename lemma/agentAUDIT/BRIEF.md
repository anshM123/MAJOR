# Agent AUDIT: hostile, independent audit of the AH₂ base-case proof chain

You are a skeptical referee. Your job is to FIND ERRORS, not to confirm. Several previous "proofs" in this project died on subtle mistakes: a relaxation larger than what the proof uses, wrong conjugations, numerically-fixed constants, hidden normality assumptions, or sign conventions.

## The chain to audit
- (1) **SV₂ / L1:** lemma/agentSV/NOTES.md, section "SV₂ PROVED in general". The proof is in the text there: balanced factorisation, logical rotation, polarisation identity.
- (2) **AH₂ reduction and AH₂(0):** lemma/agentAH2/PROOF.md. It covers the rank-one/phase reformulation, AFFINITY IN t, Theorem P1 (one-site Ptolemy with an ancilla) and AH₂(0).
- (3) **AH₂(1) via P1× / W2 / GSL′, at d = 2 and d = 3:** lemma/agentP1X/PROOF.md. It covers the GHZ normal form, Ky Fan/Takagi, the two-point lemma, the plane decomposition and the det β identity.
- The definitions of z_S, e_a, D_U, D_V, AH and H are in lemma/SUPER_PROMPT_SV.md.

## What to do
1. **For each step,** state precisely what is claimed and check the logic line by line. Flag any step that is only numerically supported, any unproved identity (e.g. det β = ¼(⟨T,T⟩ + ⟨S,S⟩), whose constants were fixed numerically), and any covariance or normal-form claim that is not fully justified.
2. **Independently re-implement, from the DEFINITIONS (not their code),** the end-to-end statement AH₂: for arbitrary u0, u1, v0, v1 ∈ C³⊗C³, t = 2/3,
   |z₁| + |z₂| + |z₁₂| ≤ t‖u0∧u1‖‖v0∧v1‖ + √(e0e1).
   - Run a strong adversarial search with fixed nonzero overlap angles and structured families (Bell frames, GHZ, 4.1, product spectators).
   - Separately test each intermediate lemma (P1, W2, two-point lemma, GSL′) with your own code.
3. **Check the affinity-in-t claim independently,** with a direct computation at several t.
4. **Try to prove symbolically** (sympy is fine) any identity that was only checked numerically.
5. **Verdict:** is AH₂ at d = 3 PROVED, PROVED modulo specific listed gaps, or BROKEN (give the exact error)?

## Rules
- Work only in lemma/agentAUDIT/; `python3 -I`; no files over 10MB; do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Write AUDIT.md and return a concise verdict listing each gap.
