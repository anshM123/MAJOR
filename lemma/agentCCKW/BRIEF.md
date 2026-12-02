# Agent CCKW: prove the "compressed CKW" inequality (gives G₁ at d = 3 for all n)

READ FIRST: lemma/agentCG3/RESULTS.md and PROOF.md (the G₁ proof at d = 2 via per-sector Wootters plus Osborne–Verstraete; the d = 3 per-sector half is already proved; the statement of compressed CKW; ckw3.py and sckw.py); lemma/agentSV/NOTES.md.

## Target
For a state ψ on L ⊗ (C³)^{⊗n} (L a qubit, the logical register):
  Σ_j Σ_{planes π ⊂ C³ at site j} C(ρ^π_{jL})² ≤ 4·det ρ_L,
where ρ^π_{jL} is the (site j, L) marginal compressed to the plane π. The sum over planes uses the decomposition from agentCG3; check its exact definition there. C is Wootters concurrence.
- Exact identity at n = 1.
- Numerically tight: max ratio 0.99998 at n = 2, 0.99999997 at n = 3.
- A Kraus-measurement reduction to Osborne–Verstraete only reaches it up to a factor of 4.

## Approach
Adapt the Osborne–Verstraete proof (PRL 96, 220503, 2006) to a 2⊗3⊗N setting: their key lemma is a 2⊗2⊗N tangle inequality proved by induction. Find the 2⊗3⊗N analogue, with the planes of C³ as qubit compressions. Alternatively, look for a direct anticommuting-family / Clifford proof (cf. lemma/agentCGSL/star.py).
Test every intermediate inequality numerically first (adversarial, n = 2, 3).

## Rules
- Work only in lemma/agentCCKW/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
