# Agent T23: CGSL₃ / AH₃ directly at t = 2/3 with sitewise budgets (d = 3)

READ FIRST: lemma/agentAH3/RESULTS.md and PROOF.md (the key finding: at t = 2/3, sitewise budgets Σ_j D^jD^j work numerically, even with NO triple D^{ABC} term, in separated / SL(2) / exact-g forms, while the t = 1 endpoint is out of reach of the template; the exact families F1–F3); lemma/agentCG3/RESULTS.md and PROOF.md (CGSL setup; G₁ at d = 2 via per-sector Wootters plus CKW; g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖_op)); lemma/agentG3Q/RESULTS.md (the reduction-map form; why everything is in the per-sector SL(2) choice; G₃-Lin); lemma/agentSV/NOTES.md.

## Target
Prove CGSL₃ at t = 2/3 (d = 3), or AH₃ at t = 2/3, via sitewise budgets:
  Σ_{S≠∅} (2/3)^{|S|−1} g(P_S) ≥ −2   (or the AH₃ form),
using a decomposition whose D-budget is Σ_j D^j_U D^j_V (the sitewise wedge components, no D^{ABC}). Note Σ_j(D^j)² overcounts D² on the triple-odd pattern. The numerics say the t = 2/3 weights leave enough room; find out why.

## Plan
1. Re-verify numerically (agentAH3 code): at t = 2/3, the separated sitewise budget holds. Identify the binding families and how much slack the t = 2/3 weights leave relative to t = 1.
2. Find the right per-sector lemmas: P1-type for single sites, pair-sector bounds with one spectator, and a triple-sector bound. At t = 2/3 the pair and triple sectors carry weights 2/3 and 4/9, which may be exactly what lets the triple sector be paid by the single-site positive parts (F1/F2 show those positive parts matter).
3. Prove it. If it works at n = 3, check whether the same t-weighted sitewise argument extends to n = 4 (d = 2 numerics), i.e. whether t = 2/3 has a general-n sitewise proof.

## Rules
- Test every candidate adversarially first (F1, F2, F3, GHZ, Bell, recombination, random, with fixed overlap angles).
- Work only in lemma/agentT23/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
