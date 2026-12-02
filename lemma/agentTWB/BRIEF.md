# Agent TWB: test, then try to prove, the t-weighted component budget for general n

READ FIRST: lemma/agentT23/RESULTS.md and PROOF.md (sitewise budgets fail at t = 2/3 for n ≥ 9, refuted by GHZ_n; the candidate t-weighted component budget Σ_K t^{|K|−1}D^K_UD^K_V passes GHZ_n for all n; the definitions of the components D^K for odd K); lemma/agentCG3/RESULTS.md (CGSL setup, code for g(P_S)); lemma/agentSV/NOTES.md (the CGSL section).

## Target
The candidate (separated CGSL form):
  Σ_{S≠∅} t^{|S|−1}·(sector-S quantity) ≥ −2·Σ_{K odd} t^{|K|−1}·D^K_U D^K_V   (normalised),
and its AH version. Check the precise form against agentT23, and confirm that the budget sums to at most D_UD_V, so that it implies CGSL/AH.

## Plan
1. Numerically test at t = 2/3 for n = 3, 4, 5, 6 (d = 2; n = 3 also d = 3), adversarially, on GHZ_n, F1–F4, recombination, one-site cores, and random frames with fixed overlap angles. Also test the range of t where it holds.
2. If it holds, look for a proof structure: a per-component lemma (component K pays its own sectors S with matching parity?), and the inclusion–exclusion that assembles it.
3. If it fails, give the exact counterexample and the sharpest replacement budget.

## Rules
- Work only in lemma/agentTWB/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean (n = 6 at d = 2 is 64-dimensional; use structured families plus a few random starts).
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
