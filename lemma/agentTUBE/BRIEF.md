# Agent TUBE: a fixed-radius, n-independent sharp-margin tube around the equality cone

READ FIRST:
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY; never write there).
- lemma/WORKING_NOTES.md (grep, don't read it all).
- lemma/user_notes/ROUND5_L1_L3.md (the L3 results, central here), GPT_ROUND2.md (H₁ theorem), GPT_ROUND3.md (excitation expansion).
- lemma/SUPER_PROMPT.md.

## Setting
- s = 2/5, r = 3/5, μ_n = (1/3)r^n, and W = I − s|Ω⟩⟨Ω| per site.
- q is an exact QUADRATIC form in C, so the only nonlinearity is rank(C) ≤ 2.
- Equality point: C₀ = (P/√2) ⊗ |0⟩⟨0|^{⊗(n−1)}, with P = |0⟩⟨0| + |1⟩⟨1|.

## Taken as given (from the L3 chat)
- **(H)** The exact normal Hessian of R_n/μ_n on the rank-2 manifold at C₀ has its minimum coefficient 4/3 on the normal space, uniformly in n. The modes are a_k − 1 ± b_k, 5a_k − 1 ± b_k, 5a_k − 1 ± 4b_k, with a_k = (5/3)^k, b_k = (2/3)^k and k = number of excited spectators.
- **(D)** Normal-slice theorem: C = αC₀ + N with N normal and ‖N‖ = δ ≤ 1/2 has d(C, M_n) = δ exactly.

## Goal
Find δ₀ > 0 and c > 0, INDEPENDENT of n, such that

  d(C, M_n) ≤ δ₀  ⇒  R_n(C) ≥ μ_n(1 + c·d²).

Earlier perturbation tubes shrank like (13/15)^n, so a fixed radius would be new. It would show the sharp margin is locally robust uniformly in n, and it would isolate the "far" region.

## Why it's subtle
Everything is normalised by μ_n, which is exponentially small, while ‖W^{⊗n}‖ = 1. So remainder terms must be controlled in a WEIGHTED norm: each excited spectator costs a factor (5/3) relative to μ. The natural tool is the excitation expansion over the product vacuum, which near C₀ is exactly the low-excitation regime:
- identity 11: Q̃ = Σ_J F_J†(N^{⊗J} ⊗ I)F_J, with spec N = {−1/3, 1, 1, 1, 5/3, 5/3};
- the H₁ theorem's machinery.

## Tasks
1. Verify (H) numerically at n = 2, 3, 4: the second variation along random normal rank-2 curves gives a coefficient ≥ 4/3, attained.
2. Use the exact rank-2 chart C(t) = [[I/√2 + tA, tB], [tD, t²D(I/√2 + tA)^{−1}B]] (support of C₀ ⊕ complement).
   - Write q(C) − μ‖C‖² EXACTLY as a polynomial/rational function in (A, B, D): quadratic part plus cubic and quartic parts.
   - Find weighted norms (weights by excitation count k) in which the cubic and quartic terms are bounded by const·(weighted quadratic)·t, uniformly in n.
3. Numerically measure the uniform-in-n tube radius. For n = 2…8 (structured families for large n: Dicke-flip spectators, product spectators, GHZ spectators), find the largest δ such that R/μ ≥ 1 + c·δ² holds with c = 1, and with c = 1/2. Does the radius stay bounded below?
4. Prove the tube theorem, or the strongest partial version, e.g. a tube in the weighted norm, or for perturbations with at most K excited spectators, uniformly in n.

## Rules
- Label results PROVED / NUMERICAL / CONJECTURE.
- Save work in lemma/agentTUBE/. No files over 10MB. Commit nothing; I will commit.
- Write RESULTS.md at the end.
