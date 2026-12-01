# Agent STI2: phase-sensitive induction hypothesis (quick feasibility test)

READ FIRST:
- lemma/agentSTI/RESULTS.md, which is essential: the d-profile induction is dead, with a proved no-go along the GHZ chain.
- lemma/agentSTI/sti.py, ghz3_exact.py and ghz_nogo.py. Reuse their code.
- lemma/SUPER_PROMPT.md, for definitions and dead routes.
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY).

## Context
- s = 2/5, r = 3/5, μ_n = r^n/3.
- Identity 12: q_n(C) = 8·E_U[q_{n−1}(C_U)] − (1/15)q_{n−1}(Tr_i C), where C_U = ⟨Ux|_i C|Uy⟩_i with x ⊥ y.
- Any induction hypothesis that credits a contraction only via its distance d to the equality set fails, because GHZ₂⁺ and GHZ₂⁻ have the same d but different R (13/3 vs 5/3 in units of μ₂). The missing information is the phase, which the trace term b = q_{n−1}(Tr C)/‖C‖² sees. On the GHZ₂ family, R₂/μ₂ = 5 − (10/3)b exactly.

## Task
Test whether ANY two-parameter hypothesis of the form

  H_n:  R_n(C) ≥ μ_n · Φ_n(d(C), β(C)),  with β(C) = max_i b_i(C)/(15μ_n) (or the mean over i, or the min over i — try all three),

can propagate from n − 1 to n via identity 12. Here b_i(C) = q_{n−1}(Tr_i C)/‖C‖².

1. **First, the GHZ chain and the known killers.** Compute the pairs (d, β, R/μ) for:
   - the contractions of GHZ₃^±, GHZ₄^±, GHZ₅^±;
   - the GSCI pair a³, b³ with |⟨a,b⟩| = ½;
   - the ua† + vb† certificate-killer (GPT_ROUND4.md);
   - C_k.
   Then ask: is there a Φ valid at level n − 1 (i.e. below the true lower envelope of (d, β) ↦ min R/μ, computed numerically at n − 1 = 2) whose induced lower bound at level n beats μ_n·Φ_n at these points?
   - The best possible Φ at level 2 is the true lower envelope E₂(d, β) = min{R₂/μ₂ : d(C) = d, β(C) = β}. Compute it on a grid by constrained optimisation.
   - Then compute the induced bound at n = 3: LB(C) = max_i [8·E_U μ₂E₂(d(C_U), β(C_U))‖C_U‖² − b_i‖C‖²/15].
   - Compare LB(C) with μ₃‖C‖² on the killers and adversarially.
   This is the STRONGEST version of any (d, β)-induction. If it fails at n = 3, the whole two-parameter scheme is dead.
2. If it passes at n = 3: compute E₃(d, β) and repeat for n = 4, especially along the GHZ chain to n = 5.
3. If it fails: identify which extra invariant would have been needed (e.g. the full 2×2 logical Gram data, sector masses, or the spectrum of Tr_i C), and estimate whether a finite-parameter invariant can work at all.

## Rules
- Label results PROVED / NUMERICAL / CONJECTURE.
- Work in lemma/agentSTI2/ only. Run Python as `python3 -I` from that directory; never run it from the scratchpad, which has a stray inspect.py. No files over 10MB. Do not commit.
- Be efficient: the decisive test is step 1 at n = 3. Write RESULTS.md and return a concise summary.
