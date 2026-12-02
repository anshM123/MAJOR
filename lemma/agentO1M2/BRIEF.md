# agentO1M2 brief: the smallest open case of (O1) — find the t-DEPENDENT mechanism

Read first: lemma/SUPER_PROMPT_O1.md (full statement, notation, tools, the t = 1 counterexample section, refuted list);
lemma/agentTPA/PROOF.md + RESULTS.md (counterexample at t ≥ 0.985, Lemma 2 support-function form, Lemma 3 energy–Ptolemy,
Theorem 2, Cor 2.1; claude_indep_cx_check.py is a small self-contained implementation of the (O1) gap);
lemma/agentO1/PROOF.md (Lemma W, Theorem T, Prop S); lemma/agentSLT/PROOF.md (Lemma R: the κ mechanism, sharp at 1/√2).

Fact: (O1) is false at t = 1 (m = 2, d = 2, real), true numerically for t ≤ 0.95. Every proved mechanism holds for all t ≤ 1,
so none can close (O1). The missing ingredient must use t < 1.

Task:
 1. Study the m = 2, d = 2 case exhaustively as a laboratory: φ₀, χ₀ products (WLOG normal forms), φ₁, χ₁ arbitrary — and then
    fully general quadruples. Compute the exact threshold t*(quadruple) and the worst quadruples as a function of t; identify the
    structure of the counterexample at t = 1 (which sectors E, which energies, which pairing) and what quantity is
    "spent" as t decreases. Determine the true threshold of (O1) at m = 2 (is it ≈0.98? which family?).
 2. Find a t-dependent inequality chain that proves (O1) at m = 2 for t ≤ 1/√2 (ideally at t = 2/3 with explicit slack),
    in a form that generalises to all m: e.g. combine SLT's κ-mechanism (which uses P(odd) ≤ ½ and the convex minorant of
    λ^k) with Lemma W / energy–Ptolemy, so that the energy coefficient (1/t) − κ-type slack pays for what Ptolemy can't.
 3. Then test the generalisation at m = 3, 4 and prove what survives for all m.

Rules: test before proving; every candidate must be checked at t = 2/3, 1/√2 AND t = 1 (if it holds at t = 1 in general it is
too strong). Label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check
script + .out (python3 -I). Work only in lemma/agentO1M2/; files < 10MB; no commits. Don't touch lemma/agentO1B (running).
End with what is proved and the single remaining gap.
