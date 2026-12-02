# agentO1B brief: (O1) via routes A, C, D (not B — agentTPA is doing TPA)

Your full problem statement, notation, proved tools, obstruction, refuted list and test families are in
lemma/SUPER_PROMPT_O1.md — read it first. Then lemma/agentO1/PROOF.md + RESULTS.md (Lemma W, Theorem T, Prop S, the
real-qubit Plücker observation §6), lemma/agentS1/PROOF.md, lemma/agentSLT/PROOF.md, lemma/agentOVR/PROOF.md.

Focus on:
 A. A state-dependent Lemma W lifted through Schmidt decompositions across cuts (or whole-vector wedges measured by pattern
    laws), with induction on m keeping the 1/t energy slack (Theorem T style).
 C. The real-qubit multi-site Plücker route made rigorous (state it exactly, prove it for real qubit quadruples, all m), then a
    fix for complex states (realification compatible with Π_E, phase averaging, antilinear/time-reversal contraction).
 D. An operator inequality on span{A₀, A₁, p, q} ⊂ two-copy space that accepts entangled superpositions (like Â ⪰ 2t(1−Π_∅))
    but keeps the sharp κ constant, using parity Σ(−1)^{|T|}Π_T = F_[m] restricted to that span.
Even a proof of (O1) for REAL qubit quadruples (all m) would be a new class; say so if that is what you get.

Rules: test every candidate adversarially BEFORE proving it (see the prompt's test families; products fixed AND free; structured
searches). Label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check
script + .out (python3 -I). Work only in lemma/agentO1B/; files < 10MB; no commits. Don't touch lemma/agentTPA (running).
End with what is proved for all m and the single remaining gap.
