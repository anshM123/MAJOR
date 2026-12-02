# agentTPA brief: merge the two mechanisms (SLT-κ for entanglement, wedge-Ptolemy for pairing) — TPA and (Pk)

Read first: lemma/agentO1/PROOF.md + RESULTS.md (Lemma W, Prop 1, Theorem T, Theorem P, Prop A, Prop S, conjectures Pk/TPA, §6-7),
lemma/agentS1/PROOF.md (Thms 2–4, Remark 3.1 pairing obstruction), lemma/agentSLT/PROOF.md (Lemma R), lemma/agentOVR/PROOF.md
(Lemma 1, Theorem 1, Prop 5), lemma/agentSV/NOTES.md last sections.

Targets, all m, d, t ∈ (0,1] (at least t = 2/3):
 (TPA)  (P1) |Z| ≤ B′_t + √(e₀₀e₁₁) whenever φ₀ and χ₀ are PRODUCT states (φ₁, χ₁ arbitrary). Numerically true m ≤ 4 (d = 2),
        m = 2 (d = 3). Contains agentO1 Theorem P and Prop A; with Theorem T it would enlarge the proved class a lot.
 (Pk)   |Z| ≤ B′_t + √(e₀₀e₁₁)/t for all quadruples (stronger than (O1)); numerically m = 2, 3.
 (O1)   itself on 𝒫-irreducible quadruples.
Key obstacles from agentO1: Lemma W does not lift through a fixed operator (Remark W′); a multi-site Plücker expansion works for
REAL qubit states but breaks for complex (Z antilinear in φ₀, χ₁; wedge contractions bilinear). F1-W lies in the φ-product class,
so any TPA proof must contain the ST_t bound of agentSLT.

Suggestions: (i) TPA via the anchored mechanism: with φ₀, χ₀ products, choose product bases adapted to φ₀ and χ₀ (two different
products) and expand φ₁, χ₁; try to get an exact formula like agentOVR Theorem 1 (which needs φ₀ = χ₀) plus a one-site Ptolemy
correction per site where φ₀ and χ₀ differ. (ii) Prove the real-qubit Plücker route rigorously, then find the complex fix
(e.g. realification/doubling, or a phase-averaging argument). (iii) A state-dependent (non-fixed) version of Lemma W applied to
Schmidt decompositions across cuts, with induction on m via Theorem T-type estimates that keep the 1/t energy slack.

Rules: test before proving (m = 2..5 d = 2, m = 2..3 d = 3, products fixed AND free, F1-W, GHZ, W, Dicke, Bell); label PROVED /
NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check script + .out (python3 -I).
Work only in lemma/agentTPA/; files < 10MB; no commits. Don't touch lemma/agentMON2 (running). End with what is proved and the gap.
