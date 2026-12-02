# agentMON2 brief: operator-level monogamy for MON (PSD rank-2 case, all n)

Read first: lemma/agentMON/PROOF.md + RESULTS.md (MON, Theorem P_MON, block identity, SLOCC calculus, Haar transfer, STAR_d,
Conjecture M, refuted LP routes), lemma/agentSHD/PROOF.md (T1 pattern form, Theorem P, Thm 6.3 reduction T1_{n−1} ∧ MON_n ⇒ T1_n),
lemma/agentEXT/PROOF.md (Theorem R, Dicke critical points, singlet form for qubits), agentT23 star inequality, agentRS/agentPOL
(4-qubit identities, Bell-diagonal normal forms), lemma/agentSV/NOTES.md last sections.

Facts: MON_{n,d}: Σ_T c1(|T|)((d−1)n+2|T|)p_T ≥ 0 for rank-≤2 PSD C (p_T = Tr[Π_T(C⊗C)], c1(k) = (−1)^k(λ^k−1)+2t[k odd],
λ = 7/3, t = 2/3). Holds numerically d = 2 n ≤ 9, d = 3 n ≤ 5; worst case GHZ_m⊗product (ratio → 1). PROVED when range has a
product vector. Enumerator LPs (with shadow/uncertainty constraints) are provably insufficient at n = 4: operator structure needed.
At n = 3, MON_{3,2} = qubit star P₂ ≥ 3P₃ (proved); qutrits need STAR_3 (weak version P₂ ≥ 2P₃ proved; 3 needed, 7/3 for T1_3).
Purify C with a logical qubit L: ψ on n sites ⊗ L. Conjecture M (operator star): Σ_{k=1..3}(2φ_{kL} − φ_k − φ_L) ⪯ 0 numerically.

Targets:
 (1) Prove Conjecture M (or STAR_3 directly) for qutrits → analytic T1_3 at d = 3.
 (2) Find an n-site OPERATOR inequality on the purification (ψ on n sites + L) that implies MON_{n,d} — e.g. an operator
     version of the singlet form / of Σ_T weights acting on reduced states φ_{S∪L} — test it numerically (d = 2 n ≤ 7, d = 3 n ≤ 4,
     GHZ_m⊗product must be (asymptotically) tight), then prove it, ideally by induction on n in operator form (operator inequalities
     can tensor/induct where scalar ones cannot).
 (3) Anything that closes MON (hence T1, i.e. the sharp Werner bound for every PSD rank-2 C) for all n.

Rules: test before proving; label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md,
RESULTS.md, check script + .out (python3 -I). Work only in lemma/agentMON2/; files < 10MB; no commits. Don't touch lemma/agentO1
(running). End with what is proved and the single remaining gap.
