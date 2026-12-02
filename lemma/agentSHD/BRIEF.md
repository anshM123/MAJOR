# agentSHD brief: the u = v shadow (PSD rank-2 C) for ALL n, entangled frames included

Context (read, do not redo): lemma/agentSV/NOTES.md (whole route); lemma/agentTWB/PROOF.md (Prop F, Theorem A–C, shadow.py);
lemma/agentSLT/PROOF.md (pattern-law method + Lemma R — the technique that just worked for all m); agentT23 (star inequality Cor 4′);
agentSTAR, agentRS (monogamy / 4-qubit identity).

Setting. C = αu₀u₀† + βu₁u₁† ⪰ 0, u orthonormal on (C^d)^{⊗n}, α, β ≥ 0. Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j.
p_T = Tr[Π_T(C⊗C)] ≥ 0. Equivalently p_T = 2^{−n}Σ_R (−1)^{|R∩T|} ‖Tr_{R^c}C‖²_F (Walsh transform of purities).
Known: Σ_T(−1)^{|T|}p_T = Tr C²; p_K = αβ(D^K)² for odd K, Σ_{K odd}(D^K)² = 1.

Targets, in order:
(T1) PSD case of the ORIGINAL problem for all n: q_n(C) = Σ_J(−2/5)^{|J|}‖Tr_JC‖² ≥ (3/5)^n(α²+β² − (4/3)αβ) (that is SV_n for C ⪰ 0) — it is a LINEAR inequality in the pattern law: q = Σ_T (3/5)^{n−|T|}(−7/5)^{|T|} p_T. GHZ+ = |0ⁿ⟩⟨0ⁿ|+|1ⁿ⟩⟨1ⁿ| is in this class and is the hard cancellation case. First check the literature/notes in case PSD is already done; if so say so and go to T2.
(T2) TWB Prop F for all n: Σ_T c_t(|T|)p_T ≥ 0, c_t(k) = (−1)^k((1+2t)^k − 1) + 2t^k[k odd], at t = 2/3 (ideally all t ≤ 1/√2). Proved at n = 3 only.
(T3) If T1/T2 fall: Hermitian non-PSD C (β < 0), then a general common M with u = v.

Method suggestions: the SLT approach — reduce to a few scalar invariants of the law of X = |T| (parity, mean via single-site purities, p_∅ via Cauchy–Schwarz, odd mass via wedges) and prove a one-variable lemma; or multi-site star monogamy for C⊗C pattern weights (Σ_{|K|=k+1}p_K vs Σ_{|K|=k}); or induction on n via one-site Walsh splitting with a STRONGER all-n invariant. Rank 2 must be used (rank 3 fails at n = 2).

Rules: test every candidate step adversarially FIRST (d = 2, n = 3..7; d = 3, n = 3, 4; families GHZ±, GSCI, W-core u = (|0ⁿ⟩,|W_n⟩), Dicke, Bell products, C_k, random). Label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Write PROOF.md + RESULTS.md + a check script whose output verifies each proof step. Work only in lemma/agentSHD/; files < 10MB; no commits. End with what is proved for all n and the single remaining gap.
