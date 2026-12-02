# agentS1 brief: three-state spectator lemma (S1) for all m, then the four-state (O1)

Read first: lemma/agentOVR/PROOF.md §5 (Prop 5, (O1), (O1p), (S), (S1), the refuted purity reduction (S30), Remark 5.2 pairing
obstruction) and RESULTS.md; lemma/agentSLT/PROOF.md (Lemma R — the scalar method that proved SL_t = the χ₀ = χ₁ case of (S1)
for all m at t ≤ 1/√2); lemma/agentTWB/PROOF.md (Theorem A, SL_t, pattern identity, budgets); lemma/agentSV/NOTES.md last sections.

Targets (t = 2/3; ideally all t ≤ 1/√2; all m, d):
 (S1)  |⟨χ₀|χ₁⟩| ≤ B_ν + κ√(e(φ,χ₀)e(φ,χ₁)),  κ = (1−t)/t,  exactly as defined in agentOVR (ν = pattern law of χ₀⊗χ₁,
       B_ν = Σ_{E even} t^{|E|}√(s_E ν_E), e(φ,χ) = spectator energy). Gives AH_tw on all half-spectator frames, all n.
 (O1)  the four-state inequality — AH_tw on all orthogonal-site frames, all n. Contains SL_t and the anchored case.
Known: the truncated (purity) form of (S1) is FALSE (m = 4, cx_S30_m4.npy) — a proof must keep the LINEAR growth of κe in the
mean pattern size (Λ(s, μ) = h₁s + D(μ − s) in Lemma R), not only its saturation at 1.

Suggested: a three-state Lemma R — laws X₀, X₁ of the cross patterns of (φ,χ₀), (φ,χ₁), coupled to ν; find which scalar invariants
(parities, means, p₀'s, overlaps ⟨χ₀|χ₁⟩ via F_[m]) suffice, test that reduced inequality on random laws/extreme points, then prove.
Use Cauchy–Schwarz on √(e₀e₁) ≥ E-coupled quantities, AM-GM with optimal weights, etc.

Rules: test every candidate adversarially BEFORE proving (m = 2..7 at d = 2, m = 2..3 at d = 3; φ fixed to a product AND free —
agentOVR found random-start searches miss counterexamples; W, Dicke, GHZ, Bell products, cx_S30_m4). Label PROVED / NUMERICAL /
CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check script + .out (python3 -I). Work only in
lemma/agentS1/; files < 10MB; no commits. Don't touch lemma/agentMON (running). End with what is proved for all m and the gap.
