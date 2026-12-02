# agentMON brief: close the PSD rank-2 case for all n (prove MON, or any measurement step that works)

Read first: lemma/agentSHD/PROOF.md + RESULTS.md (everything below is from there, PROVED and checked); lemma/agentSV/NOTES.md
(last sections); agentT23 Cor 4′ (star inequality P₂ ≥ 3P₃ for 3-qubit rank-2 — the n = 3 case of MON); agentSTAR, agentRS, agentPOL
(monogamy tools: Wootters, 4-qubit invariant identities, Bell-diagonal normal forms); agentSLT (scalar pattern-law Lemma R).

Setting. C ⪰ 0 of rank ≤ 2 on (C^d)^{⊗n}; p_T = Tr[Π_T(C⊗C)], Π_T = ⊗_{j∈T}P^a_j⊗_{j∉T}P^s_j.
Φ1(C) := Σ_T c1(|T|)p_T, c1(k) = (−1)^k(λ^k−1) + 2t[k odd], λ = 7/3, t = 2/3.
T1_n (= SV_n for PSD rank-2 C, i.e. the original Werner inequality on this class): Φ1(C) ≥ 0.
PROVED: Φ1_n(C) − E_{j, 2-design basis}Σ_aΦ1_{n−1}(⟨a|C|a⟩_j) = Σ_T c1(|T|)((d−1)n+2|T|)/((d+1)n) p_T, so
  T1_{n−1} ∧ MON_{n,d} ⇒ T1_n,   MON_{n,d}: Σ_T c1(|T|)((d−1)n + 2|T|) p_T ≥ 0 for all rank-≤2 PSD C.
NUMERICAL: MON holds d = 2 n ≤ 7, d = 3 n = 3, 4. Not implied by weight-enumerator LPs (needs operator structure).
Theorem P: T1 already PROVED when range(C) contains a product vector; Theorem Sp: when C = C_c⊗φφ†.
So you may assume range(C) contains no product vector and C has no common spectator factor.

Goal: prove T1_n for all n, d (at least d = 2 and d = 3). Routes, test each adversarially first:
 (A) prove MON_{n,d} directly for all n (multi-site generalisation of the star inequality; induction on n; qubit Pauli form K_n of SHD §6;
     reduction to Theorem P cases via convexity/extreme points of rank-2 planes?).
 (B) weaker steps suffice: ANY measurement/channel E on one site (or a few sites) that maps rank-≤2 PSD to rank-≤2 PSD pieces with
     Φ1(C) ≥ Σ_aΦ1(C_a): best site instead of average; non-uniform site weights; the eigenbasis of a reduced state; POVMs; measuring
     a site in a basis adapted to C. Also "MON for rank 2 might be easier with a C-dependent weighting". Find the weakest step that
     holds numerically, then prove it.
 (C) a direct non-inductive proof of Φ1 ≥ 0 using the three-law form (SHD §2: T1 ⟺ Q ≥ −√(SS′)).
Rank 2 must be used: T1 fails at rank 3 (I₃/3⊗Φ₃). Check whether MON itself needs rank 2.

Rules: test every candidate adversarially BEFORE proving (d = 2, n = 3..7; d = 3, n = 3, 4; GHZ±_m⊗product, W-core, Dicke,
[[5,1,3]] code projector, Bell products, random, optimiser-driven, and planes with no product vector). Label PROVED / NUMERICAL /
CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check script + .out (python3 -I). Work only in
lemma/agentMON/; files < 10MB; no commits. Do not duplicate lemma/agentOVR (operator-valued Lemma R for general u ≠ v; running).
End with what is proved for all n and the single remaining gap.
