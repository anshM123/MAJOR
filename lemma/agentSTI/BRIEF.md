# Agent STI: stability-carrying induction (numerical feasibility first)

READ FIRST:
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY repo; never write there).
- lemma/WORKING_NOTES.md (7.8k lines; grep it, don't read it all).
- lemma/user_notes/ROUND5_L1_L3.md, GPT_ROUND4.md, SUPER_RUN1.md, SUPER_RUN2.md.
- lemma/SUPER_PROMPT.md (problem statement, proved results, dead routes).

## Setting
- s = 2/5, r = 3/5, μ_n = (1/3)r^n.
- q_n(C) = Σ_J (−s)^{|J|}‖Tr_J C‖², R_n = q_n/‖C‖², for rank(C) ≤ 2 on (ℂ³)^{⊗n}.
- Equality cone M_n = {c·P_i ⊗ ⊗_{j≠i}|a_j⟩⟨a_j|}, with P_i a rank-2 projector on one site.
- d(C) = sqrt(1 − sup_{E∈M_n, ‖E‖=1} |⟨E,C⟩|²/‖C‖²).

## Exact identity (identity 12)
For a site i and any fixed orthonormal x ⊥ y, with C_U = ⟨Ux|_i C |Uy⟩_i (rank ≤ 2, on n−1 sites):

  q_n(C) = 8·E_{U∈Haar U(3)}[q_{n−1}(C_U)] − (1/15)·q_{n−1}(Tr_i C),
  ‖C‖²(1 − p_i/3) = 8·E_U‖C_U‖²,  p_i = ‖Tr_i C‖²/‖C‖².

Verify both identities numerically at n = 2, 3 before anything else.

## Idea
Plain descent (using only R_{n−1} ≥ μ_{n−1} on the C_U) is DEAD. There is an exact n = 3 counterexample in GPT_ROUND4.md: C = ua† + vb†. Instead, carry STABILITY through the induction:

  S_n(c):  R_n(C) ≥ μ_n(1 + c·φ(d(C))),

with φ(d) = d² or a capped variant, e.g. min(d², d₀²) or d²/(1 + d²). The L3 chat proved a uniform normal Hessian coefficient 4/3 and an exact upper curve 1 + (4/3)δ² − (7/6)δ⁴ + …, so c ≤ 4/3 near 0.

Inductive step test: apply S_{n−1}(c) to every C_U, then use identity 12:

  LB_i(C) = 8·E_U[μ_{n−1}(1 + c·φ(d(C_U)))‖C_U‖²] − (1/15)q_{n−1}(Tr_i C).

S_n(c) follows at C if max_i LB_i(C) ≥ μ_n(1 + c·φ(d(C)))‖C‖².

## Tasks
1. Check S_2(c) numerically, adversarially, for c ∈ {1/3, 1/2, 2/3, 1} and several φ. n = 2 is the base, where the two-copy sharp theorem holds.
2. Test the inductive step at n = 3, adversarially. Report the worst value of max_i LB_i / [μ₃(1 + cφ(d))‖C‖²] for each (c, φ). Include these families:
   - GHZ₃ ± signs;
   - the GSCI pair a³, b³ with |⟨a,b⟩| = 1/2;
   - C_k (x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩);
   - the ua† + vb† certificate-killer;
   - near-equality planes (tilted spectator; Dicke-flip family from ROUND5_L3);
   - random C;
   - gradient-based adversarial optimisation.
   Do the Haar average by quadrature or many samples, and check convergence.
3. If some (c, φ) passes at n = 3, repeat at n = 4 (S_3 → S_4).
4. If it fails, find the exact failing C. Classify the failure: is the trace term too big, or are the contractions too close to equality? Then propose a modified Φ, e.g. one that also depends on p_i or on the trace-term size.

## Rules
- Distance d is a non-convex sup: optimise it carefully with many restarts. Underestimating d would fake success, so for the induction use an UPPER bound on d(C_U) when proving, i.e. a feasible E.
- Report PROVED / NUMERICAL / CONJECTURE.
- Save scripts and results in lemma/agentSTI/. No files over 10MB. Commit nothing; I will commit.
- Write a concise RESULTS.md at the end.
