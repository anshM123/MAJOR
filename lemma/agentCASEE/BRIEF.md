# Agent CASEE: the generic inductive step, case (E): entangled anchors with overlapping supports

READ FIRST:
- lemma/agentOVL/RESULTS.md and PROOF.md: Theorem OVL, the hybrid energy lemma, the case-(E) sector formula, and the uncovered cases.
- lemma/agentLIFT/RESULTS.md and PROOF.md: Theorems A, B, C; AMAH; the energy lemma; obstructions O1–O4.
- lemma/agentAUDIT/AUDIT.md and lemma/agentP1X/PROOF.md: AH₂ at d = 3 is PROVED and audited, for all t ∈ [0,1].
- lemma/agentSV/NOTES.md: the full route.

## Situation
- AH_n ⇒ H_n ⇔ SV_n ⇒ the sharp Werner bound ⇒ NPT bound entanglement in d = 3.
- **Base case:** AH₂ (d = 3) is PROVED. AMAH₁ and H₂ are PROVED.
- **Inductive step, peeling a site c:** PROVED when the anchors (u₀, v₀) have at c:
  - orthogonal supports (Theorem B);
  - a common line (Theorem A);
  - product structure with overlap γ ≤ 1/√3 (Theorem OVL).
- **OPEN, case (E):** an anchor with Schmidt rank ≥ 2 across c|rest and non-orthogonal supports at c. Generic anchors are in case (E) at EVERY site, so this is the generic core.

## Task
Prove the inductive step for case (E). Natural routes:
1. **"Matrix-anchor" AMAH with an inert ancilla.** Write u₀ = Σ_j |j⟩α_j (Schmidt across c) and treat the Schmidt index as an ancilla register carried by the anchor. Formulate the right induction hypothesis on n−1 sites (an AMAH variant whose anchor is a matrix/family with an ancilla), check that it is NUMERICALLY true at n = 2, 3, and run the OVL-style chain with it. The one-sided case-(E) sector formula is in agentOVL.
2. **Alternatively, choose the peeled site cleverly.** Is there always SOME site c (or a pair of sites) where the anchor's reduced structure is closer to one of the proved cases? Or can one peel a BLOCK of sites in place of a single site? AH₂ is now proved, so peeling a 2-site block whose anchor marginal is generic, using AH₂ / P1× machinery, is a real option.
3. **Alternatively, induct with a stronger hypothesis** that is closed under case (E) by construction, e.g. AMAH with mixed anchors (density-matrix anchors). agentLIFT reports mixed forms (MAH, DMAH, FD) numerically tight at n ≤ 2–3.

## Required discipline
- Test every candidate hypothesis and every chain step adversarially at n = 2, 3 (and 4 if feasible) with fixed nonzero overlap angles. Use:
  - φ⁺ vs |00⟩, φ⁺ vs φ⁺, GHZ vs |0…0⟩ anchors;
  - Bell frames, the block family, C_k;
  - O1–O3 configurations.
- Known refuted: block-local budgets; splitting superposed anchors (O1); extreme-point reduction for non-orthogonal anchors (O4); AMAH with an ℓ¹ D-part.
- Label PROVED / NUMERICAL / CONJECTURE.

## Rules
- Work only in lemma/agentCASEE/; `python3 -I`; no files over 10MB; do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
