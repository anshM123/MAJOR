# Agent OVL: the overlap-site case (the last gap in the inductive step)

READ FIRST, carefully:
- lemma/agentLIFT/RESULTS.md and lemma/agentLIFT/PROOF.md: Theorems A, B, C; AMAH; the energy lemma (E*); obstructions O1–O5; the exact remaining inequality in §4.
- lemma/agentSV/NOTES.md: the whole route.
- lemma/agentAH2/RESULTS.md: AH₂ status, P1 (one-site Ptolemy).
- Reuse the scripts in lemma/agentLIFT/ (t_prodc.py, t_convsplit2.py, t_stepB.py, the energy-lemma checks).

## Context
- AH_n ⇒ H_n ⇔ SV_n ⇒ the sharp Werner bound ⇒ NPT bound entanglement in d = 3.
- The induction peels one site c. Two of the three cases are PROVED:
  - **Orthogonal supports at c** (Tr_c(|v₀⟩⟨u₀|) = 0): Theorem B, from AH_{n−1} and H_{n−1}, via the energy lemma e₁ ≥ (1+t)ε₁ + t(P−Q)² (t ≤ 1/√2).
  - **Common line at c** (spectator): Theorem A, from AMAH_{n−1}.
- **Open:** the overlap site, minimal form u₀ = a⊗α, v₀ = b⊗β with 0 < |⟨a,b⟩| = γ < 1 and α, β arbitrary. There z_{S∪c} = t(ζ_N − γζ_I).
  - Sector-wise convex splitting fails by up to 5% (O5).
  - AMAH on the letter slices fails by 1.3–5.6%.
  - The agent conjectures a HYBRID energy lemma interpolating between (E*) and the AMAH energy accounting, giving AMAH_{n−1} ⇒ AMAH_n.

## Tasks
1. **Find the hybrid energy lemma.** It should reduce to (E*) at γ = 0 and to the AMAH accounting at γ = 1, and keep the anchor coherent (O1: splitting a superposed anchor fails) and the phase relation inside each sector (O4).
   - Test it numerically at n = 2, 3 for γ ∈ {0.1, 0.3, 0.5, 0.7, 0.9, 0.99}, with adversarial α, β, u₁, v₁ and fixed nonzero overlap angles.
   - Also test the Bell frame, GHZ, C_k, the block family, and the O1/O3 configurations.
2. **Prove it, and with it the overlap-site step.**
3. **Assemble the full induction.** Check that the three cases (orthogonal, overlap, common line) cover a general site after a suitable local basis choice. Also check what is needed for anchors that are NOT product at c (u₀ = Σ_i |i⟩α_i with overlapping supports): does a local unitary / Schmidt reduction at c bring every case to one of the three? Write the induction AMAH_{n−1} (+ H_{n−1}) ⇒ AMAH_n precisely, and identify the base cases needed (AMAH₁ is proved; AH₂ needs the "phased L1", which another agent is working on).
4. If something fails, give the exact counterexample and the sharpest true replacement.

## Rules
- Work only in lemma/agentOVL/; `python3 -I`; no files over 10MB; do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
