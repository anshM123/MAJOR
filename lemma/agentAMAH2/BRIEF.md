# Agent AMAH2: prove AMAH at two copies (d = 3)

READ FIRST:
- lemma/agentLIFT/RESULTS.md and PROOF.md: the definition of AMAH, Theorem A (spectator lifting needs AMAH on the core), Theorem 1 (AMAH at one site, proved), and the obstructions.
- lemma/agentP1X/PROOF.md and lemma/agentAUDIT/AUDIT.md: the now-AUDITED proof of AH₂ at d = 3 for all t ∈ [0,1] (reformulation, affinity in t, P1, W2, two-point lemma, GSL′).
- lemma/agentSV/NOTES.md: the overall route.

## Target: AMAH₂ at d = 3, t = 2/3 (ideally all t ∈ [0,1])
For a fixed anchor pair (u0, v0) and a family (u^k, v^k), k = 1..K, in C³⊗C³:
  Σ_k Σ_{S≠∅} |z_S(u0,v0;u^k,v^k)| ≤ t·√(Σ_k‖u0∧u^k‖²)·√(Σ_k‖v0∧v^k‖²) + √(e0 · Σ_{k,l} e(u^k, v^l)).
Use exactly the definition in agentLIFT, and double-check it. With K = 1 it is AH₂, which is now proved.

## Why it matters
- Theorem A lifts AMAH on an m-site anchor core to AH_n for (core)⊗(common product).
- The induction step for a "common line" site needs AMAH_{n−1}.
- AMAH₂ is the first open base instance.

## Approach
1. **Numerics first:** an adversarial search at d = 3 with K = 2, 3, fixed nonzero overlap angles, and the killer families. agentLIFT reports AMAH tight with no violation at n = 2; re-confirm this.
2. **Try to lift the AH₂ proof** (P1 / W2 / two-point lemma / GSL′) to families. The reformulation in agentAH2 turns AH into a statement about rank-one A = αu0v0† and B = βu1v1† with phases. For families, B becomes a sum over k with a joint budget; see whether the phased-L1 machinery handles a K-term family via a direct sum / ancilla register (cf. "inert ancillas" in agentLIFT).
   - Key question: is AMAH₂ just AH₂ applied to a dilated frame (u^k ⊗ |k⟩) with an inert ancilla? If yes, prove the dilation identity and you are done.
3. If not, find the sharpest obstruction.

## Rules
- Work only in lemma/agentAMAH2/; `python3 -I`; no files over 10MB; do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
