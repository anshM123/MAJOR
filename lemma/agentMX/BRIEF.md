# Agent MX: prove FP1 via the matrix inequality (MX), then attack the family phased L1

READ FIRST: lemma/agentAMAH2/RESULTS.md and PROOF.md (the definition of FP1, the normal-form reduction, (MX), the weak FP1, and why P1's roof proof fails for families); lemma/agentAH2/PROOF.md (the P1 proof); lemma/agentP1X/PROOF.md (the AH₂(1) proof via the GHZ normal form, Ky Fan/Takagi and the two-point lemma). Reuse the scripts in lemma/agentAMAH2/.

## Target 1: (MX)
For 2×2 matrices U_k, W_k (k = 1..K), with X⁰ the traceless part of X:
  Σ_k |⟨W_k, U_k⟩| ≤ √(Σ_k‖U_k⁰‖²)·√(Σ_k‖W_k⁰‖²) + √(2·Σ_{k,l}‖W_l U_k‖²).
Re-derive it from FP1 at p₀ = p₁ and double-check the definitions. Numerically tight. Then do FP1 for general p₀ ≠ p₁ (the normal form u₀ = v₀ = √p₀|00⟩ + √p₁|11⟩). Prove FP1 for K = 3 at least, which is all the n = 3 step needs.
- Hints:
  - It is also a fidelity inequality (see agentAMAH2).
  - The Wootters roof step is false for families, so avoid convex-roof decompositions.
  - Try a direct matrix argument: von Neumann or Ky Fan inequalities on the stacked operators [U₁; …; U_K], or a Schur-complement / operator Cauchy–Schwarz on Σ_k U_k ⊗ W̄_k.

## Target 2 (if Target 1 is done): the family phased L1, AMAH₂(1)
The family breaks the logical GL(2) symmetry used in the AH₂(1) normal-form proof. Find the right family normal form or a stronger statement (FD₂, which depends only on the Gram matrices, is numerically tight) that restores enough symmetry.

## Rules
- Test every candidate numerically first (adversarial, K = 2, 3, 4).
- Work only in lemma/agentMX/; `python3 -I`; no files over 10MB (do NOT save torch tensors larger than 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
