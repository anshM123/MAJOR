# Agent P1X: prove lemma P1× (the last missing piece of the AH₂ base case)

READ FIRST: lemma/agentPL1/RESULTS.md (the full reduction; definitions of T_U, S_U, ⟨·,·⟩_det; the d = 2 reduction P1×_A + P1×_B ⇒ GSL′ ⇒ AH₂(1)) and lemma/agentAH2/PROOF.md (the proof of P1 via the marginal/Uhlmann/Wootters roof). Reuse lemma/agentPL1/pl.py.

## Target
**P1× at d = 2 (sites A, B, each C²):**
  ℓ_A(C) ≥ −½‖T_U‖‖T_V‖ + ½|⟨S_U, S_V⟩_det|, and the mirror statement for ℓ_B.
Notation follows agentPL1: C = UV† of rank 2, T_U = U0ᵀεU1 − U1ᵀεU0, S_U = U0εU1ᵀ − U1εU0ᵀ, ⟨S, S′⟩_det = TrS·TrS′ − Tr(SS′). Re-derive and check all of it numerically first.
- Numerically tight (min slack ~1e−12).
- At X = Y it is the concurrence-sharp P1, which is proved via Wootters.

## Then
1. Prove P1× at d = 2, giving AH₂(1) at d = 2, hence AH₂ for qubit sites and all t ∈ [0,1].
2. Extend to d = 3, which is what is actually needed. Either:
   - compress the qutrit problem to 2×2 sub-blocks (compression gives ℓ_AB ≥ −2Σ_J|det N_J|), with a P1× correction summed over B-site pairs; or
   - prove GSL′ at d = 3 directly.
   Test any d = 3 statement numerically first.

## Suggested routes for P1× at d = 2
- (i) Follow P1's roof proof (marginal + Uhlmann/Takagi), tracking the rank-2 slack √Q − C that P1 discards, and show it dominates ½|⟨S_U, S_V⟩_det|.
- (ii) Reduce by symmetry (local SU(2)×SU(2), logical GL(2)), then use an exact algebraic certificate. Hermitian SOS certificates do not exist for P1/L1, so use a non-SOS argument: a discriminant, or a Schur complement with case splits.
- (iii) Look for an identity ℓ_A(C) + ½‖T_U‖‖T_V‖ − ½|⟨S_U, S_V⟩_det| = (manifestly nonnegative).

## Rules
- Work only in lemma/agentP1X/; `python3 -I`; no files over 10MB; do not commit. cvxpy is available.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
