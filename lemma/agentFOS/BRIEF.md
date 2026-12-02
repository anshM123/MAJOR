# Agent FOS: prove FO♯ at d = 2 as a two-qubit-marginal (Pauli) problem

READ FIRST: lemma/agentT23/RESULTS.md and PROOF.md (Lemma 4: closed Bloch forms (D^j)² = (3 − a_j + a_k + a_l + τ_j − τ_k − τ_l)/8 and (D^{ABC})² = (Στ − Σa − 1)/8; FO♯ depends only on the marginals ρ_jL); lemma/agentAH3/RESULTS.md (the statement of FO♯: Σ_j δ_j ≤ Σ_j D^jD^j − 3D^{ABC}D^{ABC} at t → 0, with −3 sharp; the families F2, F3); lemma/agentCGSL/star.py and lemma/agentSV/NOTES.md (the proved star monogamy Σ_j‖T_jL‖² ≤ 3 via Latin-square anticommuting families); lemma/agentCG3/PROOF.md (G₁ via per-sector Wootters plus Osborne–Verstraete).

## Target
FO♯ at d = 2, n = 3, for GENERAL frames (u ≠ v, arbitrary per-sector SL(2) choices, i.e. the CGSL/g form; check the exact form in agentT23 and agentAH3). The u = v case with a shared positive-diagonal M already follows from star monogamy.

## Approach
Express every quantity through the Pauli/Bloch data of the two-qubit marginals ρ_jL (and σ_jL for v), as in Lemma 4. Then:
- try anticommuting-family (Clifford) bounds on suitable sets of cross expectations; Σ⟨O⟩² ≤ 1 per family and its bilinear Cauchy–Schwarz version |Σ c_i⟨ψ|O_i|φ⟩|² ≤ ‖c‖² for anticommuting families;
- or reduce by local unitaries to a small number of parameters and give an exact algebraic proof.
Test every candidate on F2, F3, GHZ, Bell and random frames FIRST.

## Rules
- Work only in lemma/agentFOS/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
