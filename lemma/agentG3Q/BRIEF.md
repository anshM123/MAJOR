# Agent G3Q: prove G₃ = CGSL₃(1) for qubit sites (d = 2). With the proved G₁ this gives full qubit CGSL₃.

READ FIRST: lemma/agentCG3/RESULTS.md and PROOF.md (the G₁ proof via per-sector Wootters plus Osborne–Verstraete CKW; the reformulation g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖_op); the interlacing chain; the refuted routes); lemma/agentAH3/RESULTS.md (the exact families F1, F2, F3; why the P1/GSL template cannot reach t = 1); lemma/agentSV/NOTES.md (the CGSL section).

## Target (d = 2, n = 3)
G₃: Σ_j g(P_j) + Σ_{j<k} g(P_{jk}) + g(P_{123}) ≥ −2, where g(P_{123}) = −2|det N| ≤ 0 (top sector has rank one).
- Tight families: GHZ, F1, F2, recombination, Bell. In F1 and F2 the POSITIVE single-site sectors (+1, +1) are essential.
- REFUTED: negative-only sector bounds plus monogamy; submodularity; pair uniform monogamy; CKW with a 4-tangle term. A proof must keep the positive ‖τ‖₁ parts.

## Ideas
- A "multi-swap monogamy" inequality on the logical qubit L that keeps the positive parts. CGSL is an entanglement-swapping inequality (realigned ω_U⊗ω_V); find the right monogamy identity for 1 + 3 qubits that includes trace-norm (‖τ‖₁) terms.
- Anticommuting-family / Clifford bounds: a Latin-square family proof gave the star correlation monogamy Σ_j‖T_{jL}‖² ≤ 3 for all 4-qubit states (lemma/agentCGSL/star.py). Try to express each g(P_S) through Pauli expectations and bound the full sum with anticommuting families, which retain signed (positive) contributions.
- Use the interlacing of τ_S along S → S∪j.
Test every candidate on F1, F2, GHZ, recombination, Bell and random/adversarial frames FIRST.

## Rules
- Work only in lemma/agentG3Q/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
