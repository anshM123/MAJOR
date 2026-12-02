# Agent RS: prove the refined star inequality (single-state 4-qubit monogamy), then its bilinear form

READ FIRST: lemma/agentFOS/RESULTS.md and PROOF.md (the definitions of τ_j, C^j_k, the Lemma 2 basis form, Theorem A, Prop B, the general identity excess = Σ_jΔ_j + S, the refuted shortcuts); lemma/agentCGSL/star.py and lemma/agentSV/NOTES.md (the star inequality Σ_j‖T_jL‖² ≤ 3, proved via Latin-square anticommuting families); lemma/agentCG3/PROOF.md (Osborne–Verstraete usage).

## Target 1: RS
For a pure 4-qubit state ψ = Σ_k u_k⊗|k⟩_L (sites A, B, C plus logical L) and every choice of local basis:
  Σ_{j∈{A,B,C}} [τ_j + ¼(C^j_0 − C^j_1)²] ≤ 3.
Check the exact definitions in agentFOS. RS is strictly stronger than the star inequality.

## Target 2
The bilinear form Σ_jΔ_j ≥ −S, which is FO♯ for general frames. With Theorem A and agentT23's Props 1–2, this would give the full first-order three-copy statement for qubits.

## Ideas
- Extend the anticommuting-family proof. The star inequality uses three 9-element families. RS adds concurrence-difference terms; express C^j_k through Pauli expectations of single basis vectors (C = |⟨u|σ_y⊗σ_y|ū⟩|-type), and look for a family-sum identity with slack that exactly pays ¼(C₀ − C₁)².
- Use the Osborne–Verstraete / CKW machinery on the 4-qubit state, combined with the star inequality.
Test every candidate numerically first (adversarial, plus GHZ, F2, F4 and W-type states).

## Rules
- Work only in lemma/agentRS/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
