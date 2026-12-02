# Agent LIN: prove G₃-Lin via explicit dual certificates (start at n = 2, then n = 3)

READ FIRST: lemma/agentG3Q/RESULTS.md and PROOF.md (the definition of F(Ψ), the sectors W_S, the duality certificate criterion with Z_S, the SDP numbers, the tight points, the refuted routes). Reuse lemma/agentG3Q's scripts.

## Target
G₃-Lin: F(Ψ) = Σ_{S⊆[n]} 2^{|S|}(‖Ψ|_{W_S}‖₁ − 2‖Ψ|_{W_S}‖) ≥ 0 for every Ψ ∈ Λ²H ⊗ Λ²H, H = (C²)^{⊗n}.
- Use agentG3Q's exact definitions (the W_S sectors, which norms).
- At n = 3 this implies G₃, hence full qubit CGSL₃ (G₁ is proved), hence the three-copy sharp Werner bound via CGSL ⇒ AH ⇒ SV. That is a check of the whole method.
- The real prize is a mechanism that works for all n.

## Plan
1. **n = 2 (36-dimensional):** prove F ≥ 0 exactly. Use the duality criterion: for each choice of unit vectors x_S, construct symmetric contractions Z_S with Π_{Λ²⊗Λ²}[Σ_S 2^{|S|}(Z_S − 2x_Sx_Sᵀ)] = 0.
   - Solve the SDP at many points and at the tight points, extract the structure of Z_S (closed form in x_S?), and prove it.
   - Alternatively, prove F ≥ 0 at n = 2 by symmetry reduction (local SU(2)⊗SU(2) and the swap structure).
2. **n = 3:** generalise the certificate structure. If Z_S can be written as a tensor product of n = 1 or n = 2 blocks plus corrections, that is the induction mechanism.
3. **All n:** state the general certificate, if one exists.
Test every intermediate statement numerically. If G₃-Lin is false somewhere, give the exact counterexample and check whether G₃ (the product case) survives there.

## Rules
- Work only in lemma/agentLIN/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit. cvxpy is available.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
