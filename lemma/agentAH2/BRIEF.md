# Agent AH2: prove AH at two copies (finite base case)

READ FIRST: lemma/agentSV/NOTES.md (especially the SV₂ proof) and lemma/SUPER_PROMPT_SV.md. Reuse lemma/agentSV/ah.py.

## Statement (AH₂)
For ARBITRARY u0, u1, v0, v1 ∈ C³⊗C³ (unnormalised, non-orthogonal), with t = 2/3, L_S = Π_{j∈S}(I − F_j), z_S = t^{|S|}⟨u0 v1|L_S|u1 v0⟩ and e_a = ⟨u_a v_a|Ẽ|u_a v_a⟩ (Ẽ = ⊗(I + t(I−F)) − I):

  |z_{1}| + |z_{2}| + |z_{12}| ≤ t·‖u0∧u1‖·‖v0∧v1‖ + √(e0·e1).

## Known
- H₂ (the same with |z₁ + z₂ + z₁₂|) is PROVED, via SV₂. SV₂ uses L1: ‖Tr₁C‖² + ‖Tr₂C‖² ≤ ‖C‖² + ½(‖C‖_*² + |TrC|²) for rank ≤ 2, from a balanced factorisation, a polarisation identity and the nuclear norm. The proof is in NOTES.md.
- AH₂ is numerically tight (adversarial min slack ~1e−9) but unproved.
- AH₁ is proved, by a one-site von Neumann singular-value argument.
- AH tensorises over factorised blocks, so AH₂ holds for product vectors.
- AH holds on no-recombination codes (2×2 determinant identity per pair).

## Task
Prove AH₂ in full. Ideas:
- (i) Show that H₂ with arbitrary sector phases, |Σ λ_S z_S| ≤ RHS for |λ_S| = 1, follows from H₂ applied to modified vectors (local unitaries, conjugations, or partial transposes that rotate sector phases independently).
- (ii) Run the SV₂ proof with signs inserted per sector.
- (iii) Reduce by symmetry (U(3)⊗U(3) acting on the sites, and the logical GL(2) freedom) to a low-dimensional problem and prove it with an exact SOS / Schur-complement certificate.
Test candidates numerically first: random non-orthogonal, Bell frames, GHZ, and the 4.1 recombination example u0 = |00⟩, u1 = |01⟩, v0 = |10⟩, v1 = |11⟩. If AH₂ is false, give the exact counterexample.

## Rules
- Work only in lemma/agentAH2/; `python3 -I`; no files over 10MB; do not commit.
- Never modify /home/user/anshm123/werner-npt-research.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md and return a concise summary.
