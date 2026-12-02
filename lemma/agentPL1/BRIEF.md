# Agent PL1: prove the "phased L1" inequality (the last piece of the AH₂ base case)

READ FIRST:
- lemma/agentAH2/RESULTS.md and lemma/agentAH2/PROOF.md: the full reduction, Theorem P1 with its proof, and the refuted routes.
- lemma/agentSV/NOTES.md, the "SV₂ PROVED" section: the L1 proof via balanced factorisation, polarisation identity and nuclear norm.
- Reuse the scripts in lemma/agentAH2/.

## Target: AH₂(1), the phased L1
For rank-one A = αu₀v₀†, B = βu₁v₁† on C^{d}⊗C^{d} (d = 3, but try to prove it for all d) and unit phases λ₁, λ₂, λ₃, put C_i = A + λ_i B, so all C_i have the same two singular dyads, re-phased. Prove

  ‖Tr₁C₁‖² + ‖Tr₂C₂‖² + ‖Tr₁C₃‖² + ‖Tr₂C₃‖² ≤ ‖C₁‖² + ‖C₂‖² + ‖C₃‖² + |TrC₃|² + 2σ₁σ₂,

where σ₁σ₂ = |αβ|·‖u₀∧u₁‖·‖v₀∧v₁‖ (the same for all phases). Normalisation conventions are in agentAH2; double-check them.

## Facts
- With C₁ = C₂ = C₃ this is the PROVED L1: ‖Tr₁C‖² + ‖Tr₂C‖² ≤ ‖C‖² + ½(‖C‖_*² + |TrC|²).
- Numerically tight (~1e−9) at d = 2, 2×3, 3, 4. AH₂(t) FAILS for t > 1, so t = 1 is the edge.
- AH₂(t) is affine in t, and AH₂(0) is proved via P1. So AH₂(1) alone completes AH₂ for all t ∈ [0,1], including t = 2/3.
- **Stronger conjecture (II′), numerically tight:** |ζ_A| + |ζ_B| + |ζ_AB| ≤ D^A_U D^A_V + D^B_U D^B_V + Σ_S √(E^S₀E^S₁). On a non-degenerate tight family, the needed amount equals slack(P1_A) + slack(P1_B) exactly. So a proof must let the cross term ζ_AB draw on whichever site has spare P1 slack.
- **Refuted, do not use:**
  - independent phases per sector;
  - any fixed split of ζ_AB between the sites;
  - the slice/frame route for P1.

## Suggested attacks
1. Run the L1 proof with three different phases. The balanced factorisation and the logical rotation (making ⟨y_i, x_i⟩ = TrC/2) apply to one operator; with three re-phased operators, choose a common rotation, or show the polarisation identity still closes with per-operator rotations, paying ≤ 2σ₁σ₂.
2. Exploit the structure: C_i = A + λ_i B with FIXED rank-one A, B. Each side is a trigonometric polynomial in the λ_i. Reduce to worst-case phases analytically, then to a statement about the 2×2 Gram data of (u₀, u₁) and (v₀, v₁) plus partial-trace overlaps.
3. Prove (II′) via P1-type Ptolemy inequalities with a SHARED slack budget between sites, e.g. a three-term Ptolemy or a single Takagi decomposition covering both sites.
4. Last resort: symmetry reduction plus an exact SOS / Schur-complement certificate at d = 3.

Test every intermediate statement numerically (adversarial, d = 2 and 3) before proving it. Exact counterexample families to test: u₀ = |00⟩, u₁ = |01⟩, v₀ = |10⟩, v₁ = |11⟩ (and its mirror), the Bell frames, and P⊗|a⟩⟨b_θ|.

## Rules
- Work only in lemma/agentPL1/; `python3 -I`; no files over 10MB; do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Keep computations lean; another agent is running.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
