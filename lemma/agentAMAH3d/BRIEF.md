# Agent AMAH3d: prove AMAH₂(1) at d = 3 (the family phased L1 for qutrits)

READ FIRST: lemma/agentMX/PROOF.md and RESULTS.md (family P1×, the family AB lemma at d = 2, AMAH₂ at d = 2, and what fails at d = 3); lemma/agentP1X/PROOF.md (the AH₂(1) proof at d = 3: Schmidt-adapted AB bound, two-point lemma, single-plane P1× at (2,3)); lemma/agentAUDIT/AUDIT.md. Reuse the scripts in agentMX (split3.py, fp84.py, f2p.py) and agentP1X.

## Target
AMAH₂(1) at d_A = d_B = 3 for family sizes K = 2, 3 (K = 3 is what the n = 3 step needs); all K if possible. Together with the proved AMAH₂(0) and affinity in t, this gives AMAH₂(t) at d = 3.

## Known
- **NUMERICAL:** the strong split form holds at d = 3 (min slack ~0).
- **PROVED for families:** single-plane P1× at (2,3), when the planes are the anchors' B-supports. It holds numerically for an arbitrary B-plane.
- **FAILS:** P1X's two-point construction for families (best ratio 1.044 > 1).
- **The obstruction:** P1X's Schmidt-adapted AB step diagonalises the antisymmetric tensor Ξ ∈ Λ²A⊗Λ²B. For families, Ξ gets an extra Λ²(C^{1+K}) index.

## Ideas
- (i) Prove family single-plane P1× for ARBITRARY B-planes, then find a family AB bound that only needs a decomposition into planes with weights, not a simultaneous Schmidt diagonalisation.
- (ii) Use that at d = 3, Λ²C³ ≅ C³ (the Hodge dual), so planes correspond to vectors. The AB term becomes a bilinear form on C³⊗C³ with a family index; use an SVD of that 3×3K matrix instead of a Schmidt decomposition of Ξ.
- (iii) Reduce K: show the worst case of the family AB bound occurs at K ≤ 2, or at a family of rank ≤ 2, by convexity.
Test every candidate adversarially first (K = 2, 3; Bell, GHZ, product-spectator and overlap anchors).

## Rules
- Work only in lemma/agentAMAH3d/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
