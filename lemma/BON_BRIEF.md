# Lemma BON (rank-one core): self-contained brief

> **CORRECTION (agent BON, lemma/agentBON/BON.md):** BON is FALSE for local dimension d ≥ 5. The rank-one counterexample at n = 4 reaches S₁ − S₂ = 1.024 at d = 5 and 1.036 at d = 6 (numerical, checked three ways). The claim below that BON is "dimension-free" is wrong.
> - Proved: rank one for d = 2 (all n), d = 3 (n ≤ 7), and d = 4 (n ≤ 5) (Theorem A); every X for qubits (Theorem B).
> - Open: rank one at d = 3 with n ≥ 8, and d = 4 with n ≥ 6.
> - Single-click EP itself is NOT refuted, but any proof of it must use d ≤ 4. For the endgame, work on the d = 3 (2,2) slice case directly.

BON is a sharper, dimension-free target that implies single-click EP. It was found by the single-click agent; see lemma/agentSC/SC.md.

## Notation
- X is any operator on H₁ ⊗ … ⊗ H_n (any local dimensions).
- S₁(X) = Σ_i ‖Tr_i X‖²_F.
- S₂(X) = Σ_{i<j} ‖Tr_{ij} X‖²_F.
- ‖X‖₁ is the trace norm.

## Conjecture BON
For every X, in any dimensions:

    S₁(X) − S₂(X) ≤ ‖X‖₁².

## Why it matters
- On the single-click slice (Tr_J C = 0 for |J| ≥ 2) we have S₂ = 0. At rank 2, ‖C‖₁² ≤ 2‖C‖². So BON gives Σ_i‖Tr_i C‖² ≤ 2‖C‖², which is single-click EP.
- Single-click EP excludes every delocalised single-click obstruction.
- For rank 2, BON also gives a robust law usable when few multi-clicks occur: E[K] ≤ 2/3 + 3·E[C(K,2)].

## Known
- **n = 2:** this is exactly Wu–Zou (arXiv:2608.02647), Thm 1.1, ‖Tr₁X‖² + ‖Tr₂X‖² ≤ ‖X‖₁² + |Tr X|². At n = 2, S₂ = |Tr X|².
- **Rank one, n ≤ 3:** proved (see the measure argument below).
- **Numerics:** the maximum of (S₁ − S₂)/‖X‖₁² is 1.0000 in every case tested:
  - (n, d, rank) = (3,3,6), (4,2,8), (4,3,4), (3,4,6), (5,2,6), (6,2,4);
  - rank one at (4,3), (5,3), and n = 4..7 with d = 2.
- **Unlike FO1, BON is dimension-free.** Single-click EP holds numerically for d = 2..6, including d = 5, where FO1 fails.
- **Proofs that cannot work:**
  - The Wu–Zou SVD template fails for n ≥ 4: its bilinear form reaches 2 on SVD-orthogonal rank-one pairs, although BON still holds.
  - The bilinear absolute version |B(R,S)| ≤ ‖R‖₁‖S‖₁ is false: R = S = |0⁴⟩⟨0⁴| gives −2. Only the one-sided quadratic form can hold.
  - Combinations of local separable witnesses cannot certify it from fewer than n sites.

## The cleanest open core: rank-one BON
Take X = xy† with unit vectors x, y ∈ H^{⊗n}, and let w = x ⊗ y on two copies. Let F_i swap the two copies at site i.
- **Swap trick:** ‖Tr_J(xy†)‖² = ⟨w, F_J w⟩, where F_J = ∏_{i∈J} F_i.
- **The conjecture becomes:**

      ⟨w, (Σ_i F_i − Σ_{i<j} F_iF_j) w⟩ ≤ 1   for every PRODUCT vector w = x ⊗ y,

  or equivalently, expanding the square,

      ‖(Σ_i F_i − 1) w‖² ≥ n − 1.

- **Measure form.**
  - The commuting projectors (1 − F_i)/2 define a probability law μ on antisymmetric-site patterns B ⊆ [n]. Let k = |B|.
  - Σ_i F_i acts as n − 2k on the pattern-B sector, so the claim is E_μ[(2k − (n−1))²] ≥ n − 1.
  - Equivalently, 4Var(k) + (2E[k] − n + 1)² ≥ n − 1, where E[k] = (n − Σ_i Tr ρ_i^x ρ_i^y)/2.
  - In words: a product vector x ⊗ y cannot put too much antisymmetric-count weight near the middle value (n−1)/2.
- **Tight cases:**
  - x = y a product state gives k ≡ 0 and the value (n−1)². For x = y entangled, ⟨F_i⟩ = Tr ρ_i² < 1, so k is not identically 0;
  - x = |0^n⟩, y = |1^n⟩ gives k ~ Bin(n, ½) and the value n + 1;
  - the numerical maximum of the original ratio is exactly 1, so equality is attained somewhere. Finding the equality cases is a good first step.
- **What is not enough:** positivity of μ together with nonnegativity of its Fourier coefficients μ̂(J) = ⟨w, F_J w⟩ ≥ 0. A linear program over such μ reaches 4/3, 5/3, …, 2.59 for n = 4..12. The proof must use that w is a PRODUCT x ⊗ y across the two copies, i.e. genuinely two-copy structure. One example: the joint law of all the F_J-expectations is constrained by x and y each being one vector.

## Suggested attacks
1. **Schur–Weyl / representation theory.** w = x ⊗ y lies in H^{⊗n} ⊗ H^{⊗n}, and the F_i generate (ℤ₂)^n. Write x ⊗ y = ½[(x⊗y + y⊗x) + (x⊗y − y⊗x)] globally, which is symmetric/antisymmetric under the GLOBAL swap F_{[n]}. Relate the global parity to the local pattern counts, since F_{[n]} = ∏F_i has eigenvalue (−1)^k.
2. **Induction on n.** Split off site n: x = Σ_a |a⟩ ⊗ x_a and y = Σ_b |b⟩ ⊗ y_b. Then Σ_i F_i − Σ_{i<j} F_iF_j = (rest on n−1 sites) + F_n(1 − Σ_{i<n} F_i). Look for a recursion with a slack term.
3. **Uncertainty-relation view.** The quantity is ⟨(1 − F_i)(1 − F_j)⟩-type correlations. Relate it to purities: ⟨F_J⟩ = Tr ρ_J^x ρ_J^y. The claim becomes an inequality on the overlaps Tr(ρ^x_J ρ^y_J) over all J with |J| ≤ 2: Σ_i Tr ρ^x_iρ^y_i − Σ_{i<j} Tr ρ^x_{ij}ρ^y_{ij} ≤ 1. For x = y this is the known-type inequality Σ_i Tr ρ_i² − Σ_{i<j} Tr ρ_{ij}² ≤ 1. Prove that case first; the subadditivity/Bonferroni flavour suggests an inclusion–exclusion argument.

## Deliverable
A proof of rank-one BON for all n, or a counterexample at n ≥ 4. The case x = y is a useful first milestone. After that, extend to general X via the trace norm: X = Σ σ_k x_k y_k†, then use convexity or a two-copy argument.
