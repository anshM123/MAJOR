# Round 2: five prompts for parallel chats

Paste the COMMON PREAMBLE from GPT_PROMPTS.md, then the UPDATE below, then ONE task (A2–E2).

---

## UPDATE TO THE PREAMBLE (paste after it)

**Also proved for all n at the sharp margin R_n ≥ μ_n (use freely):**
8. Planes containing a product vector, or a tensor product of single sites and maximally entangled qutrit dimers. This includes some product-free planes.
   - Method: the shifted pinned Schur invariant (B3): P⊥(R − μ_n I − T_μ)P⊥ ⪰ 0 with T_μ = Σ_ℓ 3^{−ℓ} D_ℓ^{⊗n}. It propagates at the full sharp margin, but it needs an anchor vector to factor through.
9. W-type planes, product spans with one locally orthogonal pair, and common product spans.
10. H₁ ranges with c ≤ 4, or d_max ≥ 4/5, or at most one site block of rank 2.
11. SCI_κ with κ = 2/15 for ranges in Sym^n(E), dim E = 2, with arbitrary co-range.

**Also dead:**
- The slice-dimension dichotomy. Counterexample D1 has 3-dimensional slices at every site: R₃ = 43891/205135 < 27/125 for every replacement C′.
- The block-diagonal-relative and marginal-relative Schur invariants (81/353 < 1/3).
- On the bounded-block family κ_n = (4^n − 2)/(4^n + 1) → 1, so the required κ does NOT go to 0 there.
- Near-equality occurs away from the equality set: distance 0.1 with R → 1.0662μ_n. A stability theorem must allow this.

---

## TASK A2: SCI_κ for generic rank-2 C

(SCI_κ) R_n(C) − μ_n ≥ κ(1−s)·(m(C) − μ_{n−1}), where m(C) is the minimum over sites i and over generalised contractions C′ (A, B : ℂ²_L ⊗ ℂ³_i → ℂ²) of R_{n−1}(C′).

1. Numerically compute the smallest κ that holds on:
   - random rank-2 C at n = 3, 4, 5;
   - the D1 counterexample and its perturbations;
   - the near-equality stability family.
   Is inf κ > 0?
2. Fix a site i. The contraction space is a C-dependent space of 6×6 matrices Aᵀ B̄ of rank ≤ 2. Write SCI_κ as "a positive combination of compressions dominates F_L ⊗ W_i up to κ". Try to prove it with κ = 2/15 (or any fixed κ) using:
   - a twirl over U(3)_i × U(2)_L;
   - the qubit-symmetric proof as a template (bosonic margin, then Young columns, then a separable spare-site contraction).
3. Report the exact obstruction if κ → 0 on some family.

## TASK B2: the pinned Schur invariant without an anchor

B3 proves the sharp margin whenever the plane contains a product vector, or a singleton/dimer tensor.

1. **Larger anchors.** Does B3 still close if the anchor is a tensor product of k-site blocks, each block an arbitrary vector on (ℂ³)^{⊗k} with k ≤ 3? Find the condition on the block, e.g. whether its own one-block R must exceed something. Test numerically first.
2. **Approximate anchors.** If the plane contains a vector v at distance δ from a product (or dimer) vector, find the error term in B3 and whether it is absorbed by the slack. Use the tilted-spectator slack (2/3)μ_n sin²θ as the model.
3. **Anchor-free planes.** Compute the minimum of the B3 quantity on random planes at n = 3, 4 with no anchor. Is B3 TRUE there even though the proof does not reach it? If so, look for a C-dependent anchor, e.g. a best product approximation of a range vector, that makes the induction close.

## TASK C2: H₁ with two heavy sites

Setting: range ⊆ H₁ with site blocks V_i (2×2), Σ V_i†V_i = I₂, and sector operator K_c = rI + s·Vac − sT + s²α†α, target K_c ⪰ (1/5)r^c I. Already proved: c ≤ 4, d_max ≥ 4/5, and at most one rank-2 block.

1. Reduce to a core: two sites carrying substantial rank-2 blocks, with the rest absorbed by the shared-frame (SF) or collective-resolvent (RL) lemmas. State the exact two-site core inequality.
2. Prove the core, numerically first, over all (V₁, V₂) with V₁†V₁ + V₂†V₂ ⪯ I₂.
3. Then do three or more heavy sites by induction on the number of heavy blocks.

## TASK D2: the Hadamard 4×4 inequality

For independent, non-orthogonal product spans, the sharp margin reduces to

  ⊙_i H_i ⪰ μ_n ⊙_i G_i  (Hadamard products of 4×4 site matrices).

1. Write H_i and G_i explicitly in terms of the site Gram data. Check the inequality numerically at n ≤ 8, including adversarial searches.
2. Try Schur-product monotonicity: if H_i ⪰ c_i G_i with Π c_i ≥ μ_n, the product inequality follows. Find the best local c_i. It will be (3/5) at most sites; find where it fails and how much the bad sites cost.
3. If local factors are not enough, try a two-site grouping or a 4×4 → 2×2 compression that keeps the rank-2 structure.

## TASK E2: counterexample hunt beyond the proved classes

A rank-2 C with q_{n,2/5}(C) < 0 settles the problem the other way.

Search where none of the proofs reach:
- planes with 3-dimensional slices at every site (the D1 family), perturbed and tensored up to n = 8 by closed forms;
- anchor-free planes (no product, singleton or dimer vector in range or co-range);
- H₁ ranges with ≥ 2 heavy rank-2 blocks at n = 14–20;
- independent non-orthogonal product spans with many sites.

Report:
- the minimum of R_n/μ_n found in each family;
- any value below 1, in exact arithmetic;
- the closest approach to 1 away from the equality set.
