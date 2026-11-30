# Lemma M (matching case of the single-click bound): brief for the user's agents

## Setting
- C = s₁x₁y₁† + s₂x₂y₂† is a rank-2 operator on (ℂ³)^{⊗n}, written in its SVD frame.
- **Slice condition:** Tr_J C = 0 for every |J| ≥ 2.
- **Sectors:** for T ⊆ [n], P_T is the projector onto the sector with clicks exactly at T.
- **Even-sector hypergraph 𝓗:** T is a hyperedge, with |T| ≥ 2 and |T| even, whenever P_T(x_a y_b†) ≠ 0 for some a, b ∈ {1,2}.
- **Facts already proved** (user_notes/ABSORPTION.md, Addenda 18–19; take them as true):
  - Three-click sectors contribute 0 to t. All odd sectors are free (the pure odd-sector theorem).
  - The endpoint holds if 𝓗 is empty.
  - If χ_f(𝓗) ≤ 5/2, then q_{n,2/5} ≥ 0.
  - With no sectors above order 3, the endpoint ⟺ H₂ ≤ H₁ + 3H₃ + (2/3)S_B.

## Lemma M
Suppose every hyperedge of 𝓗 has size 2 and the hyperedges are pairwise disjoint, so 𝓗 is a matching {i₁j₁}, …, {i_m j_m}. Then

    Σ_i ‖Tr_i C‖² ≤ 2‖C‖²,

i.e. the full single-click endpoint at s = ½, and hence at every s ≤ ½.

## Why this is the right next step
- **The hypergraph theorem doesn't reach it at s = ½.** A matching is bipartite (χ_f = 2), so that theorem only gives q_{2/5} ≥ S/25. At s = ½ it gives the bound 4/5 on p₁, not the 2/3 we need.
- **The two-copy case is a theorem.** With one edge and n = 2, Lemma M is the known two-copy endpoint (Bharti–Gajjala–Haug arXiv:2607.24479 Thm 1.1; Song–Chen arXiv:2607.23416 Thm 5): ‖Tr₁C‖² + ‖Tr₂C‖² ≤ 2‖C‖² + ½|Tr C|², with Tr C = 0 here.
- **The obvious bounds fail.** The user's exact n = 2 example, C = zz† − aa† with z = (√99|00⟩ + |22⟩)/10 and a = |11⟩, is a single thick edge. There S_B/t is tiny, yet the endpoint holds. So the matching case cannot follow from S_B-charging; it has to use the two-copy theorem on each edge.
- **It is the building block.** Every even-sector hypergraph contains matchings. A proof that "tensors" the two-copy theorem over disjoint edges is the template for the general even-sector bound.

## Suggested attack
1. **Separate the edges.**
   - Off the matched pairs, every pair and higher even sector vanishes. Odd sectors are free.
   - So the only negative contributions are the h₂-sectors living on the matched pairs {i_r, j_r}.
   - Write (H): q_{n,1/2}(C) = S_B + (3/2)h₁ + ½Σ_k [1 − (−2)^k] h_k. Here h₂ = Σ_r h₂^{(r)}, and h₄ etc. come only from unions of edges.
2. **Per-edge contraction.**
   - For edge r, apply the separable no-click contraction to all sites outside {i_r, j_r}, as in the user's hypergraph proof. This gives rank-≤2 two-site operators C_ν^{(r)}, mixed with weights.
   - Apply the two-copy theorem to each C_ν^{(r)}. They need not be on the 2-site slice, so use the full statement with the |Tr|² term.
   - Integrate to get a per-edge inequality: [h₂ on edge r] ≤ [h₁ on sites i_r, j_r] + [zero-click part] + (correction).
3. **Sum over edges.**
   - The edges are disjoint, so the h₁ budgets on different edges don't overlap.
   - Check whether the zero-click / |Tr|² terms are absorbed by S_B, or by the fact that p₀ + p₁ + (odd) = 1 on the slice.
4. **Test cases:**
   - the n = 2 thick edge above;
   - the skew family with u = (1,1,1,1)/2, w = (1,−1,1,−1)/2, whose graph is a matching (check);
   - padded tensor products of two-copy examples.

## Deliverable
A proof of Lemma M for every n, or a counterexample with a matching 𝓗. In either case, record the exact per-edge inequality that the contraction gives.
