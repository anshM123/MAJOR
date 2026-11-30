# User's results, 30 Nov 2026 (11): product-free equality families, a Schur-complement product theorem, quantitative bounds, slice algebra (taken as given)

Notation: slice = {Tr_J C = 0 for all |J| ≥ 2}; S₁ = Σ_i‖Tr_iC‖²; B(x,y) = ε^{⊗n}(x⊗y) with ε†ε = I − F.

## 1. Exact equality families with both planes product-free (P₁ = 2/3)
(a) **Spectator family.** C = (|0⟩⟨0| + |1⟩⟨1|) ⊗ |x⟩⟨y| with x = φ⊗|22⟩ and y = |22⟩⊗φ, where φ = (|00⟩+|11⟩)/√2. Iterating gives d_prod → 1. These examples use removable zero-density spectators.
(b) **Skew family, with the click spread uniformly.** Take e_i = the binary word with a single 1 at site i, and h_i its complement. Set C_M = Σ_{ij} M_ij |e_i⟩⟨h_j| with M skew-symmetric.
   - Tr_{ij} C_M = (M_ij + M_ji)|0^{n−2}⟩⟨1^{n−2}| = 0, and S₁ = 2Σ_{i≠j}|M_ij|² = 2‖C‖².
   - Rank-2 example: M_ij = (ω^j − ω^i)/n. Both planes are product-free for n ≥ 3, and every site is the unique click with probability 2/(3n).
   - With M = uwᵀ − wuᵀ, every slack term vanishes in every range basis: B(x, C*x) = 0, and the singular values are equal. The distance d can be prescribed.
=> Slack measured only by product distance cannot close the argument, even after spectator removal (see the skew family).

## 2. Product-vector theorem for the full Werner form, no slice needed (tensor-stable Schur complement)
- **Statement.** For 0 ≤ s ≤ ½: if rank C ≤ 2 and ran C or ran C* contains a product vector, then q_{n,s}(C) ≥ 0 for every n.
- **Proof idea.**
  - Set W = I − s|Ω⟩⟨Ω|, R = W^Γ = I − sF, D = ⟨0|W|0⟩, and M = W(|0⟩⟨0| ⊗ D^{−1})W.
  - Local inequality: −R ⪯ M^Γ ⪯ R. Check it sector by sector; the both-nonzero sector needs s ≤ ½.
  - Hence R^{⊗n} − (M^Γ)^{⊗n} ⪰ 0, so L = W^{⊗n} − M^{⊗n} is PPT.
  - Complete the square: q = ‖G_pp^{1/2}v + G_pp^{−1/2}G_pa b‖² + ⟨a,b|L|a,b⟩ ≥ 0.
- (Compare with the repo's product-ray theorem in support-and-projector-notes, and agent N's Theorem N2.)

## 3. Quantitative bounds, independent of n
- **Cross term.** |⟨B(z,v),B(a,b)⟩| ≤ ‖z‖_π (projective norm) ≤ μ + Σ_{|S|≥2} 2^{(|S|−1)/2}‖z_S‖ (QP). This loses exponentially in n.
- **n-independent slice bound.** If d = d(ran C), then S₁/‖C‖² ≤ (√(2/3)√(1−d²) + d/√3)²·3, i.e. S₁ ≤ 2 − d² + 2√2·d√(1−d²).
- **Consequence at s = 2/5.** q_{n,2/5} ≥ 0 on the slice whenever d(ran C) or d(ran C*) ≤ (√10 − 2)/6 ≈ 0.1937. So a negative single-click witness at s = 2/5 must have both planes separated from the product variety by at least 0.1937.
- **Slack-adjusted theorem (2).** 2s₁s₂(|X| − 1) ≤ 𝒮 + 3Sα + 4s₁²L(d), with L(d) = d² + 2d√(1−d²) + 3d.
- **Absorption criterion (QA).** The endpoint holds if ℒ ≥ 2s₁s₂E(z). Here ℒ = 0 on family 1(b), so this cannot close the argument alone.
- **Obstruction to any unconditional four-vector estimate.** ⟨B(z,h),B(w₀,w₀)⟩ = cos θ + sin θ/(2√2) > 1. So the slice relations must be used jointly on all four vectors.

## 4. Slice algebra
- **Flattening constraint (7).** For each pair J: s₁Z_JB_J† + s₂A_JV_J† = 0. Hence rank[Z_J A_J] + rank[B_J V_J] ≤ 18, so feasible slice operators are highly non-generic for n ≥ 5.
- **Disjoint-slice theorem.** Suppose that for every pair J, either ran Z_J ∩ ran A_J = 0 or ran B_J ∩ ran V_J = 0. Then each dyad is individually pair-traceless, and S₁ ≤ 2‖C‖² follows by rank-one positivity plus the triangle inequality.
- **Cancellation-graph inequality (8).** Put t = s₁² Σ_{|J|≥2} (−1)^{|J|}‖Tr_J D₁‖² (the same value arises from s₂D₂) and S_B = s₁²‖B(z,b)‖² + s₂²‖B(a,v)‖². Then S₁(C) ≤ 2S + 4t − 2S_B.
  - The full single-click EP follows if 2t ≤ S_B.
  - The s = 2/5 case follows if 2t − S_B ≤ S/4.

The user also holds full proofs, including one using a "quantitative comparison retaining slice relations".
