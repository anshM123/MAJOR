# User's results, 1 Dec 2026: matching case, Lemma M (taken as given)

**Hypothesis.** The even-sector hypergraph over all four dyads x_a y_b† is a matching. Higher odd sectors are allowed unless stated otherwise.

**Setup.**
- Compress through U ⊗ V̄ to 4×4 logical sector matrices M_T, with Σ M_T = I₄.
- Filter by L = √2·diag(s₁, s₂), then twirl. This gives M̃_T = a_T P + b_T Q, with P the projector onto φ = (|00⟩+|11⟩)/√2 and Q = I − P.
- Then Σa_T = Σb_T = 1, and the slice condition gives a_T = 0 for |T| ≥ 2.
- Define p = Σ_{|T|=1} a_T (so S₁ = 3p), b₁ = Σ_{|T|=1} b_T, and b₂ = Σ_{e∈𝓜} b_e.

1. **Weight test (P).** For w_i ∈ [−2, 4], ⊗(I − P_i + w_iP_i) is PPT. So (Σ_T ∏_{i∈T} w_i · M̃_T)^Γ ⪰ 0.
   - **Test A** (all w_i = −2): p ≤ 2/3 − b₁ + b₂ − (1/3)Σ_{odd |T|≥3} (1 + 2^{|T|}) b_T.
   - **Test B:** on each edge take (4,−1) or (−1,4) with equal probability; set w = 3/2 off the matching. This gives b₂ ≤ 2/15 − p/30 + b₁/10 + (1/5)Σ(f_T − 1)b_T.
   - **(M1)** Combining A and B: p ≤ 24/31, so S₁ ≤ (72/31)S. Positivity holds for s ≤ 31/72; at s = 2/5, q ≥ (11/155)S.
   - **(M2)** With no higher odd sectors, use weights (4,−2) on each edge: b₂ ≤ 2/27, so p ≤ 20/27. Positivity holds for s ≤ 9/20; at s = 2/5, q ≥ S/9.
   - Variant (M′): S₁/S ≤ 4/3 + (16/9)r with r = s₁s₂/S. This gives the endpoint when s₁/s₂ ≥ (4+√7)/3 ≈ 2.215. With odd sectors present the bound is S₁/S ≤ 4/3 + (32/15)r, giving the endpoint when s₁/s₂ ≥ (8+√39)/5 ≈ 2.849.
2. **Low-rank cancellation map.** Let 𝓛(H) = (Tr_e[UΣ^{1/2}HΣ^{1/2}V†])_e. If 𝓛 has a kernel on traceless Hermitian H, split C = C₊ + C₋ into two rank-one pair-traceless pieces; Minkowski then gives the endpoint. Open: 𝓛 detects all three logical Pauli directions.
3. **Theorem M₀ (b₁ = 0): endpoint proved.**
   - Every traceless logical dyad is singleton-free.
   - A rank-three argument gives Tr_iD = I_j ⊗ K. Then D factors across the pair, so each such dyad has at most one active pair.
   - By analyticity, that active pair is common to all of them.
   - Hence either (a) each SVD dyad is individually pair-traceless, which gives the endpoint; or (b) C = C_e ⊗ rs† and the two-copy theorem applies.
4. **Formal obstruction.** Take M_∅ = (7/27)P + (25/27)Q, M_{i} = 10/(27m)·P, M_e = 2/(27m)·Q.
   - This passes all sector, swap-sign and contracted two-copy tests, but has p = 20/27 > 2/3. So (M2) is sharp for the relaxation.
   - It has b₁ = 0, so M₀ shows it is not physical.
5. **Remaining target, with no higher odd sectors:** b₂ ≤ b₁ + (2/3)λ₊, where λ₊ is the symmetric-sector slack of Test A. This needs a quantitative version of the M₀ factorisation, i.e. Step B with singleton leakage.
