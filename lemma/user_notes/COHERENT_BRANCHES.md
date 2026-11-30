# User's coherent-branch extension (30 Nov 2026): summary, with Claude's check

1. **Cross-code decorrelation.**
   - Setting: C = UMV†, with U and V isometries whose ranges are strongly balanced. K_U(E) = U†EU, and c_ij = Σ_{supp E={i,j}} ‖K_U(E)‖‖K_V(E)‖.
   - With D_UV(w) = 8Σw_i² + 2Σw_iw_jc_ij:
     q_n(C)/‖C‖² ≥ −½·D/(D + (1 − 9s‖w‖_∞)²) − 2^{−s−1}.
   - Hence q_n(UMV†) ≥ −o(1)‖M‖² whenever Σc_ij = o(n²).
2. **Global interference lemma.**
   - Setting: flag/residual split L = Σ_{a∈S}|a⟩⊗L_a and C_ab = L_aL_b†. S has minimum distance d and |S| = l.
   - Bound: q_{m+n}(Π) ≥ Σ_{a,b} 2^{d_H(a,b)−m} q_n(C_ab) − 2(l−1)2^{−d}.
3. **Determinant bound.**
   - σ₁σ₂(C_ab) = √(det G_a det G_b), with G_a = L_a†L_a.
   - Hence q_n(C_ab) ≥ 2^{−n}‖C_ab‖² − 2√(det G_a det G_b).
   - Flag balance gives Σ_{a: a_i=c} G_a = I/3. Under Pr(a,b) = ½‖C_ab‖², Pr(a_i = b_i) = 1/3.
   - With 𝒟 = Σ_a√(det G_a), Jensen gives
     q_{m+n}(Π) ≥ 2^{1−n−m/3} − 2𝒟² − 2(l−1)2^{−d}.
4. **Coherent branches.** If each L_a = U_aG_a^{1/2} with U_a strongly balanced (an extra hypothesis), then
   q ≥ −2γ − 2^{1−m} − 2(l−1)2^{−d},  γ = max_{a≠b} γ_ab.

## Claude's check: every step holds under the stated hypotheses
- **Item 1:**
  - The Weyl twirl gives Σ_{supp E⊆T} Tr(C†ECE†) = d_T‖Tr_TC‖².
  - The substitution C = UMV† gives Tr(M†K_U(E)MK_V(E)†).
  - Every weight-one K_U(E) vanishes by strong balance (complex polarisation over the range).
  - |Tr(M†AMB†)| ≤ ‖A‖‖B‖‖M‖²_F.
  - At the endpoint the per-site eigenvalue on P_Ω is 1 − 3/2 = −½, which gives q/‖C‖² = E[(−½)^K].
  - Cantelli and the tail split are as before.
- **Item 2:**
  - The per-flag-site kernel is ⟨a'b'|W|ab⟩ = δ_{aa'}δ_{bb'} − ½δ_{ab}δ_{a'b'}, so the diagonal coefficient is 2^{−#matches}.
  - Distinct interacting blocks differ only on matched coordinates. a' ≠ a ⇔ b' ≠ b at the same coordinates, so they differ in ≥ d places, and each such place gives a factor −½.
  - Within a sector, a determines b, so a sector has ≤ l blocks.
  - ‖W‖ = 1 (eigenvalues 1 and −½), and Σ_{x≠y}‖C_x‖‖C_y‖ ≤ (k−1)Σ‖C_x‖².
- **Item 3:**
  - The nonzero spectrum of C_ab†C_ab is that of G_a^{1/2}G_bG_a^{1/2}.
  - The rank-one bound is Song–Chen Prop 8.
  - The cross term satisfies |2Re B| ≤ 2σ₁σ₂.
  - Σ_{a,b}‖C_ab‖² = Tr(ΣG_a)² = 2.
  - Jensen applies to the convex function 2^{−e}.
- **Item 4:** the off-diagonal blocks have d_H ≥ d > 0. The diagonal blocks carry 2^{−m} and satisfy q_n ≥ −‖C_aa‖².

## Caveats
- Item 4 needs every branch range U_a to be strongly balanced. That does NOT follow from Π being strongly balanced: only the sum over branches of the residual marginals is fixed.
- The criterion d > n + m/3 + log₂(l−1) forces a flag code whose distance exceeds the number of residual sites, which is a strong requirement.
- Possible overlap with Theorem C / Corollary B / Theorem D (sector decompositions, distance-parity; see agentD2/D2.md Props 5–6) and the WORKING_NOTES sector items. Check novelty before writing it up.
