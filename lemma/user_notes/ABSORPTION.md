# User's results, 30 Nov 2026 (12): 2t ≤ S_B is false; corrected absorption identity; triangle-free reduction (taken as given)

## 1. Counterexample to 2t ≤ S_B (and to 2t − S_B ≤ S/4), n = 4
- Notation: e_i is the one-hot binary word, h_i its complement.
- Vectors: z = (e₁+e₂)/√2, a = (e₃+e₄)/√2, b = (h₃+h₄)/√2, v = −(h₁+h₂)/√2.
- C = zb† + av†, with s₁ = s₂ = 1 and S = 2. Both planes are product-free.
- Flattening: Z_JB_J† = ½|00⟩⟨11| = −A_JV_J† on the four cross pairs. The pairs (1,2) and (3,4) vanish individually.
- t = 1, S_B = 0, so 2t = 2 > 0 = S_B, and also 2 > S/4 = ½.
- Changing the SVD does not help: t = 1 − 2|αβ|² ≥ ½ while S_B stays 0.
- **Thick perturbation.** Use g = |2222⟩, f = (|2111⟩+|1211⟩+|1121⟩+|1112⟩)/2 and D̃₁ = (z+λg)(b+μf)†.
  - This stays on the slice, with t = 1 and S_B = λ² + μ²/4.
  - At λ = μ = ½: 2t − S_B = 27/16 > S/4 = 41/64.
  - The operator has full local support at every site, unequal singular values, and product-free planes. So thin-site stripping does not remove the counterexample.

## 2. Corrected absorption identity (exact)
- Write 𝒯(D) = ⊕_i Tr_i D and Δ = ‖s₁𝒯(D₁) − s₂𝒯(D₂)‖².
- Then **S₁(C) = 2S + 4t − 2S_B − Δ**.
  - This follows from s_k²‖𝒯(D_k)‖² = s_k² + t − s_k²‖B(x_k,y_k)‖² together with the parallelogram law.
- Full single-click EP ⟺ **4t ≤ 2S_B + Δ**   (A)
- At s = 2/5 on the slice ⟺ **4t ≤ 2S_B + Δ + S/2**   (B)
- The §1 example saturates (A): 4t = 4, S_B = 0, Δ = 4.

## 3. Triangle-free reduction
- Write E = s₁D₁ − s₂D₂. Then Tr_J E = 2s₁Z_JB_J† for every pair J.
- If the cancellation graph (edges J with Tr_J D₁ ≠ 0) is triangle-free, then:
  - all traces over three or more sites vanish;
  - with H_k the squared norm of the exactly-k-click sector of E, 4t = 9H₂ and Δ = 3H₁ + 6H₂.
- So (A) ⟺ **H₂ ≤ H₁ + (2/3)S_B**   (TF)

## Status
- Disproved: 2t ≤ S_B and its weak form, even on thick, product-free operators.
- Proved: the absorption identity, and the TF equivalence.
- Open: (A) in general.

# Addendum (13): integrated charging identity and a thin-contraction theorem (taken as given)

## Further counterexamples to 2t ≤ S_B
- **Skew one-excitation family.** For n ≥ 4 even, take u_i = 1/√n and w_i = (−1)^i/√n. Set z = Σu_ie_i, a = Σw_ie_i, b = Σw_ih_i, v = −Σu_ih_i.
  - Then t = 1 − 2/n and S_B = 0.
  - The same-parity pairs are genuinely intersecting.
- **Fully thick version.** Use α = √3/2, β = ½, e_i^± = 0…(α1 ± β2)…0 and h_i^± = 1…(α0 ± β2)…1.
  - t = α⁴(1 − 2/n) and S_B = 2β⁴(1 − 1/n) + 4α²β²/n.
  - At n = 8 (exact): t = 27/64, S_B = 13/64, 2t − S_B = 41/64 > S/4 = ½, while q_{8,2/5}(C) = 7/8.

## Exact charging identity
- Define T_i = Tr_i E with E = s₁D₁ − s₂D₂. On the slice, Tr_J E = 2s₁ Tr_J D₁ for |J| ≥ 2.
- **(C)** 4t = Σ_i [ ‖T_i‖² − ∫₀¹ q_{n−1,x}(T_i) dx ].
- **(D)** S₁(C) = 2S − 2S_B − Σ_i ∫₀¹ q_{n−1,x}(T_i) dx.

## Thin-contraction theorem
- **Hypothesis.** For each i and each j ≠ i, the local range and co-range supports P_ij, Q_ij of T_i satisfy Tr(P_ijQ_ij) ≤ 2.
- **Conclusion.** S₁(C) ≤ 2‖C‖². C itself need not be thin.
- **Proof idea.** Each integrated spectral coefficient ∫₀¹ ∏_{j∈L}(1 − xτ_ij) dx is ≥ 0 when τ ≤ 2: pair x with 1 − x and use 1 − xτ ≥ |1 − (1−x)τ| for x ≤ ½.

## New targets
- Full single-click EP: Σ_i ∫₀¹ q_{n−1,x}(T_i) dx ≥ −2S_B.
- At s = 2/5: Σ_i ∫₀¹ q_{n−1,x}(T_i) dx ≥ −2S_B − S/2.
- Remaining difficulty: the contracted pairs that are fully thick (τ = 3), which must be controlled jointly through the flattening relations.

# Addendum (14): a complete cancellation graph with no triple traces (taken as given)
- **Base example (n = 4).** u = ½(1,1,1,1), w = (1,2,3,−6)/√50, C = u_e w_h† − w_e u_h†.
  - Tr_J(u_e w_h†) = (u_iw_j + u_jw_i)|00⟩⟨11|, and all six coefficients are nonzero, so the cancellation graph is K₄.
  - Tr_{ijk}D_ℓ = 0 for every triple and both dyads.
- **Thick version.** C̃ = (u_e + λg)(w_h + μf)† − w_e u_h†, with g = |2222⟩ and f = ½(|2111⟩ + |1211⟩ + |1121⟩ + |1112⟩).
  - The graph is still K₄ and every triple trace still vanishes.
  - Singular values √((1+λ²)(1+μ²)) and 1.
  - Both planes are product-free, with full local support at every site.
- **Consequence.** The graph alone cannot detect genuine three-click contributions.

## Coordinator's note
- The (TF) reduction only needs Tr_J D₁ = 0 for |J| ≥ 3, i.e. E on the 2-click slice. It does not need the graph to be triangle-free.
  - Reason: on the slice, Tr_J E = 2s₁ Tr_J D₁ for |J| ≥ 2. So the identities 4t = 9H₂ and Δ = 3H₁ + 6H₂ hold whenever the triple and higher traces of D₁ vanish.
- So the right case split is:
  - (i) D₁ has no traces over three or more sites; (TF) applies, and this covers the user's K₄ example;
  - (ii) some genuine three-click sector is present.
