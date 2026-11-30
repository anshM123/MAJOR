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
