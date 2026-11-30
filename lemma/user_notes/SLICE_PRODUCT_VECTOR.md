# User's results, 30 Nov 2026 (10): the Cauchy–Schwarz relaxation fails; slice bound when a product vector is present (taken as given)

## 1. Exact family breaking the G₁₂ Cauchy–Schwarz relaxation (n ≥ 5)
- **Definition.** Let m = n − 2, u = the normalised W state on m sites (one 1 among 0s), and v = its bitwise complement. Put h_r = |01⟩ + |10⟩ + r|22⟩ and
  C_{r,s} = |h_r⟩⟨11| ⊗ |u⟩⟨1^m| − |00⟩⟨h_s| ⊗ |0^m⟩⟨v|.
- **Properties.**
  - Squared singular values are 2 + r² and 2 + s².
  - ran C ⊥ ran C* for m ≥ 3.
  - C lies on the slice: mixed pair traces cancel, and in-group pair traces vanish termwise.
  - ‖C‖² = 4 + r² + s² and Σ_i‖Tr_i C‖² = 8 + r² + s².
- **Wedge components** (with g = e₀∧e₁, a = e₀∧e₂, b = e₁∧e₂):
  - P = [−2g⊗g + (r+s)(a⊗b + b⊗a)] ⊗ g^{⊗m};
  - Q = g^{⊗n}.
  - So ⟨P,Q⟩ = −2 while ‖P‖‖Q‖ = √(4 + 2(r+s)²).
- **The failure.** At r = 2, s = 1, the exact deficit is 2‖C‖² − S₁ = 5, but the Cauchy–Schwarz lower bound is 9 − 2√22 < 0.
- **Near equality.** With r = 2t, s = t, the relaxation is negative for 0 < t < 4√2/5, while P₁ = (8+5t²)/(3(4+5t²)) → 2/3.

## 2. Theorem: the slice bound holds if ran C or ran C* contains a product vector
- **Key lemma.** For a unit product z = ⊗z_i and any unit v, a, b: |⟨B(z,v), B(a,b)⟩| ≤ 1, where B is the sitewise wedge with B†B = 2^nΠ⁻.
  - Proof: split each site as ℂz_i ⊕ z_i^⊥. A nonzero overlap needs complementary perpendicular patterns, which gives the bound ‖v_{[n]}‖ Σ_I ‖a_I‖‖b_{I^c}‖ ≤ 1.
- **Applying it.** Take an orthonormal basis x₁ = z, x₂ of ran C and write C = Σ_k s_k|x_k⟩⟨y_k|. Then
  2‖C‖² − Σ_i‖Tr_iC‖² ≥ (s₁ − s₂)² + Σ_k s_k²‖B(x_k,y_k)‖² ≥ 0.
  The same argument applies to C* when the product vector lies in ran C*.
- **Coverage.** Both equality families are covered.
- **What remains.** A violation would need BOTH 2-planes ran C and ran C* to contain no product vector.
- The user's full derivation, which also contains a stronger qutrit local-support criterion, is held by the user.

## Coordinator's note
- A generic 2-plane in (ℂ³)^{⊗n} contains no product vector: the Segre variety has codimension far above 1 for n ≥ 2. So the remaining case is the GENERIC one.
- Both tight families contain product vectors. This suggests the generic case has slack, and a variational argument may close it: show that any maximiser of S₁/‖C‖² on the slice can be moved, without decreasing the ratio, to a C with a product vector in ran C or ran C*. Alternatively, show the maximum over product-free planes is attained only on their closure, which does contain product vectors, by compactness of the projective unit sphere of the slice.
