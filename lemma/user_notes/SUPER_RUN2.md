# Two more runs (taken as given; the full files are in the user's ChatGPT sandbox, not in the repo)

## Run A
- **GHZ pair, exact for all n [proved].** q_{n,s}(aP₊ + bP₋) = [|a − b|² + (r^n + (−s)^n)|a + b|²]/2.
  - The diagonal and cross terms are each O(1) and cancel down to the margin (at n = 3: 72/125 each, cross term −53/125).
  - So any proof must bound the diagonal and cross terms jointly, not separately.
- **Tangential [proved].** For m ≤ 37, a different (dimension-8) state at s = 3/23 satisfies a rank-3 bound with an exact rational certificate. Separable/LOCC maps on ≤ 37 copies cannot give NPT 3×3 output.
  - It uses arXiv 2607.24309 (two-factor rank-3 inequality). The method provably fails from n = 77.
- **Restatement (EQUIVALENT to the target, not progress).** ‖D₀^{−1/2} B D₁^{−1/2}‖ ≤ 1, with L(X) = Tr(X)I − (2/5)X, A_a = L^{⊗n}(|x_a⟩⟨x_a|), B = L^{⊗n}(|x₀⟩⟨x₁|) and D_a = A_a − μ_n I.

## Run B
- **Marked-site interference bound [proved].** If the range is spanned by x₀, x₁ whose local supports are orthogonal at j sites, then q ≥ (r^n − s^j)‖C‖².
  - It is sharp when (2/3)^{j−1} ≤ (3/5)^{n−j}, i.e. j ≳ 0.56n.
  - It does not use the three-copy endpoint.
- **Arbitrary entangled core [proved].** ran C ⊆ span{|0^j⟩⊗u, |1^j⟩⊗u}, with u ANY state on the other sites and arbitrary co-range, satisfies the sharp margin for all n. The minimum is exact, the equality family is recovered, and so is the (2/3)μ sin²θ slack.
- **Exact n = 6 example [proved, with a small open neighbourhood].**
  - Every vector in either plane has local Schmidt rank 3 at every site, so the plane is doubly full everywhere, product-free, and outside H₁.
  - The sharp margin holds: R ≥ 2607/125000 > μ₆ = 243/15625.
  - It is one point plus a small neighbourhood, not a covering of generic planes.
- **Open:** extending the logical 2×2 criterion to arbitrary planes. As stated, that criterion is equivalent to the target.
