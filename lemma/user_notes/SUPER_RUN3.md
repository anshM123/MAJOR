# Super-agent run 3 (focused Φ_a prompt). Taken as given except where checked.

## Two-site core [proved]
- C = X ⊗ |p⟩⟨q|, with X of rank ≤ 2 on ≤ 2 sites and p, q arbitrary entangled. Then q_{n,2/5} ≥ μ_n(‖C‖² + 2(σ₁ − σ₂)²).
- Input: the flat-gap inequality q_{2,1/2}(X) ≥ ¼(σ₁ − σ₂)².
- **CHECKED HERE** (agentFG/fg.py, 40 L-BFGS starts):
  - the flat-gap inequality holds with minimum normalised slack 4e−9 (tight);
  - the s = 2/5 core bound q₂ ≥ μ₂(‖X‖² + 2(σ₁ − σ₂)²) holds with minimum slack 4e−9 (tight).
- The class includes planes that are locally full at every site and contain no fully product vector.
- **Three-site core:** coefficient 31/27, using the three-copy endpoint.

## Ten-copy positivity, conditional [proved given input]
- Every rank-2 C on 10 qutrits satisfies q_{10,2/5} ≥ (1744553/8·10⁹)‖C‖² > 0.
- Input: q_{5,47/100} ≥ 0, a certificate attributed to Tomar.
- **FLAG:** our TRANSFERS53 note says Tomar's five-copy range is α ≥ −9/20 = −0.45. s = 0.47 lies OUTSIDE that. Check whether Tomar has a separate d = 3 certificate at 0.47, or whether this is a misreading.

## Obstruction to a proof step [proved]
- A five-qubit code plane forces the logical erasure quantity ≥ 64/81 > 2/3, so term-by-term flat-gap bounds fail.
- The plane itself is fine: q₅ = 1172/3125 with ‖C‖² = 2.

## Gap (restated)
- |c|² ≤ (a − μ)(b − μ) for SVD-frame dyads P_i = u_i v_i†. This is equivalent to the target, so it is not progress.
