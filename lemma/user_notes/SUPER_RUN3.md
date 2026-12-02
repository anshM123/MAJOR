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

## Follow-up
- **Source.** Tomar Proposition 8.1 (qutrit-specific): q₄(4979/10000, C) ≥ 0 and q₅(47/100, C) ≥ 0 for rank ≤ 2. Theorem 1.4 gives the qutrit interval α ≥ −0.47. The FLAG above is resolved. The verifier was replayed (495 PSD blocks); the moment argument itself was not audited.
- **Stronger ten-copy result [proved given inputs; two exact checks].** q_{10, 8029/20000}(C) ≥ ‖C‖²/50000 for every rank-2 C. Note 8029/20000 = 0.40145 > 0.4.
- **The block method caps at n = 10 [proved].**
  - The positive-sum cone preserves g₁ + βg₀ ≥ 0 in Bell-count sectors.
  - The best budget from the inputs is β* = 220603345/105879331 ≈ 2.0835.
  - W_{2/5}^{⊗n} has g₀ = 1 and g₁ = −n/5, so it lies outside the cone for n ≥ 11.
  - Bootstrapping inside the same cone cannot enlarge β.
- **Rank-2 positivity is not tensor-stable in general.** A = I − Ω/2 and B = Ω/3 give A⊗B = −1/18 on a product vector.
- **What would suffice:** a recurrence m_{n+10} ≥ λm_n with λ > 0. Not available.

## Coverage now
- n ≤ 10: ALL rank-2 planes, q > 0. Conditional on Tomar Prop 8.1 plus the three-copy endpoint.
- All n: the structured classes.
- n ≳ 20: Haar-typical planes.
- Gap: non-typical planes at n ≥ 11.

## FO_n follow-up (interim report from the super agent)
- On the slice (Tr_J C = 0 for |J| ≥ 2), FO_n holds at ANY rank for n ≥ 3.
  - This is immediate: ‖Tr_j C‖² = 3Σ_{J∋j} m_J, and the slice kills every m_J with |J| ≥ 2. So Σ_j‖Tr_jC‖² = 3·m_{clicks=1} ≤ 3‖C‖² ≤ n‖C‖².
  - So slice-FO_n carries no content. The real slice statement is the single-click endpoint Σ_j‖Tr_jC‖² ≤ 2‖C‖².
- The agent has an exact product-free rank-2 slice example that saturates that stronger bound.
- It is now testing a nonlinear bound on orthogonal range/co-range planes.
- **Our analysis:** FO_n cannot break the block-method cap. In the P/(I−P) sector basis, FO_n has g₀ = n and g₁ = n(n − 3); its worst member is FO₂, with ratio 1, while the cap needs ratio n/5.
