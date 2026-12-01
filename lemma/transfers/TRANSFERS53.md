# TRANSFERS53: three-copy literature check (Haiku, 1 Dec 2026)

- **arxiv.org/abs/2611.00464 is an UNRELATED paper** (small language models). The Werner paper is hosted at hexagonmath.org/pdf/2611.00464v1 (stamped hexagon:2611.00464v1).
- **Tomar, "Undistillability of Werner states from three, four and five copies".** The claims are for every d ≥ 3:
  - three-copy distillable ⟺ α < −1/2, so the endpoint is three-copy undistillable;
  - FOUR-copy undistillable for α ≥ −79/160;
  - FIVE-copy undistillable for α ≥ −9/20;
  - the qutrit four-copy endpoint is open (Remark 10.1).
  - Method: Costa Rico's criterion plus computer-verified quartic moment certificates (Zenodo 10.5281/zenodo.23604343).
- **The qutrit three-copy endpoint is credited to an ANONYMOUS computer-assisted proof** [Ano26], Zenodo 10.5281/zenodo.23134454. STATUS.md's "Tomar's computer-assisted proof" is wrong; it is anonymous.
- **Wu–Zou (arXiv:2608.02647):** described as proving the endpoint for normal rank-2 matrices in all d, plus further non-normal sectors. Tomar states this as scope, not as a dispute. No erratum was found.
- **arXiv 2607.24309 (Fraser–Huber–Pozsgay–Vona):** ‖tr₁C‖² + ‖tr₂C‖² ≤ r‖C‖² + (1/r)|tr C|² for rank ≤ r, independent of dimension.

## Consequence for us (with s = −α: our s = 2/5 is α = −0.4)
- If Tomar's certificates hold, then four- and five-copy positivity q_{n,2/5} ≥ 0 for rank 2 is PROVED for n ≤ 5 in d = 3.
- Positivity is monotone in s. Write W_s = (1 − λ)I + λW_{s′} with λ = s/s′. Expanding W_s^{⊗n} gives positive combinations of q_{|K|,s′} on rank-≤2 contractions. So positivity at s′ for all k ≤ n implies positivity at s.
- So SUPER_RUN1's doubly-full core could grow from 3 to 5 sites, for positivity only (not the sharp margin), assuming its separable reduction is an exact positive combination.
