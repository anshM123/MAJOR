# Status: qutrit Werner endpoint, overnight run (29 Nov 2026)

Target: q_k(½,C) = Σ_J (−½)^{|J|}‖Tr_J C‖² ≥ 0 for every rank-≤2 C on (ℂ³)^{⊗k}, for all k (EP_k). Equivalently: NPT bound entanglement at the sharp endpoint α = −½.

## Bottom line
- **EP_k for all k is not proved.** Every route tried ends either in a proved no-go or in a statement that is as hard as EP_k.
- **EP_4(3) is still open in the literature** (Tomar proves only α ≥ −0.4979), and so is every k ≥ 4.

## Literature (Jul–Nov 2026, verified)
- EP_2: proved by four groups.
- EP_3: Tomar's computer-assisted proof (Zenodo).
- EP_4: only special classes:
  - Tomar's common-plane case;
  - Xiong's anchors and stabilizer planes.
- Faisal (arXiv:2611.34921): NPT bound entanglement exists at d = 8. Its key lemma was verified exactly by agent L and by our independent verifier.
- Gao (Zenodo, 29 Nov): an extension to d ≥ 24.
- Covariant certificates are impossible for d = 3..7 (Eriksson, Pullagurla, Xiong; agent L independently).

## New results from tonight

### Proved, all k
- **Theorem N2 (agent N).** If ran C and ran C* lie in the same plane, spanned by two product vectors, then q_k(t,C) ≥ (1−2t)(1−t)^{k−1}‖C‖². This is the sharp margin, and it includes nonnormal C.
- **Theorem R1 (agent R).** No linear inequality on the law of the Ω-measurement count can prove EP_k unless it already contains EP_k. This excludes tail, Bonferroni and FKG-type arguments.
- **Twirl counterexample (agent U, exact).** "Sum-of-products" relaxations of Faisal's certificate are feasible for EVERY state, distillable ones included. So Pullagurla's Remark 9(c) and Eriksson's d = 4 "pathway" carry no information.
- **No-gos and obstructions (agents G, H, J, K):**
  - Proposition N1, the convex-induction no-go;
  - the closed form of g*(n);
  - Propositions Z and M;
  - the j = 1 localisation.
- **Equivalence (agent M).** EP_{≤k} ⇒ M_k, with exact certificates for k ≤ 7. So the sharp-margin conjecture M_k is the same problem as EP_k.
- **Flag dilation (agent L).** It is rigorous, but its conditions are strictly stronger, and it reaches only α ≈ −0.183 at d = 3.
- **Compression analysis (agent V).**
  - At any negative minimiser, every compression raises r, by Lemma 6.1.
  - So a compression lemma restricted to critical points is literally EP_k.

### Numerical
- M_k (min q/‖C‖² = (1−2t)(1−t)^{k−1}) holds to about 1e−8 at k ≤ 5.
- The optimised compression lemma survives every sharp test, but its margin at k = 4 is only 0.992. The adapted (top-2 eigenvector) choice is false.
- Positivity region for per-copy weights: exactly the box [0,½]^k, so there is no weight trading between copies.

## Agent X (finished): single-product certificates in 3⊗3
- **Search:** non-covariant, D = 3, 4, 6, real and complex.
- **Result:** it never reached Tr(Fσ) < 0. The infimum is 0, approached only at degenerate, nearly separable limits, with Tr F ≈ 0.25·√δ at margin δ.
- **Proved:**
  - Only condition (2c) can fail.
  - Both maps must break transpose-CP.
  - Twirl reduction: an NPT certificate exists iff a Clifford-covariant product certificates a Werner state with α < −1/3.
  - No one-copy convex dual can prove the obstruction.
- **Conjecture:** every single-product-certified 3⊗3 state is PPT.

## Running now
- **Y:** Xiong's anchor-completion program at d = 3. If every anchor completes, EP_k follows; the question (Open Problem 1) is open even at k = 3.

## Ready for the GT cluster
lemma/ice/README.md has Job A (site-reduced relaxation for EP_4(3)), validated at k = 1, 2.
