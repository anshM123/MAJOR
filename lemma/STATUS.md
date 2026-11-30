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

## Update, 1 Dec 2026 (session continued)

### New all-n result: the symmetric (bosonic) sector at s = 2/5
- **Claim** (lemma/agentSYM/SYM.md; proved by the agent, not yet independently checked): q_{n,2/5}(C) ≥ 0 for every C with range and co-range in Sym^n(ℂ³), for every n and EVERY rank.
  - Exceptions: n = 1 and n = 3, where rank ≤ 2 is needed. There the bounds are S/5 and (17/375)S.
  - Bound: q ≥ ≈0.36·0.6^n ‖C‖².
- **Proof idea:** decompose into SU(3) components; then γ_{n,k}(s) = B(n+1,k+2)^{−1}∫₀¹(u−s)^{n−k}u^k(1−u)^{k+1}du.
  - A reflection lemma covers k ≥ 2.
  - k = 0 and k = 1 are handled in closed form.
- **s = ½:** the form is indefinite, so rank 2 is essential. No negative value up to n = 80 (float searches to 40, exact sparse searches at 40/60/80).
- **Related results:** a reduction of symmetric range with arbitrary co-range to balanced Sym⊗Sym⊗Sym co-ranges; and the conjecture that symmetric co-ranges are worst.

### Routes closed overnight (details in the agent folders)
- **TF-budget and thick-charge** (agentTK, user): false.
- **CP** (agentCP): false. Exact n = 3 counterexample.
- **DCP** (agentDCP): the odd case is proved; the even case contains SC.
- **G1 → Lemma L → U(n)** (agentG1, agentLL, agentUN): the natural induction needs C₂ = endpoint undistillability.
- **Multi-click** (agentMC): rank-preserving lifts are impossible; exact slice statements give no bound on ℓ; robust TB_M give −σ^{M+1}.
- **Strategy** (agentSTRAT): every convex all-n route is dead.
- **Universal anchors at s = 2/5** (agentUA): false from n = 9 (exact at n = 12).
- **Literature** (TRANSFERS50/51): no all-n non-convex mechanism exists for NPT states at d = 3.

### Open
- **Single-click endpoint:** the balanced, genuinely qutrit even case.
- **All-M step:** needs a new non-convex idea.

### Symmetric-sector theorem: VERIFIED (agentSYMCHK, independent code; user audited the scalar part)
- q_{n,2/5}(C) ≥ 0 for bosonic C at any rank when n ∉ {1, 3}, and at rank ≤ 2 when n ∈ {1, 3}.
- How it was checked:
  - the decomposition, against brute-force partial traces for n ≤ 7;
  - the γ formula, exactly for n ≤ 12;
  - the signs, exactly for n ≤ 150, where the only negative values are γ_{1,0} and γ_{3,0} and the only zero is γ_{2,1}.
- Corrections:
  - "0.36·0.6^n" is a limit, not a bound;
  - the k = 1 values should read γ = 1/50 and 38/3125.
- Support for Lemma S (symmetric range, arbitrary co-range): the any-rank minimum equals the bosonic one for n = 2..7 (Lanczos) [numerical].

### Lemma S (proved by the user) and separability (agentSYM2)
- **Lemma S** (user_notes/LEMMA_S_PROOF.md): Q_n = (P_n⊗I)W^{⊗n}(P_n⊗I) ⪰ 0 for every n ≠ 1, 3. This gives q ≥ 0 for symmetric range with arbitrary co-range, at any rank. For n = 1, 3 it holds at rank 2.
- **Q_m is SEPARABLE** across the two labs for every m ∉ {1,3}.
  - Q₂ has an exact four-term decomposition.
  - Q₅ has a 25-term certificate with exact weights; the product-vector profiles were matched to rationals within 1e−14.
  - General m follows from m = 2a + 5b.
- **Free-site reduction.** Suppose the range (or, block by block, the co-range) is block-symmetric with every block size ∉ {1,3}, plus k free sites. Then q is a positive average of q_k over rank-≤2 contractions. So EP_k implies the result, and k ≤ 7 is covered at s = 2/5.
  - This depends on the thick-site budget plus the three-copy input, and Tomar's three-copy claim is disputed by Wu–Zou.
- **Size-3 blocks:** several cases are certified by LP (SYM2.md §3).
- **Open:** generic C, where every site is free.
