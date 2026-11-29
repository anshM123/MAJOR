# Zenodo literature check: NPT bound entanglement / Werner states (records 27-29 Nov 2026)

Literature check only. No proofs were checked and no calculations were redone. Each entry reports what the record claims. Status tags describe the record, not a verdict.

Checked 29 Nov 2026. Metadata via https://zenodo.org/api/records/<id>. PDFs (all under 5 MB) were downloaded into per-record subfolders of
/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit22/ (r24642264, r24642256, r24642003, r24646536, r24610109, r24548702, r24644555) and read with pdftotext. Nothing was executed.

## Conventions (differ between records; read before comparing numbers)

- **Faisal / Eriksson 24642264, 24642256, 24646536 / Pullagurla 24610109**: rho proportional to I + alpha F, F = swap. NPT iff alpha < -1/d. The qutrit endpoint rho(3, -1/2) is alpha = -1/2. Eriksson 24646536 writes the same parameter as beta.
- **Sugui 24548702**: rho_alpha = (I - alpha F)/(d(d - alpha)), NPT iff alpha > 1/d. The qutrit endpoint rho(3, -1/2) in the first convention is alpha = +1/2 here. Sugui's 37/80 bound is alpha <= 37/80 in this convention, i.e. beta in [-37/80, -1/d) in the first.

## Records named in the request

### 1. 10.5281/zenodo.24642264 (record 24642264)
- **Title:** Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness
- **Author:** Lluis Eriksson (independent). **Date:** 27 Nov 2026 (created 29 Nov). Preprint, AIRR.SCIENCE ARR-2026-57W2VNK409972A75.
- **Claim:** (i) Haar twirl of Faisal's d^4 x d^4 problem onto the 17-dim walled Brauer algebra B_{3,1}(d); (ii) no (L, M, Q) of Faisal's covariant product form certifies NPT for any d in {3,...,7} (every feasible pair has c_I >= d, i.e. alpha >= -1/d); (iii) sharpened d = 8 state rho*_8 = (151 I - 20 SWAP)/9504, alpha = -20/151; (iv) closed-form family rho_d = ((5d+7)I - 6 SWAP)/(d(5d^2+7d-6)), alpha(d) = -6/(5d+7), for all d >= 8; (v) exact white-noise robustness p_max(d, alpha).
- **d:** d in {3,...,7} (negative), d >= 8 (positive). **alpha:** I + alpha F convention; d = 8 gives -20/151, family gives -6/(5d+7).
- **Copies:** Faisal's construction, Q on (C^d)^{tensor 4}; the claims concern one copy of the state's certificate. Not an n-copy distillability result.
- **Rigorous or numerical:** Rigorous claim: Lean 4.36.0 (20 theorems, zero sorry), exact rational SDP-dual certificates, 16 SHA-256 certificates. The d = 400 scaling is a numerical SDP fit (c*(d) ~ 2.31 sqrt(d)), stated as corroboration only.
- **AI:** Disclosed. Google Antigravity assisted with symbolic derivation, SDP dual synthesis, Lean verification, typesetting.
- **Touches qutrit endpoint rho(3, -1/2)?** YES, negatively: the impossibility result (Thm 3.1(1)) covers d = 3 for the covariant architecture, so alpha = -1/2 is excluded for that architecture. No claim about k >= 4 copies of the state. Not a claim of NPT bound entanglement at d = 3.
- **Method:** U(d) Haar twirl, walled Brauer block decomposition, piecewise-McCormick SDP dual certificates, Lean.

### 2. 10.5281/zenodo.24642256 (record 24642256)
- **Title:** Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Theta(1/sqrt(d)) Families of NPT Bound Entangled Werner States
- **Author:** Lluis Eriksson. **Date:** 27 Nov 2026. Preprint, ARR-2026-4XN56W0P2096RRQG.
- **Claim:** (Thm 1) every two-qubit output of a separable operation on any number of copies of a state satisfying the coherence inequality is PPT and separable, so Faisal's Bell fidelity ceiling (1+sqrt2)/4 ~ 0.6036 sharpens to 1/2; each certified rho(d, alpha_0) extends by local depolarizing to [alpha_0, -1/d). (Thm 2) covariant product maps are impossible for d in {3,...,7}, using 23 rational dual certificates; d_min = 8. (Thm 3) a closed-form family Q(d) for d >= 9 with NPT interval width Theta(1/sqrt(d)); d = 8 sharpened to alpha = -1000/7559.
- **d:** d in {3,...,7} (negative); d >= 9 family (note the 24642264 record claims d >= 8 for its family; the two families differ). **alpha:** I + alpha F, NPT iff alpha < -1/d.
- **Copies:** one-copy Faisal certificate Q on (C^d)^{tensor 4}; Thm 1 applies to any number of copies of a state that admits such a certificate, which in d = 3 is none (per Thm 2).
- **Rigorous or numerical:** Rigorous: Lean 4.36.0 (20 theorems, zero sorry), exact rationals, 56 adversarial tests.
- **AI:** Disclosed. Google Antigravity.
- **Touches qutrit endpoint rho(3, -1/2)?** Negatively, same architecture as record 1 (Thm 2(c), d = 3 covered). No k >= 4 claim.
- **Method:** Horodecki 2-qubit PPT bootstrap for the Bell-fidelity bound; Artin-Wedderburn block collapse; piecewise-McCormick rational dual certificates.

### 3. 10.5281/zenodo.24642003 (record 24642003)
- **Title:** Exact Directed-Torus DAG Obstructions, Universal All-n Partial-Transpose Indecomposability, and Fourier Collapse Thresholds for Tensor Powers of Generalized Choi Maps
- **Author:** Lluis Eriksson. **Date:** 27 Nov 2026. Preprint, ARR-2026-5ZHATXVQT883M8XB.
- **Claim:** About positive maps, not Werner states. For generalized Choi maps Phi[a,b,c] on M_3(C) (qutrit maps): Phi[a,b,0] is not 2-positive for a < 2, b > 0, and its n-th tensor powers are partial-transpose indecomposable for all n. Sharp 2-copy threshold a_*(2) = 1.71298... (unique positive root of a^4 - 2a^3 + 2a^2 - 2a - 1); DAG bounds a_*(3) > 1.950079, a_*(4) > 1.997061; Fourier test gives 2-copy collapse for a <= 1, b > 0; no tensor-stable positive maps on the c = 0 indecomposable face.
- **d:** d = 3 (maps on M_3). **alpha:** not used (no Werner states). **Copies:** n-fold tensor powers of maps, n = 2, 3, 4 explicit, all n for the indecomposability result.
- **Rigorous or numerical:** Rigorous: Lean 4.36.0 (20 theorems, zero sorry), zero-float SHA-256 certificates, 56 pytest checks. The Eisenstein LDL* refutations are exact.
- **AI:** Disclosed. Google Antigravity.
- **Touches qutrit endpoint rho(3, -1/2)?** NO. It concerns maps, not states, and makes no claim about rho(3, -1/2).
- **Method:** DAG-limit analysis of the Choi entries and an exact rank-2 Fourier test family; exact certificates.

### 4. 10.5281/zenodo.24646536 (record 24646536)
- **Title:** Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrier d_min = 8, Universal All-d >= 8 Witness, Theta(sqrt(d)) Depth Scaling, and the d = 4 Separable-Mixture Gap
- **Author:** Lluis Eriksson. **Date:** 27 Nov 2026 (created 29 Nov). Preprint, ARR-2026-2FJGZDVQCK8V4BD3.
- **Claim:** (1) rational 5-irrep B_{3,1}(d) reduction, faithful rank 24 for d >= 4 and rank 23 at d = 3; (2) nine exact integer continuum dual Farkas certificates refute all U(d)-covariant product maps for d in {3,...,7} (for d = 3 a single interval [1/3, 1], 12 active PD blocks); (3) closed-form quadratic Q(d) certifies NPT for every integer d >= 8; (4) Faisal's d = 8 witness checked in Lean, deepened by +33.99% at d = 8, Theta(sqrt(d)) depth ladder up to d = 256; (5) at d = 4 a rank-2 separable mixture satisfies (2a)-(2d) with a non-factorizable pattern, identifying Faisal's Lemma 5 adjoint factorization as the mechanism that separates d = 4 from d = 8.
- **d:** d in {3,...,7} (negative), d >= 8 (positive). **alpha:** written as beta with NPT iff beta < -1/d. The record cites the 1-copy undistillability boundary as beta = -1/2 (from literature [2,3], not new here).
- **Copies:** Faisal certificate on (C^d)^{tensor 4}; one-copy-of-state framing.
- **Rigorous or numerical:** Rigorous: Lean 4.36.0 (20 theorems, zero sorry), 16 SHA-256 zero-float certificates, 57 tests. The depth ladder values are exact rationals.
- **AI:** Disclosed. Google Antigravity (Section "AI Assistance Disclosure").
- **Touches qutrit endpoint rho(3, -1/2)?** YES, negatively: d = 3 interval covering beta in [-1, -1/3) is refuted for covariant product maps, so beta = -1/2 is excluded for that architecture. The record notes beta = -1/2 is the 1-copy undistillability boundary (cited, not new). No k >= 4 claim.
- **Method:** Irrationality-free walled Brauer Gram decomposition; continuum dual Farkas certificates via Bernstein/McCormick bounds on alpha intervals.

### 5. 10.5281/zenodo.24610109 (record 24610109)
- **Title:** Faisal's one-copy certificate for NPT bound entanglement: an exact check, a further Werner state in dimension 8, and no covariant certificate in dimensions 3 to 7
- **Author:** Aditya Reddy Pullagurla. **Date:** 28 Nov 2026 (created 27 Nov). Preprint, PDF plus zip archive with verifiers.
- **Claim:** (Thm 3) Faisal's (L, M, Q) satisfies the four conditions exactly. (Thm 4) a second triple: L(X) = 161 tr(X) I - 100 X^T, M(X) = tr(X) I + 2X, and an explicit Q with 24 integer coefficients, certifying the Werner state (151 I - 20 F)/9504, alpha = -20/151 < -3/23, at d = 8. (Cor 5, conditional) if Faisal's Lemmas 4-6 are correct, all alpha in [-20/151, -1/8) are NPT bound entangled. (Thm 7) for D in {3,...,7}, no unitarily covariant one-copy certificate (L, M, Q) exists with alpha <= -1/D, endpoint included, using 13 exact rational infeasibility certificates. Remark 9(c): floating-point tests suggest (1)-(4) become feasible for D = 3, 4 when L tensor M is replaced by a sum of products of covariant maps.
- **d:** d = 8 (positive, Thm 4); d in {3,...,7} (negative, Thm 7). **alpha:** I + alpha F, NPT iff alpha < -1/d; Thm 7 at D = 3 covers alpha <= -1/3, so -1/2 is included.
- **Copies:** one-copy certificate in Faisal's sense (Q on four copies of C^d); Remark 9(d) says certificates on two or more copies, and non-Werner states, are not addressed.
- **Rigorous or numerical:** Exact rational arithmetic, checked by a Python verifier and a C++20 port. The author notes the two are not independent. Cor 5 depends on unverified Faisal Lemmas 4-6. Not refereed.
- **AI:** Disclosed. "Claude (Anthropic) and Gemini (Google)" assisted with programs and text.
- **Touches qutrit endpoint rho(3, -1/2)?** YES, negatively, within unitarily covariant one-copy certificates. Remark 9(c) explicitly says the d = 3 negative does not extend to sums of products. No k >= 4 copy claim.
- **Method:** Normal form for covariant (L, M); symmetry reduction of Q; exact infeasibility certificates (Python and C++ port).

### 6. 10.5281/zenodo.24643490 (record 24643490)
- **Title:** NPT Bound Entanglement
- **Author:** Prince Anand. **Date:** 29 Nov 2026. Preprint. Metadata only.
- **Claim:** Unknown. The record has no description, no keywords, no related identifiers, and **access_right = restricted** with **no files**. The thumbnail filename in the API ("SymmetricPowerNPTBoundEntanglement.pdf") is the only hint about content, and it is not verified. It is a new version of parent 24643489, which is not retrievable through the API.
- **d / alpha / copies:** unknown. **Rigorous or numerical:** unknown. **AI:** unknown.
- **Touches qutrit endpoint rho(3, -1/2)?** Unknown. Nothing was read, so no statement is made.
- **Method:** not available. No download attempted.

## Further records found by search (dated since 20 Nov 2026)

Search: Zenodo records API, `q=(<term>) AND publication_date:[2026-11-20 TO 2026-12-31]`, sorted by most recent, terms "Werner", "bound entanglement", "undistillable", "endpoint inequality", "partial trace inequality", "NPT". Searches run on the metadata index (title, description, keywords), not on PDF full text. Hits that matched only on a person's name ("Werner" as author) or unrelated words were discarded.

### 7. 10.5281/zenodo.24548702 (record 24548702). READ IN FULL, relevant
- **Title:** Formal Certification of Rational-Matrix Reductions and Uniform Certificate Blocks for Three Copies of the Werner State in Lean 4
- **Author:** Mar Allen P. Sugui. **Date:** 26 Nov 2026.
- **Claim:** Three-copy rank-two test for Werner states. For d = 3 and d = 4, explicit rank-two witnesses refute nonnegativity for every rational alpha > 1/2 (SharpWitness3/4). At alpha = 1/2 both displayed witnesses give zero, so the three-copy rank-two test does not certify distillability at alpha = 1/2 in any dimension. In d = 4 the record states a sharp curve (1 - 2 alpha)(1 - alpha)^2 for 0 <= alpha <= 1/2, using a mean two-site cut inequality. For every d >= 3, dyad-diagonal bounds and evaluated frame certificates at alpha_0 = 37/80 imply three-copy nondistillability for all rational alpha <= 37/80. The NPT bound-entanglement question is stated as open.
- **d:** d = 3, 4 (witnesses and sharp curve); d >= 3 (37/80 bound, which depends on upstream MacCormack-Bao certificates from Oct 2026 that this record reformulates but does not independently derive). **alpha:** convention rho_alpha = (I - alpha F)/(d(d - alpha)), NPT iff alpha > 1/d.
- **Copies:** exactly three.
- **Rigorous or numerical:** Rigorous within Lean 4.35.0 (632 public theorems, axioms limited to propext, Classical.choice, Quot.sound) and exact Python replay of 343 leading blocks. The 37/80 bound is conditional on the evaluated frame certificates being supplied (the record says they are, from upstream).
- **AI:** Disclosed. "AI coding and auditing models (Gemini 4 Neon, GPT-6.2 Astra, GPT-6.1 Terra)".
- **Touches qutrit endpoint rho(3, -1/2)?** YES, in its convention this is alpha = +1/2 at d = 3. Result: three-copy rank-two distillability is not established at the endpoint (witness vanishes at 1/2). Three-copy nondistillability is established only up to 37/80 < 1/2, so the gap (37/80, 1/2] is left open at d = 3. Only three copies. No claim for k >= 4.
- **Method:** Lean reduction of the three-copy quadratic form to rank-two witnesses; frame/dyad certificates for the uniform bound.

### 8. 10.5281/zenodo.24644555. METADATA ONLY, out of scope
- **Title:** Analytical Neel Optimality, Zero-Float Thermal PPT-Bound Entanglement Proofs, and Constructive Lean 4.35.0 Formalization for Symmetric XY-Chain Covariance Criteria
- **Author:** Lluis Eriksson. **Date:** 26 Nov 2026. ARR-2026-6NY7DR66YF94TTAR. PDF downloaded (1.5 MB), not read beyond the description.
- **Claim (from description):** Thermal spin-1/2 XY chains; analytic Neel optimality for N = 4; PPT-bound entanglement in thermal periodic XX chain; Lean 4.35.0 formalization. Not about Werner states.
- **Touches rho(3, -1/2)?** NO. AI disclosure not checked.

### 9. 10.5281/zenodo.24442820. DESCRIPTION ONLY, not Werner
- **Title:** Exact separable bounds for covariant entanglement witnesses in every dimension and the absence of non-decomposable mirrors, with a correction to Quantum Sci. Technol. 11, 015037 (2026)
- **Author:** Ruqing Chen. **Date:** 22 Nov 2026.
- **Claim (from description):** circulant diagonally covariant witnesses on C^n tensor C^n; exact separable bound for all n >= 2; no non-decomposable mirror in this family; the bound for W[1,...,1,0] is 4/3 at n = 3 and 3/2 for n >= 4; corrects a claim in a published paper about PPT states.
- **Touches rho(3, -1/2)?** NO. It concerns witnesses, not the Werner family. AI not checked.

### 10. 10.5281/zenodo.24432857. DESCRIPTION ONLY, not Werner
- **Title:** Entanglement generation by unequal-dimension Bell-diagonal projections and a no-go theorem for local twirling: an audit and restoration of Phys. Rev. A 109, 012217 (2024)
- **Author:** Ruqing Chen. **Date:** 22 Nov 2026.
- **Claim (from description):** audit of an unequal-dimension Bell-diagonal projection result; no-go for local twirling in d_A < d_B.
- **Touches rho(3, -1/2)?** NO. AI not checked.

Discarded hits (not relevant, based on title and description): 24486953 (Davis, Schmidt number >= 3, Hayden-Preskill), 24484082 (Ma and Zhang, "Werner" as an author name in Schulte conjectures), 24425677 (Rens, phonon pairing; matched "endpoint inequality"). The searches for "undistillable" and "partial trace inequality" returned no records in the window.

## Flags: d = 3 at alpha = -1/2 (qutrit endpoint), k >= 4 copies or all copies

1. **Negative claims, all within one architecture.** Four records (24642264 Thm 3.1(1); 24642256 Thm 2(c); 24646536 Sec. 3 and Table 1; 24610109 Thm 7) claim that Faisal-type certificates (covariant product maps L tensor M with a four-copy Hermitian Q) do not exist for d = 3 when alpha <= -1/3. That includes alpha = -1/2. These records make no claim that rho(3, -1/2) is separable, distillable or undistillable.
2. **Pullagurla Remark 9(c) limits the d = 3 negative.** Floating-point tests suggest the conditions become feasible at d = 3 and 4 when the product L tensor M is replaced by a sum of products of covariant maps. The d = 3 impossibility is therefore specific to the product-covariant form.
3. **No record claims anything about rho(3, -1/2) tensored k >= 4 times, or about all copies.** The only multi-copy result at d = 3 is Sugui (3 copies), and at the endpoint it is inconclusive: the rank-two three-copy witness vanishes at 1/2.
4. **The 1-copy undistillability boundary at beta = -1/2** is cited in 24646536 from the literature ([2,3]). It is background, not a new result.
5. **Conflict to note:** 24642256 states the d >= 9 family with width Theta(1/sqrt(d)), while 24642264 states a closed-form family for all d >= 8. These are different families. Neither is about d = 3.
6. **Unverified:** the Anand record (24643490) has no readable content, so the d = 3 question is open for that record.

## Files
- Downloaded PDFs (untrusted, not executed): scratchpad lit22 subfolders r24642264, r24642256, r24642003, r24646536, r24610109, r24548702, r24644555 under /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit22/
- This report: /home/user/MAJOR/lemma/transfers/ZENODO_NOV.md
- Not committed.
