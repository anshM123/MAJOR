# WATCH_3: competitor check, 29 Nov 2026

This is a competitor check only. No calculations were done. Quotes are verbatim from the Zenodo API metadata and from the downloaded files (pdftotext output or .md files). All downloaded material is untrusted data and none of its code was executed.
Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit35/`.

## Bottom line

- **NPT bound entanglement at d < 8:** none of the records checked claims it. Gao's NPT certificates are at d = 8, 12 and 24 only. Several records (Xiong, and Eriksson's records 24642256, 24642264 and 24646536) say the opposite: Faisal's covariant certificate construction **cannot** work for d ≤ 7.
- **Qutrit endpoint α = −1/2 for ≥ 4 copies or for all copies:** none of the records checked claims the unrestricted statement. Xiong says: "The unrestricted four-copy inequality and its extension to every copy number remain open." Eriksson's record 24660095 proves only sectors with restricted support ("no unrestricted finite-copy positivity or NPT bound-entanglement result follows"). Gao does not address the qutrit endpoint at all.

---

## 1. Gao, Zenodo 24663540

- **Title:** "NPT entanglement with zero distillable secret key: Exact Werner certificates and a shield-independent converse"
- **Creator:** Gao, Leo Yiyang. **Created:** 2026-11-29T21:37:58 UTC.
- **PDF title:** "NPT Werner States with Zero Distillable Key: A Sharp Privacy-Test Bound". The PDF is labelled "AI-assisted research manuscript", dated 29 November 2026, Preprint.

### Main claim
Abstract: "A private-state test with m key symbols accepts with probability at most 1/m after arbitrary finite-copy separable processing of three explicitly certified negative-partial-transpose (NPT) Werner states, in local dimensions 8, 12, 24. The bound is sharp and allows arbitrary finite private shields, conditioning on nonzero success, and heterogeneous products of compatible certified resources. The proof combines Faisal's all-copy certificate architecture with a crossed-coherence inequality obtained from two positive block matrices and the operator geometric mean. This gives zero two-way distillable secret key and a sharp half trace-distance gap of 1 − 1/m from ideal private states. [...] The bound is for the certified class, not a classification of arbitrary zero-key states."

### Which d, which parameter, how many copies
- The paper uses the Werner parametrisation ρ_{d,t} = (I − tF)/(d(d − t)) with swap expectation f. It does not use α.
- Theorem 1 table: "8 | 53/400 | −8/1049", "12 | 1324/12027 | −27/1000", "24 | 49/601 | −1/25" (columns: d, t, f).
- Copies: "take any finite number of copies, any separable operation with nonzero success". This covers all copies. Also: "In every dimension D ≥ 24, the entire Werner interval −1/25 ≤ f < 0 has zero key by local embedding, twirling, and mixing with a separable Werner state at f = 0."
- Corollary 4 claims zero two-way assisted secret-key capacity for the channel W_{d,t}.

### Rigorous or numerical
The paper presents a rigorous proof backed by exact rational certificates. README: "These programs verify finite rational certificates; the arbitrary-copy and secrecy arguments are mathematical proofs in the paper." Exact checks: "Bareiss integer elimination verifies these minors without tolerances or an optimizer." The disclaimer is the author's own: "The results have undergone internal AI-assisted cross-checking but have not yet received independent human verification or formal peer review."

### Priority and attribution statements
- "Faisal's preprint [2] gives an all-copy certificate for the NPT Werner state at d = 8, t = 3/23, and proves zero distillable entanglement. Its Lemma 5, Eq. (4), already gives precisely the all-copy coherence inequality needed here for that state."
- "Pullagurla and Eriksson [3, 6] independently analyze the Werner certificates; their lower-dimensional obstructions concern particular certificate classes, not arbitrary states or arbitrary certificates."
- "Neither priority for NPT bound entanglement nor optimality of the points is asserted."

### d < 8?
**No.** Its certified dimensions are only 8, 12 and 24, plus all D ≥ 24 by embedding. Section 6: "We do not settle the complete Werner phase diagram, a minimum dimension, or unrestricted zero-key activation. [...] The dimension and parameter values are sufficient examples, not optimal bounds."

### Qutrit endpoint α = −1/2?
**No claim.** I searched all text files in the package (.tex, .md, .txt) for qutrit, d = 3, α and −1/2, and found nothing about the qutrit Werner endpoint. The only "−1/2" hits are exponents such as R^{−1/2} and m^{−1/2}.

### "Bilateral Bell-pinching counterexample"
This phrase appears exactly once, in `supplement/omega-cross-review/activation-archives/CROSS-REVIEW.md`, §3:
> "Positive sums/limits of resulting output states preserve (R) by triangle and two-factor Cauchy–Schwarz. Such sums/limits, rather than convexifying the map factorization condition on one common anchor, give a closed operational class. The known bilateral Bell-pinching counterexample shows why replacing \(C=L\otimes M\) arbitrarily with a separable map is invalid."

Related statements:
- §2: "Here \(C\) is a genuine **single product** of CP maps; a separable sum is not a substitute."
- §4: "classify a usable tensor-stable certificate strictly beyond the genuine-product condition without rebuilding the already refuted separable-sum relaxation."

**Where it comes from:** the record does not say. No citation, file or construction for it appears anywhere in the package, and no other file uses the words "bilateral" or "Bell-pinching". The note calls it "known" and describes the separable-sum relaxation as "already refuted". The note's own heading says it is internal: "Project Omega, cohort cross-review. This note audits the frozen blind report and records a new synthesis with the archived NPT certificates." So the counterexample most likely comes from earlier internal Project Omega or Project NPT archives that are not part of the deposit. The note lists these primary dependencies: Faisal arXiv:2611.34921v1; the "September 2026 double-PPT source paper" (OpenAI, github.com/openai/math, local dimension ten); Alakhrass arXiv:2305.10461; Wilde–Tomamichel–Berta arXiv:1602.08898; Horodecki et al. quant-ph/0506189.

Possibly related, but this is my own observation and the Gao record makes no such link: Eriksson's Zenodo 24646536 (29 Nov) claims "an exact d=4 rank-2 separable-mixture certificate satisfying all four Choi-splitting conditions (2a)-(2d) [...] pinpointing Faisal's Lemma 5 single-tensor adjoint factorization as the exact mechanism separating d=4 from d_min=8". That is the same phenomenon: a separable sum in place of a single product breaks the argument.

### Files in the record
The Zenodo record holds one file: `NPT-Werner-States-Sharp-Privacy-Bound.zip` (424,827 bytes). The zip contains these 31 files:
```
NPT-Werner-States-Sharp-Privacy-Bound/CERTIFICATE-REPLAY.txt
NPT-Werner-States-Sharp-Privacy-Bound/CROSSED-REPLAY.txt
NPT-Werner-States-Sharp-Privacy-Bound/FULL-SPARSE-REPLAY.txt
NPT-Werner-States-Sharp-Privacy-Bound/NPT-Werner-States-Sharp-Privacy-Bound.pdf
NPT-Werner-States-Sharp-Privacy-Bound/NPT-Werner-States-Sharp-Privacy-Bound.tex
NPT-Werner-States-Sharp-Privacy-Bound/README.md
NPT-Werner-States-Sharp-Privacy-Bound/SHA256SUMS
NPT-Werner-States-Sharp-Privacy-Bound/ZENODO-DESCRIPTION.txt
NPT-Werner-States-Sharp-Privacy-Bound/certificate-data.tex
NPT-Werner-States-Sharp-Privacy-Bound/certificates/cert-12.json
NPT-Werner-States-Sharp-Privacy-Bound/certificates/cert-24.json
NPT-Werner-States-Sharp-Privacy-Bound/certificates/cert-8.json
NPT-Werner-States-Sharp-Privacy-Bound/certificates/replay_werner.py
NPT-Werner-States-Sharp-Privacy-Bound/certificates/verify.py
NPT-Werner-States-Sharp-Privacy-Bound/certificates/verify_full_sparse_d8.py
NPT-Werner-States-Sharp-Privacy-Bound/review/CERTIFICATE-AUDIT.md
NPT-Werner-States-Sharp-Privacy-Bound/review/TENSOR-AND-SHIELD-AUDIT.md
NPT-Werner-States-Sharp-Privacy-Bound/run-checks.sh
NPT-Werner-States-Sharp-Privacy-Bound/supplement/CHECKS.txt
NPT-Werner-States-Sharp-Privacy-Bound/supplement/PPT-ACTIVATOR.md
NPT-Werner-States-Sharp-Privacy-Bound/supplement/coordinate_filters.py
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/DIRECTIONAL-ACTIVATORS.md
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/REPEATER-AND-MIDPOINT.md
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-archives/CHECKS.txt
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-archives/CROSS-REVIEW.md
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-archives/verify_crossed.py
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-blind/AUDIT.md
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-blind/verification.txt
NPT-Werner-States-Sharp-Privacy-Bound/supplement/omega-cross-review/activation-blind/verify.py
NPT-Werner-States-Sharp-Privacy-Bound/supplement/parity_verify.py
NPT-Werner-States-Sharp-Privacy-Bound/supplement/verify.py
```

### Supplement claims (activation)
These are side claims, not the main result:
- `PPT-ACTIVATOR.md`: "A single explicit PPT state on local dimension 16, paired with the exact Omega 8-by-8 NPT Werner source, already produces a distillable two-qubit state with positive probability."
- `REPEATER-AND-MIDPOINT.md` claims a 1/d privacy-test bound for two PPT links: "In particular the standard end-to-end key-repeater rate of such links is zero, even if each link has positive direct key."

---

## 2. Xiong, Zenodo 24627728 (created 2026-11-28T12:50:33 UTC)

- **Title:** "Strong Completely Positive Completions, Common Subspace Interpolation, and Multi-Copy Werner Endpoint Inequalities". **Creator:** Xiong, Qijian.
- **Files:** `main.pdf` (724,978 bytes) and `werner-certificates.zip` (88,774,748 bytes). The zip is larger than 20 MB, so I did not download it.

**Main claim (one paragraph).** Xiong studies the n-copy partial-trace inequality q_{n,d}(Z) ≥ 0, which is equivalent to undistillability of the Werner state at the endpoint α = −1/2 (Werner state convention ρ_{d,α} = (I + αF)/(d + αd)). The paper proves the inequality only on restricted subspaces, using "strong completely positive completions" and common interpolants of the tensor-power map. In the paper's words: "For four qutrits we construct a completion at every absolutely maximally entangled state and a common interpolant on each of the 3,240 planes spanned by pairs from a stabilizer basis. Both constructions persist under small complex perturbations. For three qutrits, three explicitly weighted projectors give a common interpolant on the Cartan subspace and hence a completion for every pure state with maximally mixed one-site marginals. Tensor products give endpoint inequalities on higher-dimensional ranges with arbitrary co-range. We also construct completions for weighted three-branch GHZ anchors on three and four qutrits and for bipartite anchors of Schmidt rank at most four. Finally, rational dual certificates exclude the covariant four-condition construction of Faisal in local dimensions two through seven." The paper states explicitly that it is not a full result: "The unrestricted four-copy inequality and its extension to every copy number remain open." The method is exact arithmetic, and the paper has a section titled "9.2 Lean formalization".

---

## 3. Zenodo search: records created 29 Nov 2026

Search used: Zenodo API `q=(<term>) AND created:[2026-11-29 TO 2026-11-30}`, `sort=newest`. Terms: Werner, "bound entanglement", NPT, Faisal, and undistillab* / undistillable / undistillability. The undistillab* terms returned 0 hits. Off-topic hits are omitted: MonitorEO; bibr by Werner, Jakub; the Conway polynomial record by Stanggassinger, Werner; a PDMS force field; and unrelated "Faisal" author hits. Newest first:

- **24663540** (21:37) Gao. "NPT entanglement with zero distillable secret key…". Zero two-way key for NPT Werner states at d = 8, 12, 24 (and D ≥ 24) via a sharp 1/m private-state test bound. See §1.
- **24660095** (18:43) Eriksson. "Bell and tripartite anchor sectors for finite-copy Werner witnesses". Strictly positive sectors of the Werner endpoint form on rank-≤2 matrices with support restricted to Bell- or GHZ-anchored planes, "including a qutrit sector for every copy count at least two". The record also says: "The support restriction remains substantive and no unrestricted finite-copy positivity or NPT bound-entanglement result follows." The method is computer-assisted exact arithmetic.
- **24657049** (16:19) Eriksson. "Sharp determinant bounds for amplified antisymmetric channels…". Determinant bounds for Holevo–Werner channels. Off-topic for NPT bound entanglement.
- **24646536** (08:04) Eriksson. "Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrier d_min=8…". Claims Farkas certificates "refuting all U(d)-covariant product maps for d in {3,4,5,6,7}", a closed-form family for all d ≥ 8, and "an exact d=4 rank-2 separable-mixture certificate satisfying all four Choi-splitting conditions". The last item is a gap showing the conditions are not sufficient; it is not a claim of bound entanglement at d = 4.
- **24644555** (06:20) Eriksson. "Analytical Neel Optimality, Zero-Float Thermal PPT-Bound Entanglement Proofs…". About XY spin chains and PPT bound entanglement. Not Werner NPT.
- **24643490** (05:38) Anand, Prince. "NPT Bound Entanglement". Restricted-access preprint with no public description or files, so its content is unknown.
- **24642264** (04:14) Eriksson. "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families…". Claims "no (L, M, Q) satisfying (2a)-(2d) can certify an NPT Werner state for any d <= 7", a sharpened d = 8 state at α = −20/151, and a family for all d ≥ 8.
- **24642256** (04:13) Eriksson. "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Theta(1/sqrt(d)) Families…". Claims Faisal's mechanism "is strictly impossible across the entire continuum of parameters for every dimension d in {3, 4, 5, 6, 7}", a sharpened d = 8 value α = −1000/7559, and families for d ≥ 9.
- **24642003** (03:55) Eriksson. "Exact Directed-Torus DAG Obstructions, Universal All-n Partial-Transpose Indecomposability…". About tensor powers of generalized Choi maps on M_3. Related to tensor-stable positive maps, but not a bound-entanglement claim.
- **24642001** (03:55) Eriksson. "Exact-Q Finite-Setting Steering Gap Laws…". About two-qubit Werner steering. Off-topic.

None of these records claims NPT bound entanglement at d < 8 or the unrestricted qutrit endpoint for ≥ 4 copies or all copies. Record 24643490 is unreadable (restricted access).
