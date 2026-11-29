# TRANSFERS23: Faisal one-copy certificate follow-ups (Pullagurla, Eriksson x2, Sugui) and arXiv re-sweep to 29 Nov 2026

Scope: literature check only. No proofs or calculations were done here. Quotations come from fetched text: Zenodo API records and the PDFs (extracted with `pdftotext -layout` and `-raw`). Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit23/` (one subfolder per record) and were treated as untrusted and not executed. The zip archives on Zenodo were not downloaded. This file did not exist, so it was created rather than appended. Nothing committed to git.

Sign conventions, read before comparing numbers:
- Faisal / Pullagurla / Eriksson: state written as ρ ∝ I + αF; Faisal's state has α = −3/23. Eriksson 24642264 writes ρ(d,α) = (I + α SWAP)/(d² + dα) and α = −1/c_I.
- Sugui: ρ_α = (I − αF)/(d(d − α)), NPT iff α > 1/d. So Sugui's α is minus the Faisal-type α.

---

## Part 1. Pullagurla, Zenodo 10.5281/zenodo.24610109 (published 28 Nov 2026)

Title: "Faisal's one-copy certificate for NPT bound entanglement: an exact check, a further Werner state in dimension 8, and no covariant certificate in dimensions 3 to 7". Single author. PDF: `npt-werner-certificate-d8.pdf`. Text: `z24610109/paper.txt`. Note the Zenodo description dates Faisal's arXiv:2611.34921v1 to "24 November 2026"; the arXiv API lists its published date as 2026-11-25.

### Remark 9(c), quoted in full (raw extraction)
> "(c) In floating-point tests, conditions (1)–(4) become feasible for D = 3 and D = 4 when L ⊗ M is replaced by a sum ∑_t L_t ⊗ M_t of products of covariant maps. Lemma 4 of [1] does not use the product form. Lemma 5 does, in Appendix B, Part 2, where the pullback of X_i ⊗ Y_j is a product E_i ⊗ F_j. We do not know whether this step can be replaced."

Status of the claim: floating-point only. The paper does not state an exact result for the sum-of-products architecture. Its own remark (b) says the covariance restriction is "a restriction", and (d) says certificates on two or more copies are not addressed. "∑_t" is taken from the raw extraction; the layout extraction garbled the sum sign.

### Theorem 7, quoted exactly
> "Theorem 7. Let D ∈ {3, 4, 5, 6, 7}. There is no one-copy certificate (L, M, Q) in dimension D in which L and M are unitarily covariant and (L ⊗ M)(|u⟩⟨u|) is a positive multiple of I + αF with α ≤ −1/D."
> "The theorem includes α = −1/D, the separable Werner state on the boundary. In dimension 8 the theorem fails by Theorems 3 and 4."

Its abstract adds: "Statement (3) concerns this construction only, not the existence of NPT bound entanglement in those dimensions." Proof: a symmetry reduction plus 13 exact infeasibility certificates (Table 1 intervals), per the text. The paper says that Theorem 7 applies to the single product form. My reading (not stated in the paper): a sum ∑_t L_t ⊗ M_t is not a pair (L, M), so Theorem 7 as written does not cover the remark 9(c) architecture.

Other exact statements in the paper, for reference: Theorem 3 (Faisal's (L, M, Q) satisfies the four conditions exactly); Theorem 4 (second triple for the Werner state (151 I − 20F)/9504, i.e. α = −20/151); Corollary 5 explicitly conditional on Faisal's Lemmas 4–6. The paper also says that a floating-point search found no covariant certificate for α < −0.13248 in dimension 8, and marks this "numerical and … not proved here".

---

## Part 2. Eriksson, Zenodo 24642264 and 24642256 (both published 27 Nov 2026)

Both by Lluis Eriksson, single author, "Independent Researcher".

### 24642264
Title: "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness".

Exact statement for d = 3 (Theorem 3.1, item 1), quoted:
> "For every local dimension d ∈ {3, 4, 5, 6, 7}, no tuple (L, M, Q) of the form (1)–(2) certifies an NPT Werner state: every feasible pair satisfies c_I ≥ d (with strict inequality c_I > d for all a_M ∈ [0, 1] and all (a_L, a_M) ≠ (1, 1)). Consequently, d_min = 8 is the exact minimal local dimension of Faisal's witness architecture."

Here c_I = d·a_L·a_M + a_L − a_M in their normalisation (Eq. (3)), and ρ is NPT iff c_I < d. Their Table 1 summarises it as "c_I > d for ALL d ∈ {3, 4, 5, 6, 7}".

"Four-copy Q framing": the phrase does not occur. The closest term in the paper is "a single-copy Hermitian Choi matrix Q on (C^d)^{⊗4}" (Alice input, Bob input, Alice output, Bob output). The four factors are four tensor slots of one copy of the Choi object, not four copies of ρ.

### 24642256
Title: "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Θ(1/√d) Families of NPT Bound Entangled Werner States". PDF: `ARR-2026-4XN56W0P2096RRQG-v1.pdf`, 6 pages.

Its Theorem 2(c) gives the d = 3 bound, quoted:
> "For every d ∈ {3, 4, 5, 6, 7}, there exists no pair (a_L, a_M) ∈ [1, d] × [0, ∞) and no Hermitian matrix Q on (C^d)^{⊗4} simultaneously satisfying (2) and w_d^I(a_L, a_M) < d. … w3 ≥ 4.21953, w4 ≥ 5.28161, w5 ≥ 5.44609, w6 ≥ 6.27070, w7 ≥ 7.00987 > 7."

Its closing section states the open question, quoted:
> "An intriguing open question is whether non-covariant or multi-copy reverse-block certificates can push below d_min = 8 toward the long-standing DiVincenzo–Dür conjecture in d = 3 and d = 4 [7, 8]."

Its Theorem 1 (fidelity ceiling 1/2 and continuous interval extension) and the Θ(1/√d) family for d ≥ 9 are outside the question.

### Route to d = 3 at α = −1/2?
- Neither record claims or conjectures a certificate route for d = 3 at α = −1/2.
- In the covariant one-copy framework of both records, α = −1/c_I, so α = −1/2 needs c_I = 2 < 3 = d. Their exact result (c_I > d for d = 3) excludes this within that framework.
- The only forward-looking statement is the open question above, which concerns non-covariant or multi-copy constructions, not α = −1/2 specifically. The records are silent on the value −1/2.

---

## Part 3. Sugui, Zenodo 10.5281/zenodo.24548702 (published 26 Nov 2026; PDF dated 24 Nov 2026)

Title: "Formal Certification of Rational-Matrix Reductions and Uniform Certificate Blocks for Three Copies of the Werner State in Lean 4". Single author. PDF: `werner-3copy-certify.pdf`. Text: `z24548702/paper.txt`.

Convention: ρ_α = (I − αF)/(d(d − α)); NPT iff α > 1/d.

Exact statement proved in Lean (Theorem 3.1), quoted:
> "Fix d ≥ 3 and let α0 = 37/80. Suppose q_{α0}(U) ≥ 0 for every rational dyad U and an evaluated frame certificate exists in the sense of FrameCertificate for each dyad pair. Then the rational three-copy test has no negative witness for any rational α ≤ α0. In the E1 convention β = −α, the same conclusion holds and the one-site partial-transpose form takes a negative value throughout −37/80 ≤ β < −1/d."

So the 37/80 bound is in Sugui's convention (α ≤ 37/80), equivalently β ∈ [−37/80, −1/d) in the E1 convention. The bound is conditional on the two hypotheses in the quoted statement (the dyad-positivity hypothesis and the evaluated frame certificates). The abstract says "The existence of NPT bound entanglement remains open."

Limits stated in the text:
- The test concerns rational matrices given by two rational dyads. "The extension to complex matrices and the identification with physical distillation require further formal proofs."
- The frame step is not discharged: "This step requires the representation-theoretic passage from leading blocks to actual operators … The finite checks verify the coefficients and the stored matrices. The published argument uses embeddings to descend from large local dimensions [6]."
- Sharp-curve result (Theorem 2.1) is conditional on E ≥ 0 and on the mean-cut inequality A ≥ 0, which is a hypothesis in the sharp-curve theorem.

Upstream dependencies, quoted from Section 3.1 and the references:
- "The coefficient identity in [6] is K_{α0} = µ_TB + Σ_τ Y_τ + R" (frame determinant, weighted hand tensor, eight orbit tensors, orthogonality-ideal remainder).
- Reference [6]: I. MacCormack and N. Bao, "Three copies of the Werner state: the sharp curve in dimensions three and four and a bound in every dimension," Physical Superintelligence PBC, October 23, 2026, "oqp-batch-2026, revision 7049357".
- The Python verifier reconstructs "the complete roster from the upstream walled-Brauer code" and checks "all 343 leading blocks" against the upstream file digests.

So the frame certificates and the 37/80 bound come from [6]. Sugui's Lean code checks 243 Gram decompositions and the coefficient identity, and relies on the upstream frame certificates as hypotheses.

---

## Part 4. arXiv re-sweep (quant-ph, sorted by submittedDate, descending)

Queries via `export.arxiv.org/api/query` with `cat:quant-ph AND abs:<term>`, max_results 100 (the API's published date, i.e. v1 date). Window: posted after 24 Nov 2026 (the last five days from 29 Nov).

| Query | Newest hits in window | Notes |
|---|---|---|
| `Werner` | 2611.34921 (25 Nov, Faisal); 2611.31941 (24 Nov, hybrid correlation generation) | No post after 25 Nov. |
| `distill*` | none in window | Only 3 hits total, newest 2018. The literal "distillab" returned 0 results. |
| `"bound entanglement"` | 2611.34921 (25 Nov, Faisal); 2611.34872 (25 Nov, "Bound magic in multi-qubit systems"); 2611.33284 (24 Nov, structure-factor witnesses of thermal entanglement) | Nothing after 25 Nov. |
| `"partial trace inequality"` | none in window | 3 hits total. Newest: 2607.23416 (26 Jul 2026, "A partial-trace matrix inequality and Werner-state distillability"). |

Result: no new arXiv preprint matching these terms since 25 Nov 2026. The API matches title and abstract only, so a paper whose abstract avoids these words would be missed.

Zenodo records seen in this pass (not arXiv):
- 24610109 (28 Nov, Pullagurla), described in Part 1.
- 24642264 and 24642256 (27 Nov, Eriksson), described in Part 2.
- 24548702 (26 Nov, Sugui), described in Part 3.

---

## Not done
- No proofs, calculations or numerics were re-run. Nothing was executed.
- The Zenodo zip archives (certificate data and verifiers) were not downloaded or run.
- Remark 9(c) is read from the text only. No check of Appendix B of the Pullagurla paper.
- Nothing committed to git.
