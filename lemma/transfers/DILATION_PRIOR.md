# Prior-art check: flag dilation of multi-term separable maps, and NPT bound entanglement in d = 3, 4

Scope: literature and priority check only. No calculations. Quotes are verbatim from fetched PDF text (pdftotext output, kept in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit28/pdfs/`). Downloads are untrusted and were not executed.

## 1. Who has published the extension?

**Short answer: the multi-term extension of Faisal's Lemma 5 has been noted, but not as a dilation. No one has published the flag-dilation trick.**

Items found that cite or discuss Faisal arXiv:2611.34921:

- **Zenodo 10.5281/zenodo.24610109** (created 2026-11-27), "Faisal's one-copy certificate for NPT bound entanglement: an exact check, a further Werner state in dimension 8, and no covariant certificate in dimensions 3 to 7" (single author, not refereed). Its Remark 9(c), verbatim:
  > "In floating-point tests, conditions (1)–(4) become feasible for D = 3 and D = 4 when L ⊗ M is replaced by a sum ∑_t L_t ⊗ M_t of products of covariant maps. Lemma 4 of [1] does not use the product form. Lemma 5 does, in Appendix B, Part 2, where the pullback of X_i ⊗ Y_j is a product E_i ⊗ F_j . We do not know whether this step can be replaced."

  This is the closest existing statement to the user's "multi-term separable-map extension of Lemma 5." It is a floating-point observation about feasibility, not an exact result. It also says the Lemma 5 step is where the product form is used, and it leaves open whether that step can be replaced. The flag dilation is one candidate way to replace it. The note does not mention a dilation.

  Its Theorem 7 is restricted to unitarily covariant L, M and to the one-copy (2a)–(2d) system. Quoted: "Theorem 7 concerns this construction only: it does not say whether NPT bound entangled states exist in dimensions 3 to 7, and it does not cover other maps or certificates on several copies."

- **Zenodo 10.5281/zenodo.24642264** (created 2026-11-29), "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness" (Lean 4 and AIRR.SCIENCE record). It states that within the (L, M, Q) framework no certificate exists for d ≤ 7 and gives a closed-form family for d ≥ 8. It does not discuss sums of products or dilations. Its own text says the barrier applies to the (2a)–(2d) framework only. The PDF contains no occurrence of "dilation", "shared", "ancilla" or a multi-term sum in the sense we need.

- **Faisal's arXiv 2611.34921v1** (title "Bound Entanglement with Negative Partial Transpose Exists", authors Faisal, Islam; abstract on arXiv: Werner state (23I − 3·SWAP)/1448 on C^8⊗C^8). Full text grep: no "dilat", "flag", "purif", or sum-of-products extension. Its Lemma 5 uses the product C_n = L^{⊗n} ⊗ M^{⊗n} directly, as the Zenodo note also says.

Other 2026 arXiv items checked (from API queries for "Faisal", "NPT bound entanglement", "negative partial transpose" + "bound entangled", "Werner" + "bound entanglement", submitted Nov 2026 and earlier 2026): none cite Faisal and none state a dilation or multi-term extension. Relevant only by topic: arXiv:2611.04568 (two-qutrit cyclic family, PPT/separability regions, not a dimension-3 NPT BE existence result) and arXiv:2604.17900 (Choi-type maps detecting bound entanglement in 4⊗4; detection of known BE, not existence of NPT BE in d = 4).

Zenodo queries for "dilation separable map shared ancilla", "bound entanglement dilation Lemma", "NPT bound entanglement dimension 3/4" returned no relevant hits. A Zenodo query for "Faisal" returned an error on retry and was not completed, so Zenodo coverage of "Faisal" citations rests on the earlier query for "Faisal AND (NPT OR bound entanglement OR Werner)", which listed the two records above.

**NPT BE in d = 3 or 4: not established in the literature as of the search.** Faisal's abstract claims only d = 8. The Zenodo note 24610109 says its results do not decide d = 3–7 in general, and its floating-point observation (Remark 9(c)) is a feasibility indication for the sum-of-products relaxation, not a certificate. Nothing found claims an exact NPT BE state in d = 3 or 4.

## 2. Classic dilation / separable-map statements

Confirmed from fetched text:

- **Rains, "Entanglement purification via separable superoperators", quant-ph/9707002 (v3, 1998).** Defines a separable superoperator by the form Σ_i A_i (equation 5) with each A_i = A_i^(1) ⊗ A_i^(2). The vector correspondence used is equation 7:
  > "|A⟩ = ∑_i |i⟩⊗A|i⟩ = dim(V)(Id(V) ⊗ A)φ+(V)."

  So Rains encodes linear maps as coherent vectors Σ_i |i⟩⊗A|i⟩, which is the same coherent-vector bookkeeping the user needs. Rains does not state the ancilla trick for sums of products. His remark: "Separable superoperators were implicitly introduced in [3]. There, however, it was implied that the space of separable superoperators is identical to the space of 2-local superoperators, which is certainly not obviously true (and, indeed, can be shown to be false [4])."

- **Chitambar, Leung, Mančinska, Ozols, Winter, "Everything You Always Wanted to Know About LOCC", arXiv:1210.4583v2.** Defines separable maps as "J = (E_1, E_2, ...) ∈ SEP if each E_j is a separable map [VPRK97, Rai97]". Its Choi-based treatment uses maximally entangled registers Φ (coherent), in the LOCC simulation of Eqs. (25)–(26), with Carathéodory's theorem. It does not contain the Σ_t|tt⟩ shared-ancilla statement. The closest statement is the Choi-matrix one: "It is known that E is a separable CP map if and only if Ω is a separable operator with respect to the partition A_1' A_1 : ··· : A_N' A_N [CDKL01]."

- **Watrous, The Theory of Quantum Information.** Could not verify the text. Section headings reported as "Separable mappings and the LOCC paradigm" (chapter 15 in the lecture notes) and "LOCC channels are separable" (15.3.2). The body text was not retrievable from the PDF tool, so no quote is given. Needs a direct read.

Not checked in full (time): Rains and Chitambar are the only primary texts fetched. Bennett et al. and "separable operations with shared randomness" sources were not fetched.

### Closest classic statement, one line
Rains (quant-ph/9707002, eq. 7) writes a linear map as the coherent vector Σ_i |i⟩⊗A|i⟩, which is the same kind of coherent anchor as ũ = Σ_t |tt⟩⊗u, but Rains does not apply it to write a sum of products as one product of local maps.

### Coherent vs. classically correlated ancilla (my reasoning, not from a source)
- Let L̃(X) = Σ_t L_t(⟨t|X|t⟩) and M̃ similarly, where the flag is the ℂ^T factor of the middle space. Both are CP, since they are compositions of a flag compression with the CP maps L_t, M_t.
- Applied to the coherent anchor, cross terms |t⟩⟨s| with t ≠ s are annihilated by the flag compression, so (L̃⊗M̃)(|ũ⟩⟨ũ|) = Σ_t (L_t⊗M_t)(|u⟩⟨u|). The coherent Σ_t|tt⟩ works.
- The classically correlated state Σ_t|tt⟩⟨tt|⊗|u⟩⟨u| gives the same output with the same maps, so the mixed version also reproduces the sum. The difference matters for the all-copy argument, because Faisal's Lemma 4 and Lemma 5 use the rank-one vector |u_n⟩ and a decomposition |v⟩ + |w⟩ = |u_n⟩ (Faisal, Lemma 4, "Step 1"). A mixed anchor is not a single vector, so the vector-level positivity conditions (2a)–(2d) and Ω_{v,w} would not transfer directly. The coherent version keeps one vector, which is why it is the one that can carry Faisal's argument. This is a point to verify, not a settled claim.

## 3. Bottom line for priority

- The dilation of a multi-term sum into one product on ℂ^T⊗ℂ^d with a coherent anchor: **not found in any fetched source.**
- The observation that Lemma 5's product step is the obstruction for a sum of products, and that d = 3, 4 become numerically feasible with a sum: **already in Zenodo 10.5281/zenodo.24610109 (2026-11-27), Remark 9(c), floating-point only.** The dilation would be a direct response to its open question. Priority on the dilation itself is open; the question is posed there.
- Exact NPT BE in d = 3 or 4: **not published as of the search.**

Files: downloads and text extracts in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit28/` (arXiv API XML, Zenodo JSON, `pdfs/*.pdf` and `*.txt`). Nothing committed.
