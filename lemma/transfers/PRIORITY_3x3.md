# Priority check: all-copy NPT bound entanglement in 3x3 / 4x4 (Werner)

Literature only. No proofs or calculations were run. Retrieval date: 2026-11-29.

**Method caveat.** Every arXiv and Zenodo page was read through a fetch-and-summarise tool, not the raw HTML or PDF. Quotes below are the tool's extractions. Where a quote exceeded the tool's quotation limit, it is marked as paraphrase. Treat every "quote" as unverified against the raw text until someone checks it. No files were downloaded; `/tmp/claude-0/.../scratchpad/lit26/` is empty.

## Bottom line

**Is there any prior claim of all-copy NPT bound entanglement in 3x3 or 4x4? NO** (none found rigorous or numerical).

- The only explicit all-copy NPT bound-entanglement claims found are for **8x8** (Faisal, arXiv:2611.34921) and **d >= 8** (Eriksson, Zenodo 24642264 / 24646536).
- For **3x3** (qutrit Werner), the closest items are finite-copy: 3-copy computer-assisted candidate (Zenodo 23134454, anonymous, which explicitly disclaims any all-copy result) and 2-copy / 4-copy numerics in older work.
- For **4x4**, no all-copy or finite-copy undistillability claim was found. One Eriksson record asserts a d=4 certificate, but it conflicts with another Eriksson record (see item E-3).
- The "all copies for d=3 / d=4" status remains a conjecture in the older literature. Its status is described as open in the review literature (arXiv:2406.13491 and the arXiv:quant-ph/0609050 abstract).

## A. Primary and secondary items

### A1. arXiv:2611.34921, Islam Faisal, "Bound Entanglement with Negative Partial Transpose Exists"
- Submitted 25 Nov 2026 (v1).
- Claim (abstract, via the summariser): a specific **8x8** Werner state, rho = (23I - 3·SWAP)/1448 on C^8 x C^8, is NPT and bound entangled. The abstract states that "no LOCC protocol can distill entanglement from any number of copies" (quote from summariser).
- Also claims a separable-operations fidelity bound of about 0.604 and that distillable entanglement is neither additive nor convex.
- Rigorous or numerical: the abstract presents it as a proof. The Pullagurla and Eriksson notes both say the argument relies on lemmas (Faisal's Lemmas 4-6) that they did not independently verify.
- **Covers 3x3 or 4x4?** No. The claim is 8x8 only.
- Not found: any arXiv paper citing it.

### A2. Zenodo 24610109, Aditya Reddy Pullagurla, "A note on Faisal's one-copy certificate for NPT bound entanglement"
- DOI 10.5281/zenodo.24610109. Published 28 Nov 2026 (v1). Independent researcher; not refereed.
- Checks Faisal's one-copy certificate exactly (Theorem 3). Gives a further Werner state in dimension 8 (Theorem 4). Gives a conditional extension (Corollary 5): "If Lemmas 4-6 of Faisal's paper are correct," Werner states in a stated range are NPT and bound entangled (quote from summariser).
- Theorem 7: no **unitarily covariant** certificates in dimensions 3 to 7. It states "Theorem 7 concerns this construction only" and "does not cover other maps or certificates on several copies" (quotes from summariser).
- **Non-product (sum-of-products or flagged) certificates for d = 3 or 4?** Not addressed. The note says nothing beyond covariant certificates.
- **Undistillable for all copies?** Not claimed. The word "undistillable" is absent.
- **Covers 3x3 or 4x4?** Only the covariant-certificate negative result, dimensions 3 to 7. No positive claim.

### A3. Zenodo 24642264, Lluis Eriksson, "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness"
- DOI 10.5281/zenodo.24642264. Published 27 Nov 2026 (v1). Independent researcher.
- Claims (summariser paraphrase): no (L, M, Q) certificate satisfying conditions (2a)-(2d) can certify an NPT Werner state for any d <= 7 ("proving d_min = 8 sharply"). Gives a closed-form NPT bound-entangled Werner family for all d >= 8.
- Rigorous or numerical: the record claims Lean 4 formalisation and exact-rational certificates. Not independently checked.
- **Non-product certificates for d = 3 or 4?** The d <= 7 impossibility is stated for the (L, M, Q) form. Whether that form covers non-product certificates is not stated in the summary.
- **All copies?** No all-copy claim for 3x3 or 4x4.

### A4. Zenodo 24642256, Lluis Eriksson, "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Theta(1/sqrt(d)) Families of NPT Bound Entangled Werner States"
- DOI 10.5281/zenodo.24642256. Published 27 Nov 2026 (v1).
- Claims: (1) fidelity ceiling lowered from (1+sqrt 2)/4 to 1/2; (2) Faisal's covariant local-map mechanism cannot work for d in {3,4,5,6,7}, so d_min = 8; (3) families for d >= 9.
- Quote on d = 3 and 4 (summariser): "strictly impossible across the entire continuum of parameters for every dimension d in {3, 4, 5, 6, 7}" (concerns the covariant local-map mechanism only).
- Quote on all copies (summariser): "every two-qubit output of any separable operation on any number of copies". This concerns two-qubit outputs, not an undistillability claim for 3x3 or 4x4.
- **Covers 3x3 or 4x4?** Negative covariant-mechanism result only. No positive 3x3 or 4x4 claim.

### A5. Zenodo 24646536, Lluis Eriksson, "Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrier d_min=8, Universal All-d>=8 Witness, Theta(sqrt(d)) Depth Scaling, and the d=4 Separable-Mixture Gap"
- DOI 10.5281/zenodo.24646536. Published 27 Nov 2026 (v1). CC BY 4.0.
- Claims (summariser): nine integer dual Farkas certificates refuting U(d)-covariant product maps for d in {3,...,7}. Quadratic family Q(d) "certifying NPT bound entanglement for all integers d>=8". Lean 4 verification of Faisal's d=8 witness.
- **Key item for 4x4.** Claims "an exact d=4 rank-2 separable-mixture certificate satisfying all four Choi-splitting conditions (2a)-(2d)," attributed to Faisal's Lemma 5 as "the mechanism separating d=4 from d=8." A separable mixture is a sum of product terms, so this is a non-product-type certificate claim at d=4. The record does not say whether that certificate yields an NPT bound-entangled state.
- **Conflict.** A3 (24642264) says no (L, M, Q) certificate satisfying (2a)-(2d) works for d <= 7. A5 (24646536) says a d=4 certificate satisfies (2a)-(2d). Both are by the same author and both are unverified. At least one is wrong, or they use different definitions of the conditions. This needs resolving before anyone relies on either.
- **All copies?** The record makes no undistillability claim. The Q(d) family is for d >= 8.
- **Covers 4x4?** Only the d=4 certificate statement (item above). No all-copy claim.

### A6. Zenodo 24660095, Lluis Eriksson, "Bell and tripartite anchor sectors for finite-copy Werner witnesses"
- DOI 10.5281/zenodo.24660095. Published 25 Oct 2026 (v1). Metadata says created 29 Nov 2026.
- Claims: strictly positive sectors of a Werner endpoint partial-trace form on coefficient matrices of rank <= 2, with support restrictions. Includes "a qutrit sector for every copy count of two or more."
- Quotes (summariser): "no unrestricted finite-copy positivity or NPT bound-entanglement result follows." "For a Bell pair we prove the required signed co-Choi comparison in every local dimension at least three."
- Computer-assisted, exact rational arithmetic (not numerical extrapolation).
- **Covers 3x3 or 4x4 all copies?** No. It is finite-copy, support-restricted, and explicitly not an unrestricted NPT bound-entanglement result. Working paper, not screened.

### A7. Zenodo 23134454, anonymous, "Three-copy undistillability of the boundary qutrit Werner state"
- DOI 10.5281/zenodo.23134454. Published 4 Oct 2026 (version 1.1.0-candidate).
- Claim (summariser): "Candidate computer-assisted proof of the unrestricted three-copy qutrit Werner endpoint and its full physical-parameter threshold." Exact rational data plus a portable verifier.
- Quote: "Not journal peer review, exhaustive priority certification or an all-copy result."
- Does the record state whether the qutrit Werner state is NPT? Not in the summary. The summary gives no alpha or lambda value. The word "boundary" appears only in the title.
- **Covers 3x3 all copies?** No. Three copies only, and explicitly disclaims all copies. The licence field says CC0 while the description says MIT (inconsistent metadata).
- This is the closest 3x3 item found. It is a 3-copy, computer-assisted, unrefereed candidate.

### A8. Zenodo 24643490, Prince Anand, "NPT Bound Entanglement"
- Published 29 Nov 2026. No description. Files restricted. Makes no claim that could be verified. Title only.

### A9. arXiv:2608.02647, Tianhao Wu and Qiran Zou, "Sharp Plucker Geometry for Three-Copy Werner Distillation"
- Submitted 31 Jul 2026.
- Claims proofs of nonnegativity of Werner-type coefficient operators for three copies, for positive semidefinite and normal rank-two cases, in any finite local dimension. Nonnormal case needs support-overlap conditions. Calls the three-copy Werner endpoint "the first unresolved three-copy Werner endpoint."
- Rigorous (proof-based), not numerical.
- **Covers 3x3 or 4x4 all copies?** Three copies, dimension-free. No all-copy claim. It is the rigorous three-copy result that Eriksson 24660095 says it builds on.

### A10. arXiv:2402.18037, Qi, Gupur, Wu, Guo, "Unveiling NPT bound problem: From Distillability Sets to Inequalities and Multivariable Insights" (PRA 110, 012406, 2024)
- States the problem as open. Says "limited progress has been made, even on the seemingly simple case of Werner states bound entanglement."
- Gives a bound for N-undistillability "independent of the dimensionality of Werner states" and proposes reducing N-undistillability to log(N) steps. Conjectures Hessian positivity.
- Rigor: the abstract does not settle whether the bound is a full proof. Conjecture elements are conjectures.
- **Covers 3x3 or 4x4 all copies?** No all-copy claim. The dimension-independent bound is a finite-N statement. Treat as unverified until the full text is read.

### A11. arXiv:quant-ph/0510035, Lieven Clarisse, "The distillability problem revisited" (QIC 6, 2006)
- Quote: "strong evidence is given that all 1-copy undistillable Werner states are also 4-copy undistillable."
- Numerical (based on a numerical method). Four copies only.
- Also: "bound entanglement is primarily a phenomenon found in low dimensional quantum systems" (volume estimates; numerical).
- **Covers 3x3 or 4x4 all copies?** No. 4 copies, numerical, not specific to 3x3.

### A12. arXiv:quant-ph/0608095, Vianna and Doherty, "Study of the Distillability of Werner States Using Entanglement Witnesses and Robust Semidefinite Programs" (PRA 74, 052306, 2006)
- Quote: "We perform exact numerical calculations which show 2-undistillability" in a region "previously conjectured to be undistillable."
- Also introduces bases for distillability witnesses "for a tensor product of Werner states with arbitrary number of copies."
- Numerical (exact-arithmetic SDP, not all copies). The abstract does not mention qutrits or d=3.
- **Covers 3x3 all copies?** No. 2-copy numerics. Dimension not stated in the summary.

### A13. arXiv:quant-ph/9910026, DiVincenzo, Shor, Smolin, Terhal, Thapliyal, "Evidence for Bound Entangled States with Negative Partial Transpose" (PRA 61, 062312, 2000)
- Conjectures that "no maximally entangled pure states in 2 x 2 can be distilled" from a two-parameter d x d NPT family. Says this family is canonical for NPT states.
- Conjecture, not a result. Numerical or analytic evidence status is not given in the abstract.
- **Covers 3x3 all copies?** No. Conjectured undistillability (2x2 output), not all-copy in 3x3.

### A14. arXiv:quant-ph/9910022, Dür, Cirac, Lewenstein, Bruß, "Distillability and partial transposition in bipartite systems" (PRA 61, 062313, 2000)
- Quote: "Our results suggest that non-positivity of the partial transpose of a density operator is not a sufficient condition for distillability, when the dimension of both subsystems is higher than two" (quoted from summariser; the quote was split across the tool's segments).
- Analytic or numerical: not stated in the abstract.
- **2 x N claim?** Not in the abstract. The secondary survey claim (2 x N NPT states are distillable) was not verified against a primary source (see section C).
- **Covers 3x3 all copies?** No. Suggests NPT is not sufficient for distillability for d >= 3, which is not the same as undistillability for all copies.

### A15. arXiv:0910.0744, Sperling and Vogel, "Non-existence of bipartite bound entanglement with negative partial transposition" (2009)
- Claims: "Bound entanglement with a nonpositive partial transposition (NPT) does not exist." General dimension. Presented as a proof.
- The comments say the proof has been challenged ("the used angles are not angles between vectors"). Status is contested.
- **Covers 3x3 or 4x4?** Claims no NPT bound entanglement at all, which would rule out all-copy NPT bound entanglement in every dimension. Disputed; not verified. Note it conflicts with the Faisal (8x8) claim.

### A16. arXiv:0802.0329, Tohya Hiroshima, "Bound entangled states with non-positive partial transpose exist" (2008)
- Withdrawn by the author: "This paper has been withdrawn by the author, due a crucial error in the optimization."
- Not a claim.

### A17. arXiv:quant-ph/0609050, Chattopadhyay and Sarkar, "NPT Bound Entanglement: The Problem Revisited" (2006)
- Argues for existence of NPT bound entangled states in d x d (d >= 3) under assumed bounds on Schmidt-rank-two states. Says the question "still remain[s] open."
- Discusses "two copy undistillability of the conjectured family of NPT states."
- Conditional argument, not a proof. Numerical evidence not mentioned.
- **Covers 3x3 all copies?** No. 2-copy discussion, conditional.

### A18. arXiv:quant-ph/0612072, Clarisse, "Entanglement Distillation; A Discourse on Bound Entanglement in Quantum Information Theory" (PhD thesis, 2006)
- Only the abstract was readable. It covers earlier work in a unified way. No specific claims checked.

### A19. arXiv:2406.13491, Hiesmayr, Popp, Sutter, "Bipartite Bound Entanglement" (2024 review)
- States the open problem. Abstract does not mention Werner states, 3x3, or all-copy claims.
- Used as a review pointer only. Its reference list was not read. Check it for 2 x N and 3x3 statements.

## B. Searches with no hit

- arXiv: "bound entanglement 3x3 NPT", "qutrit Werner undistillable all copies", "two-qutrit NPT bound entangled", "NPT bound entanglement smallest dimension". Results are old papers, plus 2008.12971 (two-qutrit indecomposable maps, 2020) and 2209.15267 (Bell-diagonal two-qutrit bound entanglement, 2022). None claims all-copy undistillability.
- arXiv API for "bound entanglement" AND "Werner", submitted since 1 Oct 2026: only 2611.34921 (Faisal).
- Zenodo API, since 1 Oct 2026, "Werner", "qutrit", "bound entanglement": the first 15 hits and the next chunk were read. The results are topically unrelated except for items A4 to A8 above. The API response was truncated at 175421 characters; only characters 0 to 100000 and the chunk from 100000 were read.
- Zenodo records 24610109, 24642264, 24642256, 24646536 were fetched directly. Records 24642264 and 24646536 are by Eriksson, as above. Also matched: 24660095 (Eriksson), 23134454 (anonymous), 24643490 (Anand).
- Papers citing Faisal (2611.34921): none found by search. The Zenodo records are the only citing items, and they are not peer-reviewed.
- arXiv 2611.34921 is not the same as the "Faisal certificate" in any other source found. "Sum of products certificate" as a term: not found in any retrieved text.

## C. Classic results (partially verified)

- **2 x N distillability.** The secondary survey (via search) says "the 2 x N NPT states are distillable, citing earlier works." This was not found in any primary text retrieved, and the 2 x N theorem was not read. Treat as **unverified**. Check the original Horodecki papers (1997-1998) and Dür et al. (2000) directly.
- **2x2 and 2x3 PPT = separable.** The 2008.12971 and 2209.15267 abstracts state that for 2x2 and 2x3, PPT (and thus NPT) classification is clean. This is the Peres-Horodecki separability result, not a distillability result. It does not directly apply to undistillability.
- **3x3 and bound entanglement.** The existence of PPT bound entanglement in 3x3 is known (Horodecki et al.). The original PPT bound entanglement construction was not retrieved in these searches.
- **Werner states, all-copy conjecture.** The conjecture that Werner states with 1/(d-1) < lambda <= 1 (d >= 3) are NPT bound entangled, and undistillable for all copies, appears in secondary sources (search summaries of quant-ph/0510035 and arXiv:2402.18037). Evidence cited: numerical 2- and 3-copy undistillability for d=3 (attributed to the Horodecki 1999 numerics, not confirmed in primary text), Vianna-Doherty 2-copy numerics, Clarisse 4-copy numerics. No primary source found proves all copies in 3x3 or 4x4.

## D. Answers to the specific questions

1. **Any all-copy NPT bound-entanglement claim in 3x3 or 4x4?** No, none found, rigorous or numerical.
2. **8x8 (Faisal).** Claims NPT bound entanglement with undistillability for "any number of copies" for one specific 8x8 Werner state. Not 3x3 or 4x4.
3. **Pullagurla (24610109).** Checks Faisal's one-copy certificate; conditional extension to Werner states in dimension 8 range; no covariant certificates in d = 3 to 7. Does not state a non-product result for d = 3 or 4.
4. **Eriksson (24642264, 24642256, 24646536).**
   - 24642264: no (L, M, Q) certificate works for d <= 7; closed family for d >= 8.
   - 24642256: covariant mechanism impossible for d in {3,...,7}.
   - 24646536: claims an exact d=4 rank-2 separable-mixture certificate satisfying (2a)-(2d). Conflicts with 24642264. Flag for resolution. Not a verified 4x4 NPT bound-entanglement claim (the record does not say it yields an NPT bound-entangled state).
   - None of the three explicitly states whether d = 3 or 4 can be reached by non-product certificates for all copies.
5. **Qutrit Werner, 3-copy.** Zenodo 23134454 (anonymous, computer-assisted candidate) and Wu-Zou 2608.02647 (rigorous, 3 copies, dimension-free) are the 3-copy results. Neither is all-copy. The 23134454 record disclaims all-copy results.
6. **Papers citing Faisal.** None found.

## E. Recommended follow-up (not done)

- Read the full texts (not summaries) of arXiv:2611.34921 Lemmas 4-6 and Theorem for 8x8 before accepting any of the Zenodo follow-ups.
- Resolve the E-conflict between 24642264 and 24646536 on d = 4.
- Get the primary 2 x N result (Horodecki et al. 1997-1998; Dür et al. 2000) and the Horodecki 1999 numerical 3x3 work, to confirm the 2-copy/3-copy numerics.
- Check the Zenodo 23134454 full text for the NPT status and the exact parameter threshold of the "boundary" qutrit Werner state.
