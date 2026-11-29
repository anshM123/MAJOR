# TRANSFERS11: literature extraction (Werner endpoint, k >= 4)

Scope: literature only. No proofs or calculations. Quotes marked [verified] were checked against fetched text; items marked [search excerpt] came only from search snippets and are not verified against the paper.
Downloads: none needed; all text came from WebFetch of arXiv abs/HTML pages. Scratchpad folder created: /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit11/ (empty).

## 1. Nonnormal rank-2 tools

### 1a. Wu–Zou crossed-Gram reduction, arXiv:2608.02647 ("Sharp Plucker Geometry for Three-Copy Werner Distillation", Tianhao Wu, Qiran Zou, submitted 31 Jul 2026) [verified, HTML v1]

Section 7.1, Proposition 7.1 (Exact crossed-Gram reduction), verbatim:
- "Let u1,u2 and v1,v2 be orthonormal pairs and put Ar = |ur⟩⟨vr|."
- "Then q3(z1 A1 + z2 A2) ≥ 0 for all z1, z2 ∈ ℂ if and only if G(u1, u2; v1, v2) ⪰ 0."
- "Equivalently, the remaining scalar inequality is |b3(A1, A2)|² ≤ q3(A1) q3(A2)."

Section 7.2, Lemma 7.4 (Product-reference switched Schur complement), verbatim:
- "Let u = u1⊗u2⊗u3 be a normalized product vector and let x be arbitrary."
- "Then A ≻ 0 and D − L A⁻¹ L† ⪰ 0."

Section 7.2, Theorem 7.3 (product ray in either support plane), verbatim:
- "Let rank C ≤ 2. If either ran C or ran C† contains a nonzero fully product vector, then q3(C) ≥ 0." (proved using Lemma 7.4)

Section 7.2, Theorem 7.2 (local output–input support overlap), verbatim:
- "Let ξ = vec C have Schmidt rank at most two across the output–input cut."
- "Suppose that, for some site i, there are projections P_i, Q_i such that" (condition ξ = (P_i ⊗ Q̄_i ⊗ I) ξ)
- "If τ_i = Tr(P_i Q_i) ≤ 2, then q3(C) ≥ 0."
- "In particular, this holds if either rank P_i ≤ 2 or rank Q_i ≤ 2."
- Equation (38): "min(d1, d2, d3) ≤ 2, rank C ≤ 2 ⟹ q3(C) ≥ 0."

Dependencies noted in text (statements NOT read): Gurvits–Barnum Hilbert–Schmidt ball theorem; two-copy endpoint theorem [29, Theorem A]. Full text read to char 100000 of 116084; remainder (Appendix C tail) not read.

Abstract [verified]: the paper proves endpoint nonnegativity for PSD rank-two coefficients and for the normal rank-two sector; for nonnormal operators, an exact crossed-Gram criterion gives nonnegativity when local output–input support overlap is at most two, or when a support plane contains a product ray.

### 1b. Tools not found
- "crossed Cauchy–Schwarz", "Gram matrix of two vectors under tensor-product weight operator", "2x2 operator matrices with tensor-product blocks", "Schur complement tensor product positivity", "completely copositive maps tensor power": no source found that addresses the nonnormal rank-2 X = |a⟩⟨b| + |c⟩⟨e| setting. Hits were general (Johnston–Plosker–Torrance–Varona, arXiv:2507.10327, Hadamard powers / generalized Cauchy–Schwarz; arXiv:2509.15201 copositive matrices; arXiv:2607.13251 "Completely Positive Matrix Products"), not checked for relevance to this setting. [search excerpt only]

### 1c. Relevant 2026 Werner rank-2 papers (k = 2 side)
- arXiv:2607.24479, Bharti, Gajjala, Haug, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions" (submitted 27 Jul 2026). Abstract [verified, partial]: "...the sum of the squared Hilbert--Schmidt norms of its two partial traces" bounded for "every rank-at-most-two operator" (search excerpt wording; not verbatim-checked). Abstract [verified]: "the quadratic form factorizes exactly on tensor-factorized witnesses; for any such decomposition, the endpoint inequality holds if its possible rank-two factor is supported on a block containing at most two copies." Also gives "three exact formulations" of the open k-copy problem (statements NOT read verbatim). Search excerpt [unverified]: the two-copy proof "does not formally extend by induction, because partial traces can raise rank", and at alpha = -1/2 undistillability is equivalent to nonnegativity of the endpoint partial-trace form on rank <= 2 operators; constants gamma_k > 0 exist with alpha >= -gamma_k implying k-copy undistillability.
- arXiv:2607.24309, Fraser, Huber, Pozsgay, Vona, "On the two-copy distillability of Werner states and a new partial trace inequality" (27 Jul 2026). Abstract [verified excerpt]: "for all C in M_{d1 d2}(C) of rank at most r <= d1 d2: ||tr_1(C)||_F^2 + ||tr_2(C)||_F^2 <= r ||C||_F^2 + (1/r)|tr(C)|^2". Claims rho(d,alpha) is two-copy undistillable for every d >= 2 iff alpha >= -1/2 (paraphrase of abstract). No k >= 3 content on page.
- arXiv:2607.23416, Song, Chen, "A partial-trace matrix inequality and Werner-state distillability" (26 Jul 2026). Abstract [paraphrase]: rank-at-most-two partial-trace inequality; NPT Werner states two-copy undistillable in arbitrary dimension. Inequality statement not in fetched text. No k >= 3.
- arXiv:2607.21367, Fu, Gao, Park, "A solution to 2-copy distillability of Werner states" (submitted 23 Jul 2026, v3 5 Oct 2026). Abstract [verified]: "we prove that Werner states in arbitrary dimension are $2$-copy distillable if and only if they are $1$-copy distillable." No k >= 3 claim on abstract page. NOTE: a search excerpt attributed to this paper the statement "2-copy undistillable iff -1/2 <= alpha <= 1" and "-1/2 <= alpha < -1/d needs at least three copies"; the abstract page did not contain these. Treat as unverified.
- arXiv:2608.08836, Tabia, Chen, Hsieh, "Two-copy distillability of one-copy-undistillable negative-partial-transpose states in every dimension" (submitted 9 Aug 2026, v2 5 Oct 2026). Abstract [verified paraphrase]: refutes conjecture that the DiVincenzo-family region remains undistillable at all copy numbers; counterexample is two-copy distillable. No k >= 3 claim. Bears on NPT question indirectly.

## 2. Reduction-type maps Tr(X)I - alpha X (and transpose)

- Breuer, "Optimal entanglement criterion for mixed quantum states", PRL 97, 080501 (2006), arXiv:quant-ph/0605036 [verified metadata]. Abstract excerpts [verified]: "We develop a strong and computationally simple entanglement criterion." / "The criterion is based on an elementary positive map Phi which operates on state spaces with even dimension N >= 4." / "It is shown that Phi detects many entangled states with positive partial transposition (PPT)". The map definition is NOT in the fetched abstract; no antisymmetric unitary or Tr(X)I - alpha X form was confirmed there. Breuer's map is not established as the family in the query.
- No source found giving a proof that Tr(X)I - alpha X or Tr(X)I - alpha X^T is 2-positive on tensor powers for any range of alpha. Hall, Chruscinski–Kossakowski, and "reduction map tensor products" were not located in fetched text. Conclusion: item 2 is unresolved from literature search; no citation to report.

## 3. Sweep for new preprints since 20 Nov 2026

- arXiv search (quant-ph; "Werner", "distillab", "bound entanglement", "partial trace inequality", "endpoint"): newest Werner-distillability items found are dated 23 Jul to 9 Aug 2026 (listed above). No preprint dated after 20 Nov 2026 surfaced. Caveat: the search index is not a complete listing; the arXiv quant-ph new-submissions listing was not browsed directly.
- Zenodo ("Werner endpoint", "undistillability"): no Zenodo record found. No Tomar Zenodo record found either. The k = 3 claim in the task context could not be checked against any source found.
- No new claim about k >= 4 copies or NPT bound entanglement surfaced beyond the 2026 papers above; 2607.24479 explicitly describes the general k problem as open (search excerpt).

## Open items / next steps
- Fetch arxiv.org/pdf/2607.24479 and read the three exact reformulations and the tensor-factorized extension theorem verbatim.
- Fetch the arXiv PDF of 2608.02647 for the exact Lemma 7.4 proof hypotheses and the Theorem 7.2 projection conditions (only statements read here).
- Locate Tomar's Zenodo record by author name or title; not found.
