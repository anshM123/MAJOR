# TRANSFERS41: Separability criteria for diagonally dominant / near-identity kernels

Scope: literature search for separability criteria applicable to the compressed kernel
W_s^{⊗m} = (I - s|Ω><Ω|)^{⊗m} restricted to span{|a>⊗|b> : a∈A, b∈B}. No derivations attempted.
Verification: arXiv abstract pages fetched (WebFetch), plus PDF attempt where noted.

## Verified hits

1. **Gurvits, Barnum, "Largest separable balls around the maximally mixed bipartite quantum state", quant-ph/0204159.**
   Verified: title and authors from abstract page. Abstract says the paper gives "the exact size of the largest balls, in spectral l_p norms for 1 ≤ p ≤ ∞, of separable matrices around the identity matrix."
   NOT VERIFIED: the explicit l2 radius. The PDF fetch returned compressed binary; the theorem text was not extracted. Do not cite a numeric radius from this file without checking the PDF.
   Relevance: a ball-around-I/D criterion, but it is a norm-ball around the identity, not a rectangle/corner-ratio criterion. Does not obviously extend to compressions.

2. **Gurvits, Barnum, "Better bound on the exponent of the radius of the multipartite separable ball", quant-ph/0409095.**
   Verified: title and authors. Abstract states "We also obtain an improved exponent for m-partite systems of fixed local dimension d_0." Explicit exponent NOT verified.

3. **Johnston, "Separability from spectrum for qubit-qudit states", arXiv:1309.2006** (Phys. Rev. A 88, 062330, 2013).
   Verified: the statement "a state is separable from spectrum if and only if U*ρU has positive partial transpose" (for qubit-qudit states, m=2, n≥4 arbitrary).
   Relevance: concerns unitary orbits and PPT, not diagonal-dominance ratios. Only indirectly useful.

4. **Braunstein, Ghosh, Severini, "The Laplacian of a graph as a density matrix", quant-ph/0406165.**
   Verified abstract claim: "separability of density matrices of graphs does not always depend on the labelling of the vertices." No explicit separability criterion verified from the abstract.

5. **Wu, "Conditions for separability in generalized Laplacian matrices and nonnegative matrices as density matrices", quant-ph/0508163.**
   Verified: abstract says it offers "a sufficient condition for separability of generalized Laplacian matrices and diagonally dominant nonnegative matrices."
   NOT VERIFIED: the exact inequality. This is the closest hit to the target criterion (diagonal dominance, sufficient condition). Read the PDF before relying on it.

6. **Tura, Aloy, Quesada, Lewenstein, Sanpera, "Separability of diagonal symmetric states: a quadratic conic optimization problem", arXiv:1706.09423.**
   Verified: title, authors, and "new sufficient separability conditions beyond the PPT criterion for bipartite DS states."
   NOT VERIFIED: the "Best Diagonal Dominant (BDD)" approximation claim that appeared in search snippets. Do not cite it as verified.

7. **Kus, Zyczkowski, "Geometry of entangled states", quant-ph/0006068.**
   Verified: defines absolutely separable states as those for which "all globally equivalent states are separable."
   This is the paper that defines the concept. It is NOT the Kraus/Lewenstein-type identity-plus-off-diagonal criterion requested.

## Not found / blocked

- **Hildebrand, diagonally dominant / dual states:** no arXiv paper matched. The nearest hit is Hildebrand, math/0701571, "Semidefinite descriptions of separable matrix cones," which is not about diagonal dominance. Treat as NOT FOUND.
- **Kraus / Lewenstein criterion for identity plus small off-diagonal part:** the four-author paper was not located. Search returned only unrelated work (e.g., arXiv:2410.22415 on absolute separability bounds). NOT FOUND.
- **Item 3 (twirled Werner/isotropic compressions onto codes, positive-coefficient expansions):** not searched in this pass. OPEN.
- Full PDF text for quant-ph/0204159 (explicit l2 radius): BLOCKED, PDF not extractable through the fetch tool. URL: https://arxiv.org/pdf/quant-ph/0204159

## Assessment against the target criterion

None of the verified sources states a criterion of the form
(number of off-diagonal partners) × (max off-diagonal/diagonal ratio) ≤ 1.
Wu (quant-ph/0508163) is the only verified hit with a diagonal-dominance sufficiency statement, so it is the one to read in full.
Compressions to general orthogonal block subspaces (A, B) are not covered by any verified source. Separability is not generally preserved under compression, so any transfer needs a direct proof or a reference that handles compression explicitly.

## Next steps

1. Read the full text of quant-ph/0508163 and extract the exact diagonal-dominance inequality.
2. Read the Gurvits–Barnum PDFs (quant-ph/0204159, quant-ph/0409095) for the explicit radius and exponent.
3. Search for the Kraus/Lewenstein identity-plus-perturbation criterion under a different title or author set.
4. Run the Item 3 search.

## Full-text extraction

Source: arXiv v1 PDFs (quant-ph/0508163, quant-ph/0204159, quant-ph/0409095, arXiv:1706.09423), fetched to scratchpad/lit41/ and read via pdftotext -layout. Statements below are from full text; a few exponent/formula glyphs were garbled in extraction and were checked by hand where noted.

1. **Wu, quant-ph/0508163.** Theorem 8: for A in V1 (nonnegative symmetric, A_ii >= sum_{j!=i} A_ij, trace 1) on C^2 x C^q, if A^{pT} has the same row sums as A, then A is separable. Corollary 5 is the banded (|i-i'|<=1) version; Theorem 9 needs line-sum-symmetric blocks A_ij. Diagonal dominance alone does not give separability; the partial-transpose row-sum condition is required. Application to the target: NO. The target has no partial-transpose hypothesis, does not assume nonnegative entries, and is stated in the product-basis block form (Eq. 1, partial transpose), so it does not extend to a non-product basis.

2. **Gurvits-Barnum, quant-ph/0204159.** Theorem 1: I + Delta is separable for all Hermitian Delta with ||Delta||_2 <= 1 (Frobenius). Corollary 1 gives l_p balls, ||Delta||_p <= B(N,p) for 2 <= p <= infinity (formula garbled in extraction; not relied on). Application to the target: NO, since this is a norm ball, not an entrywise rectangle-ratio criterion. The Frobenius norm is unitarily invariant, so Theorem 1 holds in any orthonormal basis of the full space, but it does not bound the compression.

3. **Gurvits-Barnum, quant-ph/0409095.** Frobenius-norm separable ball of radius kappa * 2^(-gamma m) around I for m qubits, with gamma = (1/2)(log_2 3 - 1) ~ 0.29248 (extracted as "0.5(ln 32 - 1)"; checked numerically: (1/2)(log_2 3 - 1) = 0.29248). The previous exponent was 1/2. Normalized m-qubit radius 2 * 6^(-m/2), vs the earlier 2 * 2^(-m/2). Non-qubit d0 gives an improved exponent that tends to 1/2 as d0 -> infinity. Application to the target: NO (same reason as item 2). Exact kappa not captured in extraction.

4. **Tura et al., arXiv:1706.09423.** Theorem 4.1 (two-qudit PPT diagonal-symmetric state rho with associated matrix M(rho)): rho is separable if there is eps >= 0 with (1) eps <= rho_ij for all i,j; (2) eps*d <= (<u|M^+(rho)|u>)^(-1), |u> the normalized all-ones vector in range(M(rho)); (3) rho_ii + eps(d-2) >= sum_{j!=i} rho_ji for all i. Theorem 4.2 uses a convex-combination decomposition with extremal states I_x (Lemma 4.2). Application to the target: NOT DIRECTLY. Condition (3) at eps = 0 has the target's diagonal-dominance shape, but it applies to M(rho) of a diagonal-symmetric PPT state, not to rectangle entries <ab|K|cd>, and it needs PPT and symmetry. No non-product-basis extension.

Correction to the Assessment section above: restriction to a product subspace P_A (x) P_B preserves separability (local operations map product terms to product terms). The open issue is only non-product block subspaces.
