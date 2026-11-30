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
