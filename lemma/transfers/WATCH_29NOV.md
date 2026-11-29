# Competitor watch, 29 Nov 2026

Quotes are verbatim from fetched text. No calculations were done. Sources: Zenodo API (`/api/records/<id>/versions`, `/api/records?q=conceptrecid:<id>&all_versions=true`, keyword searches), arXiv API and abstract page.

## 1. Version check on the five Zenodo records

| Record | Concept | Author | Pub. date | Versions found | Newer version? |
|---|---|---|---|---|---|
| 24646536 | 24646535 | Eriksson | 2026-11-27 | v1 only | No |
| 24642264 | 24642263 | Eriksson | 2026-11-27 | v1 only | No |
| 24642256 | 24642255 | Eriksson | 2026-11-27 | v1 only | No |
| 24610109 | 24610108 | Pullagurla | 2026-11-28 | v1 only | No |
| 24660095 | 24660094 | Eriksson | 2026-10-25 (created 2026-11-29) | v1 only | No |

No newer versions of any of the five records exist. The concept queries returned only the v1 record for each concept.

Extra record in the same family: 24642003 (Eriksson, pub. 2026-11-27, created 2026-11-29). Its title is "Exact Directed-Torus DAG Obstructions, Universal All-n Partial-Transpose Indecomposability, and Fourier Collapse Thresholds for Tensor Powers of Generalized Choi Maps". Its text says "Whether non-trivial tensor-stable positive (TSP) maps exist is a central open problem in quantum information theory closely connected to the existence of NPT bound entanglement." It makes no claim about NPT bound entanglement at a specific d.

### Lemma 5 and d = 3 to 7 check

- **24646536** (Eriksson): "(2) nine exact integer continuum dual Farkas certificates refuting all U(d)-covariant product maps for d in {3,4,5,6,7} (establishing the sharp universal barrier d_min=8)". Also: "(5) an exact d=4 rank-2 separable-mixture certificate satisfying all four Choi-splitting conditions (2a)-(2d) at (-beta)*4=101/100>1 with non-factorizability determinant p0*p3-p1*p2=-5358237!=0, pinpointing Faisal's Lemma 5 single-tensor adjoint factorization as the exact mechanism separating d=4 from d_min=8." **This is the one item to read closely.** It is a d = 4 certificate that satisfies the Choi-splitting conditions. The record does not state in its abstract that this establishes NPT bound entanglement at d = 4, but the wording comes close.
- **24642264** (Eriksson): "no (L, M, Q) satisfying (2a)-(2d) can certify an NPT Werner state for any d <= 7 (proving d_min = 8 sharply)".
- **24642256** (Eriksson): "establish d_min = 8 as the exact sharp dimensional threshold (continuous critical threshold d_crit ~ 7.2384)". It refers to "Faisal's covariant local-map certificate mechanism is strictly impossible across the entire continuum of parameters for every dimension d in {3, 4, 5, 6, 7}".
- **24610109** (Pullagurla): "Theorem 7 (nothing below dimension 8). For $D\in\{3,4,5,6,7\}$ there are no unitarily covariant completely positive maps $L,M$ and no Hermitian $Q$ that satisfy the four conditions for a Werner state with $\alpha\le-1/D$." It also says: "Theorem 7 concerns this construction only: it does not say whether NPT bound entangled states exist in dimensions $3$ to $7$, and it does not cover other maps or certificates on several copies."
- **24660095** (Eriksson): "The support restriction remains substantive and no unrestricted finite-copy positivity or NPT bound-entanglement result follows."

No record claims an extension of Lemma 5 to sums or convex combinations of product maps. Lemma 5 is named only in 24646536, as the mechanism for the d = 4 separation.

## 2. Zenodo searches (created since 27 Nov 2026)

Searches: "NPT bound entanglement", "bound entangled" AND Werner, Faisal AND "Lemma 5", "qutrit Werner", "d=4" AND NPT.

- **24643490**, "NPT Bound Entanglement", Anand, Prince. Published 2026-11-29, created 2026-11-29. Access is restricted and the record has no description, so its claim cannot be read from the fetched text. It is the only new-looking title matching the query. **Unable to assess.**
- **24646536**, "Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrier d_min=8, Universal All-d>=8 Witness, Theta(sqrt(d)) Depth Scaling, and the d=4 Separable-Mixture Gap", Eriksson. Published 2026-11-27. Main claim: "establishing the sharp universal barrier d_min=8". See the d = 4 item above.
- **24642264**, "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness", Eriksson. Published 2026-11-27. Main claim: "no (L, M, Q) satisfying (2a)-(2d) can certify an NPT Werner state for any d <= 7".
- **24642256**, "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Theta(1/sqrt(d)) Families of NPT Bound Entangled Werner States", Eriksson. Published 2026-11-27. Main claim: "establish d_min = 8 as the exact sharp dimensional threshold".
- **24642003**, Eriksson. Published 2026-11-27. See above; no specific-d NPT claim.
- **24610109**, Pullagurla. Published 2026-11-28 (created 2026-11-27). Main claim: "no covariant certificate in dimensions $3$ to $7$". Not a claim of bound entanglement below d = 8.

Older records that matched the keywords, created before 27 Nov, for reference:
- 24548702 (Sugui, 2026-11-26, Lean 4, three copies of the Werner state).
- 23992370 and 23992387 (Tomar, Nov 2026), 23895072 (Duic, 2 Nov 2026), 23134454 (Anonymous, 4 Oct 2026, "Three-copy undistillability of the boundary qutrit Werner state").

The "Faisal AND Lemma 5" query returned no hits.

## 3. arXiv (sorted by submittedDate, descending; query on "bound entangle" or "Werner" in title or abstract)

Entries submitted on or after 25 Nov 2026:

- **2611.34921v1**, Islam Faisal, submitted 2026-11-25, "Bound Entanglement with Negative Partial Transpose Exists". Abstract: "We show that the Werner state $\rho = (23 I - 3\,\mathrm{SWAP})/1448$ on $\mathbb{C}^8 \otimes \mathbb{C}^8$ has a negative partial transpose and is bound entangled". The abstract page shows no later version.
- **2611.34872v1**, Kitzinger, Eisert, Kunjwal, submitted 2026-11-25, "Bound magic in multi-qubit systems". Not NPT bound entanglement in d < 8.

The next entry is 2611.33284v1 (submitted 2026-11-24), which is outside the window.

## 4. Answer

**Any new claim of NPT bound entanglement in d < 8, or of a Lemma 5 extension? Partly yes, needs reading.**

- **Lemma 5 extension to sums or convex combinations of product maps:** no. None of the fetched texts claims this.
- **NPT bound entanglement in d < 8:** not claimed outright. The one ambiguous item is 24646536 (Eriksson), which reports "an exact d=4 rank-2 separable-mixture certificate satisfying all four Choi-splitting conditions (2a)-(2d) at (-beta)*4=101/100>1". Its title also says "Sharp Barrier d_min=8". The record needs a close read before anyone concludes whether it claims d = 4 bound entanglement.
- **Unreadable:** 24643490 (Anand, "NPT Bound Entanglement", 29 Nov). It is restricted and has no description.
- **Not new:** no new versions of any of the five watched records.
