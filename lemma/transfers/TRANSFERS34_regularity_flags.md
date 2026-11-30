# TRANSFERS34: regularity, flags, and cat-structure transfers

Goal: structure-vs-randomness decomposition for balanced rank-2 subspaces of (C^3)^{⊗N}:
(i) subexponentially many far-apart product/pair "flag" branches, (ii) random branches with nearly maximally mixed marginals on regions up to εN.

Verification status: every entry below was checked by fetching its arXiv abstract page (or a publisher/journal page via search) unless marked UNVERIFIED. Theorem statements were NOT available from abstracts; only abstract-level claims are quoted. No hypothesis below should be used as a citation of a precise theorem until the full text is read.

---

## 1. arXiv:1310.0017 — Brandão, Harrow, "Product-state Approximations to Quantum Ground States"

- Venue: STOC 2013; Commun. Math. Phys. 342(1), 2016. arXiv v1 30 Sep 2013, v2 15 Dec 2014.
- Verified: arXiv abstract page fetched.
- Abstract claim (paraphrase verified): for 2-local Hamiltonians with high degree, small expansion, or ground states with sublinear entanglement across partitions into small blocks, there exists a product-state (or block-product) approximation to the ground-state energy with small extensive error.
- Key tool: a quantum de Finetti theorem with NO permutation-symmetry assumption (abstract-level; exact bound not read).
- Hypotheses (abstract-level): 2-local, and one of {high degree, small expansion, sublinear block entanglement}.
- Mapping: the transferable part is the symmetry-free de Finetti tool, which could give "most sites nearly uncorrelated with a product reference" for branches. The Hamiltonian hypotheses do not match: we have a projector onto a fixed subspace, not an energy minimisation.
- Likely failure: no Hamiltonian/energy functional; the counterexample (cat + high-distance stabiliser code) has large pairwise correlations yet no flag structure, so a de Finetti bound alone will not separate branches.

## 2. arXiv:0907.5391 — Bény, Oreshkov, "General conditions for approximate quantum error correction and near-optimal recovery channels"

- Venue: Phys. Rev. Lett. 104, 120501 (2010). arXiv v1 July 2009, v4 March 2010.
- Verified: arXiv abstract page fetched.
- Abstract claim (verified): necessary and sufficient conditions for approximate correctability, generalising Knill–Laflamme; near-optimal recovery within twice the minimal error; an easy-to-compute estimate of optimal recovery fidelity.
- CONFLICT: a search snippet claimed the abstract discusses complementary channels and that the worst-case entanglement fidelity equals the complementary-channel problem. The fetched abstract text did NOT confirm this. Treat the complementary-channel statement as UNVERIFIED until the full text is read.
- Also: arXiv:1103.0649 (Approximate simulation of quantum channels, Phys. Rev. A 84, 022333, 2011) — snippet-level only, UNVERIFIED beyond search.
- Mapping: approximate KL conditions give a criterion for when a set of small regions is "approximately correctable", i.e. erasure of region A leaves no logical information. This is the natural route to "random branch = all small regions nearly maximally mixed" versus "flag branch = some small region carries a sharp logical observable".
- Likely failure: KL-type criteria are about recoverability of a code, not about the mixedness of marginals of individual branches; the rank-2 balanced condition must be translated into an erasure statement, and the approximation parameter will scale with region size, so it may not reach εN.

## 3. arXiv:2210.08680 — Bergamaschi, "Improved Product-state Approximation Algorithms for Quantum Local Hamiltonians"

- Venue: arXiv (Oct 2022); a related ICALP 2023 entry exists (LIPIcs), not independently checked.
- Verified: arXiv abstract page fetched. Author is Thiago Bergamaschi (the search snippet did not name him; the fetched page does).
- Abstract claim (verified): weak Szemerédi regularity lemmas for k-local Hamiltonians, built on Frieze–Kannan; used for constant-time sampling and vertex sample complexity of Local Hamiltonian; product-state approximations for dense, low-threshold-rank, or sparse (minor-excluding) graphs.
- Hypotheses: formal error/density conditions not on the abstract page; not read.
- Mapping: the Frieze–Kannan-type regularity decomposition is the closest existing analogue of "energy-increment into structured + pseudorandom parts" for quantum local operators. Our decomposition would be applied to the operator Π (or to a local-term Hamiltonian whose ground space is the subspace).
- Likely failure: regularity lemmas give additive error ε·n and partitions of bounded complexity in the number of parts; the subexponential branch count and the "far apart" condition are not part of the regularity conclusion. Also the density condition (dense hypergraph) may fail for our qutrit local terms.

## 4. arXiv:1706.06173 — Fröwis, Sekatski, Dür, Gisin, Sangouard, "Macroscopic quantum states: measures, fragility and implementations"

- Venue: Rev. Mod. Phys. 90, 025004 (2018). arXiv v1 June 2017.
- Verified: arXiv abstract page fetched.
- Abstract claim (verified): critical analysis of measures of macroscopic quantumness; fragility appears in the title.
- The variance-based measure claim from search snippets is NOT in the fetched abstract; UNVERIFIED beyond the review's body.
- Related: Fröwis & Dür, arXiv:1205.3048 "Measures of macroscopicity for quantum spin systems" — search snippet only (quantum Fisher information measure); UNVERIFIED by abstract fetch.
- Mapping: macroscopicity measures give a quantitative "cat-likeness" that could separate the cat branches (large macroscopicity, large pairwise correlation) from code-like branches (large distance, no macroscopic superposition).
- Likely failure: measures are defined for single pure states with a fixed local observable; our branches are subspace-valued and the counterexample requires a measure insensitive to the stabiliser-code component.

## 5. Shimizu–Miyadera index p (PRL 2002; ... ) — UNVERIFIED

- Search snippets describe the index p via variance of extensive observables, p = 2 for macroscopic entanglement, and stability results (quant-ph/0202096, quant-ph/0203106 are related stability papers per search).
- NOT fetched: exact title, venue and abstract of the originating paper were not confirmed. Do not cite as verified.
- Mapping: p = 2 (extensive variance) is the cat-type criterion; the counterexample has large variance on one branch, so this index could detect the cat component separately from the code component.
- Likely failure: index p is pure-state, and our decomposition is on a 2-dim subspace (mixed structure).

## 6. arXiv:0810.2435 — Montanaro, Osborne, "Quantum boolean functions"

- Venue: Chicago J. Theoret. Comput. Sci. 2010, Article 1.
- Verified: arXiv abstract page fetched.
- Abstract claim (verified): quantum Boolean functions are unitaries f with f² = I; quantum property testing, quantum Goldreich–Levin, two quantum FKN-type theorems, quantum hypercontractivity.
- NOT found: any qudit generalisation or quantum Gowers norm in the abstract. Search returned no quantum Gowers norm paper.
- Mapping: weak. The FKN/Fourier-concentration structure could suggest a "few large coefficients = few flags" dichotomy.
- Likely failure: qubit setting (f² = I), no qutrit analogue; no Gowers-norm inverse theorem.

## 7. Items searched but NOT transferable or NOT verified

- Raghavendra–Tan (arXiv:1110.1064, "Approximating CSPs with Global Cardinality Constraints..."): classical SDP rounding; no quantum analogue found. Not relevant as a correlation-rounding theorem for our problem.
- Gharibian–Kempe, Tóth, Frieze–Kannan quantum analogues beyond 2210.08680: not checked in this pass.
- "Quantum Talagrand, KKL and Friedgut" (arXiv:2209.07279): snippet only.

---

## Top-5 ranking (most transferable first)

1. Brandão–Harrow 1310.0017 — symmetry-free quantum de Finetti (tool).
2. Bergamaschi 2210.08680 — quantum weak Szemerédi/Frieze–Kannan regularity.
3. Bény–Oreshkov 0907.5391 — approximate Knill–Laflamme criteria (erasure-based).
4. Shimizu–Miyadera index p — extensive-variance cat criterion (UNVERIFIED).
5. Fröwis et al. 1706.06173 — macroscopicity measures (review).

## BLOCKED

- Full text of arXiv:1310.0017 (exact de Finetti bound): only abstract accessed; full PDF not fetched.
- Full text of arXiv:2210.08680 (regularity-lemma hypotheses, Lemma 5.1 statement): only abstract accessed; search snippet mentioned Lemma 5.1 but not verified.
- Full text of arXiv:0907.5391 (complementary-channel statement): abstract does not confirm it.
- Shimizu–Miyadera originating paper: not fetched.
- Fröwis & Dür arXiv:1205.3048: not fetched.
- Quantum Gowers norm / qudit Montanaro–Osborne: not found.
