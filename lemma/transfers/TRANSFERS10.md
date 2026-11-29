# TRANSFERS10: literature and tool extraction for a degree-6 SOS/moment relaxation of q_4(1/2, C) on (C^3)^{⊗4}, rank-2 C

Scope: literature and tool extraction only. No proofs or calculations. Sources were read with WebFetch and WebSearch in this round. No PDF was downloaded or run through pdftotext, because WebFetch returned the arXiv PDFs as binary. Text came from the arXiv abstract pages, ar5iv HTML, and Zenodo record pages. Quotes marked "(fetch summary)" were produced by a summarising fetch model from the page text, so they are not character-checked against the PDF. Treat them as pointers to check, not final citations. Nothing was downloaded from Zenodo and nothing was executed. Scratch folder: /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit10/ (created, empty).

## Corrections to the request

- **Vianna–Doherty is 2006, not 2014.** It is Vianna and Doherty, "Study of the Distillability of Werner States Using Entanglement Witnesses and Robust Semidefinite Programs", arXiv:quant-ph/0608095, Phys. Rev. A 74, 052306 (2006). The OSTI title is "Distillability of Werner states using entanglement witnesses and robust semidefinite programs".
- **arXiv:2310.01613 ("The mixed Schur transform: efficient quantum circuit and applications") is by Quynh T. Nguyen alone**, not Grinko–Ozols. The Grinko–Burchardt–Ozols paper is arXiv:2310.02252, "Gelfand-Tsetlin basis for partially transposed permutations, with applications to quantum information".
- **arXiv:1305.6183 is by Studziński, Horodecki, Mozrzymas** ("Commutant structure of U^{⊗(n−1)}⊗U* transformations"), the author order in the request differs; the arXiv author list is the one above.
- **de Klerk–Pasechnik–Schrijver has no arXiv preprint.** It is "Reduction of symmetric semidefinite programs using the regular *-representation", Math. Programming 109 (2007) 613–624, DOI 10.1007/s10107-006-0039-7, Optimization Online 2005-03-1083.
- **Zenodo 23992387 is the paper, not the code.** Its title is "Undistillability of Werner states from three, four and five copies". Zenodo 23992370 is "Equality cases and every-copy results for the Werner endpoint inequality", and it holds the code packages.

## 1. Partially transposed permutations / walled Brauer: irreps, dimensions, matrix units

**1a. Studziński, Horodecki, Mozrzymas, arXiv:1305.6183.** Title "Commutant structure of U^{⊗(n−1)}⊗U* transformations". Abstract (fetch summary): "In this paper we have found irreducible representations (irreps) of the algebra of partially transposed permutation operators on last subsystem. We give here direct method of irreps construction for an arbitrary number of subsystems n and local dimension d. Our method is inspired by representation theory of symmetric group S(n), theory of Brauer Algebras and Walled Brauer Algebras."

What the ar5iv full text gives (fetch summary of the HTML, so check the formulas against the source):
- Operators v_{ij}^{ab}(α) are built as v_{ij}^{ab}(α) = Σ_r |ψ_i^a(α,r)⟩⟨ψ_j^b(α,r)| (Def. 5). The vectors are |ψ_i^k(α,r)⟩ = √d V(π_k)|φ_i(α,r)⟩|Φ⁺⟩ (Def. 4). Gram matrix Q_{ij}^{ab}(α) (Def. 11) has blocks d^{δ_{ab}} φ_{ij}^α(χ_{ab}). Biorthogonal operators are ω_{ij}^{ab}(α) = Σ_{kc} D_{jc}^{bk}(α) v_{ic}^{ak}(α), with D = Q^{−1} (Def. 14).
- Composition rule (Lemma 15, fetch summary): ω_{ij}^{ab}(α) ω_{kl}^{cd}(β) = δ_{αβ} δ^{bc} δ_{jk} ω_{il}^{ad}(α).
- Theorem 9 (fetch summary): v_{ij}^{ab}(α) = (d_α/(n−2)!) Σ_{σ∈S(n−2)} φ_{ij}^α(σ) V′(f_{ba}(σ)), with f_{ba}(σ) = π_a ∘ σ ∘ (n n−1) ∘ π_b^{−1}.
- Irrep labels (fetch summary): subspace H_M is labelled by α ⊢ n−2 (irreps of S(n−2)); H_N by α_N ⊢ n−1. The U(d) labels are length-d integer sequences with −1 entries in the N-sector (eq. 57).
- Dimension formula (Theorem 21, fetch summary): d_α = ∏_{1≤i<j≤d} (α_i − α_j + j − i)/(j − i).
- Worked multiplicities (fetch summary): n=4, d=4 (Ex. 22): mult(α₁′)=70, mult(α₂′)=64, mult(α₃′)=10, mult(α₄′)=10, mult(α₅′)=6, with 70·1 + 64·2 + 10·1 + 10·3 + 6·3 = 256 = 4⁴. n=4, d=2 (Ex. 23): mult(α₁′)=5, mult(α₄′)=3, mult(α₅′)=1, with 5·1 + 3·3 + 1·2 = 16 = 2⁴.
- Gaps (fetch summary): no general construction for d ≤ n−2 (only Ex. 19 at n=4, d=2; rank of Gram matrices there is "an open problem"). The paper gives explicit generator matrices for n = 3, 4, 5 with d > n−2. Two or more conjugations are open.

**Not done here:** the walled Brauer B_{r,s}(3) irreducible dimensions for small r, s were not computed. The request forbids calculations. The Theorem 21 formula above applies to U(d) labels, not directly to walled Brauer blocks, so check the labelling before use.

**1b. Grinko, Burchardt, Ozols, arXiv:2310.02252.** Title "Gelfand-Tsetlin basis for partially transposed permutations, with applications to quantum information". Abstract (fetch summary): the main result is an explicit formula for the walled Brauer algebra generators in the Gelfand–Tsetlin basis, extending the basis for the symmetric group. Applications: symmetry reduction of SDPs over unitary-equivariant channels, port-based teleportation circuits, and a mixed quantum Schur transform with an MPS representation of its basis vectors. No code or GitHub link is listed on the page. Directly relevant to the symmetry-reduction step.

**1c. Nguyen, arXiv:2310.01613.** Title "The mixed Schur transform: efficient quantum circuit and applications" (Quynh T. Nguyen, single author). It generalises the Bacon–Chuang–Harrow circuit to mixed tensor powers U^{⊗n}⊗Ū^{⊗m}, using a duality with the walled Brauer algebra. Complexity Õ((n+m)d⁴) (fetch summary). No code link and no dimension table on the page.

**1d. Other pointers.** arXiv:2501.13067 (treats representation theory of the partially transposed permutation algebra, from search snippet only, not fetched); arXiv:2207.05713 (Ozols–Grinko survey, background on mixed Schur–Weyl duality, from search snippet only). Not checked against the full text.

## 2. Tomar's code release (Zenodo)

Metadata from https://zenodo.org/api/records/23992370:
- Title: "Equality cases and every-copy results for the Werner endpoint inequality". Creator: Tejasvi Singh Tomar. DOI 10.5281/zenodo.23992370 (concept DOI 10.5281/zenodo.23718036). Published 2026-11-05. CC BY 4.0.
- Files: release_lean_commonplane.tar.gz (20,601,151 B), release_endpoint.tar.gz (22,934 B), release_commonplane.tar.gz (267,680,056 B), werner_endpoint.pdf (479,072 B).
- Packages (fetch summary of the record page): release_endpoint "covers the computer-verified steps of the proofs", including "a symbolic check of five rational identities". release_commonplane "contains the four-copy certificates and two implementations of their exact checks; the second was written independently, from the definitions". release_lean_commonplane is the Lean 4 / Mathlib proof of the d = 3 four-copy case, with "Some data checks in that proof are evaluated by compiled code (native_decide)."
- Not stated on the page: no SDP solver, no precision setting, no variables/block structure, no certificate file format, no run commands. Those are in the READMEs, which I did not read (the record page doesn't show them and I was asked not to download archives).

Metadata from https://zenodo.org/api/records/23992387:
- Title: "Undistillability of Werner states from three, four and five copies". DOI 10.5281/zenodo.23992387. Published 2026-11-05. CC BY 4.0.
- Files: release_lean.tar.gz (97,406,222 B), release_allk.tar.gz (1,201,768 B), release_k5alld.tar.gz (81,878,202 B), release_ep3.tar.gz (11,746,154 B), release_k4alld.tar.gz (24,015,183 B), release_k5.tar.gz (44,936,440 B), release_k4.tar.gz (117,200,379 B), release_lean_k4.tar.gz (207,363,645 B), release_ep3_checks.tar.gz (2,487,006,515 B, about 2.5 GB, do not fetch), werner_copies.pdf (263,779 B), werner_copies_supplement.pdf (115,042 B).
- Method (fetch summary): "Python programs that check each certificate in exact or ball arithmetic, mostly with python-flint"; relaxations are "fourth-moment semidefinite relaxations whose data are polynomial in 1/d"; "since its error at finite d is bounded exactly". Rank-2 statement (fetch summary): "for each vector of Schmidt rank at most two, written as a matrix, an alternating sum of the squared norms of its partial traces is nonnegative". Main result (fetch summary): three-copy distillable "if and only if α < −1/2".
- Not stated on the page: the SDP solver, solver tolerances, the symmetry reduction, the variable/block layout, the certificate file format. These would be in release_k4 / release_k5 READMEs, not read.

Assessment for the relaxation: the exact-certificate approach (rational/ball-arithmetic checks of solver output) is the method to copy. The block layout is not documented on the record, so it has to be taken from the archive's code, which I did not inspect.

## 3. Symmetry reduction of SOS / SDP and Schmidt-rank witnesses

**3a. Gatermann and Parrilo, arXiv:math/0211450**, "Symmetry groups, semidefinite programs, and sums of squares" (Karin Gatermann, Pablo A. Parrilo; J. Pure Appl. Algebra, DOI 10.1016/j.jpaa.2003.12.011). Main theorem (fetch summary): an invariant SOS is a sum of inner products of matrix pairs with invariant-polynomial entries; one matrix in each pair is from the real irreps of the group. Reduction "allows a significant reduction in both matrix size and number of decision variables". This is the origin of block-diagonalisation for SOS.

**3b. de Klerk, Pasechnik, Schrijver, Math. Programming 109 (2007) 613–624**, "Reduction of symmetric semidefinite programs using the regular *-representation". Method: a low-order matrix *-representation of the commutant (centraliser ring) of the algebra generated by the permutation matrices. Application: crossing-number bounds, with cr(K_8,n) ≥ 2.9299n² − 6n and cr(K_9,n) ≥ 3.8676n² − 8n (search snippet). The preprint is on Optimization Online, not arXiv.

**3c. Vianna and Doherty, arXiv:quant-ph/0608095, PRA 74, 052306 (2006).** Method (ar5iv full text, fetch summary):
- Witness ansatz for N copies: W_N = P_2 ⊗ (ρ_w^{T_A})^{⊗N}, with ρ_w the Werner state.
- Basis: for one copy, orthogonal projectors B1–B4 (Eq. 12); for two copies, B1–B6 (Eq. 22); for general N, symmetrised B^N_j (Eq. 28), with W_N = Σ λ_{j+1} B^N_{j+1}, λ_{j+1} = (1+dβ)^{N−j}/(d²+dβ)^N (Eq. 29), proved by induction.
- Symmetry reduction: stated only as "we used the symmetry of the Werner states to reduce the parameters in the optimization problem". No specific reduction is given.
- Robust SDP (Eq. 10, fetch summary): minimise Tr(Wρ) subject to W† = W, Tr(W) = 1, ⟨ψ_A|W|ψ_A⟩ ≥ 0 for all |ψ_A⟩. The positivity constraint is relaxed to a finite sample of pure states: 216 generated, 24 already gave the exact result.
- Solver and precision: "we use an interior point algorithm to solve the SDP [15]", and [15] is SeDuMi/YALMIP in MATLAB. Tolerances not stated. Hardware: "a laptop with 1 GBytes of memory".

What they proved for k copies (fetch summary):
- N = 1, d = 3: 1-undistillability claimed for −1/2 ≤ β ≤ −1/3. Numerical SDP evidence; the step to the full interval is argued analytically by monotonicity from W_1(−1/3) being positive. They call this "not a novelty".
- N = 2, d = 3: 2-undistillability claimed for −1/2 ≤ β ≤ −1/3, described as "exact" but still computed by sampled SDPs. The earlier analytic bound covered −0.417 ≤ β ≤ −1/3, and −1/2 ≤ β ≤ −0.417 rested on numerics.
- N ≥ 3: no result. They say N = 3 "maybe" could be done on a larger computer, and that N = 4 needs more than 5 GB just to load the basis.

Tomar's record (section 2) later covers three, four and five copies with exact certificates, which is the rigorous continuation of this line.

## 4. Extraction gaps

- Verbatim quotes for 1305.6183 and quant-ph/0608095 are fetch summaries. Re-check them against the pdftotext output before citing. The PDFs were not extracted in this round.
- No walled Brauer dimensions for d = 3 were computed.
- No Zenodo README was read. The solver, precision and block layout of Tomar's code remain unknown until the README inside release_commonplane or release_k4 is read.
- No GitHub repository was found for the Grinko–Burchardt–Ozols or Nguyen papers.

## 5. Five most useful items for building the relaxation

1. Tomar's record 23992387 (rank-2 statement, "fourth-moment semidefinite relaxations whose data are polynomial in 1/d", exact/ball-arithmetic certificate checks mostly with python-flint). This is the closest prior art for the same q_4 problem, and its certificate-check approach should be copied. Solver and block layout still need its READMEs.
2. Grinko–Burchardt–Ozols arXiv:2310.02252 (explicit Gelfand–Tsetlin form of walled Brauer generators, with applied symmetry reduction for unitary-equivariant SDPs). This is the basis change the reduction needs.
3. Studziński–Horodecki–Mozrzymas arXiv:1305.6183 (dimension formula d_α = ∏ (α_i − α_j + j − i)/(j − i) for the U(d) side, and the v/ω operator basis with the composition rule ω ω = δ ω). It gives the block matrix units, but its labelling must be checked against walled Brauer blocks, and the d ≤ n−2 case is open there.
4. Gatermann–Parrilo math/0211450 plus de Klerk–Pasechnik–Schrijver (Math. Prog. 2007) for the general method of block-diagonalising an SOS/SDP under a group, and the commutant (centraliser ring) reduction for permutation-symmetric SDPs.
5. Vianna–Doherty quant-ph/0608095 (Werner k-copy witness via P_2 ⊗ (ρ^{T_A})^{⊗N}, robust SDP with sampled pure-state constraints, interior-point SeDuMi/YALMIP). It is the same kind of problem, shows the sampled-positivity pitfall that the exact certificates in item 1 fix, and was 2006 numerical, not rigorous.
