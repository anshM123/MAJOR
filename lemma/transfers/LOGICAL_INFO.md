# Literature: logical information in disjoint regions (lit43)

Scope: literature extraction only, no calculations. Quotes are copied from pdftotext output of the arXiv PDFs (line breaks and ligature artifacts removed where they split words). Downloaded PDFs and extracted text are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit43/` (one subfolder per arXiv ID, `paper.pdf` and `paper.txt`).

Status key: **[full]** = read from full text in the PDF; **[abs]** = abstract or search snippet only; **[title]** = title verified, content not read.

## Bottom line

No paper found states the user's inequality
`½ Σ_i ‖R_{T_i}(u_i)‖₁ ≤ max_ε ‖Σ_i ε_i u_i‖₂`
or its Gram-matrix form `Σ_i u_iᵀ G_{T_i} u_i ≤ 1`. The closest tools are: the union / cleaning lemmas (exact and approximate), the complementary-channel duality of Bény–Oreshkov, the weak-decoupling duality of Hayden–Winter, the information-disturbance tradeoff of Kretschmann–Schlingemann–Werner, the no-cloning complement rule of Gottesman, and the anticommuting-observable bound |α_j| ≤ 1 of Kurzyński et al.

---

## 1. Logical-information distribution / complementarity in quantum codes

### 1a. Bravyi–Terhal, arXiv:0810.1983 [full]
Title: "A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes"

Cleaning lemma, verbatim:
> "a “cleaning lemma” asserts that for any logical operator P ∈ C(S) and for any subset of qubits M , |M | < d, one can choose a stabilizer S ∈ S such that P S acts trivially on M."

Lemma 1 (Cleaning Lemma), verbatim:
> "Let S = ⟨S_1 , . . . , S_m ⟩ be a stabilizer code and M ⊆ Λ be an arbitrary subset of qubits. Denote J (M ) a set of indexes a such that the support of S_a overlaps with M . Then one of the following is true: (1) There exists a non-trivial logical operator P ∈ C(S)\S whose support is contained in M , (2) For any logical operator P ∈ C(S) one can choose a stabilizer S = ∏_{a∈J(M)} S_a^{x_a}, x_a ∈ {0, 1}, ..."

Subsystem version (Lemma 2), verbatim start: "Let G be a gauge group of a subsystem code and M be an arbitrary subset of qubits. Then one of the following is true: (1) The code G_M has no logical qubits, (2) The code G_M has distance at least d − |∂M |".

### 1b. Bravyi–Poulin–Terhal, arXiv:0909.5200 [full]
Title: "Tradeoffs for reliable quantum information storage in 2D systems"

Lemma 1 (Disentangling), verbatim start: "Let M ⊆ Λ be any correctable region. Suppose the external boundary ∂+ M is also a correctable region. Then there exists a unitary operator U_∂M acting only on the boundary ∂M such that U_∂M† Π U_∂M = |φ_M⟩⟨φ_M| ⊗ Π_M̄ for some pure state |φ_M⟩ and some projector Π_M̄."

Lemma 2 (Union Lemma in this paper), verbatim: "Let M_1 , M_2 ⊆ Λ be any correctable regions such that any projector Π_a overlaps with at most one of M_1 , M_2 . Suppose that ∂+ M_1 is also correctable. Then the region M_1 ∪ M_2 is correctable."

Note: this is an exact (non-approximate) statement. The approximate version is in 1c.

### 1c. Flammia–Haah–Kastoryano–Kim, arXiv:1610.06169 [full]
Title: "Limits on the storage of quantum information in a volume of space"

Lemma 11 (Union Lemma), verbatim: "Suppose two regions A and B are separated by distance at least ℓ, where A is (ε_A, ℓ)-correctable and B is ε_B-correctable. Then the union AB is (ε_A + ε_B)-correctable."

Theorem 7, verbatim: "(A correctable region avoids logical operators.). Suppose A is a (δ, ℓ)-correctable region of the lattice ABC = Λ; i.e., there exists R^{AB}_B such that sup_{ρ} B(ρ^{ABCR}, ...) ≤ δ, where AB is the ℓ-neighborhood of A. Then, for any logical unitary U^{ABC}, the pull-back V^{BC} = (R^{AB}_B ∘ U^{ABC}) ... satisfies (U^{ABC} − V^{BC}) Π ≤ 4√δ."

The quantitative bound here is in operator norm with a square-root in δ. The paper says it is a "generalization of the cleaning lemma" and that the "expansion lemma" and "union lemma" are the two tools (lines ~595-596): "The expansion lemma gives a prescription on how to grow a correctable region, and the union lemma shows that the union of two distant correctable regions is again correctable."

### 1d. Gottesman, quant-ph/9910067 [full]
Title: "On the Theory of Quantum Secret Sharing"

Theorem 1, verbatim start: "Let C be a subspace of a Hilbert space H which can be written as tensor product of the Hilbert spaces of various coordinates. Then C corrects erasure errors on a set K of coordinates iff ⟨φ|E|φ⟩ = c(E)."

Corollary 2, verbatim: "In a pure state quantum secret sharing scheme, the authorized sets are precisely the complements of the unauthorized sets."

Proof idea, verbatim: "By the no-cloning theorem, the complement of an authorized set is always an unauthorized set. By theorem 1, for a pure state scheme, we can correct erasure errors on any unauthorized set."

Relevance: this is the disjoint-set no-cloning rule: two disjoint authorized sets cannot both exist, verbatim: "we cannot distribute the shares of quantum secret sharing scheme into two disjoint authorized sets (each of which could produce a copy of the original state)."

### 1e. Imai et al., quant-ph/0311136 [abs]
Title: "A Quantum Information Theoretical Model for Quantum Secret Sharing Schemes" (Quantum Inf. Comput. 5(1):69–80, 2005, per search snippet).
From search snippet only: the paper reduces the requirements of a class of quantum secret sharing schemes to a single "recoverability" condition by no-cloning, and includes a short proof that quantum shares must be at least as large as the secret. I did not read the full text, so no verbatim quote.

### 1f. Bény–Oreshkov, arXiv:0907.5391 [full]
Title: "General conditions for approximate quantum error correction and near-optimal recovery channels"

Abstract, verbatim: "We derive necessary and sufficient conditions for the approximate correctability of a quantum code, generalizing the Knill-Laflamme conditions for exact error correction. Our measure of success of the recovery operation is the worst-case entanglement fidelity of the overall process."

Complementary-channel duality, verbatim: "F(RN, M) = 1 − δ, iff there exists a channel R′ such that F(N^c, R′M) = 1 − δ."

(Here N^c is the complementary channel.) This is the exact-to-approximate bridge: correctability on the system is equivalent to a decoupling statement for the environment. The paper also says the results hold "for subsystem codes and hybrid quantum-classical codes."

### 1g. Hayden–Winter, arXiv:1003.4994 [full]
Title: "Weak Decoupling Duality and Quantum Identification" (IEEE Trans. Inf. Theory 58(7):4914–4929, 2012, DOI 10.1109/TIT.2012.2191695, per search)

Theorem 1 (Weak decoupling duality), verbatim: "Let N : S(A) → S(B) be a quantum channel with complementary channel N^c : S(A) → S(E). Approximate geometry preservation on B implies approximate forgetfulness for E. That is, ∀|ψ⟩,|φ⟩ ∈ A: ‖φ − ψ‖₁ − ‖N(φ) − N(ψ)‖₁ ≤ δ implies ∀|ψ⟩,|φ⟩ ∈ A: ‖N^c(φ) − N^c(ψ)‖₁ ≤ 4√2 δ^{1/4}."

(The √2 is reconstructed from pdftotext output "4 2δ 1/4"; check the typeset form before citing the constant.)

### 1h. Kretschmann–Schlingemann–Werner, quant-ph/0605009 [full]
Title: "The Information-Disturbance Tradeoff and the Continuity of Stinespring's Representation"

Verbatim: "We prove in Sec. IV that almost all the information can be retrieved from the output of the quantum channel T by means of a decoding operation D iff T releases almost no information to the environment."

Theorem 3 (Information-Disturbance Tradeoff), eq. (32), verbatim: "(1/4) inf_D ‖T_B D − id_A‖²_cb ≤ ‖T_E − S‖_cb ≤ (1/2) inf_D ‖T_B D − id_A‖_cb", where the infimum is over decoding channels D: B(H_A) → B(H_B), and S is the completely depolarizing channel S(e) := tr(σe) 1_A. (Exponent and norm placement as in pdftotext; recheck before citing.)

### 1i. Kribs–Laflamme–Poulin–Lesosky operator QEC
- quant-ph/0412076, "A Unified and Generalized Approach to Quantum Error Correction" (PRL 94, 180501, 2005) [title]
- quant-ph/0504189, "Operator Quantum Error Correction" (Quant. Inf. Comput. 6, 383–399, 2006) [title, from search snippets]

Not read in full; no verbatim quote.

### 1j. Other titles checked
- "information disturbance tradeoff for logical operators", "complementary recovery", "no logical information in two disjoint regions": no matching title found in searches. The closest matches are 1f, 1g, 1h, 1d.

---

## 2. Monogamy bounds for sums of observables tensored with Paulis

### 2a. Kurzyński, Paterek, Ramanathan, Laskowski, Kaszlikowski, arXiv:1010.2012 [full] (PRL 2011)
Title: "Correlation complementarity yields Bell monogamy relations"

Abstract, verbatim: "We present a method to derive Bell monogamy relations by connecting the complementarity principle with quantum non-locality. The resulting monogamy relations are stronger than those obtained from the no-signaling principle alone."

Anticommuting bound, eq. (1), verbatim context: "Positivity of variance, which stems from the positivity of ρ, implies that |α_j| ≤ 1. As a result, if an expectation value of one observable is ±1 then expectation values of all other anticommuting observables are necessarily zero."

The variance used is "⟨F_j²⟩ − ⟨F_j⟩² = |α_j|²(1 − |α_j|²) due to assumed anticommutativity and because the square of each individual operator is identity." The abstract states "there exists a bound for the sum of squared expectation values of anticommuting operators in any physical state." I did not locate the explicit summed inequality in the text, so the exact summed form should be taken from the paper's derivation, not from me.

### 2b. Tsirelson-type and related monogamy
- Tóth and Gühne (2005) is cited in the Bell-monogamy literature as a source of correlation-complementarity bounds. I did not locate its arXiv ID or fetch it. Needs a check.
- Toner–Verstraete, quant-ph/0611001, "Monogamy of Bell correlations and Tsirelson's bound" [title, from search]. Not read in full.
- Search snippet for Kurzyński line of work: "if the sum of squared correlations is at most 1, the quantum correlations admit a local hidden variable model for measurements in the xy plane." [abs, search snippet, not verified in text]

Not found: an explicit statement of ‖Σ_i (u_i·σ)⊗O_i‖ ≤ max_ε ‖Σ_i ε_i u_i‖ in the cited papers.

---

## 3. Joint quantum marginal constraints between a logical qubit and physical regions

### 3a. Rains, quant-ph/9611001, "Quantum shadow enumerators" [title only]
Content not read. The shadow-inequality method is used in 3b.

### 3b. Huber–Eltschka–Siewert–Gühne, arXiv:1708.06298 [full text downloaded; quotes not yet pulled]
Title: "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity"
Verbatim from the text: "We will make use of the so-called shadow inequalities." Relevant to region-marginal constraints for AME-type (maximally entangled marginal) codes.

### 3c. Huber–Grassl, arXiv:1907.07733, "Quantum Codes of Maximal Distance and Highly Entangled Subspaces" (Quantum 4, 284, 2020) [full]
Bound, eq. (2), verbatim: "n ≤ D² + d − 2" for QMDS codes with local dimension D and distance d ≥ 3.
Abstract-level: the existence of such codes is linked to highly entangled subspaces "in which every vector has uniform r-body marginals."

---

## BLOCKED: needs user access
None confirmed paywalled. All main sources above were available as arXiv PDFs. Items not retrieved (not paywall-confirmed, just not reached):
- Tóth and Gühne (2005), monogamy/correlation-complementarity source. Title, ID and DOI not verified.
- Bény–Oreshkov published PRL (arXiv:0907.5391 is open, so no block).
- Kribs et al. PRL 94, 180501 (2005), DOI not checked; arXiv quant-ph/0412076 is open.
- Rains, "Quantum shadow enumerators", IEEE Trans. Inf. Theory 45 (1999), DOI not checked; arXiv quant-ph/9611001 is open but content not read.
