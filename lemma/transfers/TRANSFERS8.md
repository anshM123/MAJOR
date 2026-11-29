# TRANSFERS8: literature extraction for all-n alternating-subset-sum inequalities

Scope: literature extraction only. No proofs or calculations are added here. Quotes are from pdftotext output of the local files named below and were checked against that text. Items marked "asserted, not proved in text read" or "search snippet only" were not verified against full text.

Notation: q_k(t,C) = Σ_{J⊆[k]} (−t)^{|J|} ‖Tr_J C‖²_F. The same-quantity conventions are in TRANSFERS7.md.

Local files (all in /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/):
- [Aud] K. Audenaert, "Subadditivity of q-entropies for q > 1", J. Math. Phys. 48, 083507 (2007), arXiv:0705.1276. Local: 0705.1276.pdf, .txt (2 pp.).
- [Rai1] E. Rains, "Quantum shadow enumerators", arXiv:quant-ph/9611001 (IEEE Trans. IT 45, 2361 (1999)). Local: quant-ph_9611001.pdf, .txt (10 pp.).
- [Rai2] E. Rains, "Polynomial invariants of quantum codes", arXiv:quant-ph/9704042 (IEEE Trans. IT 46, 54 (2000)). Local: quant-ph_9704042.pdf, .txt (9 pp.).
- [HEBS] F. Huber, C. Eltschka, J. Siewert, O. Gühne, "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity", arXiv:1708.06298. Local: 1708.06298.pdf, .txt (22 pp.).
- [EHGS] C. Eltschka, F. Huber, O. Gühne, J. Siewert, "Exponentially many entanglement and correlation constraints for multipartite quantum states", arXiv:1807.09165. Local: 1807.09165.pdf, .txt (10 pp.).
- [WR] Wyderka–Gühne and Serrano-Ensástiga–Giraud–Martin: web search snippets only (see Section 4). Not downloaded.

---

## 1. Audenaert [Aud]

Statement (Theorem 1, eq. (1)): "For any bipartite state ρ on a Hilbert space H1 ⊗ H2, the inequality 1 + ||ρ||_q ≥ || Tr1 ρ||_q + || Tr2 ρ||_q (1) holds for q > 1."

Theorem 2, eq. (3): "For any bipartite state ρ on a Hilbert space H1 ⊗ H2, the inequality S_q(ρ) ≤ S_q(Tr1 ρ) + S_q(Tr2 ρ) (3) holds for q > 1."

Mechanism (text): Lemma 1 (finite nonnegative vectors, ||x||_q = ||y||_q = 1 implies Σ_{i,j}((x_i + y_j − 1)_+)^q ≤ 1), then Corollary 1 for PSD X, Y: "||(X ⊗ 1 + 1 ⊗ Y − 1)_+||_q ≤ 1 (5)". Proof of Theorem 1 uses the dual representation ||A||_{q'} = max{Tr[AB] : ||B||_q ≤ 1} with B = optimal X, Y, and the pointwise bound H_+ ≥ H to dominate by a single PSD Z with ||Z||_q = 1. Theorem 2 follows by writing (1) as a 1-norm inequality for u = (1, ||ρ||_q), v = (||ρ_1||_q, ||ρ_2||_q) and using Ky Fan majorisation.

Relevance and limits:
- The inequality is between Schatten norms (not alternating subset sums), for q > 1 only. The question's guess "‖X‖_1?" is not what the paper states; the right-hand side is "1 + ||ρ||_q".
- The paper treats bipartite only. The text says the Lemma's proof "is essentially discrete ... and does not work in the continuous case."
- No multipartite extension appears in this paper.
- Usefulness for all-n q_k: low. It is a norm (not squared Frobenius, not signed sum), so it does not match the (−t)^{|J|} weight structure.

---

## 2. Rains [Rai1], [Rai2]: shadow inequalities and positivity mechanisms

### 2a. Rains, quant-ph/9611001 (Quantum shadow enumerators)

Shadow enumerator (Section 3, Theorem 4 and Theorem 8, for projector M = N = P): S(x,y) = A((x+3y)/2, (y−x)/2) for the additive/general cases. The general-M version (Theorem 8): "S(x, y) = A((x + 3y)/2, (y − x)/2)."

Key positivity result, Theorem 3: "Let M1 and M2 be any positive semi-definite Hermitian operators on V. Then B_d(M1, M2) ≥ 0 for 0 ≤ d ≤ n."
Proof text: "B_d(M1, M2) is a sum of terms of the form Tr(M1 E M2 E^{−1}). Each of these terms is the trace of the product of two positive semi-definite Hermitian operators, and is thus nonnegative."

Corollary 7: "Let M and N be positive semi-definite Hermitian operators on the state space V. Define S_d(M, N) = B_d(M, Ñ). Then for 0 ≤ d ≤ n, S_d(M, N) ≥ 0." Here Ñ = Σ_E (−1)^{wt(E)} c_E E, and Theorem 6 gives "M̃ = σ_y^{⊗n} M σ_y^{⊗n}". So the sign weight (−1)^{wt(E)} is realised as a conjugation by σ_y^{⊗n}.

Mechanism: positivity of each Pauli-basis term Tr(M E N E^{−1}) for PSD M, N, after the Pauli-weight twist. Qubit (Pauli) specific. Not a per-site real weight t.

### 2b. Rains, quant-ph/9704042 (Polynomial invariants)

Conjecture (stated as the conjecture from Rains' earlier paper, [3] in that paper): "Let V = V1 ⊗ V2 ⊗ ··· ⊗ Vn, ... Let T be any subset of {1, 2, ..., n}, and let M and N be positive semi-definite Hermitian operators on V. Then Σ_{S⊂{1,2,...n}} (−1)^{|S∩T|} Tr(Tr_{S^c}(M) Tr_{S^c}(N)) ≥ 0."

Theorem 3 (proved here): "Let V = V1 ⊗ ··· ⊗ Vn ... Let T be any subset of {1, 2, ..., n}, and let M1, M2, ..., Mk be positive semi-definite Hermitian operators on V. Then for any Hermitian idempotent λ in the group algebra of S_k^n, Σ_{π∈S_k^n} λ(π) A'_π(M1, M2, ..., Mk) ≥ 0."
Proof text: "The given expression is multilinear in the Mi; consequently, it suffices to consider the case in which each Mi has rank one ... But this is the norm of a vector, so must be nonnegative."

The conjecture follows as corollary with λ_T(π) = (−1)^{|S(π)∩T|}, which the text calls a "Hermitian idempotent in the group algebra of S_{2n}".

Structural note: the weights in Theorem 3 are ±1 valued per site (λ_T). The idempotent structure is what gives the norm-of-vector argument. A per-site real weight t ∈ (0, 1/2] is not of this form.

### 2c. Relation of Rains' conjecture to q_k at t = 1

Rewriting Rains' conjecture with complement sets (J = S^c, traced sites) gives the sign (−1)^{n−|J|} on each term, i.e. q_n(1, ·) up to an overall sign when T = [n]. This is a comparison of the sign pattern only; I did not verify the normalisation of ‖·‖_F against Tr(Tr_{S^c} M Tr_{S^c} N) beyond reading both formulas.

---

## 3. Huber et al. [HEBS] and Eltschka et al. [EHGS]

### 3a. [HEBS] Eq. (1): generalized shadow inequalities (restated from Rains)

Quote: "For all positive semi-definite Hermitian operators M and N on parties (1 ... n) and any fixed subset T ⊆ {1 ... n}, it holds that Σ_{S⊆{1...n}} (−1)^{|S∩T|} Tr_S[Tr_{S^c}(M) Tr_{S^c}(N)] ≥ 0. (1)"

Theorem 3 (Rains, as restated), eq. (37): "S_MN(x, y) = A_MN(((D−1)x + (D+1)y)/D, (y − x)/D)."

Quantum MacWilliams, Theorem 2 (eq. (22)): A_MN(x,y) = B_MN((x + (D²−1)y)/D, (x − y)/D). Text: "the derivation of the identity did not require M, N to be positive semi-definite. Therefore the quantum MacWilliams identity holds for all, including non-positive, pairs of Hermitian operators."

Per-site weight: the shadow coefficients are S_j = Σ_{|T|=j} Σ_S (−1)^{|S∩T|} A'_S, with ±1 signs only. No real parameter t in [HEBS].

Rank restriction: none found in [HEBS]. Application is to AME states, Scott bound, and mixed-dimension cases.

### 3b. [EHGS] generalized T-inverter and a real-parameter family

Eq. (7) (T-inverter, per site sign ±1):
I_T(ρ) = ∏_{j=1}^{N} [Tr_j(·) ⊗ 1_j + (−1)^{|T∩{j}|} id] ρ, equivalently eq. (8): I_T(ρ) = Σ_{S⊆{1...N}} (−1)^{|S∩T|} (Tr_{S^c} ρ) ⊗ 1_{S^c}.

Positivity: the text says "The existence of this representation [Kraus form, Appendix A] proves the positivity of the generalized T-inversion map." Consequence eq. (13)–(14): for PSD M1, M2, Tr[M1 I_T(M2)] ≥ 0, which gives the shadow inequalities (14).

Real-parameter family, eq. (22), quoted: "we may even further generalize the T-inversion map by introducing real numbers 0 ≤ α_j, β_k ≤ 1, I_T^{{α_j,β_k}} = ∏_{j∈T} [Tr_j(·) 1_j − α_j id] ∏_{k∉T} [Tr_k(·) 1_k + β_k id], which again is a positive, but not completely positive map." Text continues: "The strength of the corresponding entanglement criteria ... and the question how to choose the optimal α_j, β_k will be discussed in future work."

Status: the positivity claim for eq. (22) is stated in the text read. I did not find a proof of it in the appendices I read (A, B, C, D are about the α=1 case, coarse-graining, functional independence, and local-unitary invariants). Treat it as asserted.

Per-site weight structure: eq. (22) is a per-site real weight, the closest in the fetched literature to ⊗(F_i − t). It acts on operators, not on the two-copy space; the correspondence is structural, not identical.

Linear entropy consequences (eq. (17), (21)): sums with signs (−1)^{|S∩T|+1} over linear entropies τ_S, for ±1 signs.

### 3c. Observation (my own, not from the text)

Writing q_k(t,C) in two-copy form: Tr_J(C) with ‖·‖²_F can be written as a contraction of C⊗C† against swaps on the kept sites and identities on the traced sites. Summing with weights (−t) on traced sites gives Tr[(C⊗C†) ⊗_i (F_i − t·1)], with F_i the swap of site i between the two copies. I checked this only at k = 1 by hand: the two terms are Tr(C C†) = ‖C‖²_F (J empty) and −t|Tr C|² (J = {1}). Not checked for general k. This identifies the target form ⊗(F_i − t) with the question's weight structure.

---

## 4. Item 4: other sources (2018–2026), search snippets only

Not downloaded and not read in full. These are from a web search and are unverified.
- Wyderka, Gühne, "Characterizing quantum states via sector lengths", arXiv:1905.06928. Snippet: defines sector length as k-body correlation measure; proves "symmetrized strong subadditivity for the linear entropy"; characterises three-qubit sector lengths.
- Serrano-Ensástiga, Giraud, Martin, "Multiqubit monogamy relations beyond shadow inequalities", arXiv:2507.12680 (PRA 113, 012415 (2026)). Snippet: sector-length inequalities; full characterisation for up to five qubits pure states; says neither its inequalities nor shadow inequalities fully capture six or more qubits.
- "Experimental measurement and a physical interpretation of quantum shadow enumerators", arXiv:2408.16914 (Miller et al., 2024). Snippet: shadow enumerators as Bell-sampling probabilities.
- "Sector length distributions of recursively definable graph states through analytic combinatorics", arXiv:2604.09766. Snippet only.

None of these snippets gives a parameterised per-site weight or a low-rank restriction. Qubit-specific.

Local (already present in lit/): 2608.02647 (Wu–Zou, see TRANSFERS7) cites [46–50] as "the family of quantum shadow and sector-length inequalities." No new statement extracted from it here.

---

## 5. Which inequality has the per-site weight structure ⊗(F_i − t) with t ∈ (0, 1/2], and what it needs

Short answer: none of the fetched sources proves this for all k.

Candidates, ranked by closeness:

(a) [Rai1] Thm 3, [Rai2] Thm 3 / Conj., [HEBS] eq. (1): per-site weights are ±1 (sign pattern (−1)^{|S∩T|}). This covers the endpoint t = 1 (with a choice of T), for PSD M, N. It does not cover t ∈ (0, 1/2]. Needs: PSD inputs; Hermitian idempotent λ structure (Rains [Rai2] Thm 3).

(b) [EHGS] eq. (22): per-site real weights α_j, β_k ∈ [0, 1]. This is the only fetched statement with a continuous per-site parameter, and uniform α = t ∈ (0, 1] matches the range needed. Needs: a proof of the asserted positivity "positive, but not completely positive" for the tensor product of single-site maps (Tr_j − α id). The map is not CP, so the Kraus argument of [EHGS] Appendix A does not apply directly. Also needs PSD inputs for the positivity pairing Tr[M I(ρ)] ≥ 0. For rank-2 non-PSD C (the Werner setting), a different argument is needed.

(c) [Aud]: norm-type inequality with q > 1 parameter, not the per-site signed weight. Not a candidate for ⊗(F_i − t) as stated.

Gap to report: the fetched list does not contain a proof that ⊗_i(F_i − t) (equivalently eq. (22) with α = t) is positive on the inputs needed for q_k(t, C) ≥ 0 with C rank ≤ 2, t ∈ (0, 1/2]. The closest statement is [EHGS] eq. (22), and its positivity is asserted, not proved in the text read.

Cross-reference (TRANSFERS7): Costa Rico Prop 2 is rank-free but requires |α| ≤ 1/max d_i. Its relation to eq. (22) with α_j ∈ [0,1] was not analysed here.

---

## 6. Process note (lit directory)

While extracting text, the command `pdftotext -layout` was run over every *.pdf in lit/ rather than only the new downloads. This regenerated the .txt files for about 60 pre-existing PDFs at 20:24 (timestamps on the .txt files). The PDFs are unchanged. The previous .txt contents are not recoverable from this session. If those .txt files were hand-edited or extracted with other flags, the originals are lost. The newly downloaded PDFs are 0705.1276, quant-ph_9611001, quant-ph_9704042, 1708.06298, 1807.09165.
