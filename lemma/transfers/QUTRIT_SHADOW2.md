# Published constraints on qudit quantum weight enumerators beyond LP + shadow

Scope: literature extraction only. No calculations were performed. All quotations are copied from text pulled with `pdftotext -layout` from the arXiv PDFs. Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit41/`. Layout-garbled formulas are flagged "verify in PDF". Three of them were later checked against page images rendered from the arXiv PDFs and are marked "verified against the rendered PDF": Okada Lemma 3.5.1 (with Lemma 3.5.3), Grassl–Huber–Winter Theorem 7 (with Corollary 9), and Shi et al. Lemma 6. Zeng–Zhang Theorem 1.4 and the Kubischta–Teixeira Appendix B-E scope are still unverified.

Target: ((N, 2, 2))_3, i.e. qutrit codes with K = 2 codewords and distance 2, not necessarily pure and not necessarily stabilizer.

Important framing: most of the k-uniform literature (Ning et al., Zeng–Zhang, Shi et al., Huber et al.) treats K = 1 pure states (k-uniform / AME states). Those constraints apply to K = 2 only if they are stated for general codes. The ones that cover general K are: Okada's LP (general codes), Kubischta–Teixeira (intrinsic codes, any code subspace), Lai (stabilizer codes only), Grassl–Huber–Winter (entropic, any K), and González-Lociga–Ball (mixed-dimensional; pure-code corollaries only).

---

## 0. Baseline: the q = 3 shadow bound and the generalized shadow inequality

**Huber, Eltschka, Siewert, Gühne, arXiv:1708.06298 (Eq. 1)**, generalized shadow inequalities for D-level systems:

> "For all positive semi-definite Hermitian operators M and N on parties (1 . . . n) and any fixed subset T ⊆ {1 . . . n}, it holds that
> Σ_{S⊆{1...n}} (−1)^{|S∩T|} Tr_S[Tr_{S^c}(M) Tr_{S^c}(N)] ≥ 0."

Shadow enumerator (their Eq. 10): S_{MN}(x, y) = Σ_j S_j(M, N) x^{n−j} y^j. For M = N = ρ, the S_j are linear in the Shor–Laflamme coefficients A_j. There are no products of enumerator entries.

**Shi, Ning, Zhao, Zhang, arXiv:2310.06378 (the q = 3 shadow bound that Ning et al. improve).**
- Lemma 6 (verified against the rendered PDF, p. 5): "c_i = (−1)^i 2^{2i−N} d^i Σ_{j=0}^{⌊N/2⌋−i} C(⌊N/2⌋−j, i) b_j, for 0 ≤ i ≤ ⌊N/2⌋." Here d is the local dimension (d^i is a power, not a subscript), and the b_j are shadow coefficients. On p. 4: "S(x, y) = Σ_{j=0}^{⌊N/2⌋} b_j x^{N−(2j+t)} y^{2j+t}, t ≡ N (mod 2), where b_j = s_{2j+t} ≥ 0 for 0 ≤ j ≤ ⌊N/2⌋." The c_i are defined by their Lemma 4 / Eq. (13): "A(x, y) = Σ_{i=0}^{⌊N/2⌋} c_i (x + (d − 1)y)^{N−2i} (y(x − y))^i." The paper uses Lemma 6 only for signs, as stated in the proof of Lemma 7: "By Lemma 6, we know that c_i ≤ 0 when i is odd; c_i ≥ 0 when i is even."
- Lemma 5 (p. 5), which defines the α_i(N) = α_{i0} used in Lemma 7: "α_0(N) = 1, and α_i(N) = −(N(d−1)/i) Σ_{j=0}^{i−1} (1 − d)^j C(N−2i+j, N−2i) C(2i−2−j, i−1), for 1 ≤ i ≤ ⌊N/2⌋."
- Lemma 7: "For a k-uniform state in (C_d)^{⊗N}, we have k ≤ i − 1 if (−1)^i α_i(N) < 0 with 1 ≤ i ≤ N/2."
- Theorem 8, for k-uniform states in (C_3)^{⊗N}, where m ≥ 1 except N = 23, 37, 51:
  k ≤ 6m − 1 for N ∈ [14m−4, 14m−1]; k ≤ 6m + 1 for N ∈ [14m, 14m+4]; k ≤ 6m + 3 for N ∈ [14m+5, 14m+9].
- K = 1 pure states only. Linear in the A_j.

---

## 1. Ning, Shi, Luo, Zhang, arXiv:2503.02222 ("Linear Programming Bounds on k-Uniform States")

**Setting.** k-uniform states in (C_q)^{⊗n}, i.e. pure states, so K = 1. Quantities: A_i (weight enumerator), A'_i (unitary enumerator), S_j (shadow). "k-uniform states ... all k-party reductions are maximally mixed."

**Core LP (their Eqs. 15–17, Lemma/constraint set).**
- (15): "A_0 = 1; A_1 = A_2 = · · · = A_k = 0; A_i ≥ 0, ∀i ∈ [k + 1, n];"
- (16): "A'_i = (1/q^i) C(n, i), ∀ i ∈ [0, k]; A'_i ≥ (1/q^i) C(n, i), ∀ i ∈ [k + 1, ⌊n/2⌋]; A'_i = A'_{n−i}, ∀ i ∈ [0, n];"
- (17): "q^i A'_i = Σ_{j=0}^{i} A_j C(n−j, i−j), ∀ i ∈ [0, n]."

**Shadow form used (Eq. 70, 71).**
- (70): S(x, y) = Σ_{i=0}^{⌊n/2⌋} (−1)^i c_i 2^{n−2i} q^{−i} y^{n−2i} (x² − y²)^i.
- (71): "(−1)^i c_i ≥ 0 for all 0 ≤ i ≤ ⌊n/2⌋."
- (67): c_i = Σ_{j ≤ i} α_{i,j} A_j, with α_{i,i} = 1 (68).

**Section V.B refinement (the q = 3, 4, 5 improvement).** Suppose k ≤ ⌊n/2⌋ − 2 is odd. Then
- (72) c_{k+1} = α_{k+1,0} + A_{k+1}
- (73) c_{k+2} = α_{k+2,0} + α_{k+2,k+1} A_{k+1} + A_{k+2}
- (75) "A_{k+2} ≤ −α_{k+2,0} + α_{k+2,k+1} α_{k+1,0}", using α_{k+2,k+1} ≥ 0.
- Lemma V.1: "α_{k+2,k+1} = (k + 1)(2q − 1) − (q − 1)n."
- **Proposition V.2:** "Let k be odd and k ≤ ⌊n/2⌋ − 2. ... If (k + 1)(2q − 1) − (q − 1)n ≥ 0 and ((k + 1)(2q − 1) − (q − 1)n) α_{k+1,0} < α_{k+2,0}, (76) then k-uniform states in (C_q)^{⊗n} do not exist."

**Results for q = 3 (Table V).** Non-existence of (S_3(n) − l)-uniform states, n = 14m + r, with l ∈ {0, 2, 4, 6, 8}, giving k ≤ S_3(n) − l − 1. Example entries (row l = 0): r = 0 → m ≥ 3; r = 1 → m ≥ 4; r = 2 → m ≥ 6. Table V entries are given for m ≥ values; the numerical values in the table are their computed values.

**Scope and classification.**
- Applies to K = 2? No. Pure k-uniform only (K = 1). For K = 2, Prop. V.2 has no direct statement.
- Non-stabilizer? Applies to any pure k-uniform state, including non-stabilizer. Note the authors' remark on the code tables: "the bounds in the code tables [20] only applies to additive codes, while our bounds applies to any codes."
- Products or quadratic terms? None. Every constraint is linear in A_j, with coefficients α_{i,j} depending only on n, q, k.
- Beyond LP + shadow? Not in the strict sense. Prop. V.2 is derived from the linear shadow positivity (71) together with the linear LP constraints, so it is contained in the full LP+shadow system. It is stronger than the sign-of-c_k test used by Shi et al. (Lemma 7), which is what the paper claims. The authors also state: "we only confirmed the non-existence results for finitely many n when q = 3, 4, 5."

**Scott-type results (Section III), for reference.** Theorem III.1: "(1) AME states of defect 1 in (C_q)^{⊗n} do not exist if n > 4q² (n even), 4q² + 4q + 1 (n odd)"; "(2) AME states of defect 2 ... n > 6q² + 2 (n even), 6q² + 6q + 3 (n odd)." Linear constraints, K = 1 only.

---

## 2. Zeng & Zhang, arXiv:2606.01943 ("An Explicit Scott-Type Bound for Absolutely Maximally Entangled States with Arbitrary Defect")

**Setting.** K = 1 pure states, one-dimensional codes ((n, 1, k+1))_q. Defect l means k = ⌊n/2⌋ − l.

**Theorem 1.3 (main).** "Let q ≥ 2 and l ∈ Z_{≥0}. Then AME states of defect l in (C_q)^{⊗n} do not exist if
n > 2(l + 1)q² + 2(l − 1) (n even), or n > 2(l + 1)q² + 2(l + 1)q + (2l − 1) (n odd)."

**Theorem 1.4 (asymptotic).** For a k-uniform state in (C_q)^{⊗n}, k/n is bounded by a constant plus O(1/n), with one expression for even n and one for odd n. The pdftotext layout garbled the exact denominators (fragments read "2(q² + 1) + q" for even n and "2(q² + q + 1)" for odd n). Verify the formula in the PDF before use. The paper's Table 1 gives q = 3 context: "When q = 2, 3, the best ratios are 1/3 ≈ 0.333 and 3/7 ≈ 0.429, respectively, by Rains' shadow bound [18] and its qutrit extension [23]."

**Constraint system (Lemma 2.1, Eqs. 2.2–2.4).** Identical in form to Ning et al. (15)–(17): A_0 = 1, A_1 = ... = A_k = 0, A_i ≥ 0 for i ∈ [k+1, n]; the unitary enumerator constraints; and the MacWilliams relation q^i A'_i = Σ_j A_j C(n−j, i−j).

**Scope and classification.**
- K = 2? No. Pure k-uniform states only.
- Non-stabilizer? Yes, general pure states.
- Products or quadratic terms? None. Purely linear (truncated lower-triangular MacWilliams system with an explicit certificate, Section 3).
- Beyond LP + shadow? No. The paper uses LP only. The authors state: "For q = 2, 3, Theorem 1.3 does not reach the shadow-bound regimes." Their Section 4 remark: "As shown in Table 1, the present bound does not improve the shadow-inequality bounds for q = 2, 3 [18, 23]. It would be interesting to explore whether shadow-inequality methods can yield..."

---

## 3. Okada, arXiv:2502.14165 (PhD dissertation, "A Quantum Analog of Delsarte's Linear Programming Bounds")

**Setting.** Multiplicity-free, 2-homogeneous quantum metric G-spaces. Applies to general quantum codes of dimension K (not only pure). Covers q-ary quantum Hamming space (Example 3.1.1).

**LP (Theorem 3.2.2).** "For each K ≥ 1 and integer d ≥ 2, let Ω(K, d) ⊆ R^{r+1} be the set of all solutions to the system of inequalities A_t ≥ 0 for 0 ≤ t ≤ r; A_0 = K; K Σ_j W_t(j) A_j = A_t for 0 ≤ t ≤ d−1; K Σ_j W_t(j) A_j ≥ A_t for 0 ≤ t ≤ r. For any quantum code C of minimum distance d, dim(C) ≤ max{K | Ω(K, d) ≠ ∅}."

**q-ary Hamming W_t(j) (Example 3.2.1).** "W_t(j) = (1/q^n) Σ_{s=0}^{t} (−1)^s (q² − 1)^{t−s} C(j, s) C(n−j, t−s)." These are q²-ary Krawtchouk polynomials.

**Self-dual shadow generalization (Theorem 3.3.1, Eq. 3.11).** "Let H be a self-dual quantum metric G-space with self-dual isomorphism given by a unitary map Λ : H → H. If T(X) = ΛXΛ* with expansion T = Σ_j λ_j Π_j, then the distance distribution A_t of any quantum code satisfies Σ_{j=0}^r λ_j W_t(j) A_j ≥ 0 for 0 ≤ t ≤ r." Lemma 3.3.2: "λ_j ∈ {1, −1}." Binary example (3.3.1): "λ_j = (−1)^j", recovering Rains' shadow.

**Which spaces are self-dual (text, Section 3.3.3).** "Among the quantum metric spaces listed in Section 3.1, the ones that are self-dual quantum metric G-spaces are binary quantum Hamming space, the su(2) quantum metrics, the nth exterior power quantum metric of su(2n), the Cl(m) quantum metrics, the so(2n + 1) spinorial quantum metrics, and the so(4n) semispinorial quantum metrics."
- q-ary Hamming space for q ≥ 3 is not in this list, and the text gives no self-dual isomorphism for it. So the shadow generalization does not apply to qutrit Hamming space as stated in the text.

**Distance-2 analytic bound (Section 3.5, Lemma 3.5.1).** Verified against the rendered PDF: PDF page 97, printed page 93.

> "**Lemma 3.5.1** (Distance 2 Bound). Let m = min_{0≤j≤r} W_1(j) and J_m ⊆ {0, . . . , r} the values at which m is attained. If 1 ∉ J_m then the distance distribution of any quantum code of distance 2 has value
> K ≤ max( −m dim(H) / (W_1(0) − m) , 1 / (W_1(1) − m) ).
> Moreover, if there is a distance distribution with value K = −m dim(H) / (W_1(0) − m) then A_0 = K, Σ_{j∈J_m} A_j = dim(H) − K, and A_t = 0 otherwise."

It is pure LP with no shadow content. The specialization to q-ary Hamming space is Lemma 3.5.3 (PDF page 100, printed page 96):

> "**Lemma 3.5.3** (Quantum Hamming Space Distance 2 Bound). Let (H, E_t) be the q-ary quantum Hamming metric where n ≥ 2. If C is a quantum code of distance 2 then dim(C) ≤ q^{n−2}. Moreover, any distance distribution with value K = q^{n−2} is given by A_0 = q^{n−2}, A_t = 0 for 1 ≤ t ≤ n − 1, and A_n = q^n − q^{n−2}."

Its proof uses "W_1(j) = (1/q^n)((q² − 1)n − q² j) which is decreasing in j the minimum is W_1(n) = −n/q^n", so J_m = {n} and 1 ∉ J_m for n ≥ 2. The proof evaluates the two terms as 1/(W_1(1) − m) = q^{n−2}/(n − 1) and −m dim(H)/(W_1(0) − m) = q^{n−2}, so the max is q^{n−2}. For q = 3 this reads dim(C) ≤ 3^{n−2}. It does not exclude K = 2 for any n ≥ 3. That last point is my direct substitution, not a statement in the text.

**Scope and classification.**
- K = 2, d = 2? The LP (Theorem 3.2.2) and Lemma 3.5.1 cover general codes of any K and d = 2.
- Non-stabilizer? Yes. Applies to any code subspace.
- Products or quadratic terms? None. Linear in A_j.
- Beyond LP + shadow? The Section 3.3 inequalities are a shadow-type extension but do not cover q ≥ 3 Hamming space per the text. The Section 3.2 and 3.5 bounds are LP, which is the baseline, not beyond it.
- Multiplicity-free for q-ary Hamming: the text states each V_t is "an irreducible representation of G" (Example 3.1.1). Since the V_t have distinct dimensions C(n,t)(q²−1)^t, the decomposition is multiplicity-free. This is my inference from the stated decomposition, relevant to item 5 below.

---

## 4. Grassl, Huber, Winter, arXiv:2010.07902 ("Entropic proofs of Singleton bounds for quantum error-correcting codes")

**Content.** Entropic (von Neumann) proofs of Singleton-type bounds for QECC, EAQECC and catalytic codes, for arbitrary alphabet size q. No weight or shadow enumerators anywhere in the paper (grep for enumerator, shadow, MacWilliams returns nothing relevant).

**Theorem 1 (entropic quantum Singleton bound), applied to unassisted codes (Eq. 1 in the introduction).** "log_q K ≤ n − 2d + 2." For ((N, 2, 2))_3: log_3 2 ≤ N − 2. This is the standard Singleton bound, not an enumerator constraint.

**Theorem 7 (Singleton bound for pure codes).** Verified against the rendered PDF (pp. 6–7). The earlier note mixed this up with Corollary 9. Theorem 7 is a single inequality:

> "**Theorem 7** (Singleton bound for pure codes) Consider a pure EAQECC with minimum distance d that encodes a K-dimensional quantum system into n q-ary quantum systems and whose net entanglement consumption is ℓ ebits. Then
> log_2 K ≤ (n − 2d + 2) log_2 q + ℓ. (37)"

With no entanglement assistance (ℓ = 0) this is the ordinary quantum Singleton bound, restricted to pure codes.

**Corollary 9 (the three-line bound previously attributed to Thm 7).** The paper introduces it as "we rephrase Theorem 6 in this coding theoretic context". Theorem 6 is the general (not pure-only) qubit-ebit Singleton bound, so Corollary 9 is not restricted to pure codes.

> "**Corollary 9** Consider an EAQECC [[n, k, d; c]]_q with minimum distance d that encodes k qudits into n qudits with a net consumption of c maximally entangled pairs of qudits. Then the following holds:
> k ≤ c + max{0, n − 2d + 2}, (39)
> k ≤ n − d + 1, (40)
> k ≤ (n − d + 1)(c + 2d − 2 − n)/(3d − 3 − n) if d − 1 ≥ n/2. (41)"

Corrections to the earlier note: the condition on (41) is d − 1 **≥** n/2, not ≤. The "pure codes only" label belongs to Theorem 7, not to (39)–(41). Here K = q^k, and c is the net number of consumed maximally entangled qudit pairs (ℓ = c log_2 q). For ((N, 2, 2))_3 with c = 0: (41) needs N ≤ 2, and (39) gives log_3 2 ≤ N − 2. Both statements are my substitution.

**Scope and classification.**
- K = 2, d = 2? Theorem 1 applies to any K > 1. For d = 2 it is weak (log_3 2 ≤ N − 2).
- Non-stabilizer? Yes, general codes.
- Products or quadratic terms? No. Entropy inequalities, not enumerator constraints.
- Beyond LP + shadow? Not an enumerator constraint, so the question of "beyond" does not map cleanly. It is an independent family of necessary conditions, not a strengthening of the enumerator LP.

---

## 5. 2025–2026 arXiv papers (search: quantum weight enumerator, shadow inequality, shadow enumerator, qudit code bound, quantum MacWilliams identity, linear programming quantum code qudit/qutrit)

Search method: arXiv API queries (export.arxiv.org/api/query) with date filter ≥ 2025-01-01. Candidates downloaded and grepped for shadow, qudit, qutrit, quadratic. Items not read beyond a profile are marked as such.

### 5a. Lai, arXiv:2610.37894 ("Twisted Fourier Analysis of Quantum Weight Enumerators", 2026-10-27)

**What it adds.**
- Twisted Fourier transforms for prime-power qudits: "for q = p^m, all 2q² twisted Fourier transforms are Weyl translations of either the ordinary MacWilliams transform or the Rains shadow transform."
- **Theorem 13 (no-go at coarse level):** "Suppose that F_q is closed under Π. If T_t^± is also closed under Π, then its projected output coefficients are permutations of those of T_0^±. Consequently, the corresponding coefficientwise positivity constraints are equivalent."
- Stated consequence: "twisted transforms that close on the same partition variables yield no new coefficientwise positivity constraints. It does not preclude stronger LP constraints from finer collections of linear functionals, as developed in the next section."
- **Refined (split) enumerators, Section VI.** "stronger constraints can be obtained by applying refined functionals to both sides of these identities. This leads to refined (split) weight enumerators and corresponding MacWilliams and shadow identities, which provide stronger LP constraints for stabilizer codes." The RX refinement partitions the Weyl labels into 2q − 1 cells: "the RX refinement ... partitions the q² Weyl labels into 2q − 1 classes."
- Table I (qutrit results): "[[11, 3, 5]]_3 — Refined LP"; "[[11, 5, 4]]_3 — Refined LP." These are nonexistence results for stabilizer codes, distance 4 and 5.

**Scope and classification.**
- K = 2, d = 2? No. The qutrit results are for distance 4 and 5, and Section VI.A says "We now focus on stabilizer codes." The refined LP is not demonstrated for d = 2 or non-stabilizer codes.
- Non-stabilizer? Stabilizer only, as stated in Section VI.A. Reference-stabilizer constraints (commutation with g, "TrF_{q/p} Σ_r b_r = 0") are used, which also need stabilizer structure.
- Products or quadratic terms? None. Refined coefficients A_{i,j,ℓ} enter linearly; the paper treats them as "nonnegative real variables, and integrality" in an integer LP.
- Beyond LP + shadow? Yes, for stabilizer codes. Refined split enumerators give linear constraints not implied by coarse LP + shadow (the paper's stated claim, Table I).

### 5b. Kubischta & Teixeira, arXiv:2604.16023 ("MacWilliams Identities for Intrinsic Quantum Codes", 2026-04-17)

**What it adds.** Matrix-valued (quadratic) enumerators and an SDP bound for intrinsic codes C ⊆ V, where V is a unitary representation of a group G.

**Theorem 2 (SDP system).** For a code of dimension K detecting the sectors W_ξ for ξ ∈ D, there exist Hermitian A_ξ, B_ξ with
- (140) 0 ⪯ A_ξ for all ξ ∈ Λ; (141) 0 ⪯ B_ξ for all ξ ∈ Λ;
- (142) A_ξ ⪯ K B_ξ for all ξ ∈ Λ (matrix Knill–Laflamme);
- (143) Σ_ξ Tr A_ξ = K; (144) Σ_ξ Tr B_ξ = K²;
- (145) vec(B) = M vec(A) (matrix MacWilliams);
- (146) A_ξ = K B_ξ for ξ ∈ D.
Corollary 2: "If the system (140)–(146) has no solution, then there does not exist a code subspace C ⊆ V of dimension K capable of detecting every error in each sector W_ξ for ξ ∈ D."

**Multiplicity-free vs not.** "When the conjugation representation is multiplicity-free, the intertwiner algebra is commutative, the enumerators are scalars, the MacWilliams transform is a unitary matrix, and the bound is a linear program. When multiplicities are present, the intertwiner algebra is noncommutative, the enumerators are matrices, ... and the bound is a semidefinite program."

**Distance-2 qutrit results (Section IV-F/IV-G and Appendix B-E).**
- "the non-multiplicity-free (2, 2) sector supports a 5-dimensional code ((4, 5, 2))_3, whereas the natural multiplicity-free symmetric sector supports at most ... ". The symmetric four-qutrit sector Sym^4(C_3) gives "K ≤ 3" by a scalar LP (their Eq. 170).
- "It follows that the bound K ≤ 5 is also the sharp bound for distance-2 codes supported in this canonical (2, 2) sector of four qutrits, and χ6 attains it." This is a bound inside a sub-sector, not for all ((4, K, 2))_3 codes.
- Appendix B-E, permutation-invariant extremality template: "no ((n, 2, 2))_3 code exists for n < 3; no ((3, K, 2))_3 code exists with K > 2; and no ((3, 2, d))_3 code exists with d > 2." This is stated in the context of the permutation-invariant (intrinsic) setting. Verify scope in PDF before quoting it outside that setting.

**Scope and classification.**
- K = 2, d = 2? Yes, the framework explicitly handles distance-2 codes and K. Results for ((4,5,2))_3 and ((3,2,2))_3.
- Non-stabilizer? Yes. Applies to any code subspace, stabilizer or not.
- Products or quadratic terms? The enumerators A_ξ(P), B_ξ(P) are quadratic forms in the projector P ("quadratic enumerators"). But in the feasibility system the unknowns A_ξ, B_ξ enter linearly, and the constraints are Loewner (PSD) matrix inequalities. So there are no products of unknowns, but the constraint set is a semidefinite program, not a polyhedron.
- Beyond LP + shadow? Yes in general: the SDP is strictly stronger than the scalar LP when multiplicities are present. For the full qutrit Hamming space the conjugation representation is multiplicity-free (see 3 above; my inference), so the SDP collapses to LP there. The gain therefore needs a symmetry group with multiplicities, i.e. intrinsic/permutation-invariant or smaller-group codes, not the standard ((N, 2, 2))_3 problem.

### 5c. González-Lociga & Ball, arXiv:2604.25790 ("Mixed-dimensional quantum MacWilliams identity: Bounds for codes and absolutely maximally entangled states in heterogeneous systems", v2 2026-09-01)

**What it adds.** Multiset-indexed MacWilliams and shadow identities for mixed-dimensional systems, a mixed-dimensional LP (Theorem 19), and pure-code Singleton-type corollaries (Corollaries 20, 24). Their homogeneous specialization recovers the standard qudit results.

**Theorem 19 (LP).** Feasibility of "A_∅ = K B_∅ = K²; A_v = K B_v ≥ 0 for 1 < dim v < D; K B_v ≥ A_v ≥ 0 for dim v ≥ D." Linear in A_v for fixed K.

**Corollary 24 (pure codes).** "If the quantum error-correcting code is pure, then for any sub-multiset s ⊂ N satisfying dim s < D, the code dimension is bounded by K ≤ dim N / (dim s)²."

**Scope and classification.**
- K = 2, d = 2? Corollary 24 needs dim s < D = 2, so only s = ∅, which gives the trivial bound K ≤ dim N. Vacuous for d = 2. It also assumes purity, and ((N,2,2))_3 need not be pure.
- Non-stabilizer? Yes for Theorem 19; Corollary 24 is pure-only.
- Products or quadratic terms? None. Linear for fixed K.
- Beyond LP + shadow? Homogeneous specialization is LP + shadow. No new qutrit constraint identified. Remark 26 (Singleton saturation forces purity in homogeneous spaces) is a standard fact cited from prior work.

### 5d. Grishin & Zabokritskiy, arXiv:2610.30088 ("The strengthened quantum Hamming bound of Yu, Lai, and Oh", 2026-10-22)

Abstract: "for every integer p ≥ 2 and every quantum code of length n, dimension K > 1 and distance d ≥ 3, we prove K f(0) ≤ p^n E f(X), where X ∼ Bin(n, 1 − p^{−2}), for every real polynomial f of degree less than d that is nonnegative on {0, ..., n} and positive at zero. ... The proof uses the linear-programming method with quantum weight enumerators."

Scope: d ≥ 3, so not applicable to d = 2. It is LP-based, so not beyond LP + shadow.

### 5e. Profiled only (not read in full; no qudit enumerator content identified)
- arXiv:2507.12680, "Multiqubit monogamy relations beyond shadow inequalities": 0 qudit / 0 qutrit hits. Qubit-only.
- arXiv:2601.19848, "Theory of low-weight quantum codes": 0 qudit / 0 qutrit hits.
- arXiv:2610.34399, "Pauli-ball discrepancy and stability of quantum codes": qudit 2 hits, quadratic 21 hits. Not read in full. It may contain quadratic statements worth a check, since it is the only candidate with quadratic-term hits beyond Kubischta–Teixeira.
- arXiv:2604.16023 and 2604.25790 were read (above).
- arXiv:2608.01011 (seven-partite AME classification), arXiv:2608.05781 (five open AME cases), arXiv:2507.19018 (approximate k-uniform states), arXiv:2603.18193 and arXiv:2603.13442 (non-existence of stabilizer / graph AME states): not downloaded in this pass.

---

## 6. Summary per constraint

| # | Source | Constraint | K = 2 / d = 2 applicable? | Non-stabilizer? | Products / quadratic in unknowns? | Beyond LP + shadow? |
|---|---|---|---|---|---|---|
| 1 | Ning et al. 2503.02222, Prop V.2 (q = 3 shadow refinement) | (k+1)(2q−1) − (q−1)n ≥ 0 and ((k+1)(2q−1) − (q−1)n) α_{k+1,0} < α_{k+2,0} | No (pure k-uniform, K = 1) | Yes (any pure state) | No, linear in A_j | No; contained in LP + shadow |
| 2 | Zeng–Zhang 2606.01943, Thm 1.3 | AME defect-l nonexistence threshold | No (K = 1) | Yes | No, linear | No (LP only) |
| 3 | Okada 2502.14165, Thm 3.2.2 (LP); Thm 3.3.1 (self-dual shadow) | Σ_j λ_j W_t(j) A_j ≥ 0 with λ_j ∈ {±1} | LP: yes, general K, d = 2 included. Shadow generalization: not for q ≥ 3 Hamming (not in the self-dual list) | Yes | No, linear | Shadow-type, but the text does not claim it for qutrit Hamming space |
| 4 | Grassl–Huber–Winter 2010.07902, Thm 1 / Thm 7 / Cor 9 | log_q K ≤ n − 2d + 2 (Thm 1); Thm 7: log_2 K ≤ (n − 2d + 2) log_2 q + ℓ for pure EA codes; Cor 9: (39)–(41) for general EA codes | Yes (any K); weak for d = 2 | Yes | No (entropic, not enumerator) | Not an enumerator constraint |
| 5 | Lai 2610.37894, Sec. VI refined LP | Refined (split, RX/RY) enumerator LP constraints | Not shown for d = 2; demonstrated for d = 4, 5 | No, stabilizer only | No, linear (integer LP) | Yes, for stabilizer codes |
| 6 | Kubischta–Teixeira 2604.16023, Thm 2 (SDP) | Matrix KL inequality A_ξ ⪯ K B_ξ with PSD constraints and matrix MacWilliams | Yes; K = 5 bound for (2,2) four-qutrit sector; ((4,5,2))_3 | Yes | Quadratic in P (enumerators), linear in unknowns, PSD (SDP) | Yes when multiplicities present; reduces to LP for multiplicity-free (incl. full qutrit Hamming, my inference) |
| 7 | González-Lociga–Ball 2604.25790, Cor 24 | K ≤ dim N / (dim s)² | Vacuous for d = 2; pure only | Pure only | No | No |
| 8 | Huber et al. 1708.06298, Eq. 1 | Generalized shadow inequalities for D-level | Baseline | Yes | No (linear for M = N = ρ) | Baseline |
| 9 | Lai 2610.37894, Thm 13 | Twisted transforms add no new coefficientwise positivity beyond MacWilliams and shadow | Yes (general) | Yes | No | Negative result: no new shadow-type constraints |
| 10 | Grishin–Zabokritskiy 2610.30088 | Polynomial LP bounds, d ≥ 3 | No (d ≥ 3) | Yes | No | No |

---

## 7. Key findings

1. No published constraint found that (a) applies to general qutrit codes with K = 2, d = 2, and (b) is provably beyond LP + shadow for the full Hamming problem.
2. Kubischta–Teixeira (2604.16023) is the only paper that handles K = 2, d = 2, general (non-stabilizer) codes, and gives constraints beyond the scalar LP. The beyond-LP power comes from PSD constraints, which need multiplicities in the conjugation representation. For the full qutrit Hamming space the representation is multiplicity-free (my inference), so the SDP reduces to LP there. The gain is therefore for symmetry-restricted problems (intrinsic / permutation-invariant codes).
3. Lai (2610.37894) gives genuinely stronger linear constraints via refined (split) enumerators, but only for stabilizer codes, and only shown at d = 4, 5 for qutrits.
4. Ning et al.'s q = 3 refinement (Prop. V.2) is linear and contained in LP + shadow. It is also restricted to pure k-uniform states.
5. The quadratic terms in Kubischta–Teixeira are quadratic forms in the projector P; the unknowns in the feasibility system enter linearly, and the nonlinearity is the PSD constraint.

---

## BLOCKED: needs user access

- Rains, "Shadow bounds for self-dual codes," IEEE Trans. Inf. Theory 44(1), pp. 134–139 (1998). Cited by Ning et al. as [13] (for q = 2 shadow). Not on arXiv (title search returned nothing). DOI: not verified in this pass. Needs IEEE access.
- Han & Lee, "Nonexistence of some extremal self-dual codes," J. Korean Math. Soc. 43 (2006), and Han & Kim, "The nonexistence of near-extremal formally self-dual codes," Des. Codes Cryptogr. 51 (2009). Cited as [17], [18] in Ning et al. for q = 2 improvements. Not fetched. Likely journal-only. DOI: not verified.
- Huber & Wyderka, online table of AME states (cited in Ning et al. and Zeng–Zhang). Not a paper; not fetched.
- Grassl, online code tables (cited as [20] in Ning et al.). Not fetched.

Accessible and extracted: all five items requested (2503.02222, 2606.01943, 2502.14165, 2010.07902, 1708.06298), plus Shi et al. 2310.06378 (the q = 3 baseline) and Rains quant-ph/9611001 (located on arXiv, not extracted).
