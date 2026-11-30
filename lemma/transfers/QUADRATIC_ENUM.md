# Quadratic / SDP constraints on quantum weight enumerators (literature pass)

Scope: literature extraction only. No calculations were performed. Quotes come from `pdftotext` output of the arXiv PDFs downloaded to `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit42/`. Math in the extracted text is partly garbled by the PDF-to-text step, so formulas below should be re-checked against the PDF before use. Downloaded text was treated as untrusted and never executed.

Target: constraints on (A_j, B_j) for ((N,2,2))_3 codes beyond LP + shadow, using that the projector Π has rank 2.

---

## Summary

- **Only one source gives a genuine SDP for rank-K projectors** (Kubischta & Teixeira 2604.16023). Its SDP collapses to the LP whenever the error sectors are multiplicity-free, which is the case for the standard qudit Hamming space. Nothing in it changes the qutrit full-Hamming-space answer unless a non-multiplicity-free group is chosen.
- **The "quadratic" hits in 2610.34399 are not product or SDP constraints on enumerators.** They are the discrepancy, a squared norm quadratic in Π, which is linear in the A_w. The enumerator feasibility set is still the Shor–Laflamme / MacWilliams LP.
- **2408.10323 (Angles Munne, Nemec, Huber)** gives a complete SDP hierarchy for projectors of rank K, but it is restricted to qubits. It is the most plausible route to a rank-2 SDP, but not yet for qutrits.

---

## 1. arXiv:2610.34399, Zabokritskiy (Yohananov), "Pauli-ball discrepancy and stability of quantum codes"

**What it is.** It studies the all-radii Pauli-ball discrepancy D_Q(P) of a rank-K projector P on (C^q)^{⊗n}, with Q = q^2. Its main results are stability bounds at formal MDS and one-error Hamming parameters, and a rank-one (pure-state) identity.

**Definitions (verbatim, Sec. 3, eq. (7) and (10)):**
- B_w(P) = (1/K) Σ_{wt(a)=w} Tr(P U_a P U_a†)
- A_w(P) = (1/K²) Σ_{wt(a)=w} |Tr(P U_a)|²
- Eq. (6): "Tr Tr(P)² = K Σ_w c_r(w) B_w(P)", a quadratic form in P written as a linear combination of B_w.

**Enumerator constraints (Prop. 3.1, quoted):** "A_0 = B_0 = 1, A_w ≥ 0, B_w ≥ A_w" and "Σ_w A_w = d/K, Σ_w B_w = dK", with the Krawtchouk MacWilliams transforms (14). The proof of B_w ≥ A_w: "| Tr X|² ≤ K Tr(XX†)" with X = P U_a P on the K-dimensional range. This is the rank-K Cauchy–Schwarz step, and it is the only place rank enters the enumerator inequalities.

**Pauli spectral identities (Thm. 3.3):**
- Φ_r(P) = (K²/d) Σ_{w≥1} A_w(P) L_r(w)²  (16)
- D_Q(P) = (K²/d) Σ_{w≥1} A_w(P) W_{n,Q}(w)  (17)

These are identities for every rank-K projector, but they are linear in A. The paper states: "Throughout the linear-programming arguments, A is the energy variable."

**Quadratic minorant (Prop. 5.2, eq. (70)):** "W(w) ≥ W(k) − a_{n,Q}(w−k) + κ_{n,Q}(w−k)(w−k+1)". This is a scalar quadratic bound in the weight variable w. It is not a product of enumerators.

**Moment identities (Lemma 5.1, eq. (61)–(64)):** Σ_w A_w = V − 1; Σ_w (w−k)A_w = −kB_1; Σ_w (w−k)²A_w = kB_1 + (2k/Q)B_2. These are linear in (A, B).

**Applicability to ((N,2,2))_3.**
- The paper's general statements (Prop. 3.1, Thm. 3.3, Lemma 4.1) hold for every rank-K projector and every q. The intro says they include "rank-one and nonstabilizer projectors."
- The benchmark and stability theorems (Thm. 4.3, 5.3) require "formal" parameters: quantum MDS K = q^{n−2∆+2}, or one-error Hamming K = q^n/V with V = 1 + n(Q−1). With q = 3, K = 2 gives 3^{n−2∆+2} = 2, which has no solution. For Hamming, 3^N = 2(1 + 8N) has no integer solution (checked for small N: N=1: 3 vs 18; N=2: 9 vs 34; N=3: 27 vs 50; N=4: 81 vs 66). So the benchmarks do not apply directly to K=2 qutrit codes.
- The paper's own five-qubit example (Sec. 8, K=2, n=5, q=2) is the only rank-2 case, and it is qubit.

**Verdict for item 1:** The "quadratic-term" hits are the quadratic discrepancy and the B_w ≥ A_w rank inequality. They are not product or SDP constraints on (A_j, B_j) beyond LP. The enumerator identities hold for any rank-K projector, including K=2 qutrit codes, but they add no constraint beyond the Shor–Laflamme/MacWilliams LP in the sense of this paper. The paper's own open problem 1 asks for "sharper linear-programming certificates for the spectral weight of Section 3 ... adapted to ... the Shor–Laflamme constraints," which indicates these are LP-type.

---

## 2. arXiv:2604.16023, Kubischta & Teixeira, "MacWilliams Identities for Intrinsic Quantum Codes"

**Setting.** A group G acts unitarily on V. The error space L(V) decomposes into isotypic sectors W_ξ for conjugation. Codes detect sectors via P E P = c_E P.

**Abstract (quoted):** "When the conjugation representation has multiplicities, this algebra is noncommutative and the enumerators are matrix-valued; positivity and detection are encoded by Loewner-order constraints, making the natural programming bound a semidefinite program. The multiplicity-free specialization recovers the known scalar MacWilliams transform and linear-programming framework."

**Theorem 2 (full SDP, quoted from Sec. III-H).** Given K = dim C, detected set D ⊆ Λ, there exist Hermitian A_ξ, B_ξ ∈ C^{m_ξ × m_ξ} with:
- (140) 0 ⪯ A_ξ for all ξ ∈ Λ
- (141) 0 ⪯ B_ξ for all ξ ∈ Λ
- (142) A_ξ ⪯ K B_ξ for all ξ ∈ Λ
- (143) Σ_ξ Tr A_ξ = K
- (144) Σ_ξ Tr B_ξ = K²
- (145) vec(B) = M vec(A)  (intrinsic MacWilliams transform, M from eq. (100), unitary per Prop. 1)
- (146) A_ξ = K B_ξ for all ξ ∈ D

The paper says: "In fact, one may take A_ξ = A_ξ(P), B_ξ = B_ξ(P)." It also says: "If in addition V is irreducible of dimension N, then A_1 = K²/N and B_1 = K/N." Corollary 2: infeasibility of (140)–(146) certifies non-existence. Lemma 9: detection passes to subcodes, so infeasibility at K_0+1 bounds dimension.

**Multiplicity-free case.** The paper says: "When the conjugation representation is multiplicity-free, ... the intertwiner algebra becomes commutative, the matrix-valued enumerators reduce to scalars, and the semidefinite feasibility problem collapses to a linear program."

**Full qudit Hamming space (Sec. II-F, quoted).** "The quantum Hamming-space case is already contained in Okada's multiplicity-free quantum metric-space framework [10]." The paper decomposes L(V) under the local group U(q)^n into support sectors W_S, and then under the wreath product U(q) ≀ S_n into weight spaces W_w. The weight decomposition is "precisely the usual weight decomposition of the error space L(V)." So for the standard qutrit Hamming space the relevant SDP is scalar and equals an LP.

**Direct answer to item 2 (more than LP over full qutrit Hamming space?).** The paper does not claim any refinement beyond LP for the full qutrit Hamming space, and it says the Hamming case is multiplicity-free. Two observations, which are my own reading and not claims the paper makes:
1. Theorem 2 is stated for any group G. Using the local group U(3)^N instead of the wreath product gives the support-refined sectors W_S. These are irreducible with distinct labels, so the problem stays scalar (an LP) but has 2^N variables. Its symmetrization over S_N is exactly the weight LP, so the refined LP is at least as strong. Whether it is strictly stronger is not addressed in this paper.
2. For real structure, the paper has no discussion of O(3)^N or real codes. Under O(3), L(C³) = 1 ⊕ Sym_0 (dim 5) ⊕ Anti (dim 3), which are distinct irreducibles, so O(3)^N sectors are again multiplicity-free and give an LP. Diagonal O(3) acting on all N qudits does have multiplicities, which would make the problem an SDP. The paper does not analyse either case, so any gain is unverified.

**Qutrit example in the paper.** Sec. IV (non-multiplicity-free, SU(3) (2,2) sector, 27-dim) gives K ≤ 5 for codes detecting the full adjoint component. Appendix B-E gives a multiplicity-free qutrit example Sym³(C³), where "L(V) ≅ (0,0) ⊕ (1,1) ⊕ (2,2) ⊕ (3,3)". That is a permutation-invariant setting, not a general ((N,2,2))_3 code.

**Quote on the Hamming-case comparison (Sec. IV-F):** "The symmetric four-qutrit sector ... has multiplicity-free conjugation representation ... so its enumerator bound is a scalar linear program."

---

## 3. Other arXiv IDs

**arXiv:2608.01011, Shi, Zhang, Zhao, Li, "Complete existence classification of seven-partite AME states."** Constructs AME(7,d) for d ≥ 3 via cyclic quadratic-phase states. It is a state-existence paper. It has no weight-enumerator constraints beyond standard usage, and no quantum-enumerator, LP, shadow or SDP content. Result: AME(7,d) exists iff d ≥ 3. **Not relevant to the enumerator question.**

**arXiv:2608.05781, Bevins & Bidav, "Symmetry-guided constructions of AME states in five open cases."** Gives explicit Hermitian self-dual MDS codes [12,6,7]_25, [18,9,10]_121, [18,9,10]_169 to prove AME(12,5), AME(17,11), AME(18,11), AME(17,13), AME(18,13). The intro mentions "Weight enumerators count codewords by their number of nonzero coordinates, while shadow inequalities impose additional positivity constraints," as background only. It derives no new enumerator constraint. **Not relevant to the enumerator question.**

**arXiv:2507.19018, Guo, Shi, Zhou, Zhao, "Approximate k-uniform states: definition, construction and applications."** This one does contain enumerator content, for approximate codes. Relevant points:
- Shadow inequalities are used for non-existence of approximate AME states. Quote: "we prove that some approximate AME(n, d) states do not exist due to violation of shadow inequalities."
- Unitary enumerators (Rains) for a projector P: "It is already known that K B'_i(P,P) − A'_i(P,P) ≥ 0 for any projector P."
- Theorem 6 (approximate code bound, eq. (59)): "KB'_S(P,P) − A'_S(P,P) ≤ K²(K+1)ε² d_S". Its proof uses a Haar average over codewords v ∈ C.
- Theorem 7 (pure ε-approx. codes): "K²/d_S ≤ A'_S(P,P) ≤ K²/d_S + K²ε²" (63) and "K/d_S ≤ B'_S(P,P) ≤ K² + ε²(1 + (K+1)d_S)/d_S" (64), with the proof writing P_S = (K/d_S)(I_S + P̃_S) and ||P̃_S|| ≤ d_S ε.

These are rank-K purity-type bounds. Exact (ε = 0) versions are K²/d_S ≤ A'_S, which is a purity bound from Tr P_S² ≥ K²/d_S. They use the rank, but they are not SDP or product constraints beyond LP + shadow. Note: the paper's ((n,K,δ))_d setting with d a qudit dimension is general and could be specialised to q=3, but the paper's own results are approximate.

**Search leads (not fetched in the main pass, fetched afterwards; see item 3b below).**
- arXiv:2408.10323 (Angles Munne, Nemec, Huber), "SDP bounds on quantum codes." Fetched. Complete SDP hierarchy for ((n,K,δ)) codes, with the enumerators A_j(Π), B_j(Π) as variables. Quote: "The Knill-Laflamme conditions for a projector Π of rank K ... are nonlinear in Π." Also: "While this machinery is formally dimension-free, we pull this result back to n-qubit systems through the characterization of quasi-Clifford algebras." **Qubit only in the paper.** Recovers a Lovasz bound and the quantum Delsarte bound, and shows non-existence of ((7,1,4))_2. It is the strongest candidate for a rank-2 SDP, but a qutrit version is not in this paper.
- arXiv:2610.37894 (Lai), "Twisted Fourier analysis of quantum weight enumerators." Fetched. Qudit (prime-power d) Fourier framework, a qudit refinement R_η partitioning Weyl labels into 2q−1 classes, and refined MacWilliams and shadow identities. It gives LP tables for qutrit codes: "[[11, 3, 5]]_3 Refined LP", "[[11, 5, 4]]_3 Refined LP". Quote on twists: "the twists yield no additional independent coefficientwise positivity constraints under compatible projections." So the refinement adds identities and LP constraints, not new positivity constraints. This is the closest thing to "refining by a subgroup" for qutrits, and it stays within LP.

---

## 4. Pure-state decomposition / convexity

**arXiv:2610.34399, Thm. 10.1 (rank one, quoted, eq. (108)):** "every rank-one projector satisfies the exact identity D_Q(P_ψ) − δ^pure = q^{−n} Σ_{s=1}^{m} γ_s Σ_{|S|=s} ||ρ_S − I_S/q^s||²_HS, γ_s > 0." This is an identity in marginal purities, valid only for rank one.

**arXiv:2507.19018, the averaging argument (eq. (56)–(58), quoted):** For an operator O and projector P of rank K, averaging over codewords gives
"E_{v∈C} |Tr(O vv†) − Tr(OP)/K|² = (1/K) ... = 2/(K²(K+1)) · (K Tr(OPO†P) − Tr(OP) Tr(O†P))."
Averaging over U_S then yields "K B'_S(P,P) − A'_S(P,P) ≥ 0." This is a pure-state decomposition argument (Haar average over vectors in the range) that re-derives the rank-K inequality B ≥ A/K, the same inequality as Prop. 3.1 of 2610.34399.

**Search (not a fetched source, see caveat):** WebSearch found Rains' quantum weight enumerator papers (quant-ph/9612015, quant-ph/9611001) with the statement that K B_i ≥ A_i and B_d ≥ A_d "by Cauchy–Schwarz." I did not fetch these, so treat them as unverified leads. The same search found no convexity result for enumerators of mixed states or rank-K projectors in the sense of "enumerator of subspace bounded by enumerators of its vectors." Nothing in the five fetched papers gives such an inequality beyond the Cauchy–Schwarz / averaging one above.

**Verdict:** No paper found that bounds the enumerator of a rank-2 projector by the enumerators of pure states in its range. The closest content is the Haar-averaging identity (2507.19018, eq. (56)–(58)) and the B ≥ A Cauchy–Schwarz step (2610.34399, Prop. 3.1), both of which are already in the LP.

---

## Notes on sources and gaps

- Not cross-checked against QUTRIT_SHADOW2.md (not read in this pass).
- Fetched and read: 2610.34399 (47 pages; main sections, enumerator, Thm 5.3, Thm 10.1, Sec. 8 read; appendices E/F only grepped), 2604.16023 (Sec. II-F, III-H, IV-F, App. B-E read; most of the body only grepped), 2608.01011 and 2608.05781 (abstracts and grep only), 2507.19018 (enumerator section read), 2610.37894 (abstract and grep), 2408.10323 (abstract, Sec. 1 grep only).
- Items 1–4 are literature readings only. Nothing was computed.

## BLOCKED: needs user access

None. All five requested arXiv IDs and the two follow-up IDs downloaded and extracted without a paywall. Rains' original papers (quant-ph/9612015, quant-ph/9611001) were surfaced by search only and not fetched.
