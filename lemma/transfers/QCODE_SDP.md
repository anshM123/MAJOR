# Literature extraction: SDP / LP / shadow bounds for quantum codes (qudit relevance: N = 9, K = 2, qutrit)

Scope: literature only. No calculations were done. Quotations are verbatim from fetched text (arXiv HTML or ar5iv). Math is paraphrased or referenced by equation number where the extracted text was garbled. All downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit37/` and were not executed.

## Corrections to the brief

- `quant-ph/9610040` is **not** a Rains paper. It is Shor and Laflamme, "Quantum MacWilliams Identities". Its abstract: "This relationship gives rise to a quantum analog of the MacWilliams identities in classical coding theory."
- `quant-ph/9704042` is Rains, "Polynomial invariants of quantum codes". It is the higher-order (degree-k, "k-replica") shadow paper.
- `quant-ph/9611001` is Rains, "Quantum shadow enumerators" (IEEE TIT 45 (1999) 2361-2366).
- The SDP papers (2408.10323, 2603.19901) are **qubit-only**. The main SDP paper says: "While the machinery is formally dimension-free, we restrict it to qubit codes through quasi-Clifford algebras." No qutrit/qudit SDP paper was found.
- Huber-Grassl QMDS bound: the search snippet gave n <= D-2+d-2. The fetched arXiv abstract for 1907.07733 gives **n <= D^2 + d - 2** ("the length $n$ of all QMDS codes with local dimension $D$ and distance $d \geq 3$ is bounded by $n \leq D^2 + d - 2$"). Use the fetched value.
- The Eltschka-Huber-Gühne sector-length paper was **not found** by search. The closest hits are Eltschka-Siewert (arXiv:1908.04220) and Wyderka-Gühne (arXiv:1905.06928). Huber's AME shadow paper (arXiv:1708.06298) was verified by fetch, and its author list includes Eltschka, Siewert, Gühne and Huber.

---

## 1. SDP bounds for quantum codes

### 1a. Anglès Munné, Nemec, Huber, "SDP bounds on quantum codes", arXiv:2408.10323 (v2 fetched)

Fetched from `https://arxiv.org/html/2408.10323v2`, saved as `arxiv_2408.10323v2.html` / `.txt`.

Abstract (verbatim):
- "This paper provides a semidefinite programming hierarchy based on state polynomial optimization to determine the existence of quantum codes with given parameters."
- "The hierarchy is complete, in the sense that a ((n,K,δ))_2 code exists if and only if every level of the hierarchy is feasible."
- "It is not limited to stabilizer codes and thus is applicable generally."
- "While the machinery is formally dimension-free, we restrict it to qubit codes through quasi-Clifford algebras."
- "first, from an intermediate level a Lovász bound for self-dual quantum codes is recovered."
- "Second, a symmetrization of a minor variation of this Lovász bound recovers the quantum Delsarte bound."
- "Third, a symmetry reduction using the Terwilliger algebra leads to semidefinite programming bounds of size O(n^4)."
- "...show that ((8,9,3))_2 and ((10,5,4))_2 codes do not exist."

Main SDP (Section 5.7, Eq. (72)), in words:
- Variables: a real PSD moment matrix Γ indexed by Pauli strings E_a, with Γ_ab = <E_a†><E_b><E_a E_b†>. Matrix size N = 4^n - 1 plus identity row.
- Constraints: Γ_00 = 1; Γ_ab = Γ_cd when the relevant triple of operators matches up to permutation; Γ_ab = 0 if E_a†E_b + E_b E_a† = 0 (anticommuting pairs).
- Projector constraints (Eq. (66)-(68)), quoted from the text: "∑_b Γ_ab = (2^n/K) Γ_aa". This "implies the first and second conditions ... which corresponds to the projector constraint of degree two, tr(ρ²)=1/K, and three, tr(ρ³)=1/K²".
- Knill-Laflamme / LP constraints (Eq. (69), (72)) with equality for 0 < j < δ.
- Extra constraints (Section 5.7, items (1)-(3)): shadow inequalities (Eq. (73)); stabilizer-only constraints (Eq. (70), (74)); pure-code constraints (Eq. (75)).
- Corollary 8: "If a ((n,K,δ))_2 quantum code exists, then the SDP in Eq. (72) is feasible."

Terwilliger reduction (Section 6, 8.4, Theorem 22):
- "If a ((n,K,d))_2 quantum code exists, then the following semidefinite program is feasible" (variables x^{t,p}_{i,j}, block-diagonal PSD constraints (145)-(146)).
- Theorem 22 remark, verbatim: "Furthermore, it is at least as strong as the linear programming bounds from Eq. (19) without the shadow inequalities."
- The symmetry used is Aut_0(4,n) for the **quaternary** Hamming scheme (index set for Pauli letters over F_4). Section 6.2 is titled "Nonbinary Terwilliger algebra" and is the qubit (4-ary) case.

Results (Section 9):
- Lovász bound refutes ((7,1,4))_2 (alternative proof, Section 9.1).
- "As a consequence, codes with parameters ((8,9,3))_2 and ((10,5,4))_2 do not exist." Infeasibility certificates: https://github.com/ganglesmunne/SDP_bounds_for_quantum_codes (as stated in the paper).
- Section 10 also says: "to our knowledge the latter two bounds are new."

Discussion, open questions (Section 10), verbatim:
- "Can one extend the Lovász and Delsarte bounds for self-dual quantum codes to codes with K > 1 ? This can possibly achieved by purification of the code with a reference system."
- "The shadow bounds provide powerful constraints, e.g., these alone refute the existence of a ((4,1,3))_2 code. Is there a formulation of the generalized shadow bounds that can be useful as part of an SDP hierarchy?"
- "Does our main SDP relaxation imply the shadow bounds? If not, are they included at some finite level of the hieararchy?" [sic, typo in source]
- "Can our SDP bounds be strengthened using the techniques developed by Laurent, the split Terwilliger algebra, or by 4-point bounds?"

Relevance to our N = 9 LP failure: the paper states that its symmetry-reduced SDP is "at least as strong as the linear programming bounds ... without the shadow inequalities", and that adding shadow constraints to the SDP is a separate step. This is consistent with the need for a stronger, shadow-plus-higher-moment condition. It does **not** cover qutrits.

### 1b. Anglès Munné, Huber, "SDP bounds on quantum codes: rational certificates", arXiv:2603.19901 (v1, March 2026, fetched)

Fetched from `https://arxiv.org/html/2603.19901`. Sections: 2 LP bounds, 3 SDP (3.1 Main SDP, 3.2 Lovász SDP for self-dual, 3.3 Symmetry-reduced SDP), 4 code bounds, A Terwilliger factors, B dual programs.
- Abstract/intro point: the paper addresses rigorous certificates, since floating-point solutions do not give rigorous non-existence proofs.
- Its Eq. (31) is said to differ from the original "Ref. [24, Theorem 22]" by dropping the normalization constraint sum gamma x = 2^n/K. Text verbatim: "In contrast to the original formulation in Ref. [24, Theorem 22], Eq. (31) does not include the constraint ..."
- Qudit mentions: none (grep for "qudit", "qutrit", "ternary" returned nothing).
- Shadow constraints: the paper says Eq. (31) "corresponds to an intermediate level of a complete hierarchy presented in Ref. [24, Theorem 7]".

### 1c. Classical SDP / Terwilliger ancestry (cited in 2408.10323)

- Schrijver (classical, binary Terwilliger): cited as [69]; Gijswijt, Mittelmann, Schrijver and Gijswijt, Schrijver, Tanaka (nonbinary Terwilliger) cited as [23], [24], [25].
- Paper text: "We use the technique developed by Schrijver [69] and Gijswijt et al. [23]".
- Paper text: "Then it can be block-diagonalized with the Terwilliger algebra of the Hamming association scheme."
- Section 6.2 is the nonbinary (4-ary) version. The qudit Terwilliger algebra for Z_3 Weyl operators has not been written down in the sources I fetched.

### 1d. "quantum Lovász theta" for qudits

- No qudit or qutrit quantum Lovász-theta paper found. The only Lovász bound in the literature found is for qubit self-dual codes (2408.10323 Sec. 5.8; Corollary 10: "If a pure ((n,1,δ))_2 code exists, then 2^n ≤ 1 + ϑ(G')").
- Quote from 2408.10323 Section 5.8: "Recall that a quantum code with K=1 is called self-dual. By definition, such code is pure and we can apply the conditions of the previous section."
- Search-only hit (not fetched): Lai, Tseng, Yu, arXiv:2311.07111, SDP bounds for entanglement-assisted codeword stabilized codes (qubit).

---

## 2. Rains' quantum LP and shadow inequalities; Shor-Laflamme enumerators

### 2a. Rains, "Quantum shadow enumerators", quant-ph/9611001 (fetched via ar5iv)

Saved as `ar5iv_quant-ph_9611001.html` / `.txt`.

Abstract/intro (verbatim fragments):
- "introducing another enumerator, based on the classical theory of shadow"
- "...among all quantum codes. We also use the shadow machinery to extend a..."
- "...obtaining as a consequence that any code of length n can..."

Setup:
- Projector P onto ((n,K,d)). Enumerators A_d(M1,M2) = Σ_{E: wt(E)=d} Tr(E M1) Tr(E M2) and B_d(M1,M2) = Σ_{E: wt(E)=d} Tr(E M1 E M2). A(x,y) = Σ_d A_d x^{n-d} y^d, B(x,y) likewise.

Theorem 1 (Duality), verbatim statement: "B(x,y) = A((x+3y)/2, (x-y)/2), A(x,y) = B((x+3y)/2, (x-y)/2)."

Theorem 2 (Bounds), verbatim: "Let P be the orthogonal projection onto a ((n,K,d))."
- Conditions (from the extracted math): A_0(P)=K, A_i(P) >= 0 for 0<=i<=n, B_0(P)=K^2, K B_i(P) - A_i(P) = 0 for 0<=i<d, K B_i(P) - A_i(P) >= 0 for d<=i<=n.
- Note normalization: here A_0(P) = K, whereas 2408.10323 uses A_0 = K^2. The brief's normalization (B_j = ½ Σ ||ΠEΠ||_F^2) needs to be matched to one of these conventions. Not done here.

Theorem 3, verbatim: "Let M1 and M2 be any positive semi-definite Hermitian operators on V. Then B_d(M1,M2) >= 0 for 0 <= d <= n."

Shadow enumerator (Eq. (3.x), text): "The shadow enumerator for general codes." The shadow of an additive code is defined via "the set of all E ∈ E" with ⟨E,E'⟩ ≡ wt(E') (mod 2). Theorem 4 gives S(x,y) = A(x+3y/2, (y-x)/2) form (also Eq. (17)-(18) of 2408.10323).

Theorem 8 (shadow for general codes, verbatim section header "Theorem 8"): S_d(M,N) >= 0 "for 0 <= d <= n" (text: "Then for 0 <= d <= n, S_d(M,N) >= 0. This follows immediately from theorem 6 and theorem 3.")

Theorem 10 (LP bound for general QECCs), verbatim lead-in: "If a ((n,K,d)) exists, then there is a solution to the following set of linear equations and inequalities:"
- A_0 = K^2, A_i >= 0, B_i = 2^{-n} Σ_r P_i(r,n) A_r, A_i = K B_i (0<=i<d), A_i <= K B_i (d<=i<=n), S_i = 2^{-n} Σ_r (-1)^r P_i(r,n) A_r, S_i >= 0.
- Krawtchouk polynomial (text): P_i(x,n) = Σ_{0<=s<=i} (-1)^s 3^{i-s} C(x,s) C(n-x, i-s).

Remark (verbatim): "For pure codes, the additional constraint that A_i = 0 ..." (A_i = 0 for 0 < i < d).

Theorem 11 (odd/even codes, shadow theory): "Let C be an odd code, and let C_0 be..." with A_d(C_0) = 4A_d(C) for even d, 0 for odd d, and B_d(C_0) = 2(B_d(C) + S_d(C)). (Eq. (296) in extraction.)

Shadow constraint for K=1 (verbatim from 2408.10323 quoting Rains Thm 12): "If K = 1 and n − j is odd then S_j(Π) = 0."

Rains' n/6 consequence (paraphrase from the arXiv listing/search snippet, not a verbatim quote from the fetched text): any code of length n can correct at most floor((n+1)/6) errors. The fetched ar5iv text was not checked for this statement.

### 2b. Shor-Laflamme / Knill-Laflamme enumerator identity used by 2408.10323

Theorem 1 of 2408.10323 (quoted from [59, Theorem 17]): "A projector Π of rank K on n qubits corresponds to a quantum code of distance δ, if and only if K B_j(Π) = A_j(Π) for 0 ≤ j < δ."

Relation (Eq. (14)): B(x,y) = A((x+3y)/2, (x-y)/2). Eq. (15): B_j(Π) = 2^{-n} Σ_i K_j(i;n) A_i(Π), with quaternary Krawtchouk K_j(i;n) = Σ_α (-1)^α 3^{j-α} C(i,α) C(n-i, j-α) (Eq. (16)). Eq. (18): S_j(Π) = 2^{-n} Σ_i (-1)^i K_j(i;n) A_i(Π).

Qudit version (Huber, Eltschka, Siewert, Gühne, arXiv:1708.06298, Theorem 4 / Eq. (76)-(79)): for D-level systems, B_i = D^{-n} Σ_k K̃_i(k;n,1,D^2-1) A_k and S_i = D^{-n} Σ_k (-1)^k K̃_i(k;n,D-1,D+1) A_k. The Krawtchouk-like polynomial K̃ is defined by (quoted): "which are the coefficients of (γx+δy)^{n−k}(x−y)^k". For D=2 it reduces to the qubit Rains LP. **This is the qudit LP needed for qutrits (D = 3).**

Shadow enumerator for qudits (Eq. (37), 1708.06298): S_MN(x,y) = A_MN( ((D-1)x+(D+1)y)/D, (y-x)/D ). For D=2 this is Rains' transform.

### 2c. Rains, "Polynomial invariants of quantum codes", quant-ph/9704042 (fetched via ar5iv)

Abstract (verbatim):
- "We show that the space of degree k invariants of a code of length n is spanned by a set of basic invariants in one-to-one correspondence with S_k^n."
- "We then present a number of equations and inequalities in these invariants; in particular, we give a higher-order generalization of the shadow enumerator of a code, and prove that its coefficients are nonnegative."
- "We also prove that the quartic invariants of a ((4,4,2)) are uniquely determined..."

Generalized shadow, Theorem 3 (verbatim lead-in): "Let V = V_1 ⊗ V_2 ⊗ ⋯ ⊗ V_n, where V_1 through V_n are Hilbert spaces. Let T be any subset of {1,2,…n}, and let M_1, M_2, … M_k be positive semi-definite Hermitian operators on V. Then for any Hermitian idempotent λ in the group algebra of S_k^n, ∑_{π ∈ S_k^n} λ(π) A'_π(M_1,...,M_k) ≥ 0."

Proof sketch (verbatim): "The given expression is multilinear in the M_i; consequently, it suffices to consider the case in which each M_i has rank one."

Relevance: with k = 3 this is a three-replica (degree-3 invariant) nonnegativity family. Combined with a projector, it gives constraints on triple correlators tr(ΠEΠEΠE) type quantities. This is the most direct existing "three-replica" strengthening found in the literature. It is a Rains-type inequality, not an SDP, and it is stated for general local dimension V_i.

Theorem 6 (quartic invariants of ((4,4,2))): "The local quartic invariants of a ((4,4,2)) are uniquely determined."

Shadow quoted as an open-style remark: "it seems clear that..." (end of paper) - a higher-order analogue "still nonnegative" is mentioned as possible.

### 2d. Shor-Laflamme, "Quantum MacWilliams identities", quant-ph/9610040 (fetched via ar5iv)

Abstract (verbatim): "We derive a relationship between two different notions of fidelity (entanglement fidelity and average fidelity) for a completely depolarizing quantum channel. This relationship gives rise to a quantum analog of the MacWilliams identities in classical coding theory. These identities relate the weight enumerator of a code to the one of its dual and, with linear programming techniques, provided a powerful tool to investigate the possible existence of codes."

---

## 3. Enumerators, qutrits, uniform / AME states

### 3a. Huber, Eltschka, Siewert, Gühne, "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity", arXiv:1708.06298 (fetched)

Saved as `arxiv_1708.06298.html` / `.txt`.

Abstract (verbatim): "With the help of the weight enumerator machinery known from quantum error correction and the generalized shadow inequalities, we obtain new bounds on the existence of AME states in dimensions larger than two."
- "...we consider AME states whose subsystems have different local dimensions, and present an example for a 2 × 3 × 3 × 3 system that shows maximal entanglement across every bipartition."

Results (verbatim from intro): "We conclude, that additionally to the known non-existence bounds, three-level AME states of n = 8, 12, 13, 14, 16, 17, 19, 21, 23, four-level AME states of n = 12, 16, 20, 24, 25, 26, 28, 29, 30, 33, 37, 39, and five-level AME states of n = 28, 32, 36, 40, 44, 48 parties do not exist."

Qutrit-specific text (verbatim): "For 3 ≤ D ≤ 5, we found 27 instances where the shadow enumerator poses a stronger constraint than the bound from Scott."

Qutrit mixed-dimensional: "Using the shadow inequality, it can be seen that AME states in systems having the local dimensions 2×2×2×3 and 2×2×3×3 are not allowed."

Theorem 4 (qudit LP bound): verbatim lead-in "If a ((n,K,d))_D exists, then there is a solution to the following set of linear equations and inequalities", with pure-code strengthening "KB_i = A_i = 0 (i < d)" (Eq. (80)).

Krawtchouk-like K̃ (Eq. (76), verbatim): "which are the coefficients of (γx+δy)^{n−k}(x−y)^k."

Theorem 3 (Rains, qudit form), with attribution: "See Theorem 8 in Ref. [17] and Theorem 13.5.1 on p. 383 in Ref. [22] for D = 2." Also: "Also Sec. V in Ref. [16] states this result, but contains a sign error in the second argument of A_C." Shadow formula Eq. (37) as above. Note the attribution warning on the sign convention.

Parameter note for our problem: the paper's AME results are for n-party states with local dim D. The "1-uniform" statement is exactly the AME condition for n = 2k with k-body marginals maximally mixed; the 2-dim qutrit code with 1-uniform range is not directly treated.

### 3b. Huber, Grassl, "Quantum Codes of Maximal Distance and Highly Entangled Subspaces", arXiv:1907.07733 (fetched abstract)

Abstract (verbatim): "We present new bounds on the existence of general quantum maximum distance separable codes (QMDS): the length n of all QMDS codes with local dimension D and distance d ≥ 3 is bounded by n ≤ D^2 + d - 2. We obtain their weight distribution and present additional bounds that arise from Rains' shadow inequalities. ... As the existence of QMDS codes is linked to that of highly entangled subspaces (in which every vector has uniform r-body marginals) of maximal dimension, our methods directly carry over to address questions in multipartite entanglement."

This is the most direct literature link between "uniform subspaces" (our 1-uniform rank-2 range) and shadow bounds for qudits. The fetched arXiv abstract is the authoritative text; the search snippet with D-2+d-2 was wrong.

### 3c. Qudit LP for ((n,K,d))_D: 1708.06298 Theorem 4 and 1907.07733 (above). No dedicated ((N,2,2))_3 enumerator paper was found.

### 3d. Search-only hits (not fetched, cited as leads)

- Eltschka, Siewert, arXiv:1908.04220, "Maximum N-body correlations do not in general imply genuine multipartite entanglement" (sector lengths; search snippet).
- Wyderka, Gühne, arXiv:1905.06928, "Characterizing quantum states via sector lengths" (search snippet; sector-length bounds for qubits).
- Eltschka, Huber, Gühne, Siewert, Phys. Rev. A 98, 052317 (2018): cited in 1905.06928's reference list per search snippet; its arXiv ID and text were not retrieved.
- arXiv:2502.14165, "A Quantum Analog of Delsarte's Linear Programming Bounds" (search snippet; d = 2 case of quantum Delsarte in a metric-space setting; not fetched).

---

## 4. Huber-Grassl / Eltschka-Huber-Gühne connections; higher-moment hierarchies

- **Moment hierarchy / state polynomial optimization**: 2408.10323 Section 3 and Theorem 7 ("a complete hierarchy"). Relaxation levels are indexed by state monomials <E_a†>E_a. The Huber-style "three-replica" object is the triple product <E_a†><E_b><E_aE_b†> (Eq. (57)) and the degree-3 projector constraint tr(ρ³) = 1/K² (Eq. (66)).
- **Purities and sector lengths**: 2408.10323 Section 10: "With small modifications, the hierarchy also lower bounds the average purities of n-qubit states, such as found in the Meyer-Wallach, potential of multipartite entanglement, and concentratable entangled measures." Also: "We note that our hierarchy also applies to the existence of absolutely maximally entangled and m-uniform states, these corresponding to self-dual codes." This is directly relevant to 1-uniform subspaces, but stated for qubits.
- **Open direction** (2408.10323 Section 10, verbatim): "Can our SDP bounds be strengthened using the techniques developed by Laurent, the split Terwilliger algebra, or by 4-point bounds?" The split Terwilliger reference is classical (Schrijver-type, arXiv:2203.06568, search snippet).

---

## Summary of what is and is not in the literature for our N = 9, qutrit, K = 2 problem

- Qutrit (D = 3) LP with shadow: available (Huber et al. 1708.06298, Thm. 4, Eq. (76)-(79)), but not used for ((N,2,2))_3 specifically.
- Qutrit SDP hierarchy / Terwilliger / quantum Lovász: **not found**. The SDP work is qubit-only, uses quasi-Clifford algebras, and the symmetry group is the 4-ary Hamming one.
- Higher-order shadow (degree k, k-replica): Rains 9704042 Thm. 3 (general local dimension, any k, Hermitian idempotent λ in group algebra of S_k^n). This is the closest published "three-replica" constraint.
- Uniform subspaces: 1907.07733 (QMDS / highly entangled subspaces, qudit, shadow bounds).

## Natural three-replica strengthening for N = 9 (suggestion, not from a source)

The natural candidate from these sources is **Rains' k = 3 generalized shadow (quant-ph/9704042, Thm. 3)**, applied with M_1 = M_2 = M_3 = Π (or with the rank-one decomposition) and λ a Hermitian idempotent in the group algebra of S_3^N. This gives degree-3 positivity constraints on triple sums of the form Σ_π λ(π) A'_π(Π,Π,Π), which is the qudit/three-copy analogue of the degree-2 shadow in quant-ph/9611001 Thm. 8. It can be added to the LP on top of the qudit Krawtchouk LP of 1708.06298 Thm. 4. Adding it inside the Munné-Nemec-Huber SDP (2408.10323, Sec. 5.7 item (1), Eq. (73)) would also need the qutrit analogue of the commutation structure (ω_ab, Z_3 Weyl phases), which is not in any fetched source.

Caveat: none of the fetched sources proves that a three-replica strengthening suffices at N = 9. This is a literature pointer only.

## Files saved (scratchpad lit37, not executed)

- `arxiv_2408.10323v2.html`, `arxiv_2408.10323v2.txt`
- `arxiv_2603.19901.html`, `arxiv_2603.19901.txt`
- `ar5iv_quant-ph_9611001.html`, `ar5iv_quant-ph_9611001.txt`
- `ar5iv_quant-ph_9610040.html`, `ar5iv_quant-ph_9610040.txt`
- `ar5iv_quant-ph_9704042.html`, `ar5iv_quant-ph_9704042.txt`
- `arxiv_1708.06298.html`, `arxiv_1708.06298.txt`
- `arxiv_1907.07733.html` (abstract only)
