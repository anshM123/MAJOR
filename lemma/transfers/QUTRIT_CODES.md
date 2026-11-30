# Literature extraction: qutrit distance-2 codes ((N,2,2))_3 and 1-uniform subspaces

Scope: facts only, no calculations. Quotes are verbatim from the fetched PDF text (pdftotext, hyphenation at line breaks removed where noted). Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit39/` (untrusted, not executed).

## Source-identity corrections

- The user cited "Rains, Nonbinary quantum codes" as quant-ph/9703001. That ID is **not** Rains. quant-ph/9703001 is L. Vaidman, "On the validity of the Aharonov-Bergmann-Lebowitz rule". Rains' "Nonbinary Quantum Codes" is **quant-ph/9703048** (checked: `NONBINARY QUANTUM CODES, Eric M. Rains, arXiv:quant-ph/9703048v1 25 Mar 1997`).
- Ketkar et al. is quant-ph/0508070, "Nonbinary Stabilizer Codes over Finite Fields" (confirmed).
- Huber–Grassl is arXiv:1907.07733, "Quantum Codes of Maximal Distance and Highly Entangled Subspaces" (confirmed; published in Quantum, 2020).
- Goyeneche–Życzkowski is arXiv:1404.3586, Phys. Rev. A 90, 022316 (2014) (confirmed).

## 1. Tables and databases

### codetables.de (Grassl)
- Not extracted. The site is a frameset. Navigation: "QECC" → `QECC/index.html` ("Bounds on [[n,k,d]]"); "EAQECC" → `https://eaqecc.codetables.de/`.
- `QECC/index.html` offers "q=3" as a selectable local dimension, but the fetched text shows no table links and "The 'Complete tables' and 'Tables' sections appear blank in the captured text." Table entries are query-driven and were not retrievable.
- **Result: no verified entry for ((N,2,2))_3 or ((N,K,2))_3.** See BLOCKED.

### Huber–Grassl, arXiv:1907.07733 (full PDF read)
- Table 1 "Some known QMDS constructions when q = p^β". Row "trivial [30, Thm. 12]": `[[n, n − 2, 2]]_D`, condition "n even and (D odd or a multiple of 4)". Caption: "Apart from the trival QMDS codes with d = 2, all codes are stabilizer codes."
- Text: "There are also some examples of non-stabilizer (also called non-additive) QMDS codes, in particular codes of distance two [58, Thm. 7]."
- Table 2 "Upper and lower bounds for the highest distance in QMDS families of local dimension D = 3" (n+k values 8–28 with lower/upper distances). Text: "In the case of qutrits, only seven QMDS families exist; for five of these, the optimal parent code has already been found (see Table 2)."
- Theorem 10 (Maximal length of QMDS codes) is stated for distance d ≥ 3 only. Abstract: "the length n of all QMDS codes with local dimension D and distance d ≥ 3 is bounded by n ≤ D² + d − 2."
- Text: "From the bound in Theorem 10 it is seen that QMDS codes with distance d ≥ 3 can only exist if n + k ≤ 6 for qubits, n + k ≤ 16 for qutrits, ..."
- **Gap:** nothing on distance 2 with odd n for D = 3 beyond the trivial row above.

### Ketkar–Klappenecker–Kumar–Sarvepalli, quant-ph/0508070 (full text grep)
- Convention: "An ((n, q^k, d))_q code is also called an [[n, k, d]]_q code. We remark that some authors are more restrictive and use the bracket notation just to stabilizer codes."
- Hence K = 2 is not of the form q^k for q = 3, so ((N,2,2))_3 is non-stabilizer by construction.
- Shor–Laflamme definition (Sec. 5): "The Shor-Laflamme weight enumerators of an arbitrary ((n, K))_q quantum code Q with orthogonal projector P are defined by ... A_i^sl = (1/K²) Σ_{wt(E)=i} Tr(E†P) Tr(EP)." (Note: the 1/K² normalization.)
- No table of qutrit distance-2 codes found in this paper.

### Rains, quant-ph/9703048 "Nonbinary Quantum Codes" (full text grep)
- Theorem 2 (quantum Singleton bound): "Let C be a ((n, K, d))_α with K > 1. ... K ≤ α^{n−2d+2}. If equality holds, then C is pure to weight n − d + 2."
- Text: "Two fairly trivial examples of quantum MDS codes are trivial codes ... and certain codes of distance 2 (with some restrictions on n; for instance, over a binary alphabet, n must be even)."
- Text: "We will also see below that a ((5, α, 3))_α and a ((6, 1, 4))_α exist over all alphabets."
- No qutrit distance-2 table.

### Rains, quant-ph/9704043 "Quantum Codes of Minimum Distance Two" (qubit; full text read)
- Abstract: "We first compute the linear programming bound on the dimension of such a code, then show that this bound can only be attained when the code either is of even length, or is of length 3 or 5."
- Theorem 1: "Let Q be a ((2m, K, 2)) ... Then K ≤ 4^{m−1}. ... for all m ≥ 1, there exists an ((2m, 4^{m−1}, 2))." (Superscript exponents lost in extraction; read as 4^{m−1}.)
- Theorem 2 (odd length, LP): "Let Q be a ((2m + 1, K, 2)) ... K ≤ 4^{m−1}(2 − 1/m)." (Exponent reconstructed from extraction "4m−1"; verify against the arXiv abstract page.)
- Theorem 7: "For all even m ≥ 3, there exists a nonadditive ((2m, 4^{m−1}, 2))."
- Qubit analogue only. Not a qutrit result.

## 2. Weight enumerators and explicit families

### Goyeneche–Życzkowski, arXiv:1404.3586 (full text read)
- Definition (abstract): "A pure quantum state of N subsystems with d levels each is called k-multipartite maximally entangled state, written k-uniform, if all its reductions to k qudits are maximally mixed."
- Appendix B, "k-uniform states for d-level subsystems": "Interestingly, a 2-uniform state of 4 qutrits exists whereas there is no 2-uniform state of 4 qubits. From OA(16,5,4,2) we get the 2-uniform state of 5 ququarts, related to the Reed–Solomon code of length 5." Also "From OA(9,4,3,2) we have the 2-uniform of 4 qutrits."
- Text: "k-uniform states cannot be symmetric for k ≥ 2" (symmetric states are k-uniform only for k ≤ 1, ref [20]).
- Appendix A gives explicit 2-uniform states for N = 6, ..., 15 (qubits, per the text "Appendix A for N = 6, . . . , 15").
- **Gap:** no weight enumerator for a 2-dim qutrit subspace; no 1-uniform odd-N statement.

### Antipin, arXiv:2301.03120 "On generating r-uniform subspaces with the isometric mapping method" (full text read)
- Proposition 4 (text partly garbled by extraction): "1. For 2 < d ⩽ 8 there exists a 2-uniform subspace of [heterogeneous factor] with dimension 2 for any N ⩾ 6. 2. For d > 8 there exists a 2-uniform subspace of [...] with dimension 2 for any N ⩾ 5. 3. for d > 2 and p ⩾ 2 there exists a 2-uniform subspace of C² ⊗ C^d ⊗N with dimension ⌊p/2⌋ for any ..."
- Abstract: "constructions of 2-, 3-, 4-, 5-uniform subspaces."
- These are **2-uniform** and involve a heterogeneous factor C²; not 1-uniform ((N,2,2))_3 subspaces. Flagged as partly relevant only.
- Example text: "...a 4-qutrit 2-uniform state ..." (compositional construction).

### Qutrit stabilizer families (Z_3 repetition, GHZ, [[N,1,2]]_3)
- Not extracted from a fetched source in this run. Huber–Grassl Table 1 covers only QMDS-level trivial codes: [[n, n−2, 2]]_D for n even, D odd (general D). For D = 3 this gives even n only.

## 3. Classification results

- **Not found** for ((N,2,2))_3 classification or enumerator realizability.
- Huber–Grassl (Sec. on QMDS, quoted above): "It is indeed intriguing that hitherto no genuine 'quantum' constructions have been found that surpass their classical counterparts for these types of codes." And: "Research Problem. Is every quantum maximum distance separable code related to a classical MDS code?"
- Rains (qubit, quant-ph/9704043): LP bound for distance-2 codes is attained only for even length or length 3, 5. This is the closest published statement about LP tightness for odd length, but for qubits.
- No source found on whether the LP bound is tight for qutrit distance-2 codes.

## 4. Maximally mixed marginal / uniform subspaces

- Huber–Grassl: "highly entangled subspaces (in which every vector has uniform r-body marginals)." (abstract)
- Huber–Grassl equivalence (from search snippet of 1907.07733, not verified in full text): a pure ((n,K,d))_D code and a (d−1)-uniform subspace of dimension K are equivalent objects. The PDF was read; the equivalence statement was not located by grep. **Treat as unverified.**
- Demianowicz–Vogt–Augusiak, arXiv:2312.08474 "Completely entangled subspaces of entanglement depth k": a different notion (entanglement depth). Not the k-uniform property. Not used.
- Shi, Li, Chen et al.: search found Phys. Rev. A 104, 032601 (2021) (DOI 10.1103/PhysRevA.104.032601) on k-uniform quantum information masking. The APS full text returned HTTP 401; content not verified. **Listed as BLOCKED.**
- Snippet only (not verified): maximal dimension of completely entangled bipartite subspaces is (d_A − 1)(d_B − 1) (Parthasarathy, Bhat); a 2025 source attributes this. Not checked in primary text.

## Findings relevant to the question (short)

1. Huber–Grassl Table 1 trivial family: [[n,n−2,2]]_D exists for n even and (D odd or multiple of 4). For D = 3 this covers even n only. No odd-N distance-2 qutrit family is listed in the fetched text.
2. Huber–Grassl Thm 10 bound is for d ≥ 3 only; it gives no distance-2 constraint.
3. Rains qubit LP: distance-2 LP bound attained only for even length or length 3, 5 (qubit analogue; motivates odd-N question).
4. Goyeneche–Życzkowski: 2-uniform qutrit states exist (4 qutrits from OA(9,4,3,2)); no 1-uniform odd-N dimension-2 statement.

## BLOCKED: needs user access

1. **codetables.de qudit / q=3 quantum code tables** (query-driven; QECC section `https://codetables.de/QECC/index.html`). Fetched page shows q=3 option but no entries. Title: Bounds on [[n,k,d]]_q (Grassl). Access needed to query ((n,K,2))_3 entries.
2. **Rains, "Nonbinary Quantum Codes"** is quant-ph/9703048 (fetched). The user-supplied ID quant-ph/9703001 is a different paper; no action needed unless the user wants the user-supplied link checked.
3. **Shi, Li, Chen et al., k-uniform quantum information masking**, Phys. Rev. A 104, 032601 (2021), DOI 10.1103/PhysRevA.104.032601, URL `https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevA.104.032601/fulltext`. HTTP 401 (APS paywall). Needs user access.
4. **Huber–Grassl, published version** in Quantum 4, 284 (2020), `https://quantum-journal.org/papers/q-2020-06-18-284/`. Read via arXiv preprint; published version not checked. Not a blocker.
5. **Ketkar et al. full tables / Rains "Quantum codes of distance 2" qutrit extensions:** none found in fetched text; no paywall encountered.
6. **Alsina, Razavi et al.** (k-uniform/entanglement subspace papers): not searched in this run.

## Not done / gaps
- Explicit weight enumerators for qutrit repetition, GHZ, or [[N,1,2]]_3 families: not extracted.
- Classification of ((N,2,2))_3 codes for small N: no source found.
- LP tightness for qutrit distance 2 with 5^{-j} weights: no source found.
- The search tool gave snippets for several papers that were not verified against primary text (Antipin Thm., Huber–Grassl equivalence, bipartite maximal dimension).
