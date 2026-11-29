# TRANSFERS25: fidelity bounds for separable operations, singlet fraction, flags, and separable superoperators (Rains, Horodecki, Shor-Smolin-Terhal, Chitambar et al.)

Scope: literature extraction only. No proofs or calculations were done here. Quotations come from fetched text (arXiv PDF via pdftotext, or arXiv HTML where noted). Glyphs were normalised by the extraction, so formula spacing may differ from the typeset original. Journal references marked "(memory)" were not checked against fetched text.

Sources and where they are (all downloads are in the scratchpad, untrusted, not executed):
- Rains, arXiv:quant-ph/9707002v3 ("Entanglement purification via separable superoperators", revised 23 Apr 1998). PDF: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit25/pdf_quant-ph_9707002.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_9707002.txt`.
- Rains, arXiv:quant-ph/0008047v2 ("A semidefinite program for distillable entanglement", 12 Apr 2001). PDF: `.../scratchpad/lit25/pdf_quant-ph_0008047.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_0008047.txt`.
- Horodecki and Horodecki, arXiv:quant-ph/9708015v3 ("Reduction criterion of separability and limits for a class of protocols of entanglement distillation"). PDF: `.../scratchpad/lit25/pdf_quant-ph_9708015.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_9708015.txt`.
- Horodecki, Horodecki, Horodecki, arXiv:quant-ph/9807091v2 ("General teleportation channel, singlet fraction and quasi-distillation"). PDF: `.../scratchpad/lit25/pdf_quant-ph_9807091.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_9807091.txt`.
- Verstraete and Verschelde, arXiv:quant-ph/0303007v1 ("Optimal teleportation with a mixed state of two qubits"). PDF: `.../scratchpad/lit25/pdf_quant-ph_0303007.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_0303007.txt`.
- Shor, Smolin, Terhal, arXiv:quant-ph/0010054v2 ("Nonadditivity of Bipartite Distillable Entanglement follows from Conjecture on Bound Entangled Werner States"). PDF: `.../scratchpad/lit25/pdf_quant-ph_0010054.pdf`; text: `.../scratchpad/lit25/pdf_quant-ph_0010054.txt`.
- Chitambar, Leung, Mancinska, Ozols, Winter, arXiv:1210.4583 ("Everything You Always Wanted to Know About LOCC"). PDF: `.../scratchpad/lit25/pdf_1210.4583.pdf`; text: `.../scratchpad/lit25/pdf_1210.4583.txt`; arXiv HTML (ar5iv): `.../scratchpad/lit25/ar5iv_1210.4583.html`.
- Faisal, arXiv:2611.34921v1 ("Bound Entanglement with Negative Partial Transpose Exists", submitted 25 Nov 2026). Abstract page and PDF: `.../scratchpad/lit25/2611.34921.abs.html`, `.../scratchpad/lit25/pdf_2611.34921.pdf`; text: `.../scratchpad/lit25/pdf_2611.34921.txt`.

Not fetched or not found:
- Rains, "Bound on distillable entanglement", PRA 60, 179 (1999). I believe this is the journal version of quant-ph/9707002, but the arXiv title differs and the fetched text does not state the journal mapping. Treat the mapping as unverified. The arXiv PDF of quant-ph/9707002 is what is quoted below.
- "Shor-Smolin-Terhal flags" as a separate paper: no arXiv paper with "flags" in the title was found. The flag discussion is inside quant-ph/0010054 (the "reversible mixture" argument). Treated below under item 2.
- "Fully entangled fraction under LOCC/SEP": the phrase appears in later arXiv titles (e.g. arXiv:1001.4756, 1006.3502, 0810.0869), which were not read. The original source of the term was not identified. Verstraete-Verschelde (item 1) uses "fidelity F" and "singlet fraction" for the same quantity.

---

## 1. Fidelity and singlet-fraction bounds under separable or PPT operations

### 1a. Rains, quant-ph/9707002 (separable superoperators; separable state images)

Definitions (verbatim, from the fetched text, Sec. "Separable superoperators" and eq. (5)-(6)):
- "a superoperator (more correctly, a completely positive trace-preserving map) A from V to W is a linear transformation from operators on V to operators on W, such that A ⊗ Id(V′) maps density operators on V ⊗ V′ to density operators on W ⊗ V′, for any V′."
- Eq. (5): ρ ↦ Σ_i A_i ρ A_i†; eq. (6): Σ_i A_i† A_i = Id(V).
- "If V = V1 ⊗ V2 and W = W1 ⊗ W2, a separable superoperator is one which has a representation of the form (5), in which each A_i = A_i^(1) ⊗ A_i^(2), with A_i^(j) a linear transformation from V_j to W_j."
- Eq. (13): "P(ρ) = Σ_i (P_i^(1) ⊗ P_i^(2)) ρ (P_i^(1) ⊗ P_i^(2))†."
- Remark (p. 1): "Separable superoperators were implicitly introduced in [3]. There, however, it was implied that the space of separable superoperators is identical to the space of 2-local superoperators, which is certainly not obviously true (and, indeed, can be shown to be false [4]). It is quite possible, therefore, that D*(ρ) is strictly greater than D2(ρ) for some states ρ."

Fidelity and the separable-state bound:
- Definition (eq. (1)): F(ρ) = φ+(V)† ρ φ+(V), with φ+(V) the maximally entangled state of eq. (2). Fidelity of a separable superoperator output: F_P(ρ) is the fidelity of P(ρ).
- Corollary 1 (verbatim): "If ρ is a separable state on W ⊗ W, where W has dimension K, then ρ has fidelity at most 1/K. In particular, for any separable state χ, and any separable superoperator P, F_P(χ) ≤ 1/K."
- Same corollary, proof closing sentence (structural fact): "The second statement follows from the fact that the image of a separable state under a separable superoperator is separable."
- Remark after Corollary 1: "(36) is tight, since a uniformly distributed ensemble of states ψ ⊗ ψ is certainly separable, and is easily shown to have fidelity 1/K".

Bound for depolarised inputs (fidelity-f Werner-type state Δ):
- Theorem 1 (verbatim statement): "Let P be a separable superoperator from V ⊗ V to W ⊗ W, where V is an n-qubit Hilbert space, and W is a K-dimensional Hilbert space. Then for any f ≤ 1/2, F_P(f) = F_P(Δ((4/3)(1 − f))) ≤ 1/K. In particular, D*(f) = 0."
- Theorem 2: "Let f ≥ 1/2. The separably distillable entanglement D*(f) of the depolarizing state Δ(ε) with fidelity f, satisfies the bound D*(f) ≤ 1 − H2(f)."
- Bell-diagonal extension (eq. (47)): D*(χ) ≤ 1 − H2(β0), where β0 is the largest Bell-diagonal eigenvalue, β0 ≥ 1/2.

Relevance to the Σ_t (L_t⊗M_t)^{⊗n} setting: the bound in Corollary 1 is for separable inputs, and its extension to arbitrary inputs is through the eigenvalue comparison in the Bell-diagonal paragraph, not through a Schmidt-rank-2 filter. The paper contains no rank-2 filtering statement. Its key tool for a sum of products is the separable class being closed under composition and containing the 1-local maps (quoted in 1a and in item 3).

### 1b. Rains, quant-ph/0008047 (PPT fidelity as an SDP)

- Definition 1: "FΓ(ρ; K) = max_Ψ F(Ψ(ρ)), where Ψ ranges over all p.p.t. operations from H(V ⊗ W) to H(C^K ⊗ C^K)."
- Theorem 3.1: "For any state ρ and any positive integer K, FΓ(ρ; K) = max Tr(Fρ), where F ranges over Hermitian operators such that 0 ≤ F ≤ 1, −1/K ≤ F^Γ ≤ 1/K."
- Theorem 3.3 (dual): "For any state ρ ∈ H(V ⊗ W) and any positive real number K, FΓ(ρ; K) = min_{D ∈ H(V ⊗ W)} Tr(ρ − D)_+ + (1/K) Tr|D^Γ|."
- Corollary 4.5: "For any K > 0 and any state ρ, min(1, 1/K) ≤ FΓ(ρ; K) ≤ min(1, Tr|ρ^Γ|/K)."
- Theorem 4.7: "For any state ρ, any K > 0, and any trace-preserving superoperator Ψ such that both Ψ and Ψ^Γ are positive, FΓ(Ψ(ρ); K) ≤ FΓ(ρ; K)."
- Lemma 4.1: "For any integer d ≥ 1, and any K > 0, FΓ(Φ(d); K) = min(1, d/K)."
- Hierarchy (eq. (2.15)): "Cε ⊂ C1, C1′ ⊂ C2 ⊂ C$ ⊂ CΓ, with all inclusions strict in general." Here C$ is the separable class, defined as "(P(V ⊗ V′) ⊗ P(W ⊗ W′)) ∩ Op(V ⊗ W, V′ ⊗ W′)".

Relevance: Theorem 3.3 and Corollary 4.5 are stated for an arbitrary state ρ, so they apply to any state a separable operation acts on, including a sum-of-products image. Theorem 4.7 applies to any trace-preserving Ψ with Ψ and Ψ^Γ positive. Rains states that separable operations sit inside C_Γ (eq. (2.15)), so the PPT bound covers them. These are upper bounds on fidelity for the whole PPT class and do not use the structure of the state beyond ρ itself. Rains's remark on Theorem 5.4 says that for d = 2 the linear program "appeared in [7], as an upper bound on the fidelity of separable distillation", where [7] is quant-ph/9707002.

### 1c. Horodecki and Horodecki, quant-ph/9708015 (reduction criterion; separable-operation fidelity)

- Reduction criterion (eq. (9)): "ρ_A ⊗ I − ρ ≥ 0, where ρ_A = Tr_B ρ is a reduction of the state of interest." Dual (eq. (10)): I ⊗ ρ_B − ρ ≥ 0. The criterion is derived from the positive map Λ(σ) = I Tr σ − σ.
- Abstract (verbatim fragment): "We show that any state violating the criterion can be distilled by suitable generalization of the two-qubit protocol which distills any inseparable two-qubit state. Conversely, all the states which can be distilled by such a protocol must violate the criterion."
- Separable-operation fidelity statement (Sec. VI, verbatim fragment): "the tensor product of K pairs of two spin-1/2 Bell diagonal states ⊗ ρ_B, each with fidelity F ≤ 1/2, can not be transformed into a state of N × N system with F′ > 1/N by means of separable superoperators [40,39] which are defined as Λ(ρ) = Σ_i (A_i ⊗ B_i) ρ (A_i ⊗ B_i)†."
- Same passage (verbatim): "if a two spin-1/2 Bell diagonal state ρ_B has F ≤ 1/2 then it is separable state." and "no separable state (in particular the one ⊗ ρ_B constructed from separable states ρ_B) can not be transformed by separable operations into the inseparable state σ_N."

Relevance: this is the n-copy Bell-diagonal version of Rains's Corollary 1, with the target dimension N×N and fidelity threshold 1/N. It is stated for product-of-Bell-diagonal inputs. The paper does not state a sum-over-t bound.

### 1d. Horodecki, Horodecki, Horodecki, quant-ph/9807091 (singlet fraction under trace-preserving LQCC)

- Abstract (verbatim fragment): "We prove a theorem on direct relation between the optimal fidelity f_max of teleportation and the maximal singlet fraction F_max attainable by means of trace-preserving LQCC action (local quantum-classical operations)."
- Theorem (verbatim statement): "Let F_max be the maximal possible fidelity (overlap with the state P+) which can be obtained from a given state ρ by means of trace-preserving LQCC operation. Then the maximal fidelity f_max of teleportation via the state ρ attainable by means of trace-preserving LQCC operations is equal to f_max = (F_max d + 1)/(d + 1)."

Relevance: the paper gives a singlet-fraction-to-teleportation relation for LQCC, not for separable operations. The paper's own statement that singlet fraction is invariant under twirling (line "the singlet fraction is invariant under the twirling procedure") is the reason the bound reduces to Werner-type states.

### 1e. Verstraete and Verschelde, quant-ph/0303007 (fully entangled fraction / fidelity under trace-preserving LOCC)

- Introduction (verbatim): "The maximal fidelity for separable states is indeed given by F = 1/2."
- Theorem 2 (verbatim): "The optimal trace-preserving LOCC protocol maximizing the fidelity of a given state ρ consists of a 1-LOCC protocol where one party applies a state-dependent filter. In case of success, the other party does nothing, and in case of failure, both parties make a pure separable state. The optimal filter and fidelity F* can be found by solving the following convex semidefinite program."
- Verbatim: "Note that for F ≥ 2/3, no LOCC protocol exists that can increase the fidelity for this class of states." The paper gives F*(ρ(F)) = F for F ≥ 2/3 and a different expression for 1/3 ≤ F ≤ 2/3 (the formula was not cleanly extracted; check the PDF before use).
- Remark in the text (verbatim): "for high fidelities, the fidelity is very close to (1 + N)/2 with N the negativity [7] which is an entanglement monotone [18] and can therefore not be increased by LOCC operations." This is a remark, not a theorem.

Relevance: this gives the LOCC optimum for single-copy fidelity. It is one-copy, so it does not bound n-copy states. The statement for F ≤ 1/2 (separable limit) matches Rains's Corollary 1 at K = 2.

---

## 2. Shared randomness and classical flags

### 2a. Rains, quant-ph/0008047 (shared randomness is the convex closure of local operations)

- Verbatim, Sec. 2 after eq. (2.15): "(The class Cε, not discussed in [9], is simply the closure of the class of local operations under convex linear combinations (i.e., shared randomness).)"
- Ordering (eq. (2.15)): Cε ⊂ C1, C1′ ⊂ C2 ⊂ C$ ⊂ CΓ.

Relevance: a sum Σ_t (L_t ⊗ M_t) with a classical index t that is not visible to either party is the Cε-type object, and the paper says its class is the closure of local operations under convex combinations. Rains's theorems (3.3, 4.5, 4.7) are stated for any trace-preserving operation with the PPT property, so they cover shared-randomness mixtures as well.

### 2b. Shor, Smolin, Terhal, quant-ph/0010054 (flagged / labelled mixtures)

- Theorem 1 (verbatim, after eq. (2)): "The density matrix ρ is distillable, i.e. D(ρ) > 0, if and only if there exists an n > 0 such that Tr |ψ2⟩⟨ψ2| (1 ⊗ T)(ρ^⊗n) < 0, where |ψ2⟩ ∈ H_A ⊗ H_B is a state with Schmidt rank 2 and T is matrix transposition in any basis."
  - Note: this is the rank-2 test, the same tool Faisal uses (Theorem 1 of 2611.34921 uses projectors P_A ⊗ P_B of rank two).
- Flag argument (verbatim): "Convexity of D would imply that D(ρ) ≤ ½ D(ρ1 ⊗ (|1⟩⟨1|)_A) + ½ D(ρ2 ⊗ (|2⟩⟨2|)_A) = 0. However, we can show that D(ρ) > 0. To distill the mixture, Alice first measures the label |1⟩ and |2⟩ on many copies of ρ."
- Footnote 15 (verbatim fragment): "This counterexample to the convexity of D does not rely on the fact that we are considering a 'reversible mixture', which can be undone by Alice's measurement."
- Conjecture 1 (verbatim fragment): "It is conjectured that for all λ ≥ 2 the state ρ_W(λ) is undistillable, i.e. D(ρ_W(λ)) = 0", for the Werner states ρ_W(λ) on H3 ⊗ H3 defined in eq. (1).

Relevance: the flag (label) is local to Alice, and the paper shows that a flagged mixture of two states can be distillable even when each component has zero distillable entanglement. So an undistillability criterion for each Σ_t(·) branch does not carry over to the flagged or shared-index mixture automatically. Rains's theorems apply to any state, and a flag is just part of the state, so no separate criterion is stated for flags there. The flagged-state treatment in the SST paper is by distilling the label-separated copies, which is a flag-aware protocol and not a bound.

### 2c. Faisal, arXiv:2611.34921 (for context; quoted from fetched text)

- Context (verbatim fragment): "Convexity fails as well, by an argument of Shor, Smolin, and Terhal" and the flag in the paper's Corollary 2 discussion: "Alice measures the flags and ..." (the flag is a local system in a fixed state).
- Theorem 1, second statement (verbatim): "for every n, every two-qubit state that a separable operation produces from ρ^⊗n with nonzero probability has fidelity at most (1 + √2)/4 < 0.61 with a Bell state."
- Lemma 2 (paraphrase, not quoted): writes ρ^⊗n as the image of one fixed vector under a product of two local maps.

---

## 3. Separable superoperators that are not LOCC; Kraus and Choi forms

### 3a. Chitambar, Leung, Mancinska, Ozols, Winter, arXiv:1210.4583

- Separable operations via Choi (verbatim, Sec. 1): "Separable operations are precisely the class of maps whose Choi matrices are separable, and consequently SEP inherits the relatively well-understood mathematical structure possessed by separable states."
- Definition of SEP instruments (Sec. 2.2, verbatim): "J = (E_1, E_2, ...) ∈ SEP if each E_j is a separable map [VPRK97, Rai97], meaning that the state (I′ ⊗ E_j)[ρ] is separable whenever ρ is separable."
- Choi characterisation (verbatim fragment, Sec. 2.2, citing CDKL01): "E is a separable CP map if and only if Ω^{A1′A1:···:A′_N A_N} is a separable operator with respect to the partition A1′A1 : ··· : A′_N A_N." The Choi matrix is Ω_E = (I ⊗ E)[Φ ⊗ ... ⊗ Φ] with Φ the unnormalised maximally entangled state.
- Hierarchy (eq. (3), verbatim): "LOCC1 ⊊ LOCCr ⊊ LOCCr+1 ⊊ LOCC_N ⊊ LOCC ⊊ SEP ⊊ PPT" for N ≥ 2, r ≥ 2, where the symbol used in the extracted text is the strict-inclusion symbol.
- LOCC vs SEP (verbatim): "Proving that LOCC ≠ SEP is more difficult, but it indeed has been demonstrated in Refs. [BDF+99, KTYI07, CLMO12] for the task of state discrimination, as well as Ref. [CCL11, CCL12] for random distillation."
- PPT vs SEP (verbatim): "the strict inclusion between PPT and SEP follows from the existence of non-separable states that possess a positive partial transpose [Hor97]."
- SLOCC (verbatim): "It was shown in Ref. [DVC00] that every separable CP map has an SLOCC implementation."
- Carathéodory bound (Theorem 2, verbatim fragment): "suppose that J = (E_1, ..., E_m) is an instrument in LOCC_r ... there exists an r-round protocol that implements (E_1, ..., E_m) such that each instrument in round l ∈ [r] consists of no more than m D^{4(r−l+1)} CP maps of the form M(·)M†". This is for LOCC_r, not SEP.

Relevance: the Choi characterisation says a separable superoperator (Σ_t A_t ⊗ B_t) is exactly one whose Choi matrix is separable. Rains (quant-ph/9707002, eq. (13)) uses the same product-Kraus form. The paper's statement that LOCC ⊊ SEP is the reason separable superoperators are a strictly larger class for the bounds in item 1. The paper gives no fidelity bound.

### 3b. Rains, quant-ph/9707002 and quant-ph/0008047 (Kraus/Choi form, for comparison)

- Rains 9707002 eq. (5)-(6) and (13) (quoted in 1a) give the Kraus form Σ_t (A_t^(1) ⊗ A_t^(2)) ρ (...)†.
- Rains 0008047 eq. (2.3)-(2.4): a positive operator C is "separable" if it can be written as C = Σ_i A_i ⊗ B_i with A_i ∈ P(V), B_i ∈ P(W), i.e. C ∈ P(V) ⊗ P(W). Eq. (2.11)-(2.13) give the superoperator-to-operator (Choi) identifications, with Ω(Ψ) defined by Tr(B Ψ(A)) = Tr(Ω(Ψ)(A ⊗ B)).

Relevance: a sum Σ_t L_t ⊗ M_t of completely positive product maps has a Choi operator that is a sum of products of positive operators, hence separable in the sense of Rains eq. (2.3). This last step is my reading of the quoted definitions, not a statement in either paper.

### 3c. Horodecki and Horodecki, quant-ph/9708015 (separable superoperators in product Kraus form)

- Quoted in 1c: separable superoperators are defined there as Λ(ρ) = Σ_i (A_i ⊗ B_i) ρ (A_i ⊗ B_i)†, the same product-Kraus form as Rains eq. (13). The paper gives no LOCC-versus-SEP separation.

---

## Top statements for the Faisal setting (for the caller, not a proof)

1. Rains 9707002, Corollary 1: "If ρ is a separable state on W ⊗ W, where W has dimension K, then ρ has fidelity at most 1/K. In particular, for any separable state χ, and any separable superoperator P, F_P(χ) ≤ 1/K."
2. Rains 0008047, Corollary 4.5: "min(1, 1/K) ≤ FΓ(ρ; K) ≤ min(1, Tr|ρ^Γ|/K)", for any state ρ (applies to any sum-of-products output via the PPT class C_$ ⊂ C_Γ).
3. Horodecki-Horodecki 9708015, Sec. VI: "the tensor product of K pairs of ... Bell diagonal states, each with fidelity F ≤ 1/2, can not be transformed into a state of N × N system with F′ > 1/N by means of separable superoperators."
4. Shor-Smolin-Terhal 0010054, Theorem 1: "ρ is distillable ... if and only if there exists an n > 0 such that Tr|ψ2⟩⟨ψ2|(1 ⊗ T)(ρ^⊗n) < 0, where |ψ2⟩ has Schmidt rank 2," together with the flag example showing that a label-flagged mixture can be distillable though each branch is not.
5. Chitambar et al. 1210.4583, Sec. 2.2: "E is a separable CP map if and only if Ω ... is a separable operator with respect to the partition", and Sec. 2.3: "LOCC ⊊ SEP" with the strictness cited as "Proving that LOCC ≠ SEP is more difficult ... for random distillation."

Open points (not resolved by the fetched text):
- Whether Corollary 1 of Rains (fidelity ≤ 1/K) transfers to a sum Σ_t (L_t⊗M_t)^⊗n with rank-2 filtering: no source states this. Rains's Theorem 1 and the Horodecki n-copy bound are the nearest statements, and both are for separable inputs or Bell-diagonal inputs.
- The Rains PRA 60, 179 mapping and the origin of the term "fully entangled fraction" remain unchecked.
