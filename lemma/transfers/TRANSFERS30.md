# TRANSFERS30: 2x2 block positivity, 2-positivity, Schmidt-rank-2 distillability witnesses, separable/PPT-preserving maps, generalised Hoelder

Scope: literature extraction only. No proofs or calculations were done here. Quotations are verbatim from text extracted with pdftotext from arXiv PDFs. Typeset formulas lose their layout in that extraction, so symbols such as fractions, sub/superscripts, daggers and stacked limits come out garbled. Where I rebuilt a formula from the garbled glyphs, the entry says "[glyphs reconstructed]". Everything else is copied character-for-character from the extracted text. Lines marked "Reading:" are my own pointers to how a quote relates to our condition. They are not verified claims.

Our condition, for reference: Omega_{v,w} = [[C(ww^dag), C(vw^dag)],[C(wv^dag), C(vv^dag)]] >= 0 for all v + w = u, where C = sum_t L_t (x) M_t is separable and u is maximally entangled.

Download folder (new, untrusted, nothing executed): `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit30/`
Files (each `pdf_<id>.pdf` with text `pdf_<id>.raw.txt`; some also have a `-layout` text `pdf_<id>.txt`):
- quant-ph/9801069: Horodecki, Horodecki, Horodecki, "Mixed-state entanglement and distillation: is there a 'bound' entanglement in nature?"
- quant-ph/9910026: DiVincenzo, Shor, Smolin, Terhal, Thapliyal, "Evidence for Bound Entangled States with Negative Partial Transpose"
- quant-ph/9910022: Duer, Cirac, Lewenstein, Bruss, "Distillability and partial transposition in bipartite systems"
- quant-ph/0403073v3: Clarisse, "Characterization of distillability of entanglement in terms of positive maps" (27 Mar 2005)
- quant-ph/9911117: Terhal, P. Horodecki, "A Schmidt number for density matrices"
- quant-ph/0110174: Kraus, Lewenstein, Cirac, "Characterization of Distillable and Activable States using Entanglement Witnesses"
- quant-ph/0008047v2: Rains, "A semidefinite program for distillable entanglement"; quant-ph/9707002: Rains, "Entanglement purification via separable superoperators"
- quant-ph/0104095v2: Eggeling, Vollbrecht, Werner, Wolf, "Distillability via protocols respecting the positivity of partial transpose"
- quant-ph/0412193: Ishizaka, Plenio, "Multi-particle entanglement manipulation under positive partial transpose preserving operations"
- quant-ph/9904092: P. Horodecki, M. Horodecki, R. Horodecki, "Binding entanglement channels"
- 1210.4583: Chitambar, Leung, Mancinska, Ozols, Winter, "Everything You Always Wanted to Know About LOCC"
- 0711.2613v2: Pankowski, Piani, M. Horodecki, P. Horodecki, "A Few steps more towards NPT bound entanglement"
- 2202.03591v4: Carlen, "On some convexity and monotonicity inequalities of Elliott Lieb"
- 2306.10903v2: Carlen, "Dynamics and Quantum Optimal Transport: Three lectures ..."
- 2203.03433v4: Carlen, Mueller-Hermes, "Characterizing Schwarz maps by tracial inequalities"
- 2404.10895v1: Chruscinski, Bhattacharya, "A class of Schwarz qubit maps with diagonal unitary and orthogonal symmetries"
- 1908.03466v2: Sato, "2-positive almost order zero maps and decomposition rank"
- 2404.16101v3: Nuradha, Mishra, Wilde, "Multivariate Fidelities"
- 2103.09893: Furuya, Lashkari, Ouseph, "Monotonic multi-state quantum f-divergences"
- 1107.0453 was downloaded but not used.

Not found or not fetched:
- Choi's original papers (Illinois J. Math. 18 (1974) "A Schwarz inequality for positive linear maps on C*-algebras"; J. Operator Theory 4 (1980) "Some assorted inequalities ...") are not on arXiv. Their content is quoted below only through secondary sources (Carlen; Carlen and Mueller-Hermes; Sato).
- The exact non-unital form "Phi(A)*Phi(A) <= ||Phi(1)|| Phi(A*A)" was not found verbatim in any fetched text. The closest fetched statement is the remark in Carlen and Mueller-Hermes about versions "with an additional factor ||phi(1n)||_inf on the left-hand side" (item 1c).
- I found no paper that uses a separable but non-product factorisation rho = sum_t (L_t (x) M_t)(sigma) with sigma NPT (for example sigma maximally entangled) to prove PPT-ness or undistillability. Every fetched result of this kind needs the input sigma to be PPT or separable (item 3).

---

## 1. 2x2 block positivity, Schwarz-type inequalities, 2-positivity

### 1a. Definition of 2-positivity as 2x2 block positivity (Carlen 2202.03591, Sec. 1.2; the same wording is in 2306.10903)
- "Φ is 2-positive if the block matrix [[Φ(A), Φ(B)],[Φ(C), Φ(D)]] ≥ 0 whenever [[A, B],[C, D]] ≥ 0. For each integer k > 2, the condition of k-positivity is defined in the analogous manner, and Φ is completely positive if it is k positive for all k." [glyphs reconstructed: the block matrices are flattened in the extraction]
- Reading: Omega_{v,w} is (id_2 (x) C) applied to a 2x2 block matrix of rank-one operators built from v and w. Any CP map, and so any separable C with CP L_t and M_t, is 2-positive. Positivity of Omega_{v,w} therefore carries no information unless C is not CP, or unless the block is set up with a transpose (see 1e and item 2).

### 1b. Choi's characterisation of 2-positivity and the Kadison-Choi Schwarz inequality
- Carlen 2306.10903, "1.9 THEOREM (Choi 1980). A map Φ : M_n(C) → M_n(C) is 2-positive if and only if for all K ∈ M_n(C) and all X ∈ M_n^+(C) such that ker(X) ⊂ ker(K*), Φ(K* X^+ K) ≥ Φ(K)* Φ(X)^+ Φ(K). (1.13)" [glyphs reconstructed; X^+ is the Moore-Penrose inverse]
- Carlen 2306.10903, "1.10 LEMMA. For X, Y ∈ M_n^+(C) and K ∈ M_n(C) the following are equivalent: [[X, K],[K*, Y]] ≥ 0. ker(X) ⊆ ker(K*) and Y ≥ K* X^+ K. ker(Y) ⊆ ker(K) and X ≥ K Y^+ K*." [glyphs reconstructed]
- Carlen 2306.10903, "1.11 COROLLARY. Let Φ : M_n(C) → M_m(C) be 2-positive and unital. Then for all K ∈ M_n(C), Φ(K*K) ≥ Φ(K)*Φ(K). (1.17) Kadison [52] had proved the inequality (1.17) for all self-adjoint K and all positive Φ, and referred to (1.17) as a Schwarz inequality. ... Choi proved in [28, Appendix A] that there exist Schwarz maps that are not 2-positive; e.g., the map Φ on M_2(C) given by Φ(X) = 1/2 X^T + 1/4 Tr[X] I".
- Carlen 2202.03591, proof of Theorem 1.36 (verbatim apart from the matrices): "For all A, B ∈ M_n(C), [[B*B, B*A],[A*B, A*A]] = [[B*, 0],[0, A*]] ... ≥ 0. and if Φ is 2-positive, then for all ε > 0, [[Φ(B*B) + εI, Φ(B*A)],[Φ(A*B), Φ(A*A)]] ≥ 0. By Lemma 1.37, Φ(A*A) ≥ Φ(A*B)(Φ(B*B) + εI)^{-1} Φ(B*A)."
- Carlen 2202.03591: "Choi proved [32, Proposition 4.1] that the inequality (1.38) essentially characterizes the set of 2-positive maps: Under the condition that Φ(I) is invertible, Φ : M_n(C) → M_m(C) is 2-positive if and only if (1.38) is valid for all C ∈ M_n^{++}(C) and all X ∈ M_n(C)."
- Sato 1908.03466, "Proposition 2.5. Let A and B be C*-algebras. (i) Suppose that ϕ is a 2-positive map from A to B. Then for any a, b ∈ A it follows that ϕ(a*b)ϕ(b*b)^{-1}ϕ(b*a) ≤ ϕ(a*a)." The generalised inverse is defined in his Corollary 2.4; the text says this extends "his result [Choi, Proposition 4.1] to the case of non-invertible elements."

### 1c. Non-unital ("generalized Schwarz") block form
- Carlen and Mueller-Hermes 2203.03433: "Other authors, e.g., Siudzińska et al. [19, p. 6], consider (2) with an additional factor ‖φ(1n)‖∞ on the left-hand side". Here (2) is φ(K*K) ⩾ φ(K)*φ(K). This is the only fetched pointer to the Choi form with a norm factor.
- Same paper, "Definition 2 (Generalized Schwarz maps). A linear map φ : Mn → Mm is called a generalized Schwarz map if [[φ(1n), φ(K)],[φ(K)*, φ(K*K)]] ⩾ 0 for all K ∈ Mn." and "φ is a generalized Schwarz map if and only if the inequality (4) φ(K*K) ⩾ φ(K)* φ(1n)^+ φ(K), holds for every K ∈ Mn." [glyphs reconstructed]
- Same paper: "This characterization of 2-positive maps was first observed by Choi [6, Proposition 4.1] (formally under the additional assumption that φ(1n) > 0)".
- Chruscinski and Bhattacharya 2404.10895, Sec. 6: "Definition 1. A linear map Φ : Mn → Mm is called a generalized Schwarz map if [[Φ(1ln), Φ(K)],[Φ(K)†, Φ(K†K)]] ≥ 0, for all K ∈ Mn." and "Interestingly, unital positive maps satisfy a weaker condition, i.e. (9) for all X = X†, called a Kadison inequality".

### 1d. Lemma 7 of DiVincenzo et al.: 2-positivity needs only maximally entangled rank-2 inputs (quant-ph/9910026, Sec. V and App. A)
- "Lemma 6 A positive linear map Λ : B(Hn) → B(Hm) is k-positive if and only if (1n ⊗ Λ)(|ψ⟩⟨ψ|) ≥ 0, (5.1) for all vectors |ψ⟩ ∈ Hn ⊗ Hn which have Schmidt rank at most k."
- "Lemma 7 A linear positive map Λ : B(Hn) → B(Hm) is 2-positive if and only if, for all |Ψβ⟩ = |0, β0⟩ + |1, β1⟩ with ⟨β0|β1⟩ = 0, ⟨β0|β0⟩ = ⟨β1|β1⟩ = 1, (12 ⊗ Λ)(|Ψβ⟩⟨Ψβ|) ≥ 0. (5.2)"
- App. A: "the matrix D uniquely determines the action of the map Λ on any input matrix that has support on the two dimensional space spanned by the vectors |β0⟩ and |β1⟩." and "Therefore the map acts as a completely positive map on any input that has support on a two-dimensional space."
- Terhal and P. Horodecki, quant-ph/9911117, "Lemma 3 The linear Hermiticity-preserving map Λ is k-positive if and only if (1 ⊗ Λ)(|Ψk⟩⟨Ψk|) ≥ 0, (18) for all |Ψk⟩ which are maximally entangled Schmidt rank k vectors."

### 1e. The step from 2-positivity to PPT of 2x2 compressions (DiVincenzo et al., Theorem 4)
- "Theorem 4 Let ρ be a bipartite density matrix on d ⊗ d. Let S : B(Hd) → B(Hd) be a completely positive map which is uniquely determined by ρ = (1d ⊗ S)(|Φ+⟩⟨Φ+|). (5.7) Let Λ : B(Hd) → B(Hd) be a linear positive map defined as Λ = T ◦ S, (5.8) where T is matrix transposition in the basis {|i⟩}. There exists no projections PA : Hd → H2 and PB : Hd → H2 such that (PA ⊗ PB) ρ (PA† ⊗ PB†) is entangled if and only if the map Λ is 2-positive. ... The density matrix ρ is not distillable if and only if for all n = 1, 2, . . . the map Λ^{⊗n} is 2-positive." [glyphs reconstructed in the subscripts and the tensor power]
- From the proof: "Lemma 2 implies that (12 ⊗ T)[(PA ⊗ 1d) ρ (PA† ⊗ 1d)] ≥ 0, (5.11) for all projectors PA. This expression, using the Eqs. (5.7) and (5.8), is equal to (12 ⊗ Λ)(|Ψα*⟩⟨Ψα*|) ≥ 0, (5.12)"
- Remarks: "In general, given two 2-positive maps Λ1 and Λ2, the tensor product Λ1 ⊗ Λ2 is not necessarily 2-positive. ... In the cases that we consider here however, the maps are of a special form, namely Λ = T ◦ S, where S is completely positive. For this special form, it is possible that the composed maps are always 2-positive."
- Clarisse quant-ph/0403073 restates this: "Theorem 2 (DiVincenzo et al. [10]). Let ρ be a state and S be the completely positive map defined by ρ = (11 ⊗ S)P+ with P+ = 1/d Σij |ii⟩⟨jj|. Then ρ is one-distillable if and only if Λ = T ◦ S is not two-positive (here T denotes the transpose map)."
- Reading: here C(uu†) plays the role of ρ = (1 ⊗ S)(P+). The theorem turns "every rank-2 local projection is PPT" into 2-positivity of T ◦ (the map whose Choi state is C(uu†)), not into 2-positivity of C. So the 2x2 block to test is (id_2 ⊗ T∘S)(rank-2 maximally entangled input). Positivity of the untransposed Omega_{v,w} is the 2-positivity of a CP map, which always holds (see 1a).

---

## 2. Schmidt-rank-2 witnesses and characterisations of k-copy undistillability

### 2a. Horodecki^3 1998 (quant-ph/9801069)
- "Let us now consider twodimensional projectors PA and PB which project onto the spaces spanned by ψA, φA and ψB, φB respectively. Then we have ̺i0 = Ai0 ⊗ Bi0 PA ⊗ PB ̺^⊗N PA ⊗ PB A†i0 ⊗ B†i0. (8)"
- "Now, since a product action cannot convert separable state into inseparable one, we obtain that also the state ̺′ = PA ⊗ PB ̺^⊗N PA ⊗ PB (9) is inseparable."
- "It is remarkable, that the question whether a state is distillable or not has been reduced to the one whether there is a two-qubit entanglement in a collection of N pairs for some N. ... if a state ̺ is distillable then there exist two-dimensional projections PA and PB so that the state ̺′ given by eq. (9) is inseparable. Conversely, if the latter condition is satisﬁed then ̺ can be distilled by projecting ̺^⊗N locally by means of PA and PB and then applying the protocol proposed in [12]".
- "However, as we have shown above, that the density matrices with positive partial transposition cannot be distilled to the singlet form."

### 2b. DiVincenzo et al. 2000 (quant-ph/9910026), Lemmas 1-3 and Definition 2
- "Lemma 1 (Horodecki et al. [13]) A density matrix ρ ∈ mA ⊗ mB is distillable if and only if there exists a finite n and projections PA : H_{mA}^{⊗n} → H2 and PB : H_{mB}^{⊗n} → H2 such that σ = (PA ⊗ PB) ρ^{⊗n} (PA† ⊗ PB†) is entangled. In 2 ⊗ 2, a density matrix σ is entangled if and only if it is NPT." [glyphs reconstructed]
- "Lemma 2 Let ρ be a density matrix on mA ⊗ mB. Let PA : HmA → H2 be a projection and also PB : HmB → H2. There exist PA and PB such that PA ⊗ PB ρ PA† ⊗ PB† is entangled if and only if ρ_{2⊗mB} = PA ⊗ 1B ρ PA† ⊗ 1B (3.2) has the property that ρ_{2⊗mB}^{PT} ≱ 0. (3.3) Eq. (3.3) is equivalent to the condition that there exists a state |φ⟩ that has Schmidt rank two and ⟨φ| (1 ⊗ T)(ρ) |φ⟩ < 0. (3.4)"
- The proof's key identity: "⟨ψ|(1A ⊗ PB)[(PA ⊗ 1B) ρ (PA† ⊗ 1B)]^PT (1 ⊗ PB†)|ψ⟩ = ⟨ψ|[(PA ⊗ PB*) ρ (PA† ⊗ PB^T)]^PT |ψ⟩ < 0. (3.8)"
- "Note that an easy consequence of Lemma 2 is that all NPT states in 2 ⊗ n for any n are distillable."
- "Definition 2 : We say that density matrix ρ is pseudo one-copy undistillable if, for all Schmidt rank two states |φ⟩, ⟨φ| ρ^PT |φ⟩ ≥ 0. Then, by Lemma 2, there exists no 2 ⊗ 2 projection of ρ that is inseparable. We say ρ is pseudo n-copy undistillable if and only if ρ^⊗n is pseudo one-copy undistillable."
- Singlet-fraction bound for Schmidt rank 2: "Lemma 3 In d ⊗ d, the overlap of a Schmidt rank two state with a maximally entangled state is at most 2/d. In other words, if |v⟩ has Schmidt rank two and |Ψ⟩ is a maximally entangled state, then |⟨Ψ|v⟩| ≤ sqrt(2/d). (3.18)" [the square root is reconstructed from the glyphs]
- Reading: Lemma 2, eq. (3.2)-(3.3), is the "2x2 operator matrix" form. A single rank-2 projection on one side, followed by partial transposition, gives an operator on C^2 ⊗ C^{mB}, and that operator has to be PSD.

### 2c. Duer, Cirac, Lewenstein, Bruss 2000 (quant-ph/9910022), Sec. II.B
- "A density operator is distillable iff for certain positive integer N, we can find a state of the form |Ψ⟩ = a|e1⟩A|f1⟩B + b|e2⟩A|f2⟩B, (3) such that ⟨Ψ|(ρ^⊗N)^TA|Ψ⟩ < 0. (4) Here, {|e1⟩A, |e2⟩A} are two orthonormal vectors in (C^dA)^⊗N, and {|f1⟩B, |f2⟩B} are two orthonormal vectors in (C^dB)^⊗N."
- "If for a given N condition (4) is fulfilled we will say that ρ is N–distillable. On the other hand, if for a certain N there does not exist any |Ψ⟩ satisfying Eq. (4), then we will say that ρ is N–undistillable. Thus, ρ is distillable iff there exists an N for which it is N-distillable."
- "In particular: (1) If ρ is separable, then ρ^TA ≥ 0 [10]; (2) If ρ^TA ≥ 0 then ρ is not distillable [12]."

### 2d. Clarisse 2005 (quant-ph/0403073v3)
- "distillability is equivalent to the existence of a Schmidt rank-2 state |ψ⟩ = c1|a1, b1⟩ + c2|a2, b2⟩, with {|a1⟩, |a2⟩} two orthonormal vectors in HA^⊗n and {|b1⟩, |b2⟩} two orthonormal vectors in HB^⊗n, and some n such that ⟨ψ|(ρ^⊗n)^TB)|ψ⟩ = ⟨ψ|(ρ^TB)^⊗n)|ψ⟩ < 0. (3)"
- "Observation 1. For each one-distillable state σ there exists an operator D such that Tr Dσ < 0, but Tr Dρ ≥ 0 for all one-undistillable states ρ. The operator D can always be chosen to be equal to |ψ⟩⟨ψ|^TB for some Schmidt rank-2 vector |ψ⟩."
- "Taking D^TB = |ψ⟩⟨ψ|, with |ψ⟩ = c1|a1, b1⟩ + c2|a2, b2⟩ a Schmidt rank-2 vector, we obtain after some algebra that the associated map is given by Λ^CP(A) = V A V†, with V = c1|b1⟩⟨a1| + c2|b2⟩⟨a2|. Therefore for general D^TB with Schmidt number 2, the associated map satisﬁes (6), with each Vi an arbitrary operator of rank 2. We call maps Λ = T ◦ Λ^CP = Λ̃^CP ◦ T deﬁned in this way two-decomposable"
- "Theorem 3 (Main Theorem). A state ρ is one-undistillable if and only if (11 ⊗ Λ)(ρ) ≥ 0 for all two-decomposable maps Λ. (7)"
- "Note that given a two-decomposable map Λ, the above result implies that undistillable states must satisfy both (11 ⊗ Λ)(ρ) ≥ 0 and the dual criterion (Λ ⊗ 11)(ρ) ≥ 0."
- "the criteria 11 ⊗ Λ(ρ) ≥ 0 and Λ(ρ) ⊗ 11 ≥ 0 are insensitive to local transformations by one of the parties."
- "In concreto, the minimization of ⟨ψ|ρ^TB|ψ⟩, with |ψ⟩ Schmidt rank 2, can be replaced with a minimization of 11 ⊗ Λ(ρ) with Λ the two-decomposable map corresponding to all maximally entangled Schmidt rank-2 |ψ⟩."
- "The basis requirement for a distillation witness D to detect a two-distillable state ρ which is not one-distillable is that D^TB must be entangled with respect to the ﬁrst and second pair."
- Footnote [27]: "This is a generalisation and uniﬁcation of the theorems by Choi [20] and Jamiolkowski [15]." It refers to: "A map is k-positive if and only if the corresponding operator is positive on states with Schmidt number k or less".

### 2e. Kraus, Lewenstein, Cirac 2002 (quant-ph/0110174): witness form
- "Lemma 2 [11] A state, ρ, is distillable iff there exists a positive integer N and a state of the form |Ψ⟩ = |e1, f1⟩ + |e2, f2⟩, (5) such that ⟨Ψ|(ρ^⊗N)^TA|Ψ⟩ < 0, (6) where {e1, e2} ({f1, f2}) are two unnormalized orthogonal vectors in (C^dA)^⊗N [(C^dB)^⊗N]."
- Definition (7): "W_X = P_{A1,B1} ⊗ X_{A2,B2}^{TA}, where P_{A1,B1}, acting on H1 = C2 ⊗ C2 is the projector onto the maximally entangled state (1), with d = 2." [glyphs reconstructed]
- "Theorem 1: A state, ρ, is N–distillable iff W_{ρ⊗N} is no EW [it does not fulfill (i)]. Theorem 2: A state, ρ, which is N–undistillable, is N–activable iff W_{ρ⊗N} is a NDEW."

### 2f. Terhal and P. Horodecki (quant-ph/9911117): Schmidt number and singlet fraction
- "Lemma 1 For any density matrix ρ on HN ⊗ HN that has Schmidt number k, we have f(ρ) ≡ max⟨Ψ| ρ |Ψ⟩ ≤ k/N, (4) where we maximize over maximally entangled states |Ψ⟩." [k/N is reconstructed from the stacked glyphs in the -layout text]
- "Theorem 1 Let ρ be a density matrix on Hn ⊗ Hn. The density matrix ρ has Schmidt number at least k + 1 if and only if there exists a k-positive linear map Λk such that (1 ⊗ Λk)(ρ) ≱ 0."
- "Proposition 1 The Schmidt number of a density matrix cannot increase under local quantum operations and classical communication."

### 2g. Pankowski, Piani, M. Horodecki, P. Horodecki (0711.2613v2): Schmidt-rank-2 overlaps as a matrix problem
- "Lemma 2. For any projector P acting on a bipartite system sup_{φ2∈SR2} ⟨φ2|P|φ2⟩ = sup_{ψ∈HP} (µ1^2 + µ2^2) ... where µ1 and µ2 are the two largest Schmidt coefficients of ψ." [glyphs reconstructed]
- "In this isomorphism ⟨ψ|ψ⟩ = TrX†X and the Schmidt coefficients of a state ψ are equal to the singular values of the corresponding operator X. Therefore by lemma 2 ... sup⟨φ2|P|φ2⟩ = sup(σ1^2 + σ2^2) where σ1 and σ2 are the two largest singular values of operator X".

---

## 3. Separable or PPT-preserving maps and what they preserve

### 3a. Definitions and inclusions
- Rains quant-ph/0008047v2, Sec. 2: "• separable: C$ = (P(V ⊗ V′) ⊗ P(W ⊗ W′)) ∩ Op(V ⊗ W, V′ ⊗ W′). • p.p.t.: CΓ = Op(V ⊗ W, V′ ⊗ W′) ∩ Op(V ⊗ W, V′ ⊗ W′)^{ΓW⊗W′}." and "We recall Cǫ ⊂ C1, C1′ ⊂ C2 ⊂ C$ ⊂ CΓ, (2.15) with all inclusions strict in general."
- Rains quant-ph/0008047v2, eq. (2.6): "We also recall that every p.p.t. operator is separable: P(V) ⊗ P(W) ⊂ P(V ⊗ W) ∩ P(V ⊗ W)^{ΓW}. (2.6)". The displayed inclusion says that separable operators are PPT. The sentence in front of it appears to state the converse, which looks like a wording slip. Quote the formula, not the sentence.
- Rains quant-ph/0008047v2: "Note that Ω(Ψ^Γ) = Ω(Ψ)^{W⊗W′}, and thus Ψ is p.p.t. if and only if Ψ and Ψ^Γ are completely positive." with "Ψ^Γ(ρ) = Ψ(ρ^Γ)^Γ. (4.13)"
- Rains quant-ph/0008047v2: "Theorem 4.7. For any state ρ, any K > 0, and any trace-preserving superoperator Ψ such that both Ψ and Ψ^Γ are positive, F_Γ(Ψ(ρ); K) ≤ F_Γ(ρ; K)."
- Chitambar et al. 1210.4583, Sec. 2.2: "J = (E1, E2, ...) ∈ SEP if each Ej is a separable map [VPRK97, Rai97], meaning that the state in Eq. (2) is separable whenever ρ is separable; J = (E1, E2, ...) ∈ PPT if each Ej is a PPT map [Rai01, DLT02], meaning that the state in Eq. (2) is PPT whenever ρ is PPT." Eq. (3): "LOCC1 ( LOCCr ( LOCCr+1 ( LOCCN ( LOCC ( LOCC ( SEP ( PPT". In the extraction "(" stands for the strict-inclusion symbol. Also: "the strict inclusion between PPT and SEP follows from the existence of non-separable states that possess a positive partial transpose [Hor97]."
- Ishizaka and Plenio quant-ph/0412193: "positive-partial-transpose-preserving operations (PPT-operations), defined as operations that map any PPT-state into another PPT-state [20]" and "A CP-map on bipartite systems Ψ ... is called positive partial transpose preserving (PPT) [20], if we have ΓA ◦ Ψ ◦ ΓA ≥ 0 (ΓB ◦ Ψ ◦ ΓB ≥ 0)".

### 3b. Explicit preservation statements
- Eggeling, Vollbrecht, Werner, Wolf quant-ph/0104095v2, Conclusion: "It is obvious that any separable superoperator is PPT-preserving but we do not know yet any efficient method for deciding whether a given operator A from Lemma 1 corresponds to a separable superoperator."
- Same paper: "Indeed positivity and ppt-preservation do not imply complete positivity in general, a counterexample being the transposition." The setting is a trace-preserving positive map T with "σ ≥ 0 implies T(σ^T2)^T2 ≥ 0".
- Same paper, abstract: "We show that all quantum states that do not have a positive partial transpose are distillable via channels, which preserve the positivity of the partial transpose."
- Kraus, Lewenstein, Cirac quant-ph/0110174, Sec. II.C: "If ρ is PPT then ρ^⊗N is PPT for all N, and so is, E[(ρ^⊗N)^TA] for all N and E separable, as mentioned in Appendix B. Thus, by LOCC one can never produce, out of a PPT state a maximally entangled state, which is NPPT."
- Same paper, App. B: "any separable CPM ... can be written as: E(ρ) = Σ_{k=1}^{l} (O_k^A ⊗ O_k^B ... O_k^Z) ρ (O_k^A ⊗ O_k^B ... O_k^Z)†, (B1)". Also "(p1) E is a separable CPM iff E is separable with respect to the systems (A1, A2), ... (Z1, Z2). (p2) E can create entanglement iff E is entangled with respect to ... (p3) E represents a Y–PPT–preserving CPM iff E is Y–PPT." Here E without a hat is the Choi-type operator of the map.
- The Kraus-level identity behind "separable implies PPT-preserving" is DiVincenzo et al. eq. (3.8), quoted in 2b. Partial transposition moves a local Kraus operator P_B on B to its complex conjugate P_B*.
- Rains quant-ph/9707002 (also quoted in TRANSFERS25): "The second statement follows from the fact that the image of a separable state under a separable superoperator is separable."

### 3c. Factorisation arguments (product, not separable-sum) used for undistillability
- Binding entanglement channels, quant-ph/9904092: "Theorem. A channel Λ : Mm → Mn is binding entanglement iﬀ the state (I ⊗ Λ)P+m (acting on C^m ⊗ C^n) is a BE state." The proof writes an arbitrary input as "σ = (Γ ⊗ I)P+ (where Γ is CP, but not necessarily trace-preserving map)", so that "̺ = (I ⊗ Λ)(Γ ⊗ I)P+ = (Γ ⊗ Λ)P+ = (Γ ⊗ I)(I ⊗ Λ)P+", and concludes "(indeed the action Γ ⊗ I is LQCC one, hence cannot produce FE state from a BE one)". [glyphs reconstructed in the indices]
- Reading: every fetched preservation result (SEP ⊂ PPT, PPT-preserving maps) needs the input to be PPT. A maximally entangled input such as uu† is NPT. Writing C(uu†) with C separable therefore gives no PPT conclusion by itself: DiVincenzo eq. (5.5) says "any bipartite density matrix ρ on d ⊗ d can always be written as ρ = (1d ⊗ S)(|Φ+⟩⟨Φ+|)", which is even a product (1 ⊗ S) form. Any PPT conclusion must use more structure than separability of C.

---

## 4. Generalised Hoelder inequalities (products of r-th or fourth roots)

- Nuradha, Mishra, Wilde 2404.16101v3, "Definition 4.1 (Matusita multivariate fidelity). For r ∈ N, let p1, ..., pr be probability distributions on a finite set X. The Matusita multivariate fidelity is defined as Fr(p1, ..., pr) := Σ_{x∈X} (p1(x) ··· pr(x))^{1/r}. (4.1)" [glyphs reconstructed]
- Same paper: "It also satisfies 0 ≤ Fr(p1, ..., pr) ≤ 1, and the equality Fr(p1, ..., pr) = 1 holds if and only if p1 = ··· = pr. See Theorem 1 and Corollary 3 of [Mat67]."
- Same paper: "Fr(p1, ..., pr) = exp(− inf_w (1/r) Σ_i D(w∥pi))" (4.5) [glyphs reconstructed], and the Hellinger transform "Hs(p1, ..., pr) := Σ_x Π_{i=1}^r pi(x)^{si}. (4.8)".
- Same paper, "Proposition 4.6 (Inequalities relating multivariate classical fidelities). For a tuple of commuting states (ρi)_{i=1}^r, the following inequality holds, relating the average pairwise fidelity F(ρ1, ..., ρr) and the Matusita fidelity Fr(ρ1, ..., ρr): F(ρ1, ..., ρr) ≥ Fr(ρ1, ..., ρr). (4.16)" The proof uses "the inequality of arithmetic and geometric means".
- Furuya, Lashkari, Ouseph 2103.09893, Sec. 4.1, with "1/rn ≡ 1/p1 + ··· 1/pn" (4.2): "In matrix algebras, this is ‖ψ1^{1/p1} ··· ψn^{1/pn}‖_{rn} ≤ Π_{i=1}^n ‖ψi^{1/pi}‖_{pi}. (4.6) Defining the operators ai ≡ ψi^{1/pi} gives the matrix form of the generalized Hölder inequality ‖a1 ··· an‖_{rn} ≤ ‖a1‖_{p1} ··· ‖an‖_{pn}. (4.7)" and "If the states ψi are all normalized the right-hand-side is equal to one." [glyphs reconstructed]
- Same paper, Sec. 2: "the operator Hölder inequality ‖a†b‖1 ≤ ‖a‖q ‖b‖p ∀p ∈ [1, ∞] : and 1/p + 1/q = 1. More generally, if 1/p0 + 1/p1 = 1/r with r > 1 the operator Hölder inequality says ‖a†b‖r ≤ ‖a‖p0 ‖b‖p1. (2.21)"
- Reading, not computed: with r = 4 (or n = 4 and all pi = 4, so rn = 1), these are the "sum of fourth roots of products" bounds. I found no fetched paper that applies them to coherence or fidelity of filtered states.
