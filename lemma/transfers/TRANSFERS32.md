# TRANSFERS32: Choi 1980 block characterisations, generalised Schwarz maps, copositive / swapped-block analogues

Literature extraction only. No calculations. Quotes are verbatim from fetched text (pdftotext of arXiv PDFs; Choi 1980 read from the JOT scanned PDF page images).
Downloads (untrusted, not executed): /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit32/
Math rendering from pdftotext is flattened; block matrices are rewritten as [[a, b],[c, d]] = rows, with no change to their entries.

## 0. Primary source: Choi, J. Operator Theory 4 (1980) 271-285 (JOT full-text PDF, scanned; read as images)
URL: https://jot.theta.ro/jot/archive/1980-004-002/1980-004-002-006.pdf

- Definition (p.271): "Φ is said to be 2-positive if [[Φ(A11), Φ(A12)],[Φ(A21), Φ(A22)]] is positive for every positive [[A11, A12],[A21, A22]] in M_2(𝔄)."
- LEMMA 2.1: "Let R, S, T ∈ 𝔅(ℋ) with T being positive and invertible. Then [[T, S],[S*, R]] ⩾ 0 if and only if R ⩾ S*T⁻¹S."
- LEMMA 3.1: "Suppose that Φ: 𝔄→𝔅 is a unital positive linear map between two C*-algebras. Then Φ(A*A) ⩾ Φ(A*)Φ(A) and Φ(A*A) ⩾ Φ(A)Φ(A*) for every normal A ∈ 𝔄."   <-- NB: BOTH orders (the second is the "swapped"/co-Schwarz order), but only for NORMAL A.
- THEOREM 3.2: "Suppose that Φ: 𝔄 → 𝔅 is a unital positive linear map between two C*-algebras. If T, A are operators in 𝔄 with T ⩾ A*A and TA = AT, then Φ(T) ⩾ Φ(A*)Φ(A) and Φ(T) ⩾ Φ(A)Φ(A*)."
- PROPOSITION 3.6: "... Then Φ(A*A) ⩾ Φ(A*)Φ(A) and Φ(A*A) ⩾ Φ(A)Φ(A*) for every subnormal operator A ∈ 𝔄."
- WORONOWICZ'S CONJECTURE (p.276): "Suppose that Φ: 𝔄 → 𝔅 is a unital positive linear map between two C*-algebras. If T, A are operators in 𝔄 with T ⩾ A*A and T ⩾ AA*, then Φ(T) ⩾ Φ(A*)Φ(A) and Φ(T) ⩾ Φ(A)Φ(A*)." PROPOSITION 3.7: "Conjecture 3.4 and Woronowicz's Conjecture are equivalent." Added in proofs (p.285): "E. Kirchberg has recently shown by a non-constructive proof that there exists a counter-example to Woronowicz's Conjecture. Hence, Conjecture 3.4 is also false by virtue of Proposition 3.7."
- PROPOSITION 4.1 (THE 2x2 BLOCK CHARACTERISATION): "Suppose that Φ: 𝔄 → 𝔅 is a positive linear map between two C*-algebras with Φ(I) being positive and invertible. Then the following are equivalent:
  (i) Φ is 2-positive,
  (ii) Φ(R) ⩾ Φ(S*)Φ(T)⁻¹Φ(S) whenever R, S, T are operators in 𝔄 with T being positive and invertible, and R ⩾ S*T⁻¹S.
  (iii) Φ(S*T⁻¹S) ⩾ Φ(S*)Φ(T)⁻¹Φ(S) whenever S, T are operators in 𝔄 with T being positive and invertible."
  Proof text: "(ii) is equivalent to (ii') [[Φ(T), Φ(S)],[Φ(S*), Φ(R)]] ⩾ 0 whenever T is positive and invertible and [[T, S],[S*, R]] ⩾ 0. Obviously (i) ⇒ (ii')."
  [So the block form asked for, [[Φ(X), Φ(K)],[Φ(K)*, Φ(K*X⁻¹K)]] ⪰ 0, is (iii) rewritten through Lemma 2.1 with T = X, S = K. Choi writes Φ(S*) for the (2,1) entry, not Φ(S)*.]
- PROPOSITION 4.2: "Suppose that Φ: 𝔄 → 𝔅 is a positive linear map between two C*-algebras with Φ(I) positive invertible. If T, S are operators in 𝔄 with T being positive and invertible, and T ⩾ S*T⁻¹S, then Φ(T) ⩾ Φ(S*)Φ(T)⁻¹Φ(S)."
- PROPOSITION 4.3 (Ando-Choi): "Suppose that Φ: 𝔄 → 𝔅 is a positive linear map between two C*-algebras with Φ(I) being a positive invertible operator in 𝔅. Then Φ(ST⁻¹S) ⩾ Φ(S)Φ(T)⁻¹Φ(S) for every hermitian S ∈ 𝔄 and positive invertible T ∈ 𝔄."
- COROLLARY 4.4 (restricted block conditions automatic for ALL positive maps): "Suppose Φ: 𝔄 → 𝔅 is a positive linear map between two C*-algebras. Then we have the following:
  (i) [[Φ(T), Φ(S)],[Φ(S*), Φ(T)]] ⩾ 0 whenever [[T, S],[S*, T]] is a positive operator in M_2(𝔄);
  (ii) [[Φ(T), Φ(S)],[Φ(S), Φ(R)]] ⩾ 0 whenever [[T, S],[S, R]] is a positive operator in M_2(𝔄)."
- THEOREM 4.5 (the introduction calls it "Theorem 4.6"; the body numbers it 4.5): "Suppose Φ: 𝔄 → 𝔅 is a positive linear map between two C*-algebras. If [[T, S],[S*, R]] ∈ M_2(𝔄) is positive, and if the four operators {T, S, S*, R} together are linearly dependent, then [[Φ(T), Φ(S)],[Φ(S*), Φ(R)]] ∈ M_2(𝔅) is also positive." Intro (p.272): "the following formulation ... may reveal the strongest effect that a general positive linear map Φ: 𝔄 → 𝔅 can ever take". Proof cases: "(i) S and S* are linearly dependent ... (ii) T and R are linearly dependent ... (iii) R is a linear combination of T, S, and S* ... (iv) T is a linear combination of R, S, S*."
- APPENDIX A: "In view of Propositions 4.1 and 4.3, we might conjecture that a unital positive linear map Φ: 𝔄 → 𝔅 satisfying the inequality Φ(A*A) ⩾ Φ(A*)Φ(A) for all A in 𝔄 must be 2-positive. The example below shows that the conjecture is false. EXAMPLE. Define Φ: M_2 → M_2 by Φ(A) = A^tr/2 + τ(A)I/4 where A^tr stands for the transpose of A and τ(A) = the usual trace of A." "Φ is not 2-positive because [[Φ(e11), Φ(e12)],[Φ(e21), Φ(e22)]] = [3/4 0 0 0; 0 1/4 1/2 0; 0 1/2 1/4 0; 0 0 0 3/4] is clearly not a positive semidefinite matrix in M_4." (Matrix units written e_ij here; Choi writes them out as explicit 2x2 matrices.)
- APPENDIX B, decomposable definition: "we say that a positive linear map Φ: M_n → M_k is decomposable if there exist n × k matrices V_i and U_j such that Φ(A) = Σ V_i*AV_i + Σ U_j*A^tr U_j for all A ∈ M_n".

## 1. Carlen, arXiv:2202.03591 (v4), "On some convexity and monotonicity inequalities of Elliott Lieb"
- Lemma 1.37: "For X ∈ M_n^{++}(C) and Y, Z ∈ M_n(C), [[X, Z],[Z*, Y]] ≥ 0 ⇐⇒ Y ≥ Z*X⁻¹Z."
- Proof of Thm 1.36 (Choi): "For all A, B ∈ M_n(C), [[B*B, B*A],[A*B, A*A]] = [[B*, 0],[0, A*]][[B, A],[0, 0]] ≥ 0, and if Φ is 2-positive, then for all ε > 0, [[Φ(B*B) + εI, Φ(B*A)],[Φ(A*B), Φ(A*A)]] ≥ 0."
- Corollary 1.38: "Let Φ : M_n(C) → M_m(C) be 2-positive. Then for all C ∈ M_n^{++}(C) and all X ∈ M_n(C), Φ(X* C⁻¹ X) ≥ Φ(X)* Φ(C)⁻¹ Φ(X)." (1.9.3; written with fractions in the source)
- p.44: "Choi proved [32, Proposition 4.1] that the inequality (1.38) essentially characterizes the set of 2-positive maps: Under the condition that Φ(I) is invertible, Φ : M_n(C) → M_m(C) is 2-positive if and only if (1.38) is valid for all C ∈ M_n^{++}(C) and all X ∈ M_n(C)."
- Theorem 1.41 (Ando, Choi): "Let Φ : M_n(C) → M_m(C) be a positive map such that Φ(I) is invertible. Then for all self-adjoint H ∈ M_n(C) and all X ∈ M_n^{++}(C), Φ(HX⁻¹H) ≥ Φ(H)Φ(X)⁻¹Φ(H)."

## 2. Carlen, arXiv:2306.10903 (v2), lecture notes
- "Φ is 2-positive if the block matrix [[Φ(A), Φ(B)],[Φ(C), Φ(D)]] ≥ 0 whenever [[A, B],[C, D]] ≥ 0."
- "1.9 THEOREM (Choi 1980). A map Φ : M_n(C) → M_n(C) is 2-positive if and only if for all K ∈ M_n(C) and all X ∈ M_n^+(C) such that ker(X) ⊂ ker(K*), Φ(K*X⁺K) ≥ Φ(K)*Φ(X)⁺Φ(K). (1.13) Apart from the relaxation of the condition that X ∈ M_n^{++}(C), which Choi did not relax, this is an extension of Theorem 1.8".
- In the proof: "since Φ is 2-positive, [[Φ(X), Φ(K)],[Φ(K)*, Φ(K*X⁺K)]] ≥ 0", and at the end "[[Φ(X), Φ(K)],[Φ(K)*, Φ(Y)]] ≥ [[Φ(X), Φ(K)],[Φ(K)*, Φ(K*X⁻¹K)]] ≥ 0, and hence Φ is 2-positive."
- Step inside proof: "taking X = 1, and K = L* for any L ∈ M_n(C), we see that Φ satisfies Φ(LL*) ≥ Φ(L*)*Φ(1)⁺Φ(L*) ≥ 0 (1.15) ... In particular, Φ is positive, and Φ(L*) = Φ(L)*."
- "Choi proved in [28, Appendix A] that there exist Schwarz maps that are not 2-positive; e.g., the map Φ on M_2(C) given by Φ(X) = (1/2)X^T + (1/4)Tr[X]I".

## 3. Carlen & Müller-Hermes, arXiv:2203.03433 (v4), "Characterizing Schwarz maps by tracial inequalities"
- "It is known that φ is 2-positive if and only if for all K ∈ M_n and all strictly positive X ∈ M_n, φ(K*X⁻¹K) ⩾ φ(K)*φ(X)⁻¹φ(K). This inequality is not generally true if φ is merely a Schwarz map." (abstract)
- "it is easy to characterize when a linear map φ : M_n → M_m is 2-positive, i.e., when id_2 ⊗ φ is a positive map: This is the case if and only if the operator-inequality (1) φ(K*X⁺K) ⩾ φ(K)*φ(X)⁺φ(K), holds for each X ∈ M_n^+ and K ∈ M_n such that ker(X) ⊆ ker(K*). This characterization of 2-positive maps was first observed by Choi [6, Proposition 4.1] (formally under the additional assumption that φ(1_n) > 0)".
- "Definition 2 (Generalized Schwarz maps). A linear map φ : M_n → M_m is called a generalized Schwarz map if [[φ(1_n), φ(K)],[φ(K)*, φ(K*K)]] ⩾ 0 for all K ∈ M_n."
- "a linear map φ : M_n → M_m is a generalized Schwarz map if and only if the inequality (4) φ(K*K) ⩾ φ(K)*φ(1_n)⁺φ(K), holds for every K ∈ M_n." ... "φ is a generalized Schwarz map if and only if ψ satisfies the Schwarz inequality", with "ψ(K) := (φ(1_n)⁺)^{1/2} φ(K) (φ(1_n)⁺)^{1/2}".
- Theorem 3: "Let φ : M_n → M_m denote a positive map. Then φ is a generalized Schwarz map if and only if for any (K, X) ∈ M_m × M_m^+ such that ker(X) ⊆ ker(K*), we have Tr[φ*(K*X⁺K)] ⩾ Tr[φ*(K)*φ*(X)⁺φ*(K)]."
- Theorem 4: "A positive map φ : M_n → M_m satisfies Tr[K*X⁺K] ⩾ Tr[φ*(K)*φ*(X)⁺φ*(K)], for all (K, X) ∈ M_m × M_m^+ with ker(X) ⊆ ker(K*), if and only if the map φ satisfies the Schwarz inequality (2)."
- Terminology: "Petz [16, p. 62]" uses any φ with φ(K*K) ⩾ φ(K)*φ(K); "Siudzińska et al. [19, p. 6], consider (2) with an additional factor ‖φ(1_n)‖_∞ on the left-hand side".
- Theorem 11: "Let φ : M_n → M_m be (k + 1)-positive for some k ∈ N. Then, id_k ⊗ φ is a generalized Schwarz map." Example: "φ(X) = 3 Tr[X] 1_4 − X ... Theorem 11 shows that the map id_2 ⊗ φ : M_8 → M_8 is a generalized Schwarz map (even a multiple of a unital Schwarz map) that is not 2-positive. Moreover, by a result from Piani and Mora [14, p. 9], the generalized Schwarz map id_2 ⊗ φ is not decomposable".

## 4. Siudzińska, Chakraborty, Chruściński, arXiv:2104.13829 (Entropy 23 (2021) 625)
- "A positive map Φ : B(H) → B(H) is called the Schwarz map if for any X ∈ B(H), ‖Φ(1l)‖_∞ Φ[X†X] ≥ Φ[X†]Φ[X], (39)"
- "If Φ is not unital but V = Φ[1l] > 0, then Ψ(X) := V^{-1/2}Φ[X]V^{-1/2} is [u]nital and Ψ is a Schwarz map if and only if Φ[X†X] ≥ Φ[X†]Φ[1l]⁻¹Φ[X] ≥ (1/‖Φ‖_∞) Φ[X†]Φ[X], (42)"
- "Note that condition (39) is sufficient for positivity and necessary for complete positivity."

## 5. Copositive analogues: definitions in the form of a block with transposed / swapped blocks
- Majewski & Marciniak, arXiv:math/0510138: "ϕ is said to be k-positive (respectively k-copositive) whenever [ϕ(A_ij)]_{i,j=1}^k (respectively [ϕ(A_ji)]_{i,j=1}^k) is positive in M_k(M_n(C)) for every positive element [A_ij]_{i,j=1}^k of M_k(M_m(C))."   <-- the SWAPPED-off-diagonal block definition of 2-copositivity.
- Yang, Leung, Tang, arXiv:1603.03534, Def 1.2: "a map φ is called k-copositive if the map τ_k ⊗ φ : M_k(M_m(C)) → M_k(M_n(C)) is positive." (τ_k = transpose on M_k.)
- Kye, arXiv:1202.4255: "A linear map φ : A → B is said to be s-copositive if the map tp_s ⊗ φ : M_s ⊗ A → M_s ⊗ B is positive." "the partial transpose is nothing but the block-wise transpose of the corresponding block matrix in M_m(M_n)."
  Rank-one reduction (Kye): for w = Σ_{k=1}^s e_k ⊗ a_k ∈ C^s ⊗ C^m, "(id_s ⊗ φ)(ww*) = Σ_{k,ℓ=1}^s e_kℓ ⊗ φ(a_k a_ℓ*)"; "Theorem 2.1. For a linear map φ : M_m → M_n, we have the following: (i) The map φ is s-positive if and only if ⟨zz*, φ⟩ ≥ 0 for each s-simple vector z ∈ C^m ⊗ C^n. (ii) The map φ is s-copositive if and only if ⟨(zz*)^τ, φ⟩ ≥ 0 for each s-simple vector z ∈ C^m ⊗ C^n." and "⟨(zz*)^τ, φ⟩ = ((tp_s ⊗ φ)(w̄w̄*)u|u)".
  Kye Thm 1.2 (generalised Choi maps Φ[a,b,c] on M_3): "(iv) 2-copositive if and only if completely copositive if and only if bc ≥ 1". Also: "this map Φ[1, 0, 1] is an atom, that is, it is not the sum of a 2-positive map and a 2-copositive map."
- Yang-Leung-Tang Cor 2.10: "Let φ be a non-zero k-copositive (2 ≤ k < min{m, n}) map in B(M_m(C), M_n(C)). Then there exists a decomposition φ = ψ + γ, where ψ is a non-zero completely copositive map and γ is a p-trivial lifting of a (k − 1)-copositive map in B(M_{m−1}(C), M_n(C))". Title result: every 2-positive map M_3 → M_3 is decomposable; their Conjecture 1.1 covers "2-positive (respectively 2-copositive)".

## 6. "co-Schwarz" (swapped Schwarz order): Mukhamedov & Chruściński, arXiv:2603.11204 (v1, Mar 2026)
- "Definition 2.1. Let Φ : B(H_d) → B(H_d) be a unital linear mapping. Then it satisfies 1. Kadison-Schwarz (KS) condition if Φ(X*X) ≥ Φ(X)*Φ(X), ∀X ∈ B(H_d). 2. co-Kadison-Schwarz (co-KS) condition if Φ(X*X) ≥ Φ(X)Φ(X)*, ∀X ∈ B(H_d)."
- "Definition 2.4. A unital positive mapping Φ : B(H_d) → B(H_d) is called KS-decomposable if there exist a unital KS and co-KS operators Φ1 and Φ2, respectively, such that Φ = λΦ1 + (1 − λ)Φ2 for some λ ∈ [0, 1]." Abstract/intro: "We show that this property is strictly stronger than standard decomposability".
- k-KS: "a unital map Φ is 2-KS [if] and only if [[Φ(A*A), Φ(A*B)],[Φ(B*A), Φ(B*B)]] ≥ [[Φ(A)*Φ(A), Φ(A)*Φ(B)],[Φ(B)*Φ(A), Φ(B)*Φ(B)]] for any A, B". "Theorem 2.6. [7] Let Φ : B(H_d) → B(H_d) be unital (k + 1)-positive. Then Φ is k-KS-operator."
- Remark 2.2: "Woronowicz shown [22] that any unital decomposable positive map satisfies so-called strong Kadison inequality, that is, for every Y such that both Y ≥ X*X and Y ≥ XX* one has Φ(Y) ≥ Φ(X)*Φ(X), and Φ(Y) ≥ Φ(X)Φ(X)*."
- Remark 3.5: "If Φ is a transposition map it was proved by Tomiyama [8] that Λ⁺_a is KS iff 1 + 1/(d−1) ≥ a ≥ 1 − (√(4d+1) − 1)/(2d), and it is 2-KS iff it is 2-positive." (Λ⁺_a(X) = (a/d)Tr(X)1 + (1−a)Φ(X); [8] = Tomiyama, LAA 69 (1985) 169-177.)

## 7. Answers to the three questions (status labels)
Q1 (Choi block characterisation, gen. Schwarz, copositive analogues): FOUND verbatim, sections 0-5. Choi's Prop 4.1 assumes Φ positive with Φ(I) positive invertible; Carlen/C-MH remove invertibility via Moore-Penrose (ker(X) ⊆ ker(K*)). Generalised Schwarz = the Prop 4.1 block with X anchored to 1. No source found states a "co-generalised-Schwarz" block [[Φ(1), Φ(K)*],[Φ(K), Φ(K*K)]]; the nearest is co-KS (section 6), for unital maps only.
Q2 (swapped block [[Φ(ww*), Φ(vw*)],[Φ(wv*), Φ(vv*)]] ⪰ 0 for all v, w): no paper states it as a named theorem in this form. The definitions quoted above give it directly. (a) Majewski-Marciniak's k-copositive definition uses [ϕ(A_ji)]. (b) Kye: s-positivity reduces to rank-one inputs, (id_s⊗φ)(ww*) = Σ e_kℓ ⊗ φ(a_k a_ℓ*), and "partial transpose = block-wise transpose". Assembled from these quotes (not separately verified here): the condition for all v, w is the rank-one test of 2-copositivity (tp_2 ⊗ Φ positive). Yang-Leung-Tang and Mukhamedov-Chruściński use the convention "completely copositive = completely positive composed with transposition"; whether T sits on input or output does not affect the cone (definitional; not checked further here). It is NOT "co-CP": co-CP needs all k, and 2-copositive ≠ CcoP in general. But for Kye's generalised Choi maps on M_3: "2-copositive if and only if completely copositive".
Q3 (anchored version, v + w = u fixed, u maximally entangled): NO literature found (arXiv/web searches). The closest "restricted block" results are: Choi Cor 4.4 (equal diagonal blocks, or hermitian off-diagonal block) and Choi Thm 4.5 ({T,S,S*,R} linearly dependent). Both hold for EVERY positive map. Generalised Schwarz (C-MH Def 2) is 2-positivity anchored at X = 1. Choi Lemma 3.1 / Prop 3.6 gives the swapped order Φ(A*A) ⩾ Φ(A)Φ(A*) for normal/subnormal A for every unital positive Φ.
