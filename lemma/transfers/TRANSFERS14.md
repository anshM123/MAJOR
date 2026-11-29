# TRANSFERS14: literature extraction, Hall multipartite reduction maps and Werner-state distillability

Scope: literature extraction only. No proofs or calculations are given here beyond quoting the proofs found in the sources. All quotations were taken from the fetched arXiv HTML renderings (https://arxiv.org/html/<id>) and checked against those texts. Math was normalised from the MathML/LaTeX rendering (the HTML duplicates each formula as alttext plus annotation, so the text was de-duplicated). Quotes are verbatim up to that normalisation. Scratch material: /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit14/

## 0. Bottom line (5 statements)

1. Hall (quant-ph/0504154, PRA 72, 022311): Lambda^(n)(rho) = sum_{B subset N} (-1)^{|B|} rho_B is positive and 2n-decomposable (Theorem 1), with weight 1 only; no weight parameter appears anywhere in the paper.
2. Hall's rho_B keeps the subsystems in B and pads with identities. Song–Chen's Tr_J traces out J. So Hall's alternating sum with B = N\J carries sign (-1)^{n-|J|}, not (-1)^{|J|}. The two conventions differ by a complement and an overall (-1)^n, which must be handled when reconciling.
3. Song–Chen (2607.23416) Theorem 5: for rank(C) <= 2, q^{(2)}_{-1/2}(C) >= 0, hence Werner rho_{alpha,d} is two-copy undistillable iff alpha >= -1/2. Their Theorem 1 gives the n-copy reduction (distillable iff some rank<=2 C has q^{(n)}_alpha(C) < 0). For n >= 3 the rank-two endpoint is stated as open in Section IV.
4. Fu–Gao–Park (2607.21367) Theorem 1.1 uses the same alpha convention, rho_alpha = (I+alpha F)/(d^2+alpha d): 2-copy undistillable iff -1/2 <= alpha <= 1, and 2-copy distillable iff alpha < -1/2, which coincides with the 1-copy threshold alpha in [-1,-1/2). This reconciles "2-copy distillable iff 1-copy distillable" with "2-copy undistillable iff alpha >= -1/2".
5. For the user's question (weight -t, t in (0,1/2]): alpha = -t, so alpha >= -1/2 iff t <= 1/2. The n=2 statement is settled by three independent 2026 preprints (Song–Chen; Fu–Gao–Park; Bharti–Gajjala–Haug / Fraser–Huber–Pozsgay–Vona). The n >= 3 rank-two endpoint is open; Wu–Zou (2608.02647) prove only partial cases for n = 3.

---

## 1. Hall, quant-ph/0504154 (W. Hall, "Multipartite reduction criteria for separability")

Metadata (arXiv abs page): Hall, William (University of York). Journal ref from the arXiv API: PhysRevA.72.022311 (PRA 72, 022311 (2005)). Version: v2, 07 Jun 2005.

### 1.1 Definition (eq. (3))

Quoted:

> "Let us define the maps Lambda^(n): B(H_1 ⊗ ... ⊗ H_n) -> B(H_1 ⊗ ... ⊗ H_n) by
> Lambda^(n)(rho) = sum_{B ⊆ N} (-1)^{|B|} rho_B  (3)
> where N = {1,...,n}, |B| denotes the number of elements in the set B and rho_B is the reduced density matrix of rho over the subsystems given in the set B, padded out with identities in the other systems (e.g. if N = {1,2,3}, and B = {1}, then rho_B = Tr_{2,3}(rho) ⊗ 1_2 ⊗ 1_3)."

Explicit forms given in the paper:

> Lambda^(1)(rho) = Tr(rho) 1 - rho;
> Lambda^(2)(rho) = Tr(rho) 1 - rho_1 - rho_2 + rho;
> Lambda^(3)(rho) = Tr(rho) 1 - rho_1 - rho_2 - rho_3 + rho_12 + rho_13 + rho_23 - rho.

Convention note: rho_B keeps B and traces out N\B. The sum over B therefore equals sum_J (-1)^{n-|J|} (partial trace over J, with J = N\B). This is the opposite of Song–Chen's convention (Tr_J with weight alpha^{|J|}). See section 4.

### 1.2 Lemma 1 (product formula) and its proof, quoted

> "Lemma 1. Lambda^(n)(rho_1 ⊗ ... ⊗ rho_n) = ⊗_{i=1}^{n} (Tr(rho_i) 1 - rho_i)."

Proof (quoted, by induction):

> "Trivially true for n = 1; furthermore, assuming the result is true for the n-1 case,
> Lambda^(n)(rho_1 ⊗ ... ⊗ rho_n) = sum_{B⊆N} (-1)^{|B|} rho_B
> = sum_{B⊆N, 1∉B} (-1)^{|B|} rho_B + sum_{B⊆N, 1∈B} (-1)^{|B|} rho_B
> = (Tr(rho_1) 1 - rho_1) ⊗ sum_{B⊆N/{1}} (-1)^{|B|} rho_B
> = ⊗_{i=1}^{n} (Tr(rho_i) 1 - rho_i). □"

### 1.3 Theorem 1 (positivity and 2n-decomposability) and its proof, quoted

> "Theorem 1. Lambda^(n) is a positive map, and is 2n-decomposable."

Definitions quoted from the paper:

> Schmidt number k (following [16]): a bipartite density matrix rho has Schmidt number k if (1) for any decomposition rho = sum_i p_i |psi_i><psi_i|, at least one |psi_i> has Schmidt rank at least k; and (2) there exists a decomposition with all |psi_i> of Schmidt rank no more than k.
>
> "A map Lambda is k-decomposable if we can write Lambda = Lambda_CP ∘ T, where T is the transpose and Lambda_CP(rho) = sum_i V_i rho V_i^† is a completely positive map such that each V_i has rank k."

Proof (the steps as they appear in the fetched text; the displayed LaTeX has been normalised, and the long index sums are abbreviated with "..." where marked):

> Jamiołkowski: let K = H_1 ⊗ ... ⊗ H_n, and A^(n) = (I ⊗ Lambda^(n))(P_+) with P_+ the (unnormalised) projector onto the maximally entangled state on K ⊗ K, P_+ = sum |i_1...i_n i_1...i_n><j_1...j_n j_1...j_n|. Systems are numbered 1..2n with H_{n+r} ≅ H_r. By Lemma 1,
> A^(n) = sum |i_1...i_n><j_1...j_n| ⊗ Lambda^(n)(|i_1...i_n><j_1...j_n|)
>       = ⊗_{k=1}^{n} (1 - P_+)_{k,n+k}   (the product over k of the n two-party factors),
> and taking the partial transpose over systems n+1,...,2n gives
> (A^(n))^{T_B} = ⊗_{k=1}^{n} (1 - V)_{k,n+k},  with V the swap operator.
> "This is a positive operator, as V has eigenvalues ±1. Furthermore, 1 - V has a Schmidt rank 2 decomposition: defining |psi_ij> = |ij> - |ji>, then sum_{i<j} |psi_ij><psi_ij| = sum_{i≠j} |ij><ij| - |ij><ji| = 1 - V. Hence (1 - V)_{k,n+k} is a Schmidt rank 2 operator ... Due to the tensor product structure of A^(n) in (6), it must have Schmidt rank 2n."
> Inversion formula (7): D = (I ⊗ Lambda)(P_+) <=> Lambda(rho) = Tr_A[D(rho^T ⊗ 1)].
> For D = (|psi><psi|)^{T_B} with |psi> of Schmidt rank k, one gets Lambda(rho) = V rho^T V^†, V = sum_i c_i |b_i^*><a_i|, of rank k. "Hence by linearity, for D^{T_B} being positive and having Schmidt rank k, Lambda is k-decomposable. It follows that Lambda^(n) is a 2n-decomposable map."

### 1.4 Consequences stated in the paper

> "For odd n, the coefficient of rho in the expression for Lambda^(n)(rho) is negative, and hence the expression
> Lambda^(n)(rho) + rho = sum_{B ⊂ N} (-1)^{|B|} rho_B   (8)
> is positive. Furthermore, this expression is written only in terms of the reduced density matrices of all of the proper subsystems of an n-partite system. Hence if the above expression is not positive, it follows that the given reduced density matrices are not compatible with an overall state rho."

Criterion (9), quoted: "I_{N\A} ⊗ Lambda_A^(k)(rho) >= 0 is a necessary condition for separability", with |A| = k. Example (10): rho_1 - rho_12 - rho_13 + rho >= 0 is necessary for semi-separable form rho = sum_i p_i rho_1^i ⊗ rho_23^i.

### 1.5 Lemma 3 (tensor powers, n-copy distillation), statement and proof, quoted

> "Lemma 3. I_{1...n} ⊗ Lambda^(n)_{n+1...2n}(rho^{⊗n}) = (I ⊗ Lambda(rho))^{⊗n}."

Proof (quoted, by induction, final lines): "...= (Tr_B(rho) ⊗ 1 - rho)_{1,n+1} ⊗ (I_{2...n} ⊗ Lambda^(n)_{n+2...2n}(rho^{⊗(n-1)})), and hence the result holds by induction."

Paper's conclusion from Lemma 3: I ⊗ Lambda^(n)(rho^{⊗n}) not >= 0 iff (I ⊗ Lambda(rho))^{⊗n} not >= 0 iff I ⊗ Lambda(rho) not >= 0, i.e. iff the reduction criterion is violated. So for n-copy tensor powers and the single-map Lambda^(n) the criterion collapses to the 1-copy reduction criterion (no new information for tensor powers of the reduction map itself).

### 1.6 Weight parameter, tensor powers beyond n

- No weight parameter (-alpha)^{|B|} or (-t)^{|B|} appears. Weight is fixed at 1 throughout.
- Arbitrary n: the paper treats general n in Theorem 1 and Lemma 3, with tensor-power statements only for the single-map composition (Lemma 3). No statement about the rank-<=2 operators C appears.

### 1.7 Werner-state examples and remarks (quoted)

- "None of these maps are completely positive; this is evident from the construction above."
- For the tripartite Werner states, eigenvalues of rho_12 - rho and rho_1 - rho_12 - rho_13 + rho are given in eqs. (11), (12). Conclusion quoted: "...there are states detected by Lambda^(2) that are not detected by Lambda^(1), and vice versa."
- "Interestingly, for the above states for d > 2 all states detected by Lambda^(2) are also detected by Lambda^(1). However no definite conclusions can be drawn..."
- Hall's Section V: "It remains to be seen (although from the above results it seems unlikely) whether there is any hierarchy..."

### 1.8 Hall's related papers

- quant-ph/0607035 (W. Hall, arXiv v1, 05 Jul 2006): "Constructions of indecomposable positive maps based on a new criterion for indecomposability". This is the only Hall arXiv entry with that content. An arXiv search for the exact title "A new criterion for indecomposability of positive maps" returned nothing. It may be a journal title for the same work, or an unposted version. Not verified; flagged.

  Main criterion, Theorem 2 (quoted): "Suppose Lambda: B(H) -> B(H) is a positive map of the form Lambda(rho) = sum_{m,n=1}^{N} lambda_{mn} V_m rho V_n^† (12), where the matrix L defined by lambda_{mn} is Hermitian, and the set {V_k} forms a basis for a subspace V ⊂ B(H) such that the subspace W(V) ⊂ H ⊗ H ... has the property that for all Q ∈ B(H) positive, there exists |psi> ∈ W(V)^⊥ such that <psi|Q^{T_B}|psi> > 0. Then if L has a negative eigenvalue, then Lambda is not a decomposable map."

  Theorem 1 of that paper is Størmer's decomposability criterion (quoted). Lemma 1 there: decomposable positive maps have witness W = P + Q^{T_B} with P, Q positive.

- Theorem 3 of that paper (quoted, citing [30]): the reduction map R(sigma) = sum_{0≤k<l≤d-1} A_{kl} sigma^T A_{kl}^† with A_{kl} = |k><l| - |l><k|, i.e. the reduction map is decomposable.

- Hall's other arXiv entries (scanned via arXiv API, author "Hall, W"): none on positive maps or separability other than the two above. Entries by "Michael J. W. Hall" and "Randall W. Hall" are different people.

---

## 2. Papers generalising the multipartite reduction criterion (weighted sums, Schmidt-number / k-positivity)

Result: no paper was found that cites Hall (quant-ph/0504154) and generalises Lambda^(n) to weighted alternating sums sum_B w^{|B|} rho_B, nor to k-positivity / Schmidt-number versions of Lambda^(n). Search covered arXiv API (title/abstract terms) and two web searches. Not exhaustive: no citation index was available.

Closest relevant items found:

- quant-ph/0312185 (Albeverio, Chen, Fei): "Generalized reduction criterion for separability of quantum states". Bipartite, realignment-based. Quoted abstract: "The new separability criterion naturally generalizes the reduction separability criterion introduced independently in ... [Horodecki PRA 59 4206] and [Cerf, Adami, Gingrich PRA 60 898]." Not Hall's multipartite form.

- 2607.23416, 2607.21367, 2607.24479, 2607.24309, 2608.02647 (section 3 below): these are the weighted alternating-sum partial-trace inequalities for Werner states. They are the actual generalisations of the weight-alpha sum q_alpha^{(n)}, with rank-<=2 restrictions.

- 2310.05726 (P. Costa Rico, "New Partial Trace Inequalities and Distillability of Werner States", arXiv Oct 2023): translates distillability of Werner states into partial-trace inequalities, gives the 2-distillability bound alpha >= -1/4 (cited in FGP as Ric25 and in FGP as RW26 for -1/3).

- 2502.17697 (A. Rico, "State-witness contraction", arXiv Feb 2025): "find new witnesses detecting k-copy distillability". This is a k-copy witness construction, not an alternating-sum criterion.

- 1906.04517 ("The Non-m-Positive Dimension of a Positive Linear Map"): abstract not checked in this pass. Not used.

Nothing in these papers was verified to say "Sum_S c_S rho_S ⊗ I >= 0 for states of Schmidt rank <= r" in the form requested. Such a statement is the rank-restricted version that Song–Chen Theorem 1 and Bharti et al. Eq. (4) express in terms of q_k(alpha, C) with rank C <= 2. That is the nearest equivalent.

---

## 3. Song–Chen (arXiv 2607.23416) and Fu–Gao–Park (arXiv 2607.21367)

### 3.1 Song & Chen, "A partial-trace matrix inequality and Werner-state distillability" (Zhiwei Song, Lin Chen)

Convention (eq. (1)), quoted: "rho_{alpha,d} = (I_{d^2} + alpha F_d)/(d^2 + alpha d), -1 <= alpha <= 1."

Known thresholds (quoted from Intro): "The state rho_{alpha,d} is separable, equivalently PPT, exactly when alpha >= -1/d [39]. It is already one-copy distillable when alpha ∈ [-1, -1/2) [40, 41]. Thus, the remaining problem is to decide the n(>=2)-copy distillability of NPT Werner states for alpha ∈ [-1/2, -1/d)."

Theorem 1 (quoted, from Refs. [45, Thm 1] and [46, Thm V.1]): "Let H = H_1 ⊗ ... ⊗ H_n, Dim H_i = d_i. For alpha ∈ R and C ∈ L(H), define q^{(n)}_alpha(C) := sum_{J ∈ P({1,...,n})} alpha^{|J|} ||Tr_J C||_F^2, (2) where P({1,...,n}) is the power set, Tr_J denotes the partial trace over the tensor factors indexed by J, and Tr_∅ C = C. Then for d >= 2 and -1 <= alpha <= 1, the Werner state rho_{alpha,d} is n-copy distillable if and only if there exists C ∈ L((C^d)^{⊗n}) with rank C <= 2 such that q^{(n)}_alpha(C) < 0."

Theorem 5 (quoted, main result, sharp rank-two inequality): "If C ∈ L(C^m ⊗ C^n) and rank C <= 2, then q^{(2)}_{-1/2}(C) in (3) is nonnegative, equivalently, ||Tr_A C||_F^2 + ||Tr_B C||_F^2 <= 2||C||_F^2 + (1/2)|Tr C|^2. (29) Consequently, for every d >= 2 and -1 <= alpha <= 1, the Werner state rho_{alpha,d} defined in (1) is two-copy undistillable if and only if alpha >= -1/2. In particular, for d >= 3, every Werner state with -1/2 <= alpha < -1/d is NPT and two-copy undistillable."

Proposition 8 (quoted, rank-one case for every n): "If C ∈ L(H) has rank one, then q^{(n)}_{-1/2}(C) >= 2^{-n} ||C||_F^2 > 0."

Open-problem statements (quoted, Section IV "Outlook: the general n-copy problem"):

> "Theorem 1 converts the higher-copy distillability problem for Werner states into a family of rank-constrained partial-trace inequalities. As recalled in the Introduction, the unresolved one-copy-undistillable regime reduces to the endpoint alpha = -1/2. Hence, for every n >= 3, the n-copy undistillability of the endpoint Werner state follows if q^{(n)}_{-1/2}(C) >= 0 holds for every C with rank C <= 2. (37)"

> "It remains to treat rank-two matrices. The two-copy proof does not extend directly because the simultaneous parity decomposition becomes more complicated. For n = 3, the even-parity sectors are (+++), (+--), (-+-), (--+). For general n, there are 2^{n-1} even-parity sectors, producing several coupled obstruction terms rather than the single term controlled by Lemma 4. A proof for arbitrary n should therefore control these sectors collectively in a spectator-stable way."

Status as stated: n = 2 solved (Thm 5); n >= 3 with rank two open (the paper says "It remains to treat rank-two matrices" for n>=3). The rank-one case is proved for all n (Prop 8).

Proof of Theorem 5 (quoted, complete): "Consider the form of C in (16), by applying Lemma 4 to |w>, the right-hand side is nonnegative. This proves q^{(2)}_{-1/2}(C) >= 0, which is equivalent to (29)." (Lemma 4 is the projection-decomposition lemma, not reproduced here.)

### 3.2 Fu, Gao, Park, "A solution to 2-copy distillability of Werner states" (arXiv 2607.21367)

Convention (quoted, eq. in Intro): "rho_alpha = rho_alpha^{(d)} := (I_{d^2} + alpha F_d)/(d^2 + alpha d), alpha ∈ [-1,1]". This is identical to Song–Chen eq. (1).

Known thresholds (quoted): "rho_alpha is PPT, rho_alpha is separable, and alpha ∈ [-1/d, 1]... Moreover, rho_alpha is 1-copy distillable if and only if alpha ∈ [-1, -1/2) [Tom85, DCLB00]. Thus, for d >= 3, the unresolved Werner regime is the NPT but 1-copy-undistillable interval -1/2 <= alpha < -1/d."

Main Theorem 1.1 (quoted verbatim): "For every d >= 2, the Werner state rho_alpha is 2-copy undistillable if and only if -1/2 <= alpha <= 1. In particular, it is NPT and 2-copy undistillable whenever -1/2 <= alpha < -1/d."

Summary statement (quoted, Section 4): "Theorem 1.1 shows that the 2-copy distillability threshold coincides exactly with the 1-copy threshold: rho_alpha is 2-copy distillable iff alpha < -1/2."

Proof structure (quoted outline): the proof reduces to alpha = -1/2 ("To prove Theorem 1.1, the only new undistillability statement that must be established is the boundary case alpha = -1/2"), then uses Lemma 3.1 (block-operator inequality), Lemmas 3.2–3.4 (zeroth/first/second variation of the restricted antisymmetric projection), Theorem 2.4 (sup over Schmidt-rank-2 test vectors of <psi|Q|psi> = 1/2). The paper states: "It is important to stress that 2-copy undistillability is not yet NPT bound entanglement."

Higher-copy status (quoted): "The immediate further question is the r-copy problem for general r >= 3. At the endpoint, this asks whether <psi|(rho_{-1/2}^Gamma)^{⊗r}|psi> >= 0 for every SR(psi) <= 2 for all r >= 3. A positive answer for every r would imply NPT bound entanglement within the Werner family. This problem still remains open."

### 3.3 Reconciling the two statements (user's request, item 3)

- Same alpha convention in both: rho_alpha = (I + alpha F)/(d^2 + alpha d). Song–Chen Thm 5 and Fu–Gao–Park Thm 1.1 both give 2-copy undistillable iff alpha >= -1/2 (FGP also state alpha <= 1, the domain).
- "2-copy distillable iff 1-copy distillable": 1-copy distillable iff alpha ∈ [-1, -1/2) (Tom85, DCLB00, quoted in both). 2-copy distillable iff alpha < -1/2 (FGP Section 4). These are the same interval, so both statements hold.
- With the user's weight: q_k(t, C) = sum_J (-t)^{|J|} ||Tr_J C||^2 is q^{(k)}_alpha with alpha = -t. Then "2-copy undistillable iff alpha >= -1/2" is "2-copy undistillable iff t <= 1/2", and the user's domain t in (0, 1/2] lies entirely in the undistillable regime at n = 2. Thus q_2(t, C) >= 0 for rank <= 2 C and t in (0, 1/2] is the content of Song–Chen Thm 5 (its 2-copy case) and FGP's Theorem 1.1, applied with alpha = -t.
- Caution: the user's rank-restriction and form match q^{(n)}_alpha of Song–Chen only if the sum runs over all subsets J including J = empty (Tr_empty C = C), as in Song–Chen eq. (2).

### 3.4 Related 2026 preprints (verified abstracts; full texts fetched)

- Bharti, Gajjala, Haug, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions" (arXiv 2607.24479). Quoted abstract: "...for every rank-at-most-two operator, the sum of the squared Hilbert–Schmidt norms of its two partial traces is bounded by twice its squared Hilbert–Schmidt norm plus one half of the squared modulus of its trace. This implies that a Werner state rho_alpha is two-copy distillable if and only if alpha < -1/2." Their k-copy criterion (quoted): "rho_alpha is k-copy distillable exactly when q_k(alpha, C) < 0 for some C of rank at most two." Endpoint conjecture (quoted, Eq. (4)): "q_k(-1/2, C) >= 0 for every k >= 1 and every rank C <= 2." Also: "the unrestricted endpoint conjecture is equivalent to 2-positivity of every tensor power of Phi_d" (Eq. (21)). Status: "...to the unresolved three-copy endpoint" (verbatim, from their Section II). The general-k problem is stated as open in their text (paraphrase, not quoted).
- Fraser, Huber, Pozsgay, Vona, "On the two-copy distillability of Werner states and a new partial trace inequality" (arXiv 2607.24309). Quoted abstract: "for all C ∈ M_{d1 d2}(C) of rank at most r <= d1 d2, ||tr_1(C)||_F^2 + ||tr_2(C)||_F^2 <= r ||C||_F^2 + (1/r)|tr(C)|^2. A result by Costa Rico on the equivalence of this inequality with two-copy undistillability at r = 2 then settles Problem 5... Furthermore, we show that rho(d,alpha) is two-copy undistillable for every d >= 2, if and only if alpha >= -1/2."
- Wu, Zou, "Sharp Plücker Geometry for Three-Copy Werner Distillation" (arXiv 2608.02647). Quoted abstract: "We analyze the first unresolved three-copy Werner endpoint... Together these inequalities prove endpoint nonnegativity for every positive semidefinite rank-two coefficient operator and for the complete normal rank-two sector in arbitrary finite local dimensions. For genuinely nonnormal operators, an exact crossed-Gram criterion proves nonnegativity when one local outpu-input support overlap is at most two, including every system with a qubit-sized factor..." So n = 3 is partially proved (PSD rank-two, normal rank-two, nonnormal with extra conditions). Full n = 3 endpoint not claimed.
- Costa Rico, arXiv 2310.05726: earlier partial-trace reformulation; 2-distillability bound alpha >= -1/4.

---

## 4. Convention cautions for Hall vs Song–Chen (for reconciliation)

- Hall: rho_B keeps B, traces N \ B, weight (-1)^{|B|}.
- Song–Chen: Tr_J traces J, weight alpha^{|J|}.
- Under J = N \ B: Hall's sum = (-1)^n sum_J (-1)^{|J|} Tr_J-type terms, so Hall's weight-1 map is the Song–Chen form with alpha = -1, times (-1)^n, up to padding. Hall's weight-1 case (alpha = -1) corresponds to t = 1 in the user's convention, outside (0, 1/2]. Hall's paper therefore does not reach the user's range, and no Hall result gives the t-weighted positivity.
- Hall's Lemma 3 shows the tensor-power property only for the single-map composition. It does not give the rank-<=2 restriction that Song–Chen and Bharti et al. need.

## 5. Not verified / gaps

- "A new criterion for indecomposability of positive maps" (Hall): no arXiv entry with that title found; quant-ph/0607035 is the candidate. Flagged.
- Citing papers that generalise Hall's Lambda^(n) to weighted sums or Schmidt-number k-positivity: none found in arXiv or web search. Flagged as not found, not as nonexistent.
- Hall's published version (PRA 72, 022311) was not fetched; the arXiv v2 text was used.
- Song–Chen and Fu–Gao–Park are 2026 preprints; statements are as posted, not refereed.
- No proofs or calculations were performed; quoted proofs are from the fetched texts.

Sources (fetched):
- https://arxiv.org/html/quant-ph/0504154 ; https://arxiv.org/abs/quant-ph/0504154
- https://arxiv.org/html/quant-ph/0607035
- https://arxiv.org/html/2607.23416 ; https://arxiv.org/html/2607.21367
- https://arxiv.org/html/2607.24479 ; https://arxiv.org/html/2607.24309 ; https://arxiv.org/html/2608.02647
- https://arxiv.org/abs/2310.05726 ; https://arxiv.org/abs/2502.17697 ; https://arxiv.org/abs/quant-ph/0312185
