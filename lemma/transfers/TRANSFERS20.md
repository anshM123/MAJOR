# TRANSFERS20: literature extraction on claimed all-n proofs of NPT bound entanglement for Werner states

Scope: extraction only. No proofs or calculations were redone here. Quotations come from fetched text: ar5iv HTML for quant-ph/0608250, quant-ph/0609050, arXiv:0709.3835 and arXiv:0711.2613; the arXiv PDF of Hiroshima v1 (arXiv:0802.0329v1). Abstract and history data come from the arXiv abstract pages. Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit20/` and were treated as untrusted and not executed. This file did not exist before this run, so it was created rather than appended.

Title corrections against the brief:
- quant-ph/0608250 is titled "NPPT Bound Entanglement Exists" (R. Simon). It is a single version (submitted 31 Aug 2006, 4 pages). It has no arXiv revision.
- quant-ph/0609050 is titled "NPT Bound Entanglement- The Problem Revisited" (I. Chattopadhyay, D. Sarkar). It has v1 (6 Sep 2006) and v3 (18 Sep 2006). Its abstract page does not mark it withdrawn. A search summary that called it withdrawn is wrong.

---

## 1. Simon, quant-ph/0608250 ("NPPT Bound Entanglement Exists")

### Claimed results (verbatim)
- Theorem 1: "All one-copy undistillable Werner states, that is all ρ_α's in the entire range 1/d ≤ α ≤ 1/2, are two-copy undistillable."
- Theorem 2: "The one-copy 2-positive (ρ_α^{T_B})^{⊗n}'s in the entire parameter range 1/d ≤ α ≤ 1/2 are n-copy 2-positive, for all n. That is, these one-copy undistillable NPPT Werner states ρ_α are n-copy undistillable, for all n, and hence are bound entangled."
- Theorem 3: "Every one-copy undistillable NPPT state in d×d dimensions is bound entangled if it possesses (U_A⊗U_A) symmetry."

The paper has no numbered lemmas. Its steps, in order:

- **Setup.** ρ^{T_B}_α = Id − dαP, with P the projector onto the maximally entangled state. S^{(1)} is the set of pure and mixed states of Schmidt rank ≤ 2. The text states: "This is a convex set whose extremals are all pure states of Schmidt rank 1 or 2." Averaging over the diagonal subgroup U_A ⊗ U_A^* gives Ω^{(1)}. Ω^{(2)} and Ω^{(n)} are built the same way, with the twirl applied to each copy independently.
- **Reduction to extremals (the step the extreme-point critique targets).** The text says: "in view of the convexity of Ω^(1), it is sufficient for the extremals of Ω^(1) to meet this demand. This convexity argument is in essence a recognition of the fact that the real-valued expression Tr(ρ^{T_B}_α σ) is linear in σ."
- **One-copy 2-positivity.** It says the minimum of Tr(ρ^{T_B}σ) over Ω^{(1)} equals (1−2α), so ρ^{T_B} is 2-positive for α ≤ 1/2. The minimizers are the three maximally entangled rank-2 states on {11,22}, {22,33}, {33,11}.
- **Enumeration of extremals (asserted, not derived).** For Ω^{(2)}: "The extremals of Ω(2) are readily enumerated." Then: "At the risk of sounding repetitive, we emphasize that this is a complete enumeration of the extremals of Ω(2)." Type I: (α|kk⟩+β|ll⟩)⊗|ij⟩ and |kl⟩⊗(α|ii⟩+β|jj⟩). Type II: α|kk⟩⊗|ii⟩ + β|ll⟩⊗|jj⟩. For Ω^{(n)}: "Again, the extremals of Ω(n) consist of rank-1 and rank-2 pure states." Type I is |ψ⟩⊗|i,j⟩ with ψ an (n−1)-copy rank-2 state. Type II is |φ1⟩⊗|ii⟩ + |φ2⟩⊗|jj⟩ with φ1, φ2 (n−1)-copy rank-1 states.
- **Two copies.** Type I gives nothing new. For Type II the text uses the Schwarz inequality (Eq. 9) for rank-1 states and concludes that the expectation is nonnegative (Eq. 10).
- **Induction (n−1 to n).** Hypothesis: "⟨ψ|(ρ^{T_B})^{⊗(n−1)}|ψ⟩ ≥ 0 for all rank-2 states of the (n−1)-copy Hilbert space." Type I follows from the hypothesis. For Type II: "The same (n−1)-copy 2-positivity is equivalent to the validity of the Schwartz inequality for (n−1)-copy rank-1 states, and this in turn implies the nonnegativity of the expectation values of (ρ^{T_B})^{⊗n} for type-II states. We have thus proved, by induction, Theorem 2."
- **Generalization (Theorem 3).** Only (U_A⊗U_A) invariance and one-copy 2-positivity are used.

So the key reduction is the claim that the extremals of Ω^{(n)} are pure and are exactly the Type I and Type II vectors listed. The induction uses only that list and the Schwarz step.

### Critiques

- **Brandão–Eisert, arXiv:0709.3835, footnote 1** (attached to their Conjecture 1). Quoted exactly: "Note that recent work on the existence of NPPT bound entangled states has introduced interesting ideas [25], but the argument as such is not correct in its conclusion. To assume that the extreme points of the convex sets constructed in Ref. [25] are pure is a restriction of generality. For a discussion, see also Ref. [2]." Here [25] is Simon quant-ph/0608250. Ref. [2] is R. Horodecki, P. Horodecki, M. Horodecki, K. Horodecki, quant-ph/0702225 (the review). It is not DiVincenzo et al.
- **Pankowski, Piani, M. Horodecki et al., arXiv:0711.2613 (v2, IEEE Trans. Inf. Theory version).** Introduction, quoted exactly: "Unfortunately the proofs given in two of them [40, 41] turned out to have some gaps." Here [40] is Chattopadhyay–Sarkar and [41] is Simon. No mechanism is given. Related material in the same paper. Abstract: "We first show that the maximum overlap can be attained on vectors that are not of the simple product form with respect to cut between two copies." Introduction (Sec. III is referenced): "one cannot solve the problem by showing that the Schmidt rank two states φ2 achieving the maximum are product with respect to cut between the copies." Sec. III.A: "We show that there are nontrivial superpositions of φ2⊗φ1 and φ1′⊗φ2′ which are rank two states and attain equality in the half-property." Fact 1 (Sec. VIII.B): "The projector Q has the half-property if and only if for all states σ of the form (173) which have Schmidt rank ≤ 2 we have p ≤ 1/2. One direction is trivial, the other follows from twirling." This is the twirling reduction Simon also uses, so it is relevant to Simon's route. Pankowski et al. do not say their result refutes Simon's Type I/II list.

---

## 2. Chattopadhyay & Sarkar, quant-ph/0609050 ("NPT Bound Entanglement- The Problem Revisited")

### Claimed result
Abstract: "Under some assumptions with these bounds one could prove the existence of NPT bound entangled states." They work with the Werner family ρ(λ), 1/(d−1) < λ ≤ 1 (their parameterization), and treat two-copy undistillability. The paper concludes: "the problem of existence of NPT bound entangled states remains still open."

### Two-copy argument (Sec. 2.1)
- Observation: for Schmidt rank-2 ψ on two copies, ⟨ψ|I⊗P^+|ψ⟩ is below 2, and a product-form class gives a weaker bound.
- **Assumption 1 (Eq. 3).** Quoted: "For any Schmidt rank two states |ψ⟩ in (H_A⊗H_B)^{⊗2}, ⟨ψ|(kI_{AB}−P^+_{AB})⊗P^+_{AB}+P^+_{AB}⊗(kI_{AB}−P^+_{AB})|ψ⟩ ≤ max{2k, 3k−4}, where k>2." The text adds: "We mention this as our first assumption."
- Eq. (4) then gives a lower bound from Assumption 1, and setting k = 2(1+λ)/λ gives ⟨ψ|(ρ(λ)^{⊗2})^{T_A}|ψ⟩ ≥ 0 for λ ≤ 1.
- **Status of Assumption 1.** The paper's own words: "Our approach is based on some bounds of rank two states that are not closed in [3]." The only support is the Observation, which covers a weaker class.

### n-copy argument (Sec. 2.2)
- Bounds (i) through (m), stated for every m < n+1, are assumed for Schmidt rank-2 states. The text says: "These bounds are not present in [3], however from numerical evidences and also analytically for large classes of Schmidt rank two states we found these are true. Until now we find no exceptional cases that violets these bounds."
- Eq. (5): ⟨ψ|(ρ(λ)^{⊗n})^{T_A}|ψ⟩ ≥ 0 for states that attain all the optimal values of the bounds.
- The extension is conjectural: "Now we conjecture that the above result satisfied by any rank two state from the optimal set is also satisfied by any rank two state." The text also says: "We have tested for a large class of rank two states that satisfied by equation (5)."

### Fixed-basis property (Sec. 3)
For ρ^{⊗N} in a fixed basis, the authors argue the partial-transpose trace is nonnegative. They concede: "However for any Schmidt rank two state (i.e., in any other basis), we are unable to calculate the trace with (ρ^{⊗N})^{T_A} for any N, using the property we have found above."

### Comment in the paper
"Since the assumption made in our first version is strong enough and need not to be satisfied for all rank two states, therefore we dropped this assumption in second version, which is not actually needed for our proof." The v3 text still states Assumption 1 in Sec. 2.1 and uses it for Eq. (4). The comment and the text disagree, and the paper does not say which assumption was dropped. Also: "However that proof is not most general one."

---

## 3. Hiroshima, "Bound entangled states with non-positive partial transpose exist", arXiv:0802.0329 (withdrawn)

### Version history (arXiv abstract page)
- v1: 4 Feb 2008, 12 pages (PDF retrieved)
- v2: 22 Feb 2008, 13 pages (PDF retrieved)
- v3: 10 Mar 2008, marked withdrawn (no PDF)
- v4: 31 Mar 2008, 11 pages (PDF retrieved; not withdrawn)
- v5: 7 May 2008, marked withdrawn. The withdrawal comment reads: "This paper has been withdrawn by the author, due a crucial error in the optimization. For the last one month I have been trying to remove the error, but it seems to take a lot of time so I decided to withdraw this paper for the moment."

### v1 abstract (verbatim)
"It is proven that there exist bound entangled states with non-positive partial transpose (NPPT) by identifying the NPPT yet undistillable region of a parameter of Werner states. As a direct consequence, the classification of bipartite states is completed in terms of entanglement. Furthermore, the result substantiates the nonconvexity of distillable entanglement and the superactivation in a bipartite setting, both of which are shown to be consequences of the existence of NPPT bound entangled Werner states [P. W. Shor, et al., Phys. Rev. Lett. 86, 2681 (2001)]."

### v1 argument (structure as stated)
- Werner state ρ_W(α) = (I − αF)/(d² − dα). Its partial transpose is a multiple of Λ(α) = I − dαP^+ (the normalization is garbled in the extracted PDF and was not checked). The NPPT and 1-copy undistillable range is 1/d < α ≤ 1/2.
- Sec. II writes a Schmidt rank-2 state as ψ_2^{[N]} = Σ_{k=1,2} c_k|ψ_k⟩. The goal is ⟨ψ|Λ(α)^{⊗N}|ψ⟩ ≥ 0 for all such ψ. This is reduced to positive semidefiniteness of a 2×2 block matrix M^{[N]}(α) (Eq. 11). The text gives the two conditions as (A) M_{(1,1)} > 0 and (B) a Schur-type inequality (Eq. 8).
- Sec. III.A (condition A) minimizes over V_1 and x: the minimum is stated as (1−α)^N > 0. The optimization is described as "non-standard" and "algebraic and combinatorial."
- **The key sentence (condition A, after the unconstrained minimum).** "This is the achievable minimum of Ω[N] without constraints [Eqs. (17) and (22)]. If these constraints are taken into account, the true minimum of Ω[N] could be larger than this. However, this is not the case."
- **Same structure for condition B.** "This is the achievable minimum of ∆[N] without constraints [Eqs. (39), (42), (44), and (49)]. If we take the constraints into account, the true minimum of ∆[N] could be larger than this value. However, this is not the case."
- Appendix A proves Eq. (13) (the closed form used for the minimization), with the remark that it holds for N = 1 "apart from the unimportant normalization factor."

The author attributes the withdrawal to "a crucial error in the optimization." The text does not say what the error is. The step that drops the constraints and then asserts the constrained minimum equals the unconstrained one is where the argument is least justified. That is an inference from the text, not something the author has confirmed.

### Related Hiroshima paper
arXiv:1007.1830 (12 Jul 2010, 9 pages): "we compute the expectation value of the partially transposed Werner states by Schmidt rank-2 vectors for NPPT and 1-copy undistillable region. It is the positive polynomial but shown not to be expressed as the sum of squares of polynomials." I did not read its body.

### Other withdrawn NPT claim (for completeness)
arXiv:quant-ph/0103091 (P. Horodecki, 2001), withdrawn: "The paper has been withdrawn by the author due to crucial error in formula (14) which does not satisfy conditions for S(x,y) domain if only d>2." This is a different author and claim, and was not in the brief.

---

## 4. Brandão & Eisert, arXiv:0709.3835 ("Correlated entanglement distillation and the structure of the set of undistillable states")

Version: v3 "replaced with published version" (J. Math. Phys. 49, 042102 (2008), per the Pankowski et al. citation). Sets: 𝒞 is the set of undistillable states, 𝒯 the set of copy-correlated undistillable states, 𝒯_k the k-copy-correlated version.

### Main results
- **Theorem 1.** "The set of copy-correlated undistillable states is equal to the convex-hull of the set of undistillable states: 𝒯 = co(𝒞)." The paper notes the set of undistillable states is "possibly non-convex (a property related to the existence of NPPT bound entanglement [11])."
- **Corollary 1.** 𝒞* = closure of ∪_{k∈ℕ*} 𝒯_k*.
- **Corollary 2.** If ρ ∉ 𝒯, then for every D and every λ ∈ [1/D, 1) there is an SLOCC map with F_D(ω_n) > λ.
- **Theorem 2 (activation).** "For every entangled state ρ ∈ D(H) and every k ∈ ℕ* there is a copy-correlated k-undistillable state σ such that the joint state ρ⊗σ is single-copy distillable, i.e. F_2(ρ⊗σ) > 1/2." The text adds that 𝒞_1 = 𝒯_1, so the Ref. [14] result is a special case.
- **Corollary 3.** For every entangled ρ and every ε > 0 there is a single-copy undistillable σ and undistillable states ρ_i, p_i with ‖σ − Σ_i p_i ρ_i‖_1 ≤ ε, such that ρ⊗σ is single-copy distillable.
- **Lemma 5 (dual cone of 𝒯_k and separability).** Hypothesis: σ⊗(I_4/2 − φ_2) ∈ (𝒯_k)* (Eq. 50). The lemma "makes a connection between separability and the structure of the dual sets." Its conclusion was not extracted in full here. It is the engine of Theorem 2. Section VII states that Lemma 5 "can straightforwardly be applied if we require only that σ⊗(I_4/2 − φ_2) ∈ ∪_k 𝒯_k*."
- **Conjecture 1 (existence of NPPT bound entanglement).** "For every entangled state ρ ∈ D(H) there is an undistillable state σ such that the joint state ρ⊗σ is single-copy distillable, i.e. F_2(ρ⊗σ) > 1/2." The text says this would imply NPPT bound entanglement exists, by taking σ to be PPT bound entangled.

### Section VII (on NPPT bound entanglement), quoted
- "It is clear that if we could prove the validity of Lemma 5 for the full set 𝒯, then Conjecture 1 would in fact be true."
- "However, although the presented methods seem applicable to this question, a significant further step seems to be necessary, and a naive extension of Lemma 5 to 𝒯 does not seem to work."
- The gap is a limit condition: "lim_{ε→0}(n_ε−1)ε = 0 (74). Although it could well be the case that such relation hold, we could not find a way either to prove it nor to disprove it, despite considerable effort."
- "So the question of the existence of NPPT bound entanglement can be related and reduced to the question of the necessity of the convex hull in Eq. (75)."

### Werner states
Brandão–Eisert say nothing about Werner states or about any explicit state family. The only Werner reference is in the bibliography (Vianna & Doherty, PRA 74, 052306 (2006)). Their Simon-related remarks are the footnote quoted in Section 1 above.

---

## The exact failing step in each claimed proof

1. **Simon, quant-ph/0608250 (Theorems 1–3).** The step is the extremal reduction: Tr(ρ^{T_B}σ) is linear, so it suffices to test the extremals of Ω^{(n)}, and those extremals are asserted to be pure and to be exactly the listed Type I/II vectors. Brandão–Eisert identify the failure as this assumption: "To assume that the extreme points of the convex sets constructed in Ref. [25] are pure is a restriction of generality." Pankowski et al. say the proof "turned out to have some gaps" without naming the step. The Ω^{(2)} enumeration is asserted ("complete enumeration") without proof in the text.
2. **Chattopadhyay–Sarkar, quant-ph/0609050.** Two steps carry the claim. The two-copy result rests on Assumption 1 (Eq. 3), an unproven bound over all Schmidt rank-2 states. The n-copy result rests on unproven bounds (i)–(m), applied only to an "optimal set," plus the conjecture that the optimal-set inequality extends to all rank-2 states. Sec. 3 concedes the fixed-basis computation does not extend to other bases. The paper's comment and its Assumption 1 text disagree, as noted in Section 2.
3. **Hiroshima, arXiv:0802.0329 (v1; withdrawn in v3 and v5).** The step, as the v1 text states it, is the optimization: the unconstrained minimum is taken as the constrained one, "If these constraints are taken into account, the true minimum ... could be larger than this. However, this is not the case," for condition A and again for condition B. The author's withdrawal comment ("a crucial error in the optimization") points to this area, but the text does not identify the error. The link is an inference.
4. **Horodecki, arXiv:quant-ph/0103091 (withdrawn 2001, different author).** The stated failing step is formula (14), whose domain condition for S(x,y) fails for d > 2.
5. **Brandão–Eisert, arXiv:0709.3835.** No NPPT claim. The gap is their own open step: the extension of Lemma 5 from 𝒯_k* to the full 𝒯* requires lim_{ε→0}(n_ε−1)ε = 0, which they could not prove. Their footnote also identifies Simon's extreme-point step.
6. **Pankowski et al., arXiv:0711.2613.** No existence claim. Their proved statements are two-copy half-property bounds (≈ 0.7497 < 3/4 for their state), and they show the maximizers need not be product across the cut.
