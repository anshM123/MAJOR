
# TRANSFERS12: literature extraction (Werner endpoint, k >= 4)

Scope: verbatim extraction only. No proofs, no calculations. Quotes are taken from the arXiv HTML (for 2607.24479, 2608.02647, 2607.24309) and the arXiv PDFs (quant-ph/0204159, quant-ph/0302102) fetched on 2026-11-29. Text was extracted with a plain HTML-to-text script and `pdftotext`; math is quoted in the paper's own LaTeX (from the HTML alttext). Working copies: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit12/`.

---

## 1. Bharti, Gajjala, Haug, arXiv:2607.24479

Title (HTML): "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions".

### 1a. Section 3: exact reformulations

Notation: Phi_{alpha,d}(X) = Tr(X) I_d + alpha X (eq. 19); Choi J(Phi_{alpha,d}) = I_{d^2} + alpha |Omega_d><Omega_d| (eq. 20). Phi_d := Phi_{-1/2,d}, Phi_d(X) = Tr(X) I_d - (1/2) X (eq. 21).

**Theorem 3.1 (Map formulation).** "For fixed integers d>=2 and k>=1, and for alpha in [-1,1], the following are equivalent:
(1) rho_alpha is k-copy undistillable;
(2) Phi_{alpha,d}^{tensor k} is 2-positive;
(3) q_k(alpha,C) >= 0 for every C in L((C^d)^{tensor k}) with rank C <= 2.
In particular, the unrestricted endpoint conjecture is equivalent to 2-positivity of every tensor power of Phi_d."

Note the paper's proof of (1)<=>(2) is "Choi matrices multiply under tensor products after the canonical unitary regrouping..."; (2)<=>(3) is cited as "Proposition 2.2". Not reproduced here (proof).

**Definition of the hierarchy (Section 3.2).** Fix k>=1, unit psi in U_1 tensor ... tensor U_k tensor Q, Q = C^2, with
rho_Q = Tr_{U_1...U_k} |psi><psi| = (1/2) I_Q  (eq. 22).
H_k(psi) := I + sum_{emptyset != J subseteq [k]} 2 (-1/2)^{|J|} rho_{JQ} tensor I_{J^c}  (eq. 23),
equivalently H_k(psi) = 2 (Phi_{U_1} tensor ... tensor Phi_{U_k} tensor id_Q)(rho), Phi_U(X) = Tr(X) I_U - X/2 (eq. 24).

Lemma 3.2 (Marginal contraction): "<delta, (rho_{JQ} tensor I_{J^c}) delta> = (1/2) ||Tr_J C||_2^2" (eq. 26), with C = sum_{r=1}^2 |e_r><d_r|, psi = (1/sqrt 2) sum_r e_r tensor q_r, delta = sum_r d_r tensor q_r (eq. 25).
(Lemma, not a reformulation. It is the identity used in Thm 3.3.)

**Theorem 3.3 (Qubit-marginal formulation).** "For fixed U_1,...,U_k, the following are equivalent:
(1) q_k(-1/2, C) >= 0 for every C in L(U_1 tensor ... tensor U_k) with rank C <= 2;
(2) H_k(psi) >= 0 for every unit vector psi satisfying Equation 22.
More precisely, for C, psi, delta as in Equation 25,
<delta, H_k(psi) delta> = q_k(-1/2, C)  (eq. 28)."

First operators (eqs. 29-31): H_1(psi) = I - rho; H_2(psi) = I - rho_{1Q} tensor I_2 - I_1 tensor rho_{2Q} + (1/2) rho; H_3(psi) = I - sum_{i=1}^3 rho_{iQ} tensor I_{i^c} + (1/2) sum_{1<=i<j<=3} rho_{ijQ} tensor I_{{i,j}^c} - (1/4) rho.

The paper states: "The positive-operator theorem proved in Section 5 is precisely H_2(psi) >= 0. By Theorem 3.3, universal positivity of Equation 31 would solve the three-copy endpoint."

**Recursion (Section 3.3, eq. 32).** q_S(alpha,C) := sum_{J subseteq S} alpha^{|J|} ||Tr_J C||_2^2, and
q_[k](alpha,C) = q_[k-1](alpha,C) + alpha q_[k-1](alpha, Tr_k C).

### 1b. Why the two-copy proof does not induct (all sentences)

From the abstract: "The two-copy proof does not formally induct, because partial trace can increase rank and 2-positivity is not generally preserved by tensor products."

From Section 3.1: "There is no general principle asserting that the tensor product of two 2-positive maps is again 2-positive."

From Section 3.3, verbatim: "At alpha = -1/2, the second term has the unfavorable sign. More importantly, partial trace does not preserve the rank-two class: already a rank-one maximally entangled projection can have a full-rank partial trace. The first term in Equation 32 also retains the last system as a spectator. Hence an induction that merely invokes the (k-1)-copy theorem would apply that theorem outside its hypotheses. In the map formulation, the same obstruction is the absence of a general tensor-product closure law for 2-positive maps."

From the concluding discussion (Section 10 area): "They also prevent a misleading induction. The map Phi_d tensor 2 is 2-positive, but tensoring it with another copy of Phi_d is precisely the new assertion to be proved; it cannot be assumed. Likewise, the recursion for q_k applies the lower-copy form to partial traces whose rank may be arbitrarily larger than two."

### 1c. Section 8: exact tensorization for structured witnesses

Lemma 8.1 (Rank-one witnesses): "For every k>=1, every alpha in [-1,1], and every operator C of rank at most one, q_k(alpha,C) >= 0." (eq. 76)

**Proposition 8.2 (Exact block factorization).** "Let P = {B_1,...,B_m} be a partition of [k], and suppose C = C_{B_1} tensor ... tensor C_{B_m}, C_{B_r} in L(tensor_{i in B_r} H_i). Then
q_k(alpha,C) = prod_{r=1}^m q_{|B_r|}(alpha, C_{B_r})."  (eq. 78)

**Theorem 8.3 (Rank-two cores on at most two copy blocks).** "Let C be nonzero with rank C <= 2 and suppose it admits a factorization (77). If every factor of rank two is supported on a block of cardinality at most two, then
q_k(alpha,C) >= 0 for every alpha in [-1/2, 1]. (eq. 79)
In particular, such a C cannot witness k-copy distillability at the endpoint."

**Corollary 8.4 (Copy-irreducibility of a possible counterexample).** "If q_k(-1/2,C) < 0 for some rank-two C, then no tensor decomposition of C consists entirely of rank-one factors or localizes its unique possible rank-two factor to one or two copy blocks."

Paper's caveat after Cor 8.4: "The theorem does not assume that the rank-one blocks are single-copy operators; they may themselves act on arbitrarily many copies." and "No canonical finest tensor factorization is asserted."

### 1d. gamma_k construction and values

Abstract: "Second, we construct explicit constants gamma_k > 0 such that alpha >= -gamma_k implies k-copy undistillability in every dimension."

Intro, eq. (6): "For each k >= 2, let gamma_k be the unique zero in (0,1/2] of the polynomial p_k defined in Equations 85 and 86 below." Result: alpha >= -gamma_k implies rho_alpha is k-copy undistillable in every dimension.

Values (eq. after 6): gamma_2 = 1/2, gamma_3 = 1/6, gamma_4 ~ 0.1241036, gamma_5 ~ 0.0981112; and (eq. 7) k gamma_k -> arsinh(1/2) = log((1+sqrt5)/2).

Definition of p_k (for a in [0,1/2]):
- k = 2m+1 >= 3: p_{2m+1}(a) := 1 - 2 sum_{l=0}^{m-1} binom(2m+1, 2l+1) a^{2l+1}   (eq. 85)
- k = 2m >= 2: p_{2m}(a) := 1 + 2 a^{2m} - sum_{1<=j<m, j odd} binom(2m,j)(2 a^j + a^{2m-j}) - 1_{m odd} (3/2) binom(2m,m) a^m   (eq. 86)
Example given: p_2(a) = (1-a)(1-2a).

Remarks from the paper: "For k=2, the bound is exact and recovers Corollary 1.2. For k>=3, it gives a rigorous extension but does not close the interval [-1/2, -gamma_k)." and "The constants gamma_k are certified lower bounds for the unknown sharp k-copy threshold, not claims of optimality when k>=3."

Also: "Pablo Costa Rico proved endpoint positivity for a nontrivial three-copy subclass: self-adjoint rank-two operators with one positive and one negative eigenvalue [5, Proposition 3]. The general rank-two three-copy form, and hence the entire interval between -1/2 and -gamma_3 = -1/6, remains unresolved by the present argument."

Two-copy input used: "The sharp sum inequality proved here and the difference inequality of Costa Rico [5, Theorem 2] give" (eqs. 81-82): A_J + A_{J^c} <= 2N + (1/2) T and |A_J - A_{J^c}| <= 2N - (1/2) T, with N = ||C||_2^2, T = |Tr C|^2, A_J = ||Tr_J C||_2^2.

### 1e. Open problems (verbatim)

"The central unresolved question is still the endpoint q_k(-1/2,C) >= 0 for unrestricted rank-two C and k >= 3. A proof for all k would establish NPT bound entanglement in the Werner family. A counterexample for some finite k would instead exhibit strictly collective distillability requiring more than two copies. The three-copy operator Equation 31, together with the copy-irreducibility constraint Corollary 8.4, is a concrete next target."

Also: "Other directions remain worthwhile independently of the many-copy problem."

---

## 2. Gurvits and Barnum, quant-ph/0204159 (PRA 66, 062311 (2002))

Title: "Largest separable balls around the maximally mixed bipartite quantum state".
Setting (Sec. I/II): unnormalized states of an M tensor N system, "as positive semidefinite M x M block matrices, with N x N blocks".
Norms: ||X||_2 is the Frobenius norm.

**Theorem 1 (as printed, pdf p.~3):** "The matrix I + Delta is separable for all hermitian Delta with ||Delta||_2 <= 1."

**Corollary 3 (largest Frobenius ball for density matrices):** "Suppose that A is a normalized density matrix of a bipartite system with total dimension d = NM, i.e. sum_{1<=i<=d} lambda_i = 1 and lambda_i >= 0. If ||A - (1/d) I||_2^2 = ||lambda - (1/d) e||_2^2 <= 1/(d(d-1)) =: r^2 then A is separable. r is the largest such constant."
Remark in paper: "Corollary 3 says that rho is separable if its purity is less than or equal to 1/(d-1)."

**Use by Wu-Zou / Tomar (the statement the user asked me to check).** The form "I - (1/2)|omega><omega| is separable when ||(1/2) omega omega^dagger||_2 <= 1" is exactly Theorem 1 with Delta = -(1/2) omega omega^dagger, which is Hermitian and has the Frobenius hypothesis of Theorem 1. So the statement is an instance of Theorem 1, not a separate result. Note: Theorem 1 is a statement about the ball radius in Frobenius norm for the unnormalized identity; it does not by itself say the ball is largest for the operator I - (1/2)omega omega^dagger in the normalized sense used elsewhere.

**quant-ph/0302102** (Gurvits, Barnum, "Separable balls around the maximally mixed multipartite quantum states", PRA 68, 042312 (2003)): multipartite generalization. Its Theorem 1 is weaker in form: "Let H_1, H_2 have dimensions n_1, n_2. If an unnormalized density matrix rho: H_1 tensor H_2 -> H_1 tensor H_2 satisfies the inequality ||rho - I||_2 <= a/sqrt2 then it is PSD(n_1) tensor G(n_2, a)-separable." This is separability with respect to a different cone (PSD x G), not full separability. Do not use it as the full-separability statement. Its Corollary 3 (multipartite, normalized) is garbled in the text extraction; not quoted.

---

## 3. Wu and Zou, arXiv:2608.02647

Title: "Sharp Plücker Geometry for Three-Copy Werner Distillation". Authors: Tianhao Wu, Qiran Zou (National University of Singapore).

### 3a. Reference [29], "Theorem A"

Reference [29] in the paper is: T. C. Fraser, F. Huber, B. Pozsgay, and I. Vona, "On the two-copy distillability of Werner states and a new partial trace inequality", arXiv:2607.24309 (2026).

Theorem A in arXiv:2607.24309 (verified from its HTML): "Let d_1, d_2, r be positive integers with 1 <= r <= d_1 d_2, and let C in M_{d_1 d_2}(C) have rank at most r. Then
||tr_1(C)||_F^2 + ||tr_2(C)||_F^2 <= r ||C||_F^2 + (1/r) |tr(C)|^2."  (eq. 4)
Title of Thm A: "Rank-constrained partial-trace inequality." Proved in Section 8 of that paper.

Use in Wu-Zou: their proof of Lemma-level step cites "the two-copy endpoint theorem [29, Theorem A]" for the term sum over a of <xi_a, W_{d_j} tensor W_{d_k} xi_a> >= 0, and for "every summand is nonnegative by the arbitrary-dimension two-copy endpoint theorem [29, Theorem A]." At r = 2 Theorem A is the rank-two two-copy inequality that BGH quote as eq. (81) (sum form). Note: the Fraser et al. theorem as quoted gives the two-copy endpoint with the constant 1/r = 1/2 on |tr C|^2 and coefficient r = 2 on the Frobenius term, matching BGH eq. (81).

### 3b. Section 8, Proposition 8.1 (verbatim)

"Proposition 8.1 (Nonnormal equality at rank two and negativity at rank three). Let m >= 2, assume the local dimensions contain a 2 x 2 x m subspace, and define
C_m = E_{01} tensor E_{01} tensor I_m / sqrt(m).
Then C_m is nonnormal, rank C_m = m, ||C_m||_2 = 1, and
q_3(C_m) = 1 - m/2.  (45)
In particular, C_2 is a genuinely nonnormal rank-two equality operator, whereas q_3(C_3) = -1/2."

Proof is one step (product factorization of q_3 plus the Frobenius/trace values) and a direct check that C_m C_m^dagger and C_m^dagger C_m differ. Not reproduced.

Context sentence (Section 8.3 summary): "Proposition 8.1 supplies a genuinely nonnormal rank-two equality and a rank-three negative continuation, while Proposition 8.3 rules out an arbitrary-rank extension of the positive result."

Context sentence (end of Section 7): "Consequently, any negative rank-two endpoint witness, if exists, must be genuinely nonnormal. Its initial and final two-planes must be distinct and product-ray-free; their local output-input overlap must exceed two at every site; no local partial trace may vanish; and the operator must lie outside the crossed locally orthogonal product-code sector."

---

## Five most useful statements

1. BGH Thm 3.3: "<delta, H_k(psi) delta> = q_k(-1/2, C)" with H_k(psi) = I + sum_{J != empty} 2(-1/2)^{|J|} rho_{JQ} tensor I_{J^c}, valid for unit psi with rho_Q = I_Q/2, so the endpoint is exactly H_k(psi) >= 0 for all such psi.
2. BGH Sec. 3.3: the induction obstruction, in their words: "partial trace does not preserve the rank-two class: already a rank-one maximally entangled projection can have a full-rank partial trace", and "an induction that merely invokes the (k-1)-copy theorem would apply that theorem outside its hypotheses."
3. BGH Thm 8.3 / Cor 8.4: the factorization theorem covers only witnesses whose rank-two factor sits on at most two copy blocks; their Cor 8.4 says that a negative witness cannot be localized that way: "If q_k(-1/2,C) < 0 for some rank-two C, then no tensor decomposition of C consists entirely of rank-one factors or localizes its unique possible rank-two factor to one or two copy blocks."
4. Gurvits-Barnum quant-ph/0204159 Thm 1: "The matrix I + Delta is separable for all hermitian Delta with ||Delta||_2 <= 1." Cor 3: ||A - I/d||_2^2 <= 1/(d(d-1)) implies A separable, and r is the largest such constant (normalized density matrices, d = NM). The I - (1/2)omega omega^dagger statement is Thm 1 with Delta = -(1/2) omega omega^dagger.
5. Wu-Zou Prop 8.1 (eq. 45): q_3(C_m) = 1 - m/2 for C_m = E_{01} tensor E_{01} tensor I_m/sqrt(m), which gives a genuinely nonnormal rank-two equality operator C_2 (q_3(C_2) = 0) and q_3(C_3) = -1/2; and Ref [29] Theorem A is Fraser-Huber-Pozsgay-Vona arXiv:2607.24309, Thm A: ||tr_1 C||_F^2 + ||tr_2 C||_F^2 <= r||C||_F^2 + (1/r)|tr C|^2 for rank C <= r.

## Gaps and caveats

- Section 1 of BGH (intro, induction sentences) quoted from the abstract and sections 3.1, 3.3, 10 only. The HTML text was extracted without the bibliography for [5], [18] etc.
- Gurvits-Barnum multipartite Corollary 3 garbled in extraction; not quoted.
- Tomar's paper (repo file TOMAR26A.md) was not checked; the "I - (1/2)|omega><omega|" form is attributed to Wu-Zou as the user specified. Wu-Zou restate the Gurvits-Barnum ball theorem in Sec. 5 (text near their line 942 in the HTML extraction) as: "every operator I + Delta >= 0 with Delta = Delta^dagger and ||Delta||_2 <= 1 is separable ... [54, Theorem 1]". Note the extra hypothesis I + Delta >= 0 in Wu-Zou's restatement; the Gurvits-Barnum Theorem 1 as printed in the PDF has no positivity hypothesis. Whether the positivity hypothesis matters for the I - (1/2)omega omega^dagger case was not checked.
- Proofs were not reproduced, as instructed.
