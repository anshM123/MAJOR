
# TRANSFERS19: literature on k-copy undistillability of the qutrit Werner state at alpha = -1/2

Scope: extraction only. No proofs or calculations were performed. Quotes were checked against ar5iv HTML text, stored under
/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit19/ (untrusted, not executed).

Convention check. Watrous (S + a R, with S,R the symmetric/antisymmetric projectors) is 1-distillable iff a > 3. With the
user's rho ~ I + alpha V, the map is a_W = (1 - alpha)/(1 + alpha), so alpha = -1/2 gives a_W = 3. The user's point is the
d-independent boundary. Clarisse (quant-ph/0510035) writes rho_W = 1 + beta F and states "distillable when beta < -1/2".
Simon (quant-ph/0608250) writes rho^{T_B} = I - d*alpha*P, so his alpha = 1/2 is the user's boundary point.

Caveat. Pankowski et al. work at d = 4 throughout (p0 = 5/14, Q_n = (1/2)(I - (I - (d/2)P+)^{(x)n}) with d/2 = 2). Their
statements are not stated for d = 3, and the d = 3 Q_n, Prop. 1 and Theorem 2 do not transfer automatically.

## 1. Pankowski, Piani, M. Horodecki, P. Horodecki, arXiv:0711.2613 (IEEE TIT 56, 4085 (2010))

- Reduction, n copies (Sec. II, eqs. 12-13): with d = 4, Q_n := P_- = (1/2)(I^{(x)n} - (I - (d/2)P+)^{(x)n}), and
  "<phi2|Q_n|phi2> <= 1/2 iff <phi2|rho_W^{(x)n}|phi2> >= 0". The n = 2 case is the "half-property" (eq. 10).
- Recursion (Lemma 1, eqs. 14-15): Q_1 = P+, Q_{n+1} = Q_n (x) Q_1^perp + Q_n^perp (x) Q_1.
- Product-state maximum (Sec. VI.A, eq. 109): sup over product phi1 of <phi1|Q_n|phi1> = lambda_0 = (1/2)(1 - 2^{-n}), which is
  3/8 for n = 2. Equivalent to the spectrum of Q_n^Gamma (eqs. 102-106, lambda_i = (1/2)(1 - 3^i/2^n)).
- Schmidt-rank-2 bound from product bound (eq. 114): sup_{phi2} <phi2|Q|phi2> <= 2 sup_{phi1} <phi1|Q|phi1>, hence <= 3/4 for n = 2
  (eq. 115). The authors state: "this method does not lead to any bound that would hold for all n apart from the trivial bound
  <phi2|Q_n|phi2> <= 1", and Sec. VI.A says "the analysis of n copy case shows that in the limit n -> infinity one obtains a
  trivial result that the overlap does not exceed one."
- Strict improvement (Sec. VII.A, eq. 143): sup_{phi2} <phi2|Q|phi2> < 3/4; Sec. VII.B gives <= 0.74971. The text says the numerical optimum is a constant near 0.7497 (the exact value of the bound in eq. 140 is garbled in the extracted text). The authors give no analytic proof of that constant.
- Reduction to a matrix problem (Sec. IV.A, eqs. 50-52): X = A (x) I + I (x) B with Tr A = Tr B = 0 and
  Tr A^+A + Tr B^+B = 1/d. The half-property becomes sigma_1^2 + sigma_2^2 <= 1/2 for the two largest singular values.
  Theorem 1 (normal A, B, d = 4) and Theorem 2 (rank-2 phi2 whose Q-projection is normal) prove the half-property there.
  Proof mechanism: parallelogram identity |x+y|^2 = 2(|x|^2+|y|^2) - |x-y|^2 (eq. 62), plus Prop. 6 (appendix, eq. 64),
  sup over the second pair of eigenvalues <= (3d-4)/d^2.
- Lemma 2 (eq. 37): sup over Schmidt-rank-2 phi2 of <phi2|P|phi2> = sup over psi in range(P) of (mu1^2 + mu2^2). It "immediately
  generalizes to rank k states". This is the reduction the user asked for (to Schmidt-rank-2 projections onto a subspace).
- Prop. 2 (Sec. VI.C, eq. 118): every rank-one product state attaining the maximum of Q_n has the form
  |phi1> = (x)_i |psi_i>_{A_i} |psi_i^*>_{B_i}, for all n (induction via Ps^{(x)(n+1)}).
- Prop. 3 (eq. 125): for two orthogonal maximizing product states, <phi2|Q_n|phi2> = (1/2)(1 - 2^{-n}) - sqrt(p(1-p)) prod_i (|<psi_i|psi~_i>|^2 - 1/2).
  Equality 1/2 only at p = 1/2 with the two states orthogonal on an odd number of copies and equal on the rest.
- Theorem 3 (Sec. V.C): Schmidt rank <= d/2 on each pair (with the four-term alternative) implies the half-property. Prop. 1: at most
  d/2 "common degrees of freedom" implies the half-property. Prop. 5 and eq. 157 are the bound used in Sec. VII.B (0.74971).
- Gaps (Intro, p. 2): "Unfortunately the proofs given in two of them [40, 41] turned out to have some gaps," where [40] =
  Chattopadhyay-Sarkar quant-ph/0609050 and [41] = Simon quant-ph/0608250. The text does not say what the gaps are.
  "Hiroshima" does not appear in the Pankowski text; no gap is attributed to any Hiroshima paper here.
- Singular-value conjecture for A(x)I + I(x)B: Pankowski state their Theorem 1 and Prop. 6 as proven for normal matrices and
  the d = 4 constraint set. No general multi-copy singular-value conjecture is stated in the text.
- Werner-family context (Intro/Sec. II): "the subsets are decreasing when n increases ... [31] (Watrous) it was shown that this is not
  true. For any n states have been found which are n-copy non-distillable but are (n+1)-copy distillable." Also: "for the
  suspicious Werner states ... numerically checked that they are also two and three copy undistillable [28, 29]", and the
  "subsets ... giving an empty set in the limit of n -> infinity".

## 2. Clarisse, PhD thesis arXiv:quant-ph/0612072 (York, 2006)

- The thesis's abstract and Theorem 1.2.x list are standard. The relevant content is Chapter 2 (k-positive / Schmidt-number
  witnesses, Thm 2.2.x, Lemma 2.2.1-2.2.3) and Sec. 3.x. I did not read the chapter-by-chapter k-copy content in full. Please treat
  the thesis as a pointer to the two papers below.

## 3. Clarisse, PRA 71, 032332 (2005), quant-ph/0403073 ("Characterization of distillability ... positive maps")

- Theorem 1 (Horodecki et al.): rho is distillable iff for some n there are 2-dimensional projectors P, Q with (P(x)Q) rho^{(x)n} (P(x)Q) NPT.
- Theorem 2 (DiVincenzo et al.): with rho = (1 (x) S) P+ and S CP, rho is one-distillable iff T o S is not 2-positive.
- Main Theorem 3 (quote): "A state rho is one-undistillable if and only if (1 (x) Lambda)(rho) >= 0 for all two-decomposable maps Lambda."
  Two-decomposable means Lambda = T o Lambda^CP with Kraus-rank-2 maps V_i A V_i^dagger, from Schmidt-rank-2 vectors. Applying this to
  rho^{(x)k} gives the k-copy version: rho is k-undistillable iff (1 (x) Lambda)(rho^{(x)k}) >= 0 for all two-decomposable Lambda.
- Observation 1: one-distillable sigma has an operator D = |psi><psi|^{T_B} (Schmidt rank 2) with Tr(D sigma) < 0.

## 4. Clarisse, "The distillability problem revisited", QIC 6, 539 (2006), quant-ph/0510035

- Theorem III.1 (Kraus, Lewenstein, Cirac): with P2 the maximally entangled projector, W_X = P2 (x) X^{T_B}. "A state rho acting on H2 is
  n-undistillable if and only if W_{rho^{(x)n}} is an entanglement witness." The text adds that W is decomposable iff rho is PPT.
- Werner conjecture form (Sec. III): for rho_W^{T_B} = 1 - (d/2)P, "the distillability conjecture is equivalent to the statement that there
  exists no Schmidt rank two vector |psi> such that <psi|(rho_W^{T_B})^{(x)n}|psi> < 0 for all n >= 1."
- Numerical evidence for d = 3 (Sec. IV): "The distillability of the Werner states has been studied in two papers [12, 15]. ... distillable
  when beta < -1/2 and n-copy undistillable for beta > -1/d + eps_n ... the range eps_n goes to zero as n goes to infinity. It is however
  conjectured that the Werner states are undistillable for all beta >= -1/2."
- Clarisse on 2- and 4-copy evidence (Sec. IV): "We were able to detect distillability for the Watrous states in eps > 1/d - 1/2 readily
  and exhaustive testing suggest that also the proposed boundary for 2-distillability is correct. This provides very strong evidence that
  the Werner states are 4-undistillable for beta > -1/2." The abstract says: "strong evidence is given that all 1-copy undistillable Werner
  states are also 4-copy undistillable." This is numerical, not a proof, and the convention is beta, with the boundary at beta = -1/2.
- Dual Schmidt-number formulation (Sec. III.A/B): for the k-copy Werner state, the question becomes whether a family of UU*(V_i V_i^* F)-invariant
  states, with coordinates eps and x_1 = eps + delta, is entangled for all small eps and all delta > 0.

## 5. Watrous, PRL 93, 010502 (2004), quant-ph/0312123

- Theorem 1: "For any choice of integers d >= 3 and n >= 1, there exists a d^2 (x) d^2 bipartite mixed quantum state that is distillable but
  not n-distillable." Dimension 9 (x) 9 suffices for all n.
- Construction: rho(eps) = ((d+1+eps)/(d-1)) R_{12} (x) R_{34} + S_{12} (x) S_{34}, with R antisymmetric, S symmetric projectors on
  registers (Alice has 1,3; Bob has 2,4).
- Lemma 2 (not n-distillable): for every d >= 3 and n >= 1 there exists eps > 0 with rho(eps) not n-distillable. The proof is existence-based
  (no explicit eps).
- Lemma 3 (distillable): for every eps > 0 the state is 1-distillable, with Schmidt rank-2 witness |phi> = |1>_1|2>_2(|1>_3|1>_4 + |2>_3|2>_4)
  (up to the paper's exact form). For the Werner-type family alpha R(x)R + S(x)S, "for alpha > 3 the state is 1-distillable"; the witness
  value is (3 - alpha)/2 < 0.
- Discussion (quote): "the (unnormalized) family of Werner states sigma_W(alpha) = S + alpha R ... 1-distillable if and only if alpha > 3.
  The conjecture of Refs. [7, 8] is that sigma_W(alpha) is undistillable for alpha <= 3 ... One of the pieces of evidence ... was that for every
  n there exists some alpha > (d+1)/(d-1) for which sigma_W(alpha) is not n-distillable. ... The present paper certainly does not refute this
  conjecture, but does call into question the evidence just discussed."
- Watrous does not construct a Werner state that is distillable but not n-distillable. The Werner-family statement is the "evidence" that his
  result calls into question.

## 6. Vianna-Doherty, arXiv:quant-ph/0608095 (2006)

- Exact numerics for qutrit (d = 3) Werner states (text, Sec. V): "W_2(-1/2) is an optimal witness, W_2(beta) is an entanglement witness for
  -1/2 <= beta <= -1/3 ... qutrit Werner states are 2-undistillable in this interval of beta."
- Prior analytic bounds (Sec. V): "2-undistillability analytically [8,9] in the region -0.417 <= beta <= -1/3, and numerical evidence in
  -1/2 <= beta <= -0.417."
- k >= 3 status: no 3-copy or 4-copy result is reported. The text says "In a larger computer, maybe the 3-copy case could be handled, but the
  4-copy case would need more than 5 GBytes, just to load the basis set."
- Structure of W_N (Sec. VI): W_N = P_2 (x) rho_{w1}^{T_A} (x) ... (x) rho_{wN}^{T_A}, normalized, and the eigenvalues of W_N(beta) "tend to
  zero" as N grows; the paper ties this to random robustness. No quantitative statement is given.

## 7. Simon, quant-ph/0608250, "NPPT bound entanglement exists" (claimed; gap per Pankowski)

- Werner family (eqs. 2-3): rho^{T_B}_alpha = I_d - d alpha P. Claimed range 1/d <= alpha <= 1/2 for one-copy undistillable (the user's
  boundary is alpha = 1/2).
- Theorem 1: "All one-copy undistillable Werner states ... in the entire range 1/d <= alpha <= 1/2, are two-copy undistillable."
- Theorem 2: "The one-copy 2-positive (rho_alpha^{T_B})^{(x)n} are n-copy 2-positive, for all n ... hence are bound entangled."
  The inductive step (Sec. after eq. 10) averages over U_A (x) U_A^* per copy, uses extremals of rank 1 and rank 2 (Type I and Type II,
  eq. 11), and uses the Schwarz inequality for (n-1)-copy rank-1 states to handle Type II.
- Theorem 3: any one-copy undistillable NPPT state in d x d with (U_A (x) U_A) symmetry is bound entangled.
- Footnote in Brandao-Eisert (arXiv:0709.3835): the extremal-points assumption in Ref. [25] = Simon is "a restriction of generality"; their
  conclusion is "not correct" as stated. Pankowski et al. list [41]=Simon among papers with gaps.
- Implication: if Simon's Theorem 2 held at alpha = 1/2 (the user's point), the boundary state would be n-copy undistillable for all n and
  bound entangled. The result is not accepted as proven.

## 8. Brandao, Eisert, arXiv:0709.3835 (Correlated entanglement distillation ...)

- Definition 1: rho is copy-correlated k-undistillable if it has a permutation-symmetric extension omega_k on H^{(x)k} that is single-copy
  undistillable. T_k = set of these; T = intersection over k.
- Theorem 1: "The set of copy-correlated undistillable states is equal to the convex-hull of the set of undistillable states: T = co(C)."
- Corollary 1 (characterization of undistillable set): follows from Theorem 1 with dual cones C^* = {X >= 0 : tr(X rho) >= 0 for rho in C}.
- Theorem 2 (activation): for every entangled rho and every k there is a copy-correlated k-undistillable sigma such that rho (x) sigma has
  F_2 > 1/2 (single-copy distillable). Derived from Lemma 5 (dual cone of T_k and separability).
- Proof of Theorem 1 uses the quantum finite de Finetti theorem (Theorem 3, citing Christandl-Konig-Mitchison-Renner quant-ph/0602130) and a
  Chernoff-type large-deviation bound (Lemma 2), reducing k-copy statements to a convex mixture of i.i.d. undistillable states. The dimension
  scaling differs from the bipartite bound because of the d-dependence in the de Finetti step.
- Conjecture 1 (NPPT bound entanglement exists) is shown to be equivalent to a Lemma-5-type statement for the full set T; the authors state
  "a significant further step seems to be necessary". They also say that if Lemma 5 held for all of T the conjecture would follow.
- Asymptotic statements: "the eigenvalues ... tend to zero" is Vianna-Doherty's; Brandao-Eisert give no n -> infinity bound for a fixed
  Werner state. Their n -> infinity statements are about the convex hull and de Finetti reduction, not a computation at alpha = -1/2.

## Relevance to the k >= 4 problem

- No source above proves k-copy undistillability of the qutrit Werner state at alpha = -1/2 for any k >= 3. Numerical evidence for k = 2
  (Vianna-Doherty, exact) and "strong evidence" up to k = 4 (Clarisse, numerical, via a reduction to a small family of states) exists.
- The Pankowski reduction (Lemma 2, eq. 37; Lemma 1 recursion) is the most usable technical tool for the general-k problem. Its d = 4
  specialisation needs to be redone for d = 3.
- Brandao-Eisert's de Finetti / convex-hull result (Theorem 1) is a structural tool for symmetric extensions. It is not a proof for the
  Werner boundary.
