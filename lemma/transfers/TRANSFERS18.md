# TRANSFERS18: literature extraction for qutrit Werner / psi^{(x)k} 2-positivity

Scope: literature extraction only. No proofs or calculations. Fetched sources are in /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit18/. Items marked [snippet] come from search results only and were not checked against fetched text.

## 1. Muller-Hermes, arXiv:1805.11570 (J. Math. Phys. 59, 102203, 2018)

Source: arXiv HTML, fetched to lit18/mh_html.html and lit18/mh_text.txt.

Definition 1.1 (verbatim): "A linear map P is called n-tensor-stable decomposable for n in N iff P^{(x)n} is decomposable. ... tensor-stable decomposable iff P^{(x)n} is decomposable for any n in N."

Theorem 1.1 (verbatim): "If P : M_{d_A} -> M_{d_B} is tensor-stable decomposable, then P is completely positive or completely copositive."

Theorem 1.2 (quantitative, verbatim): "Let P be a non-zero positive map, and set d := min(d_A, d_B). If P is n-tensor-stable decomposable, then max(mu(P), mu(theta_{d_B} o P)) >= ( 2 / (1 + (1 + sqrt(2d/(d+1)))^{1/floor(n/2)}) - 1 )." Here mu is the Definition 1.2 quantity, with mu(P) in [-1, 1/d_A] and mu(P) >= 0 iff P is CP (Lemma 3.2).

Proof mechanism (Section 5, from the text):
- WLOG d = d_B <= d_A, using (P^{(x)n})* = (P*)^{(x)n}.
- Corollary 3.1 (symmetrization, from [1]): if P^{(x)N} is decomposable, then for n+m <= N and suitable p_1, p_2 in the stated intervals, W_{p_1}^{(x)n} (x) (theta o W_{p_2})^{(x)m} is decomposable. Here W_p is the Werner map with Choi matrix rho_W(p) = p P_sym/d_sym + (1-p) P_asym/d_asym.
- Section 4 gives a linear program for decomposability of these mixed Werner tensor powers. Theorem 4.5 (verbatim): "W_p^{(x)n} (x) (theta_d o W_p)^{(x)n} is not decomposable for p < 1/(1 + (1 + sqrt(2d/(d+1)))^{1/n})." Its limit d -> infinity is p < 1/(1 + (1+sqrt2)^{1/n}).
- The qualitative Theorem 1.1 follows by letting n -> infinity, since the right-hand side of Theorem 1.2 tends to 0.

Second, entanglement-distillation proof of Theorem 1.1 (Section 5). Uses Lemma 5.1 (PPT-preserving operations preserve decomposability) and Corollary 3.1. The authors state (verbatim): "Note that the previous proof is not quantitative and it does not give an explicit bound as in Theorem 1.2 on the number of tensor powers that a given decomposable map can stay decomposable for."

Open problems (Section 7, verbatim): "It would be interesting for future research to improve the quantitative bound from Theorem 1.2 and possibly to find optimal bounds on the decomposability of tensor powers of positive maps." Also: "Given a mapping cone C ... which elements P in C satisfy P^{(x)n} in C for all n?"

Relevance to psi (my reading, not verified by a proof). The paper's definition of CcP is (theta_k (x) P) >= 0. The paper's Choi convention gives: if the Choi matrix of theta o psi is I - (1/2)F, which is PSD, then psi is completely copositive. Theorem 1.1 therefore does NOT obstruct decomposability of psi^{(x)k}, because psi is in the allowed class. This is a finding about decomposability only. It says nothing directly about 2-positivity. The user's note that decomposability cannot give the 2-positivity proof stands on its own. The Choi-level identification theta o psi ~ W_{2/5} (d = 3) is my own arithmetic from the stated Choi matrices. It is flagged here for the lead to check, not as a result.

## 2. Compressions and numerical-range literature

Puchala, Gawron, Miszczak, Skowronek, Choi, Zyczkowski, "Product numerical range in a space with tensor product structure", arXiv:1008.3482 (LAA 2011). Fetched and checked (lit18/pgmss_text.txt).

- Abstract (verbatim): "The product numerical range of a tensor product is equal to the Minkowski product of numerical ranges of individual factors."
- Lemma 1 (verbatim): "Product numerical range of the Kronecker product of arbitrary operators is equal to the Minkowski product of the numerical ranges of both factors, Lambda_(x)(A (x) B) = Lambda(A) boxtimes Lambda(B)."
- Proposition 1 (verbatim): "The product numerical range of A_1 (x) A_2 is simply connected." The text says this "does not hold for a three-fold tensor product." Open question 5 asks whether Lambda_(x)(A (x) B) is star-shaped in general.
- Scope: this concerns product vectors psi_A (x) psi_B, i.e. Schmidt rank 1. It is not a Schmidt-rank-2 compression statement. The paper says the Minkowski identity gives the product numerical range "of a tensor product of an arbitrary number of factors acting on two-dimensional subspaces", i.e. only the local-dimension-2 case.

Other candidates (search snippets only, [snippet]):
- Gawron et al., "Restricted numerical range: a versatile tool in the theory of quantum information", arXiv:0905.3646 [snippet]. Says the product numerical range was earlier called the local numerical range.
- Hou, Li, Poon, Sze et al., "Criteria and new classes of k-positive maps", arXiv:1211.0386 [snippet]. Uses the k-numerical range for k-positivity criteria.
- Fosner, Huang, Li, Poon, Sze, "Linear maps preserving the higher numerical ranges of tensor product of matrices", arXiv:1302.1175 [snippet].
- Numerical radii for tensor products, arXiv:1306.2423 [snippet]. Conditions for w(A (x) B) = ||A|| w(B).
- Shiu (1978), Tohoku Math. J., on W(AB) in terms of W(A)W(B) [snippet].

No paper matching "minimal eigenvalue of (p(x)q)A^{(x)k}(p(x)q) over Schmidt-rank-2 p, q" was found. No "r-numerical range" paper for tensor products was found.

## 3. Daily sweep, items dated 20 Nov 2026 or later

Method: arXiv export API queries on Werner, bound entanglement, NPT, distillability, tensor power positive maps, 2-positive, decomposable, PPT squared, numerical range, product numerical range (quant-ph, math.OA, math-ph); Zenodo query. No items dated 26-29 Nov matched the topic queries on arXiv. Two arXiv items from before the window and one Zenodo item from 29 Nov are reported.

a. arXiv:2611.34921, Islam Faisal, "Bound Entanglement with Negative Partial Transpose Exists", submitted 25 Nov 2026. Claim (abstract): the Werner state rho = (23 I - 3 SWAP)/1448 on C^8 (x) C^8 has NPT and is bound entangled. No LOCC protocol distills from any number of copies. Separable operations give two-qubit fidelity at most (1+sqrt2)/4 ~ 0.604. Distillable entanglement is not additive or convex. This is before the 26 Nov window but directly on-topic (NPT bound entanglement in Werner states).

b. arXiv:2611.28700, Adam Rutkowski, "Phase-dependent atomicity and PPT edge states for cyclic-sign covariant qutrit maps", submitted 21 Nov 2026. Claim (abstract): a necessary and sufficient criterion for decomposability in the seven-parameter class of Hermiticity-preserving cyclic-sign covariant maps on M_3, reducing to a one-variable inequality. It characterizes indecomposability for positive maps in the class. It applies this to a phase-dependent family of maps (Choi map plus CP). This is a qutrit decomposability criterion, relevant to Muller-Hermes' setting. It is outside the window and is not a 2-positivity result.

c. Zenodo 24658450, Yi Yu, "Absolute PPT and absolute separability for two qutrits", 29 Nov 2026, technical note, DOI 10.5281/zenodo.24658450. Claim (abstract): partial results on whether absolute PPT implies absolute separability for two qutrits; the full conjecture stays open. Self-described as produced with AI tools, with scripts in a public repository. Not peer-reviewed. Low weight.

## Top 5 statements (one line each)

1. Muller-Hermes Thm 1.1: "If P is tensor-stable decomposable, then P is completely positive or completely copositive."
2. Muller-Hermes Thm 1.2: a quantitative lower bound max(mu(P), mu(theta o P)) >= 2/(1+(1+sqrt(2d/(d+1)))^{1/floor(n/2)}) - 1 for n-tensor-stable decomposable P; the authors say the bound is not explicit about how many powers are allowed.
3. Muller-Hermes Thm 4.5: W_p^{(x)n} (x) (theta o W_p)^{(x)n} is not decomposable for p < 1/(1+(1+sqrt(2d/(d+1)))^{1/n}).
4. Puchala et al. Lemma 1: "Lambda_(x)(A (x) B) = Lambda(A) boxtimes Lambda(B)" (Minkowski product), holding for two factors with simply connected range (Prop. 1), with the stated failure for three-fold products.
5. Muller-Hermes Sec. 7: "It would be interesting ... to find optimal bounds on the decomposability of tensor powers"; the decomposability route gives no 2-positivity proof, and psi appears to fall in the CcP class allowed by Thm 1.1 (to be checked).

## New competitors / items to watch

- arXiv:2611.34921 (Faisal, 25 Nov): NPT bound entangled Werner state on 8x8; on-topic but one day before the window.
- arXiv:2611.28700 (Rutkowski, 21 Nov): decomposability criterion for cyclic-sign covariant maps on M_3.
- Zenodo 24658450 (Yu, 29 Nov): two-qutrit absolute PPT, not peer-reviewed.
