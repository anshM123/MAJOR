# Literature extraction: concentration / de Finetti tools for E[(-1/2)^K]

Scope: verbatim quotes from fetched text only. No calculations. Downloads are in
`/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit44/`
(untrusted; not executed). Text extracted with `pdftotext -layout`; the AGG (1990) PDF is an OCR scan, so its formulas are quoted as extracted and must be checked against the original.

## Top 4

1. **Chen-Stein / Poisson TV (AGG 1990, Thm 1 and Thm 3):** the dependent-to-independent decoupling bound is `||L(X) - L(X')|| < 2(2b1 + 2b2 + b3) + 4 sum p_a^2`, with b1, b2, b3 the neighbourhood and dependence terms. Thm 1 gives `d_TV(W, Po(lambda)) < 2(b1 + b2 + b3)`.
2. **Brandao-Harrow classical conditioning (arXiv:1310.0017, Thm 15, eq. 16):** after conditioning on `m <= t` sites, the remaining k-marginal is close to product, with `E E || p^{cond}_{X_i} - (x) p^{cond}_{X_j} ||_1^2 <= 2 k^2 ln|Sigma| / t`. This applies to any distribution on `Sigma^n`, not only symmetric ones.
3. **Brandao-Harrow quantum local measurements (arXiv:1210.6367, Thm 1(1) and Thm 2 eq. 5):** `|| (id x Lambda) rho_AB - sigma_AB ||_1 <= sqrt(2 ln|A~| / k)` for k-extendible rho_AB, and for permutation-invariant states `<= sqrt(2 l^2 ln|A| / (k - l))`. Companion to item 2 for quantum outcomes (arXiv:1310.0017, Thm 17, eq. 20: `E E || rho^{Q_i..Q_ik}_{j,x} - ... ||_1^2 <= 4 ln(d) (18d)^k k^2 / t`).
4. **Bell-outcome count:** NO result found. The searches returned adjacent work only (arXiv 1502.06312, quant-ph/0307067, 2206.11852), none of which gives the distribution of the number of local maximally entangled outcomes. Not fetched, nothing quoted.

## 1. Bonferroni, Poisson approximation, dependent Bernoulli sums

### 1a. Arratia-Goldstein-Gordon (1990), Statistical Science. Source: https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf (OCR)
Setup (verbatim): "For each a E I, suppose we have chosen Ba C I with a' E Ba. We thinkof Ba as a 'neighborhoodof dependence'fora, such that Xa is independentor nearly independentof all of the X for/3not in Ba."
Definitions (verbatim): "b1-- E EPa~pua ... b -- I,  E Pace wherepa,- E(XaXp) ... b3 E SI and b3- E"

Theorem 1 (verbatim as extracted): "Let W be the numberof occurrencesof dependentevents, and let Z be a Poisson randomvariable withEZ = EW = X. Then  1(W) - (Z) < 2[(b1 + b2) X + b(1 A 1.4X-1/2) < 2(b1 + b2 + b3)" and "IP(W= 0) - e-X| < (b1 + b2 + bl)(1 - e-X)/X < (1 A C-1)(b1 + b2 + b3)."

Theorem 3 (verbatim as extracted): "...the dependent Bernoulliprocess X (Xa)a ,, and the independent Bernoulliprocess X' (Xai')eI havingthesame marginals, satisfies  11 (X) - 9(X') II < 2(2 b, + 2 b2 + b3) + 4Ea2p."
Reading note: the last term is OCR-garbled; read it as `4 sum_a p_a^2`. Quote for the decoupling step (`|E f(X) - E f(X')| <= 2 TV` for `|f| <= 1`).

Relevance: the TV bound is over the full joint law, so it controls E[x^K] for any bounded test function. Not a negative-x GF bound by itself.

### 1b. Negative-dependence MGF (arXiv:2601.22005, Lemma G.3). Source: https://arxiv.org/pdf/2601.22005
Lemma G.3 (verbatim): "Let Y1, ..., Yd be negatively associated random variables taking values in {0, 1}. Let S = sum Yl and mu := ES = sum_l EYl. Then, for all theta > 0, E[e^{theta S}] <= exp((e^theta - 1) mu)."
Reading: positive theta only. The proof uses that `y -> e^{theta y}` is nondecreasing for theta > 0. For x = -1/2 the map `y -> x^y` is not monotone, so this does not directly apply. Positive-correlation (GHZ-type) sums are the opposite case.

Search results not fetched and not quoted: arXiv:2512.10085 (Abadi, large deviations for positively correlated sums; its MGF section concerns stationary processes, not negative arguments). Fetched (5 pages) and read; not relevant to x < 0.

### 1c. Bonferroni / alternating sums (arXiv:2505.12243, Adler-Karp-Ross). Source: https://arxiv.org/pdf/2505.12243
Abstract (verbatim): "it is well known that the odd partial sums of the Inclusion- Exclusion formula provide upper bounds, while the even partial sums provide lower bounds. We give a combinatorial characterization of the error in these bounds ... The new bounds use more information than the classical Bonferroni-type inequalities, and are often sharper."
Eq. (1) (extracted): `sum_{j} (-1)^{j} S_j <= P(X >= r) <= sum (-1)^{j} S_j` (partial sums of inclusion-exclusion, with the odd/even bounds as stated in the abstract). Bonferroni-type bounds depend only on the S_j, the coarse data (pairwise sums for k = 2).

Relevance: gives only bounds on tail probabilities P(X >= r) from the S_j. Nothing on E[x^K] at x = -1/2.

## 2. Quantum de Finetti / exchangeability for local measurements

### 2a. Christandl-Koenig-Mitchison-Renner (arXiv:quant-ph/0602130; CMP 273 (2007) 473-498). Source: https://arxiv.org/pdf/quant-ph/0602130
Corollary II.3 (verbatim, OCR): "Let |Psi> in Sym^n(C^d) be a symmetric state and let xi^k := tr_{n-k}|Psi><Psi|, k <= n, be the state obtained by tracing out n - k systems. Then xi^k is epsilon-close to P^(k)(C^d), where epsilon := 2 d^k / n. Equivalently, there exists a probability measure m on pure states on C^d such that || xi^k - integral |phi><phi|^{(x)k} dm(phi) || <= epsilon."
Relevance: requires a symmetric global state. Only useful after symmetrisation, which the Brandao-Harrow results (2a/2b) avoid.

### 2b. Brandao-Harrow, classical theorem for arbitrary distributions (arXiv:1310.0017, Thm 15). Source: https://arxiv.org/pdf/1310.0017
Theorem 15 (verbatim): "Let p_{X_1...X_n} be a probability distribution on Sigma^n, for a finite set Sigma. Let i = (i_1..i_k), j = (j_1..j_m) be random disjoint ordered subsets of [n], and let x = (x_1..x_m) be distributed according to p_{X_j}... Then for every integer t <= n - k there is an integer m <= t such that E_j E_i E_x || p_{X_i | X_j = x} - p_{X_{i_1}|X_j=x} x ... x p_{X_{i_k}|X_j=x} ||_1^2 <= 2 k^2 ln|Sigma| / t  (eq. 16)."
Paraphrase in the paper: "after conditioning on the values of at most t variables chosen uniformly at random, the remaining k-partite marginal distributions are close to a product distribution up to error O(k^2 ln|Sigma| / t), on average over the choice of ..."
Limitations relevant here: the bound is averaged over random conditioning sets (a random m <= t chosen per step), and the error is proportional to k^2, so the approximation is useful only for fixed small k. It does not give a bound for the full sum K over N sites without k growing with N.

### 2c. Brandao-Harrow, quantum version (arXiv:1310.0017, Thm 17, eq. 20). Source: as 2b
Verbatim (eq. 20): "E_j E_i E_x || rho^{Q_{i_1}..Q_{i_k}}_{j,x} - rho^{Q_1}_{j,x} x ... x rho^{Q_k}_{j,x} ||_1^2 <= 4 ln(d) (18d)^k k^2 / t" for `t <= n - k`, with measurement outcomes `x` from an informationally complete measurement.
Remark (verbatim): "the cost of doing so blows up the error by a factor of d^k."

### 2d. Brandao-Harrow, local measurements (arXiv:1210.6367, Thm 1 and Thm 2). Source: https://arxiv.org/pdf/1210.6367
Theorem 1(1) (verbatim): "Let rho_AB in D(A (x) B) be a k-extendible state ... Then min_{sigma in Sep} max_Lambda E_m || E^{A->A~}_m (x) Lambda_B rho_AB - sigma_AB ||_1 <= sqrt(2 ln|A~| / k)."
Theorem 2(1) (verbatim): "Let rho_{A_1...A_k} be a permutation-invariant state. Then for every 0 <= l <= k there is a measure nu on D(A) such that max_{Lambda_2..Lambda_l} || (id x Lambda_2 x ... x Lambda_l)(rho^{A_1..A_l}) - integral nu(dsigma) sigma^{(x)l} ||_1 <= sqrt(2 l^2 ln|A| / (k - l))."
Proof idea (verbatim): "If rho_AB1 is approximately product, then rho_AB is approximately separable... conditioning on B_1 will reduce the entropy of A. Then we can examine the mutual information between A and B_2 conditioned on B_1 ... this process is effective as long as k >> log|A|."
Relevance: the outcome-by-outcome conditioning argument (measure, then condition on outcomes) is the mechanism that would turn large pairwise correlations into a conditioned, nearly independent remainder. Quoted as a method, not a bound on E[(-1/2)^K].

Limitation (verbatim, 1310.0017 Sec. 2.3 / Remark): "For an approximation guarantee based on trace norm, there are examples showing that the error cannot be lower than poly(d, k, 1/n)."

## 3. Brandao-Harrow summary (for "after conditioning" use)
- Classical: conditioning on t random sites leaves the k-marginal near product with squared-trace-norm error 2k^2 ln|Sigma| / t (eq. 16).
- Quantum (commuting, informationally complete outcomes): same form with d^k factor (eq. 20).
- These are the only fetched results that give "near-independence after conditioning" with an explicit N, t dependence.

## 4. Bell-outcome count
No source found giving P(no local maximally entangled outcome) or the distribution of the number of local Bell outcomes. Leads, not fetched:
- arXiv:1502.06312, "Characterization of measurement uncertainties using the correlations between local outcomes obtained from maximally entangled pairs"
- arXiv:quant-ph/0307067, "Multipartite entanglement in 2 x 2 x n quantum systems" (two-Bell-pair resource, success probability 1)
- arXiv:2206.11852, multipartite resource characterisation

## BLOCKED: needs user access
- Moeri, T.F., "Bonferroni inequalities and deviations of discrete distributions", J. Applied Probability (1996). Journal of Applied Probability, Cambridge/JSTOR. DOI reported by a search result as 10.2307/3215034 (NOT verified against the publisher). Relevant to the generating-function-from-Bonferroni approach.
- Galambos, J. and Simonelli, I., "Bonferroni-type Inequalities with Applications", Springer (book). Cited in arXiv:2505.12243 bibliography. No DOI or ISBN verified.
- Barbour, A.D., Holst, L., Janson, S., "Poisson Approximation", Oxford University Press (1992). Book; source of the full Chen-Stein TV theorems in general form (AGG 1990 text was used instead, OCR). No DOI or ISBN verified.

## Gaps
- No fetched source states a bound on E[x^K] or on the PGF at x = -1/2 for positively correlated Bernoulli sums. Lemma G.3 covers only theta > 0 under negative association.
- The Brandao-Harrow conditioning bounds require k fixed small relative to t; applying them to the full K over N sites would need k ~ N and the error would not be small.
- AGG 1990 text is an OCR scan; formulas are quoted as extracted and need checking against the printed paper.
