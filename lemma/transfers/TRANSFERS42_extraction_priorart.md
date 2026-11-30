# TRANSFERS42: Prior-art check for the extraction theorem (EXTRACTION.md, 30 Nov 2026)

Scope: literature only, no derivations. Sources are arXiv abstract pages, ar5iv HTML renderings (ar5iv.labs.arxiv.org), and web search. Direct PDF fetches of arXiv:1104.4680, 1509.05363 and 1509.05422 returned compressed binary, so their lemma statements below come from the ar5iv HTML, not the PDF text. Lemma numbers should be re-checked against the PDF before any citation leaves this file.

## ID corrections to the request

- arXiv:1110.1064 is Raghavendra–Tan, "Approximating CSPs with Global Cardinality Constraints Using SDP Hierarchies". It does contain the entropy-based lemma below (ar5iv). Its title does not say "correlation rounding".
- arXiv:1509.05363 is Tao, "The Erdős discrepancy problem" (Discrete Analysis 2016). It is NOT the entropy-decrement paper. The entropy-decrement paper is arXiv:1509.05422 (Tao, Forum Math. Pi 4, e8, 2016).
- arXiv:math/0501314 is Tao, "The Gaussian primes contain arbitrarily shaped constellations". Not relevant.

## 1. Correlation rounding / global correlation reduction

**(1a) Raghavendra–Tan, arXiv:1110.1064 — Lemma 4.5 ("Globally uncorrelated SDP solutions", ar5iv).**
- Exact statement (paraphrase of the opening, per ar5iv): there exists t ≤ k such that the expected average pairwise mutual information, conditioned on the values of t randomly sampled sites, is at most log q/(k−1), where q is the alphabet size.
- Proof: telescopes the identity that conditioning on one more random site reduces average entropy by the expected conditional MI, then uses H(X_i) ≤ log q.
- Closeness: **special case** (classical, one-site-at-a-time, entropy telescoping). Same mechanism as the user's H(t) − H(t+1) = E I(Y_i;Y_j|Y_S). Differs in: the user's potential is over informationally complete quantum outcomes, and the user adds a plateau/pigeonhole over geometric scales to pick the t.
- Note: the user's "log|alphabet|/t" is the same bound up to the k−1 vs t off-by-one.

**(1b) Barak–Raghavendra–Steurer, arXiv:1104.4680 — "Rounding SDP hierarchies via global correlation" (ar5iv).**
- Relevant lemmas: Lemma 5.2 (conditioning on one variable reduces variance of X_i by at least (1/k)Σ E[Cov²/Var]); Lemma 5.4; Theorem 5.6 (propagation sampling: conditioning on sets of size m lowers a potential Φ_m in [0,1], which bounds the number of "bad" rounds).
- Closeness: **different mechanism** for the entropy-free step (variance potential, bounded-potential telescoping instead of entropy). Same goal (global decorrelation by conditioning on random sites). Does not contain the mutual-information lemma in the user's form.

**(1c) Brandão–Harrow, arXiv:1310.0017 — "Product-state approximations to quantum ground states" (v2, Dec 2014).**
- Lemma 19 (Self-Decoupling Lemma, classical): for any random variables X_1..X_n and μ on [n], k < |supp μ|, the average conditional mutual information after conditioning on fewer than k random variables is bounded by (1/k) times the average of I(X_i : X_{−i}).
- Corollary 20: derandomized version (some fixed distinct c_1..c_{k'} achieve the bound).
- Theorem 17 (quantum): for every t ≤ n−k there is m ≤ t such that measuring m random subsystems with an informationally complete measurement and conditioning on the outcomes gives the bound.
- Closeness: **identical mechanism in the quantum setting** for the MI-reduction step (informationally complete local measurement, conditioning on random sites). This is the closest published quantum analogue of ingredient 1 and of the user's H(t) potential. Not identical in the flag/hashing step.

**(1d) Bergamaschi.** BLOCKED / not found. Two searches returned no Bergamaschi paper on correlation rounding or conditioning. The user should supply an arXiv ID or title.

## 2. Entropy plateau / pigeonhole over scales and redundant predictions

**(2a) Tao, arXiv:1509.05422, "The logarithmically averaged Chowla and Elliott conjectures for two-point correlations" (Forum Math. Pi 4, e8, 2016). Lemma 3.2, "Entropy decrement argument" (ar5iv).**
- Statement (beginning): there exists a natural number H between H₋ and H₊, a multiple of a, such that I(X_H; Y_H) ≤ H/(log H · log log log H).
- Proof: contradiction. Assume the MI exceeds the bound at every admissible scale; chain the entropy-decrement inequality across scales H_1 ≤ … ≤ H_J; the total drop is bounded, the harmonic-type sum diverges. The paper says the pigeonhole principle selects the scale.
- Closeness: **similar mechanism** for the "pick a scale where the entropy change is small" step (this is the closest match to the user's plateau). **Different** in that Tao's potential is a sequence-entropy rate in a multiplicative setting, not a conditioning-set chain over sites, and there is no block/hashing structure.

**(2b) Tao–Teräväinen, arXiv:1708.02610, Duke Math. J. 168 (2019). Search snippet only.**
- The snippet says an entropy-decrement argument was used for the two-point Elliott case and that the paper builds on it. Body not read (PDF unreadable). Status: partially verified.

**(2c) Tao, arXiv:math/0504472, "Szemerédi's regularity lemma revisited".**
- Abstract: revisits the lemma "from the perspective of probability theory and information theory". Search snippets also describe an energy-increment proof. The body was not read and the two descriptions conflict. No entropy-plateau or redundant-prediction statement was found in any regularity-lemma paper.
- Closeness: **different mechanism** (energy increment or information-theoretic regularity, no plateau at geometric scales, no redundant flag blocks).

**(2d) Tao, arXiv:1509.05363 (Erdős discrepancy).** Checked via ar5iv. No entropy-decrement argument. Pigeonhole used only to pick shifts. **Not relevant.**

## 3. Quantum Darwinism with redundant records

**(3a) Brandão, Piani, Horodecki, arXiv:1310.8640, "Generic emergence of classical features in quantum Darwinism", Nat. Commun. 6, 7908 (2015).** Abstract verified: observers who learn indirectly access at most classical information about one measurement, and if many observers obtain it they agree. Theorem 1 (common POVM, excluded fraction δ, diamond-norm error ~ (d_A^6 log d_A/(nδ³))^{1/3}) from TRANSFERS39 (full text read).
- Closeness: **different mechanism.** Common POVM with measure-and-prepare maps. No orthogonal flag projections, no hashing, no interference bound. Shares the "redundant fragments agree" idea.

**(3b) Qi, Ranard, arXiv:2001.01507, "Emergent classicality in general multipartite states and channels", Quantum 5, 555 (2021).** Abstract verified: outside a constant-size "quantum Markov blanket", locally accessible information is approximately classical. Theorem 1 (excluded set |Q| ≤ (2 d_A^6 ln d_A/ε²)|R|) from TRANSFERS39.
- Closeness: **different mechanism.** Shares the constant-size excluded region, which is the analogue of the user's "o(N) sites" budget. No flag blocks or hashing.

## 4. Correlation rounding / regularity applied to distillability, NPT bound entanglement, or tensor powers of positive maps

- No paper found that applies correlation rounding or regularity to distillability or NPT bound entanglement.
- **Müller-Hermes, Reeb, Wolf, arXiv:1502.05630, "Positivity of linear maps under tensor powers" (J. Math. Phys. 2016).** Abstract verified: non-trivial maps can stay positive under all tensor powers, but in dimension 2 none does. **Related topic** (tensor powers of positive maps), **different mechanism** (algebraic/twirl arguments, no MI or rounding).
- **Brandão, Eisert, arXiv:0709.3835, "Correlated entanglement distillation".** Activation results for copy-correlated states. **Related topic**, different mechanism.

## Verdict on novelty

- Each ingredient has precedent: the MI-decrement over random conditioning (RT Lemma 4.5 and BH Theorem 17), pigeonhole scale selection with small entropy change (Tao Lemma 3.2), common-POVM redundancy (BPH, Qi–Ranard), and twirl/isotropic interference bounds in the positive-map literature.
- The combination "entropy plateau at geometric scales + redundant-block profile hashing → orthogonal block-flag projections with (3/4)^b Werner interference" was not found in any source checked. The closest pieces are the classical conditioning lemma (Raghavendra–Tan) and its quantum analogue (Brandão–Harrow), which lack the flag and hashing steps.
- Novelty verdict: **likely new as a combination, not yet established as such.** Coverage is limited: Bergamaschi is BLOCKED, several bodies were read via ar5iv only, and the user's ET proof remains unverified (see EXTRACTION.md "Open").

## BLOCKED
- Bergamaschi (quantum correlation rounding): no arXiv source found. Needs a title or ID.
- arXiv PDF bodies for 1104.4680, 1509.05363, 1509.05422: returned binary via WebFetch. Statements taken from ar5iv HTML: https://ar5iv.labs.arxiv.org/html/1104.4680 , https://ar5iv.labs.arxiv.org/html/1509.05422 .
