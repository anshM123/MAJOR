# TRANSFERS45: thin-site removal and budget theorem (extraction)

Convention: rho_a = (I - aF)/(d^2 - ad) as in the repo (Tomar uses (I + aF) with a -> -a; 1/2 and 0.47 map directly).
kappa(a) = (1-a)/(1+a), kappa_PPT = (d-1)/(d+1).

## 1. Tomar, Zenodo 23718037 (werner_endpoint.pdf, extracted text matches scratchpad t.txt)

Lemma 6.1. Let k >= 2, 0 <= t <= 1/2, and suppose EP_{k-1}(t; d) holds. Let C be an operator of rank at most two on (C^d)^{(x)k} with tau_i <= 2 at some copy i. Then
q_k(t, C) >= (1 - 2t) sum_{x,y} q_{k-1}(t, C_xy) >= 0,
where C_xy = (<x| (x) I) C (|y> (x) I), x, y orthonormal bases of ran P_i and ran Q_i.
- P_i, Q_i: projectors onto the local supports at copy i of ran C and ran C*.
- "thin": tau_i = Tr(P_i Q_i) <= 2.
- Proof uses I - t|w><w| = (1-2t) I + 2t(I - |w><w|/2), separable by Gurvits-Barnum since ||w||^2 = tau_i.
- Caveat: as a statement the conclusion is >= 0 only under EP_{k-1}(t;d). The separability of the thin-site factor (the part the repo uses) is unconditional for t <= 1/2.
- Endpoint k = 3, t = 1/2 is Wu-Zou Thm 7.2 (Tomar's words).

## 2. Wu-Zou arXiv 2608.02647, Thm 7.2 (Local output-input support overlap)

xi = vec C Schmidt rank <= 2 across output|input cut; for some site i, projections P_i, Q_i with xi = (P_i (x) Q_i (x) I_bi) xi; if tau_i = Tr(P_i Q_i) <= 2 then q_3(C) >= 0. Endpoint only (three copies, W_d = I - |Omega><Omega|, no EP hypothesis). Corollary: holds if rank P_i <= 2 or rank Q_i <= 2.

## 3. Repo paper (copy-amplification/paper/main.tex, README.md)

- Thm (budget, thm:budget): A >= 0 separable, B >= 0 m-copy undistillable, A + vB separable for some v > 0; s_i >= 0 with sum_i (1 - s_i)_+ <= m. Then (x)_i (s_i A + vB) is one-copy undistillable.
- Cor (budget, cor:budget): 1/d < alpha0 <= 1/2, rho_{alpha0} m-copy undistillable; product of rho_{alpha_i} with alpha_i <= alpha0 is one-copy undistillable if sum_i beta_i <= m, beta_i = (kappa_PPT - kappa_i)_+/(kappa_PPT - kappa_0).
- Identical copies: alpha_n = [n(1+alpha0) + m(d alpha0 - 1)] / [nd(1+alpha0) - m(d alpha0 - 1)]; endpoint alpha0 = 1/2 gives (3n + m(d-2))/(3nd - m(d-2)).
- Thin-site corollary (cor:thick): Schmidt-rank-two filter, supports P_i, Q_i = range/co-range projections of the filter operator. Thin: tau_i <= 2; thick: otherwise. Assume alpha_i <= 1/2 at thin, alpha_i <= alpha0 at thick. If sum over thick beta_i <= m then <psi|(x)rho_{alpha_i})^Gamma|psi> >= 0. Cor: t >= m, no filter with <= t thick sites distills rho_alpha^{(x)n} for alpha <= alpha_t; d = 3, three-copy input: alpha_t = (t+1)/(3t-1), t >= 3.
- Overlap cost (remark, local-overlap costs): beta(alpha, tau) = (1+alpha0)(alpha tau - 1)_+ / ((alpha0 tau - 1)(1+alpha)); zero when alpha tau <= 1; equals beta_i at tau = d. (Undefined 0/0 at tau = 1/alpha0 if alpha tau <= 1; read as 0.)
- Repo's "thin-site removal for every number of copies" cites Tomar Lemma 6.1; see caveat in section 1.

## 4. Tomar, Zenodo 23992387 (werner_copies.pdf)

Thm 1.4: qutrit rho(3, a) is four-copy undistillable for a in [-0.4979, 1] and five-copy undistillable for a in [-0.47, 1] (Tomar sign). Prop 8.1: q_5(47/100, C) >= 0 for rank-two C on (C^3)^{(x)5}. Computer-assisted, unrefereed. Note 23718037 Remark 8.3 reports that the common-plane relaxation fails at d = 3 for five copies; the 0.47 bound comes from the 23992387 certificate instead.

## 5. Arithmetic (d = 3, alpha = 2/5, thick sites taken at tau = d = 3)

- kappa_PPT = 2/4 = 1/2; kappa(2/5) = (3/5)/(7/5) = 3/7; kappa_PPT - kappa(2/5) = 1/14.
- Cross-check: beta(2/5, 3) = (1+alpha0)(6/5 - 1)/((3/2 - 1)(7/5)) style evaluation gives the same value as the kappa form below.

(i) alpha0 = 1/2, m = 3:
- kappa0 = (1/2)/(3/2) = 1/3; kappa_PPT - kappa0 = 1/6.
- beta = (1/14)/(1/6) = 3/7.
- T * 3/7 <= 3 gives T <= 7. T = 7 gives exactly 3.
- Cross-check: (t+1)/(3t-1) at t = 7 is 8/20 = 2/5, so alpha_7 = 2/5 exactly.

(ii) alpha0 = 47/100, m = 5:
- kappa0 = 53/147; kappa_PPT - kappa0 = 1/2 - 53/147 = 41/294.
- beta = (1/14)/(41/294) = 21/41 (approx 0.5122).
- T * 21/41 <= 5 gives T <= 205/21 (approx 9.76), so T = 9 (9 * 21/41 = 189/41 approx 4.61; 10 * 21/41 = 210/41 approx 5.12 > 5).

Result: (i) T_max = 7; (ii) T_max = 9.

Note: beta uses the worst case tau = d. Under the overlap-cost remark, a thick site with tau up to 2.5 has zero cost at alpha = 2/5 (alpha tau <= 1), so these are conservative bounds for the corollary as written.

## BLOCKED

None. All sources were reachable: Zenodo API and PDFs (23718037, 23992387), arXiv 2608.02647 PDF, and the repo.
