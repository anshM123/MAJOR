# TRANSFERS43: CMI-to-factorisation theorems (verified against fetched PDFs)

Source files (fetched via curl from arxiv.org/pdf/<id>, text via pdftotext) in
/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit43/
Logs are base 2 unless stated; I(X:Y|Z) is CMI; F(ρ,σ) = ||√ρ√σ||_1 (root fidelity).

## Corrections to the request
- arXiv:1403.5191 is Patchkoria, "Rigidity in equivariant stable homotopy theory". Not relevant.
  The Li–Smith paper is **arXiv:1408.6829** (Ke Li, Graeme Smith).
- Sutter–Fawzi–Renner is **arXiv:1504.07251** ("Universal recovery map for approximate Markov chains"), not in the request.

## 1. Fawzi–Renner, arXiv:1410.0664 (Thm 5.1, eq. 102; abstract eq. 3)
For any ρ_ABC on A⊗B⊗C (separable Hilbert spaces) there is a CPTP map T_{B→BC} with
  F(ρ_ABC, (id_A ⊗ T)(ρ_AB)) ≥ 2^{-I(A:C|B)/2}.
Equivalently -2 log F ≤ I(A:C|B). Finite dims: T has the Petz-type form (eq. 103), with fixed unitaries U_B, V_BC.
- Residual-state agreement: yes, in the sense that one fixed map T (independent of the flag value) reconstructs the full state. With A = flag, B = label α(y), C = residual, it gives ρ_{flag,α,R} ≈ T(ρ_{flag,α}) with T acting only on the label. Conditioned on y, this forces residual states within a label class to be close to a common state. The statement is an average over outcomes (whole-state fidelity), so per-outcome closeness needs an extra averaging step.
- Constants: no dimension factor; the bound is dimension-free in |R|.

## 2. Junge–Renner–Sutter–Wilde–Winter, arXiv:1509.07127
- Thm 2.1 (eq. 17): D(ρ||σ) ≥ D(N(ρ)||N(σ)) − 2∫dt β0(t) log F(ρ, (R^{t/2}_{σ,N}∘N)(ρ)), with β0(t) = (π/2)(cosh πt + 1)^{-1}, and R^t the rotated Petz maps (eq. 18). Remark 2.2 integrates this into a single universal map R_{σ,N}.
- Cor 4.1 (eq. 101): I(A:C|B)_ρ ≥ −2 log F(ρ_ABC, R_{B→BC}(ρ_AB)), with R_{B→BC}(·) = ∫dt β0(t) R^t_{ρ_BC, tr_C}(·).
- Cor 5.1 (eq. 116) gives the converse with ε·log(dim C) + h2(√ε). This is the only dimension-dependent term, and it appears in the converse, not in the CMI bound.
- Residual-state agreement: same as item 1 (the recovery map is universal and depends only on ρ_BC).
- Constants: dimension-free in the CMI bound.

## 3. Brandão–Harrow, arXiv:1310.0017 (product-state approximations)
- The paper does **not** contain a quantum CMI→approximate-product-state lemma across a cut. Its Remark (p.21) says the quantum CMI cannot be written as an average of classical conditional MIs, and calls the structure of states with very small quantum CMI an open problem.
- Classical substitutes (verified):
  - Lemma 19 (self-decoupling): E_{0≤k'<k} E_{(a,b,c)} I(X_a:X_b|X_{c1..ck'}) ≤ (1/k) E_i I(X_i:X_{−i}).
  - Theorem 15 (eq. 16): after conditioning on ≤ t variables, the k-partite marginals are within E||·||_1^2 ≤ 2k² ln|Σ|/t of product.
- Quantum version, Theorem 17 (eq. 20): for ρ on Q_1…Q_n, after applying the informationally complete measurement Λ (Lemma 16) to m ≤ t sites and conditioning on the outcomes,
  E E || ρ_{i1..ik|j,x} − ρ_{Q1|j,x}⊗…⊗ρ_{Qk|j,x} ||_1^2 ≤ 4 ln(d)(18d)^k k² / t.
- Lemma 16 (IC norm constant): ≤ d^8 outcomes, and ||ξ||_1 ≤ (18d)^{k/2} ||Λ^{⊗k}(ξ)||_1 for traceless ξ.
- Residual-state agreement: Theorem 17 gives state-level closeness after conditioning. It is the closest verified result to what is needed.
- Scaling with |R|: the (18d)^k factor is exponential in k, the number of sites in the compared block. For qutrits (d=3) this is 54^k.

## 4. Matthews–Wehner–Winter, arXiv:0810.2327 (IC/restricted-measurement norms)
- Lemma 14 (n-partite SEP norm; transcribed from ar5iv and pdftotext, consistent): ||ξ||_SEP ≥ (2/2^{n/2})||ξ||_2 ≥ (2/2^{n/2})(1/√D)||ξ||_1, with D the total dimension. Hence λ(SEP) ≥ 2^{1−n/2}/√D.
- Corollary 17 (bipartite, d×d): 1/(√153·d) ≤ λ(U⊗U) ≤ λ(LO) ≤ λ(LOCC) ≤ λ(SEP) ≤ λ(PPT) ≤ 2/(d+1).
- Theorem 12: ||M(ξ)||_1 ≥ ||ξ||_1/(2d+1) for proper 2-design POVMs (single site).
- Residual-state agreement: these are norm-equivalence constants, not de Finetti statements. They convert a bound in a restricted norm into trace norm.
- Scaling: for n qudits of dimension d, the SEP constant is ~ 2^{1−n/2} d^{−n/2}, i.e. exponential in n. For qutrits, D = 3^{|R|}. This is the exponential constant the request flagged.

## 5. de Finetti results
### Li–Smith, arXiv:1408.6829 (Theorem 1 / eq. 1)
For a permutation-invariant ρ on A^{⊗n} and 0 ≤ k ≤ n, there is a probability measure µ on density matrices with
  D^{LOCC1}( ρ_{A1..Ak} || ∫σ^{⊗k} dµ(σ) ) ≤ (k−1)² log|A| / (n−k),
where D^{LOCC1}(ρ||σ) = max over fully one-way LOCC Λ of D(Λ(ρ)||Λ(σ)), and log is base 2 (footnote 18). I read this bound from the pdftotext output; verify against the published PDF before quoting it.
- Residual-state agreement: yes, as a state statement for the k-body marginal, but only for permutation-invariant states. Our ψ on flag⊗residual is not permutation-invariant, so this does not apply directly.
- Scaling with |R|: logarithmic in |A| (no exponential constant). This is the best dimension scaling of the verified results, but it needs symmetry.

### Brandão–Harrow (classical Thm 15 and quantum Thm 17): see item 3.

## Not verified
- Pinsker for cq-states: BLOCKED. No source fetched in this run, so no verified URL to cite.
- Sutter–Fawzi–Renner D_M form (eq. 8): verified as Thm 2.1 and Remark 2.2, arXiv:1504.07251.
