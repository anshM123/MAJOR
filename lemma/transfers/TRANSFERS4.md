# TRANSFERS4: literature search for M_k (2026-11-29)

Scope: literature search and theorem transfer only. No proofs or calculations here.

Target (Conjecture M_k): for rank-≤2 C on (ℂ^d)^{⊗k} and 0 ≤ t ≤ ½,
q_k(t,C) = Σ_J (−t)^{|J|} ‖Tr_J C‖²_F ≥ (1−2t)(1−t)^{k−1}‖C‖²_F.
Equivalent form: min over SR≤2 unit ψ of ⟨ψ|W_t^{⊗k}|ψ⟩ with W_t = I − tΦ, multiplicative in k.

Note on the file: TRANSFERS4.md did not exist before this search. Earlier files are TRANSFERS.md, TRANSFERS2.md, TRANSFERS3.md (sources already recorded there were checked against those files, not re-recorded in full here).

## 0. Verification protocol (this round)

- Full texts: arXiv PDFs fetched with curl from arxiv.org/pdf/<id> and converted with pdftotext -layout. Scratch copies: /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit4/ (*.pdf, *.txt).
- arXiv metadata (authors, dates) read from the abs pages (citation_* meta tags).
- Quotes below are copied from the pdftotext output. Formulas whose layout splits fractions across lines are marked [IMG-check]: the coefficient must be read off the rendered page before use.
- Not fetched this round: Costa Rico arXiv:2310.05726 (quoted in TRANSFERS3 §6, not re-fetched); Klyachko Thm 6.3.1 (only the intro pointer was read); Bravyi quant-ph/0301014 (abstract only); Qi–Gupur–Wu–Guo arXiv:2402.18037 (abstract only; its threshold is quoted via Bharti et al.).

## 1. Ranked hits

1. **Bharti, Gajjala, Haug, arXiv:2607.24479** (27 Jul 2026). Most direct: the same q_k(α,C) form at α = −t, with a rank-two partial-trace theorem and a finite-copy interval. See §2.
2. **Costa Rico, arXiv:2310.05726, LMP 115:47 (2025)**. States the rank-r all-k form of the conjecture (its Conj. 2). Already in TRANSFERS3 §6, with the quote there. Not re-fetched this round.
3. **Fraser, Huber, Pozsgay, Vona, arXiv:2607.24309** (27 Jul 2026). Rank-r partial-trace inequality (Thm. A) for all d1, d2, r. Direct for k = 2 at general rank. See §3.
4. **Horodecki review quant-ph/0612072, Thm. 2.2.2–2.2.3 (Tomiyama)**. Gives the k-positivity window for the reduction-type map Tr(X)1 − pX. Relevant to the t = ½ endpoint. Indirect. See §4.
5. **Müller-Hermes, Reeb, Wolf, arXiv:1502.05630** (v2, 20 Dec 2015). Positivity under tensor powers, with the reduction criterion generalised (Lem. 8). Relevant to tensor-power transfer for reduction-type maps. Indirect. See §5.

Negative result that matters for the multiplicativity route: **Johnston–Kribs, arXiv:0909.3907** (Def. 4.1 and the remark after it), see §6.

## 2. Bharti, Gajjala, Haug, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions," arXiv:2607.24479

Authors and date checked on the abs page: Kishor Bharti, Rishikesh Gajjala, Tobias Haug; v1 27 Jul 2026.

Exact statements (pdftotext):
- Thm. 1.1 (Sharp rank-two partial-trace inequality): "Let U and V be finite-dimensional complex Hilbert spaces. If C ∈ L(U ⊗ V) and rank C ≤ 2, then ‖Tr_U C‖²₂ + ‖Tr_V C‖²₂ ≤ 2‖C‖²₂ + ½|Tr C|² (2). If dim U, dim V ≥ 2, the two constants are jointly sharp." [IMG-check on the ½.]
- Cor. 1.2: "For every d ≥ 2 and −1 ≤ α ≤ 1, the Werner state ρ_α is two-copy distillable if and only if α < −1/2."
- Intro, on finite copies: "For each k ≥ 2, let γ_k be the unique zero in (0, 1/2] of the polynomial p_k defined in Equations (85) and (86) below. We prove α ≥ −γ_k ⟹ ρ_α is k-copy undistillable in every dimension. (6)"
- Intro, on the bound: "For k = 2, the bound is exact and recovers Corollary 1.2. For k ≥ 3, it gives a rigorous extension but does not close the interval [−1/2, −γ_k)."
- Cor. 8.4 (Copy-irreducibility): "If q_k(−1/2, C) < 0 for some rank-two C, then no tensor decomposition of C consists entirely of rank-one factors or localizes its unique possible rank-two factor to one or two copy blocks."
- Intro, on Qi–Gupur–Wu–Guo [18]: "Their threshold is the zero of 1 + (1 − a)^k − (1 + a)^k."

Transfer to M_k:
- k = 2 endpoint: Thm. 1.1 gives the t = ½ case of M_2 (the form matches q_2 at α = −½, with the trace term at coefficient ½ [IMG-check]). Not a proof of M_2 for t < ½.
- k ≥ 3: no endpoint result. Their γ_k covers only −γ_k ≤ α, a strictly smaller interval than the conjectured t = ½ range, so the endpoint α = −½ is not reached.
- Cor. 8.4 is a structural constraint on any counterexample to M_k at t = ½: a minimal witness cannot be padded from one- or two-copy rank-two blocks. Useful for reducing a counterexample search, not for a proof.

Hypotheses to check before any use:
- Their α = −t; the sign convention must be matched on the (−t)^{|J|} factors.
- Their q_k and the Frobenius-norm convention (‖·‖₂ = Frobenius) must match M_k.
- Thm. 1.1 is for general U, V, not only (ℂ^d)^{⊗k} split into two groups; the k = 2 reduction must be checked.

## 3. Fraser, Huber, Pozsgay, Vona, "On the two-copy distillability of Werner states and a new partial trace inequality," arXiv:2607.24309

Authors and date checked on the abs page: Thomas C. Fraser, Felix Huber, Balázs Pozsgay, István Vona; 27 Jul 2026.

Exact statements (pdftotext):
- Thm. A (Rank-constrained partial-trace inequality): "Let d1, d2, r be positive integers with 1 ≤ r ≤ d1 d2, and let C ∈ M_{d1 d2}(ℂ) have rank at most r. Then ‖tr1(C)‖²_F + ‖tr2(C)‖²_F ≤ r‖C‖²_F + (1/r)|tr(C)|² (4). [IMG-check on the 1/r.]"
- Cor. C: "For every d ≥ 2, the Werner state ϱ(d, α) is two-copy undistillable if and only if α ≥ −1/2."
- Thm. 2.1 is credited to Costa Rico [10, Thm. 1] in norm form.

Transfer to M_k:
- Thm. A is the general-rank version of the k = 2 partial-trace inequality. At r = 2 it is the same statement as Bharti Thm. 1.1 (consistency check, not a new proof).
- The paper states no k ≥ 3 result.

Hypotheses to check:
- Their coefficient 1/r on |tr C|² should be read off the rendered page before comparison.
- Thm. A is for two tensor factors (d1, d2). M_k with k ≥ 3 needs a multi-factor version (Costa Rico's Conj. 2, §4).

## 4. Tomiyama / reduction-type maps: Horodecki review, quant-ph/0612072, Sec. 2.2

Source: Horodecki, Horodecki, Horodecki, Horodecki, "Entanglement Distillation; A Discourse on Bound Entanglement in Quantum Information Theory," arXiv:quant-ph/0612072.

Exact statements (pdftotext):
- Thm. 2.2.2: "A linear map Λ_W : L(H_A) → L(H_B) is k-positive if and only if the corresponding operator W acting on H_A ⊗ H_B is positive on states ρ acting on H_A ⊗ H_B with Schmidt number k or less (belonging to S_k)."
- Thm. 2.2.3: "Let Λ_p be a linear map defined by Λ_p(X) = Tr(X)1 − pX, be a linear map. Then Λ_p is k-positive for 1/(k+1) ≤ p ≤ 1/k, but not k + 1-positive."
- Text before Thm. 2.2.3: "The positivity properties of this map have been derived independently by Tomiyama [289] (see also Ref. [281])... Note that for k = 1 we obtain just the reduction criterion."

Transfer to M_k:
- At k = 2, Thm. 2.2.3 gives 2-positivity of Λ_p for 1/3 ≤ p ≤ ½. The upper edge p = ½ is the t = ½ endpoint of our range. The review's Choi-type witness for Λ_p is of the form I − pΦ up to a normalisation of Φ [IMG-check]; if it matches W_t, then the endpoint of M's range is the boundary of 2-positivity.
- Thm. 2.2.2 is the link between W_t positivity on Schmidt-number ≤ k states and k-positivity of the map. It concerns one bipartition, not the all-rows|all-columns bipartition of the k-fold tensor power.

Hypotheses to check:
- Normalisation of Φ (unnormalised maximally entangled projector) against the review's Choi convention.
- Schmidt number (Thm. 2.2.2, one cut) versus Schmidt rank 2 for ψ across the all-rows|all-columns cut in M_k (different objects).
- Tomiyama gives 2-positivity, not tensor-power multiplicativity.

## 5. Müller-Hermes, Reeb, Wolf, "Positivity of Linear Maps under Tensor Powers," arXiv:1502.05630

Authors and version: Alexander Müller-Hermes, David Reeb, Michael M. Wolf; arXiv v2, dated 20 Dec 2015 (PDF header).

Exact statements (pdftotext):
- Thm. 1: "For any n ∈ ℕ and any d1, d2 ≥ 2 there exists an n-tensor-stable positive map P : M_{d1} → M_{d2} that is not a trivial tensor-stable positive map."
- Thm. 2: "There are no non-trivial tensor-stable positive maps P : M2 → Md or P : Md → M2 for any d ∈ ℕ."
- Thm. 3: for p ∈ [−1, 1], P_p := W_p ⊗ ϑ_d ∘ W_p, with W_p(X) = (1/(d²−1))((d − p) tr(X)1_d − (1 − dp)X^T). Part (i): a non-trivial tensor-stable positive map exists only if some p ∈ [−1, 0) makes (1) tensor-stable positive.
- Lem. 8 (Reduction criterion): "Let P : M_{d1} → M_{d2} be a positive map. Let Γ_d : M_d → M_d denote the reduction map Γ(X) := tr(X)1_d − X."
- Text: "Our existence result of an n-tensor stable positive map for every n ∈ ℕ (Theorem 1) ... Our Lemma 3 however appears to be too weak to show the existence of a map that is n-tensor stable positive for all n."

Transfer to M_k:
- The paper's Thm. 1 is for n-tensor stability (positivity under n-fold tensor powers of the whole map), not 2-positivity of the k-fold power. Indirect.
- Lem. 8 gives a reduction-criterion generalisation for tensor powers of positive maps, useful as a template for the per-copy step.

Hypotheses to check:
- Their notion is full positivity under tensor powers. M_k needs 2-positivity restricted to SR ≤ 2 vectors across one cut.
- The Werner-family reduction (Thm. 3) is for d-dimensional M_d only.

## 6. Johnston and Kribs, "A Family of Norms With Applications In Quantum Information Theory," arXiv:0909.3907 (v4, 20 Aug 2010)

Exact statements (pdftotext):
- Def. 3.1 (vector s(k)-norm): ‖|v⟩‖_{s(k)} := sup{ |⟨w|v⟩| : SR(|w⟩) ≤ k }. Thm. 3.3 gives a closed form in the Schmidt coefficients α_i, as ‖|v⟩‖_{s(k)} = sqrt(Σ_{i=1}^{k} α_i²) [IMG-check; the pdftotext layout is garbled].
- Def. 4.1 (operator S(k)-norms): ‖X‖_{S(k)} := sup{ |⟨w|X|v⟩| : SR(|v⟩), SR(|w⟩) ≤ k }.
- Remark after Def. 4.1: "...They also do not satisfy any natural submultiplicativity relationships."

Transfer to M_k:
- This is the closest existing object to "maximal overlap with Schmidt rank r" (item 1 of the search brief). Its own remark states that no natural submultiplicativity holds for the S(k)-norms. That is a negative result for the multiplicativity route, unless the specific W_t^{⊗k} structure gives it separately.
- Thm. 3.3 gives an explicit vector formula, so the SR ≤ 2 maximisation is explicit for each ψ. Not a multiplicativity result.

Hypotheses to check:
- The S(k)-norm is over a single cut (Schmidt rank across H_n ⊗ H_m); M_k's constraint is across all-rows|all-columns on (ℂ^d)^{⊗k}.
- The remark's "natural submultiplicativity" must be checked against the specific operator W_t^{⊗k} before rejecting multiplicativity.

## 7. Other hits (lower directness)

- **Giovannetti, Lloyd, Ruskai, quant-ph/0408103** ("Conditions for multiplicativity of maximal ℓ_p-norms of channels for fixed integer p"). Relevant to item 1 by analogy. Exact text: "We also conjecture that the channel is multiplicative for any p when it acts on a space of dimension d ≥ 2p−1." Conjecture 4: "The ℓ_p multiplicativity relation (3) holds for the channel W_d when the dimension d ⩾ 2p−1. This conjecture is proved for p = 2, 3, 4." Werner–Holevo: "Werner and Holevo showed that for d = 3 and p > 4.79 this map is not ℓ_p multiplicative." Transfer: maximal output ℓ_p norms are over all inputs, not restricted to SR ≤ 2; the structure (block decomposition of Ω(W,p)) is a template, not a result for our minimum.
- **Higuchi, Sudbery, Szulc, quant-ph/0209085** (v2, 18 Mar 2003). Abstract, verbatim: "We show that a necessary and sufficient condition for a set of n one-qubit mixed states to be the reduced states of a pure n-qubit state is that their smaller eigenvalues should satisfy polygon inequalities: each of them must be no greater than the sum of the others." Relevant to item 2 only by analogy: pure-state marginals, not a rank-2 projector.
- **Bravyi, quant-ph/0301014** (v2, 9 Jan 2003). Abstract-level: necessary and sufficient conditions for compatibility of mean-field states with pure states (n ≥ 3 qubits), via a partial-trace map. Relevant to item 2 by analogy only.
- **Klyachko, quant-ph/0409113** ("Quantum marginal problem and representations of the symmetric group"). Intro: "maximal eigenvalue of a mixed state with given margins, see Theorem 6.3.1". The statement of Thm. 6.3.1 was not extracted this round. Pure-state marginal problem; not a rank-2 projector result.
- **Qi, Gupur, Wu, Guo, arXiv:2402.18037** (PRA 110, 012406, 2024). Abstract: "a bound for N-undistillability is given, which is independent of the dimensionality of Werner states." Its threshold, as quoted in Bharti et al., is the zero of 1 + (1 − a)^k − (1 + a)^k. Already in TRANSFERS.md.

## 8. Competitor and new preprints

- **Tabia, Chen, Hsieh, arXiv:2608.08836** (arXiv date 9 Aug 2026; PDF dated 6 Oct 2026). Authors checked on the abs page. Abstract, verbatim: "We refute this: in every dimension d ≥ 3, one vertex of this region is two-copy distillable, via an explicit Schmidt-rank-two tight-frame witness." Already in COMPETITORS.md. Not a Werner-endpoint result, but a Schmidt-rank-two witness construction.
- **Fu, Gao, Park, arXiv:2607.21367** (23 Jul 2026). Authors confirmed on the abs page (earlier search snippet showed "Park" alone; the TRANSFERS3 author list is correct).
- **Song, Chen, arXiv:2607.23416** (26 Jul 2026). Authors confirmed on the abs page (earlier search snippet showed "Chen" alone; TRANSFERS3 author list is correct).
- **Search for November 2026 preprints**: arXiv quant-ph searches and Zenodo searches ("Werner endpoint", "NPT bound entanglement") returned no item dated after October 2026. No new competitor preprint from November 2026 was found. This is not proof that none exists.

## 9. Open items

- Check the rendered page for: Bharti Thm. 1.1 (½ coefficient), Fraser Thm. A (1/r coefficient), Johnston–Kribs Thm. 3.3 (sqrt formula), Costa Rico Conj. 2 and the review's Φ normalisation (§4).
- Re-fetch Costa Rico arXiv:2310.05726 and quote Conj. 2 from the full text.
- Read Klyachko Thm. 6.3.1 for the maximal-eigenvalue statement.
- Search for a "sum of local maximal eigenvalues" or Ky Fan-type bound for rank-two projectors directly (not found this round).
