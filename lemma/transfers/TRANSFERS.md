# Literature transfers for q_n(C) >= 0 (rank-2 C, all n)

Scope: literature search only. Nothing here is proved by me. IDs were checked by fetching arXiv abstract pages unless marked "search snippet only". Dates are arXiv submission dates as shown on the abstract pages.

## Summary of what the literature gives

- **n = 2 is essentially done, in the 2026 preprints.** For n = 2, q_2(C) = ||C||^2 - (1/2)(||Tr_1 C||^2 + ||Tr_2 C||^2) + (1/4)|Tr C|^2. Fraser–Huber–Pozsgay–Vona (arXiv:2607.24309) prove a partial-trace inequality ||Tr_1 C||^2 + ||Tr_2 C||^2 <= r ||C||^2 + (1/r)|Tr C|^2 for rank(C) <= r. Setting r = 2 and halving gives exactly q_2(C) >= 0 for rank-2 C. (This algebra is my own check of the mapping, not a result from the paper.)
- **Bharti–Gajjala–Haug (arXiv:2607.24479)** give a closely related sharp dimension-free inequality and reduce k-copy undistillability to nonnegativity of an "endpoint partial-trace form". This is the closest structural match to q_n for n >= 3. They do not solve k >= 3; they give three exact reformulations and two partial many-copy results.
- **No published theorem gives q_n >= 0 for all n.** The general-n question is open in every source found. The known all-n results are either for shadow-type enumerators with different weights (Rains), or for tensor-stability frameworks that do not directly yield the Werner-endpoint statement.
- The 2026 preprints are not peer reviewed as far as I could tell. Treat them as claims to be checked.

## Ranked candidates

### 1. Fraser, Huber, Pozsgay, Vona, "On the two-copy distillability of Werner states and a new partial trace inequality"
- arXiv:2607.24309, submitted 27 July 2026. Authors per abstract page: Thomas C. Fraser, Felix Huber, Balázs Pozsgay, István Vona.
- Statement (abstract, verbatim): for all C in M_{d1 d2}(C) of rank at most r <= d1 d2,
  ||tr_1(C)||_F^2 + ||tr_2(C)||_F^2 <= r ||C||_F^2 + (1/r) |tr(C)|^2.
  Also: rho(d, alpha) is two-copy undistillable for every d >= 2 iff alpha >= -1/2. They say this answers the two-copy distillability of rho(4, -1/2) in the negative and settles Problem 5 of "Five Open Problems in Quantum Information Theory".
- Mapping to q_n: with r = 2 and rank-2 C, the inequality is exactly q_2(C) >= 0. The -1/2 threshold in alpha matches the -1/2 per-site weight in q_n, which suggests the rho(d, alpha) family at alpha = -1/2 is the NPT endpoint. This needs checking against the paper's parametrization.
- Transfer: **direct hit for n = 2.** Does not address n >= 3. The question for the report is whether their proof technique (a rank-dependent partial-trace bound) iterates over n.

### 2. Bharti, Gajjala, Haug, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions"
- arXiv:2607.24479, submitted 27 July 2026.
- Statements (abstract excerpts): a sharp, dimension-free inequality bounding the sum of squared HS norms of the two partial traces plus one half of the squared modulus of the trace. Two-copy distillable iff alpha < -1/2 for all d >= 2 and -1 <= alpha <= 1. "Undistillability is equivalent to nonnegativity of the endpoint partial-trace form." For k copies they give three exact formulations of the remaining problem, say the two-copy proof does not formally induct, and construct constants gamma_k > 0 such that alpha >= -gamma_k implies k-copy undistillability in every dimension. A tensor-factorized witness result under a support condition is also claimed.
- Mapping to q_n: the "endpoint partial-trace form" is the natural analogue of q_n for general k. Their three reformulations of the k-copy problem are the most likely source of a transferable reformulation of the all-n conjecture. Their gamma_k results are for alpha near -1/2 from above, so they do not directly cover the endpoint alpha = -1/2 unless gamma_k >= 1/2. Not checked.
- Transfer: **strong candidate for n >= 3 structure.** Read their three reformulations first.

### 3. Müller-Hermes, Reeb, Wolf, "Positivity of linear maps under tensor powers"
- arXiv:1502.05630, submitted 19 Feb 2015 (v2 20 Dec 2015). Published J. Math. Phys. 57, 015202 (2016) per search snippet (journal reference not verified on the abstract page).
- Statements (abstract): tensor-stable positive maps exist in dimension >= 3 in the sense that for each n there are non-trivial maps positive under n-fold tensor powers; for two-dimensional spaces no non-trivial map is positive under all tensor powers; the existence question reduces to a one-parameter family of maps; an affirmative answer would imply NPPT bound entanglement.
- Mapping to q_n: the framework (positivity stable under all tensor powers, one-parameter reduction) is the closest general theory to the "for all n" structure. It is not about partial traces or Hilbert–Schmidt norms, so a transfer would need the reduction to be rewritten for q_n. Note the explicit one-parameter reduction is a possible lever: if q_n >= 0 can be cast as a tensor-stable positivity of a map on qutrit matrices, the same reduction would apply.
- Transfer: **indirect, but the only framework found that addresses all-n tensor stability.**

### 4. Müller-Hermes, "Decomposability of linear maps under tensor products"
- arXiv:1805.11570, submitted 29 May 2018 (v2 15 Jan 2019).
- Statement (abstract): any decomposable map that is neither completely positive nor completely copositive loses decomposability after enough tensor powers.
- Mapping to q_n: explains why all-n statements are hard in this area, and says the PPT-type structure is not stable under tensor powers. Only relevant as context.
- Transfer: **weak.**

### 5. Rains, "Quantum shadow enumerators"
- arXiv:quant-ph/9611001, 1996 (revised Feb 1997; IEEE Trans. Inf. Theory 45 (1999)). Verified by fetching the abstract page.
- Statement (abstract): introduces a shadow enumerator from the classical theory of shadow codes; the shadow machinery gives that any code of length n corrects at most floor((n+1)/6) errors.
- Mapping to q_n: Rains' shadow inequalities are nonnegativity results for alternating sums over subsets of subsystem purities, which is the right shape. Differences: the sign pattern is +/-1 per site (a character-type sign), not the uniform -1/2 per site in q_n. The quantities are Tr(rho_K^2)-type purities of states, not HS norms of partial traces of a rank-2 operator. No rank-2 or isotropic restriction appears in the abstract. The q_n inequality is not a Rains shadow with weights as stated. A possible route is the generalized state inversion of Eltschka–Huber–Gühne–Siewert (below), which expresses shadow inequalities as linear entropy constraints. Whether a -1/2 weighting arises from a generalized shadow map was not checked.
- Transfer: **shape match, weights missing.** The most natural place to look for a general nonnegativity theorem with a per-site parameter.

### 6. Eltschka, Huber, Gühne, Siewert, "Exponentially many entanglement and correlation constraints for multipartite quantum states"
- arXiv:1807.09165, submitted 24 July 2018. Phys. Rev. A 98, 052317 per search snippet (not verified on abstract page).
- Statements (abstract): defines a generalized state inversion map; derives linear inequalities for linear entropies of subsystems; the map is "directly linked to the shadow inequalities proved by Rains".
- Mapping to q_n: gives a systematic way to produce many linear inequalities of q_n type from shadow-type constructions with varying weights. Not checked whether the -1/2 weight is among them.
- Transfer: **medium-low, but worth checking for an explicit weight family.**

### 7. Huber, Eltschka, Siewert, Gühne, "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity"
- arXiv:1708.06298, submitted 21 Aug 2017 (v2 29 Nov 2017). J. Phys. A 51, 175301 (2018) per search snippet.
- Statement (abstract): generalized shadow inequalities with weight enumerator machinery give new bounds on AME states in dimensions larger than two.
- Mapping to q_n: qudit generalized shadow inequalities. Same caveat as Rains: sign structure differs, and no rank-2 restriction. Shows that qudit generalizations exist and have been used.
- Transfer: **weak to medium.**

### 8. Pankowski, Piani, Horodecki, Horodecki, "A few steps more towards NPT bound entanglement"
- arXiv:0711.2613, submitted 16 Nov 2007. IEEE Trans. Inf. Theory 56, 4085–4100 (2010).
- Statement (abstract): a "half-property" for the maximal overlap of a projector with Schmidt-rank-two states, proved for several classes; general bound c < 3/4 for the overlap.
- Mapping to q_n: pre-2026 partial result on the two-copy problem for a specific NPT state. Rank-two Schmidt structure is similar to rank-2 operator structure. The 2026 papers appear to supersede it for n = 2.
- Transfer: **low now; historical context.**

### 9. Vianna, Doherty, "Study of the distillability of Werner states using entanglement witnesses and robust semidefinite programs"
- arXiv:quant-ph/0608095, submitted 11 Aug 2006. Phys. Rev. A 74, 052306 per search snippet.
- Statement (abstract): exact numerics showing 2-undistillability in a region previously conjectured undistillable; bases giving expressions for witnesses and for tensor products of Werner states with arbitrary copies.
- Mapping to q_n: not a theorem about q_n, but the basis for tensor products of Werner states is a practical tool for numerically testing q_n for small n and for checking any reduced form from items 1–2. The abstract does not state a many-copy conjecture; the search summary's wording on that point was not confirmed.
- Transfer: **useful for numerics, not a proof.**

### 10. DiVincenzo, Shor, Smolin, Terhal, Thapliyal, "Evidence for bound entangled states with negative partial transpose"
- arXiv:quant-ph/9910026, submitted 6 Oct 1999, revised 27 Oct 2000. Phys. Rev. A 61, 062312 (2000).
- Statement (abstract, from search snippet): a two-parameter family of NPT states, with evidence (not proof) that they are undistillable. Origin of the all-copies conjecture.
- Mapping to q_n: source of the conjecture that Tabia et al. partly refute (see below).
- Transfer: **context.**

### 11. Tabia, Chen, Hsieh, "Two-copy distillability of one-copy-undistillable negative-partial-transpose states in every dimension"
- arXiv:2608.08836, submitted 9 Aug 2026 (v2 5 Oct 2026). Verified by abstract page.
- Statement (abstract): refutes a DiVincenzo et al. conjecture that a one-copy-undistillable region stays undistillable at all copy numbers, in every d >= 3. The counterexample is a vertex that is two-copy distillable, built with a Schmidt-rank-two tight-frame witness. Other states in that region are provably two-copy undistillable. Twirling the counterexample into Werner form makes it two-copy undistillable.
- Mapping to q_n: caution. The refuted claim concerns a region of general NPT states, not the Werner endpoint that q_n tracks. The Werner-endpoint all-n conjecture is not refuted here. A Werner-form counterexample would be needed to refute q_n, and the paper says twirling gives two-copy undistillability.
- Transfer: **warning, not a transfer.**

### 12. Fu, Gao, Park, "A solution to 2-copy distillability of Werner states"
- arXiv:2607.21367, submitted 23 July 2026 (v3 5 Oct 2026).
- Statement (abstract): Werner states in arbitrary dimension are 2-copy distillable iff 1-copy distillable.
- Mapping to q_n: resolves the Werner two-copy question by a different route from Fraser et al. and Bharti et al. Says nothing about k >= 3 in the abstract. Note: the abstract shown does not mention d = 3 numerics. A search snippet said "strong numerical support, specifically for d = 3", which this paper's abstract does not confirm.
- Transfer: **context for n = 2; no n >= 3 content.**

### 13. Qi, Gupur, Wu, Guo, "Unveiling NPT bound problem: from distillability sets to inequalities and multivariable insights"
- arXiv:2402.18037, submitted 28 Feb 2024.
- Statements (abstract): decomposes N-copy undistillability verification into repeated 1-copy checks; gives an N-undistillability bound independent of dimension for Werner states; states the Werner case is still the central open case.
- Mapping to q_n: the reduction to repeated 1-copy checks is a possible tool for all-n, but the abstract gives no inequality for q_n. Pre-2026, and superseded in part.
- Transfer: **low-medium.**

### 14. Dür, Cirac, Lewenstein, Bruß (2000)
- arXiv:quant-ph/9910022, 1999. Search snippet only. The arXiv title is "Distillability and partial transposition in bipartite systems" (PRA 61, 062313 (2000) per my recollection, not verified). The title in the request, "Distillability and non-distillability of mixed states of bipartite quantum systems", did not match the arXiv listing.
- Statement (snippet): for 2 x N systems, NPT is necessary and sufficient for distillability (secondary characterization, not verified against the paper).
- Mapping to q_n: background only.
- Transfer: **context.**

### 15. Cadney, Huber, Linden, Winter, "Inequalities for the ranks of quantum states"
- arXiv:1308.0539, 2013. Published as "Inequalities for the ranks of multipartite quantum states", Linear Algebra Appl. 452 (2014) 153–171 per search snippet. Search snippet only, abstract not fetched.
- Statement (snippet): rank inequalities for marginals of multipartite states, proved via strong subadditivity. A follow-up (arXiv:2105.07679) reports a complete picture of four-party linear rank inequalities.
- Mapping to q_n: concerns ranks of marginals, which is a different functional from HS norms of partial traces of a rank-2 operator. Possible use: rank constraints on Tr_J C (rank(Tr_J C) <= 2^{...}) that could replace a norm bound. Not checked.
- Transfer: **weak.**

### 16. Watrous, "Many copies may be required for entanglement distillation"
- arXiv:quant-ph/0312123, submitted 15 Dec 2003. Phys. Rev. Lett. 93, 010502 (2004).
- Statement (abstract, partial quote): for every n there are distillable states for which n or fewer copies cannot distill an entangled pair.
- Mapping to q_n: shows that finite-copy undistillability is not monotone-obvious; relevant as a warning that any n-copy test can be insufficient for distillability. Not an inequality.
- Transfer: **context.**

### 17. Navascués, Pironio, Acín, "A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations"
- arXiv:0803.4290, submitted 31 Mar 2008. New J. Phys. 10, 073013 (2008) per search snippet.
- Statement (snippet): an SDP hierarchy converging to quantum correlations.
- Mapping to q_n: the hierarchy concerns Bell correlations, not tensor-power positivity of partial-trace functionals. No direct tensor-power convergence result found.
- Transfer: **weak.** Shows that convergent hierarchies exist; does not give a per-n certificate for q_n.

## Gaps found

- **Sector lengths (2025):** Serrano-Ensástiga, Giraud, Martin, arXiv:2507.12680 (submitted 16 July 2025; v2 7 Jan 2026). The abstract defines sector lengths and says achievable values form a polytope, with quantum shadow enumerators evaluated at vertices. It does not mention AME states, contrary to an earlier search summary. Transfer: **weak.**
- **Pankowski et al. half-property:** superseded for n = 2 by the 2026 papers.
- **Nothing found** for: a Brauer-algebra or O(3) partial-transpose spectral theorem for Werner-type operators; a de Finetti or replica argument for tensor-power positivity of q_n; a 2018–2026 claimed proof of the all-copies Werner conjecture (the 2026 papers handle n = 2 and partial k >= 3).

## Suggested next steps (not done)

1. Read Bharti–Gajjala–Haug (arXiv:2607.24479) in full, especially the three reformulations of the k-copy problem, and check whether the endpoint partial-trace form equals q_n.
2. Read Fraser et al. (arXiv:2607.24309) to see whether their partial-trace proof iterates over tensor factors.
3. Check whether the -1/2 threshold in rho(d, alpha) is the same as the -1/2 weight in q_n.
4. Numerically test q_n for n = 3, 4 on rank-2 C using the Vianna–Doherty basis approach, to know whether a counterexample is plausible before investing in a proof.
