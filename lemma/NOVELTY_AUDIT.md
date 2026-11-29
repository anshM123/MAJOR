# Novelty audit: overnight results vs. the research repo and WORKING_NOTES

Prepared 29 Nov 2026. Read-and-compare only: no mathematics re-derived, no scripts re-run, no git commit.

- Repo: `/home/user/anshm123/werner-npt-research` (read-only clone, HEAD `cdbaf89`).
- Notes: `/home/user/MAJOR/lemma/WORKING_NOTES.md` (7782 lines). Line numbers below are grep line numbers.
- Results read: `STATUS.md`; `agentV`, `agentN`, `agentR`, `agentM`, `agentK`, `agentU`, `agentL`, `agentX`, `agentG`, `agentH`, `agentJ`; `ideaP`, `ideaQ`, `ideaS`, `ideaW`.

Labels in the tables. "In repo?" uses: **same**, **stronger** (repo or notes state more), **weaker**, **partial**, **no** (not found). "NEW" is one of **NEW** (not in repo or notes as far as found), **PARTLY NEW**, or **NOT NEW**. "Not found" means not found with the search terms in section 6; it is not proof of absence.

---

## 1. Bottom line

- **Much of tonight's output restates results already in the repo or the notes.** The optimised one-copy P = Q compression lemma is exactly Conjecture QC (`compression-notes`). The Bernstein criterion, and M_3, are in `first-order-bound`. The first-order bound Σ_i‖Tr_iC‖² ≤ (k+1)‖C‖² is **proved** there for every n, not conjectured. The facet/no-finite-certificate statement behind Theorem R1 is in `OBSTRUCTIONS.md`. The adapted (top-2 eigenspace) failure is in `compression-notes` and in WORKING_NOTES item 387.
- **Genuinely new relative to both:** the sharp margin on product-spanned planes (N2); the qubit stochastic-dominance conjecture (N, SD2); the GHZ closed form for the L_g threshold and the real crossed Cauchy–Schwarz constant (K1, K4); the exact twirl counterexample to sum-of-products Lemma 5 (U); the single-product 3⊗3 reductions (X); the exact covariant bound α₁(3) (L); the restriction lemma and the 3→4 numerical failure of product-law recursions (G); Props Z and M (H); the vector-channel identity, the 𝒢_n theorems and Prop N1 (J); EP_{≤k} ⇒ M_k for k ≤ 7 by exact certificates (M).
- **Partly new:** the P ≠ Q and one-sided compression variants and the second-order mechanism of the adapted-choice failure (V); the critical-point identity (V2); the per-copy Werner box and the KF2 numbers (ideaQ, ideaS); the SD3 numerics and the [0, 1/3] monotone-event route (R).
- **Corrections to the record:** B1 is proved in the repo; M_3 is in the repo; V's optimised P = Q lemma is QC; ideaP's "adapted choice alone suffices" is contradicted by V and ideaW (section 3).

---

## 2. Tables

### 2A. Compression lemma (agentV, ideaP, ideaW) vs Conjecture QC

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| A1 | Optimised one-copy P = Q compression (rank-2 P) keeps r non-increasing, k = 2, 3, 4; max–min margin 0.83, 0.92, 0.992 (V, numerical) | **same.** A rank-2 projector on C³ is I − \|w⟩⟨w\|, so "optimised P = Q" *is* QC: `compression-notes/NOTES.md` l. 68 (statement), l. 76–101 (evidence, n ≤ 6). README l. 52 | 3437–3441, 3857–3858 | **NOT NEW.** Only the k = 4 max–min number (0.992) is new. The repo's own n = 4 ratio Δ/q_n ≈ 0.03 points the same way. |
| A2 | Optimised rank-2 compression with P ≠ Q (different projectors on the two sides) holds, k = 2, 3, 4. ideaP (P, Q free, 12 parameters): 100% at k = 2, 3 (V; ideaP) | **no.** The repo states QC only with P = Q (`compression-notes` l. 68). | none (grep "P ≠ Q", "two-sided" variant: no hit) | **NEW** as a variant. V §4 argues that any working choice must be unequal and non-orthogonal. |
| A3 | One-sided compression (P_i ⊗ I)C: max–min 0.995 at k = 3. Left-only fails at 2 of ideaW's k = 2 full-support points; right-only holds (V §1) | **no.** | none. WORKING_NOTES l. 4085 is Tomar's one-sided removal, a different statement. | **NEW** (numerics). |
| A4 | Prop V4 (proved): second-order lemma near a thin local minimum with P₀ = Q₀, via the H(∥)/H(⊥) splitting (V §3) | **partial.** `compression-notes` "Remark (first zeros)", l. 134–140: at a first zero every other compression strictly increases the form. | 3437–3441 (QC near zeros is local minimality) | **PARTLY NEW.** The explicit splitting is new. The qualitative fact is in the repo. |
| A5 | Prop V5 (proved) plus a clean k = 2 counterexample (`cex_adapted_k2.txt`, ratio 1.0605 at both copies): the adapted top-2 choice fails at second order (V §1, §3) | **partial.** `compression-notes` "Canonical directions that fail", l. 95–101: the least eigenvector of Tr_rest(CC* + C*C) (its complement is the top-2 eigenspace) fails, value −0.104 at a 2-copy operator. That is P = Q. V's version uses range and co-range projectors separately (P ≠ Q). | 5881 (top-2 planes, −0.094 at n = 2); 5980–5982 (item 387: top-2 eigenspace of the range marginal gives q(P_K C)/q(C) = 1.62, "QQ1 dead"); 5966 ("fails at thin zeros") | **PARTLY NEW.** The second-order mechanism and the clean counterexample are new. The failure of the rule is already known in both places. |
| A6 | Prop V2 (proved, any t): critical-point identity. Z is Hermitian and equals both Gram matrices; Δ(e,f) formula; Haar mean E Δ = (13/144)[(3 − t)𝓔 − t m‖C‖²] (V §2) | **partial.** `compression-notes` trace identity Σ_k Δ_s(e_k) = 2q_n − (1 − t)Σ_k q_{n−1}(X_{e_k}), l. 60–66 | 3854–3864 (QC exact difference formula; rank-1 Haar mean E Δ = [(7 + t)q_n − (1 − t²)q(Tr_s C)]/12 at l. 3864); 1514–1517 | **PARTLY NEW** (rank-2 P, Q and the critical-point restriction). Incremental. |
| A7 | Cor V3 (proved): under EP_{k−1}, at any negative critical point every compression strictly increases r. So the critical-point version of the lemma is EP_k itself (V §2, §5) | **partial.** `compression-notes` "Remark (first zeros)", l. 134–140 | 3437–3441; 3321 (thin-site zeros via Lemma 6.1) | **PARTLY NEW.** The extension from first zeros to all negative critical points. The same observation in substance. |
| A8 | ideaW (numerical): the adapted (top-2) lemma is false. Random rank-2 C fail 30% of the time at k = 2 (worst D = +0.081). A full-support, well-gapped k = 2 counterexample has D = +0.0497 (r = 0.128, ν₃ ≥ 0.1, gap 0.051). Constrained near-minimisers hold | **partial.** Same finding for the rule family (`compression-notes` l. 95–101) | 387, 5881, 5966 | **PARTLY NEW.** The specific full-support, well-gapped counterexample and the random-C failure rates. |
| A9 | ideaP (numerical): the optimised single-copy lemma holds in all tests, including near-minimisers. It also states that the "adapted choice alone suffices" at k = 3 | **partial** (QC numerically supported in repo). The adapted sentence is contradicted by V and ideaW. | — | **NOT NEW** as a lemma. The adapted sentence should be withdrawn (section 3). |

### 2B. Theorem N2 and the agentN reformulations

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| B1 | **Theorem N2** (proved, all k, d, t ∈ [0, ½], nonnormal allowed). If ran C and ran C* lie in span(f₁, f₂) with f₁, f₂ linearly independent fully product vectors, then q_k(t, C) ≥ (1 − 2t)(1 − t)^{k−1}‖C‖². Equality at Π₂ ⊗ |e⟩⟨e|^{⊗(k−1)} (N §2) | **weaker in margin.** `support-and-projector-notes/NOTES.md` l. 7 and README l. 59: Wu–Zou product-ray, q_n ≥ 0 for range in any plane through a product vector, any co-range, EP only. **Tangent class** `tangent-class/README.md` l. 230–236 (Thm 6): range and co-range in T_e, but at t = ½ and with a different margin. **Two-sector class** `two-sector-class/README.md` l. 6: needs A_s ⊥ B_s at each copy. | item 1 (l. 36–37: Wu–Zou product-ray for all n); 1562 (q is a facet); 3617 (product value at P_K ⊗ rank-one) | **PARTLY NEW.** The sharp margin for all t on product-spanned planes is new, including non-orthogonal product factors (which the two-sector and tangent classes do not reach). EP on these planes is **not** new (Wu–Zou). |
| B2 | N §1.1–1.3 (proved): crossed Cauchy–Schwarz (CCS) with margin μ; separability / 2×2 PPT form of M_k on compressions; common plane ⇔ Hermitian via Re/Im | **partial.** CCS for EP: `OBSTRUCTIONS.md` l. 15; `three-copy-notes/NOTES.md` l. 123. Re/Im identity: README l. 15 | 2779–2784 (Re/Im identity); 1580–1584 (monogamy ⇔ Ky Fan) | **PARTLY NEW** (margin version and separability form). Mostly reformulation. |
| B3 | N §1.4–1.5 (proved sector form; numerical): the "min" shortcut P𝒦(P)P ≥ μP is false for k ≥ 3 (−0.0743 at d = 2, k = 3) | **partial.** PSD rank-2 results in `support-and-projector-notes` (equal-weight PSD identity) | 173–191 (items 23–25) | **NEW** (the numerical counterexample to the shortcut). |
| B4 | N §3 **Conjecture SD2** (numerical, k ≤ 5, d = 2): the Bell-sampling count W stochastically dominates Bin(k − 1, ½) for every rank-2 C. Implies M_k at d = 2 | **no.** "Bell sampling" and "Pauli weight" do not occur in the repo or notes, except the facet statement at `OBSTRUCTIONS.md` l. 260–266 | none | **NEW** (conjecture and numerics; a clean all-k qubit target). |
| B5 | N §4 shadow LPs (numerical): the k = 3 LP certifies PSD M_3 at d = 2 and is negative at d ≥ 3 (−0.083 at d = 3, t = 0.3); k = 4 is negative already at d = 2 | **partial.** `OBSTRUCTIONS.md` l. 556 (two-replica LPs fail); l. 79–84 (fixed-size certificates fail by N = 3) | 1115–1118 (two-replica constraints = decomposability, needs ≥ 3 replicas); 223–225 (item 30) | **PARTLY NEW** (the qubit k = 3 LP certificate and the sign pattern). |

### 2C. Counting form and Theorem R1 (agentR)

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| C1 | R §0 law-of-N form (proved): q_k/‖C‖² = E[x^N], x = 1 − 3t; factorial moments F_j = A_j/3^j; product law N* = Bern(2/3) + Bin(k − 1, 1/3) | **partial.** `counting-form/README.md` (uniform-superposition reduction, not the Ω-law); `first-order-bound/paper` (Bernstein form) | **1568–1571** (tail form, Δ_j = P(K* > j) − P(K_C > j)); **1601** (K* = Bern(2/d) + (n − 1)Bern(1/d)) | **NOT NEW.** Already in the notes. |
| C2 | R SD3 (numerical): N ≤_st N* for every rank-2 C, k ≤ 6, d = 3. Set-level dominance for all 18 (k = 3) and 166 (k = 4) up-sets | **no.** `OBSTRUCTIONS.md` l. 209–217 is a dominance failure for a *different* count (antisymmetric count on real planes, 5 copies). Not a contradiction of SD3, but a warning | **1574** ("Sufficient for the endpoint: Δ_j ≥ 0 …", marked untested) | **PARTLY NEW.** The numerical check of the sufficient condition and the set-level dominance. |
| C3 | R §2.1 (proved implication): SD3 ⇒ M_k on [0, 1/3] (per site x^X = x + (1 − x)0^X, so every coefficient is a decreasing-event probability) | **no.** | 1574 (same sufficient condition, not split by t-range) | **NEW** (the monotone-event route on [0, 1/3]). |
| C4 | R Theorem R1 (proved): if EP_k holds, every linear certificate in the Ω-record law that certifies EP_k already contains EP_k. This excludes tail, Bonferroni and FKG-type arguments (per STATUS) | **largely same.** `OBSTRUCTIONS.md` l. 260–266 and `support-and-projector-notes/NOTES.md` l. 979–990: the endpoint is a facet of the identity-count polytope, with no finite positive combination of other valid linear inequalities (after twirling). README l. 89–93 | 1562 (q is a facet); 2305 (no linear certificate at n = 3 from 85 witnesses) | **PARTLY NEW.** Generality (any functionals of the full record T, no twirl, explicit zero family Π_V^{(j)} ⊗ rank-one). The Bonferroni/FKG wording is new. |

### 2D. M_k and the Bernstein route (agentM, agentK)

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| D1 | M §1 Bernstein decomposition (proved): q_k = Σ_j (2t)^j(1 − 2t)^{k−j}β_j; M_k ⟸ EP_k ∧ (b_j ≥ 0); the product is tight in every coefficient | **same.** `first-order-bound/paper/main.tex` l. 625–640: the identity over Bernstein weights and the sufficient condition A_k(C) ≥ C(n−1,k)2^{−k}‖C‖², which is M's b_j ≥ 0 in another basis | 747–749 (item 578: "paper's Corollary (all m) = all binomial moments B_j ≤ B_j^prod"); 1599 (moment bounds (m)) | **NOT NEW.** |
| D2 | M §2 **M_3 for every d** (proved), given EP_3 and EP_2, with an explicit linear combination b_1, b_2, b_3 | **same result.** `first-order-bound/paper/main.tex` l. 97–99 and README: "for three copies the middle one follows from the two-copy theorem and Tomar's three-copy theorem" | 2504 ((Q′) for n = 3, every d, all t); 2087 | **NOT NEW** as a result. The proof route is new. |
| D3 | M §4 **B1**: Σ_i‖Tr_iC‖² ≤ (k+1)‖C‖² for rank ≤ 2. M lists it as conjectured for k ≥ 4 (proved for k ≤ 3). K §I also says "not proved for k ≥ 3" | **stronger in repo: proved for every n.** README row l. 44; `first-order-bound/paper/main.tex` l. 27 (Σ_i‖Tr_iZ‖² ≤ (n − 1)‖Z‖² + ‖Z‖₁²) and l. 32 (rank two ⇒ (n + 1)‖C‖²) | 749; 1603 (notes say "all-n proof open", behind the repo) | **NOT NEW.** Correct the record (section 3). |
| D4 | M §3 **EP_{≤k} ⇒ M_k for 3 ≤ k ≤ 7** (exact certificates, sympy-verified); M_4(d) ⟺ EP_4(d) | **no.** The repo states the margin only as a conjecture (`first-order-bound/paper/main.tex` l. 89–91, 625–640) | 1601–1603 (M_k as conjecture); 2504 (k = 3 only) | **NEW** for k = 4…7, computer-assisted. Caveat: M_k ⟹ EP_k is immediate at t = ½ (μ = 0), so "⟺" is one line. The content is EP_{≤4} ⇒ M_4. |
| D5 | M §4 numerics: b_j ≥ 0, minimised at the product profile, for small (d, k) (complex UV†) | **partial.** The sufficient criterion is in the repo (D1) | 747–749, 1599–1603 | **PARTLY NEW** (more (d, k) numerics). Minor. |
| D6 | K Prop M-ind (proved): if τ_i ≤ 2 at some copy, q_k(t, C) ≥ μ_{k−1}(t)(‖C‖² − t‖Tr_iC‖²) | **partial.** `copy-amplification/README.md` l. 69–70 (Tomar Lemma 6.1 thin-site removal for every n); `orbit-notes/NOTES.md` l. 38, 415 | 3321, 3648, 4085 (Lemma 6.1 uses) | **PARTLY NEW** (the t-dependent form). Does not touch class (b), as K says. |
| D7 | K Part II (numerical + proved facts): no full-support near-zero minimisers at k = 3, 4 (d = 3, t = 0.45, 0.49); μ_4 is the product value to t = 0.49; class (b) (full support) is the obstacle | **partial.** `orbit-notes/NOTES.md` (thick critical points for n ≤ 5 are saddles; descent ends at product value) | 3321 (no thick zeros at three copies); 5534–5541 (descent ends at product value) | **PARTLY NEW** (k = 4 numerics). Qualitative content known. |
| D8 | K Theorem K1 (proved upper bound; equality conjectured): L_g(n) fails for g > g_GHZ(n) = 2 + 4/(2^{n−1} − 1 + (−1)^n). Values 4, 4, 5/2, 16/7, 17/8, 64/31 for n = 2…7. g*(n) → 2 | **no.** No L_g, no threshold g, no Jacobsthal numbers in the repo (grep) | none (grep for "L_g", "g*", "Im(ab") | **NEW** |
| D9 | K K2–K4: complex rank-2 open plane has threshold 2 already at n = 1 (K2). No n-independent fixed-g > 2 argument, since g* → 2 (K3). L_g ⇒ real crossed Cauchy–Schwarz RCS_k(c = 2/g) with sharp c_k = 2/g_GHZ(k+1), numerical for k ≤ 4 (K4) | **partial.** Complex CCS equivalent to EP_N: `OBSTRUCTIONS.md` l. 15. CCS not tensor-stable: `three-copy-notes/NOTES.md` l. 123 | none for the real RCS constant | **NEW** (the sharp real constant and the K4 reduction; K3 follows from K1). |

### 2E. Twirl counterexample and Faisal-type certificates (agentU, agentL, agentX)

These concern the literature preprint Faisal arXiv:2611.34921. The repo and notes contain no Faisal, Eriksson, Pullagurla or Xiong material. The literature standing of those claims was **not** checked here.

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| E1 | U (proved, exact): for sums of products, Lemma 5 is false. Every bipartite state has a sum-of-products certificate, via the twirl T = Σ_V p_V Ad_V ⊗ Ad_V. The distillable ρ(3, −1) passes (`verify_sum.py`, α = −17/50, −1/2, −1). Per-term certificates reduce to a single-product question (proved) | **no.** "Lemma 5", "sum of products", twirl certificate absent. `whole-problem-routes` Lemma 7.7 (l. 616) is a different lemma | no hit ("Lemma 5" absent; l. 243 is an unrelated twirl identity for q) | **NEW** (exact). |
| E2 | U §2 (proved): the family v + w = u_n does not cover DiVincenzo et al.'s β-pairs for a general C | **no.** | no | **NEW** (with E1). |
| E3 | L §0–1 (exact, read): verification that Faisal's d = 8 construction is correct (Lemma 3 in integer arithmetic; Lemma 4 read; spot checks) | **no.** | no | **NOT NEW** as our result: verification of a literature preprint. Report it as a verification. |
| E4 | L §2 (exact necessary condition): in the covariant flagged family, Lemma 4's conclusion fails at n = 1 for every α < α₁(3) = −0.1836 (real root of 81α⁴ − 18α² + 68α + 13 in (−1, 0)). One-copy SDP best α ≥ −0.18312 (numerical). Such certificates reach only PPT qutrit Werner states | **no.** "81α" and "0.1836" absent. `tangent-class/README.md` l. 351 has an unrelated balanced-margin plateau at −0.16 to −0.18 | no hit | **NEW** (exact polynomial bound). The STATUS claim that covariant certificates are impossible for d = 3…7 (Eriksson, Pullagurla, Xiong) was **not** checked. |
| E5 | X §1–2 (proved): single-product formulation; J = Q always satisfies (2a), (2b), (2d); only (2c) can fail; both L∘T and M∘T must be non-CP | **no** ("single product" absent, apart from an unrelated code comment) | 223–225 (item 30: convex certificates fail; different object) | **NEW** |
| E6 | X §3–4 (proved): twirl reduction (an NPT single-product certificate exists iff a G-covariant product certifies a Werner state with α < −1/3). A one-copy convex dual cannot prove the obstruction | **no.** | no | **NEW** |
| E7 | X numerical + **Conjecture**: no NPT single-product point (inf Tr(Fσ) = 0); conjecture: every single-product-certified 3⊗3 state is PPT (d = 3, 4) | **no.** | no | **NEW** (conjecture). |

### 2F. No-go results of agents G, H, J, K

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| F1 | G §2 Lemma R (proved): restriction of a level-k certificate of Q_{n+1} along an isotropic or real w gives certificates of Q⁺_n and Q⁻_n. Corollary: Conjecture at n + 1 ⇒ (C⁺_n) | **no.** | no (isotropic-z hits unrelated) | **NEW** |
| F2 | G §3 (numerical): product-law / transfer recursions Y_{n+1} = Σ L_m(Y_n) ⊗ R_m are separable across the new cut and fail PPT at 3 → 4. Margins: −1.84·10⁻⁴ across 123|4, −1.08·10⁻³ across 12|34, −5.8·10⁻³ PPT at every site | **no.** | transfer hits (l. 83, 114, 3946) are MPS transfer maps, unrelated | **NEW** (numerical). |
| F3 | G §4 four-replica relaxation: C⁺_4 (value 0 to about 3·10⁻⁶) and Q⁻_4 (0 to 8·10⁻⁶) certified without the ideal | **partial.** `four-replica-notes/` (replica relaxations for Hermitian rank-2 projectors; exact at n = 4 on that class) | 1747–1749 (Hermitian 4×4 reduction) | **PARTLY NEW.** The isotropic-z ladder is new; the replica method is in the repo. |
| F4 | H §4 Prop Z (proved): Q_n vanishes on 𝒱_ij = {v_i ⊗ v′_j ⊗ X : vᵀv = v′ᵀv′ = 0, X real}. So no EP-derived localiser with constant or linear multipliers can enter an exact certificate; multipliers need degree ≥ 4 | **no.** | no | **NEW** |
| F5 | H §4 Prop M (proved): the admissible holomorphic quadratic multipliers are δ- and ε-contractions with no j = 2 pair type at two or more sites | **no.** | no | **NEW** |
| F6 | H §1–3 (numerical): EP-derived localisers (slices, thin-copy, ε-type) do not lower the three-replica LP. Thin-copy localisers raise it from −0.1005 to −1/22 (n = 4), −0.0825 to −0.0230 (n = 5), −0.1356 to −0.0294 (n = 6); none reaches 0 | **partial.** Thin-site removal: `copy-amplification/README.md` l. 69–70 | 3321, 3648 | **PARTLY NEW** (the LP numbers). |
| F7 | J §1 (proved): real-skew channel identity. Appending a site splits 4Q_{n+1}(z) = s + c₁ (symmetric channel and vector ε-channel) | **partial.** Real-skew reductions: `whole-problem-routes` §3 (Prop S); `support-and-projector-notes/NOTES.md` l. 1504–1518 (TN_2 for real skew); `counting-form/README.md` l. 22 | 2779–2784 (Re/Im identity); 1346 (double-skew Ky Fan) | **PARTLY NEW** (the vector-channel form; "vector channel" absent from both). |
| F8 | J §3 (proved): 𝒢_n is convex and O(3)-invariant, 𝒢_{n+1} ⊆ 𝒢_n; EP_{n+1} ⇔ I ∈ 𝒢_n | **no.** | no | **NEW** |
| F9 | J §0 table (proved λ₊(n) ≤ 4 for n ≥ 2; certified λ₊(4) ≤ 2.500004 and λ₊(5) ≤ 2.285719; λ₋ lower bounds for n ≥ 4) | **no.** | no | **NEW.** These are the same numbers as K's g*(4) = 5/2 and g*(5) = 16/7 (K §I.1); merge the two (section 3). |
| F10 | J §4 vector-channel box H_n(ℓ_n, u_n) as the best hypothesis (numerical; vanishes on the zero families) | **no.** | no | **NEW** (as a hypothesis only). |
| F11 | J §5 **Prop N1** (proved): no-go for convex closure with a bounded open site. Filterings of cones of valid operators with σ^Γ ⪰ 0 over k consecutive levels cannot reach W | **partial.** `OBSTRUCTIONS.md` l. 79–84 (fixed-size convex certificates fail by N = 3, numerical); l. 260–266 | 223–225 (item 30, numerical) | **PARTLY NEW** (structural statement). |
| F12 | J §6 thin new-site lemma (proved for g ≤ 2; numerical beyond) | **partial.** Thin-site removal (Tomar Lemma 6.1): `copy-amplification/README.md` l. 69–70 | 3648, 4085 | **PARTLY NEW** (the g-version). |

### 2G. ideaQ and ideaS

| # | Our result (agent, label) | In repo? (location) | In WORKING_NOTES? (lines) | Genuinely new? |
|---|---|---|---|---|
| G1 | ideaQ (proved witness; numerical boundary): q_k(t, Π ⊗ ψ)/‖C‖² = (1 − 2t_i) q_{k−1}(t_{−i}, ψ); W(t) = min_i (1 − 2t_i)Π_{j≠i}(1 − t_j); the positivity region of per-copy weights lies in [0, ½]^k; the k = 2 boundary is the faces t_i = ½ | **partial.** Per-copy budget: `copy-amplification/README.md` (Σ_i(1 − v/u_i)₊ ≤ m). Per-copy product rule ∏(2a_s − ½) ≥ ½ for the map 𝒫_a: `whole-problem-routes`. The per-copy Werner box was not found | 3615–3617 (product value at P_K ⊗ rank-one; qubit reduction); 2149–2152 (operator forms) | **PARTLY NEW** (per-copy Werner box and the witness formula) |
| G2 | ideaS (exact padding identity M_{k+1} = (1 − t)M_k; numerical: KF2 minimum 0.4918 (not ½) at k = 2; the KF2 bound fails at every k ≥ 2; GAP at k = 1 corrected) | **partial.** The (1 − t) product-copy factor is the product-value structure of `first-order-bound/paper/main.tex` l. 91. Crossed Gram / CCS: `OBSTRUCTIONS.md` l. 15 | 3617, 3626; 1747–1749 | **PARTLY NEW** (the KF2 value and the failure numbers). The padding identity is not new. |

---

## 3. Conflicts and corrections

1. **Adapted choice.** ideaP says the adapted choice "alone suffices" at k = 3. V (explicit k = 2 counterexample, ratio 1.0605; k = 3 failures) and ideaW (failures on random and full-support C) say it fails. ideaP's random samples sit in the easy regime (r ≈ 0.5–0.9, by its own caveat), so they do not test the adapted rule near the critical region. Withdraw that sentence. STATUS's "adapted false" stands.
2. **"Optimised compression lemma" is QC.** The optimised P = Q lemma in V and ideaP is Conjecture QC (`compression-notes` l. 68). The new content is the P ≠ Q variant and the one-sided variant (A2, A3). STATUS should credit QC.
3. **B1 is proved in the repo.** M §4 lists Σ_i‖Tr_iC‖² ≤ (k+1)‖C‖² as conjectured for k ≥ 4, and K §I says it is "not proved for k ≥ 3". The repo proves it for every n (`first-order-bound`). M_3 is also the repo's three-copy case (D2). Both notes files are out of date on this.
4. **J and K describe the same numbers.** J's certified λ₊(4) ≤ 2.500004 and λ₊(5) ≤ 2.285719 are the GHZ values g*(4) = 5/2 and g*(5) = 16/7 that K derived in closed form. Merge them into one object and check that the conventions agree (λ₊ and g* may differ by a normalisation).
5. **Theorem R1 has a repo predecessor.** STATUS presents R1 as new. The repo's facet statement (`OBSTRUCTIONS.md` l. 260–266; `support-and-projector-notes` l. 979–990) already excludes finite linear certificates in identity-count coordinates. R1 generalises this to any functionals of the full record. Cite the repo as prior work.
6. **SD3 vs the repo's dominance failure.** `OBSTRUCTIONS.md` l. 209–217 shows dominance failing at five copies, but for a different count (antisymmetric count on real planes). That is not a contradiction of SD3 (Ω-count, complex rank-2, d = 3). It is a warning that stochastic dominance can fail, so SD3 should stay numerical, as R states.
7. **Consistent, no action needed.** L's necessary bound α₁(3) = −0.1836 sits below the one-copy SDP bound −0.18312, so the two are consistent. K's sharp RCS constant and K1 agree. V's k = 4 max–min margin (0.992) and the repo's n = 4 ratio (≈ 0.03) are both small margins from different adversaries.

---

## 4. Items the brief named (confirmed, already in the notes)

- **Re/Im splitting:** WORKING_NOTES l. 2779–2784 (item 127); repo README l. 15.
- **Kramers pairs give zeros for odd n:** l. 49–51.
- **GHZ zero for odd n:** l. 1535–1537.
- **Hermitian rank-2 endpoint ⇔ 4×4 PSD form:** l. 1747–1749; also in `four-replica-notes/`.
- **Rank ladder (rank 3 gives −1/4 at n = 2):** l. 2917–2919.

---

## 5. Not checked, and caveats

- **Repo and notes only.** The literature was not checked: Faisal arXiv:2611.34921, Eriksson / Pullagurla / Xiong, Tomar (Zenodo), Wu–Zou arXiv:2608.02647, FHPV, BGH, Costa Rico–Wolf, Gao. Rows E1–E4 and the STATUS literature bullets depend on that.
- **Keyword search.** "Not found" means not found with the terms in section 6. WORKING_NOTES is 7782 lines: I used its headings, numbered items and the passages at each cited line, not every line.
- **Agent files.** I read the verdict and claim sections of each file. agentG, agentH and agentJ were checked via their summaries and proposition statements, not line by line. agentY (still running) is not included.
- **No mathematics re-derived, no scripts re-run, no commit.**

---

## 6. Search terms used

Repo (`--include` on .md, .tex, .py; binary files excluded): Bernstein; Jacobsthal; GHZ threshold; g*(n); L_g; crossed Cauchy–Schwarz; RCS; Faisal; 2611.34921; Pullagurla; Eriksson; 81α; 0.1836; covariant (flag/certif/family/ansatz); single product; flagged product; Re/Im; one-sided; P ≠ Q; product law; transfer recursion; localizer; Positivstellensatz; ladder; isotropic; Im ρ; padding; stochastic; dominan*; Bonferroni; FKG; facet; Pauli weight; Bell sampling; wedge; ∧; real skew; Finsler; Thorpe; imaginary part; top-2; Lemma 5; Lemma 7; sum of products; per-term; Clifford; Haar average; per-copy weight; box.

WORKING_NOTES: adapted; top-2; eigenprojector; compression (lemma, conj, QC); Haar; one-sided; left-only; Lemma 6.1; product-plane / product-spanned; (1−2t)(1−t)^{n−1}; SCI; tail form; K*; Ky Fan; isotropic; z^T z; g*; L_g; thin-site; real skew; Positivstellensatz; localizer; Brauer; replica; vector channel; Kramers; GHZ; M_k; Bernstein; b_j; law of N; facet; linear certificate; LP certificate; Bonferroni; FKG; stochastic; dominance; Bell sampling; Pauli weight; covariant; flag; Faisal; Eriksson; Pullagurla; 2611; 2608.02647; Xiong; anchor; transfer; ladder; Im ρ.
