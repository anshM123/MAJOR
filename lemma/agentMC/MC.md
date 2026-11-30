# agentMC: from the single-click endpoint (SC) to more clicks — reductions, no-go results, payoff

Labels: **[proved]** (complete argument here; inputs taken as true are listed), **[numerical]**, **[conjecture]**.
Every use of the single-click endpoint is marked **(uses SC)**. SC: rank-≤2 C with Tr_J C = 0 for all |J| ≥ 2
⇒ Σ_i‖Tr_iC‖² ≤ 2‖C‖², i.e. P₁ ≤ 2/3, i.e. P₁ ≤ 2P₀ on V_1.
Only `lemma/agentMC/` was written (ddelib.py is an unmodified copy of agentDDE's). Nothing committed; no jobs left running.

Notation (DDE/CT/TB): σ = 3s − 1 (σ = 1/5 at s = 2/5), r = r_s(C) = q_s(C)/‖C‖² = E[(−σ)^K], T = random click set,
P_k = P(K = k), V_M = M-slice = {K ≤ M a.s.}. Pair graph G(C) = {ik : Tr_{ik}C ≠ 0}; for C ∈ V_{M+1} the
(M+1)-hypergraph H(C) = {J : |J| = M+1, Tr_J C ≠ 0}. "Q", "Φ" = no-click / click projectors per site.

## 0. Verdict

1. **Q1 (2-slice from SC).** No complete reduction exists inside the rank-preserving *separable* calculus.
   - What SC does give, with explicit constants **(uses SC)**: on V_2, P₁ ≤ 2χ_f(G(C))·P₀. Hence
     r_s ≥ min(σ², (1 − 2χ_fσ)/(1 + 2χ_f)), and BC_2(s) holds whenever χ_f(G) ≤ 1/(2σ) (= 5/2 at s = 2/5) (§2.3).
     This inequality is tight at n = 4 [numerical].
   - At s = 2/5, BC_2 is *exactly* P₁ ≤ 1/6 + 4P₀. It follows from the no-click floor P₀ ≥ 1/6 on V_2 alone (§2.1).
     NC_2 (DDE) conjectures 2/9.
   - The "random half" idea computes exactly (§2.2). Contracting with Q on random sites is a thinning; adding Φ-weight
     (forget contractions) turns cut pairs into singles. In neither case can a pair inside the kept set be removed, so
     the slice never drops.
2. **Q2 (M → M+1).** Two no-go theorems hold [proved].
   - (a) *Non-adaptive certificates*, from any block statements on ≤ m sites (SC, BC_{M'}, EP_m) tensored with
     separable operators, cannot certify BC_{M+1}(s) for n > max(m, M)/(2σ). The LP thresholds match:
     ⌊m/(2σ)⌋ exactly for targets BC_1 and BC_2.
   - (b) *Adaptive click-diagonal* methods (hypergraph removal, vertex covers, random halves) reduce to (a) on every C
     whose (M+1)-hypergraph is complete. Such C exist for all n, even of rank one (§3.2).
   - Explicit formal laws pass every such constraint yet have r_{2/5} < 0:
     - (1/15, 3/5, 1/3), with r = −0.04;
     - (0.05, 0.40, 0.55), with r = −0.008; this one passes even FO1 on all residuals.
   - The only door left is **operator-level, C-adapted contractions**, and generically it is shut. At n = 4 no
     single-site product contraction of a generic V_2 point lands on V_1 (min defect 0.04–0.09) [numerical]. In general
     a dimension count limits V_1-landing active sets to ~log₉ n sites [heuristic].
   - What is genuinely needed: a no-click floor on V_2 (P₀ ≥ 1/6), or a *robust* (off-slice) statement, or a crossed
     two-replica input (§3.4).
3. **Q3 (payoff).** Exact slice statements give **no** bound on ℓ at all at the law level (§4.1). The payoff lives
   entirely in *robust* versions.
   - TB_M ⇒ ℓ_{2/5} ≥ −σ^{M+1}, directly, with no (BD) needed.
   - (BD) never improves these bounds. It only helps when δ > 1/(6(M+1)).
   - The DDE/CT figures (TB_2 ⇒ −0.028, TB_4 ⇒ −0.0033, "SC + BD ⇒ −0.059") are weaker than the direct bounds
     −0.008, −3.2·10⁻⁴ and −0.04. The −0.059 also needs TBC_1, not SC.
   - Via random residuals:
     - TBC_1(1) ⇒ −0.0275;
     - FO1 ⇒ −0.0481 [proved, given those inputs].
   - All these bounds are law-level sharp: TB_{≤M₀} cannot beat −σ^{M₀+1}.
   - **ℓ ≥ −10⁻⁶ needs TB_8** (σ⁹ = 5.1·10⁻⁷); the (BD) route would need M ≈ 22.
   - So finitely many slices give a tiny but nonzero bound; ℓ = 0 needs an all-M argument.

## 1. Inputs used

- DDE (1.1)–(1.6): slices, closure, the M = 2 form.
- CT §2.2: the no-click residual identity.
- TB Prop 3.1 (its argument is reused).
- User notes: (BD); the hypergraph removal mechanism; EP_2 (literature) and EP_3 (Tomar).
- FO1 (P₁ ≤ 2/3 for every rank-2 C, four-replica-notes) is a **conjecture**. It is only used in conditional
  statements, labelled as such.

**Residual identity (R) [proved; CT 2.2, TB 1.2].** Fix a site partition A (kept), B (contracted with Q + bΦ,
0 ≤ b ≤ 4, separable), R (contracted with Q). Then the residuals C_ν on A are rank ≤ 2, and for every click function f
on A:

    ∫ w_ν‖C_ν‖² E_{C_ν}[f] = ‖C‖² Σ_X P(T = X) · b^{|X∩B|} · 1[X∩R = ∅] · f(X∩A).

For a random partition with independent site labels (prob. α, β, 1−α−β), the expected weight of a k-click pattern
splitting as j in A and k−j in B is C(k,j)α^j(βb)^{k−j}. This holds **for every law and every n**, not only diffuse
ones.

## 2. Q1: the two-click slice

### 2.1 Exact forms [proved]

- On V_2: r_s = σ² + (1−σ²)P₀ − σ(1+σ)P₁ (substitute P₂ = 1 − P₀ − P₁ in DDE 1.4).
- At s = 2/5: **BC_2 ⟺ P₁ ≤ 1/6 + 4P₀**. The pair mass is harmless at s = 2/5.
- For *every* rank-2 C (no slice), since (−σ)^k ≥ −σ for k ≥ 1: r_s ≥ (1+σ)P₀ − σ.
  - Hence **P₀ ≥ σ/(1+σ) (= 1/6) ⇒ r ≥ 0**, and a negative witness at s = 2/5 has P₀ < 1/6.
  - On V_2 this means BC_2(2/5) ⟸ "P₀ ≥ 1/6 on V_2". This is weaker than NC_2 (P₀ ≥ 2/9, DDE [conjecture,
    numerical n ≤ 6]).
  - The floor route stops at M = 2: NC_3 = 4/27 < 1/6.

### 2.2 The random-half idea, computed [proved]

By (R), the residual pattern of a k-click configuration is its intersection with A. Pairs inside A survive (with
probability α² per pair, or weight 1 for a fixed A).

- With b = 0 the residual law is the tilt P_k α^k. This is thinning σ → ασ (CT 2.2): BC_2(s) ⇒ BC_2(s') for s' < s.
  It is never a slice reduction.
- With b > 0 a pair {i,k}, i ∈ A, k ∈ B becomes a *single* at i with weight b ≤ 4. "One click removed" therefore
  *adds* single-click mass, with a separability-capped weight. It does not delete the pairs inside A.
- A residual lies on V_1 iff P(|T∩A| = 2, T ⊆ A∪B) = 0. When b > 0 this is equivalent to the absence of pairs: for a
  fixed A it requires A to be independent in G(C); a random half works only if G(C) is empty.

### 2.3 Independent-set reduction (uses SC) [proved]

**Theorem 1.** Let C ∈ V_2 be rank ≤ 2, and let A be independent in G(C).
- Then Σ_{i∈A} P(T = {i}) ≤ 2P₀ **(uses SC)**.
- Hence P₁ ≤ 2χ_f(G)P₀ and

      r_s ≥ σ²                         if χ_f ≤ (1−σ)/(2σ)   (= 2 at s = 2/5),
      r_s ≥ (1 − 2χ_fσ)/(1 + 2χ_f)     otherwise.

- So BC_2(s) holds when χ_f(G) ≤ 1/(2σ): bipartite graphs, C₅, every graph with χ_f ≤ 5/2 at s = 2/5.
- At s = ½ it gives nothing beyond SC: it needs G = ∅.

*Proof.* Contract A^c with Q. By (R), ∫‖Tr_J C_ν‖² ∝ P(J ⊆ T ⊆ A). For a pair J ⊆ A this equals P(T = J) ≤ t_J/9 = 0.
So every residual lies on V_1 ∩ R_2, and SC gives P₁(C_ν) ≤ 2P₀(C_ν). Aggregating with (R) gives
2P(T = ∅) ≥ P(T = {i}, i ∈ A). For the fractional cover, sum with weights λ_A (Σ_{A∋i}λ_A ≥ 1, Σλ_A = χ_f). For r,
insert P₁ ≤ min(2χ_fP₀, 1 − P₀) into §2.1; the minimum over P₀ is at P₀ = 0 or at P₀ = 1/(2χ_f+1). ∎

**Variant (vertex covers) [proved, uses SC].** Let U be a vertex cover of G[A]. Contract U with Q + b_uΦ
(b ∈ [0,4]^U) and A^c with Q. Then:

    2 Σ_{X⊆U} b^X P(T = X)  ≥  Σ_{j∈A∖U} Σ_{X⊆U} b^X P(T = X∪{j}).

This is the click-law form of the user's zero-trace vertex-cover theorem. For b = 0 it reduces to Theorem 1.

**Numerics** (`indep_test.py`, n = 4, pair graph forced into the 4-cycle 02,03,12,13, A = {0,1}; penalty continuation
to slice residual 1e−20). The minimum of 2P₀ − P(T={0}) − P(T={1}) is **0.000000** (3 starts): Theorem 1 is tight. The
minimum of r_{2/5} is 0.1200, the DDE product value, above the bound σ² = 0.04.

### 2.4 Why this is where the separable calculus stops: see §3 (Theorems 2, 3).

## 3. Q2: induction M → M+1

### 3.1 The general reduction [proved, uses BC_M]

Let C ∈ V_{M+1}, and let A contain no hyperedge of H(C). Then the Q-residuals on A lie on V_M (same proof as
Theorem 1, since |T| ≤ M+1 forces T = J). So BC_M gives Σ_{X⊆A} (−σ)^{|X|} P(T = X) ≥ 0. This is useful only for
sparse H(C).

### 3.2 No-go theorems

**Lemma (test operator) [proved].** Let h be any block functional on a block B that is ≥ 0 on V_1(B) ∩ R_2. This
covers blocks justified by SC, by BC_{M'}, or by EP_m. Then h(∅) + 2h({i}) ≥ 0.

*Proof.* Test on diag(1,1,0)_i ⊗ |0⟩⟨1|^{⊗B∖i}. Its law is (1/3, 2/3 at {i}).

**Theorem 2 (non-adaptive certificates) [proved].**
- Let 𝒦_m be the cone generated by (block functional as in the Lemma, |B| ≤ m) ⊗ (separable on B^c), together with
  operators PSD on V_{M+1}.
- If the Werner form restricted to V_{M+1} lies in 𝒦_m, then **n ≤ m/(2σ)**.
- A block justified by BC_{M'} (M' ≤ M) can be used non-adaptively on V_{M+1} only if |B| ≤ M'. For any product
  contraction of B^c there is a rank-one product C ∈ V_{M+1} whose residual leaves V_{M'}(B): put Tr ≠ 0 on an
  (M'+1)-subset of B, and use traceless factors with ⟨a_i|c_i|b_i⟩ ≠ 0 elsewhere.
- So, with EP_m and BC_{≤M} as inputs, non-adaptive certificates for BC_{M+1}(s) fail for **n > max(m, M)/(2σ)**.

*Proof.*
- Twirl (local U ⊗ Ū preserves rank, slices, separability and the block classes). Every generator becomes
  click-diagonal.
- Separable click functions are ≥ 0. With the Lemma, every f ∈ 𝒦_m has Σ_i f({i}) ≥ −(m/2) f(∅) (TB Prop 3.1).
- The target has f(∅) = 1 and f({i}) = −σ. Both patterns lie in V_1 ⊆ V_{M+1}. ∎

LP check (`lp_cert.py`, symmetrised W-product generators, patterns ≤ M+1) [numerical]. Largest n with a certificate:

| target | blocks ≤ 1 | ≤ 2 | ≤ 3 | ≤ 4 | m/(2σ), s = 2/5 |
|---|---|---|---|---|---|
| BC_1, s = 2/5 | 2 | 5 | 7 | 10 | 2.5, 5, 7.5, 10 |
| BC_2, s = 2/5 | 2 | 5 | 7 | 10 | same |
| BC_3, s = 2/5 | 2 | 4 | 7 | 9 | same |
| BC_1..3, s = ½ | 1 | 2 | 3 | 4 | 1, 2, 3, 4 |

**Theorem 3 (adaptive click-diagonal methods) [proved].**
- Suppose H(C) is complete for C ∈ V_{M+1}. Then a click-diagonal separable contraction (any choice of A, B, b,
  adapted to C) yields a residual on V_{M'}, M' ≤ M, only if |A| ≤ M. Indeed P(T = J) = P(J ⊆ T) > 0 for every
  (M+1)-set J, so any |A| ≥ M+1 keeps an (M+1)-pattern.
- So every adaptive certificate for such C is a Theorem-2 certificate with blocks ≤ max(m, M), and none exists for
  n > max(m, M)/(2σ).
- Complete H(C) occurs on V_{M+1} for every n, even at rank one: C = |0^n⟩⟨y|, where y = Σ_{|Z|=M+1} c_Z|w_Z⟩ and w_Z
  has zeros exactly on Z, ones elsewhere. Then Tr_J C = 0 for |J| ≥ M+2, and ‖Tr_J C‖² = |c_J|² for |J| = M+1.

**Formal laws passing the whole calculus** (`law_check.py`, `fo1_limit_lp.py`) [proved by exact evaluation /
numerical LP]. These are diffuse laws on V_2 with complete pair graph.

| law (P₀,P₁,P₂) | r_{2/5} | passes EP_2/EP_3/EP_7 blocks from n = | FO1 on all residuals |
|---|---|---|---|
| (1/15, 3/5, 1/3) (user's) | −0.040 | 12 / 20 / 40 | **fails**, barely (min −0.0009 at n = 160; limit ≈ −0.0005) |
| (0.05, 0.40, 0.55) | −0.008 | 8 / 12 / 40 | **passes** |
| (0.0366, 0.5132, 0.4502) | −0.0481 | diffuse limit | passes (LP optimum) |

- Inside this calculus, SC is applicable only to one-site residuals, i.e. it is vacuous.
- So BC_2 needs either an operator-level input or a *law-level* statement beyond FO1. The no-click floor P₀ ≥ 1/6 on
  V_2 suffices (§2.1); all three laws violate it.

### 3.3 Operator-level adaptivity: the remaining door [numerical + heuristic]

- **Numerics** (`adapt1.py`, n = 4). For a C ∈ V_2 ∩ R_2 and a site k, consider the contraction ⟨a|C|b⟩_k. The
  quantity min_{a,b} R_k = Σ_{pairs J∌k}‖⟨a|Tr_JC|b⟩_k‖² / ‖⟨a|C|b⟩_k‖² measures how far the best such contraction
  stays from V_1.
  - Three random V_2 points (slice residual ≤ 2e−17; complete pair graph, t_J ∈ [0.07, 0.11]): min R_k = 0.044–0.089 at
    every site. **No single-site product contraction lands on V_1.**
  - The word example of §3.2 gives R_k = 0: the contraction ⟨0|·|0⟩_k lands on V_1. Adaptivity works only for special
    C.
  - The random V_2 points all have law ≈ (0.63, 0.31, 0.06).
- **Dimension count [heuristic].**
  - Landing a product contraction of n − a sites on V_1 with a active sites requires C(a,2)·9^{a−2} complex equations.
  - Only ≈ 4(n − a) parameters are available.
  - So generically a ≲ log₉ n + O(1), and one still needs a whole *separable family* of such contractions with
    substantial weight.
  - This is the click-level truncation that CT §3.3 shows is not Frobenius-close (pair example).

### 3.4 What is genuinely needed

The following inputs would each suffice for M = 2. Each lies outside "SC + separable rank-preserving contractions".
1. **No-click floor NC_2′**: P₀ ≥ 1/6 on V_2 ⇒ BC_2(2/5) [proved implication]. This is s-free, the σ = 0 endpoint.
   The DDE numerics give 2/9.
2. **A crossed (two-replica) coupling** of the click branch Tr_jC (rank ≤ 6) to the no-click residuals:
   Σ_y w_y r(C_y) ≥ σp_j r(T_j) for some j (TB §4.1, DDE §4). On V_2 this is equivalent to BC_2 itself, so it must
   come from structure, not from scalars.
3. For the *payoff* (as opposed to exact BC_M), **robust** statements are needed (§4).
   - Exact slice statements are invisible to any off-slice witness: an ε of three-click mass makes them inapplicable.

For all M an induction TB_M ⇒ TB_{M+2} would be needed. TB §4.1 shows that its click branch enters with the wrong
sign for every separable splitting.

## 4. Q3: payoff at s = 2/5

### 4.1 Exact slices give nothing [proved, law level]

Take the diffuse law P₀ = a, P₁ = 1 − a − e, P_{M₀+1} = e, with complete (M₀+1)-hypergraph.
- BC_{M'} for M' ≤ M₀ (including SC) applies only to residuals on ≤ M₀ sites (Theorem 3). There, and for EP_m blocks,
  the value is ≥ a − O(m/n) ≥ 0 for n ≳ m/a (`law_check.py`, row L2: EP_2/EP_3 pass from n = 80 at a = e = 0.02).
- (BD) holds if a ≥ M₀e/6. Indeed E K = 1 − a + M₀e ≤ (1+δ)/(6δ) ≈ 1 + 5a + 0.83e.
- r_{2/5} = −σ + O(a + e) → **−1/5, the trivial bound**.

So SC + BC_2 + … + BC_{M₀} + EP_m + (BD), used through any click-diagonal separable contraction (adaptive or not),
cannot certify any ℓ_{2/5} > −σ. The user's earlier §5 laws are special cases. In particular
**"SC + BD + 2-slice" gives no bound** by any known mechanism. (FO1 excludes this family, P₁ ≈ 1; see §4.3.)

### 4.2 Robust statements: direct bounds; (BD) is useless [proved]

- TB_M (M even, all rank-2 C) gives r = TB_M + Σ_{k>M}(−σ)^kP_k ≥ −σ^{M+1}P(K>M) ≥ −σ^{M+1}.
- (BD) enters only through Markov, P(K>M) ≤ (1+δ)/(6δ(M+1)). That is < 1 only if δ ≳ 1/(6(M+1)), whereas
  δ ≤ σ^{M+1} ≪ 1/(6(M+1)) for M ≥ 1.
- So the DDE 6.2 / CT 1.4 route via 6δ²(M+1) ≤ σ^{M+1}(1+δ) is always weaker:

| M | direct −σ^{M+1} | (BD) route (DDE 6.2 formula) |
|---|---|---|
| 1 (TBC_1(1)) | −0.04 | −0.0594 (CT's "0.059"; needs TBC_1, not just SC) |
| 2 | **−8.0e−3** | −2.1e−2 (DDE prints −0.028) |
| 4 | **−3.2e−4** | −3.3e−3 |
| 6 | **−1.28e−5** | −5.5e−4 |
| 8 | **−5.1e−7** | −9.7e−5 |
| 10 | −2.0e−8 | −1.8e−5 |

### 4.3 Using robust inputs on random residuals [proved, given the named input; certificates by LP]

Let h be a click function with E[h(K)] ≥ 0 for all rank-2 C. By (R) with random A (prob. α) and Q elsewhere,
E[α^K h(K)] ≥ 0 for every C and n. Then maximise μ with (−σ)^k − μ − Σ_α λ_α α^k h(k) ≥ 0 for all k
(`robust_cert.py`, `fo1_cert.py`, `tbc1_cert.py`; checked to k = 400).

| input (conjectural) | bound on ℓ_{2/5} | certificate |
|---|---|---|
| FO1 (P₁ ≤ 2/3, any rank 2) | **−0.0481** | α = 0.29, λ = 0.524: g = (2, −α, 2α², 2α³, …) |
| TBC_1(1): r ≥ −σ²P(K≥2) | **−0.0275** | α ≈ 0.84, λ ≈ 1.03 (tight at k = 0, 1, 3) |
| TBC_1(1) + FO1 | −0.0275 | |
| TB_M (M = 2, 4, 6, 8) | −σ^{M+1} exactly | random residuals do not help (they only thin) |
| exact BC_{≤M₀}, SC, EP_m, (BD) | −σ (trivial) | §4.1 |

- **Sharpness** [proved by LP duality in the diffuse model, plus explicit law].
  - The FO1 value is attained by the diffuse law (0.0366, 0.513, 0.450).
  - TB_{≤M} cannot beat −σ^{M+1}: the "spike" law P₀ = a, P_{M+1} = 1 − a, diffuse, passes TB_2 (both s), FO1 and
    EP_{2,3,7} blocks from n = 80 at a = 0.004, with r = −0.00397 (`law_check.py`, L4). As a → 0, r → −σ³.
- **M₀ for ℓ ≥ −10⁻⁶: TB_8** (σ⁹ = 5.12·10⁻⁷). TB_6 gives only −1.3·10⁻⁵.
- So finitely many robust slice statements give a tiny but nonzero bound, and this is sharp at the law level. ℓ = 0
  requires TB_M for all even M, i.e. an induction or an all-M argument.
- Small-n numerics cannot test the robust statements: at n ≤ 4, r ≥ 0.043 > 0 (`tbc1.py`, min r = 0.072 at n = 3 and
  0.0432 at n = 4, both product laws).

## 5. Files

- `lp_cert.py` → `lp_cert_s04.log`, `lp_cert_s05.log`: Theorem 2 thresholds.
- `law_check.py` → `law_check.log`: formal laws versus the EP/FO1/TB blocks.
- `fo1_limit_lp.py`, `fo1_limit_lp2.py`, `fo1_dual.py`, `fo1_cert.py`, `robust_cert.py`, `tbc1_cert.py`, with `.log`
  files: §4.3.
  - In `fo1_dual.py` the "reduced cost" line uses a wrong sign convention. Use `fo1_cert.py` instead, which checks the
    certificate directly.
- `indep_test.py` → `indep_test.log`: Theorem 1 tightness.
- `adapt1.py` → `adapt1.log`: §3.3.
- `tbc1.py` → `tbc1.log`.
- `ddelib.py`: an unmodified copy of agentDDE's library.
