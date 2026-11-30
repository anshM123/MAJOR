# agentSTRAT: map of the no-gos, the feature they all miss, and what is left

Labels: **[proved]** (argument here or in the cited file, cited inputs taken as true), **[numerical]**
(floating-point SDP or optimisation; solver status reported), **[conjecture]**.
Only `lemma/agentSTRAT/` was written. Nothing was committed. No jobs are left running.

Notation: s = 2/5, σ = 3s − 1 = 1/5, r = q/‖C‖² = E[(−σ)^K]. C = XY† with X, Y : ℂ² → (ℂ³)^{⊗n} isometries (any
rank-2 C with equal singular values; the user's MATCHING filter reduces to this). **Doubled logical state:**
Ψ = Σ_a |a⟩_L ⊗ x_a, Φ̄ = Σ_b |b⟩_{L'} ⊗ ȳ_b, ω = ΨΨ† ⊗ Φ̄Φ̄† on (L A^n) ⊗ (L' B^n). Twirling by local U ⊗ Ū (sites) and
by logical U ⊗ Ū gives ω_tw = Σ_T N_T ⊗ Π_T ⊗ (Q/8)_{T^c}, with N_T = a_T P + b_T Q (P = projector onto φ on L L'). This is
exactly the "logical sector Gram" data M_T of MATCHING/PF/TFP. Write A_k = Σ_{|T|=k} a_T (the click law of C) and
Cq_k = Σ_{|T|=k} Tr(N_T Q).

---

## 0. Verdict

1. **Every known witness is "two-replica consistent".** It satisfies all constraints that are convex in ω (or in the
   click law) and that involve a bounded number of sites or of replicas. The sorting is in §2.
2. **The decisive missing feature at small n is the partial transpose of a *third* replica.** Take the Bose-symmetric
   2-extension of ω on the L'B side, Ξ on L A ⊗ L'B ⊗ L''B', and require PPT of Ξ (relaxation **DPS2+PPT**, §3).
   - It is exact at n = 2 [numerical].
   - It excludes MATCHING's 20/27 object (n = 2) and TFP's block-Gram object (n = 3) [numerical].
   - Symmetric extendibility alone, without PPT of the extension, adds nothing over level 1 on every quantity
     tested [numerical].
   - So the feature is not "extendibility" and not "one site ⊗ logical". It is crossed positivity of x, ȳ, ȳ as
     vectors (a three-replica statement).
3. **No convex hierarchy of this kind can be the all-n mechanism** (§4).
   - [proved] Relaxation values are monotone under |0⟩⟨1| padding.
   - [numerical] DPS2+PPT already fails at s = ½ for n = 3 (min r = −0.070), hence for all n ≥ 3.
   - [numerical] At s = 2/5 it is positive for n ≤ 4, but already inexact at n = 4: 0.063 against 0.12 on the
     2-slice.
   - [proved for click-diagonal blocks, from MC's Lemma] Diffuse pseudomoments survive every certificate built from
     blocks of ≤ m sites with m ≤ 2na/(1−a). For the 21-site object this means m ≤ 6, so it was not testable here.
   - [proved] Hereditary ("minimal-counterexample") constraints add nothing to a relaxation that is closed under
     contraction.
   - With the repo's Remark 7.15′ (every fixed DPS level fails via flag amplification), any convex route needs block
     size Θ(n) **and** a growing level. That is not tensor-stable and not an induction.
4. **Best candidate mechanism: C-adapted, tensor-stable Schur certificates ("universal anchors") at s < ½** (§5).
   - The certificate is W^{⊗n} = M_v + L_v, with M_v ⪰ 0 built from one vector v ∈ ran C, L_v PPT and L_v(v ⊗ ·) = 0.
   - It is not a relaxation: pseudomoments are invisible to it by construction. It evades every no-go in the table.
     The two-sided version tensorises over block products (repo Prop. 10).
   - The repo killed it at s = ½: the W-plane is anchor-free for every n ≥ 3. **At s = 2/5 that obstruction
     disappears** [numerical]. Every vector tested is an anchor, with λ_max(T_v) = 1.000000 exactly and λ_min ≥ −0.63:
     - b = 2: BFGS over all of ℂ⁹;
     - b = 3: W, GHZ, random, and adversarial hill-climbs;
     - b = 4: W₄, Dicke(4,2), random (§5.2).
   - What it needs: the universal-anchor conjecture UA_{2/5}, whose two-sided form tensorises (§5.3), plus a reduction
     for vectors whose lower spectrum leaves [−1, 1].

---

## 1. The no-go table

"Witness" = the object that passes every constraint of the killed class while violating the target.

| # | no-go (source) | class of methods killed | mechanism of failure | witness |
|---|---|---|---|---|
| 1 | Fixed-block certificates (MC Thm 2; TB §3; OBSTR "coarse-graining") | (block functional on ≤ m sites: SC, BC_M′, EP_m, TB) ⊗ separable + PSD-on-slice | **fixed block size**: after twirling, every block gives only h(∅) + 2h(i) ≥ 0; fails for n > m/(2σ) | diffuse single-click law; rank-1 test operator diag(1,1,0) ⊗ \|0⟩⟨1\| |
| 2 | Adaptive click-diagonal methods (MC Thm 3) | hypergraph removal, vertex covers, random halves, independent sets | **complete (M+1)-hypergraph** reduces them to #1 | C = \|0ⁿ⟩⟨y\|, word vectors; formal laws (1/15, 3/5, 1/3), (0.05, 0.40, 0.55) |
| 3 | Separable rank-preserving contractions (MC §2.2, CT §2, MC §3.3) | no-click / forget / Q + bΦ contractions, random halves, product filters | **only thinning** σ → ασ: pairs inside the kept set survive; landing on a slice needs ≈ log₉ n active sites | any C with a complete pair graph |
| 4 | Exact slice statements (MC §4.1) | SC + BC_2 + … + BC_{M₀} + EP_m + (BD), used through any separable contraction | **law-level**: invisible to an ε of off-slice mass | P₀ = a, P₁ = 1 − a − e, P_{M₀+1} = e diffuse; r → −σ |
| 5 | Robust TB_M at finite M (MC §4.2–4.3; DDE §6) | finitely many robust slice bounds, FO1, TBC_1 | **sharp at law level**: −σ^{M+1} | spike law P₀ = a, P_{M+1} = 1 − a |
| 6 | Induction M → M+1 / one-site peeling (TB §4, DDE §4, OBSTR #5) | click-branch recursions with scalar constants | **wrong sign**: the click branch Tr_jC has rank ≤ 6 and enters negatively, so an *upper* bound would be needed | I₃ (c_r = σ attained) |
| 7 | Scalar descent / localisation (NOCLICK §5, TNT §1, §6, WL §5, CAT_PADDING) | Σp_i budgets, no-click stripping, weighted localisation | **law-level data plus spectators**: GHZ/cat padding is thick but clickless | cat padding; diffuse laws (1/15, 3/5, 1/3), (1/10, 3/5, 1/5, 1/10) |
| 8 | Gram / PPT relaxation (TFP §3; PF §3; Addendum 19; MATCHING §4) | sector Gram ⪰ 0, slice, swap-sign (= PPT of ω_tw), rank-one positivity, descent from EP₂, EP₃ | **only Gram data of the four singular dyads** (twirled two-replica state) | TFP n = 3 (P₁ = 6/7); MATCHING n = 2 (20/27); **21-site** (P₁ = 13/15, r = −1/25) |
| 9 | Linear Rains / ancilla LP (SF §2) | shadow inequalities with an ancilla, spin-flip identity | **linear in the law, no rank information**: S₁ ≤ 3S only | f(0,0) = 3.5, f(0,1) = 1, f(1,1) = 3/n |
| 10 | Stronger single-click conjectures (CP, AB §1, TK, TF-budget) | corner PSD (Ω PPT), 2t ≤ S_B, thick charge, support compensation | **false strengthening**; support compensation loses first order near the equality manifold | CP n = 3 rational C_τ; ABS §1 n = 4; TFP §4 |
| 11 | Perturbative / second-order arguments (LOC §0.2; OBSTR #9; CT §3.3) | f ≥ c·dist², finite-order leakage control | **degenerate (quartic) junction** at product-vector points; a witness may sit 2^{−N/2}-close to a qubit product | P₂ ⊗ \|0…⟩⟨1…\|; near-qubit witnesses |
| 12 | Affine transfer / balancing maps (BAL NG1–NG3; TWO_THIRDS) | dilations, realification, twirls, padding, block encodings | **affine transfer**: retention ρ ≤ 2/3; "beating 2/3" ⟺ ℓ = 0 | GHZ padding (law ⇒ (2/3)δ₀ + (1/3)δ_{1/3}) |
| 13 | Flag/hybrid inverse lemmas (COLLAPSE §1–2; FLAG §1–2; EXTRACTION §5) | "pair correlations ⇒ flags", orthogonal-support collapse, fraction-of-sites removal | **support ranks jump / corner ratio → 1**; distributed defects | V_cat + V_rand; x = \|0^N⟩, y = W-like; compressed kernel det < 0 |
| 14 | Fixed-level convex hierarchies (OBSTR "three barriers"; Remark 7.15′; Müller-Hermes) | decomposable certificates, Schmidt-number cones, every fixed DPS level, sublinear levels, two-replica degree-4 SOS, enumerator LPs | **fixed level + tensor closure**: a negative PPT seed is amplified by flags; ρ^{⊗n} has Schmidt number > 2 from n = 6 | PPT state of Remark 7.15 (−3/832) + 14 flags; two-replica −0.08 at n = 3; fake N = 9 enumerator point |
| 15 | Non-Werner-specific bounds (OBSTR barrier 2; TWO_THIRDS §3) | submultiplicative / cb-norm arguments, residual-form (FC) arguments | **ignores Werner coefficients**: ‖Δ‖_cb = 17/15 > 1 | L = (101/100)I − ½Ω₂ + ¼Ω₃ (positive, PPT, O − D/6 = −1/15) |
| 16 | Universal anchors at s = ½ (support-and-projector §5, Props 7, 8, 11, Thm 14) | single-vector Schur certificates | **anchor-free open sets** (W-plane, every n ≥ 3) | W-plane; b ⊗ b |

Not listed separately: the user's own partial results (2/3 theorem, extraction/descent, Helstrom extraction, BD, M₀
rigidity). They are *tools*, not no-gos; each stops at an item above (#7, #12, #13).

---

## 2. What the witnesses have in common

### 2.1 Data levels [proved, by inspection of each construction]
Every witness is specified at one of these levels of the doubled logical state. Each level is a convex
coarse-graining of the next one.

| level | data | witnesses living there | killed methods |
|---|---|---|---|
| D0 | click law P_k (+ site-uniform pattern law) | MC laws, spike law, NOCLICK/TNT/WL laws | #1–#7, #9, #12 |
| D1 | twirled ω_tw, i.e. M_T = a_TP + b_TQ (two replicas, logical register kept) | 21-site, TFP n = 3, MATCHING 20/27, PF extremals | #8, #10 (as relaxations) |
| D2 | untwirled two-replica / degree-4 data with the crossing relation | OBSTR two-replica relaxation (−0.08 at n = 3) | #14 (degree 4) |
| D3 | fixed-level DPS on the map side | Remark 7.15 PPT seed + flags | #14 |

What separates level D1 from the truth is **not** the logical register, nor "the same two singular vectors in all
sectors": D1 already keeps the shared 2-dimensional register (that is the 4×4 structure of M_T). What the
witnesses violate is that M_T must come from **one product ω = ΨΨ† ⊗ Φ̄Φ̄†**. In replica language, ω must have
three-replica extensions that remain positive after conjugating any replica.

### 2.2 Which candidate feature is decisive (numerical answer at n ≤ 4, §3)
- *Symmetric extendibility (DPS, no PPT of the extension):* **adds nothing** to level 1 on every quantity tested.
  - n = 2: max P₁ on V₁ is 0.7407 = 20/27 in both; min r_{1/2} is −0.4135 vs −0.4167.
  - n = 3: max P₁ is 0.857 in both.
  - It also accepts TFP and MATCHING.
- *PPT of the extension on L''B'* (crossed replica Ψ ⊗ Φ̄ ⊗ Φ) and *on LA* (Ψ̄ ⊗ Φ̄ ⊗ Φ̄): **each alone already
  excludes MATCHING**. Distances 0.153 and 0.051; together 0.222.
- *One site ⊗ logical (LOC):* at the level of single-site marginals the doubled state is ρ_{LA_i} ⊗ σ_{L'B_i}, and the
  twirled single-site data are just two numbers (a_i, b_i), which are always realisable. So this level cannot
  exclude anything by itself.
  - DPS2+PPT couples all sites. It is exact at n = 2 (two sites ⊗ logical) and inexact at n = 3.
  - So for *convex* relaxations the controlling level is ≥ 3 sites jointly, not one.
  - LOC's statement is about the Hessian at the equality set, which is a different (local) question.
- *Schmidt / tensor-rank relations, purity:* these are non-convex. They are not testable on pseudomoments
  directly. They are what the C-adapted mechanism of §5 uses.

---

## 3. The relaxation DPS2+PPT and its small-n tests

**Definition.** Variables: Ξ ⪰ 0 on L A ⊗ L'B ⊗ L''B', invariant under (L'B) ↔ (L''B') and supported on its +1
eigenspace (Bose), with Tr_{L''B'}Ξ = ω_tw. Options: Ξ^{Γ_{L''B'}} ⪰ 0 (pptB) and Ξ^{Γ_{LA}} ⪰ 0 (pptA). Always added:
level 1 = PPT of ω_tw = the swap-sign vertex tests, which give a + b ≥ 0 and 3b ≥ a for Σ_T w^T M_T with
w ∈ {4, −2}ⁿ.

**Reduction [proved].**
- The problem is invariant under local U ⊗ Ū ⊗ Ū (sites), logical U ⊗ Ū ⊗ Ū and S_n. So Ξ can be taken in
  𝒜_L ⊗ 𝒜^{⊗n}, where 𝒜 is the 6-dimensional commutant of U ⊗ Ū ⊗ Ū on (ℂ³)^{⊗3}.
  - 𝒜 ≅ M₂ ⊕ ℂ ⊕ ℂ, with multiplicities 3, 15, 6. The click projector Π vanishes on both 1-dimensional irreps
    (`alg.py`, checked to 1e−16).
  - 𝒜_L ≅ M₂ ⊕ ℂ.
- PT images are again algebras with the same block sizes.
- The SDP is solved over irrep blocks (`brute2.py`, `symdps.py`). Its validity was checked on random physical C at
  n = 1, 2, 3: the l¹ distance of their exact data to the relaxation is ≤ 4e−9.

**Results [numerical]** (Clarabel, status optimal unless marked *; "phys" = true value from the literature cited):

| n | quantity | phys | level 1 | ext. no PPT | **DPS2+PPT** |
|---|---|---|---|---|---|
| 2 | max P₁ on V₁ | 2/3 | 0.7407 | 0.7407 | **0.6667** |
| 2 | min r_{1/2} | 0 | −0.4167 | −0.4135 | **0.0000** |
| 2 | min r_{2/5} on V₂ | 0.12 | −0.1733 | −0.1722 | **0.1200** |
| 3 | max P₁ on V₁ | 2/3 | 0.8571 | 0.8571 | 0.6775 |
| 3 | min r_{1/2} | 0 (EP₃) | −0.4250 | −0.4248 | **−0.0700** |
| 3 | min r_{2/5} on V₂ | 0.12 | −0.1733 | −0.1724 | 0.0893 |
| 3 | min r_{2/5}, all | 0.072 | −0.1744 | — | 0.0718 |
| 4 | max P₁ on V₁ | 2/3 | 0.8889 | — | 0.6836* |
| 4 | min r_{1/2} | 0 | −0.4344 | — | −0.0989 |
| 4 | min r_{2/5} on V₂ | 0.12 | −0.1733 | — | 0.0630* |
| 4 | min r_{2/5}, all | 0.0432 | −0.1755 | — | **0.0194** |

**Pseudomoments** (l¹ distance of the data (A_k, Cq_k/3) to the relaxation; 0 means it passes):

| object | n | level 1 | ext. no PPT | ext + pptA | ext + pptB | **DPS2+PPT** |
|---|---|---|---|---|---|---|
| MATCHING 20/27 | 2 | 0 | 0 | 0.051 | 0.153 | **0.222** |
| TFP block-Gram | 3 | 0 | 0 | 0.125 | 0.330 | **0.530** |
| law (1/15, 3/5, 1/3), lifted with free Cq | 3 / 4 | 0.0047 / 0 | 0.0047 / 0 | | | **0.271 / 0.196** |
| law (0.05, 0.40, 0.55) | 3 / 4 | 0.158 / 0.042 | | | | **0.433 / 0.351** |
| law (0.0366, 0.513, 0.450) (FO1-extremal) | 3 / 4 | 0.045 / 0.020 | | | | **0.347 / 0.270** |
| 21-site | 21 | 0 | not run | | | not computable here (§4.3) |

Caveats.
- The MC formal laws only become dangerous at n ≥ 12–40, where they pass EP₂/EP₃/EP₇ blocks. At n ≤ 4 they are
  excluded even by EP₂ blocks.
- DPS2+PPT at n ≥ 2 implies every EP₂-block constraint, because it is closed under contraction and exact at n = 2.
- So the law rows are consistency checks, **not** a separation at the dangerous sizes.
- The genuine separations are the MATCHING and TFP rows.
- Level 1 drifts to the trivial bound as n grows (`l1scan.log`). At n = 21 it gives max P₁ = 1 and min r_{2/5} = −σ.
  It accepts the 21-site family from n = 12 and the law (0.05, 0.40, 0.55) from n = 6.

---

## 4. Does any of this tensorise? (Task 3)

**4.1 Padding monotonicity [proved].**
- Let 𝓡_n be any relaxation that is closed under Ξ ↦ Ξ ⊗ τ, where τ is the twirled data of the spectator \|0⟩⟨1\|.
  DPS-k with any partial transposes is such a relaxation: τ is a product state, and it is Bose symmetric because
  B and B' both carry \|1⟩.
- Then μ_{n+1}(𝓡) ≤ μ_n(𝓡), since τ adds no clicks.
- Hence DPS2+PPT is negative at s = ½ for every n ≥ 3 [numerical seed −0.070].
- This is the general form of RIasy's warning.

**4.2 Hereditary constraints are free [proved].**
- Local separable contractions (the same Kraus operator on B and B′) map 𝓡_n into the cone of 𝓡_{n−1}.
- So if 𝓡_{n−1} is exact, every "minimal counterexample" inequality q_{n−1}(residual) ≥ 0 already holds on 𝓡_n.
- Consequence: the n = 3 failure of DPS2+PPT at s = ½ is intrinsically three-site. Adding EP₂ on all residuals
  changes nothing.

**4.3 Block size must grow linearly [proved, from MC's test-operator Lemma].**
- Let d be site-uniform single-click data with P₀ = a on n sites.
- Every certificate of the form Σ(valid functional on ≤ m sites) ⊗ (separable) evaluates on d to
  ≥ s(∅)h(∅)[a − (1−a)m/(2n)] ≥ 0.
- So d survives whenever m ≤ 2na/(1−a).
- For the 21-site object (a = 2/15): **m ≤ 6** for every *click-diagonal* block functional, however strong (exact
  rank-2 click-law dual cones included). Click-diagonal is no restriction for twirl-invariant certificates of
  *click-law* targets (MC's twirl argument).
- For functionals that also read the logical Q-part of M_T, the same conclusion needs the 21-site residual on ≤ 6
  sites to be a mixture of physical sector data. That is plausible but **not proved** here [conjecture].
- So, modulo that, no computation on ≤ 6-site blocks can exclude it. The first exclusion is SC-type knowledge on
  7-site residuals (13·7/315 > 2·2/15).
- At s = 2/5 the general threshold is MC's n ≤ m/(2σ), i.e. m ≥ 0.4n.

**4.4 Fixed level fails; level must grow [repo, proved; this work, numerical].**
- Remark 7.15′ (flag amplification of a PPT seed) kills every fixed DPS level, and every level growing sublinearly,
  on the map route.
- Here, level 2 + PPT is inexact at n = 3 (s = ½) and at n = 4 (s = 2/5): 0.063 vs 0.12 on V₂ and 0.019 vs 0.043
  overall.
- De Finetti gives convergence only at level ≳ dim(L'B^n) = 2·3ⁿ.
- **[conjecture]** DPS2+PPT turns negative at s = 2/5 for some finite n. The trend 0.120 → 0.072 → 0.019 for n = 2, 3, 4
  (against the physical 0.12, 0.072, 0.043) is consistent with this.

**Conclusion (no room for one type).** Consider a mechanism that is
- a convex relaxation of the rank-2 data (any level D0–D3),
- closed under product padding and local separable contraction,
- with joint block size o(n) or a fixed number of replicas.

It cannot prove q ≥ 0 for all n at s = 2/5 [proved for the block part by 4.3 with MC Thm 2; for the fixed-level part
by 4.1 + Remark 7.15′, the s = 2/5 seed being conjectural]. Making it work would need block size Θ(n) *and* a level
growing with n, i.e. an exponential-size, non-inductive certificate. A useful mechanism must therefore be
**non-convex in the data (C-adapted)**. It must also be either induction-free or an induction that is not a
fixed-cone closure (Remark 7.15: PSD + Γ_A(PSD) + Γ_B(PSD) is not closed under ⊗).

---

## 5. Best candidate: universal anchors at s < ½

### 5.1 Mechanism [proved, the Schur argument of SLICE_QUANTITATIVE §2 / support-and-projector §5]
For a unit v ∈ (ℂ³)^{⊗b} put:
- D_v = ⟨v|W^{⊗b}|v⟩, which is ≻ 0 by rank-one EP;
- M_v = W^{⊗b}(vv† ⊗ D_v^{−1})W^{⊗b} ⪰ 0;
- L_v = W^{⊗b} − M_v.

Then L_v(v ⊗ ·) = 0. If v ∈ ran C, write vec C = v ⊗ ȳ₁ + x₂ ⊗ ȳ₂. This gives

    q(C) = ‖D_v^{1/2}ȳ₁ + D_v^{−1/2}⟨v|W|x₂⟩ȳ₂‖² + ⟨x₂ȳ₂|L_v|x₂ȳ₂⟩.

So **q(C) ≥ 0 whenever L_v is PPT**, i.e. λ_max(T_v) ≤ 1 with T_v = R^{−1/2}M_v^ΓR^{−1/2}, where R = (W^Γ)^{⊗b}.
- **Tensorisation [proved, repo Prop. 10].** T_{v⊗v′} = T_v ⊗ T_{v′}. If every block has spectrum in [−1, 1], so does
  any product over blocks.
- **Why it evades the table.**
  - It is not a relaxation: pseudomoments (D0–D3) have no range vectors, and the certificate is not twirl-invariant.
    So #1–#2, #8, #14 and 4.1–4.3 do not apply.
  - It is not a transfer map (#12).
  - It uses the Werner coefficients: b = 1 holds iff s ≤ ½ (#15).
  - It is exact on the product-vector branch, where LOC's quartic degeneracy sits (#11).
  - It absorbs the crossed term by completing a square (#6, OBSTR #5).

### 5.2 Small-n test at s = 2/5 [numerical] (`dom*.py`, `sd2.py`–`sd4.py`)
Spectra of T_v (λ_min, λ_max):

| b | v | s = 2/5 | s = 0.45 | s = ½ |
|---|---|---|---|---|
| 1 | sup/inf over all v | [−0.190, 1] | | [−0.333, 1] |
| 2 | 12 BFGS starts, sup λ_max / inf λ_min | **[−0.599, 1.000000]** | | (repo: all anchors) |
| 2 | max-entangled / singlet | [−0.483, 1] / [−0.599, 1] | | |
| 3 | W = Σ_s \|0…1_s…0⟩ | **[−0.618, 1.0000]** (anchor) | [−0.913, 1] | **[−1.342, 1.118]**, not an anchor (= repo Prop 7) |
| 3 | GHZ / Haar random | [−0.398, 1] / [−0.507, 1] | [−0.558, 1] / [−0.669, 1] | [−0.771, 1] / [−0.983, 1] |
| 3 | hill-climb, 150 steps each: up on λ_max (4 starts incl. W) / down on λ_min (3 starts) | **λ_max = 1.000000** every start; **inf λ_min = −0.630** | | |
| 4 | W₄ / Dicke(4,2) / random | **[−0.625, 1] / [−0.611, 1] / [−0.401, 1]** | | |

So at s = 2/5 no vector tested at b ≤ 4 violates the upper bound. The lower spectrum stays near −0.6 and does not
drift towards −1 along W₂ (−0.599), W₃ (−0.618), W₄ (−0.625). The W-family thresholds (`sd6.log`) are:
- **upper bound** (one-sided anchor): W₃ holds up to s ∈ (0.48, 0.49); W₄ still holds at 0.48;
- **two-sided bound** (λ_min ≥ −1, needed for tensoring): W₃ fails from s ≈ 0.465 (−1.065 at 0.47); W₄ fails from
  s ≈ 0.455 (−1.036 at 0.46).

So the s = ½ obstruction comes in two stages: first W ⊗ W stops being an anchor, then W itself does. At s = 2/5 both
stages are far away. Increments along W_b at s = 2/5 are −0.019, −0.007.

Two negative results about cheaper versions [numerical, `dom.py`, `dom2.py`]:
- **Local rank-2 references.** M = W(P ⊗ D^{−1})W with P of rank 2 has λ = 8/3 at s = 2/5 (1.45 at s = 0.36).
- **Rank-1 references have zero slack.** λ = 1 exactly for every s, even after adding any PSD correction supported
  on P^⊥ ⊗ ℂ³ (SDP).
- So no "dimension budget" mixing rank-1 and rank-2 local references exists in this family. The FLAG §5 budget
  0.369 does not transfer. Slack must come from genuinely entangled block anchors (b ≥ 2), where λ_max is pinned
  at 1 but λ_min stays well inside (−1, 0).

### 5.3 What it needs
- **(UA_{2/5}) [conjecture]** For every b and every unit v ∈ (ℂ³)^{⊗b}: spec T_v ⊆ [−1, 1].
  - The upper half alone gives q_b ≥ 0 for every rank-2 C at s = 2/5: take any v ∈ ran C.
  - The two-sided form is closed under block tensor products, so it is the tensor-stable invariant OBSTRUCTIONS
    "What remains" asks for.
  - Evidence: b ≤ 2 searched over all v; b = 3 sampled and adversarial; b = 4 structured (table). The lower edge
    seems to saturate near −0.63, well inside −1.
  - The repo's s = ½ counterexamples (W-plane, single excitations on ≥ 3 copies, b ⊗ b) are anchors at s = 2/5 for
    b = 3. λ_min(W₃) = −0.618 has room before −1.
- **Falsification route.**
  - If λ_min(T_v) < −1 for some v, then v ⊗ v is not an anchor (Prop. 10).
  - So track λ_min along W_b and Dicke families as b grows. If it crosses −1 at b₀, UA_{2/5} fails at 2b₀ and the
    mechanism needs a supplement.
  - The supplement would be: the one-sided statement only, for vectors in ran C, chosen adaptively. The two-sided
    statement is needed only for tensor products.
- **Why it could close the problem without an induction.** It requires only that *one* vector of ran C be an
  anchor. At s = ½ this fails on an open set (repo Thm 14). Whether the s < ½ slack removes every anchor-free plane
  is the precise open question.
  - In the anchor language, the s = 2/5 target is: **every rank-2 plane contains an anchor**.
  - That is weaker than UA_{2/5} and is the actual sufficient statement.
- **Next computations.**
  - Lanczos for λ_max(T_v) at b = 5, 6 on W/Dicke/random/adversarial vectors (matrix-free, as in the repo's n = 5
    runs).
  - The plane version: min over planes of max over v ∈ plane of (1 − λ_max(T_v)).
  - For pseudomoments nothing is needed: the certificate never sees them.

---

## 6. Files (all in `lemma/agentSTRAT/`)
- `alg.py`: commutant algebras and irreps.
- `four.py`: S_n-symmetric Fourier form of the extension without PPT; level-1 vertex tests.
- `phys.py`: exact (A_k, Cq_k) of rank-2 C.
- `brute.py`, `brute2.py`, `symdps.py`: DPS2+PPT.
- `val.py`, `bt.py`, `bt2.py`, `sym3.py`, `sym4.py`, `l1scan.py`: drivers. Logs: `bt2_n3.log`, `sym4.log`,
  `l1scan.log`.
- `dom.py`, `dom2.py`: local Schur domination constants.
- `sd2.py`–`sd6.py`: anchor spectra. Logs: `sd4.log`, `sd5.log`, `sd6.log`.
- `bt4.py`, `pm.py`: superseded drivers (too slow without S_n reduction; killed, no results used).
