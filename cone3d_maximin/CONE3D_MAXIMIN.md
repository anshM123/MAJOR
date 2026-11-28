# CONE3D_MAXIMIN: maximin, contraction maps and nesting for the covariant cone in d ≥ 3

Working notes, 28 Nov 2026. Only files in `cone3d_maximin/` were created; nothing else was edited and nothing
was committed. Scripts run with `python3 -I` (logs next to them). Grades: **[proved]**, **[proved mod X]** (X is a
named hypothesis or a cited standard result), **[numerical]**, **[conj]**, **[false]** (with a counterexample).
Literature marks: [R] means the text was read (cached PDFs in the session scratchpad, or arXiv HTML), [A] means the
abstract only. Searches are not exhaustive.

Standing regularity package **(R)**, used throughout and not re-proved:
(R1) Wall's null-projection lemma (1211.3494, Thm 9 and its lemma): if X is extremal and NEC holds, then for every
anchored achronal slice Σ the set Σ ∩ (J⁺(D_X) ∪ J⁻(D_X)) has trace equal to the region and a frontier of area
≤ |X|. The frontier lies on the null sheets of X, and the inverse map along generators does not increase area
(Chruściel–Delay–Galloway–Howard area theorem).
(R2) Fefferman–Graham falloff of matter and metric perturbations. Same-anchor asymptotics: two extremal surfaces
with a common anchor differ at order z^d both in space and in time.
(R3) Asymptotically-hyperbolic minimal-surface theory: smooth multiplicity-one convergence of minimisers under
C^k-small metric changes, and the implicit-function theorem near nondegenerate minimal hypersurfaces in weighted
spaces. Regularity of codimension-one minimisers needs d ≤ 7; for d ≥ 8 regularity is assumed.

---------------------------------------------------------------------------------------------------------------

## 0. Results at a glance

| # | Statement | Grade |
|---|---|---|
| A | **One-slice reduction.** A contraction proof run on one slice Σ gives `Q(S) ≥ −Δ_Σ`, where `Δ_Σ = Σ_r β_r [S(J_r) − min_Σ(J_r)]` is the *joint-maximin defect of the negative family*. The method closes iff some Σ is a common maximin slice for every negative term. Positive terms never cause trouble (Wall's projection). | proved mod (R1) |
| B | **Prop. R (regular joint maximin ⇒ common maximin slice), any family, any d.** Suppose the sup of `Σ_r β_r min_Σ(J_r)` is attained at a slice that is C² and spacelike near its minimisers, and each J_r has finitely many minimisers there. Then that slice is a common maximin slice, so every contraction inequality with negative family {J_r} holds. Crossing families are allowed. | proved mod (R), Sion |
| C | **Lemma G + Example B (crossing obstruction in d=3, exact).** In the boosted black brane at first order (vacuum, so NEC holds), the HRT surface of *every* disk is the hemisphere moved in time by `τ = c (x−x_c) z³/4`. This is exact at O(c), with c the momentum density. Two disks whose centres are displaced along the boost cannot both lie on a common achronal slice: along their whole intersection curve the times differ by `c a z³/4`. So hypothesis (JR) of B fails at first order for crossing families. The joint maximiser *creases* along the intersection. This is the geometric content of Rota–Weinberg. | proved (sympy-exact ODE solution) |
| D | **Rota–Weinberg classification, checked.** In every purification frame, only the SA and MMI orbits of the 372 five-party facets have a laminar negative family. None of the 5 genuinely five-party orbits does. The vector `v(U)=min(|U|,2,6−|U|)` lies in the MMI cone and violates orbits 4–7 (cyclic = orbit 4), but **not** orbit 3. All 15 pairwise mutual informations of v vanish. | proved (exact enumeration) |
| E | **Multi-slice contraction lemma (CC).** Use a different maximin slice Σ_r for each negative term. This proves the inequality whenever, along every generator of every positive-term null sheet, the labels with respect to the other positive wedges are the same on all Σ_r. CC is strictly weaker than a common slice. It is the maximin-side analogue of the minimax "cooperating" property of 2502.09894. | proved mod (R1) |
| F | **Second-order formula.** Near a static background, `S(U) = RT_{h_ε}(U) + Σ_{C⊂γ_U} t(C) + O(ε³)`, where `t(C) = max_τ ∫_C[⟨w^T,∇τ⟩ − ½N²|∇τ|²] ≥ 0` (w is the time-odd shift). Checked against the exact rotating-BTZ HRT formula to 5–6 digits. | derived; [numerical] check |
| G | **The time-odd second-order correction to a facet is NOT sign-definite.** Exact rotating BTZ gives MMI combinations with δ²-coefficient −0.031 and +0.230. "Is the 2nd-order correction to every facet non-negative under NEC?" is answered **no** in general. It is **yes** only when lower orders vanish, and then trivially (Cor. L2). | proved by example |
| **L** | **Theorem L (local equivalence).** Take a time-symmetric NEC background with nondegenerate RT minimisers on the symmetric slice; ties between minimisers are allowed. For every small NEC perturbation (and small change of the boundary slice), the HRT entropy vector is *exactly* the RT vector of some Riemannian metric h′ on Σ₀. So it lies in the RT cone: every RT inequality, known or unknown, any number of parties, any d, to all orders. Maximin existence/stability, (JM) and contraction maps are not needed. NEC on the perturbed spacetime is used only to exclude far-away extremal competitors. | proved mod (R) |
| L1 | At a nondegenerate time-symmetric configuration with unique minimisers, every saturated RT inequality is saturated *component by component* (`Q(χ_C)=0` for every HRT component C). This is the "robust" saturation of 2508.21823. Their non-robust type therefore cannot occur there. | proved mod (R3) |
| L2 | Along any smooth NEC family through such a configuration, the first non-vanishing Taylor coefficient of every facet combination is > 0. | proved mod (R) |
| L3 | **Perturbative joint maximin (d-dimensional (JM)).** If the background minimisers of a family are pairwise non-crossing (e.g. any laminar family), then near the background there is a common maximin slice, exactly. This proves Wall's Thm 17 locally without his existence/stability assumptions. For crossing families it is **false** at first order (C). | proved mod (R) |
| H | **Theorem C (conditional reduction).** Assume NEC, (R), and (JM_d): joint maximin for families whose HRT surfaces are pairwise disjoint-or-equal and mutually acausal. Then every contraction inequality holds on every configuration that has, in some purification frame, such a negative family. In particular every geometric realisation of a v-type vector (all pairwise MI zero) is excluded. (JM_d) follows from (JR) by Prop. R, and C does not obstruct it. | proved mod (JM_d), (R) |
| — | General d ≥ 3 covariant cone | **open**. Every slice-based route fails at crossing negative families (A–C). |

**PRL-grade?** No single item is. Theorem L is the strongest new statement and is rigorous modulo standard
regularity. The flow agent's Theorem A (`cone3d_flows`, §3) is the same local result found independently; Theorem L
adds the NEC-based replacement of its continuity hypothesis. This route's distinct contributions are A–E, G, L3
and H. Its nearest precedents are informal remarks in 2407.07165 and 2508.21823 that saturations built from
the same surfaces are robust; Theorem L is in no way a general d ≥ 3 proof. L + B + C together make a solid
JHEP/PRD paper:

1. the covariant and static cones coincide locally, to all orders, around every nondegenerate time-symmetric
   configuration in every dimension;
2. any violation must therefore be non-perturbative or sit at a degenerate configuration, such as the light-cone
   configurations of the majorization papers;
3. the maximin obstruction is pinned down as creasing of joint-maximin slices along the intersections of
   crossing negative surfaces, with an exact d=3 vacuum example.

---------------------------------------------------------------------------------------------------------------

## 1. Literature: what each source gives for this route

* **Bao et al. 1505.07839** [R]. Contraction proof: take the RT homology regions W_l of the positive terms on one
  Riemannian slice, use cells labelled x ∈ {0,1}^L and a contraction f with boundary conditions, and set
  `V_r = {f(x)_r = 1}`. Then `Σβ|∂V_r| ≤ Σα|∂W_l|` holds *face by face*, and `S(J_r) ≤ |∂V_r|` holds because
  RT is a minimum on the same slice.
* **Wall 1211.3494** [R]. Thm 9: minimisers exist on a fixed slice. Thms 10/11: maximin slices exist (horizonless
  or Kasner). Thm 15: stable maximin surfaces are extremal. Thm 17: for nested A ⊂ B a common slice exists on
  which both are minimal. Thms 18/19: SSA and MMI follow. Existence and stability of maximin surfaces are assumed
  in general.
* **Rota–Weinberg 1712.10004** [R]. An inequality is DMP if its negative terms are pairwise nested or disjoint.
  For N=5, conical combinations of DMP inequalities give exactly the MMI cone. They state no explicit vector; the
  vector `v = min(|U|,2,6−|U|)` used here is a witness of MMI-cone \ RT-cone. Their conclusion is that "new
  technology is necessary".
* **Czech–Dong 1905.03787** [R]. In 2+1 simply connected geometries the HRT vector is realised by an **auxiliary
  geometry**, built from geodesics and kinematic space, and not by a slice of the spacetime.
* **Grado-White–Grimaldi–Headrick–Hubeny 2502.09894** [R]. Minimax time-sheets. The "maximin proof strategy
  fails" for crossing negatives. A graph model exists if a family of time-sheets is "cooperating". This is proved
  for one crossing pair; there is a frustrated 3-sheet example in AdS3.
* **2407.07165** [R, parts]. Numerical tests in 2+1. Saturating configurations are "robust to perturbations …
  open neighbourhood" (informal).
* **2508.21823** [R], **2601.09987** [A+], **Czech–Feng–Wu–Xie 2601.09989** [R, intro]. A saturating configuration
  is "type 1" (the same surfaces on both sides: robust) or "type 2" (different surfaces of equal total area: can be
  perturbed). Type 2 occurs systematically only in light-cone (Markov) configurations. There, NEC + focusing
  reduce first-order robustness to majorization of null reductions, and 2601.09989 proves this for every
  contraction-proved inequality. Theorem L1 below shows that type 2 is impossible at nondegenerate time-symmetric
  configurations, which explains why the degenerate light-cone regime is where the test must be run.
* **Czech–Shuai–Wang–Zhang 2309.15145** [R, abstract + intro]. "Topology of EWN" is a *static* combinatorial
  organisation of contraction maps (torus and RP² tessellations). It gives no covariant input.
* Searches for a perturbative or time-symmetric-neighbourhood theorem for the HRT cone (two queries) found nothing
  beyond the informal remarks above.

---------------------------------------------------------------------------------------------------------------

## 2. Exactly which extra input a contraction proof needs (Steps 1–2)

Write an inequality as `Q(S) = Σ_l α_l S(I_l) − Σ_r β_r S(J_r) ≥ 0` (positive terms I_l, negative terms J_r) with
contraction f. Throughout, `min_Σ(U)` is the least (renormalised) area of a surface homologous to U on the
anchored achronal slice Σ.

### 2.1 Lemma A (one-slice reduction) [proved mod (R1)]
For every anchored achronal slice Σ,  `Q(S) ≥ −Δ_Σ`,  where `Δ_Σ := Σ_r β_r [S(J_r) − min_Σ(J_r)] ≥ 0`.

*Proof.* By (R1), each positive HRT surface projects onto Σ: there are W_l ⊂ Σ with trace I_l and
`|∂W_l| ≤ S(I_l)`. The static contraction argument on Σ gives `Σα|∂W_l| ≥ Σβ|∂V_r| ≥ Σβ min_Σ(J_r)`. ∎

So the positive terms are *never* the problem: projection under NEC is exactly the right direction for them, and
this is the whole content of "EWN + Wall projection". The negative terms need **upper** bounds on HRT by areas on Σ.
Focusing produces only lower bounds on HRT; it moves areas the wrong way. The single-slice method therefore closes
iff `Δ_Σ = 0` for some Σ, i.e. iff Σ is a **common maximin slice for the negative family**. That is the DMP
condition of Rota–Weinberg when the negative family is laminar (Wall's Thm 17).

**Where Step 2 breaks, exactly.** The projection asked for in Step 2 always exists. Under NEC every HRT surface
(and all of them at once) projects onto any chosen achronal Σ, with homology preserved and area not increased,
by (R1). The proof still fails because the cut `∂V_r` built on Σ must bound `S(J_r)` from *above*, and that holds
only on a maximin slice of J_r. A projected vector `P(U) := min_Σ(U) ≤ S(U)` lies in the RT cone, but `P ≤ S`
componentwise does not transfer cone membership.

### 2.2 Proposition R (regular joint maximin gives a common maximin slice) [proved mod (R), Sion]
Let `F(Σ) = Σ_r β_r min_Σ(J_r)` (β_r > 0) attain its supremum over anchored achronal slices at Σ*. Assume
**(JR)**: Σ* is C² and spacelike on a neighbourhood of its minimisers, and each J_r has finitely many minimisers
on Σ*. Then every J_r has a minimiser on Σ* that is an extremal surface of M, and `min_{Σ*}(J_r) = S(J_r)` for
all r. By Lemma A, every contraction inequality with negative family {J_r} holds.

*Proof.* This is the measure argument of `maximin2d` Prop. W2, step (6), which does not use 2D once minimisers are
finite.

1. Danskin: for normal deformations φn of Σ* supported near the minimisers, the one-sided derivative of
   `min_Σ(J_r)` is `min_M ∫_M φθ_M`, minimised over the minimisers M of J_r. Here θ_M is the time component of
   the mean curvature of M.
2. Maximality and Sion's theorem give probability weights μ_r on the minimisers of J_r with
   `Σ_r β_r Σ_M μ_r(M) θ_M H^{d−1}⌊M = 0` as a measure.
3. Distinct connected minimal hypersurfaces of Σ* meet in H^{d−1}-null sets, by unique continuation. So the
   measure splits over the components: each component K carries total weight w_K = Σ_{M ⊃ K} β μ(M), and
   w_K θ_K = 0.
4. Some M_r has μ_r(M_r) > 0; all its components have w_K > 0, so θ = 0 on M_r. M_r is also stationary inside
   Σ*, so it is extremal in M.
5. Then `S(J_r) ≤ |M_r|`, because M_r is an HRT candidate on Σ*, and `|M_r| = min_{Σ*}(J_r) ≤ S(J_r)` by (R1). ∎

**Remark.** Nothing here needs the J_r to be laminar. Wall's nesting serves only to make local variations
independent, and the measure argument replaces it. Joint maximin therefore fails for crossing families *only
through regularity*, as the next lemma shows.

### 2.3 Lemma G and Example B (crossing negatives cannot share a slice; d=3, exact) [proved]
**Lemma G.** Let U, V be boundary regions on C whose entangling surfaces cross transversally at p ∈ C (d ≥ 3).
Assume the HRT surfaces are C¹ up to the boundary.

* On any achronal slice containing both, γ_U ∩ γ_V contains a curve that ends at p. The reason: two hypersurfaces
  orthogonal to the boundary, with transverse traces, meet transversally near p.
* Along that curve the time profiles must agree. Writing `t_X = t_C + (local terms) + z^d t_d^X + …`, this forces
  `t_d^U(p) = t_d^V(p)` whenever the local terms agree, e.g. when C is extrinsically flat.
* In spacetime, two (d−1)-surfaces in a (d+1)-manifold generically meet in dimension d−3, i.e. at points for d=3.
  The equality above is therefore one condition per crossing point, and it fails generically.

In d=2 the same counting gives no intersection at all (a known fact in rotating BTZ; supplement Remark "two false
versions" (i)).

**Example B (`boosted_disks.py`, log `boosted_disks.log`).**
* Background: Poincaré AdS4, with the time-odd momentum mode `δg_tx = c z` (FG z^d mode with T_tx ≠ 0). This is a
  linearised vacuum solution, the boosted black brane at first order, so NEC holds.
* The time displacement of the HRT surface of a disk of radius R centred at x_c solves
  `∇·(z^{−2}∇τ) = ∇·h_t^T` on the hemisphere (derivation in §3.1).
* Exact solution (sympy residual 0): `τ = (c/4) R⁴ sinθ cos³θ cosφ = (c/4)(x−x_c) z³`, valid for every radius.
  The time-odd area gain is `T₂(disk) = 3π c² R⁶/140`; the numerical BVP gives `A = 0.249999` and
  `T₂ = 0.067320`, which matches.
* Consequences:
  1. Disks with the same x_c (concentric, or offset only along y) lie on one slice `t = (c/4)(x−x_c)z³`. This is
     consistent with the nested/SO(2) case of `search4d`.
  2. Two crossing disks with centres 0 and a (a along the boost) meet on Σ₀ along the geodesic x = x*. Along the
     *entire* curve the two surfaces sit at times `c x* z³/4` and `c (x*−a) z³/4`, which differ by `c a z³/4 ≠ 0`.
     **No common achronal slice contains both HRT surfaces**, already at O(c).
  3. Hence (JR) fails. Perturbatively, the joint maximiser of `min(D₁)+min(D₂)` is `t = T*` with T* the
     constrained maximiser of `Σ_i [f_i(τ_i) − ½⟨T−τ_i, J_i(T−τ_i)⟩]` subject to single-valuedness on the
     intersection.
  4. T* has a jump in normal derivative across the intersection curve: the joint-maximin slice **creases**. The
     defect `Δ₂ = min_T Σ_i ½⟨T−τ_i,J_i(T−τ_i)⟩ > 0` is a capacity of the mismatch `c a z³/4`.

This is the geometric mechanism behind "maximin is not enough": crossing negative HRT surfaces carry different
time-shifts on their common spatial intersection. Any common slice must bend them, and the bent surfaces are no
longer extremal, which loses area.

### 2.4 Check of the Rota–Weinberg classification and of the vector v (`rw_vector.py`, log `rw_vector.log`) [proved]
Exact enumeration over all purification rewritings (each term replaced by S(U) or S(U^c) in ABCDEO):

| orbit (size) | 0 MMI (20) | 1 MMI (45) | 2 SA (15) | 3 (90) | 4 cyclic (72) | 5 (60) | 6 (60) | 7 (10) |
|---|---|---|---|---|---|---|---|---|
| facets with a laminar negative family | 20 | 45 | 15 | 0 | 0 | 0 | 0 | 0 |
| value on v | ≥0 | ≥0 | ≥0 | ≥0 | −1 | −4 | −2 | −2 |

v satisfies every SA, AL and MMI instance on six parties (min slack 0). It violates every facet of orbits 4–7 and
no facet of orbit 3. **All 15 pairwise MI of v vanish.** Taken literally (finite numbers at a cutoff), v forces
every party to be a union of *whole boundary components*: a party with an entangling surface has divergent MI with
a neighbour. So a geometric realisation needs ≥ 6 asymptotic boundaries with decoupled pairs and connected triple
surfaces (S(ijk) = 2 < 3). The same holds up to endpoint counterterms, which balanced inequalities do not see.

### 2.5 Lemma E (multi-slice contraction under cell coherence) [proved mod (R1)]
Let Ê_l = J⁺(D_l) ∪ J⁻(D_l) be the causal hull of the entanglement wedge of the positive term I_l, with null sheets
N_l. Choose, for each r, a maximin slice Σ_r of J_r. For p ∈ γ_l let q_r(p) = η_p ∩ Σ_r, where η_p is the
generator of N_l from p, taken only while it stays on ∂Ê_l.

**(CC)** For every l and a.e. p ∈ γ_l, the label vector `(1[q_r(p) ∈ Ê_{l'}])_{l'≠l}` does not depend on r, and
neither does the set of sheets through q_r(p).

*Claim.* (CC) implies `Q(S) ≥ 0`.

*Proof.*
1. Put `W_l^r := Σ_r ∩ Ê_l` (trace I_l, frontier on N_l, by (R1)) and `V_r := {q ∈ Σ_r : f(x(q))_r = 1}`. Then
   V_r has trace J_r, so `S(J_r) = min_{Σ_r}(J_r) ≤ |∂V_r|`.
2. `∂V_r` lies in ∪_l Fr W_l^r, and the inverse generator map π_l : Fr W_l^r → γ_l is injective and does not
   decrease area. Hence `Σ_rβ_r|∂V_r| ≤ Σ_l ∫_{γ_l} Σ_r β_r |f(x^{(r)}(p)^{l→1})_r − f(x^{(r)}(p)^{l→0})_r| dA(p)`.
3. Under (CC) all x^{(r)}(p) are equal. The contraction property for a single-bit flip then bounds the integrand
   by α_l. Multi-bit flips on shared components are handled the same way. ∎

**Sufficient form (CC′).** No generator segment of N_l lying between two of the slices Σ_r crosses another sheet
N_{l'}. For instance, all Σ_r coincide near the corner set ∪_{l≠l'} N_l ∩ N_{l'}. A common slice is the special
case Σ_r ≡ Σ.

**Why CC′ is not the answer.** Take a tight nondegenerate background. By L1 the negative surfaces there are
unions of positive components. They pass through the crossing loci γ_l ∩ γ_{l'} of the positive surfaces, carrying
different O(ε) time shifts (as in B). The Σ_r are then pinned to different times at the corners, and (CC) fails.
Yet the inequality holds there (Theorem L). (CC) is sufficient, not necessary. It is the maximin-side dual of the
minimax "cooperating" condition of 2502.09894, where intersection seams of time-sheets play the role of the corner
set. Both fail for the same reason: different surfaces disagree in time at a common spatial locus.

### 2.6 Verdict on the candidate inputs of Step 1

* **(a) A common slice through all minimal HRT pieces.** [false] generically for crossing pairs (G, B), already
  at first order in a vacuum NEC solution. It is needed only for the negative family (A), and every genuinely
  five-party facet has a crossing negative family in every purification frame (2.4).
* **(b) EWN + Wall/null projection (NEC + focusing).** This controls only the positive side (A). It is equivalent
  to DMP, so its reach is exactly the Rota–Weinberg MMI cone. It is not enough.
* **(c) Restricted maximin over slices containing previously chosen surfaces.** Constraining the slice to contain
  γ_{J_1} forces min_Σ(J_2) ≤ S(J_2) − (capacity of the time mismatch on γ_{J_1} ∩ γ_{J_2}) < S(J_2), by B. It
  fails for crossing pairs.
* **(d) A uniform achronal surface carrying every HRT surface up to area-non-increasing projection.** It exists
  (any slice), but it gives the wrong direction for negative terms (A).
* **What actually works**, in every known covariant proof: an **auxiliary static model that is not a slice of the
  spacetime** and has the same incidence structure as the HRT surfaces.
  * Czech–Dong: auxiliary geometry from geodesics.
  * Our 2+1 vacuum theorem: common cut classes and the Liouville current.
  * Strips, and SO(2) in 3+1: free-arc matching + Kalmanson ⇒ planar graph.
  * Theorem L below: a bumped copy of Σ₀.

  The missing d ≥ 3 input is therefore a construction of such an auxiliary model (or graph) from HRT data. That
  is not a statement about slices, and maximin alone cannot supply it.

---------------------------------------------------------------------------------------------------------------

## 3. Perturbation theory around a time-symmetric background (Step 4)

### 3.1 Second-order formula [derived; numerically verified]
Take a static background `g₀ = −N²dt² + h`. Add a perturbation whose time-odd part is the shift w = δg_{ti}dx^i
(O(ε)) and whose time-even part changes the induced metric of Σ₀ = {t=0} to h_ε. Displace an RT component C of the
background by τ in time and by ξ in space.

* By time-reflection symmetry, the second-order area functional splits into a spatial part (minimised over ξ; it
  gives the Riemannian RT area on (Σ₀, h_ε)) and a temporal part
  `∫_C [⟨w^T, ∇τ⟩ − ½ N² |∇τ|²]`, which is maximised over τ.
* The maximiser solves `∇·(N²∇τ) = ∇·w^T` with τ → 0 at anchors, and the maximum is `t(C) = ½∫_C N²|∇τ|² ≥ 0`.
* Result: `S(U) = RT_{h_ε}(U) + Σ_{C ⊂ γ_U} t(C) + O(ε³)`.
* For non-static time-symmetric backgrounds the same holds with source θ_C (time component of the mean curvature
  of C in g_ε) and the temporal Jacobi operator J_C in place of −∇·N²∇: `t(C) = ½⟨θ_C, J_C^{−1}θ_C⟩`.

**Check (`btz_second_order.py`, log `btz_second_order.log`).** Planar rotating BTZ, r₊ = 1, r₋ = δ (time-odd at
O(δ)). Compare the exact HRT length with the RT length on the induced metric of the t=0 slice:

| L | predicted t/δ² | [S_HRT − RT_slice]/δ², δ = .04 / .02 / .01 |
|---|---|---|
| 0.5 | 0.00033417 | 0.00033414 / 0.00033414 / 0.00033409 |
| 1 | 0.00478547 | 0.00478451 / 0.00478523 / 0.00478539 |
| 2 | 0.05165890 | 0.05163496 / 0.05165292 / 0.05165740 |
| 4 | 0.26919982 | 0.26911652 / 0.26917901 / 0.26919462 |

Convergence is at the expected O(δ²) relative rate. (At L = 0.5 the δ = .01 entry is limited by quadrature
round-off.)

### 3.2 The time-odd correction to facets is not sign-definite [proved by example; `btz_mmi_sign.py`]
`Q(T₂) = Σ_C t(C) Q(χ_C)`, where χ_C(U) = 1 if C ⊂ γ_U. Components with `Q(χ_C) < 0` exist in non-tight
configurations; e.g. γ_ABC in MMI with AC disconnected. Exact rotating-BTZ values for −I₃ of adjacent intervals:

| A,B,C | −I₃ at δ=0 | total δ²-coeff | time-odd part |
|---|---|---|---|
| 1,1,1 | 0.4378 | −0.0312 | −0.0549 |
| 1,0.3,1 | 1.1620 | +0.1007 | +0.0152 |
| 0.5,2,0.5 | 0.0504 | +0.0025 | −0.0097 |

So the answer to "is the second-order correction to every facet combination non-negative under NEC?" is **no**
(vacuum, NEC holds). What protects the inequality is not positivity of the correction but the structure of
saturation (L1).

### 3.3 Theorem L (local equivalence of the HRT and RT cones) [proved mod (R)]
**Hypotheses.**
* g₀ is a time-symmetric asymptotically AdS_{d+1} spacetime with symmetric slice Σ₀ (h₀), boundary slice
  C = ∂Σ₀, and parties on C.
* **(ND)** For every union U, the set Φ(U) of RT minimisers on (Σ₀, h₀) is finite, and every component of every
  element of Φ(U) is nondegenerate as an extremal surface of g₀: its spatial and temporal Jacobi operators are
  invertible on the weighted spaces of (R3). Ties (|Φ(U)| > 1) are allowed.
* g_ε is a smooth family of NEC spacetimes with g_ε → g₀ in C^k on compacts and uniform FG asymptotics, and C_ε → C.

**Conclusion.** For small ε there is a Riemannian metric h′_ε on Σ₀, equal to h₀ near the boundary, with
`S_HRT[g_ε, C_ε](U) = S_RT[h′_ε](U)` for every union U (renormalised areas). Hence the HRT vector satisfies every
superbalanced RT inequality exactly, and every RT inequality at fixed cutoff.

*Proof.* Let 𝒞 be the finite set of components of all elements of all Φ(U).

1. *Continuation.* By (ND) and the implicit-function theorem, each C ∈ 𝒞 has a unique nearby extremal surface
   C^ε of g_ε anchored on C_ε. For a ∈ Φ(U) put a^ε = ∪_{C∈a} C^ε.
2. *Upper bound.* Distinct minimisers of one region do not cross (cut-and-paste plus regularity). Where they touch
   they coincide (maximum principle). So the components in ∪_{a∈Φ(U)} a are pairwise disjoint or equal. Their
   continuations are mutually acausal for small ε. Near common anchors, space and time separations are both
   O(z^d) with ratio O(ε), by (R2).
   Hence there is an anchored achronal slice Σ^U_ε = {t = T^U_ε}, C^k-close to Σ₀, containing every a^ε. Each a^ε
   is an HRT candidate, so `S_HRT(U) ≤ min_a |a^ε|`.
3. *Lower bound.* Each a^ε is stationary in Σ^U_ε, being extremal in M. Riemannian compactness on the slices
   Σ^U_ε → Σ₀ and nondegeneracy (R3) make the Σ^U_ε-minimisers of U exactly the a^ε. So
   `min_{Σ^U_ε}(U) = min_a |a^ε|`.
   For any HRT candidate X, Wall's projection onto Σ^U_ε (NEC for g_ε, (R1)) gives `|X| ≥ min_{Σ^U_ε}(U)`.
   Hence `S_HRT(U) = min_{a∈Φ(U)} Σ_{C∈a} |C^ε|`.
4. *Realisation.* The map h ↦ (|C^h|_h)_{C∈𝒞} (areas of the Riemannian continuations) has differential
   δh ↦ (½∫_C tr_C δh). This is surjective using bumps at *private points*: by unique continuation, a component
   cannot be covered by the other components. By the implicit-function theorem, for small ε there is h′_ε near h₀
   with `|C^{h′_ε}| = |C^ε|` for all C ∈ 𝒞.
   By (R3) the RT minimisers of U for h′_ε are continuations of elements of Φ(U), so
   `S_RT[h′_ε](U) = min_{a∈Φ(U)} Σ_{C∈a} |C^ε| = S_HRT(U)`. ∎

**Remarks.**
* No maximin existence, maximin stability, joint maximin or contraction map is used. The theorem covers
  inequalities not yet discovered, and it holds for d = 2 as well (so locally near time-symmetric vacuum it removes
  hypothesis (JM) from the 2+1 matter theorem).
* NEC is used *only* in step 3, to exclude far-away extremal competitors; Lorentzian extremal surfaces have no
  compactness theory. With an assumed precompactness of HRT surfaces (P), NEC on g_ε is not needed at all. This is
  consistent with the known NEC-violating violations being non-perturbative or degenerate: Callan–He–Headrick have
  finite negative energy, and the `maximin2d` §5c violation sits on nearly null boundary slices.
* **Non-uniformity is intrinsic.** The neighbourhood shrinks as Jacobi eigenvalues → 0 (folds), as non-minimal
  competitors approach without a nondegenerate tie, as boundary slices approach null, or as regions grow (in B the
  expansion parameter is cR³).
* **Overlap with the flow route.** `cone3d_flows/CONE3D_FLOWS.md` §3 (the parallel agent, committed while this note
  was written; read, not edited) contains an independently found version, **Theorem A (component robustness)**. It
  realises the HRT vector by Bao et al.'s cell graph with reweighted faces, assumes a common maximin slice (H1),
  and assumes continuity of HRT surfaces (H3) with no energy condition.
  The two versions differ:
  * Theorem L realises the vector by a bumped Riemannian metric on Σ₀.
  * It *replaces (H3) by NEC on g_ε plus Wall's projection*. Only the value is identified, not the surfaces, so no
    Lorentzian compactness is needed.
  * It allows boundary-slice deformations C_ε.

  The core mechanism (component continuation plus independent reweighting) is the same. It should be presented
  once, as one theorem with two proofs of step 3: (H3), or NEC + projection.

### 3.4 Corollaries
* **L1 (piecewise saturation) [proved mod (R3)].** If, under (ND), every |Φ(U)| = 1 and a valid RT inequality is
  saturated, then `Q(χ_C) = 0` for every C ∈ 𝒞.
  *Proof:* `Q(RT_h) = Σ_C |C^h| Q(χ_C) ≥ 0`, with the weights ranging over an open set by step 4, and equality
  holding at h₀.
  A "type 2" saturation (different surfaces, equal total area) therefore cannot occur at a nondegenerate
  time-symmetric configuration. It needs degeneracy, as in the light-cone Markov configurations of 2508.21823,
  where all the surfaces lie on one null cone of zero expansion.
* **L2 [proved mod (R)].** Along an NEC family through such a configuration, Q(S_ε) ≥ 0 for small ε. So the first
  non-vanishing Taylor coefficient is positive; with unique minimisers and saturation, all coefficients vanish.
  This is the only correct form of "second-order non-negativity" (cf. 3.2).
* **L3 (perturbative joint maximin, the d-dimensional analogue of (JM)) [proved mod (R)].**
  * If the background minimisers of all members of a family 𝓕 are pairwise non-crossing, then for small ε a
    single Σ_ε = {t = T_ε} contains all their continuations, and `min_{Σ_ε}(U) = S(U)` for all U ∈ 𝓕 (steps 2–3
    run simultaneously). This holds e.g. for laminar 𝓕: nested or disjoint regions have non-crossing minimisers,
    by the same cut-and-paste argument.
  * This is Wall's Thm 17 in a neighbourhood, with no maximin existence or stability input.
  * For crossing 𝓕 it is **[false]** at O(ε) (Example B), exactly as the 2+1 statement is false for linking pairs
    (supplement, "two false versions" (i)).
  * In 2+1 the matter proof avoids crossing families by passing to finite covers. In d ≥ 3, crossing is a
    homological property of the regions and covers do not remove it. The 2+1 strategy (JM on embedded families +
    crossing inequality on covers) therefore has **no d ≥ 3 analogue**. The crossing positivity it needs is a
    pairwise (Kalmanson) statement that does not exist for surfaces with ≥ 3 boundary components.

---------------------------------------------------------------------------------------------------------------

## 4. What excludes the Rota–Weinberg vector (Step 3)

* **Proved exclusions.**
  * In 2+1 vacuum (our theorem, whole-boundary parties) and in 2+1 simply connected spacetimes (Czech–Dong).
  * In every symmetry-reduced 3+1 setting (strips, SO(2); `search4d`, `strips`).
  * In a neighbourhood of every nondegenerate time-symmetric configuration in every d (Theorem L). A realisation
    of v (or of anything outside the cone, which is at positive distance since the cone is closed) must have
    non-perturbative time dependence or be degenerate.
* **Structural requirement.** v has all 15 pairwise MI = 0. Its negative family for the cyclic inequality
  {AB, BC, CD, DE, EA, O} therefore has HRT surfaces γ_X ∪ γ_Y and γ_O: **pairwise disjoint closed surfaces**
  (singleton horizons in a ≥ 6-boundary wormhole). Lemma G does not apply to it; there is no geometric obstruction
  to a common slice.
* **Theorem C (conditional) [proved mod (JM_d), (R)].**
  * **(JM_d)**: for any family of regions whose HRT surfaces have pairwise disjoint-or-equal, mutually acausal
    components, some anchored achronal slice is maximin for all of them simultaneously.
  * Under NEC + (R) + (JM_d): `Q(S) ≥ 0` for every contraction inequality on every configuration that, in some
    purification frame, has such a negative family (Lemma A with Δ_Σ = 0). Every realisation of a v-type vector is
    excluded.
  * (JM_d) follows from (JR) by Prop. R. It is proved near time-symmetric configurations (L3). Its 2+1 analogue is
    the (JM) of the supplement, which concerns embedded multi-classes.
* **Physical property, as precisely as I can state it.** Realising v requires that *every* slice on which all
  singleton horizons and γ_O are simultaneously minimal (such slices exist: laminar family, Wall Thm 17 / L3)
  admits a connected shortcut, shorter than γ_X ∪ γ_Y, for some consecutive pair. The HRT (extremal) connected
  surface for that pair must then have area ≥ S(X)+S(Y). In other words, v needs pairs that are coupled on every
  joint slice of the singletons but decoupled covariantly.
* **Not proved.** No proved consequence of NEC known to me rules this out. The candidates are (JM_d) and a d ≥ 3
  auxiliary-geometry construction.

---------------------------------------------------------------------------------------------------------------

## 5. Tests against our known results (Step 4)

* **2+1 vacuum theorem (`prl_hrt/supplement.tex`).** The common-cut-class / Liouville structure is a *global
  auxiliary realisation*, the global analogue of step 4 of Theorem L. HRT geodesics of crossing intervals in
  rotating BTZ do not meet. By PT symmetry τ is odd about the centre of an interval, so at the would-be crossing
  τ₁ = −τ₂ ≠ 0. This is the d=2 Lemma G, consistent with supplement "two false versions" (i). No conflict.
* **2+1 matter Theorem 4 ((JM), (R1)).**
  * L3 proves the embedded-family (JM) unconditionally near time-symmetric vacuum.
  * Theorem L proves the conclusion of Theorem 4 there without (JM), including in finite covers, which are again
    time-symmetric.
  * Away from time-symmetry (rotating, collapsing) (JM) remains a hypothesis.
  * The Lemma P (R1) usage is exactly Lemma A's positive side.
* **SO(2) 3+1 (`search4d/SEARCH4D.md`).** Nested chains have non-crossing pieces and lie on one slice. B
  reproduces this: concentric disks share `t = (c/4)(x−x_c)z³`. Crossing (non-concentric) disks do not share a
  slice, which is why `search4d` flags trees/pants as uncovered. Consistent.
* **Strips (`strips/THEOREM.md`).** Crossing strips have no common slice (the d=2 orbit-space version of G). The
  theorem holds anyway, through matching + Kalmanson, i.e. a graph that is not a slice. This supports the 2.6
  verdict.
* **Maximin note (`maximin2d/MAXIMIN2D.md`).**
  * Prop. R is W2's measure argument, freed from 2D and from the embedded-family restriction.
  * The price is the explicit hypothesis (JR), which is generically false for crossing families (G, B).
  * Prop. J (cooperative Jacobi system from NEC) is the d=2 local positivity statement. Theorem L shows that
    locally near time-symmetric configurations no such positivity is even needed.

---------------------------------------------------------------------------------------------------------------

## 6. Honest bottom line

* **Proved here** (mod the standard regularity package (R)):
  * Lemma A, Prop. R, Lemma E, Theorem L with L1–L3, and Theorem C (mod (JM_d)).
  * The exact first-order d=3 crossing obstruction (Example B).
  * The second-order formula, checked against exact BTZ.
  * Non-sign-definiteness of second-order facet corrections.
  * The facet DMP classification.
* **Conditional.** The cone on configurations with disjoint negative families needs (JM_d), equivalently (JR) for
  such families. The general d ≥ 3 case needs an auxiliary-model construction that no maximin statement can
  provide.
* **Fails, and why.**
  * Every single-slice or EWN/projection/restricted-maximin route breaks at crossing negative families. Their HRT
    surfaces carry mismatched time shifts on their common spatial intersection (G, B), so joint-maximin slices
    crease and Δ_Σ > 0.
  * Multi-slice coherence (CC) breaks at the corners of the positive sheets that lie on negative surfaces.
  * "2nd-order corrections to facets are ≥ 0" is false as stated (3.2).
* **Open.** A uniform version of Theorem L (with NEC controlling degenerate limits), and whether (JM_d) holds
  non-perturbatively.

**Files.**
* `rw_vector.py` / `.log`: facet DMP classification, properties of v.
* `btz_second_order.py` / `.log`: check of the second-order formula.
* `btz_mmi_sign.py` / `.log`: sign-indefiniteness example.
* `boosted_disks.py` / `.log`: Example B, exact τ.
