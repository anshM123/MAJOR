# CONE3D_GRAPH: building the auxiliary graph directly from the spacetime

Working notes, 28 Nov 2026. All files are in `cone3d_graph/`. Nothing outside was edited and nothing was committed.
Scripts run with `python3 -I`; logs sit next to them. Grades used below:
* **[proved]**: proved here.
* **[proved mod X]**: proved modulo X, which is a named hypothesis or the regularity package (R) of CONE3D_MAXIMIN.
* **[exact-num]**: exact computation (root finding or LP), checked for cutoff and resolution independence.
* **[num]**: numerical evidence.
* **[conj]**: conjecture.

## 0. Verdict

1. **The natural candidate is false, and it fails even where the cone is known.** Label each point of each HRT
   surface by the entanglement wedges that contain it, resolve causal shadows by any fixed rule, and take the cell
   graph. Its min-cuts are always ≤ S (Lemma U). The reverse inequality, the "covariant cut lemma", fails
   (**Prop. N**, [exact-num]):
   * already for 3 parties;
   * in pure AdS3 with a zigzag boundary slice;
   * for strips in pure AdS4 (d = 3, vacuum, NEC).

   The deficit is O(1), independent of cutoff and resolution, and it is triggered by small time tilts at
   small-angle crossings. In Example B the same mechanism gives an analytic O(c) deficit (Remark N3). These
   failures are graph artefacts: at every configuration tested, the HRT vector itself satisfies all 372 facets,
   and every saturation there is component-wise matched (CWM).
2. **Cause of the failure: incoherence.** A fixed shadow rule lets the labels w.r.t. different regions that share
   a surface flip at different places. This creates zero-cost label changes. The remedy is a *coherent virtual
   arrangement* (VA): every linked pair (c, c′) of HRT components gets one virtual seam on each, chosen inside the
   causal shadow, and all labels are parities of these seams. An exact LP decides, for a fixed seam order,
   whether a VA realises the HRT vector. It does in **every** configuration tested [exact-num]:
   * 340/340 random 5-party AdS3 configurations;
   * 42/42 5-party AdS4-strip configurations (d = 3).

   In every case the seams lie inside the causal shadows.
3. **No local rule gives the seams.** Each of the following fails on a positive fraction of configurations:
   * the shadow midpoint (27%);
   * the feet of the common timelike perpendicular (2/40);
   * every uniform null-bridge rule (33–45%).

   The seam positions are global data. This is the "auxiliary model is not a slice" phenomenon in graph form.
4. **Null bridges: a spacetime meaning of the 2+1 Liouville positivity.** Each endpoint of a causal shadow is
   joined to the other surface by a null generator of that surface's null sheet. This null segment has zero area
   and closes the cut-and-paste competitor. In pure AdS3 the slack of every null-bridged competitor equals a
   *chiral* Kalmanson slack (SSA_u, SSA_v, WM_u, WM_v), to 2·10⁻⁹ on 200 configurations [num]. This is exactly
   the two-chiral-measure positivity of our 2+1 theorem. For d = 3 strips, where there is no chirality, the
   bridged competitors still never beat HRT (all slacks > 0) [num]. This motivates the **bridge lemma (BL)**
   [conj].
5. **New theorem, relevant to SR (Theorem R)** [proved mod Wall's MMI hypotheses]. Take any inequality whose
   negative family is laminar (DMP: SA, SSA, every MMI instance). At a saturation:
   * every positive HRT component is carried, by a null sheet with θ = σ = 0 and T_kk = 0, onto a whole negative
     component of equal area;
   * hence the saturation is CWM, unless such a non-trivial stationary null sheet joins two distinct extremal
     surfaces (exception (E), the light-cone mechanism).

   So SR holds for all DMP facets wherever NEC is strict, **including vacuum away from exception (E)**.
6. **Corollary R2.** The Rota–Weinberg vector v = min(|U|, 2, 6−|U|) has no NEC realisation under exactly the
   hypotheses of Wall's MMI theorem for the triple (A, B, CD). The argument uses rigidity of one saturated MMI
   instance. This weakens the (JM_d) hypothesis of CONE3D_MAXIMIN Theorem C to Wall's laminar joint maximin.
7. **No global theorem.** The single missing statement is the existence of a VA with a gap (§6). It implies the
   cone and SR (Lemma W). No counterexample was found. Every failure traced here is an artefact of the
   construction, not of the HRT vector.

## 1. Set-up and two easy lemmas

The parties are A_1..A_n with purifier O. 𝒰 is the set of unions not containing O; for U ∈ 𝒰, γ_U is its HRT
surface (assumed finite and nondegenerate) and D_U = D(H_U) is its entanglement wedge. Off γ_U, every bulk point p
lies in exactly one of three sets: int D_U, int D_{U^c}, or the causal shadow I^+(γ_U) ∪ I^-(γ_U). This
trichotomy holds because the spacelike complement of γ_U is int D_U ⊔ int D_{U^c}.

**Label graph.** A *labelling* assigns to each point p of each component c a vector x(p) ∈ {0,1}^𝒰 subject to two
conditions:
* the bit U flips across c exactly when c ⊂ γ_U;
* away from shadows, x_U(p) = 1 if p ∈ int D_U and 0 if p ∈ int D_{U^c}.

The vertices are the realised side-labels. Each piece of c with constant labels is an edge of weight equal to its
area, joining its two side-labels. The boundary vertex of A_i is (1[i ∈ U])_U, and the vertex of O is 0. EWN
guarantees that the faces adjacent to each party carry exactly these labels.

**Lemma U (upper bound)** [proved]. For every labelling and every U, mincut(U) ≤ S(U).
*Proof.* The vertex set {x_U = 1} is a cut for U. The edges it crosses are exactly the pieces of the components of
γ_U, so its weight is |γ_U|. ∎

**Lemma W (graph ⇒ cone, and graph with gap ⇒ CWM)** [proved; uses Bao et al. 1505.07839].
* If some labelling has mincut ≡ S, then S is a graph vector, so it lies in the RT cone for every n.
* Suppose moreover each min cut is attained only by its HRT cut (*gap*). Then every saturated valid inequality
  Q has Q(χ_c) = 0 for every component c, i.e. the saturation is CWM, which is SR at that configuration.

*Proof of the second part.* Scale the weights of the edges on c by (1+δ). For small |δ| the min cuts do not
change, because the graph is finite and has a gap. So the new min-cut vector is S + δ|c|χ_c, which is again a
graph vector. Then Q ≥ 0 for both signs of δ forces Q(χ_c) = 0. ∎

This is the link the coordinator asked for. A valid covariant graph model with gap gives SR immediately. A failure
of the cut lemma is a counterexample seed only if it comes with a non-CWM saturation of S itself. §2 checks that
none of the failures found here does.

## 2. Prop. N: the natural candidate fails

### 2.1 Exact 3-party example in AdS3 (`exact_n3.py`, `exact_n3.log`)

The geometry is Poincaré AdS3, which is vacuum. The boundary points are
P = (t,x) = (0,0), (0.044, 0.317), (−0.031, 1.737), (0.041, 2.14), and the parties are the arcs A, B, C. The
relevant surfaces are γ_AB = g02, γ_BC = g13 and γ_B = g12. These are boosted semicircles. Entanglement wedges of
single intervals are causal wedges and are tested analytically: p is spacelike to g iff |r′ − R| > |t′| in the
rest frame of g.

Under the shadow → 0 rule, the vertex set {x_AB = 1, x_BC = 1} is a cut for B of weight

  K0(B) = |g02 ∩ int D_BC| + |g13 ∩ int D_AB|.

| | S(B) | K0(B) | K0 − S |
|---|---|---|---|
| zigzag slice | 28.329541 | 28.018135 | **−0.311406** |
| same points at t = 0 | 28.332335 | 28.373515 | +0.041180 |

Under the shadow → 1 rule, the union cut K1(ABC) has the same deficit, −0.311406.
* The causal shadow of g13 on g02 has length 0.354.
* The result is stable under ε = 10⁻²…10⁻⁵ and under a 4× change of resolution (`eps_check.log`).
* `n3_scan.log` shows that deficits occur at time tilts as small as 0.04 whenever the static slack is small.

*Mechanism.* At a crossing of angle α, the static slack is O(α²), while a time mismatch δt produces a shadow of
length ~δt/α. Removing the shadow from both competitor pieces costs more than the slack.

### 2.2 d = 3: strips in pure AdS4 (`strips_n3.py`, `strips_n3.log`)

The pieces are boosted static strip surfaces, using the exact profile through ₂F₁. The causal tests are done in the
rest frame of each surface with point-to-polyline distances. Areas are per unit y-length. The static control
gives K0 − S = +0.037. The two zigzag slices give

* K0(B) − S(B) = −0.085 (same points as 2.1);
* K0(B) − S(B) = −0.362 (points (0,0), (0.1,0.25), (−0.1,1.7), (0.05,2)).

Both are stable under ε = 10⁻³, 10⁻⁴ and 1200…12000 bins. The 5-party naive graphs (`strips_lp*.log`) fail in 40 of
42 configurations under at least one of the two rules, by as much as −1.26. On the same configurations the
coherent VA LP is exact (§3).

### 2.3 The failures are artefacts (`facet_slack.py`, `facet_slack.log`)

At the failing 5-party configurations (AdS3 and strips), the HRT vectors satisfy all 372 facets. The unsaturated
facets have margin ≥ 0.027. The saturated facets number 18–41 per configuration and are all of the trivial kind
(disconnected unions). Each of them is CWM exactly: max |Q(χ_c)| = 0. So no non-CWM saturation appears.

### 2.4 Remark N3: Example B, analytic

Take two disks of radius R whose centres are offset by a along the boost, at first order in c. Their hemispheres
cross along the semicircle κ = {x = a/2, y² + z² = ρ²}, where ρ² = R² − a²/4. Along κ the crossing angle obeys
sin α = aρ/R², and the time mismatch is Δτ = c a z³/4.
* The shadow of γ_2 on γ_1 is a strip of Euclidean half-width Δτ/sin α.
* Its area is ∫_κ (2Δτ/sin α) z⁻² dℓ = **c R² ρ**, independent of a.
* The shadow → 0 lens competitor therefore loses c R² ρ + O(c²) relative to the static cut-and-paste.
* The static lens slack comes from two nearly smooth corners. It is s(a) ≈ 2σ_corner (a/R)² log(R/ε) + O(a²).

The naive graph therefore fails as soon as c R³ ≳ a² log(R/ε). This is consistent with Theorem A/L: the
threshold shrinks to zero exactly as the static gap does. Because this slack is cutoff-dependent, the strips of
2.2 are the clean d = 3 example.

## 3. Coherent virtual arrangements (VA)

**Definition.** For each linked pair of components (c, c′), where c meets the shadow of c′ and the sides switch,
choose a *seam* κ_{c,c′} ⊂ c inside that shadow. The side of c′ on which a point of c lies flips across
κ_{c,c′}. Labels w.r.t. U are parities of these sides over the components of γ_U.
* The definition is coherent: two regions that share c′ see the same flip.
* In 2+1, a seam is a point and the data are a position s_{g,h} on each geodesic g.
* For a fixed order of seams along each surface, every cut weight is linear in s. Hence
  t* = max_s min_U [mincut_U(s) − S(U)] is an LP, solved here by cutting planes (`ads3_lp.py`).

**Results** [exact-num].

| setting | configs | VA with seams in shadows (t* = 0) | VA with free seams |
|---|---|---|---|
| AdS3, 5 parties, tilts 0.3–0.97 (`ads3_lp_seed1-5.log`) | 340 | **340** | 340 |
| AdS4 strips, 5 parties (`strips_lp_seed0-3.log`) | 42 | **42** | 42 |

The canonical local seam choices fail on these sets [num]:
* the shadow midpoint fails 27.5% (`virt_test.log`);
* random positions in the shadow fail 97.5%;
* the feet of the common timelike perpendicular fail 2/40, worst −0.29 (`ads3_perp.log`);
* the uniform null-bridge chirality rules fail 33–45% (`ads3_bridge5.log`).

A heuristic hill-climb (`ads3_virtual.py`, `virt_opt.py`) misses some feasible VAs; only the LP results count.

**Reading.** Coherence repairs the cut lemma; incoherence was the whole failure in 2.1–2.2. The seam positions,
however, are fixed globally by the min-cut LP and not by local causal data. In 2+1 their existence follows from our
theorem: a circular split network of the Kalmanson lengths is a planar model whose shortest paths cross, and it
supplies seam positions. We do not know whether those positions lie in the shadows; the LP says positions in the
shadows always exist in our samples.

## 4. Null bridges

Let X ∈ g be an endpoint of the shadow of h on g, and let Y ∈ h be the foot of the null generator of h's null sheet
through X. The null segment XY has zero area, so g[X→·] ∪ XY ∪ h[·→Y] is a closed cut-and-paste competitor.

* **AdS3 identity** [num, 200 configs, error 2·10⁻⁹] (`ads3_bridge5.py`). The four bridges (two shadow ends on g,
  two on h) give competitor slacks
  (B, A) ∈ {SSA_u, SSA_v} × {WM_u, WM_v}, all four combinations,
  where SSA_w, WM_w are the Kalmanson slacks of the chiral lengths log|Δw|, w = x ∓ t. The B and ABC slacks of one
  bridge add up to the full SSA slack, so each bridge splits the slack chirally. Positivity of the two chiral
  Liouville measures, the core of our 2+1 proof, is therefore literally "null-bridged competitors are no shorter
  than HRT".
* **d = 3 strips** [num] (`strips_bridge.py`, `strips_bridge.log`). Over 24 configurations × 4 bridges, every
  bridged competitor exceeds the HRT area (minimum slack 0.055). The split of the SSA slack between B and ABC is
  no longer chiral but stays positive.
* **Bridge lemma (BL)** [conj]. Let NEC hold and let γ_X, γ_Y be HRT surfaces of crossing regions in any d. Close a
  cut-and-paste competitor with a null strip of N_X or N_Y along a shadow-boundary curve. Then its area is at
  least S of the corresponding region (X∩Y, X∪Y, X∖Y, Y∖X).
* **Why maximin alone does not prove BL.**
  * Let Z = N_X ∩ N_Y be the corner set. For any slice Σ, Wall's projection gives min_Σ(X∩Y) ≤ Π(Σ ∩ Z), where Π
    is the doubly-null-bridged competitor through that corner point.
  * Hence S(X∩Y) ≤ max_{q∈Z} Π(q).
  * BL asks for Π(q) ≥ S at the *endpoints* of Z, which is a "min" statement. This is the Lemma A /
    Rota–Weinberg wrong-direction problem again, now localised to one corner curve.
* **BL alone is not enough.** Pairwise bridges are not mutually coherent for n ≥ 4: the uniform bridge rules fail
  in 3.

## 5. Theorem R: rigidity of saturated DMP inequalities (SR for DMP facets)

**Setting.**
* Q = Σα_l S(I_l) − Σβ_r S(J_r) is a valid contraction inequality whose negative family {J_r} is laminar
  (nested or disjoint, up to complement).
* NEC and (R1) hold.
* **(W)** There is a common maximin slice Σ for {J_r} (Wall Thm 17 iterated). This is exactly the hypothesis of
  Wall's SSA/MMI proofs. It is proved near time-symmetric points in CONE3D_MAXIMIN L3.

**Theorem R** [proved mod (W), (R)]. Suppose Q(S) = 0. Then:
1. Every generator of the outgoing null sheet of every positive surface γ_l reaches Σ without leaving ∂Ê_l, with
   θ = σ = 0 and R_kk = 0 along the way.
2. Every positive component c is carried by these generators homeomorphically onto one whole component n_c of the
   Σ-minimisers of the negative family, with |c| = |n_c|.
3. Face multiplicities match: Σ_r β_r [n ⊂ ∂V_r] = Σ_l α_l [n = n_c for some c ⊂ γ_l].
4. Consequently the saturation is CWM unless some c ≠ n_c. In that case c and n_c are distinct extremal
   cross-sections of one stationary null hypersurface (exception (E)).

*Proof.*
* *Equality in the chain.* Lemma A's chain is Σα_l S(I_l) ≥ Σα_l|Fr W_l| ≥ Σβ_r|∂V_r| ≥ Σβ_r min_Σ(J_r) = Σβ_r S(J_r).
  Saturation makes every step an equality.
* *Step 1.* |Fr W_l| = |γ_l|. Along generators θ ≤ 0, and generators that leave carry area away. So equality
  forces θ ≡ 0 and no losses, and Raychaudhuri then gives σ = 0 and R_kk = 0.
* *Faces.* The Bao et al. face inequality Σβ|Δf_r| ≤ Σα|Δx_l| is tight face by face. Hence every face of every
  Fr W_l lies on some ∂V_r, and |∂V_r| = min_Σ(J_r), so each ∂V_r is a Σ-minimiser.
* *Disjointness of minimisers.* Minimisers of a laminar family on one slice do not cross (cut-and-paste) and touch
  only if equal (maximum principle). So their components are pairwise disjoint or equal.
* *Step 2.* The generator map P : c → ∪ n is continuous, injective and area-preserving. Since c is connected, P(c)
  lies in one component n. P(c) is open (invariance of domain) and closed (P is proper and anchors go to anchors),
  so P(c) = n.
* *Step 3.* This is the face-wise equality.
* *Step 4.* If c = n_c for all c, step 3 says Q(χ_n) = 0 for every component. ∎

**Remarks.**
* (E) requires a non-expanding, shear-free null sheet with T_kk = 0. This is the GHH light-cone mechanism. Where
  NEC is strict along the sheet, (E) is impossible, and SR holds.
* In vacuum, (E) needs two extremal cross-sections of one stationary null hypersurface with the same anchors. In
  the AdS Rindler cones the extremality condition is GHH's linear elliptic equation, and uniqueness for the
  Dirichlet problem excludes this. The general case is not proved.
* This upgrades the MMI corollary of CONE3D_GLOBAL Prop. S, which needed strict-NEC matter and a perturbation, to a
  direct rigidity statement that also covers vacuum, mod (E).

**Corollary R2 (RW vector excluded)** [proved mod (W) for (A, B, CD), (R)].
1. Suppose some NEC configuration had HRT vector v.
2. The MMI instance S(AB) + S(ACD) + S(BCD) ≥ S(A) + S(B) + S(CD) + S(ABCD) has v-value 6 − 6 = 0, so it is
   saturated. Its negative family {A, B, CD, ABCD} is laminar.
3. By Theorem R, Fr W_ACD is a union of whole negative Σ-minimiser components bounding a region with trace ACD.
4. Every such union contains the minimisers for A, C and D, or those for B, E and O.
   * Either way its area is 3, because S(x) = 1 for all six parties and S(CD) = S(C) + S(D).
   * This holds even if the CD-minimiser is a connected tie: the area is still 1 + 2.
5. But |Fr W_ACD| = S(ACD) = 2 < 3, a contradiction.

No uniqueness assumption is needed. CONE3D_MAXIMIN Theorem C needed (JM_d) for the non-laminar family
{AB, …, EA, O}; here Wall's standard laminar hypothesis suffices. In the language of the question, the
"geometric property v lacks" is rigidity of saturated MMI. v forces a non-CWM MMI saturation, namely the connected
triple surface, which no NEC geometry can carry.

## 6. The single missing lemma, and assessment

**Missing lemma (VA_d).**
* *Hypotheses.* (M, g) satisfies NEC and (R). σ is a spacelike boundary Cauchy slice. Finitely many
  nondegenerate HRT components.
* *Statement.* There are seams κ_{c,c′} ⊂ c ∩ J^±(c′), codimension-1 submanifolds of c, one for every linked
  pair, such that the coherent cell graph satisfies mincut(U) ≥ S(U) for all U.
* *Consequences.* VA_d implies the RT-cone statement for all n (Lemmas U and W). With a gap it also implies SR.
* *Evidence.* VA holds in every AdS3 and d = 3 strip configuration tested (exact LP).

**What VA_d requires that is new in d ≥ 3.**
1. Seams are curves on 2-surfaces. Around every static triple point, the seams κ_{c,c′} and κ_{c,c″} must cross
   compatibly on all three surfaces.
2. Cut weights are areas of piecewise surfaces with seams. There is no finite list of "Kalmanson" constraints:
   pants components make HRT data non-pairwise (CONE3D_FLOWS §1).
3. The pairwise ingredient BL is necessary but not sufficient, as §3–4 show.

Strips do not test points 1 and 2. They reduce to the 2+1 combinatorics.

**What is proved.**
* Lemma U and Lemma W.
* Prop. N, in exact computations, at d = 2 and in d = 3 strips, vacuum.
* Remark N3, analytic at first order.
* Theorem R and Corollary R2, mod (W), (R) and exception (E).
* The DMP-family classification (`crossfree.log`): in every 5-party facet and in every MMI facet, the positive
  family is also crossing. So no "dual DMP" (minimax) route exists either.

**Numerical only.**
* VA existence: 382/382 configurations.
* The chiral null-bridge identity.
* BL in strips.

**Not proved.** VA_d, BL, and the global d ≥ 3 cone.

**Honest assessment.**
* There is no global theorem.
* The route "graph from the spacetime" survives in a corrected form (coherent seams). It is supported by exact
  LPs but not proved, and the seams are not locally determined.
* The genuinely new and rigorous items are Prop. N (a clean negative result on the natural candidate), Theorem R
  and Corollary R2 (SR for DMP facets; RW excluded under Wall's MMI hypotheses), and the null-bridge
  interpretation of 2+1 positivity.
* No counterexample candidate emerged. Every cut-lemma failure coexists with CWM saturations and positive facet
  margins.

## Files

* `mincut.py`: Dinic max-flow.
* `ads3_label_graph.py`: naive label graph.
* `exact_n3.py` / `.log`: exact 3-party failure.
* `eps_check.py` / `.log`, `n3_scan.py` / `.log`: stability checks.
* `strips_n3.py` / `.log`: d = 3 failure.
* `facet_slack.py` / `.log`: facet values and CWM at the failing configurations.
* `ads3_virtual.py`, `virt_test.py` / `.log`, `virt_opt.py`: virtual seams, heuristic search.
* `ads3_lp.py` / `ads3_lp_seed*.log`, `lp_sanity.py`: exact VA LP.
* `strips_lp.py` / `strips_lp_seed*.log`: VA LP for strips.
* `ads3_perp.py` / `.log`: common-perpendicular seams.
* `null_bridge.py` / `.log`, `ads3_bridge5.py` / `.log`: null bridges and the chiral identity.
* `strips_bridge.py` / `.log`: bridges in d = 3.
* `crossfree.py` / `.log`: cross-freeness of facet families.
