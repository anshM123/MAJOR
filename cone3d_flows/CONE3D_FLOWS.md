# CONE3D_FLOWS: flows, covariant bit threads, and the HRT cone for d >= 3

Started 2026-11-28. All work is in this directory; nothing outside it was edited
and I made no commits (the parent session snapshots this directory). Primary sources were downloaded to the session
scratchpad and read in full text where quoted: Headrick-Hubeny 2208.10507
(HH), Cui-Hayden-He-Headrick-Stoica-Walter 1808.05234 (CHHHSW), Rota-Weinberg
1712.10004 (RW), Wall 1211.3494, Grado-White-Grimaldi-Headrick-Hubeny
2502.09894 (GGHH-minimax), Grimaldi-Headrick-Hubeny 2508.21823v4 (GHH-maj).

## 0. Verdict

1. **Flows give nothing beyond MMI covariantly, and the reason is now sharp.**
   A covariant max multiflow for the single parties exists (Prop. 2.1). It is a
   slice multiflow on a common maximin slice, so the CHHHSW proof of MMI goes
   through, but this only repackages Wall's proof. The 5-party inequalities
   would need a *locked* multiflow for a crossing family (Sec. 2.3). With a
   common witness this is impossible whenever two crossing HRT surfaces are
   timelike-related somewhere (Prop. 2.2), and that is the generic dynamical
   case. Even statically, locking in the continuum is an open problem
   (CHHHSW footnote 16). The flow route is closed unless a new property is
   found. Sec. 2.4 states exactly what such a property would have to be.
2. **New theorem (component robustness, Theorem A, Sec. 3).** Take any NEC
   configuration with a *common maximin slice* for all 2^n - 1 party unions,
   in any dimension. The main example is any moment of time symmetry, with
   static backgrounds included. Assume its HRT surfaces are nondegenerate.
   Then every spacetime in a neighbourhood has HRT entropies that are
   *exactly* min-cut vectors of one positive graph, which places them in the
   full RT cone. This holds for every n and every inequality, including facets
   not yet known, with no contraction maps and **no energy condition on the
   perturbation**. Phase transitions are included. The covariant corrections
   are arbitrary small reweightings of the connected components of the static
   RT surfaces. The graph is Bao et al.'s cell graph with reweighted faces.
3. **Consequences.**
   * The cone holds to all orders, and exactly, for small time-dependent
     deformations of any static or time-symmetric NEC background. Examples:
     small gravitational or scalar waves on AdS or on Schwarzschild-AdS,
     Kerr-AdS at small rotation, and smooth Vaidya at small mass. In each case
     the configuration is fixed and the amplitude is below a threshold that
     depends on the configuration.
   * At a time-symmetric point, *every* saturation of an RT inequality is of
     the robust "same surfaces" kind. This includes configurations sitting
     on a phase transition, which GHH-maj (footnote 8) left open as a possible
     loophole. Perturbative violations can therefore only start from saturating
     configurations with no common maximin slice. The light-cone (Markov)
     configurations of GHH-maj are exactly of this kind.
   * Reduction (Theorem B): on any connected class of configurations on which
     HRT varies continuously, the covariant cone holds if and only if every
     saturating configuration *without* a componentwise graph realization is
     locally robust.
4. **What is not proved.** The general d >= 3 statement. Theorem A is an
   openness statement: its threshold ε0 depends on the configuration and
   shrinks to zero at degenerate (fold) points. It also uses regularity
   hypotheses (H1-H4) of the same type as in Wall and in the strips note.
5. **PRL grade?** Not alone, in my judgement. Theorem A is clean, general and,
   as far as I can tell, new. A search of 2208.10507, 2502.09894, 2508.21823 and
   2602.04888 found no stability or openness theorem; GHH-maj states only the
   heuristic "same surfaces ⇒ robust". Its mathematics is soft, though: a
   gap argument plus unique continuation. It is a solid JHEP/CQG note, or one
   section of a combined paper with the 2+1 vacuum theorem and the strips and
   SO(2) results ("the covariant cone holds in every controlled regime").

## 1. Where each existing method fails for the 5-party (cyclic) inequality

Cyclic inequality (C5): S(ABC)+S(BCD)+S(CDE)+S(DEA)+S(EAB) >= S(AB)+S(BC)+S(CD)+S(DE)+S(EA)+S(ABCDE).

| Method | What it needs | Failure point for C5 covariantly |
|---|---|---|
| Contraction maps (Bao et al. 1505.07839) | All LHS minimizers on one slice Σ, cut-and-paste on Σ, and S(RHS) <= area of competitor on Σ | The last step needs Σ to be a maximin slice for *every* RHS region, because S_HRT(X) >= min_Σ, not <=. |
| Wall maximin (1211.3494, Thms 15, 17-19) | Common maximin slice for the RHS family; the LHS surfaces are null-projected onto it (area-decreasing, NEC) | Thm 17 supplies a common slice only for nested/disjoint (laminar) families. The RHS of C5 contains crossing pairs (AB,BC), ... RW prove that *no* conic combination of the known 5-party static inequalities outside the MMI cone has a laminar negative part ("directly maximin provable", RW eq. (5) and Sec. IV). |
| Kinematic space (Czech-Dong 1905.03787) | Geodesics fixed by endpoint pairs and a positive Crofton measure | 2+1 only. In d >= 3, HRT surfaces of disc unions can have >= 3 boundary components (pants), so pairwise endpoint data do not determine them. |
| Riemannian multiflows (CHHHSW) | Max multiflow for singletons (their Thm 1) proves MMI; C5 needs a multiflow *locking* the crossing family {AB,...,EA,O} | Even statically this is unproved in the continuum: "none of the inequalities beyond MMI follows from the known properties of flows and multiflows"; the network proof of C5 uses the Karzanov-Lomonosov locking theorem, which "does not appear to straightforwardly generalize to Riemannian geometries" (CHHHSW Sec. 7, footnote 16). |
| Covariant V/U flows (HH 2208.10507) | Max V-flow = HRT; a uniform V-flow definition for regions on a common boundary slice | HH Sec. 4.3: whether nesting or multiflows hold covariantly is unknown, and the authors "suspect that they do not". HH Sec. 6.3: crossing HRT surfaces that do not intersect "must be timelike-separated somewhere, which means they would violate the V-norm bound". |
| Minimax graph (GGHH-minimax) | Cooperating time-sheets | Conjecture 4.1; Sec. 4.3 gives scenarios where cooperation may fail. |
| Exposed regions (Zhao 2602.04888v2) | Nonempty exposed region for every pair of HRT surfaces | Assumed, not proved for any class (from our LITERATURE.md audit). |

## 2. Covariant multiflows

### 2.1 Definition and existence for singletons

Setting: parties A_1..A_n plus purifier on one boundary Cauchy slice, NEC, and
Wall's maximin hypotheses. Following HH's uniform V-flow definition (HH Sec.
4.3, Sec. 7.2 with ∂A replaced by the union of all entangling surfaces), a
**covariant multiflow** is a family of 1-forms V_ij = -V_ji with d*V_ij = 0,
no flux through D(A_k) for k ≠ i,j, and **one** witness φ with φ|_{Î±} = ±1/2
and φ = ±1/2 on J±(∪∂A_k), such that

  dφ ± Σ_{i<j} ξ_ij V_ij ∈ j+  for all ξ ∈ [-1,1]^{pairs}.        (2.1)

This is the Lorentzian form of Σ|v_ij| <= 1. Every combination Σξ_ij V_ij is
then a V-flow, so its flux through D(X) is at most S_HRT(X) (HH max-V-flow
theorem, eq. (7.7)).

**Proposition 2.1 (covariant max multiflow, singletons).** There is a
covariant multiflow such that V_i = Σ_j V_ij is a max V-flow for every A_i.

*Proof.* The family {A_1,...,A_n} is laminar (pairwise disjoint), so Wall Thm
17, iterated, gives a common maximin slice Σ containing every γ_HRT(A_i), with
each one minimal on Σ for A_i. Apply CHHHSW Thm 1 on (Σ, h) to get a
Riemannian max multiflow v_ij. Set V_ij = δ(x^0) v_ij in Gaussian normal
coordinates (HH eq. (4.4)) and let φ be the step function ±1/2 across Σ. Then
(2.1) holds pointwise because |Σξ v_ij| <= 1. The flux of V_i is
S_RT,Σ(A_i) = S_HRT(A_i). ∎

The CHHHSW argument (their eqs. (3.15)-(3.17)) then gives MMI. This *is* Wall's
proof, rewritten: Prop. 2.1 contributes nothing new.

### 2.2 No-go for covariant locking

**Proposition 2.2.** Let X, Y be crossing unions and assume HH's genericity
condition (6.6) on γ_HRT(Y). Suppose some point q ∈ γ_HRT(Y) lies in
I+(γ_HRT(X)) or in I-(γ_HRT(X)). Then no covariant multiflow (2.1) has both
V_X := Σ_{i∈X, j∉X} V_ij and V_Y max V-flows.

*Proof.* HH eq. (6.8): a max V-flow for X forces φ = ±1/2 on I±(γ_X). So φ is
constant on an open neighbourhood U of q, and dφ = 0 there. Then (2.1) gives
V_ij = 0 on U for every pair, because the diamond with vertices ±dφ
degenerates to a point. So V_Y vanishes near q ∈ γ_Y. By HH Sec. 6.2, the flux
of a max V-flow through H(Y) must be concentrated on γ_Y with full density.
Generator by generator, the flux through H(Y) is bounded by the transverse
area, so the generators through U contribute 0 and the total flux is
< area(γ_Y). This is a contradiction. ∎

The hypothesis of Prop. 2.2 is generic in time-dependent geometries. Crossing
regions have crossing homology regions. If γ_X and γ_Y are nowhere timelike
related they lie on a common achronal slice, and there they must cross
transversally unless components coincide. That is the static picture, where
the Riemannian obstruction to locking at transversal crossings applies (see
2.3). In d+1 dimensions two codimension-2 surfaces intersect generically in
dimension d-3, so for d = 3 at isolated points or not at all. Hence the
generic dynamical case is the timelike-related one.

### 2.3 What the 5-party proofs would need (static first)

On networks, C5 follows from the Karzanov-Lomonosov locking theorem: a family
of terminal sets with no three pairwise crossing members can be locked by one
multiflow. The C5 family {AB,BC,CD,DE,EA} (with O) has this property, since
non-adjacent pairs are disjoint. Statically in the continuum, the obvious
local obstruction at a transversal crossing of m(AB) and m(BC) is **not** an
obstruction. I checked the four-sector flux balance at the crossing seam: the
(A,C) commodity must cross both surfaces, and it can do so by circulating
around the seam (the unit angular field is divergence-free and normal to both
sheets). So continuum locking is neither proved nor refuted. A plausible
route is discretization: graph locking on isotropic graphs whose cut
functionals Γ-converge to area (Cauchy-Crofton neighbourhood systems), then a
weak-* limit, using the fact that the norm constraint and fluxes are closed
under weak-* limits. I did **not** carry this out; it is a static question in
any case.

### 2.4 The property a covariant flow proof would need

A covariant proof of C5 by flows needs a covariant multiflow that
simultaneously maximizes V_X for X ∈ {AB,BC,CD,DE,EA,O} and the singletons,
with *one* witness. Prop. 2.2 shows this fails generically. If each needed
combination is instead allowed its own witness, the "multiflow" becomes a
list of V-flows with prescribed fluxes. Its existence is then equivalent, by
LP duality, to the inequality itself, so no structural theorem remains.
Conclusion: **no covariant Freedman-Headrick-type multiflow theorem can carry
the 5-party proofs.** The flow framework is not the missing ingredient.

## 3. Main result: component robustness

### 3.1 Setting and hypotheses

(M, g_0) is asymptotically AdS_{d+1}, with parties X_1..X_n on a boundary
Cauchy slice σ, and 𝒰 is the set of all 2^n - 1 unions. HRT means the
minimal-area extremal surface obeying spacelike homology (no maximin is
assumed in the definition).

* **(H1) Common maximin slice.** There is a smooth Cauchy slice Σ* such that,
  for every X ∈ 𝒰, (i) min_{Σ*} area = S_HRT(X), and (ii) the minimal surfaces
  of X on (Σ*, h*) are exactly the HRT surfaces of X. Example: Σ* a moment of
  time symmetry (K = 0) in an NEC spacetime. Then minimal ⇒ extremal, and Wall
  Thm 15 (maximin = HRT) gives (i). (ii) holds under GGHH 2407.07165 Lemma B.1,
  or when the time reflection is an isometry and Lemma B.1's genericity holds.
* **(H2) Nondegeneracy.** Each X has finitely many HRT surfaces. Every
  connected component c of every one of them has an invertible normal Jacobi
  operator on the anchored function space (weighted Hölder spaces at
  conformal infinity, as in standard perturbative extremal-surface
  existence). On a time-symmetric slice the operator is block diagonal:
  spatial stability operator ⊕ temporal block. In a *static* background the
  temporal quadratic form is exactly Q(φ) = ∫_c N²|∇φ|² dA for coordinate-time
  displacement φ. This holds for *any* surface c in the static slice, since
  det(h - N² dφdφ) = det h (1 - N²|∇φ|²). It is positive definite for anchored
  components with N > 0, so only the spatial nondegeneracy is a real
  assumption there.
* **(H3) Continuity.** For metrics g near g_0 (C^k, with the same boundary
  data near the entangling edges), HRT surfaces of g subconverge smoothly,
  with multiplicity one, to HRT surfaces of g_0 as g → g_0.
* **(H4) Finite arrangement.** The union of all HRT surfaces of all X ∈ 𝒰 cuts
  Σ* into finitely many cells and faces. Example: pairwise transversal
  intersections in the interior together with standard asymptotics.

Areas are renormalized with edge counterterms exactly as in strips/THEOREM.md
(T1)-(T2). Every component anchored at an edge e carries the same local
divergence, so all statements are about S^ren + Σ_e C_e b_e for large C_e.

### 3.2 Theorem A

**Theorem A.** Under (H1)-(H4) there is a neighbourhood 𝒩 of g_0 such that for
every g ∈ 𝒩, with no energy condition imposed on g,

  S^ren_HRT[g](X) + Σ_e C_e b_e(X) = S_{G[g]}(X)  for all X ∈ 𝒰, all C_e >= a_e,

where G[g] is one finite graph with positive capacities. It is the cell graph
of Σ*, with the same combinatorics for every g ∈ 𝒩. Hence S_HRT[g] lies in the
RT cone for every number of parties. Every endpoint-balanced RT inequality
holds for S^ren itself.

*Proof.*
1. **Components and continuation.** Let 𝒞 be the finite set of distinct
   connected components of all HRT surfaces of all X ∈ 𝒰 (from H2). By H2 and
   the implicit function theorem, each c ∈ 𝒞 continues uniquely to an
   extremal surface c[g] with the same anchors. Put w_c[g] = area(c[g]),
   renormalized. A component shared by HRT surfaces of different regions has
   one continuation, by local uniqueness.
2. **Entropies are minima over continued candidates.** For Γ an HRT surface of
   X in g_0, write Γ = ∪c. Then Γ[g] = ∪ c[g] is extremal, homologous to X,
   and spacelike-admissible for g near g_0: its components are disjoint and
   O(g - g_0)-close to Σ*, so they lie on a nearby slice. Hence
   S_HRT[g](X) <= Σ_{c∈Γ} w_c[g]. Conversely, by H3 an HRT surface of X in g
   is close to some HRT surface Γ of g_0, and local uniqueness in the IFT
   forces it to equal Γ[g]. Therefore

     S_HRT[g](X) = min_{Γ ∈ HRT_0(X)} Σ_{c∈Γ} w_c[g]   (g ∈ 𝒩).     (3.1)

3. **Faces belong to unique components.** Two distinct components cannot
   share an open set. Both are minimal hypersurfaces of (Σ*, h*). The set
   where they coincide is open, and it is closed by unique continuation for
   the minimal-surface equation (the difference of two graphs solves a linear
   elliptic equation). So the two would be equal. Hence every face F of the
   arrangement lies in exactly one c(F) ∈ 𝒞.
4. **Graph.** Vertices are the cells of Σ* minus the arrangement. Cells
   touching the asymptotic boundary inside party P merge into a vertex P.
   Cells refine every homology region, so this is consistent. Edges are the
   faces, with capacity ω_F[g] = Area_0(F) + λ_F (w_{c(F)}[g] - Area_0(c(F))),
   where λ_F >= 0 and Σ_{F⊂c} λ_F = 1, supported on one interior face of c
   (if c has a single face, that face). Then Σ_{F⊂c} ω_F[g] = w_c[g], and
   ω_F[g] → Area_0(F) > 0, so the capacities are positive on 𝒩.
5. **Min cuts at g_0.** A cut C for X has weight equal to the area of
   ∂R_C ⊂ Σ*, which is homologous to X. So its weight is >= min_{Σ*} =
   S_0(X), with equality for HRT surfaces, since their homology regions are
   unions of cells. A cut of weight S_0(X) is an area minimizer on Σ*,
   hence regular. By H1(ii) it is an HRT surface. By step 3 each connected
   component of it contains a face of some c, hence equals c (unique
   continuation again). So the minimal cuts are *exactly* the HRT surfaces
   of X, each a union of whole components with multiplicity one.
6. **Gap.** H4 makes the set of cuts finite. Every non-minimal cut has weight
   >= S_0(X) + g_X with g_X > 0. Cuts with extra anchored sheets have extra
   divergent weight >= C_e and are excluded for large C_e. Shrink 𝒩 so that
   |ω[g] - ω[g_0]| total < g_X/2 for every X. Then
   S_{G[g]}(X) = min over minimal cuts = min_Γ Σ_{c∈Γ} w_c[g], which is
   (3.1). ∎

**Where each ingredient enters.** NEC enters only at g_0, through H1 (Wall
maximin). Nothing about g ∈ 𝒩 is used except (H3) and the IFT. No contraction
map, and no list of inequalities, is used. Bao et al.'s theorem that graph
vectors span exactly the RT cone finishes the argument.

### 3.3 Corollaries

**C1 (time-symmetric and static backgrounds).** Let g_0 be NEC with a moment of
time symmetry Σ0, with regions on ∂Σ0, and assume H2-H4 and Lemma B.1
genericity. Then any smooth family g_ε, with arbitrary time dependence and any
matter, obeys S_HRT[g_ε] ∈ RT cone for |ε| < ε0(config). For static g_0 only
the spatial nondegeneracy of the RT components needs checking.

**C2 (explicit second order; consistency with the first-variation lemma).** For
static g_0 = -N²dt² + h, in Gaussian/static coordinates,

  w_c(ε) = Area_{h_ε}(c_ε) + (ε²/2) ⟨Nθ1, 𝒥_c^{-1} Nθ1⟩_c + O(ε³),
  𝒥_c φ = -div_c(N² ∇_c φ),   θ1 = γ^{ab} K^{(1)}_ab |_c,

where h_ε is the induced metric of g_ε on Σ0 and c_ε its h_ε-minimal
continuation. Derivation: max over the time displacement φ of
ε∫Nθ1φ - ½∫N²|∇φ|² (the exact static area formula above); spatial-temporal
cross terms are O(ε³), because the Jacobi operator is block diagonal at K = 0
(Codazzi gives R_{abcu} = 0 and the twist is K_{an} = 0). Through O(ε) this is
the user's first-variation lemma (HRT = RT on the induced metric). The
covariant O(ε²) term is **additive over connected components** and
nonnegative. That is precisely why it can be absorbed into face weights.
Gauge check: for g_ε = pullback of g_0 by t → t + εT(x) (T = 0 at the
boundary), Nθ1|_c = -div_c(N²∇T) on minimal c. The optimum is φ = T, and the
gain (ε²/2)∫N²|∇T|² cancels the induced-metric loss -(ε²/2)∫N²|∇T|², as it
must. I verified this structurally, not by an independent numerical solve.

Note what the first-variation lemma alone gives: Q·S_HRT >= -O(ε²) at
saturated facets. C2 shows that the O(ε²) covariant term cancels in every
saturated facet. Theorem A shows that the cancellation is exact to all orders
for small ε.

**C3 (GHH-maj footnote 8).** At a time-symmetric (or common-maximin-slice)
nondegenerate configuration, every saturation of every RT inequality is
robust, including configurations exactly at phase transitions. GHH-maj's
"type 2" saturations (different surfaces with equal total area) are the ones
that can seed violations. Even if such equal-area coincidences occur at these
points (ties), no small perturbation breaks them, because (3.1) is a graph
min-cut formula. Their light-cone configurations have a null common "slice",
where the induced metric degenerates and step 5 fails. This is consistent:
those are exactly the points where NEC becomes decisive (their Sec. 4.3).

**C4 (laminar configurations, exact).** Suppose all HRT surfaces of all
X ∈ 𝒰 are unions of components from a finite set that is pairwise disjoint and
mutually spacelike. Then S_HRT is exactly a graph vector, with no smallness
needed. Take the cell graph of a Cauchy slice through all components (an
acausal union extends to a Cauchy slice). Every cut is a union of extremal
components homologous to X, so its weight is >= S_HRT(X) *by the definition
of HRT* (min over extremal surfaces), and HRT surfaces are cuts. This is the
rigorous form of GHH-maj's "type 1" saturation, and I consider it folklore.
Together with Theorem A it covers neighbourhoods of laminar points too.

### 3.4 Theorem B (reduction)

Call a configuration p **CGR** (componentwise graph realizable) if steps 1-6
can be run at p: finitely many nondegenerate HRT surfaces and a positive graph
whose minimal cuts are exactly the HRT surfaces as unions of whole
components, with each edge in one component. Theorem A shows that CGR points
are interior points of {S ∈ cone}. Common-maximin-slice points and laminar
points are CGR.

**Theorem B.** Let 𝒦 be a path-connected class of configurations on which
S_HRT is continuous and which contains a time-symmetric point. Then
S_HRT(𝒦) ⊂ RT cone if and only if every p ∈ 𝒦 that is not CGR and has
S_HRT(p) on the boundary of the cone has a neighbourhood whose vectors lie in
the cone.

*Proof.* {p: S(p) ∈ cone} is closed (by continuity) and open (at interior
vectors trivially, at CGR points by Theorem A, at the remaining boundary
points by assumption). Connectedness finishes the argument; the converse is
trivial. ∎

So the d >= 3 problem is *equivalent* to local robustness at non-CGR
saturating configurations: configurations without a common maximin slice
whose HRT components cross. This is sharper than "find a covariant
multiflow". The continuity of S_HRT is itself an assumption (H3 globally).

## 4. Tests

### 4.1 Numerical check of the combinatorial core (component_robustness.py)

Arena: vacuum AdS3 disc, 6-10 boundary points, arcs labelled A..E,O. S(X) is
the minimum over non-crossing geodesic matchings, and all 372 five-party facets
are evaluated. Components are chords. Run: `python3 -I component_robustness.py`;
output in `component_robustness_run1.txt`. 300 random and 300 regular-polygon
configurations, 4 random directions each. Regular polygons produce exact
ties (565 tied regions, i.e. configurations *at* phase transitions).

| quantity | random | regular (ties) |
|---|---|---|
| saturated facet instances at η=0 | 45864 | 46639 |
| min directional derivative on saturated facets (theorem: >= 0) | -1.1e-15 | -8.9e-16 |
| min margin/η, componentwise η = 1e-6, 1e-4, full recomputation | -5.7e-8 (round-off: margin -5.7e-14) | -4.3e-8 |
| control (a): region-wise noise, min margin/η | **-15.4** | **-18.6** |
| control (b): componentwise η = 3 | **-26.4** | **-24.0** |
| adversarial hill-climb on the derivative (46 configs) | -2.8e-15 | |

Componentwise perturbations never leave the cone, even at ties and on
saturated facets. Region-wise perturbations violate at linear order
(control (a)), so the test has teeth. Large componentwise perturbations also
violate (control (b)), which shows that the gap/smallness hypothesis is
essential. The test checks the logic of steps 4-6 and (3.1), not the d >= 3
geometry (H1-H4).

### 4.2 Consistency with the other notes

* **2+1 vacuum theorem (prl_hrt/supplement.tex).** That result is global for
  vacuum 2+1 dimensions; Theorem A is local but allows matter and any d. No
  conflict. In the AdS3 test, Theorem A's prediction reproduces the known
  fact that small chord-length deformations keep matching vectors in the cone.
* **SO(2) result (search4d/SEARCH4D.md) and strips theorem (strips/THEOREM.md).**
  These are global in their symmetry sectors and use non-component graphs
  (Kalmanson/split decompositions, CMI weights). Theorem A covers the
  non-symmetric neighbourhoods of time-symmetric points, which is exactly the
  "pants" sector SEARCH4D §5 says needs a 2D Lorentzian solver. Near a
  time-symmetric slice no solver is needed: violations are excluded for
  every generic configuration at small amplitude. SEARCH4D's "no violation
  in Vaidya-AdS4" numerics are consistent with C1 at early times.
* **First-variation lemma.** Recovered at O(ε) and strengthened (C2, Theorem A).
* **NEC-violating SSA failures** (Callan-He-Headrick, Caginalp 1905.00544) occur
  at finite amplitude, or from null-separated configurations. Theorem A
  requires NEC only at g_0, so it predicts no failure at small amplitude
  near generic time-symmetric points. That is consistent: those failures need
  CMI small compared with the amplitude.

### 4.3 Attempts to break Theorem A

* *A minimal cut that is not a union of components?* Excluded by unique
  continuation (step 5). This needs (Σ*, h*) at least C^{1,1} and d <= 7 for
  regularity of minimizers. For d >= 8 the singular set has codimension >= 7,
  and unique continuation still applies on the connected regular part. I
  have not checked the details.
* *An HRT surface of g ∈ 𝒩 far from Σ*?* Excluded by H3 plus H1(ii). This is
  where genuine dynamics could intrude (an extremal surface of g_0 off Σ* with
  area S_0). Lemma B.1 of 2407.07165 removes it under its genericity
  assumption.
* *Degenerate Jacobi operator* (fold points, continuous families as in the
  2407.07165 product-metric example). Not covered: ε0 → 0 there.
* *Components crossing a bifurcation surface* (two-sided static black holes).
  The temporal block is not given by the static formula where N = 0, so its
  nondegeneracy must be assumed (H2).
* *Moving entangling edges.* The divergences change, but locally and equally
  for all components at the same edge, so they are absorbed into C_e b_e. The
  statement above fixes the edges for simplicity.

## 5. Status summary

* **Proved here (modulo H1-H4 and the standard IFT/compactness inputs):**
  Theorem A, C1-C4, Theorem B; Prop. 2.1 (trivial); Prop. 2.2 (uses HH Sec. 6.2).
* **Conditional:** the full d >= 3 covariant cone ⇔ local robustness at non-CGR
  saturating configurations (Theorem B).
* **Fails / closed:** covariant multiflow proofs of 5-party inequalities with a
  common witness (Prop. 2.2). Separate witnesses reduce to a tautology (2.4).
* **Open and worth doing:** continuum (static) locking for 3-cross-free
  families via discretization (2.3). A CGR-type structure at light-cone
  configurations (a null-slice version of steps 3-5) would combine with the
  GHH-maj majorization results.

## Files

* `CONE3D_FLOWS.md`: this note.
* `component_robustness.py`: AdS3 combinatorial test of Theorem A (steps 4-6).
* `component_robustness_run1.txt`: its output.
