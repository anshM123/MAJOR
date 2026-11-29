# Sharpening the static genus cost of the four-boundary star E_H

Working notes. All scripts are in this folder. `python3 verify_all.py` re-checks every number below in about three minutes.
Context: `../wormhole_topology_gap_v2.pdf`, Theorem 1, Section 2, Methods D and J.

Labels used throughout:
- **[proved]**: a complete argument is given here, possibly using results the manuscript already proves.
- **[computer-assisted]**: an explicit surface, and a *complete* enumeration of all curves below the cutoff. The cutoff is rigorous, but the arithmetic is floating point. Each such margin exceeds rounding error by many orders of magnitude.
- **[numerical]**: evidence from optimisation, not a proof. In particular, nothing here proves global optimality.

---------------------------------------------------------------------------------------------------

## 0. Summary

| quantity | manuscript | now | status |
|---|---|---|---|
| genus-0 threshold | H_c = 2.457283307908998 (via Palesi) | the same number, re-derived with no systole theorem: root of H = 6 arsinh(½ tanh(H/2)) | [proved] |
| genus 1 excluded for | H ≥ 6.259194417799497 | **H > 5.740130407755090** | [proved] |
| genus 1 realised for | H ≤ 2H_c = 4.914566615817996 | **H ≤ 5.03** (certified surface); in fact **H ≤ H_1\* = 5.0380683317026598…** | [computer-assisted] / [numerical: tight vertex] |
| exact genus-1 threshold H_1 | open in (4.9146, 6.2592) | **H_1 = 5.03806833170266** (best of more than 400 local searches; nothing higher found) | [numerical] |
| is 2H_c sharp for genus one? | — | **no**: H_1 − 2H_c ≥ 0.115 (certified), 0.1235 numerically | [computer-assisted] |
| genus 2 excluded for | H ≥ 9.42325 | **H > 8.65902** | [proved] |
| genus 2 realised up to | 3H_c = 7.37185 | **H_2 ≥ 7.527** (certified); best found **H_2\* = 7.5371784386** (§5) | [computer-assisted] / [numerical] |
| lower slope, liminf g_min/H | 1/π = 0.318310 | **1/(6 ln φ) = 0.346348** (φ = golden ratio) | [proved] |
| upper slope, limsup g_min/H | 1/H_c = 0.406953 | **2/H_1\* = 0.396978** | [computer-assisted, up to the 3·10⁻⁴ gap between 5.03 and H_1\*] |
| g_min(6) | 1 or 2 | **2** | [proved] |
| g_min(10) | 3 or 4 | **3** | [computer-assisted] |
| g_min(100) | 31 … 40 | **34 … 39** | lower [proved], upper [computer-assisted] |

The new ingredient on the obstruction side is a sharp **cut-locus capacity inequality** (§2). It replaces the collar-area count of Theorem 11. It is exact for regular right-angled hexagons, so at genus zero it reproduces Palesi's threshold exactly. On the construction side, the genus-1 optimum is **not** a cover of the tetrahedral surface, and it has little symmetry.

---------------------------------------------------------------------------------------------------

## 1. Method: hexagon coordinates and exhaustive curve enumeration (`hexsurf.py`, `walks.c`)

**Coordinates.** Fix an ideal triangulation of the surface with its four boundary circles collapsed to four vertices. In any convex-cocompact hyperbolic metric, the orthogeodesic arcs in the edge classes cut the convex core into right-angled hexagons. Their lengths a_e > 0 are global coordinates on Teichmüller space with free boundary lengths: 12 for genus 1 and 18 for genus 2, and *every* positive vector is a surface. The default chart is the N-fold cyclic cover of the tetrahedron (genus N−1), with every vertex monodromy a generator. Other charts are obtained by flips (`triangulations.py`).

**Curves.** A non-peripheral closed geodesic is a cyclic left/right word in the triangles it crosses. Passing a hexagon from arc side b to arc side c costs at least the boundary side between them (their common perpendicular). So

  length ≥ Σ (corner boundary sides passed),

and this bound is additive along prefixes. A depth-first search with this bound lists **all** closed geodesics of length ≤ L. Simple and non-simple geodesics are both listed, so no word-length cutoff and no simplicity test is involved. Holonomies are products of explicit SL(2,R) hexagon transition matrices.

**Cuts.** For an embedded multicurve, being the frontier of a homology region for a set U of complete boundaries is a Z/2 homology condition: its arc-crossing parities must equal those of ∂U. A union of closed geodesics with the right Z/2 class is never shorter than E(U), because resolving its crossings and taking the level set {u ≥ 1} gives a region. Hence

  E(U) = shortest path from 0 to [∂U] in the 2^(2g+3) Z/2 classes, with weight of class c = shortest closed geodesic in class c,

which is exact once L exceeds the value. With all boundary lengths equal to H, E_H is realised iff every *internal* Z/2 cycle in a singleton class has length ≥ H and every internal cycle in a pair class has length ≥ 2H. Cycles that contain a peripheral component are automatically fine.

**Validation of the engine** (all in `verify_all.py`):
- The tetrahedral surface reproduces Palesi's σ(h) to 10⁻¹⁰.
- The regular N-fold covers have thresholds exactly H_c, 2H_c, 3H_c, to 10⁻¹².
- A pure-Python enumerator and the C enumerator agree.
- Basmajian's identity ℓ(∂X) = Σ_orthogeodesics 2 log coth(ℓ/2) converges to the boundary length at the genus-1 optimum (partial sum 10.0161 vs 10.0761, with the tail shrinking geometrically).
- Lengths on the optimal surface are recomputed in 40-digit mpmath (`mpsurf.py`).

---------------------------------------------------------------------------------------------------

## 2. The cut-locus capacity inequality  [proved]

**Theorem A.** Let C be a compact orientable hyperbolic surface with nonempty geodesic boundary in which every orthogeodesic has length ≥ 2r. Then

  ℓ(∂C) ≤ 12 |χ(C)| arsinh( 1 / (2 sinh r) ).

Equality holds iff the dual of the boundary cut locus decomposes C into regular right-angled hexagons with alternate sides 2r.

*Proof.*
1. **Area in Fermi coordinates.** Use Fermi coordinates (s,t) from ∂C, with metric dt² + cosh²t ds². With curvature −1 and geodesic boundary there are no focal points. Let ρ(s) be the cut distance. The normal exponential map is a diffeomorphism from {0 ≤ t < ρ(s)} onto C minus the cut locus Σ. Hence area(C) = ∫_{∂C} sinh ρ(s) ds.
2. **ρ ≥ r.** At a minimum of ρ, the two minimising segments to the cut point are opposite. Together they form an orthogeodesic of length 2 min ρ.
3. **Σ is a finite geodesic graph.** In the universal cover, each edge of Σ consists of points equidistant from exactly two boundary lifts L, L′. It lies on their bisector, which is the geodesic perpendicular to the common perpendicular at its midpoint. Vertices have degree ≥ 3, and C retracts onto Σ, so χ(Σ) = χ(C) and E ≤ 3|χ(C)|.
4. **Stretches.** Nearest-point projection takes each side of each edge onto an interval ("stretch") of ∂C. Up to finitely many points, ∂C is the disjoint union of at most 2E ≤ 6|χ| stretches. On a stretch, the Lambert-quadrilateral relation gives tanh ρ(s) = tanh r_e · cosh(s − c_e), where c_e is the foot of the common perpendicular.
5. **Minimal area of one stretch.** Put f(u) = sinh artanh(tanh r cosh u). It is even and increasing in |u|, and ∫₀^x f = arcsin(sinh x sinh r). Suppose c_e lies in the stretch. Then r_e = ρ(c_e) ≥ r, and centring minimises ∫ f. Suppose instead c_e lies outside, at distance u₀ from the nearest end. Then tanh ρ(end+v) ≥ tanh r · cosh(u₀+v)/cosh u₀ ≥ tanh r · cosh v, and uniform measure on [0,λ] dominates the distribution of |v−λ/2|. Either way, a stretch of length λ has area at least G(λ) = 2 arcsin(sinh(λ/2) sinh r).
6. **Convexity.** G is convex and G(0) = 0, so n ↦ n·G(T/n) is non-increasing. Therefore 2π|χ| = area ≥ Σ G(λ_k) ≥ 6|χ| · G(T/(6|χ|)). Hence G(T/(6|χ|)) ≤ π/3, that is, sinh(T/(12|χ|)) · sinh r ≤ ½.

Equality forces a trivalent Σ and equal, centred stretches with r_e = r, which is the regular hexagon tiling. ∎

Steps 1, 2, 3 and 5 were also checked numerically (`check_capacity.py`):
- the Fermi profile formula to 10⁻¹⁵;
- the integral identity;
- a random search for the minimal stretch area, which never falls below G;
- the inequality on 50 random genus-0 and genus-1 hexagon surfaces, with maximum ratio 0.86;
- equality to 10⁻¹² on the regular surfaces.

This is a sharp "boundary length versus orthosystole" inequality. It is in the spirit of Bavard's extremal-collar results and Basmajian's identity. I have not checked whether exactly this statement is in the literature; a literature check is needed before claiming priority.

**Theorem B (replaces Theorem 11).** Take the hypotheses of Theorem 11: static, genus g, n ≥ 4 funnel ends, E(i) = h_i, E(ij) = h_i + h_j, T = Σ h_i, M = max h_i. Then

  T ≤ 12 (2g − 2 + n) · arsinh( ½ tanh(M/2) ).

*Proof.* Apply Theorem A to the residual region C of the manuscript's proof (Methods J). It satisfies ℓ(∂C) = T and |χ(C)| ≤ 2g−2+n. Eqs. (63)–(68) of the manuscript show that the first collision, which is the shortest orthogeodesic of C, has half-length ≥ r_M, where sinh r_M = coth(M/2). So 1/(2 sinh r) ≤ ½ tanh(M/2). ∎

For the star (n = 4, T = 4H, M = H):

  **H ≤ 6 (g+1) arsinh( ½ tanh(H/2) )**,  equivalently  **g_min^static(E_H) ≥ ⌈ H / (6 arsinh(½ tanh(H/2))) ⌉ − 1.**

Consequences:
- **Genus 0.** The bound reads H ≤ H_c, with H_c the root of H = 6 arsinh(½ tanh(H/2)). This is *exactly* the manuscript's H_c. Writing c = cosh(H/6), the identity sinh(H/6) = ½ tanh(H/2) and the cubic (32) share the factor 8c³ − 4c² − 6c + 1, and the two values agree to 30 digits. The tetrahedral surface at H_c is the equality case: all six arcs equal d₀(H_c) = 2 arsinh coth(H_c/2) = 2.0157477…, which is the a = 2.0157 of the threshold. So Theorem 2's genus-0 exclusion follows without Palesi's systole theorem. Palesi is still needed for σ(H) at H > H_c.
- **Genus 1.** H ≤ 5.740130407755090. The old bound was 6.259194417799497. Equality would require a regular-hexagon surface on a 4-vertex torus triangulation with all degrees 6. A flip-graph search finds all 669 combinatorial types; exactly three are 6-regular, and at the bound their margins are −0.97, −1.60 and −6.23. So H_1 < 5.74013 strictly [computer-assisted].
- **Further thresholds.** g = 2: H ≤ 8.659019065930. g = 3: 11.548876720813. g = 4: 14.436340329203. g = 5: 17.323624737667. The old values are 9.4233, 12.5663, 15.7080 and 18.8496.
- **Asymptotics.** g_min + 1 ≥ H / (6 ln φ), since arsinh ½ = ln φ. Hence **liminf g_min/H ≥ 1/(6 ln φ) = 0.346347820205838**, versus 1/π = 0.318310. For n ends: g ≥ nH/(24 arsinh(½ tanh(H/2))) − (n−2)/2.
- **Exterior horizons are minimal (WLOG).** If some singleton minimum is not peripheral, its region has area ≥ 2π, so |χ(C)| ≤ 2g+1. Then H ≤ 3(2g+1) arsinh(½ tanh(H/2)), which is H ≤ 4.2132 at genus 1 and H ≤ 7.2082 at genus 2. So in the windows studied below, every realisation has all four exterior horizons of length exactly H. Optimising with h_i = H loses nothing.

---------------------------------------------------------------------------------------------------

## 3. The genus-one window

### 3.1 Optimisation (`opt_g1.py`, `opt_gen.py`, `ms_g1b.py`, `chart_check.py`, `bh.py`)
The problem: maximise H over the 12 arc lengths, subject to h_1 = … = h_4 = H, internal singleton cuts ≥ H and internal pair cuts ≥ 2H. Minimal cuts have at most two components in genus 1, since g = g_W + g_W′ + k − 1.

The solver is an active-set SLSQP. All curves within δ of active are taken as constraints. Every outer step ends with a complete re-enumeration, and new short curves are added to the set.

Search effort:
- 156 random starts in the cover chart, from both perturbed-symmetric and wide log-uniform starts;
- 17 starts in other triangulation charts, with degree sequences (4,5,7,8) and others;
- 150 basin-hopping steps from the optimum.

Local optima found: 4.6837, 4.7620, 4.8017, 4.8158, 4.8251, 4.8373, 4.8469, 4.9434, 4.9913, 5.0125 and **5.0380683317**. The last was found by 79 of 156 starts, by starts in every chart tried, and by every basin hop. No feasible point above it was found; the one result reported at 5.0380683321 has margin −9·10⁻¹⁰.

### 3.2 The optimal surface  (`g1_opt.json`, `polish.py`, `analyze.py`, `spectrum.py`, `symmetry.py`)
The active set has 9 constraints in 9 free dimensions, so the optimum is an isolated vertex. Newton's method on the square system, in 40 digits (residual 5·10⁻⁴⁰), gives

  **H_1\* = 5.038068331702659806550957…**

The 12 arcs (cover chart):
- six equal **d₀(H) = 2 arsinh coth(H/2) = 1.78115273098290**. For these, the single-arc pants surgery gives a separating pair curve of length exactly 2H;
- 2.23916018542 ×2, 2.28170491832 ×2, 2.34202487496 and 2.24191325676.

The nine active cuts are:
- six separating curves of length 2H, two for each pair partition;
- one two-component non-separating cut per partition, with lengths (5.038068 + 5.038068), (5.044601 + 5.031536) and (4.667248 + 5.408889).

Internal singleton cuts are far from active: 10.392 and 10.522, against H = 5.038.

The systole is 4.667, so it is a non-separating curve shorter than H. The only arc-preserving symmetry in this chart is an involution swapping the boundaries 1↔4 and 2↔3. The length spectrum has multiplicities 1–2. So the optimum is **not** highly symmetric and **not** a cover. That is the opposite of genus 0, where the tetrahedral surface is optimal.

### 3.3 Certificates and the realisable set  (`fixedH.py`, `g1_fixedH.json`)
At fixed H, maximise the uniform margin t, where the internal cuts must be ≥ H + t and ≥ 2H + t:

| H | 2.5 | 3.0 | 3.5 | 4.0 | 4.3 | 4.6 | 4.8 | 4.9 | 4.95 | 5.0 | 5.03 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| max margin | 3.295 | 2.551 | 1.850 | 1.191 | 0.826 | 0.478 | 0.256 | 0.147 | 0.094 | 0.0403 | 0.00853 |

The H = 5.0 and H = 5.03 surfaces are stored in `g1_fixedH.json`. Both enumerators re-verify them, so **H_1 ≥ 5.03** is computer-assisted with a margin of 8.5·10⁻³. The margins decrease monotonically, which indicates that the genus-1 realisable set is the whole interval (0, H_1\*].

### 3.4 Answer to goal 1
- **Window.** H_1 ∈ [5.03, 5.74013) is rigorous up to floating-point certification. The numerical value is **H_1 = 5.0380683317027 ± 10⁻¹⁰**. That error bar is for the located vertex, whose 25 digits are known; global optimality is evidence only.
- **2H_c is not sharp.** It is the threshold only of the double-cover family. Lemma 7 gives E_cover = 2E_base for every double cover of a four-holed sphere, so that family is capped at 2H_c. It is also the best regular-hexagon tiling in genus 1: the three 6-regular triangulations have regular thresholds 4.9146 (= 2H_c, the cover), 4.3971 and 2.0243 (`regular_thresholds.py`).
- **The window (H_1\*, 5.7401).** Numerically, genus two is needed there. A proof would need either a global optimality certificate or an obstruction sharper than Theorem B in genus 1. Theorem B is not attained in genus 1, which is why a gap of about 0.70 remains.

---------------------------------------------------------------------------------------------------

## 4. Asymptotic slope

**Constructions.**
- Let X be any genus-g seed realising E_h. A cyclic N-fold cover whose boundary monodromies are all generators has genus N(g+1)−1, and by Lemma 7 it realises E_{Nh}.
- So the slope is limsup g/H ≤ min_g (g+1)/H_g. The values are 1/H_c = 0.406953 (g = 0), **2/H_1\* = 0.396978** (g = 1), and 3/H_2 ≤ 0.39803 at the genus-2 value found so far.
- Changing the base group or using a non-cyclic cover does not change this slope.
- Explicit bound: g_min(H) ≤ min{ ⌈H/H_c⌉ − 1, 2⌈H/H_1\*⌉ − 1 }. This uses genus-1 realisations at H/N ∈ [H_1\*/2, H_1\*], which §3.3 certifies down to 2.5 (and the double-cover family covers H ≤ 2H_c).

**"Regular tilings" and "gluing optimal pants blocks".**
- Regular right-angled-hexagon surfaces are exactly the equality cases of Theorem A, but they fail the cut conditions. Arcs joining the same two boundaries are only about 0.96 apart along the boundary, and multi-arc surgeries then undercut 2H. Fully symmetric surfaces are therefore not the route to the lower constant.
- Gluing pants blocks of type (H, H, 2H) is the single-arc surgery family. In the optimum only half the arcs sit at d₀.

**Per-handle efficiency H_g/(g+1).** The values are 2.457 (g = 0), 2.519 (g = 1) and ≥ 2.512 (g = 2, best found). The ceiling from Theorem B is 6 ln φ = 2.887.

**Answer to goal 2.**
- **1/π is not the slope** [proved]: liminf ≥ 0.346348.
- **1/H_c is not the slope** [computer-assisted]: limsup ≤ 0.39698.
- The true constant lies in **[0.34635, 0.39698]**. That interval is about 0.012 from 1/H_c and about 0.028 from 1/π. The constructions found so far saturate near 0.397, which is closer to 1/H_c. Whether larger genus does better is open.

**Possible further improvement of the lower bound.** Theorem A uses only single-arc (pants) surgeries. Regular hexagons fail for g ≥ 1 because of two-arc surgeries, as in the cover counterexample. A quantitative two-arc version of step 5 would raise the constant, but I have not done it.

---------------------------------------------------------------------------------------------------

## 5. Genus two  (`opt_gen.py`, `g2_near.py`, `bh.py`, `polish_g2.py`, `g2_opt.json`)
The chart is the 3-fold tetrahedral cover: 18 arcs, kmax = 3 components per cut, and the run includes the regular 3H_c check.
- **Validation.** The regular 3-fold cover has threshold exactly 3H_c = 7.371849923727.
- **Search.** There were 138 local searches: perturbations of the cover at scales 0.08 and 0.25, plus wide log-uniform starts. Two basin-hopping chains added about 150 hops. The landscape is far more rugged than in genus 1: local optima spread over 7.20–7.537. The best value was reached independently by several searches, and basin hopping plateaued there for more than 100 hops.
- **Best surface** (`g2_opt.json`, polished by Newton in 30 digits; the active set is square, 15 constraints in 15 free dimensions):

  **H_2\* = 7.537178438609539070288898…**

  - Arcs: six at d₀(H) = 1.764255, then 2.035918 ×4, 2.270775 ×4, 1.922177 ×2 and 2.427043 ×2.
  - Active cuts: separating curves of length 2H; two-component cuts (7.5372 + 7.5372) and (10.3251 + 4.7492); and a three-component cut (5.4452 + 4.8799 + 4.7492).
  - Internal singleton cuts are 13.16, against H = 7.537.
  - The chart symmetry is again a single involution.
- **Certificate.** At H = 7.5272 the fixed-H maximal margin is 0.0103, so **H_2 ≥ 7.527** [computer-assisted]. H_2\* itself is a tight vertex [numerical].
- **Upper bound.** H_2 ≤ 8.659019065930 [proved, Theorem B].
- **Per handle.** The efficiency is H_2\*/3 = 2.5124, slightly *below* genus 1 (2.5190). Cyclic covers of the genus-2 seed give slope 3/H_2\* = 0.398027, which does not improve on the genus-1 covers (0.396978).
- **Confidence.** Lower than for genus 1. The 18-dimensional landscape is rugged, so H_2\* should be read as a lower bound on H_2 that is probably close.

---------------------------------------------------------------------------------------------------

## 6. What changes in Theorem 1 and Fig. 1

**Theorem 1 / Corollary 12, lower bound.** Replace ⌊H coth(H/2)/π⌋ by

  ⌈ H / (6 arsinh(½ tanh(H/2))) ⌉ − 1   (≥ old bound for every H; asymptotically H/(6 ln φ) = 0.3463 H).

Replace the capacity inequality (59)/(61) by Theorem B. The new proof needs only the area formula in Fermi coordinates and the convexity step (§2) on top of Methods J. It no longer needs Parlier's collar packing.

**Upper bound.** One may add 2⌈H/H_1\*⌉ − 1 (computer-assisted, with an explicit genus-1 seed). Alternatively, keep ⌈H/H_c⌉ − 1 as the purely analytic statement and mention the genus-1 seed as a remark.

**Text after Corollary 12, and Eq. (70).**
- "Genus one excluded for H ≥ 6.2592…" becomes "for **H > 5.74013**". The equation defining the bound is H = 12 arsinh(½ tanh(H/2)).
- "Genus one exists for H_c < H ≤ 2H_c" becomes "≤ 5.03 (certified) and ≤ 5.0380683317 (numerical optimum)".
- The window becomes (5.03806833, 5.74013), numerically empty.
- The new lower bound gives exact values g_min(6) = 2 [proved] and g_min(10) = 3 [computer-assisted]. It also gives g_min(100) ∈ [34, 39], where the manuscript has "between thirty-one and forty".

**Theorem 2.** The genus-zero exclusion now also follows from Theorem B. That gives an elementary proof, with an equality case, whose equation is H = 6 arsinh(½ tanh(H/2)).

**Fig. 1(a).**
- The lower staircase rises to ⌈H/(6 arsinh(½ tanh(H/2)))⌉ − 1, so the band narrows from slopes (1/π, 1/H_c) to (0.3463, 0.3970).
- The upper staircase may use min(⌈H/H_c⌉−1, 2⌈H/H_1\*⌉−1).
- Values (old → new): H = 20: [6,8] → [6,7]; H = 50: [15,20] → [17,19]; H = 100: [31,40] → [34,39].

**Fig. 1(b).**
- The vertical "Genus one excluded H ≥ 6.25919" line moves to **5.74013**.
- The genus-1 step extends from 2H_c to **5.038** (H_1\*).
- The "1 or 2" box shrinks from (4.915, 6.259) to (5.038, 5.740), and numerics indicate genus 2 throughout it.
- The genus-2/3 transition: genus 2 is excluded above **8.659** (was 9.423), genus 2 is realised up to at least 7.537 (numerical), and 3H_c = 7.372 is the rigorous cover value.

---------------------------------------------------------------------------------------------------

## 7. Files
| file | role |
|---|---|
| `hexsurf.py`, `walks.c` (→ `libwalks.so`) | hexagon-coordinate surfaces; exhaustive geodesic enumeration (Python and C); Z/2 cut values; orthogeodesics; Basmajian partial sums |
| `mpsurf.py` | 40-digit version for polishing and re-checks |
| `triangulations.py` | flips, isomorphism classes; all 669 four-vertex genus-1 types |
| `opt_g1.py`, `opt_gen.py`, `ms_g1b.py`, `chart_check.py`, `bh.py`, `g2_near.py`, `g2_chart.py` | optimisers and multistart drivers (logs `*.log`) |
| `polish.py`, `polish_g2.py` | Newton on the active system |
| `fixedH.py` | fixed-H margin maximisation (certificates) |
| `regular_test.py`, `regular_thresholds.py` | equality cases / regular tilings |
| `check_capacity.py` | lemma checks for Theorem A |
| `verify_all.py` | one-shot independent re-verification of every reported number |
| `g1_opt.json`, `g1_fixedH.json`, `g2_opt.json` | surfaces (arc lengths in the tetrahedral-cover chart) |

Rebuild the C library with: `gcc -O3 -shared -fPIC -o libwalks.so walks.c -lm`.
