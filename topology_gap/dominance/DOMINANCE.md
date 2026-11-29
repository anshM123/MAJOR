# Seed dominance for the tetrahedral four-holed-sphere wormhole: audit

Scope: we check the individual-saddle dominance theorem for the Fuchsian seed M_*. We also
check the user's multitwist obstruction to summability, and list what remains on the
gravitational contour. We do not give a summability proof (the user is writing it); §3 only
lists its inputs.

Scripts (run with `python3`):
- `seed_geometry.py` (log in `seed_geometry.log`): hexagon geometry, the cuff formula, the
  funnel modulus, band widths, extremal-length bounds on the doubled seams, and the
  s-threshold as a function of C_3.
- `twist_family.py` (log in `twist_family.log`): the homology of the horizon-multitwist
  family.

Source: Giovannini, arXiv:2507.19291v2 (PDF dated "v0, November 5, 2025"), read from the
saved PDF as data. pdftotext drops the absolute-value bars in some displays. We checked them
against a rendering of p. 37: Thm 4.16 and Cor 4.14 are two-sided.

---------------------------------------------------------------------------------------------

## 1. Exact statements from 2507.19291v2

**Definition 4.1.** Ṽ_R(X) = V_R(X) + max_{m∈Γ^comp(∂M)} L(X,m), where
L(X,m) = π³ Σ_{γ∈m} 1/ℓ_γ(X). Here "Γ^comp(∂M) denotes the set of compressible multicurves
on ∂M". For incompressible ∂M the max is over the empty set and equals 0.

**Lemma 4.9.** "There exists a small enough ε1 > 0 depending only on the genus of ∂M such
that ε1 < ε0, and, for any X ∈ T(∂M), if m ∈ Γcomp(∂M) realizes the maximum of L(X,·), then
m contains all the simple closed compressible curves of length less than ε1 in X."
(Here ε0 = 2 arsinh 1.)

**Theorem 4.10.** "For every convex co-compact hyperbolic 3-manifold M, the adapted
renormalized volume Ṽ_R(·) is bounded from below by a constant depending just on the topology
of the boundary ∂M."

**Theorem 4.12.** "Let M be a convex co-compact hyperbolic manifold. At the points where it
exists, the differential of the adapted renormalized volume is bounded in the L∞ norm by a
constant that depends only on the topology of the boundary ∂M."

**Corollary 4.14.** "Let M be a convex co-compact hyperbolic manifold. For any couple of
points X0, X1 ∈ T(∂M), the difference of the corresponding adapted renormalized volumes is
bounded by the Weil-Petersson distance between X0 and X1 as
|Ṽ_R(X1) − Ṽ_R(X0)| ≤ √(2π|χ(∂M)|) C(∂M) d_WP(X0,X1), where C(∂M) is a constant depending
only on the topology of ∂M."

**Theorem 4.16.** "Let M be a convex co-compact hyperbolic manifold. Then, there exists a
constant A(∂M) depending only on the topology of ∂M, such that, for every X ∈ T(∂M)
|Ṽ_R(X) − V_C(X)| ≤ A(∂M), where V_C(·) = Vol(C(M(·))) denotes the convex core volume
function."

**Corollary 4.17.** "Let M be a convex co-compact genus g handlebody, and let X ∈ T(∂M). Let
Γ^comp_0(∂M) denote the set of compressible multicurves on ∂M that decompose M into a union of
punctured tori. Then, for any ℓ > 0 small enough, the following inequality holds
V_C(M(X)) ≤ K(g) d_WP(X, H_ℓ) + B(g, ℓ), where K and B are constants depending, respectively,
linearly on g and on (g, ℓ, gℓ), and H_ℓ = {X ∈ T(∂M) | ∃m ∈ Γ^comp_0(∂M) s.t.
ℓ_γ(X) ≤ ℓ ∀γ ∈ m}." In the proof, K(g) = √(2π(2g−2)) C(g) and
B = 2A(g) + (g−1)(2π+2ℓ). **This is an upper bound only.**

### Verdict on |V_R(M) + D_M(Y) − V_C(M)| ≤ C_3

**Confirmed.** Write D_M(Y) = max over M-compressible multicurves of L(Y,·). Then
Thm 4.16 is exactly |V_R + D_M − V_C| ≤ A(∂M). It holds:
- for every convex-cocompact M, not only handlebodies, including incompressible M (D_M = 0);
- at every X, with no short-curve threshold. The ε1 cut in the proof is internal, a split
  into thick and thin parts.

The constant depends only on the topology of ∂M, so C_3 := A(S_3) is uniform over all
fillings of a genus-3 Y. Its ingredients are:
- [SW22, Thm A.6]: |V_R − W(C)| ≤ A0(∂M);
- [BBB19, Thm 2.16]: a bending bound in the compressible-thick part;
- [SW22, Lemma A.16] and Maskit: per-tube constants A1, A2, A3;
- at most 3g−3 tubes.

**Caveat: C_3 is not explicit.** It inherits non-explicit constants from SW22 A.6 and the
tube constants. Every numerical threshold below is therefore existential.

## 2. Step-by-step check of the individual-saddle theorem

Claim: for M ≠ M_*, V_R(M) − V_R(M_*) ≥ π³/ℓ_max − 6π³ − 2C_3.

**(a) Seed geometry.** Verified to o(1) for t = 10…80 and s = 0.5, 0.1, 10⁻³ (H − H_pred
≈ 2e^{−t}). The face formula is cosh(cuff) = (cosh s_opp + cosh s_a cosh s_b)/(sinh s_a sinh s_b),
and with it H(t) = 4t + log 16 + 4 log cosh(s/2) − 2 log sinh(s/2) + o(1).

**(b) The conformal boundary.** Y = Ω(Γ)/Γ is the double of X_∞, which is X with its funnels
attached. A funnel dρ² + cosh²ρ dθ² is conformally a flat half-cylinder of height
∫₀^∞ dρ/cosh ρ = π/2 (checked numerically). So Y is the double of X with flat cylinders of
circumference H and height π. ✔

**(c) P consists of meridians.** The vertical hyperbolic plane over the complete geodesic
that extends a seam has boundary circle inside Ω. Its Γ-translates are disjoint, because the
extended seam is embedded in X_∞. So each plane descends to an embedded disk bounded by the
doubled seam. The six disks cut M_* into four balls (χ = −2 + 6 = 4). P is therefore a
compressible pants decomposition. ✔

**(d) V_C(M_*) = 0.** Λ(Γ) ⊂ R̂, so the convex hull lies in the vertical H². The convex core
is the 2-dimensional surface X and has zero volume. ✔

**(e) Modulus estimate.** Take a band of Fermi half-width w around the seam in both copies
of X, joined by width-2w rectangles in both height-π cylinders. Foliate it by closed leaves
γ_x: two hypercycle arcs of length σ cosh x and two vertical segments of length π. Since
ds·dx = dA in both pieces, EL(γ) ≤ Area/(2w)² = (4πw + 4σ sinh w)/(4w²), where σ is the
seam length. Maskit (ℓ_hyp ≤ π·EL) then gives

  ℓ_Y(γ) ≤ π(πw + σ sinh w)/w²  ≤  π(3+2π)/(2w)   whenever σ sinh w ≤ 3w/2.

So the claimed estimate is correct, though lossy compared with ≈ π²/w. It needs the
embedding condition that w is at most the distance from the seam line to the rest of each
adjacent hexagon (adjacent cuff sides and opposite side). The script computes this:

| seam | half-width w | ℓ_Y bound |
|---|---|---|
| ε-seams | t + 1.448 (s = 0.5); t + 1.386 (s = 10⁻³) | π²/(t + O(1)) → 0 |
| s-seams | arsinh(1/sinh(s/2)) ≈ log(4/s), independent of t | ≈ π²/log(4/s), fixed |

Cross-check: Σ_P π³/ℓ ≈ 4π(t + O(1)) ≈ πH = L(β)/4 for the Fuchsian convex core (bending π
along 4 cuffs of length H). This is the identity that Thm 4.16 requires, so the band
construction is asymptotically sharp.

The two s-curves are only small when s is tiny. For s = 0.1 the bound is ℓ ≤ 3.14; for
s = 10⁻³ it is ℓ ≤ 1.28.

**(f) "Curves outside P have length ≥ 1."** Any simple closed curve α ∉ P crosses some
γ ∈ P, so ℓ(α) ≥ 2 arsinh(1/sinh(ℓ_γ/2)). This is ≥ 1 once ℓ_max ≤ 2 arsinh(1/sinh ½)
≈ 2.82. ✔ under that condition, which holds for s ≲ 10⁻² by the bounds above.

**(g) "Compressing all six P-curves ⇒ M = M_*."** ✔ The argument:
- Disjoint compressible curves bound disjoint disks (innermost-disk surgery; M is
  irreducible).
- Cutting along the six disks leaves sphere boundaries. Irreducibility makes each piece a
  ball, and the combinatorics are the same as for M_*.
- Alexander's trick gives a homeomorphism that is the identity on Y.
- Ahlfors–Bers (Giovannini Thm 1.2) then makes the two convex-cocompact structures with
  boundary Y isometric.

**(h) Bound on D_M.** Let m realise D_M. Then P ⊄ m by (g), at most 6 curves of m lie
outside P, and each of those has length ≥ 1. Hence D_* − D_M ≥ π³ Σ_{P∖m} 1/ℓ − 6π³
≥ π³/ℓ_max − 6π³. Combining with Thm 4.16 twice:

- V_R(M) ≥ V_C(M) − D_M − C_3
- V_R(M_*) ≤ −D_* + C_3

gives ΔV_R ≥ V_C(M) + π³/ℓ_max − 6π³ − 2C_3. **✔** This is in fact stronger than claimed,
since V_C(M) ≥ 0 can be added; this is a useful input for §3.

The threshold is ℓ_max < 1/(6 + 2C_3/π³). With the s-curve bound this translates to:

| C_3 | required s |
|---|---|
| 0 | s ≲ 10^{-25.4} |
| 10 | s ≲ 10^{-28} |
| 100 | s ≲ 10^{-53} |
| 1000 | s ≲ 10^{-302} |

This is an existence statement (s < s_0(C_3)), not a usable number. Note also that the gap
does not grow with t: it is set by the fixed s-curves.

**(i) Normalisation ΔI = (c/6π)ΔV_R.** I = V_R/(4πG) + (anomaly term, which depends only on
the boundary metric) and c = 3/(2G). This matches Krasnov's Liouville/Schottky action and
Takhtajan–Teo (S_L = −4V_R + const), up to filling-independent terms.

Independent check: pinching a meridian of length ℓ gives V_R ≈ −π³/ℓ, so
e^{−I} ≈ e^{cπ²/(6ℓ)}. This equals the vacuum Casimir weight e^{(c/12)·2π·(π/ℓ)} of an
annulus of modulus π/ℓ whose short cycle is contractible. That reproduces the
Maloney–Witten/thermal-AdS genus-1 weight |q|^{−c/12}. Sign: larger V_R means more
suppressed. ✔

**Conclusion of §2:** the individual-saddle theorem is correct as stated, given Giovannini
Thm 4.16, for every real convex-cocompact M ≠ M_* (handlebody or not), with s < s_0(C_3)
non-explicit and t large. Two further limits:
- It does not cover geometrically finite fillings with rank-2 cusps. Those are limits of
  convex-cocompact fillings, and the bound passes to them only via a continuity argument.
- It says nothing about sums over competitors.

## 3. Summability: the user's multitwist obstruction (verified), and inputs

**Obstruction verified.** Take the three cuffs (the horizons) c_R, c_A, c_B as longitudes:
they are disjoint and ⟨a_x, c_y⟩ = δ_xy with a_x = D(σ_xC). Then:

- f_n = Π T_{c_x}^{n_x} fixes the WP-completion stratum p where the c_x are pinched. So
  d_WP(Y, f_nY) ≤ 2 d_WP(Y, p) ≤ 2(2π Σ ℓ_{c_x}(Y))^{1/2}. The last step is Wolpert's
  distance-to-stratum bound; the distance in the completion restricts to T.
- Cor 4.14 is uniform with a genus-only constant (quoted above). Together with
  0 ≤ D ≤ 6π³/sys(Y) it gives |V_R(M_n)| ≤ B_Y, independently of n.
- The meridian Lagrangians span{a_x + n_x b_x} are pairwise distinct (checked for n ∈ {−2..2}³
  in `twist_family.py`), so the M_n are pairwise inequivalent fillings.
- Hence Σ_n e^{−(c/6π)ΔV_R(M_n)} = ∞ for every c.

Physically these are integer Euclidean Dehn twists along the horizons. They are the genus-3
analogue of the Maloney–Witten BTZ images.

**Where the tail sits (gap check).** A P-curve can lie in an M_n-compressible multicurve only
if its class lies in L_n. For every n ≠ 0 at least three P-curves fail this, including at
least two ε-curves (e.g. n = e_R excludes RC, RA, RB). So by (h),

  ΔV_R(M_n) ≥ 2π³/ℓ_ε − 6π³ − 2C_3 ≥ 2π(t + 1.4) − 6π³ − 2C_3.

The divergent tail therefore sits at actions above the gap, and here even above a gap that
grows with t. It is not near the seed. It accumulates in [2πt − K, B_Y]; B_Y also grows
with t.

**Inputs the summability lemma needs.**

1. *WP lower bound for V_C of handlebodies.* None in 2507.19291: Cor 4.17 is upper only.
   The quasi-Fuchsian analogue V_C ≍ d_WP is Brock (2003). I found no published two-sided
   handlebody version.
   Even if one exists, it cannot give summability. The numbers of Mod(Σ_3)/H_3 cosets within
   WP distance R of Y are **infinite** for R ≥ 2 d_WP(Y, p), by the multitwists above. WP
   balls are not compact because the WP metric is incomplete.
2. *Coset counts in other metrics.* In the Teichmüller metric orbit counts are finite,
   ~ e^{(6g−6)R} = e^{12R} (Athreya–Bufetov–Eskin–Mirzakhani for Mod; cosets are at most
   this). But d_T(Y, T^nY) ~ log n while V_C stays bounded, so d_T gives no lower bound on
   the action either.
3. *Counting fillings with V_C ≤ V.*
   - Over all fillings, or over handlebodies alone, the count is **already infinite at
     bounded V** (twists, and Dehn fillings of cusped manifolds; Thurston–Jørgensen). The
     superexponential question only arises after one removes the thin part.
   - For thick *closed* hyperbolic 3-manifolds (inj ≥ ε): the count is ≤ V^{CV} (Gelander,
     Duke 2004), and ≥ V^{aV} via finite covers of a manifold with large π1 (Agol–Wise
     virtual largeness plus subgroup growth of F_2). BGLM (GAFA 2002) prove V^{aV}
     two-sided for dimension ≥ 4. In dimension 3 they note infinitely many manifolds below
     bounded volume.
   - For *fillings of a fixed genus-3 boundary* I found no published superexponential lower
     bound. The covering trick fails because covers raise the boundary genus. A
     Myers-type drilling of a genus-3 graph out of thick covers Q_n would plausibly give
     V^{aV}, but this is unproven. Status: open, with a superexponential upper bound
     expected by adapting Gelander's thick triangulation to convex cores.
4. *Restriction under which the real-saddle sum plausibly converges.*
   - Use bounded topology (e.g. handlebodies only) and a thickness cut inj(C(M)) ≥ r0,
     which removes the twist/Dehn-filling directions.
   - If #{thick, V_C ≤ V} ≤ A e^{a(r0)V}, which is expected for a fixed topological type by
     a bounded-twisting pants-distance count, but not proven, then the inequality in (h)
     gives Σ e^{−ΔI} ≤ e^{−(c/6π)gap} Σ e^{−(c/6π)V_C}. This converges for
     **c > c_* = 6π a(r0)**, with a non-explicit a(r0).
   - With all topologies included and superexponential growth, no c_* exists.
   - The thin part must be treated by the cusp regularisation below, not by counting.

**Maloney–Witten / Stanford–Yan comparison.**
- In MW, the genus-1 divergence comes from the same direction: Γ_∞\SL(2,Z) cosets with
  Im γτ → 0. These are infinite orbits with bounded classical action; the one-loop factor
  gives only |cτ+d|^{-1}. The sum sits at the edge of convergence of an Eisenstein series
  (weight-½ / s = ½ versus convergence for s > 1) and was ζ-regularised, which yields the
  negative threshold term.
- Stanford–Yan (arXiv:2510.19920, read via the arXiv HTML as data) reinterpret this as
  renormalising the sum by a cusped-manifold counterterm. The limit points of the volume
  spectrum are cusped manifolds, and volumes approach the cusp value from below as
  π² Im τ/|cτ+d|² (their eq. 2.3). They use a smooth cutoff e^{−ε/τ₂} with counterterm
  −6/(√π√ε) (eq. 3.19), cancelled by a cusp one-loop contribution (eq. 3.31).
- Limits of Stanford–Yan relevant here:
  - Their explicit work is torus boundary only; there are no handlebodies or Dehn twists
    at genus ≥ 2.
  - Their analysis is conditional on the single-cusp partition function being one-loop
    exact.
  - Multi-cusp and nested accumulation are only remarked on ("can be handled separately";
    accumulation points of accumulation points, fn. 13).
  - They make no claim about dominance or the size of the renormalised remainder.

**Does the regularised tail keep the seed dominant?** Expected yes, at the heuristic level:
1. Split each one-cusp family at |pτ+q|² ~ c^{1+δ}. There are poly(c) terms, each of size
   ≤ e^{−(c/6π)gap}.
2. The rest is e^{−(c/6π)ΔV_N}(1 + O(c/|pτ+q|²)), and its renormalised lattice sum is
   poly(c) × e^{−(c/6π)ΔV_N}.
3. ΔV_N ≥ gap, because the gap set is closed under limits.

This gives a renormalised family contribution of O(e^{−(c/6π)·gap + O(log c)}). The argument
needs subexponential one-loop factors and counterterm coefficients. It does **not** cover:
- the Z³ multitwist lattice: three cusps, where even the 1/|n|² corrections sum like an
  Epstein ζ at the edge of convergence and need their own continuation;
- nested accumulation (ω^ω);
- all of Mod/H_3;
- non-handlebodies with possibly superexponential thick counts.

So "regularised tail = O(e^{−c·gap/6π + o(c)})" is a reasonable assumption, not a theorem.

## 4. Remaining assumptions on the true gravitational contour

1. **Definition/regularisation of the sum over fillings.** It diverges at every c (§3). One
   must assume a prescription, such as MW ζ-regularisation or Stanford–Yan cusp
   counterterms extended to genus 3 and to multi-cusp/nested limits, under which every
   regularised family is O(poly(c) e^{−(c/6π) inf ΔV_R}). This also covers the open
   counting question for thick non-handlebody fillings.
2. **Complex saddles.** No complex hyperbolic or other complex saddle with Re I < I_* lies on
   the contour, and the real seed has a nonzero thimble coefficient. Nothing here addresses
   this (cf. Maloney–Witten's discussion; Benjamin–Collier–Maloney conical defects).
3. **Non-hyperbolic contributions.** Seifert-fibred and other non-hyperbolic topologies with
   no classical saddle, and conical-defect or orbifold sectors, are not controlled. In
   genus 1 Maxfield–Turiaci show that Seifert contributions matter at the level of the
   density of states.
4. **One-loop determinants.** These are assumed subexponential in c uniformly over the
   competitors. For handlebodies they are given by Giombi–Maloney–Yin (and the Virasoro TQFT
   of Collier–Eberhardt–Zhang). Near thin parts they grow like η-function factors, which is
   the reason for item 1.
5. **Dong–Marolf–Rath modular-flow hypotheses** (i)–(iv), as listed in the manuscript (S.2):
   - a controlled small-G expansion about the dominant seed;
   - large-code isometry;
   - Rényi FLM at n = 1+is;
   - log-stability, sector orthogonality and alignment;
   - Gaussian area-sector distribution.
   Plus replica-symmetric dominance for the entropy computations.
6. **Matter content and CFT.** A specific compact CFT whose gravitational dual is pure
   gravity in this regime is assumed. No such CFT is known.

**Literature practice.**
- Comparing real (Euclidean, mostly handlebody) saddle actions and calling the minimum
  dominant is standard. It is usually done with non-handlebodies, complex saddles and sum
  convergence assumed or set aside: Krasnov 2000; Yin 2007; Maxfield–Ross–Way 2016;
  Balasubramanian–Hayden–Maloney–Marolf–Ross 2014; Marolf–Rota–Wien.
- Maloney–Witten and Keller–Maloney openly treat the sum as needing regularisation.
- Published work does claim "dominance" in this real-saddle sense. It does not claim a proof
  on the full contour.

## 5. Defensible statement for the paper

**Theorem (individual-saddle gap).** There is s_0 > 0, depending only on the non-explicit
constant C_3 = A(S_3) of [Giovannini, Thm 4.16], such that for 0 < s < s_0 and all large t:
every real convex-cocompact hyperbolic filling M ≠ M_* of the marked conformal boundary Y
satisfies

  I(M) − I(M_*) ≥ (c/6π)[V_C(M) + π³/ℓ_max(Y) − 6π³ − 2C_3] > 0.

Here ℓ_max ≤ π(πw_s + s sinh w_s)/w_s² with w_s = arsinh(1/sinh(s/2)). Fillings that fail to
compress some ε-curve satisfy the stronger bound with π³/ℓ_ε ≳ π t.

**Conditional dominance.** Assume:
- (R) a regularisation of the sum over real smooth fillings under which each regularised
  accumulation family contributes O(e^{o(c)}) × e^{−inf I over the family} (e.g. MW
  ζ-regularisation / Stanford–Yan cusp counterterms extended to genus 3);
- (C) no complex or non-hyperbolic contribution with Re I < I(M_*) + (c/6π)·gap;
- (L) one-loop factors that are e^{o(c)} uniformly.

Then Z_grav(Y) = e^{−I(M_*)}·Z_1loop(M_*)·(1 + O(e^{−(c/6π)(π³/ℓ_max − 6π³ − 2C_3) + o(c)})).
Without (R) the statement is false as a convergent sum: the sum diverges at every c.

**Verdict.** "A concrete CFT state whose dominant bulk dual is the twisted genus-0 wormhole"
cannot be claimed outright. It can be claimed conditionally, on hypotheses (R), (C), (L) and
the DMR hypotheses (i)–(iv), within a CFT assumed to be dual to pure gravity. The state is the
half-Y path-integral state flowed by ρ_RA^{is}.

What is now proven is the uniform individual-saddle gap over all real convex-cocompact
competitors. This is a genuine improvement over a bare "seed-dominance hypothesis", but its
threshold s_0 is non-explicit.
