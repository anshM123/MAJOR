# Referee report: "Entanglement has a topological price in three-dimensional gravity" (Letter, 4 pp, and Supplemental Material, 21 pp)

## Recommendation

- **Reject in the present form and transfer to Physical Review D.** A shortened, reframed version might fit PRD Letters. A much-revised resubmission to PRL is possible but unlikely to clear the broad-interest bar.
- **Probability that PRL accepts after a reasonable revision: about 15%.**
- **Should the authors submit to PRL now? No.**

The mathematics I checked is largely correct and carefully labelled in the SM. The problems are elsewhere:

- The headline is framed more strongly than the results support.
- Two key ingredients are earlier published results that are presented as new.
- One physical claim, the "hidden dust", is proved only in a version that does not have the stated property.
- The 4D comparison is not like-for-like.

Check scripts are in `referee_checks/`: `check_star_numbers.py`, `check_twist_and_dust.py`, `check_budget_lemmas.py`, `check_dust_band.py` and `prl_length.py`. All of them run.

## Summary of the submission

The submission makes these claims:

- **Budget inequality, Eq. (1).** For time-symmetric 2+1 wormholes, T − K·D ≤ 2π(2g−2+n) + √2·8πG·E_m.
- **Genus law for the four-party "star".** The star is the perfect-tensor pattern. Its genus satisfies the bound of Eq. (3), so the minimal genus grows like 0.346 H to 0.398 H.
- **Twisted genus-0 construction.** A genus-0 time-dependent wormhole built with a Dehn twist on one chiral copy realizes the star at every H.
- **Dust.** An exact dust solution trades handles for near-critical density.
- **Preparation.** A state preparation by modular flow is given, conditional on assumptions A1–A3.
- **4D.** A 4D time-symmetric construction in which "the obstruction disappears".

## 1. Correctness: what I verified

### Budget inequality (S2–S3)

- **Lemma S3.** Disjointification, 2b_ij ≤ d_ij, and ℓ(∂C) ≥ T − D are correct.
- **Normal-band area (S7) and calibration (Lemma S4).** Both are correct.
- **Four-point estimate (Lemma S5).**
  - Checked the Saccheri step.
  - Checked numerically that Δ(u_b) ≥ 2b. The margin goes to 0⁺ as b → 0, so the bound is tight but true.
- **Shadow lemma (Lemma S6).**
  - The shadow formula log coth(d/2) = b + ½log(1+e^{−2b}) is exact.
  - At d → 2r₀ the bound ½log 2 is attained.
- **Constants.** Checked symbolically and numerically:
  - K = 6 + 2Σ(7+j)2^{−j/2} = 42 + 20√2.
  - The vacuum constant is 85 + 40√2 ≈ 141.6.
  - The Lemma S17 multiplicity is 1440 + 720√2 ≈ 2458.2.
  - p_b ≤ 2√b holds, and in fact p_b ≤ √b. For b ≥ 1, p_b ≤ 1.07.
  - 2V ≤ 3.909√b against the quoted 3.92√b.
  - c(b) ≤ 10.958√b against the quoted 10.97√b.
  - Lemma S15: φ(w) < w − b holds, with a very thin margin.
- **Jacobi estimate (Lemma S9) and Gauss–Bonnet identity (Lemma S8).** Both are correct.
- **Constant in Thm S18.** The proof actually gives K = 2460; the stated 2501 is harmless but unexplained.

I did not re-derive every comparison step of Lemmas S13–S16 (variable curvature). The structure is sound and the stated constants check out.

### Hexagon bound and the quoted numbers

| Quantity | Result of my check |
|---|---|
| H_c = 2.457283307908998… | Reproduced three independent ways: from P_a(a²−2) = (a³−4a²+4)(a³+4a²−4) (sympy), from Eq. (3) at g = 0, and from 8c³−4c²−6c+1 = 0 with c = cosh(H/6). All agree to 40 digits. |
| Palesi's polynomial | P_a is exactly Palesi's Theorem D(4) polynomial (arXiv:2201.09088) for equal boundary traces, so the citation is accurate. |
| S/c = 0.4095 | Correct. |
| 5.740130407755090 and 8.659019065930 | Both correct. |
| Slope 1/(6 log φ) = 0.346348 | Correct. |
| 2/5.03 = 0.3976 | Correct; the window between the two slopes is 14.8%. |
| g_min bounds at H = 6, 10, 100 | Lower bounds 2, 3 and 34 are correct. |
| Tetrahedral equality case | Seams equal 2 arcsinh(coth(H_c/2)), and a cuff equals 3 hexagon sides; both agree to 40 digits. |
| Stretch-area identity in Thm S22 | Correct. |
| Bound (a) of S7.3 | σ(H)/H → 4/3, so the bound tends to 5/9. It crosses bound (c) at H ≈ 8.27. Correct. |
| E_dust / E_ext | 4π²/H_c² = 6.54; the SM's "about 6.5" is correct. |

**Typo in (S21).** The SM writes H_c = 2 arcsinh(a_c/2), which evaluates to 2.7533. It must be 2 arccosh(a_c/2), consistent with a = 2cosh(H/2).

### Twisted genus-0 construction (Thms S33–S34)

- **Thm S34, exact root.** y = t + A/(t−2) is an exact root of the Fricke quadratic (symbolic residual 0).
- **Inequalities.** y > A holds, and x₊ > 2cosh 2H holds. The SM says "two flips"; it is one flip.
- **Brute-force check.** I enumerated 1536 Farey slopes for H = 1, 2, 4, 8 and 15:
  - Every non-α curve has trace above 16·2cosh H.
  - The smallest paired length divided by 2H is 4.42, 2.52, 1.70, 1.35 and 1.18 respectively, always above 1.
  - So the star is realized at genus 0. The margin shrinks toward 1 as H grows, which is consistent with the theorem.
- **Thm S33 arithmetic.** The identity s² + (Nr−ps)² = N[r² + (s−pr)²] holds. A box search found no counterexample to |s| + |Nr−ps| ≥ p + 1. w = 1.40683 and 8w = 11.25 are correct.
- **Status.** The construction is correct. The underlying idea is short: HRT is the average of the two chiral lengths, so make every internal curve long in one chirality.

### Dust solution (Prop S36)

The solution is correct (symbolic check). For any h = e^{2φ}(dx² + dy²), the residual G_ab − g_ab − 8πGρ u_a u_b vanishes identically. **However, it is not new** (see Section 2).

### 4D neck and its mass identity (S9)

- **Identities.** R = −2[q′ + (3q² + d²)/4] holds, from an independent symbolic computation of the warped product. So does m′ = a³qd²/8.
- **Neck and black brane.** The neck has q = 0, d = 2√3. The black brane has m = μ. Both are correct.
- **Intermediate-value step (T1)** and the coarea entropy bound are correct.

### Problems found

1. **"Hidden dust" is not established for the construction that is proved (Prop S37).**
   - The SM's horizon argument assumes κ_h = −1 on the funnel side of each cuff. Prop S37 violates this: dust fills a band of width W outside each cuff.
   - The metric is conformal to −dτ² + h for any h, so radial null rays obey σ = σ₀ ± τ. In the band, κ_h > −1, so f′/f < tanh r. The would-be BTZ bifurcation circle therefore sits at r* > 0, inside the band.
   - Dust at t = 0 with r ∈ (r*, W) is outside the exterior's event horizon. In my runs (`check_dust_band.py`, linear κ profile) this is 45–72% of the band width.
   - The crunch is hidden; the dust is not.
   - The version that does have hidden dust and exact BTZ exteriors (Remark S38) is labelled [NUMERICAL]. Yet Table S1 marks "hidden dust" as proved, and the Letter states it as fact.
   - The band profile is not specified, so the quoted L_∞/H values (1.0038, 1.044, 1.57) cannot be reproduced. A linear profile gives 1.005, 1.059 and 1.85 at s = 2.
2. **What "black hole entropy" means.**
   - In the dust construction, S_RT = H/4G < L_∞/4G, which is the Bekenstein–Hawking entropy.
   - In 4D, A < μ^{2/3} is necessary.
   - T must be defined as the fine-grained entropy of each boundary, not as "black hole entropy".
3. **Statements in the Letter that are stronger than the SM supports.**
   - (i) "Universal constant K" hides that K ≈ 142 (vacuum) or 2501 (matter). Eq. (1) is therefore vacuous unless D ≲ T/142.
   - (ii) "One handle up to 5.03" and "exactly three at H = 10" rest on [CERTIFIED] floating-point enumeration. There is no interval arithmetic and the code is "on request".
   - (iii) The preparation is non-trivial only for H ≳ 71ε. Here ε ≈ 234 (from s ≲ 10⁻²⁵, my check), so H ≳ 1.7 × 10⁴. The Letter omits this. The preparation also assumes a pure-gravity CFT, which the SM concedes is not known to exist.
   - (iv) "Without changing anything an outside observer can measure" (4D): only the t = 0 data are fixed. In the S9.5 variant, the neck lies outside the outermost minimal surface, and the data are not stationary.
   - (v) "Gauss–Bonnet … give that area exactly as …": with E_m integrated over all of Σ rather than the core C₀, this is an inequality, not an identity.
   - (vi) The quantum-stability lemma assumes a bulk-entropy bound B that does not depend on H. That is doubtful in exactly the large-H regime the paper cares about, where thermal bulk entropy is extensive along the horizon. The shift coefficient C_{n,K} is also about 10³–10⁴.

## 2. Novelty and fairness to prior work

1. **Thm S22, labelled [PROVED] and presented as the authors' "cut-locus capacity", is Bavard's inequality.**
   - Reference: C. Bavard, *Anneaux extrémaux dans les surfaces de Riemann*, Manuscripta Math. 117 (2005) 265. The bound is 2 sinh(osys/2) sinh(ℓ(∂X)/12|χ|) ≤ 1, with equality exactly for tilings by regular right-angled hexagons.
   - See also Basmajian–Fanoni, arXiv:2405.01732.
   - I checked numerically that (S22) and Bavard's formulation are identical.
   - Eq. (3) is therefore Bavard's inequality plus the elementary orthosystole estimate of Thm S23. The D = 0 vacuum budget is a weaker consequence of the same inequality.
2. **The dust class of Prop S36 is published.**
   - Bao, Chatwin-Davies and Remmen, arXiv:2006.10762, write it as ds² = sech²τ(−dτ² + h) with an essentially arbitrary 2-metric. They note the critical density m = 1 and use it to build wormholes and compute RT surfaces.
   - Neither reference is cited.
   - The broader idea that matter makes an arbitrarily large interior behind fixed exteriors is the bag of gold (Wheeler; Fu–Marolf, arXiv:1909.02505). It is also uncited, and it is directly relevant to the 4D section as well.
3. **The mechanism is known.**
   - Marolf–Maxfield–Peach–Ross (arXiv:1506.04128, Sec. 3 and Sec. 7) already state the key points:
     - Gauss–Bonnet fixes the area of the causal shadow at 2π(n−2+2g).
     - Long horizons hug one another.
     - At high temperature the entanglement is bipartite.
   - Their footnote 10 flags the regime where the number of pairs of pants is comparable to the horizon length.
   - Peach–Ross (arXiv:1702.05984) and Balasubramanian–Kang–Murdia–Ross (arXiv:2411.03422) find that multiparty signals become small in the large-horizon limit.
   - Bao et al. (arXiv:1505.07839, Sec. 2) realize exactly this four-party ray on a four-holed sphere "if L is sufficiently small".
   - The Letter's phrase "anticipated qualitatively" is fair, but it should say that the area argument itself is in MMPR.
4. **The genus-0 threshold H_c is a direct corollary of Palesi's Theorem D(4).** This is cited correctly.
5. **What is genuinely new, as far as I can tell:**
   - The D > 0 calibrated budget, with a universal K.
   - The extension to subcritical matter with the √2 coefficient.
   - The cover-based upper staircase, which fixes the slope to about 15%.
   - The explicit genus-0 time-dependent realization at every H.
   - The use of modular flow on RA as a generator of the twist, and the renormalized-volume gap.

   These are solid results, but for a field that already expected linear growth they are incremental. Missing context also includes:
   - Czech–Dong (arXiv:1905.03787) and Grado-White et al. (arXiv:2407.07165) on time dependence and the cone. The latter is cited only in the SM.
   - Kaplan–Marolf (arXiv:2203.04270) and Wang–Wu (arXiv:2312.10751) on HRT-area flow and twists.
6. **Modular flow, renormalized volume and cusps.** Bousso et al. (arXiv:2007.00230), Giovannini (arXiv:2507.19291), Maloney–Witten and Stanford–Yan (arXiv:2510.19920) are cited correctly, and the conditional status is stated honestly in the SM.

## 3. PRL criteria

- **Importance and broad interest.** The interest is low to moderate outside AdS3/CFT2 and geometric topology. The result holds only for time-reflection-symmetric slices. The authors' own genus-0 twist shows that in general 3D gravity, entanglement has **no** topological price. The title and abstract therefore invert the logic of the paper.
- **Clarity for a non-specialist.** The prose is clean. However:
  - "Uncorrelated pairs" and "handles" go undefined in the abstract.
  - The Letter rests on 45 numbered results in the SM.
  - The proof statuses ([CERTIFIED], [NUMERICAL], [CONDITIONAL]) are invisible in the Letter.
- **Overclaiming.**
  - The title.
  - "Universal inequality" without giving K.
  - "Dust stays hidden".
  - "In four dimensions this obstruction disappears".
  - "Exactly three handles" at H = 10.
- **Length and format.**
  - About 2700 word-equivalents by the APS length guide: 1980 words of text, 182 of captions, 64 for equations and about 458 for figures. This is within the 3750 limit.
  - The abstract is 559 characters, within the 600 limit.
- **Figures.**
  - Fig. 1 is a low-information cartoon.
  - Figs. 2 and 3 are clear. Fig. 2(a) should show H/π − 1 and mark which parts are proved and which are certified.
- **Placeholders.**
  - [Affiliation] appears twice.
  - [Acknowledgments.] is unfilled.
  - The date is set with \today.
  - "Code is available from the authors on request" falls short of APS data and code expectations.

## 4. Most serious issues, ranked

1. **The framing is stronger than the result.** The price exists only for time-symmetric (Euclidean-preparable) slices, and the paper's own construction removes it. In addition:
   - K ≈ 142 or 2501 is hidden.
   - The preparation is conditional and needs H ≳ 1.7 × 10⁴.

   Retitle, rewrite the abstract and introduction, and give K in Eq. (1).
2. **Unattributed prior results.** Thm S22 is Bavard (2005). The dust solution is Bao–Chatwin-Davies–Remmen (2020). The causal-shadow area argument is MMPR. Once these are credited, the novelty is the D > 0 and matter extensions and the constructions; the "linear law" itself was anticipated.
3. **Hidden dust is unproved for Prop S37.** The proved construction has dust outside the event horizon, and the hidden version is only numerical. Table S1 and the Letter misstate this status. "Black hole entropy" must be redefined as fine-grained entropy.
4. **The 4D section is not like-for-like.**
   - It works only because A < μ^{2/3}, using non-stationary data whose fine-grained entropy is below the Bekenstein–Hawking value. Rigid 3D vacuum exteriors forbid this.
   - The core is X × S¹ with a long circle.
   - The "nothing measurable changes" claim is unsupported.
   - It is the bag-of-gold phenomenon, uncited.

   Remove the section from the Letter or state it narrowly.
5. **Computer-assisted claims.** The certified results use floating point, with no interval arithmetic and no public code, yet the Letter states them as facts.
6. **Quantum-stability claim.** It assumes a bulk-entropy bound B independent of H, which is doubtful in the large-H regime, so the Letter's "survives quantum corrections" sentence is stronger than what is shown.

## 5. Minor issues

- (S21): arcsinh should be arccosh.
- Thm S18: K = 2460 suffices; explain 2501 or use 2460.
- Thm S34 proof: "Two flips" should be "one flip".
- S7.2: specify the band κ profile, or the L_∞/H table cannot be reproduced.
- S7.3(a): "Palesi's bound with unequal cuffs is monotone in each cuff" needs a proof.
- Lemmas S14–S15: the numerical verification on 2100 metrics is welcome. State that the margins are tight; for example, Lemma S5 has a margin that goes to 0 as b → 0.
- Letter: specify "time-symmetric" in the abstract's sentence about the vacuum wormhole.
- Letter: replace "about 0.40H handles always suffice" with the explicit bound 2⌈H/5.03⌉ − 1.
- Cite Czech–Dong, Kaplan–Marolf, Peach–Ross, Fu–Marolf, Bavard, Basmajian–Fanoni and Bao–Chatwin-Davies–Remmen in the Letter.
- Give Palesi's journal reference if it is published.

## 6. Single most useful change

Reframe the Letter around its defensible core. Make it a sharp statement about **time-reflection-symmetric (Euclidean-preparable) vacuum wormholes**: a calibrated budget with an explicit K, and a genus law fixed to 15% for the perfect-tensor pattern. Set this against an explicit genus-0 time-dependent realization.

Credit Bavard and MMPR for the geometric core. Drop or demote the 4D section and the conditional preparation. Change the title so that it no longer asserts a price that the paper itself shows can be avoided.
