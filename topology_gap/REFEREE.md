# Referee report: "Time asymmetry enhances recoverable entanglement in wormholes"

Manuscript: `topology_gap/wormhole_topology_gap.pdf` (40 pp., 28 Nov 2026). All 40 pages were read.
Check scripts in this folder:
- `check_core.py`: M_p, the lattice identity, σ(H), H_c, δ_*, certificates, k_ent, the 3+1 phase, a Farey-tree test of Palesi's bound and the AME code.
- `check_lemma13.py`: the balanced seed and identity (82).
- `check_explicit_H4.py`: direct HRT enumeration for the explicit H = 4 wormhole.
- `arxiv_q.py`: arXiv API queries.

## Recommendation

**Reject for PRL and transfer** to JHEP or CMP; Lett. Math. Phys. would also suit the geometric core. If the editor keeps the manuscript, it needs a major revision.

- **Probability that PRL accepts it after revision:** about 7%.
- **Confidence that the mathematics is correct:** high, about 85%. Every number and identity I checked reproduces; see below.

## Does it escape the earlier criticism ("special case, expected answer, no local degrees of freedom")?

Only partly. It escapes the "expected answer" half: this is a *separation* theorem with a sharp, non-obvious constant (Palesi's systole bound). It does not merely confirm a conjectured inequality.

It does not escape the rest:
- The result is still leading-order, 2+1 vacuum gravity.
- The "time asymmetry" is a single global modulus, the relative marking of the two chiral hyperbolic surfaces. The authors themselves stress that it is "not a local propagating gravitational mode".
- The qualitative static half is already known. Large static multiboundary wormholes carry bipartite, pairwise entanglement (Marolf–Maxfield–Peach–Ross 1506.04128 [11]; Balasubramanian et al. 1406.2663). The new ingredient is the sharp constant σ(H).
- The covariant half is close to trivial once the HRT length (ℓ_L+ℓ_R)/2 is granted; see M1.

The operational layer, regularized distillation after erasure, adds no physics beyond I(R:i) = 0; see M2.

## Verification (all reproduced unless stated)

| Claim | Result |
|---|---|
| M_p: det = 1, ≡ I mod 2, β = M_p(1,0) = (p, p²+1) | ✔ for p = 1,…,11. Γ(2)/±I ≅ PMod(S_{0,4}), so it lifts to a pure (boundary-fixing) mapping class. |
| Identity (27): s²+(Nr−ps)² = N[r²+(s−pr)²] | ✔ symbolic, residual 0. Hence \|s\|+\|Nr−ps\| ≥ √(p²+1) > p, so it is ≥ p+1. Brute force over primitive slopes gives exactly p+1 for p = 1, 3, 5, 7. |
| i((r,s),(u,v)) = 2\|rv−su\| on S_{0,4} | ✔ standard. The bound L ≥ w[i(γ,α)+i(γ,β)] follows from the collar lemma. It holds in either pull-back convention, since M_p⁻¹(1,0) gives the same lattice form. |
| w = arcsinh(1/sinh ½) = 1.4068291137; 8w = 11.2546329 | ✔ |
| Direct HRT check, H = 4, p = 3 | ✔ The cheapest internal paired length is **27.35**, far above 2H = 8; the collar bound 11.25 is loose. **Even p = 1 works:** min internal L = 13.61. |
| Palesi reference | ✔ It exists: arXiv:2201.09088v2 (29 Aug 2023), "Trace systoles and sink constants". Thm C gives the root of X³−3X²−(Σλ)X+µ with µ = 4−Σa²−Πa. Thm D(4) gives cosh(sys/2) ≤ T_µ/2 for **arbitrary** cuffs, "optimal". Thm 5.5 indeed has the sign misprint (−s), as the authors say. |
| Unequal-cuff monotonicity (used in Thm 4) | ✔ **Not stated by Palesi.** It is the authors' own elementary lemma (Sec. G: Descartes plus the coefficients increasing in each a_i), which is correct. 0 violations in 500 random trials. The proof of Thm 4 should cite Sec. G, not "Palesi's unequal-cuff bound is increasing". |
| Self-contained Fricke proof (47)–(48) | ✔ The algebra checks: T(T−2) > Σλ. A Farey-tree test on 1714 random hyperbolic S_{0,4} found 0 violations, with max systole/T = 0.995. |
| Sharpness: symmetric triple (x_*, x_*, x_*) is the systole | ✔ The Farey tree gives exactly x_* at H = 1, 4, 10. |
| Four-cusp check: t³−3t²−24t−28 = (t−7)(t+2)² | ✔ This matches Γ(3)\H, whose minimal \|tr\| is 7. |
| σ(4) = 6.316844511…; 8−σ(4) = 1.683155488264257 | ✔ |
| H = 4 numbers: 0.526403709311311 c, gap 0.140262957355354 c, 78.96%, ε < 0.0400751306729585, I-floor 0.2805259147 c | ✔ all |
| Factorization (32); a_c from (33); H_c = 2.457283307908998; H_c/6 = 0.409547217984833 | ✔ σ(H_c) = 2H_c exactly. A scan of H ∈ (0, 40] confirms σ(H) < 2H ⇔ H > H_c. |
| σ(H) = 4H/3 + O(e^{−H/3}) | ✔ (σ − 4H/3 is 0.14 at H = 10 and 2e−4 at H = 30) |
| δ_*(4) = 0.819635182323976; dist = 0.136605863720662 c > 2c/15 | ✔. δ_*/H → 2/7 ✔ |
| Certificate (53)–(57); σ(4.8) = 7.15898 < 7.2 | ✔ symbolic. 2258/625 < 2cosh(6/5) ✔ |
| k_ent(4) = 0.138355595909316; 1−σ(4)/8 = 0.210394436; (75) = 0.965079631696 | ✔. Large-H limits 1/5 and 1/3 ✔ |
| Lemma 12 algebra: det(1±JB) = 1+det B; K_{h±} = −1 | ✔ (by hand) |
| Lemma 6 (finite cover) | ✔ The fibre-average plus coarea argument is correct and standard. Monodromy (1,1,−1,−1) sums to 0; g = N−1; the N = 2 cover of the h = 2 star gives E_4 at genus 1. |
| 3+1 phase: polynomial (62) = Palesi with cuffs (H,H,H,h); identity (66) | ✔ symbolic |
| h_∞ = log(2+√5) = 3 log φ = 1.443635475178810 | ✔. Fixed point of h = 2 log(2cosh(h/6)) ✔. h_max(4) = 1.907972004371900 ✔; h_max(10) = 1.466635799507460 ✔; (4,3) floor 0.9101973203891 ✔ |
| Lemma 13 (balanced seed; α uniquely shortest in its class) | ✔ Farey tree for H ∈ {0.5,…,6}, a ∈ (0, 2H] |
| (82): 2\|r−2ms\|+2\|r+2ms\| = 4 max(\|r\|, 2m\|s\|) | ✔ |
| Hashing / squashed bounds (3), (59) | ✔ For pure ψ: I(R⟩Y_i) = S(Ri)−S(i) = S(R)−I(R:i), and I(R:Y_i)/2 = S(R)−I(R:i)/2. D_↔ ≤ E_sq ≤ I/2 (Christandl–Winter, trivial extension) is correct. |
| Purity pairing I(j:k) = I(R:i) for equal singletons | ✔ |
| Pure state with I(R:i) = o(c) ∀i implies D_rob = S(R) + o(c) = cH/6 + o(c) | ✔ (the lower bound is hashing; the upper bound D ≤ S(R)) |
| AME / ((2,3)) code (88): minors 1,1,2,−1,−1,1; decoder determinants 1,−1,−2; marginals | ✔ q = 5 numerically. This is the Cleve–Gottesman–Lo / Almheiri–Dong–Harlow qutrit-type code. |
| Cardy bookkeeping (96), (103) | ✔ S = cH/6 and E = cH²/(48π²) at β = 4π²/H. HKS needs H > 2π, so the H = 4 example lies outside it (the authors admit this). |

I found no mathematical error. The finite-error margin (60) is also correct as derived.

## Novelty

I searched the arXiv API, the web, and the full texts of GGHH 2407.07165 and Palesi. Topics covered:
- multiboundary entropy and the entropy cone at fixed genus;
- time-dependent and non-Fuchsian multiboundary wormholes;
- wormholes and secret sharing;
- twist / kink / area flow in AdS3.

**I found no prior paper that explicitly shows that non-time-symmetric wormholes realize complete-boundary entropy vectors that static wormholes of the same topology cannot.** Related work:

- **Czech–Dong 1905.03787 and GGHH 2407.07165.** They ask whether time dependence violates *inequalities*. GGHH numerically sample rotating (n,g) = (2,0), (3,0), (1,1) wormholes from (ρ_L, ρ_R) pairs, but they never compare static and covariant regions at fixed topology.
- **Bao et al. 1505.07839; Marolf–Rota–Wien 1705.10736.** Topology is free in both. MRW also find that geometries realizing extremal rays are *subdominant* in natural path integrals, which bears directly on the physical status of both of this paper's realizations.
- **Balasubramanian–Hayden–Maloney–Marolf–Ross 1406.2663.** Path-integral states are dominated by time-symmetric saddles, and large horizons give mostly bipartite entanglement. MMPR 1506.04128 is the "hot = bipartite" result that Theorem 4 sharpens.
- **Twist and kink literature, not cited:**
  - Bousso–Chandrasekaran–Rath–Shahbazi-Moghaddam 2007.00230 (Connes-cocycle / kink transform);
  - Wang–Wu 2312.10751 (twist along a geodesic as an AdS3 observable);
  - 2512.10289 (the HRT area generates the kink/twist in pure AdS3).

  Section 5 / Q ("area flow gives opposite chiral twists") is close to these.
- **Secret sharing and holography, not cited:**
  - Almheiri–Dong–Harlow 1411.7041 (the qutrit ((2,3)) code as the holographic toy model);
  - Balasubramanian et al. 2003.05448 ("geometric secret sharing").
- **Iizuka 2609.37394/5.** Fenchel–Nielsen twists of four-boundary wormholes, but only on time-symmetric slices; no overlap.

The specific static-versus-covariant separation at genus 0, with the sharp constant, therefore appears new. The ingredients are not new: the HRT formula (Maxfield; Mazzoli–Viaggi), Palesi's bound, re-marking by mapping classes, finite covers, and AME codes. The novelty is a well-chosen combination rather than a new mechanism.

## Major issues

**M1. The covariant construction is close to trivial, and the paper over-engineers it.** With HRT length (ℓ_L+ℓ_R)/2, take a static surface with a single short separating curve α. Every other curve is already long (collar). Then re-mark the right factor so that α is not short there. My enumeration for H = 4 shows:
- even p = 1 (M_1 = [[1,0],[2,1]]) gives a minimum internal paired length of 13.6 > 8;
- p = 3 gives 27.3, against the advertised bound 11.25.

The p-family, the uniform lattice identity and Proposition 7 are correct but are not where the physics lies. The real content is the *static obstruction*, which is a corollary of Palesi (2023), and a mathematical one.

**M2. The operational claim is a relabelling of I(R:i) = 0, and it is not tied to any CFT state.**
- Theorem 1 holds for *any* pure state with entropy vector E_H. The AME code of Sec. P does exactly this with no gravity at all.
- Whether the twisted wormholes are dual to (dominant) saddles of any CFT state is open. 1406.2663 and MRW 1705.10736 point the other way, and Cor. 27 shows that these geometries admit no real Euclidean preparation.
- Prop. 26 is conditional on large-code DMR hypotheses that are not established for any CFT.
- Its unitary ρ_RA^{is} acts jointly on R and A ∈ Y_B. That an entangling unitary across R|Y_B raises D(R:Y_B) is unsurprising.
- Corollary 22 excludes static genus-0 duals for highly atypical code states. Those states are not expected to have *any* smooth dual.

The title's causal language ("time asymmetry enhances…") is therefore not supported at the level of states.

**M3. The headline claims are overstated.**
- (a) Abstract: "every time-reflection-symmetric genus-zero competitor… obeys a smaller upper bound". This is false for H ≤ H_c, where the static star exists (Thm 3).
- (b) "At least fifty percent" holds only asymptotically (H → ∞), and it is measured against an *upper bound*.
- (c) Static genus 1 attains the same vector, so "time asymmetry enhances" really means "at fixed genus 0".
- (d) "Exact topology cost… operational" holds only within connected vacuum static four-boundary geometries.
- (e) The "geometric witness of unavoidable time asymmetry" (Thm 2) is a consequence of the same Palesi inequality applied to the left factor. It is a nice corollary, but it is not an independent physical result.

**M4. Scope and length are incompatible with PRL.**
- The manuscript runs to 40 pages and about 21,600 words, with 28 theorems, lemmas and propositions.
- The abstract is 1527 characters; PRL's limit is 600.
- The main text (about 3000 words) is crowded with six threads: recovery, curvature witness, topology cost, the asymmetric phase, modular-flow preparation, and CFT codes with complex caps.
- It is labelled "Research manuscript draft" and carries an AI-assistance disclaimer.
- Ref. [9] is a GitHub repository, and Theorem H, on which everything rests, is not cited to a refereed or arXiv source.
- Refs. [9], [13], [14], [24], [25] are never cited in the text.

**M5. Physical robustness is not addressed.**
- All statements are leading order in c, with o(c) uniformity *assumed* for the twisted family.
- The explicit geometry is extremely far from static: every Cauchy slice has sup‖B‖ ≥ 0.965 (Eq. 75).
- Nothing is said about stability under matter, quantum corrections near the near-degenerate cut competitions, or the relevance of the regime H > H_c ≈ 2.46 (with HKS universality only for H > 2π).

**M6. The literature and framing need repair.** Add the references listed under Novelty. State plainly that the static result sharpens MMPR's "hot wormholes are bipartite". Attribute the unequal-cuff monotonicity to the authors' own Sec. G. Fix the reuse of c for both the cut class and the central charge, a point the earlier report also raised.

## Minor points

- The bound (26) is very loose; quote the actual minimum (≈ 27.3 at H = 4, p = 3) or note that p = 1 suffices at H = 4.
- In Thm 4's proof, the step "cuffs h_i = E(i) ≤ M" requires the P > M case split. This is fine, but state it explicitly as a lemma.
- Palesi's "optimal" refers to sharpness for given µ only where the symmetric triple exists. The paper's own tetrahedral-cover proof is what establishes equal-cuff sharpness, so say so.
- The infinite-dimensional hashing paragraph in Sec. J is plausible but informal. Cite Shirokov for the lower bound as well, or drop the paragraph.
- Fig. 2: mark the region h > H as infeasible for *any* pure state with exact decoupling, since s + t_i ≤ t_j + t_k (Eq. 91). The shading should not suggest that this region is a static or covariant question.

## PRL suitability

- **Importance and broad interest:** moderate to low. It is a clean geometric separation in 2+1 vacuum gravity, of interest to a small holography and Teichmüller audience.
- **Over-claiming:** yes (M2, M3).
- **Length and clarity:** far over the limit and dense. It is written as a long mathematical-physics paper with a Letter-shaped front end.

## Single most useful change

Either establish a concrete CFT state, with a controlled saddle-dominance argument, whose dual is the twisted genus-0 wormhole, which would make "time asymmetry enhances recoverable entanglement" a statement about states; or drop the operational and CFT superstructure and submit the static/covariant separation theorem (Thms 3–5 and 11, with Lemma 6) as a concise mathematical-physics paper. As things stand, the second route is the realistic one.
