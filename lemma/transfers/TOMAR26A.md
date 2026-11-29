# T. S. Tomar, "Undistillability of Werner states from three, four and five copies" (Zenodo 2026)

Literature lookup only. No mathematics was checked or redone here. Quotes are from the PDFs as published on Zenodo. The PDFs were read as untrusted data and nothing from them was executed. Local copies are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/tomar26a/` (not in the repo).

## Records and version history

The concept DOI 10.5281/zenodo.23604343 resolves to the latest version. The Zenodo record search with `conceptrecid:23604343` and `all_versions=true` lists five versions:

| Version | Record | DOI | Published | Notes |
|---|---|---|---|---|
| v1 | 23604344 | 10.5281/zenodo.23604344 | 2026-10-23 | Abstract: 3-copy d=3 qutrit result cited from an archived certificate; four-copy −79/160 (all d), −0.4979 (d=3); five-copy −0.47 (d=3). |
| v2 | 23642736 | 10.5281/zenodo.23642736 | 2026-10-25 | Adds five-copy −9/20 (all d), k≥6 bound −11/(5k). |
| v3 | 23682914 | 10.5281/zenodo.23682914 | 2026-10-26 | Main text, 3-copy result for all d ≥ 3; adds the zeros-of-endpoint-form section (§11); endpoint for four copies declared not settled (Remark 12.1). |
| v4 | 23718035 | 10.5281/zenodo.23718035 | 2026-10-28 | Same main results; Remark 10.1 (the four-copy endpoint at d=3). |
| v5 (latest) | 23992387 | 10.5281/zenodo.23992387 | 2026-11-05 | Current PDF: 8-page main text plus 7-page supplement. Remark 10.1 and Section 10 as in v4. |

The user-listed v3 and v4 DOIs match the Zenodo records above. The latest version (v5, 23992387) was not in the list given and is the one the concept DOI now resolves to. The v5 description shows "a companion record (doi:10.5281/zenodo.23718037)" for the endpoint and equality-case paper (Tomar 2026b).

## Abstract (v5 PDF)

> Whether every entangled state with a non-positive partial transpose (NPT) can be distilled is a long-standing open problem of entanglement theory. It reduces to the Werner states ρ(d, α), which for d ≥ 3 and −1/2 ≤ α < −1/d are NPT but cannot be distilled from one copy; if one of them stays undistillable from every number of copies, NPT bound entanglement exists. We prove that for every d ≥ 3 the state ρ(d, α) is three-copy distillable if and only if α < −1/2, the threshold known for one and two copies, so a third copy does not help. In every dimension we also prove four-copy undistillability for α ≥ −79/160 and five-copy undistillability for α ≥ −9/20, and improved bounds of order 1/k for k ≥ 6 copies. The proofs use a criterion of Costa Rico and computer-verified certificates for quartic moment relaxations that hold for all large dimensions at once; for many copies they combine the resulting inequalities with known partial-trace inequalities. Whether −1/2 remains the threshold from four copies on is open.

## Zenodo description (v5, abridged)

The record describes the same results: three-copy distillability iff α < −1/2 for all d ≥ 3; four-copy undistillability for α ≥ −79/160 and five-copy for α ≥ −9/20 in all dimensions; for qutrits, −4979/10000 and −47/100; k ≥ 6 copies for α ≥ −11/(5k). It says the proofs are "exact certificates for fourth-moment semidefinite relaxations whose data are polynomial in 1/d", that "for qutrits, exact certificates at d = 3 give the sharper four- and five-copy bounds", and that the proofs "rely on the packages: Python programs that check each certificate in exact or ball arithmetic, mostly with python-flint". It also says the Lean formalizations "re-prove the four-copy qutrit bound and the three-copy inequality for d = 3, …, 8".

## Main theorems (v5 PDF, quoted)

- **Thm 1.1 (3 copies, all d).** "Let d ≥ 3 and α ∈ [−1, 1]. The state ρ(d, α) is three-copy distillable if and only if α < −1/2." Equivalent to Thm 1.2: for rank ≤ 2 C on H1⊗H2⊗H3, q3(C) := Σ_J (−1/2)^{|J|} ‖Tr_J C‖²_F ≥ 0, where the constant 1/2 is sharp when every H_i has dimension ≥ 2. Proof: the d ≥ 9 case comes from one certificate with polynomial entries in s = 1/d (Thm 5.5); smaller d come from Lemma 2.3(a) (dimension monotonicity).
- **Thm 1.3 (4 and 5 copies, all d ≥ 2).** "The state ρ(d, α) is four-copy undistillable for every α ∈ [−79/160, 1] and five-copy undistillable for every α ∈ [−9/20, 1]." Proved for large n (n ≥ 1.25·10⁹ for four copies, n ≥ 10¹⁰ for five) by one limiting certificate with an explicit residual bound; smaller d by zero padding.
- **Thm 1.4 (qutrits, d = 3).** "The qutrit state ρ(3, α) is four-copy undistillable for every α ∈ [−0.4979, 1], and five-copy undistillable for every α ∈ [−0.47, 1]." Proof is Section 8: Prop 8.1 states "For every C of rank at most two, q4(4979/10000, C) ≥ 0 on (C³)^⊗4 and q5(47/100, C) ≥ 0 on (C³)^⊗5", via exact rational certificates at d = 3 (slack form, Lemma 3.6).
- **Thm 1.5 (k ≥ 6, all d ≥ 2).** k-copy undistillable for α ∈ [−11/(5k), 1]; for k ≥ 9 also α ∈ [−56/(25k), 1]. Obtained from a linear program over averaged partial-trace norms (Section 9).
- **Endpoint α = −1/2.** Only k ≤ 3 is settled. The paper says the endpoint is open for k ≥ 4.

Table 1 (v5) for d = 3: k = 1,2,3: −1/2; k = 4: −0.4979; k = 5: −0.47; k = 6: −11/30; k ≥ 7: dash (at or above −1/d, so PPT, adds nothing).

## Direct answers

**Is the qutrit case d = 3 proved in full for 4 copies?** Yes, for α ∈ [−0.4979, 1], in the sense that Prop 8.1 proves q4(4979/10000, C) ≥ 0 for every rank-≤2 C on (C³)^⊗4 with exact certificates. This covers the full range α ≥ −0.4979 by monotonicity in t. It does not cover the endpoint α = −1/2. The paper says the relaxation gives a threshold "about 0.49793" (complete four-replica relaxation) and "about 0.49701" (smaller one). So the −0.4979 bound is quite close to the limit of this method, but the window −1/2 ≤ α < −0.4979 stays open for four copies at d = 3.

**Is the qutrit case d = 3 proved in full for 5 copies?** Yes, for α ∈ [−0.47, 1], by the same method: q5(47/100, C) ≥ 0 for every rank-≤2 C on (C³)^⊗5, with an exact certificate (slack ν = 2.006 × 10⁻³ against an error term of 3.51 × 10⁻⁹, Section 8). The window −1/2 ≤ α < −0.47 is not covered at d = 3. The endpoint is not covered.

**Remark 10.1 (negative value at d = 3, endpoint).** In v4 and v5 (Remark 12.1 in v3). At t = 1/2 and d = 3, the four-copy relaxation, computed in floating point, has value −2.61 × 10⁻³ (three families of §3), −1.87 × 10⁻³ (with the second coupled Gram block), and −1.31 × 10⁻³ (complete four-replica relaxation). The author writes: "so by these computations it cannot certify q4(1/2, ·) ≥ 0." The two-replica profile of the optimal pseudo-moment is "within 1.03 × 10⁻³" of that of a physical zero, and "local minimization of q4(1/2, ·) started near this point finds no negative value". The author concludes "the negative values most likely come from a gap of the relaxation, not from a negative value of q4". A six-replica relaxation (about 10⁹ orbit coordinates at d = 3) is "out of reach". So the endpoint for four copies at d = 3 is not settled, and no negative q4 at the endpoint is claimed. (The v5 Remark 10.1 says exactly this. v3's Remark 12.1 gives the same numbers to more digits: −2.614247 × 10⁻³, −1.867209 × 10⁻³, −1.307412 × 10⁻³.)

**Whether the proof is computer-assisted, floating point or exact.** Computer-assisted. The main theorems depend on certificates and checks listed in Table 2 (Appendix A). Each row is marked "exact", "exact, multi-modular", "exact and interval arithmetic", "midpoint-radius arithmetic", or "exact, with floating-point cross-checks". For the qutrit steps: V7 (four qutrit copies) and V8 (five qutrit copies) are "exact" (positive semidefiniteness, residual sums and slack). V9 is "an independent audit of V7 and V8, exact, with floating-point cross-checks". Floating point was used to find the solutions and as evidence (the paper: "Floating-point computations serve only as independent checks and as evidence"). The Section 8 certificates are rational with exact verification. The k ≥ 6 LP step (V13) uses "exact and interval arithmetic". Lean 4 formalizations exist for: the three-copy inequality for d = 3…8 (kernel only, no native_decide, in v3-v5); and the four-copy qutrit bound (slices evaluated with `native_decide`, so the trusted base includes the Lean compiler). The five-copy results, the four-copy bound in all d, and d ≥ 9 for three copies are not formalized.

**Relaxation and certificate method (for the record).** Quartic moment relaxation (after Anonymous, Zenodo 10.5281/zenodo.23134454, the qutrit three-copy paper). Exact rational certificates are obtained by rounding a primal-dual interior-point solution and solving exactly for the equality coefficients. Positive semidefiniteness is checked exactly.

**Remaining qualifiers.** Certificates are for every rank-≤2 C (Prop 8.1 states this explicitly); this is not a subclass.

## Dimension summary (v5 unless stated)

| Copies | Claim | Dimensions | Endpoint α = −1/2 |
|---|---|---|---|
| 3 | 3-copy distillable iff α < −1/2 (Thm 1.1) | all d ≥ 3 (d ≥ 9 by one polynomial-in-1/d certificate; d = 3…8 also in Lean; v3 gives exact certificates for d ≤ 16) | proved (the threshold itself) |
| 4 | undistillable for α ≥ −79/160 (Thm 1.3) | all d ≥ 2 (limiting certificate, n ≥ 1.25·10⁹, plus zero padding) | open |
| 4 | undistillable for α ≥ −0.4979 (Thm 1.4) | d = 3 only (exact certificates) | open (about 0.49793 is the relaxation limit) |
| 5 | undistillable for α ≥ −9/20 (Thm 1.3) | all d ≥ 2 (n ≥ 10¹⁰) | open |
| 5 | undistillable for α ≥ −0.47 (Thm 1.4) | d = 3 only (exact certificates) | open |
| k ≥ 6 | undistillable for α ≥ −11/(5k) (Thm 1.5) | all d ≥ 2 | open |

## Version differences of note

- v1 had only the d = 3 qutrit three-copy result as "settled by an archived certificate" (cited) and the four- and five-copy bounds. v2 added the all-d five-copy bound. v3 added the zeros-of-the-endpoint-form work (§11) and the "endpoint open from four copies on" framing, and gave exact certificates for d ≤ 16 and the full 3-copy result for all d.
- v4 and v5 have the same core results. v5 adds Remark 10.1 wording and the supplement changes listed above.

## MacCormack and Bao (23 Oct 2026), "Three copies of the Werner state: the sharp curve in dimensions three and four and a bound in every dimension"

Not found.
- Zenodo record search for the title phrase "Three copies of the Werner state": one hit, a 2026-11-26 Lean paper by Sugui, Mar Allen (10.5281/zenodo.24548702). Unrelated.
- Zenodo search for "sharp curve" with "Werner" in the title: no hits.
- Zenodo author-name search for MacCormack: unrelated hits only.
- arXiv API: no entries for "Werner state" with MacCormack, or for Werner with author Bao.
- Crossref bibliographic search: no relevant hits.

No record was found, so no claims about that paper are made here.

## Sources

- Zenodo API: `https://zenodo.org/api/records/23604343`, `…/23604344`, `…/23642736`, `…/23682914`, `…/23718035`, `…/23992387`; file downloads under `…/files/werner_copies.pdf/content` and `…/files/werner_copies_supplement.pdf/content`.
- Zenodo record search with `conceptrecid:23604343&all_versions=true`.
