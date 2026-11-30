# TRANSFERS44: n-copy undistillability ranges at d = 3

Convention. ρ_t ∝ I − tF, so α = −t in Tomar and Fraser et al. (ρ(d,α) ∝ I + αF). EP_n(t): q_n(t,C) ≥ 0 for every rank-≤2 C on n copies. Converting an α-bound α ≥ −x gives t ≤ x.

Checked: abstract-level only unless marked "full text". No full theorem statements were retrieved from any arXiv or Zenodo page (the Zenodo PDF was not rendered). Entries marked "draft" come from the research repo and are unverified.

## Table (best known t-bound for EP_n, d = 3 unless stated)

| n | Best known t-bound | Covers t = 0.4? | Source (status) |
|---|---|---|---|
| 1 | t ≤ 1/2 | yes | Standard 1-copy threshold. My check: |TrC|² ≤ 2‖C‖² for rank ≤ 2 gives q_1 ≥ 0 iff t ≤ 1/2. |
| 2 | t ≤ 1/2, all d ≥ 2 | yes | Fraser–Huber–Pozsgay–Vona arXiv:2607.24309 (abstract: "two-copy undistillable … iff α ≥ −1/2"). Also Bharti et al. 2607.24479, Song–Chen 2607.23416, Fu–Gao–Park 2607.21367 (abstract). My check: the r = 2 partial-trace inequality ‖tr₁C‖² + ‖tr₂C‖² ≤ 2‖C‖² + ½|trC|² gives EP_2(t) for all t ≤ 1/2, since (1−t)(1−2t) ≥ 0. |
| 3 | t ≤ 1/2, all d ≥ 3 (claimed) | yes | Tomar Zenodo 10.5281/zenodo.23992387 (abstract: "three-copy distillable iff α < −1/2 for all d ≥ 3"). Conflict: Wu–Zou arXiv:2608.02647 call the three-copy endpoint "unresolved" for the non-normal sector. Draft: MacCormack–Bao α ≤ 37/80 (t ≤ 0.4625), every d, not checked. |
| 4 | t ≤ 0.4979 (d = 3); t ≤ 79/160 = 0.49375 (all d) | yes | Tomar, Thm 1.4 and Thm 1.3, Prop 8.1 (exact certificates; abstract plus TOMAR26A.md). Repo four-replica-notes/FOUR_COPY_THEOREMS.md: q_4 ≥ 0 for Hermitian rank-2 C, computer-assisted, unpublished. |
| 5 | t ≤ 0.47 (d = 3); t ≤ 9/20 = 0.45 (all d) | yes | Tomar, Thm 1.4 and Thm 1.3 (abstract). |
| 6 | t ≤ 11/30 ≈ 0.367 (all d) | no | Tomar, Thm 1.5 (k ≥ 6: t ≤ 11/(5k)). Draft (unverified): 5-copy budget gives t ≤ 1087/2441 ≈ 0.4453. I reproduced this arithmetic. |
| 7 | Tomar: 11/35 ≈ 0.314 (adds nothing) | no (published) | Draft (unverified): 3-copy budget gives t ≤ 2/5 exactly; 5-copy budget gives ≈ 0.428. |
| 8 | none published | no (published) | Draft (unverified): 5-copy budget gives ≈ 0.4156. |
| 9 | none published | no (published) | Draft (unverified): 5-copy budget gives ≈ 0.4060. |
| ≥ 10 | none | no | Draft 5-copy budget gives ≈ 0.398 at n = 10, just below 0.4. |

Answer to the question. t = 2/5 is covered by published or preprint sources for n = 1 to 5. It is not covered by any source I could check for n = 6. The draft (copy-amplification/README.md, unverified) would reach n ≤ 9.

## n-dependent windows

- Tomar k ≥ 6: t ≤ 11/(5k). Below 1/3 for k ≥ 7, so it adds nothing there.
- Draft: t ≤ 1/3 + 0.664/n for n ≥ 24 (unverified).
- Qi–Gupur–Wu–Guo arXiv:2402.18037: a d-independent N-undistillability bound. Formula not retrieved.
- Bharti et al. 2607.24479 (abstract): α ≥ −γ_k for k-copy undistillability, γ_k > 0 unspecified.

## Classic sources (no Werner n-copy window in abstract)

- DiVincenzo et al. quant-ph/9910026 (PRA 61, 062312): a two-parameter family ρ_bc, not Werner. The abstract says no extraction from any number of copies using 2⊗2 projection.
- Dür et al. quant-ph/9910022: no Werner window in the abstract.
- Pankowski et al. arXiv:0711.2613: two-copy overlap bound c < 3/4 for one specific state.
- Watrous quant-ph/0312123: existence result, no Werner window.

## Research repo (read-only): fixed-t claims

- support-and-projector-notes/NOTES.md:1200 says "EP_n itself is proved only for n ≤ 3", and that [T1] (Tomar) reaches 0.4979 and 0.47 at n = 4, 5. This matches the table.
- Repo README: EP_4 holds for Hermitian rank-2 C (computer-assisted). The full four-copy endpoint for different-plane range and co-range is open.
- OBSTRUCTIONS.md:206 and orbit-notes: at t = 0.4, n = 2, some sharper forms or relaxations are tight or fail. These are not EP_n.
- README:84: "star graphs refute it exactly (eight copies, t = 2/5)". This refutes a sharper form, not EP_8. The endpoint form remains.

## BLOCKED (accessed abstract only, or not accessed)

- Full texts not retrieved: arXiv 2607.21367, 2607.23416, 2607.24309, 2607.24479, 2608.02647, 2608.08836; Zenodo 10.5281/zenodo.23992387 (werner_copies.pdf not rendered); arXiv quant-ph/9910026, quant-ph/9910022, 0711.2613, quant-ph/0312123.
- Formula not retrieved: Costa Rico arXiv:2310.05726; Qi et al. arXiv:2402.18037 (https://arxiv.org/abs/2402.18037).
- Not checked, named only in local notes or draft: MacCormack–Bao; Liu–Qiao; anonymous Zenodo three-copy deposit.
- Local transfer files were grep'd, not read in full.
