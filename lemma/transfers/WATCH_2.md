# WATCH_2 - competitor watch

Run date: 2026-11-29 (UTC). Sources: Zenodo REST API (`/api/records`, `/api/records/{id}`, `/api/records/{id}/versions`) and arXiv API (`https://export.arxiv.org/api/query`). Quotes are verbatim from fetched text. No calculations performed.

## 1. Zenodo search (created in last 48 h, terms as specified)

Query: `"bound entanglement" OR Werner OR NPT OR undistillab* OR Faisal OR "Lemma 5" OR "separable map" OR qutrit`, sort=newest, size=25. Raw result: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/zen_search.json`

Hits dated 2026-11-27 or later (10 of 25 returned; the other 15 are dated 2026-11-26 or earlier, or are 1987/2019/2025 items with name matches such as "Werner" as a surname):

| Zenodo ID | Date | Title | Author | Matched term(s) | Relevant? |
|---|---|---|---|---|---|
| 24658458 | 2026-11-29 | Partial results on the most nonprojective qutrit measurement | Yu, Yi | qutrit | Qutrit, but a SIC/POVM measurement paper, not the qutrit α endpoint. No flag. |
| 24650353 | 2026-11-29 | Ordering Dynamics in High-Dimensional Phase Spaces: Exact Gaussian Shear Scaling and a Linear-Gaussian Ornstein-Uhlenbeck Benchmark | Wu, Yingchuan | "Lemma 5" | No. Its Lemma 5 is a Wick pairing enumeration ("pairing enumeration behind Lemma 5 / Table A.1"). Not Faisal's Lemma 5. No flag. |
| 24642189 | 2026-11-29 | Quantum-Chemistry-Guided United-Atom Force Field for Polydimethylsiloxane ... | Li, Hongtao et al. | NPT (ensemble) | No. Force-field paper. |
| 24647114 | 2026-11-29 | Pretrained time-series forecasting models on African disease surveillance data ... | Almisned, Faisal Abdulaziz et al. | Faisal (first name) | No. |
| 24646558 | 2026-11-29 | Consumer Protection in E-Learning: Implications for Government Authority | Fidela Aulia; Achmad Faisal | Faisal (first name) | No. |
| 24607972 | 2026-11-27 | Code for: When should AI wait for the river? | Hossain, Faisal | Faisal (first name) | No. |

Other in-window hits (MonitorEO 24649714, 24633792, 24577852, 24621002) matched none of the terms in title or description.

Relevant claims found: none on Zenodo in the 48 h window.

Flag checks:
- NPT bound entanglement in d < 8: none found on Zenodo in window.
- Extension of Faisal's Lemma 5 to sums of product maps: none found on Zenodo in window.
- Qutrit endpoint alpha = -1/2 for k >= 4 copies: none found on Zenodo in window.

PDF downloads: none. The only in-window artifacts with files were zip archives or scripts (24658458 `hesse_sic.zip`, 409266 bytes; 24647114 two zips; 24650353 scripts). They are not PDFs, so they were not downloaded or executed. The folder `.../scratchpad/lit31/` was not created.

## 2. Re-check Zenodo 24643490 (Anand, "NPT Bound Entanglement", restricted)

- `access_right`: restricted
- `status`: published
- `created`: 2026-11-29T05:38:26.688529+00:00; `modified`: 2026-11-29T05:38:26.950774+00:00
- `files`: [] (empty)
- `description`: None (empty)
- `conceptrecid`: 24643489

No public version or description has appeared.

## 3. Versions API

| Zenodo ID | Versions returned | Record created | Publication date | Access | Title (verbatim) |
|---|---|---|---|---|---|
| 24646536 | 1 | 2026-11-29T08:04:39.006721+00:00 | 2026-11-27 | open | "Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrie..." |
| 24642264 | 1 | 2026-11-29T04:14:00.799688+00:00 | 2026-11-27 | open | "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d >= 8 N..." |
| 24642256 | 1 | 2026-11-29T04:13:35.361663+00:00 | 2026-11-27 | open | "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Theta(1/sqrt..." |
| 24610109 | 1 | 2026-11-27T23:04:25.608651+00:00 | 2026-11-28 | open | "Faisal's one-copy certificate for NPT bound entanglement: an exact check, a further Werner state in..." |

Each versions list returned only the record itself, so no further versions of these four were found.

## 4. arXiv (quant-ph, sortBy=submittedDate, descending, max 40)

Query: `cat:quant-ph AND (ti:"bound entangle" OR abs:"bound entangle" OR ti:Werner OR abs:Werner OR ti:distillab* OR abs:distillab* OR ti:"partial trace inequality" OR abs:"partial trace inequality" OR ti:NPT OR abs:NPT)`. Returned 25 entries in total. Entries dated 2026-11-25 or later: 2.

**arXiv 2611.34921v1** (2026-11-25), "Bound Entanglement with Negative Partial Transpose Exists", author Islam Faisal. Abstract, verbatim: "We show that the Werner state $ρ= (23 I - 3\,\mathrm{SWAP})/1448$ on $\mathbb{C}^8 \otimes \mathbb{C}^8$ has a negative partial transpose and is bound entangled: no LOCC protocol can distill entanglement from any number of copies of $ρ$, and even with separable operations the fidelity of a two-qubit output with a Bell state never exceeds $(1+\sqrt{2})/4 \approx 0.604$. It follows that distillable entanglement is neither additive nor convex."

**arXiv 2611.34872v1** (2026-11-25), "Bound magic in multi-qubit systems" (Kitzinger, Eisert, Kunjwal). Not entanglement; it matched the query only through the abstract's use of "bound". No flag.

The query returned no other entries from 2026-11-25 onward. Earlier entries (2611.24473, 2610.02997, 2609.39141 and others) fall before the window and are not reported.

## Flags

- **NPT bound entanglement claim at d = 8 (arXiv 2611.34921, Islam Faisal).** The claim is in C^8 x C^8, not d < 8, so it does not meet the d < 8 flag. It is still a direct competitor claim: an NPT bound-entangled Werner state at the same d = 8 threshold that the Zenodo records above (24642256, 24642264) are about. Whether the author is the same "Faisal" as the Zenodo record 24610109 is not established by the fetched text.
- No claim of NPT bound entanglement in d < 8 found.
- No extension of Faisal's Lemma 5 to sums of product maps found.
- No claim about the qutrit endpoint alpha = -1/2 for k >= 4 copies found.

## Answer

New competitor claims: **yes** (one). arXiv 2611.34921 claims NPT bound entanglement for the Werner state on C^8 x C^8 at d = 8, not d < 8.
