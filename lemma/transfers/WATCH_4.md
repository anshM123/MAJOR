# WATCH_4: competitor check, 29 Nov 2026 (run at 22:36 UTC)

This is a competitor check only. No calculations were done. Quotes are verbatim from the Zenodo API metadata and the arXiv API Atom feed. Raw responses are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/w4/`.

## Bottom line

| Flag | Result |
|---|---|
| (a) NPT bound entanglement for d < 8 | **No.** |
| (b) Qutrit Werner endpoint (α = −½, d = 3) for ≥ 4 copies or all copies | **No.** |
| (c) Unrestricted four-copy endpoint result in any dimension | **No.** |
| (d) Compression or "thin copy" reduction lemma for the endpoint inequality | **No.** |

Since 2026-11-29T21:30Z, the only relevant new Zenodo record is Gao 24663540, created at 21:37:58Z. WATCH_3 §1 already covered it. There are no new relevant arXiv quant-ph papers after 2611.34921 (Faisal, 25 Nov). Anand 24643490 is still restricted, with no public content.

---

## 1. Zenodo

**Query:** `https://zenodo.org/api/records?q=(<term>) AND created:[2026-11-29T21:30:00 TO *]&sort=newest&size=25`. The date filter worked. As a cross-check, each term was also queried without the date filter, newest first.

| Term | Hits since 21:30Z | Relevant |
|---|---|---|
| "bound entanglement" | 1 | 24663540 (Gao) |
| Werner | 1 | 24663540 (Gao) |
| NPT | 1 | 24663540 (Gao) |
| undistillab* | 0 | none |
| "endpoint inequality" | 0 | none |
| "partial trace inequality" | 0 | none |
| Faisal | 1 | 24663540 (Gao) |
| qutrit | 0 | none |

I also ran supplementary queries over the same window:
- entangle* (5 hits), distillab* (1), distillation (2), quantum (28), "Werner state*" (0), copies (4), compression (6).
- The only relevant hit in any of them was again 24663540.
- Off-topic hits included:
  - Moya, "The area law and the volume factor…"
  - Chinitz, "Entropic Scalar EFT…"
  - Yu, Yi, "Logarithmic crossover and optimal block size in Fourier photon distillation"
  - assorted unrelated physics and notebook records

### 24663540: Gao, Leo Yiyang (created 2026-11-29T21:37:58Z, modified 21:37:58Z)

- **Title:** "NPT entanglement with zero distillable secret key: Exact Werner certificates and a shield-independent converse"
- **File:** `NPT-Werner-States-Sharp-Privacy-Bound.zip` (424,827 bytes)
- **Description (verbatim):**
  - "Building on the certificate framework introduced by Islam Faisal (arXiv:2611.34921), we present explicit rational Werner-state certificates in local dimensions 8, 12 and 24 and derive a shield-independent converse for secret-key distillation."
  - "The principal claimed result is a sharp upper bound of 1/m on the acceptance probability of an ideal m-dimensional private-state test under arbitrary finite-copy LOCC processing and postselection. This establishes, for the certified states, vanishing distillable secret key despite negative partial transpose."
  - "The results have undergone internal AI-assisted cross-checking but have not yet received independent human verification or formal peer review."
- **Relevance:**
  - The record claims dimensions 8, 12 and 24 only (WATCH_3 also quotes "In every dimension D ≥ 24 …" from the PDF). That is not d < 8.
  - It makes no qutrit endpoint claim.
  - It makes no four-copy endpoint claim.
  - It has no compression or thin-copy lemma.

### Newest older records (no date filter), for context only (all already in WATCH_3 or earlier)

- 24627728, Xiong, created 2026-11-28: "Strong Completely Positive Completions, Common Subspace Interpolation, and Multi-Copy Werner Endpoint Inequalities". WATCH_3 quotes it: "The unrestricted four-copy inequality and its extension to every copy number remain open."
- 24114803, Yan, Yancun, created 2026-11-10: "Grouped endpoint forms and a sharp interior law for the Werner distillability inequalities".
- 23992370, Tomar, created 2026-11-06: "Equality cases and every-copy results for the Werner endpoint inequality".
- 23992387, Tomar, created 2026-11-06: "Undistillability of Werner states from three, four and five copies".
- 23134454, Anonymous, created 2026-10-04: "Three-copy undistillability of the boundary qutrit Werner state".
- 23178611, Wang, Xinjun, created 2026-10-06: "Dimension Lifting of Finite-Copy Werner Undistillability".
- 21687943, Gershuni, Elazar, created 2026-07-29: "A Sharp Rank-r Partial-Trace Inequality". This is the only hit for "partial trace inequality".
- 24658458, Yu, Yi, created 2026-11-29T17:32Z: "Partial results on the most nonprojective qutrit measurement". This is the newest qutrit hit and is off-topic.

These records predate the 21:30Z window. This watch did not re-read their contents.

---

## 2. arXiv API (quant-ph)

**Query:** `cat:quant-ph AND (abs:"bound entangle*" OR abs:"bound entangled" OR abs:"bound entanglement" OR ti:Werner OR abs:distillab* OR abs:NPT OR abs:"partial trace inequality")`, with `sortBy=submittedDate`, descending, 40 results. The query matched 563 papers in total. I also ran a `sortBy=lastUpdatedDate` check to catch replacements.

The newest submissions are all already known:
- **2611.34921v1** (2026-11-25), Islam Faisal, "Bound Entanglement with Negative Partial Transpose Exists". Abstract: "We show that the Werner state $ρ= (23 I - 3\,\mathrm{SWAP})/1448$ on $\mathbb{C}^8 \otimes \mathbb{C}^8$ has a negative partial transpose and is bound entangled: no LOCC protocol can distill entanglement from any number of copies of $ρ$ …" The claim is at d = 8 and is already known.
- 2611.34872v1 (2026-11-25), Kitzinger et al., "Bound magic in multi-qubit systems". Off-topic (magic, not entanglement).
- 2611.33284v1 (2026-11-24), Mathé et al., "Structure-factor witnesses of thermal entanglement…". Off-topic.
- 2611.30097v1 (2026-11-23), Singh et al., "Positive-partial-transpose structure of completely entangled subspaces and their complements". About PPT states on CES. It is not NPT Werner work.
- Older relevant entries in the top 40, all predating November:
  - 2608.08836v2, Tabia et al., "Two-copy distillability of one-copy-undistillable negative-partial-transpose states in every dimension"
  - 2608.02647v1, Wu et al., "Sharp Plucker Geometry for Three-Copy Werner Distillation"
  - 2607.24479v1, Bharti et al., "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions"
  - 2607.24309v1, Fraser et al.
  - 2607.23416v1, Song et al.
  - 2607.21367v3, Fu et al., "A solution to 2-copy distillability of Werner states"

The lastUpdatedDate check found two replacements dated 2026-11-25: 2605.19530v3 ("Construction of three-qubit positive-partial-transpose entangled states of rank four") and 2605.19182v3 ("Ancilla-Assisted Quantum Process Tomography using Bound entangled states"). Neither is relevant.

**Result:** the arXiv API shows nothing new after 25 Nov.

---

## 3. Zenodo 24643490: Anand, Prince, "NPT Bound Entanglement"

- API `https://zenodo.org/api/records/24643490`:
  - It returns `"access_right": "restricted"`.
  - The metadata keys are only title, doi, publication_date, access_right, creators, resource_type, license and relations. There is no `description` field.
  - `files` is empty (`[]`).
  - Stats: views 1, downloads 0.
- Created 2026-11-29T05:38:26Z. Modified 05:38:26Z, so it has not been changed since creation.
- `/api/records/24643490/files` returns HTTP 403.
- The HTML page loads (HTTP 200) but has no description section and shows "Restricted".
- `/api/records/24643490/versions` returns 404, and the version relation shows a single version.

**Result:** there is still no public content, so its claims are unknown.
