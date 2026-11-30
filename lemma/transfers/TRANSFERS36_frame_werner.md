# TRANSFERS36: literature handles on the frame-compensation inequality (Werner endpoint, n copies)

Scope: find and quote exact statements; verify each against arXiv. No derivations. Nothing was committed.

**Bib note.** `/home/user/MAJOR/writeup/refs_npt.bib` does not exist. The bib is at `/home/user/MAJOR/lemma/writeup/refs_npt.bib`. I read that file and skipped the entries already present there.

## Bottom line

No source found proves the diagonal-vs-off-diagonal frame inequality
`E_x q(X(xx†)) < 6 E_{x⊥y} q(X(xy†))` for general n. The closest handles are:

1. Song–Chen, Prop. 8: the rank-one case of the n-copy endpoint form holds for every n.
2. Bharti–Gajjala–Haug, Thm 8.3: rank-two cores supported on at most two copy blocks give nonnegativity for every k.
3. Fu–Gao–Park, Sec. 3: the 2-copy proof splits the Schur complement into diagonal, off-diagonal and transverse terms.

The n-copy endpoint is still open in all three papers.

## 1. Criterion and n-copy status (verified in full text)

**Costa Rico (2023/2025), arXiv:2310.05726; LMP 115, 47.** Abstract-level only. It translates Werner distillability into partial-trace inequalities and gives a dimension-free 2-distillability bound. I did not extract its Theorem 1 text. Bharti et al. cite it as the source of the k-copy criterion (their Prop. 2.2 is attributed to "[5, Theorem 1]").

**Song–Chen, arXiv:2607.23416 (PDF text extracted).**
- Thm 1 (their restatement of the k-copy criterion, attributed to refs [45, Thm 1] and [46, Thm V.1]): for `q^(n)_α(C) := Σ_{J⊆[n]} α^{|J|} ‖Tr_J C‖²_F`, the Werner state ρ_{α,d} is n-copy distillable iff there is `C ∈ L((C^d)^{⊗n})` with `rank C ≤ 2` and `q^(n)_α(C) < 0`, for `−1 ≤ α ≤ 1`.
- Prop. 8: "If C ∈ L(H) has rank one, then q^(n)_{−1/2}(C) ≥ 2^{−n} ‖C‖²_F > 0." Proof: swap trick and `I − F_k/2 ≥ I/2`.
- Sec. IV: "It remains to treat rank-two matrices... A proof for arbitrary n should therefore control these sectors collectively."
- *Relevance.* The rank-one case holds for every n, so any n-copy failure must come from rank-two C. Their swap-parity decomposition is the natural place to put the diagonal/off-diagonal split.

**Fu–Gao–Park, arXiv:2607.21367 v3 (PDF text extracted).**
- Thm 1.1: "For every d ≥ 2, the Werner state ρ_α is 2-copy undistillable if and only if −1/2 ≤ α ≤ 1."
- Sec. 3 (Proof of main theorem): "We then relate the diagonal, off-diagonal, and transverse terms in that Schur complement by the value, first derivative, and second variation of the Hilbert–Schmidt norm..." Lemmas 3.2–3.4 treat these pieces.
- *Relevance.* This is the closest existing analogue of the frame split: diagonal, off-diagonal and transverse terms with Hilbert–Schmidt-orthonormal pairs `(V1,V2)`. It is strictly 2-copy and does not state a Haar average.

**Bharti–Gajjala–Haug, arXiv:2607.24479 (PDF text extracted).**
- Thm 1.1 (sharp rank-two partial-trace inequality): for `rank C ≤ 2`, `‖Tr_U C‖²₂ + ‖Tr_V C‖²₂ ≤ 2‖C‖²₂ + ½|Tr C|²`. Sharp when dim U, dim V ≥ 2.
- Prop. 2.2: k-copy criterion, attributed to Costa Rico [5, Thm 1].
- Thm 8.3: "Let C be nonzero with rank C ≤ 2 and suppose it admits a factorization (77). If every factor of rank two is supported on a block of cardinality at most two, then q_k(α, C) ≥ 0 for every α ∈ [−1/2, 1]."
- Sec. 1: the method "proceeds through a block-operator inequality and a variational analysis of diagonal, off-diagonal, ..."
- *Relevance.* Thm 8.3 is a tensor-structure handle. If the rank-two part of the frame vectors acts on at most two copy blocks, the n-copy inequality follows from the 2-copy theorem. It also explains why a proof must use the specific structure.

**Müller-Hermes–Reeb–Wolf, arXiv:1502.05630 (PDF text extracted).**
- Thm 2: "There are no non-trivial tensor-stable positive maps P: M₂ → M_d or P: M_d → M₂ for any d ∈ ℕ."
- Thm 3: one-parameter Werner-based family `P_p := W_p ⊗ ϑ_d ∘ W_p`.
- Thm 4: a non-trivial tensor-stable positive map implies NPPT bound entanglement.
- *Relevance.* This gives the tensor-stability framing. Tensor-stable 2-positivity of the reduction-type family is the open endpoint question. It does not give the frame inequality directly.

**Watrous, quant-ph/0312123 (PDF text extracted).** Thm 1: for d ≥ 3 and n ≥ 1 there is a d²⊗d² state that is distillable but not n-distillable. This is a state-existence result, not a tensor-power map lemma. Weak handle.

**Pankowski–Piani–Horodecki–Horodecki, arXiv:0711.2613 (PDF text extracted).** Thm 1 (d = 4): `sup_{X∈X_d}(σ₁² + σ₂²) ≤ 1/2`, a singular-value bound on a restricted class of normal operators. Thm 2: rank-two states in SR₂ satisfy the half-property when subsystem overlaps are at most d². *Relevance.* A singular-value bound on rank-two operators, but not for n copies.

**Dür–Cirac–Lewenstein–Bruß, quant-ph/9910022 (PDF text extracted).** No Werner or n-copy theorem found in the extracted text. Only the abstract statement "non-positivity of the partial transpose ... is not a sufficient condition" was located. No handle.

**DiVincenzo et al., quant-ph/9910026 (PDF text extracted).** Thm 1 gives the distillability reduction in terms of composed positive maps. Lemma 2 gives a projection recasting. *Relevance.* The projection lemma is the standard reduction to 2×2 and 2×n projections. No tensor-power map statement.

**Clarisse, quant-ph/0403073 (PDF text extracted).** Thm 1 (Horodecki et al.) and Thm 2 (DiVincenzo et al.): two-positive-map and Schmidt-rank-2 characterisations of 1-distillability. Thm 3 is the main theorem on one-distillable states. *Relevance.* Background only; no n-copy frame statement.

**Størmer, "Tensor powers of 2-positive maps," J. Math. Phys. 51, 102203 (2010), doi:10.1063/1.3497628.** Journal metadata verified via Crossref in the bib. No arXiv preprint found by search. Full text not accessed. See BLOCKED.

## 2. Frame averages and Haar-type formulas

No source found gives `E_x xx†⊗xx†` or `E_{x⊥y} xy†⊗yx†` in the form needed here, nor a Haar-average proof of a distillability inequality. Fu–Gao–Park and Bharti et al. use Hilbert–Schmidt-orthonormal pairs and Schur complements, not Haar averages over rank-one vectors.

## 3. Verified 2025–2026 preprints (abstracts or full text as noted)

- **Fu–Gao–Park, arXiv:2607.21367 v3**: full text read (see §1).
- **Song–Chen, arXiv:2607.23416**: full text read (see §1).
- **Fraser–Huber–Pozsgay–Vona, arXiv:2607.24309**: abstract only. Its partial-trace inequality is for general rank-at-most-r matrices, not rank-two vectors or frame averages.
- **Bharti–Gajjala–Haug, arXiv:2607.24479**: full text read (see §1).
- **Wu–Zou, arXiv:2608.02647**: abstract only. Three-copy "exterior-square" inequality for orthonormal tripartite vectors. No formula extracted.
- **Tabia–Chen–Hsieh, arXiv:2608.08836**: abstract only. Schmidt-rank-two tight-frame witness for two copies. Relevant to frame ideas, but 2-copy.
- **Costa Rico, arXiv:2310.05726**: abstract only.
- **Müller-Hermes–Reeb–Wolf, arXiv:1502.05630**: full text read for Thms 1–4 (see §1).
- **Horodecki–Rudnicki–Życzkowski, arXiv:2002.03233** ("Five open problems in quantum information", 8 Feb 2020): verified as an arXiv ID. Problem 5 concerns 2-copy distillability of a two-ququart Werner state; problem text not extracted. The bib entry `horodecki2022` lists only the PRX Quantum DOI and should gain `eprint = {2002.03233}`.

No 2025–2026 n-copy Werner paper beyond the bib entries was found in two extended searches.

## 4. Noted discrepancies

- Fu–Gao–Park's 2-copy result is phrased as "2-copy distillable iff 1-copy distillable". Song–Chen and Bharti et al. give the threshold as α ≥ −1/2 (undistillable). These agree, since Werner states are 1-copy distillable exactly when α < −1/2. Not a conflict.
- The search summary for Fu–Gao–Park mentioned a "Park" paper with a different threshold. This is a snippet paraphrase and was not confirmed.
- Costa Rico's arXiv v1 title in the bib is "New partial trace inequalities and distillability of Werner states", and the bib entry is consistent with that.

## BLOCKED

- **Størmer 2010 full text**: no arXiv preprint found. Journal page: https://doi.org/10.1063/1.3497628
- **Dür et al. quant-ph/9910022**: extracted text does not contain the Werner/n-copy statements. The arXiv PDF was downloaded to `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/t36/quant-ph_9910022.txt`. If the Werner section is in an image or appendix, it needs a manual check.
- **Costa Rico arXiv:2310.05726 Theorem 1 text**: WebFetch returned abstract only; PDF not extracted.
- **Fraser et al. 2607.24309, Wu–Zou 2608.02647, Tabia et al. 2608.08836 full texts**: abstract only; PDFs not downloaded.
- **Watrous full text**: only the Thm 1 statement was extracted; no tensor-power content found.
- **`/home/user/MAJOR/writeup/refs_npt.bib`**: path does not exist; the file was read from `lemma/writeup/`.
