# TRANSFERS46: prior art for the single-click EP (A) and the (2, ≤3) removal (B)

Scope: literature check only. Every source below was fetched in this session (ar5iv HTML, Zenodo HTML, or the scratchpad copy of Tomar's paper). Nothing was committed. The repo was read only.

Scratch copies: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit46/` (ar5iv HTML and extracted text for the arXiv papers, plus the Zenodo records) and `.../scratchpad/tomar/t.txt` (Tomar, Zenodo 23718037).

Labels: **[fetched]** the statement was read in the source text. **[repo]** the claim is in the user's repo, not an external source. **[open]** nothing found.

---

## 0. Summary

- **(A), n = 2: already known.** Under the slice, n = 2 gives Tr C = 0 and (A) reads ‖Tr_1 C‖² + ‖Tr_2 C‖² ≤ 2‖C‖². This is the dimension-free rank-two partial-trace inequality, proved in two independent 2026 preprints. Bharti–Gajjala–Haug (arXiv:2607.24479, Thm 1.1) and Song–Chen (arXiv:2607.23416, Thm 5) both state it, with the extra term ½|Tr C|² that vanishes here.
- **(A), n = 3: partly known.** The three-copy endpoint covers this case, but only partly. Wu–Zou (arXiv:2608.02647) prove it for PSD and complete normal rank-two operators. For non-normal operators they give a criterion that needs one support overlap ≤ 2. Tomar's abstract says the 3-copy endpoint "is known", which is stronger than what Wu–Zou's abstract claims. I flag this as a discrepancy.
- **(A), n ≥ 4: open.** Tomar proves four copies only for C whose range and co-range lie in one 2-dimensional subspace (computer-assisted). The repo's FO1 (four-replica-notes/NOTES.md:407) is the same slice statement and is marked a conjecture for n ≥ 4. Nothing fetched refutes it.
- **(B): the exact (2, ≤3) block-removal statement was not found in any fetched source.** The nearest results are thin-site removal with τ ≤ 2 (Tomar Lemma 6.1; Wu–Zou Thm 7.2). The phrases "one-sided separability" and "2 ⊗ 3 compression" do not appear in the fetched arXiv texts.

---

## 1. Statement (A): single-click EP

Setup: rank C ≤ 2 on (ℂ³)^{⊗n}, Tr_J C = 0 for |J| ≥ 2. Then Costa Rico's form q_n(−½, C) = ‖C‖² − ½ Σ_i ‖Tr_i C‖², so EP_n on the slice is equivalent to Σ_i ‖Tr_i C‖² ≤ 2‖C‖². This matches the repo's four-replica-notes/NOTES.md:403.

### 1.1 Known for n = 2

- **Bharti, Gajjala, Haug**, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions", arXiv:2607.24479 (26 July 2026). **[fetched]**
  - Thm 1.1 (sharp rank-two partial-trace inequality): for rank C ≤ 2 on U ⊗ V, ‖Tr_U C‖₂² + ‖Tr_V C‖₂² ≤ 2‖C‖₂² + ½|Tr C|². Both constants are jointly sharp when dim U, dim V ≥ 2.
  - With Tr C = 0 this is exactly (A) at n = 2.
  - The paper also gives Prop 2.2 (Costa Rico's k-copy criterion, q_k(α, C) = Σ_J α^{|J|}‖Tr_J C‖²), and notes that k ≥ 3 is not closed (threshold γ_k).
  - Structured-witness result (verified): "In any tensor-block decomposition of a nonzero rank-at-most-two witness, at most one factor has rank two. We prove endpoint nonnegativity whenever that factor, if present, is supported on a block containing at most two copies."
- **Song, Chen**, "A partial-trace matrix inequality and Werner-state distillability", arXiv:2607.23416. **[fetched]**
  - Thm 5: for rank C ≤ 2 on ℂ^m ⊗ ℂ^n, ‖Tr_A C‖_F² + ‖Tr_B C‖_F² ≤ 2‖C‖_F² + ½|Tr C|². This is the same statement as Bharti et al. Thm 1.1, with a separate proof.
- **Fraser, Huber, Pozsgay, Vona**, "On the two-copy distillability of Werner states and a new partial trace inequality", arXiv:2607.24309. **[fetched, abstract only]**. Their rank-r inequality is for all C of rank ≤ r ≤ d₁d₂. It was not checked against the single-click form.
- **Fu et al. (listed by you as Fu–Gao–Park)**, "A solution to 2-copy distillability of Werner states", arXiv:2607.21367. **[fetched, abstract only]**. Result: 1-copy undistillable ⇔ 2-copy undistillable for Werner states. The author line was not verified.

### 1.2 n = 3

- **Wu, Zou**, "Sharp Plücker Geometry for Three-Copy Werner Distillation", arXiv:2608.02647. **[fetched]**
  - Abstract: "endpoint nonnegativity for every positive semidefinite rank-two coefficient operator and for the complete normal rank-two sector in arbitrary finite local dimensions. For genuinely nonnormal operators, an exact crossed-Gram criterion proves nonnegativity when one local output–input support overlap is at most two, including every system with a qubit-sized factor."
  - Thm 7.2 (local output–input support overlap): if ξ = vec C has Schmidt rank ≤ 2 across the output–input cut, and for some site i there are projections P_i, Q_i with ξ = (P_i ⊗ Q̄_i ⊗ I)ξ and τ_i = Tr(P_iQ_i) ≤ 2, then q₃(C) ≥ 0. The proof uses Gurvits–Barnum.
  - Thm 1.2 (Plücker inequality) and Thm 1.1 (sharp quadratic partial-trace inequality, ‖Tr_K X‖₂² + ‖Tr_L X‖₂² ≤ ‖X‖₁² + |Tr X|²) are also stated.
- **Discrepancy to note.** Tomar's abstract says the endpoint "is known for two and three copies". Wu–Zou's abstract covers the normal and PSD cases, and the non-normal case only under the overlap condition. I did not resolve which is right for general non-normal rank-two C at n = 3.
- **Repo.** four-replica-notes/NOTES.md:429: "FO1 is a conjecture for n ≥ 4; for n ≤ 3 it follows from the known three-copy endpoint." This relies on the stronger reading.

### 1.3 n ≥ 4

- **Tomar**, "Equality cases and every-copy results for the Werner endpoint inequality", Zenodo 23718037. **[fetched; scratchpad t.txt]**
  - The abstract says: "for four copies we give a computer-assisted proof of it in every dimension for all matrices C such that the ranges of C and of its adjoint lie in one two-dimensional subspace". This is not the single-click class.
  - Says "for every k we prove the endpoint inequality on an explicit class of matrices whose ranges generically have such reduced states". Also not the single-click class.
- **Tomar**, "Undistillability of Werner states from three, four and five copies", Zenodo 23992387. **[abstract fetched only; full text not read]**
- **Repo.** four-replica-notes/NOTES.md:407 defines FO1: Σ_{|S|=1} ‖·‖ ≤ (2/3)‖C‖², i.e. P(exactly one click) ≤ 2/3. Its equivalent forms match the user's list: slope of t ↦ ⟨vec C|(I − 3tΦ)^{⊗n}|vec C⟩ at t = 1/3, singular-value form for Z = Σ_i I_i ⊗ X_i, and ⟨ψ|M_1|ψ⟩ ≤ 2/3 at Schmidt rank two. FO1 ⟹ EP on the slice (repo). EP_n ⟹ FO1_n at d = 3 (repo).
- **Not found** in fetched sources: "Schmidt number witness" in this form, "k-positivity of Λ_t^{⊗n} on low-weight sectors", and an "overlap" bound on two-term reduced operators.
- Chattopadhyay–Sarkar 2006 (first-order assumption) is cited by the repo's first-order-bound/README.md:44. The repo says its inequality Σ_i ‖Tr_i Z‖² ≤ (n−1)‖Z‖² + ‖Z‖₁² settles that assumption. **[repo]**. Chattopadhyay–Sarkar was not fetched.

### 1.4 Refutation

No fetched source refutes (A). The repo's H4 notes say the s-model minimisers are numerical evidence for it at N ≤ 4 (agentH4/H4.md §3). **[repo]**

---

## 2. Statement (B): (2, ≤3) lossless removal

Claim under test: the Werner kernel restricted to flag blocks with dim A_j ≤ 2 and dim B_j ≤ 3 is separable (PPT, so 2⊗3-separable by Horodecki), and so the block can be removed losslessly. Source: agentDIM/DIM.md, Theorem B(ii) and Verdict item 1.

### 2.1 Closest published results

- **Thin-site removal, all k: Tomar, Lemma 6.1.** Zenodo 23718037, scratchpad t.txt line 2018. **[fetched]**
  - For k ≥ 2, 0 ≤ t ≤ ½, EP_{k−1}(t; d) holding, and rank C ≤ 2 with τ_i ≤ 2 at some copy i: q_k(t, C) ≥ (1 − 2t) Σ q_{k−1}(t, C_xy) ≥ 0.
  - This is lossless removal, but the condition is thickness τ_i = Tr(P_iQ_i) ≤ 2, not the block dimension pair (2, ≤3). So it is a different condition, and it is not the claimed (2, ≤3) statement.
- **Thin-site removal, k = 3: Wu–Zou, Thm 7.2** (above). **[fetched]**
- **Repo, copy-amplification/paper/main.tex:475–477.** Attributes the same removal to "Wu–Zou's Thm 7.2 for three copies and Tomar's Lemma 6.1 for every number of copies", with the 2 × 3 separability via Gurvits–Barnum. **[repo, consistent with the fetched statements]**

### 2.2 Other related results

- Bharti et al. tensorization: a rank-two factor supported on a block with at most two copies gives endpoint nonnegativity (arXiv:2607.24479 intro). **[fetched]**. This is about copy count, not local dimension.

### 2.3 Not found

- "one-sided separability", "2 ⊗ 3 compression", and "(2, ≤3)" block removal do not appear in any fetched arXiv text or in Tomar's t.txt. Grep for "one-sided" returned no hits in the 2026 preprints.
- DIM.md itself says this is "open" in the repo's block-removal notes ("2 × 9 PPT need not be separable"), and notes the novelty should be checked. The repo's OBSTRUCTIONS.md (lines 501–504) confirms PPT ⇒ separable holds only for 2 × 3, not 2 × 3^n. **[repo]**

---

## 3. BLOCKED / not accessed

- **MacCormack–Bao.** Two WebSearch queries (`MacCormack Bao Werner state distillability partial trace NPT undistillable`; `MacCormack Bao distillability Werner states arXiv 2026`) found no paper by these authors. No URL to fetch. If you give a title or arXiv ID, I can fetch it.
- **Zenodo 23992387 (Tomar, three, four and five copies).** Only the abstract metadata was fetched (https://zenodo.org/records/23992387). The full text was not read, so whether it contains a (2, ≤3) or single-click statement is unknown.
- **Fraser et al. (arXiv:2607.24309) and Fu et al. (arXiv:2607.21367).** Abstracts only. Their full statements were not checked against (A).
- **Chattopadhyay–Sarkar (2006).** Not fetched; no URL in the session.
- **Tomar Lemma 6.1** is cited from the scratchpad copy of Zenodo 23718037, not a live fetch of the record. The record page was fetched, but the full text came from the scratchpad copy.

---

## 4. Sources

- arXiv:2607.24479, https://ar5iv.labs.arxiv.org/html/2607.24479 (fetched)
- arXiv:2607.23416, https://ar5iv.labs.arxiv.org/html/2607.23416 (fetched)
- arXiv:2607.24309, https://ar5iv.labs.arxiv.org/html/2607.24309 (fetched, abstract)
- arXiv:2607.21367, https://ar5iv.labs.arxiv.org/html/2607.21367 (fetched, abstract)
- arXiv:2608.02647, https://ar5iv.labs.arxiv.org/html/2608.02647 (fetched)
- Zenodo 23718037, https://zenodo.org/records/23718037 (record and scratchpad full text)
- Zenodo 23992387, https://zenodo.org/records/23992387 (abstract only)
- Repo (read-only): /home/user/anshm123/werner-npt-research/four-replica-notes/NOTES.md (lines 403–429), /home/user/anshm123/werner-npt-research/copy-amplification/paper/main.tex (lines 467–477), /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (lines 501–504)
- Source notes: /home/user/MAJOR/lemma/agentH4/H4.md (§3, §1.3), /home/user/MAJOR/lemma/agentDIM/DIM.md (§2, verdict)
