# TRANSFERS16 — literature extraction: Størmer, "Tensor powers of 2-positive maps"

Date of sweep: 2026-11-29. Scope: literature only. No proofs, no calculations.
Quote status: "[checked]" = quoted from fetched text. "[secondary]" = quoted/paraphrased from another paper or a publisher summary. "[not reached]" = not accessible.
Downloads: /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit16/

---

## 0. Target paper: status

E. Størmer, "Tensor powers of 2-positive maps", J. Math. Phys. 51, 102203 (2010), DOI 10.1063/1.3497628 [checked: Crossref metadata; citation format in arXiv:1502.05630 ref [29] and arXiv:1604.01716 ref [32]].
- Full text: NOT reached. pubs.aip.org / silverchair pages return a bot-check page or a landing page with abstract only. No arXiv preprint found (arXiv API author search "Stormer" + "tensor" returns only arXiv:1101.2114). Theorems of this paper are therefore NOT quoted anywhere below.
- Publisher landing page (via WebFetch, summarizer output, not verbatim): abstract opens "By studying tensor powers φ^{⊗n} of a positive map φ of B(K) into B(H) for finite dimensional Hilbert spaces K and H". Summarizer's substance statement [secondary, unverified]: conditions under which a map whose tensor powers are all 2-positive is nondistillable and completely positive. Received Dec 10, 2009; accepted Sep 14, 2010. Author affiliation: Univ. of Oslo.

## 1. What the citing papers say Størmer proves

### 1a. Müller-Hermes, Reeb, Wolf, arXiv:1502.05630 [checked]
- Ref [29] (their numbering), cited in Section V: "techniques from the theory of entanglement distillation and a generalization of a technique used in [29] to prove: Theorem 2 (Only trivial tensor-stable positive maps in d = 2)."
- Their Section V remark: "A special case of this technique for m = 1 and projectors E1, D1 has been used in ref. [29]."
- So the paper's relevant technique is a coding/decoding argument with (n−1) uses of the map and CP encoder/decoder. Exact statement of Størmer's theorem is not given there.

### 1b. Filippov–Magadov, arXiv:1604.01716 [checked]
- Ref [32] in their list. Text in introduction: "2-positive maps of the form Φ^{⊗n} are analyzed in the paper [32] and play an important role in the distillation problem [21]." Also: "A linear map Φ : B(H_d) → B(H_d) is called n-tensor-stable positive if the map Φ^{⊗n} is positive [31]." (ref [31] = Müller-Hermes–Reeb–Wolf.)
- No theorem statement given.

### 1c. Müller-Hermes, arXiv:1805.11570 [checked for citation context only]
- Cites Størmer [6], [7], [10] (refs list: "Extension of positive maps into B(H)", "Cones of positive maps...", "Decomposable positive maps on C*-algebras"); context of each citation not checked; does not restate the tensor-power theorem.

## 2. Coverage of Φ(X) = Tr(X)·I − λ X^T or Tr(X)·I − λ X on M_d

- Whether Størmer's theorems cover Φ(X) = Tr(X)I − ½X^T on M_3: NOT DETERMINED. No accessible source states the theorem. Abstract summary suggests the scope is maps whose tensor powers are all 2-positive, with conclusion "nondistillable and completely positive", but this does not settle whether a specific λ-family is included.
- Related families found in citing papers [checked]:
  - Müller-Hermes (arXiv:1805.11570, Sec. 6.1 region): "Zt(X) = Tr(X)1_d − t X^T" for t ∈ [−1, 1]. Werner maps are written as W_p = ((d+1−2p)/(d(d²−1)p)) Z_t with t_p := (d+1−2pd)/(d+1−2p) (eqs. 32–33). Their positivity criteria for Z_{t1} ⊗ Z_{t2} come from [21, Theorem 7] (Müller-Hermes–Reeb–Wolf-type statement, not verified here). Note this is a different parameterization from the user's X ↦ Tr(X)I − ½X^T.
  - Müller-Hermes, Reeb, Wolf, Theorem 3 family: P_p := W_p ⊗ (ϑ_d ∘ W_p) with W_p Werner maps (exact statement in arXiv:1502.05630 Thm. 3; checked).
- Tr(X)I − λX (no transpose) family: Młynik–Osaka–Marciniak, arXiv:2104.14058 [checked], eq. (4.1): "Φ_a(X) = a Tr(X)1_n − X". Their statement: "the map (4.1) is k-positive and is not (k + 1)-positive if and only if k ≤ a < k + 1." Remark 4.1: "For a = 1 the map (4.1) is known as a reduction map, while for a = n − 1 it is nothing but the map considered by Choi in [3]." Their Section 3 also records that each positive map is a scalar multiple of Tr − ψ with ψ CP (their notation Tr(X)=Tr(X)1_n).
  - Reading in terms of the user's λ (λ = 1/a) would give "k-positive iff λ ≤ 1/k" [derived by inversion from the checked statement; not stated in the source].
  - Consistency check against the user's proposed threshold p ≤ 1/(d−k): NOT consistent with the checked statement. The user's formula gives no bound at k = d, whereas CP of Tr(X)I − λX requires λ ≤ 1/d (Choi matrix argument, not carried out here). Also k=1 positivity of Tr(X)I − X (λ=1) is excluded by 1/(d−1) when d ≥ 3. Treat the user's formula as unverified and likely wrong (or for a different normalization).
- Tomiyama, "On the geometry of positive maps in matrix algebras II", Linear Algebra Appl. (1985), DOI 10.1016/0024-3795(85)90074-6 [secondary: MaRDI record only]. Exact statement NOT reached. Secondary report (arXiv 2026 Tomiyama-type maps, search snippet, not verified): (1−α)·I + α·τ_0 with τ_0 the normalized trace is k-positive iff 0 ≤ α ≤ kd/(kd−1). This is a different family from Tr(X)I − pX; quote only as a secondary pointer.

## 3. Werner distillability and NPT bound entanglement

- Müller-Hermes–Reeb–Wolf, arXiv:1502.05630 [checked]:
  - Theorem 2: "There are no non-trivial tensor-stable positive maps P : M_2 → M_d or P : M_d → M_2 for any d ∈ N."
  - Theorem 4: "If there exists a non-trivial tensor-stable positive map P : M_{d1} → M_{d2}, then there exist NPPT bound-entangled states [8, 9, 17] in M_{d1} ⊗ M_{d1} as well as in M_{d2} ⊗ M_{d2}."
  - Their Section V uses a "generalization of a technique used in [29]" (Størmer) together with entanglement distillation and the U⊗U-twirl (Lemma 7 and 9).
  - Also: "After completion of this work, we learned that tensor-stable positive maps have been introduced by M. Hayashi under the name 'tensor product positive maps' in [13, chapter 5]."
- Størmer's own statements on distillability: not reached.

## 4. Other Størmer papers on related questions

### 4a. E. Størmer, "Tensor products of positive maps of matrix algebras", arXiv:1101.2114 (Math. Scand. 2012) [checked: arXiv full text]
- Abstract (verbatim): "We give conditions for when the tensor product of two positive maps between matrix algebras is a positive map. This happens when one map belongs to a symmetric mapping cone and the other to the dual cone. Necessary and sufficient conditions are given."
- Intro (verbatim): "One reason for this is that tensor products of completely positive maps are positive, while this is false for general positive maps." Key statement: "if C is a symmetric mapping cone in P(H) ... then a map φ belongs to the dual cone C^o of C if and only if ψ ⊗ φ is positive for all ψ ∈ C." And: "ψ: B(K) → B(H), φ: B(L) → B(H), then ψ ⊗ φ is positive when ψ is C-positive, and φ is C^o-positive."
- Not a theorem about k-positivity of tensor powers, but it is the tensor-product-of-two-positive-maps criterion. Treat as the closest checked Størmer result.

### 4b. Other Størmer papers (not fetched; only citations seen)
- Skowronek, Størmer, Życzkowski, "Cones of positive maps and their duality relations", J. Math. Phys. 50, 062106 (2009). Cited in arXiv:1604.01716 and arXiv:1805.11570 refs. Full text not reached.
- Størmer, "Decomposable positive maps on C*-algebras", Proc. AMS 86 (1982), DOI 10.2307/2044436 [Crossref metadata checked; text not reached].
- Størmer, "Extension of positive maps into B(H)", J. Funct. Anal. (cited in arXiv:1805.11570 ref [6]) [not reached].
- "Separable states and positive maps I/II", "Mapping cones" as titles: NOT located in searches.

## 5. Chruściński–Kossakowski and Tomiyama tensor-product results

- Chruściński–Kossakowski, "Spectral conditions for positive maps" (arXiv:0809.4909) [snippet only]: partial classification of positive maps via spectral conditions, k-positivity covered. No tensor-product result for Tr(X)I − pX found.
- Chruściński, Kossakowski, Sarbicki: reduction-map witness family, reproduces the reduction EW at p = 1 [snippet only].
- No source found with a theorem on tensor products of k-positive maps for Tr(X)I − pX.

## 6. Open items

1. Full text of Størmer 2010 (DOI 10.1063/1.3497628) is not reached. Needs institutional access or a library copy. Until then, no verbatim theorem can be quoted.
2. Tomiyama 1985 exact statement not reached (MathSciNet/zbMATH review or the LAA paper would settle).
3. The user's threshold p ≤ 1/(d−k) for Tr(X)I − pX conflicts with the checked Młynik–Osaka–Marciniak statement; verify before using.
4. Answer to "does Størmer cover Φ = Tr(X)I − ½X^T on M_3": undetermined from accessible sources.
