# Eriksson Zenodo records: check of the d = 4 separable-mixture claim

Scope: three Zenodo records by L. Eriksson, read from the PDFs extracted with `pdftotext -layout`. Quotes are verbatim from the extracted text. Long lines were wrapped in the PDF, so line breaks are marked with "/". Certificates (C01–C16), the Lean files and the supplements were not run or checked. Nothing was executed from the downloads.

| Zenodo | Short label | PDF | Date (PDF / Zenodo) |
|---|---|---|---|
| 24646536 | **[A]** | ARR-2026-2FJGZDVQCK8V4BD3-v1.pdf (11 pp) | 27 Nov 2026 / 2026-11-27 |
| 24642264 | **[B]** | ARR-2026-57W2VNK409972A75-v1.pdf (12 pp) | 27 Nov 2026 / 2026-11-27 |
| 24660095 | **[C]** | ARR-2026-16NB5DD5M18TTBET-v1.pdf (6 pp) | 24 Oct 2026 / 2026-10-25 (request said 29 Nov; discrepancy) |

Files: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit27/` (PDFs), and `.../lit27/txt/` (extracted text).

## (a) The d = 4 claim in [A]

**Exact statement (Thm 5.1, p. 8):** "At d = 4, take p = (1782, 2533, 339, −2525) ... C = 12 (P+map ⊗ M1 + P−map ⊗ M2) is a valid rank-2 separable CP map, and its output Werner state is C(|u⟩⟨u|) = 10000 I − 2525 SWAP = 25 (400 I − 101 SWAP), (−β) · 4 = 101/100 > 1 (18), which is strictly NPT and 1-copy undistillable." (The PDF renders the factor ½ as "12" in the extracted text.) The abstract gives the same figure: "(−β) · 4 = 101/100 > 1 (NPT)".

**Werner parameter and convention:** the paper uses ρ(β) = (I + βSWAP)/(d(d+β)) (eq. 1), which is the same as the requested convention (I + αF)/(d² + αd). The paper states the NPT threshold as "strictly NPT for β < −1/d". Its figure (−β)·4 = 101/100 > 1 places β below −1/4. So yes, the Werner β is below the threshold −1/4 (β = −101/400 by the paper's own numbers).

**Form of the certificate:** a sum of two products, not a flagged or dilated single product. Eq. (16): "C = ½(P+map ⊗ M1 + P−map ⊗ M2)", with P±map(X) = Tr(X)I ± Xᵀ and M1, M2 strictly CP. The paper calls it "a rank-2 separable mixture" (Abstract item 5, Sec. 5.3). The Choi splitting Q is claimed as "an exact integer splitting Q = (1/20) Σ_k m_k B_k ... satisfying all four Choi-splitting SDP constraints (2a)–(2d)".

**All-copy undistillability / NPT bound entanglement in 4⊗4: not claimed.** The record says so directly:
- "Theorem 5.1 ... is a sharp diagnostic result, not a claim of d = 4 NPT bound entanglement" (Remark 5.2).
- "Faisal's Lemma 5 requires C†(X_i ⊗ Y_j) = E_i ⊗ F_j ... but fails for a rank-2 mixture P+map ⊗ M1 + P−map ⊗ M2 / unless a multi-term separable-map extension of Lemma 5 is established."
- Its one stated d = 4 property is 1-copy undistillability ("strictly NPT and 1-copy undistillable"). This follows from the Werner criterion in Thm 2.1, A + 2B ≥ 0. It is not an all-copy statement.

**Qualifier in the Figure 2 caption:** "our d = 4 rank-2 separable mixture / breaks the d ≤ 7 barrier at 101/100." The caption wording overstates Remark 5.2, which restricts the claim to NPT and the Choi-SDP feasibility.

**d = 3:** nothing in [A] about separable mixtures at d = 3. The d = 3 statements are the product-map barrier (Thm 3.2, "For every integer dimension d ∈ {3, 4, 5, 6, 7}, there exists no U(d)-covariant product local map C = L ⊗ M whose output Werner state ... is NPT ...") and the d = 3 sign-irrep faithfulness (Thm 2.2).

## (b) How [A]'s d = 4 claim relates to [B]'s "no certificate for d ≤ 7"

[B] states the barrier only for single product maps:
- Abstract: "prove that no (L, M, Q) satisfying (2a)–(2d) can certify an NPT Werner state for any / d ≤ 7 (establishing dmin = 8 sharply)."
- Thm 3.1(1): "For every local dimension d ∈ {3, 4, 5, 6, 7}, no tuple (L, M, Q) of the form (1)–(2) certifies an NPT Werner state."
- Eq. (1) in [B] is the single product L(X) = aL Tr(X)I − Xᵀ, M(X) = aM Tr(X)I + X. Intro: "Faisal's proof [6] factors ... through a product C = L ⊗ M."
- Its uniqueness result is also restricted to single maps: "(X^T, X) ... is the unique U(d)-equivariant local-map branch / capable of certifying NPT bound entanglement."

So [B]'s d ≤ 7 claim is only about single products. It does not cover the rank-2 mixture in [A], and there is no direct contradiction. The Abstract's "(L, M, Q)" wording does omit "product", which makes it read more broadly than the theorem. [B] never mentions sums of products.

## (c) What [C] proves for qutrits, copies, and "support-restricted witness sectors"

- **Restriction (Abstract, Sec. 1):** "A support plane must contain one specified vector, assembled from Bell vectors on pairs of original slots and GHZ vectors on triples of qutrit slots; the second vector and both coefficient covectors remain unrestricted." Sec. 1: "Here we restrict one vector in a left or right support plane."
- **Qutrit ingredients:** a Bell block for every local dimension d ≥ 3 (Prop. 5, symbolic in d, with the d-dependent polynomial identity). Qutrits are a special case. A single 3-qutrit GHZ block (Prop. 6), proved by an exact rational, computer-assisted check. Its scope is limited: "The GHZ certificate is one exact finite block; it is not a claim for arbitrary tripartite dimension, GHZ length or support vector."
- **Copy counts:** "For every integer n ≥ 2, the uniform-qutrit setting admits such a sector: take only pairs for even n, or one triple and the remaining pairs for odd n. This is an existence statement for restricted sectors at those copy counts, not a statement about every qutrit support plane."
- **Result:** Thm 1 gives q_n(C) ≥ c_{p,t} ‖C‖²_F for rank C ≤ 2 with the anchor in the range (the endpoint form q_n is the partial-trace Werner form of [1, 4]). The constants are "conservative" and "not uniform in dimensions or copy count".
- **Limits (Abstract):** "The support restriction remains substantive and no unrestricted finite-copy positivity or NPT bound-entanglement result follows." Sec. 7 also disclaims optimality, distillation protocols, and any unrestricted finite-copy theorem.
- **Not an NPT witness:** the record makes no claim of NPT or bound entanglement for qutrits. The sector is a restricted positivity statement for the partial-trace form.

## (d) Sums of products, flags, dilations, and stated plans

- **Flags:** no mention in any of the three records (text search).
- **Dilations:** no mention in any of the three records.
- **Sums of products as a route past d ≤ 7:** only in [A]. Remark 5.2: "Extending Lemma 5 to convex combinations of local product maps therefore represents a concrete mathematical pathway to lowering the certified NPT bound entanglement dimension from d = 8 to d = 4." This is stated as a possible pathway, not a proved result or a planned project.
- **[C]:** its rank-2 "support plane" is a restriction on coefficient matrices, not a sum-of-products Choi certificate, and it makes no d ≤ 7 claim.
- **Stated plans / open items:**
  - [B]: "while proving an all-d Θ(1/√d) asymptotic law remains open."
  - [C]: "Construction audits and exact-manuscript assessment remain separate tasks."
  - No record commits to a timeline or a follow-up paper.

## Caveats

- [A]'s d = 4 certificate (C14, Lean thm19) and [A]'s other certificates were not checked. The verdicts above rest on the paper's own text.
- Each record is an unrefereed preprint with a stated AI-assistance disclosure. Claims were read as stated, not as verified.
- Date discrepancy: the request gave 29 Nov 2026 for [C]. Zenodo and the PDF both say 24 Oct 2026 (Zenodo 2026-10-25).
