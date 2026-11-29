# Priority check: are "sum certificates" known to be trivial?

Date: 29 Nov 2026. This is a literature check only. No calculations were done. Every quote is verbatim from fetched text (pdftotext output, so line breaks and some math symbols are lost).

## Our observation (for reference)

Relax Faisal's one-copy conditions (2a)–(2d) from a single product C = L⊗M to a sum C = Σ_t L_t⊗M_t. Then every state ρ̃ = Σ_k w_k (I⊗B_k)uu†(I⊗B_k)† has a certificate, including distillable states such as the Werner state at α = −1. The construction is C = Σ p_V w_k Ad_V⊗Ad_{B_kV} over a real orthogonal 1-design {V}, with Q = d⁻²uuᵀ⊗ρ̃. So sum certificates say nothing about undistillability.

## Sources read

| Item | Where the text came from | Version |
|---|---|---|
| Pullagurla, Zenodo 24610109 | lit23/z24610109/paper.txt, raw.txt | v1 only (re-checked today) |
| Eriksson, Zenodo 24646536 | lit27/txt/24646536_…txt | v1 only |
| Eriksson, Zenodo 24642264 | lit27/txt/24642264_…txt | v1 only |
| Eriksson, Zenodo 24642256 | lit23/z24642256/paper.txt | v1 only |
| Eriksson, Zenodo 24660095 | lit27/txt/24660095_…txt | v1 only |
| Faisal, arXiv:2611.34921 | lit25/pdf_2611.34921.txt; abstract page re-fetched to lit34/abs.html | v1 only. "[v1] Wed, 25 Nov 2026 18:58:48 UTC (17 KB)"; /abs/2611.34921v2 returns 404 |
| **New:** Gao, Zenodo 24663540 (created 2026-11-29T21:37 UTC) | lit34/gao/pkg.zip, text files extracted to lit34/gao/x/ | single version |
| **New:** Xiong, Zenodo 24627728 (created 2026-11-28) | lit34/xiong/main.pdf → main.txt | single version |
| Anand, Zenodo 24643490 "NPT Bound Entanglement" | metadata only | access "restricted", no description, no files. **Could not be read.** |

Searches run on 29 Nov 2026 for records created since 27 Nov:
- Zenodo: Faisal, "Lemma 5", "bound entanglement", "bound entangled", Werner, NPT, "Choi-splitting", distillability, Eriksson, Pullagurla.
- arXiv API, newest first: bound entangle*/Werner; Faisal in quant-ph; "negative partial transpose"/distillab*.

The only new relevant items were Gao 24663540 and Xiong 24627728. arXiv has nothing relevant after 2611.34921v1 (25 Nov).

---

## 1. Pullagurla, Zenodo 24610109, Remark 9

Full text of Remark 9 (from raw.txt):

> "Remark 9 (What Theorem 7 leaves open). (a) For D = 2 there is nothing to ask: every NPT state of two qubits is distillable [4]. (b) The theorem restricts L and M to unitarily covariant maps. The state is a Werner state, but a twirl of a product L ⊗ M is in general not a product, so this is a restriction. (c) In floating-point tests, conditions (1)–(4) become feasible for D = 3 and D = 4 when L ⊗ M is replaced by a sum ∑_t L_t ⊗ M_t of products of covariant maps. Lemma 4 of [1] does not use the product form. Lemma 5 does, in Appendix B, Part 2, where the pullback of X_i ⊗ Y_j is a product E_i ⊗ F_j. We do not know whether this step can be replaced. (d) Certificates on two or more copies, and states other than Werner states, are not addressed."

Related sentence (Section 2, after Proposition 2):

> "The proofs of Lemmas 5 and 6 use, in addition, that L and M are completely positive, that C is the product L ⊗ M , and that ρ⊗n is a positive multiple of C ⊗n (|u⟩⟨u|⊗n )."

**What this says:** sum certificates are numerically feasible at D = 3, 4 (Werner states, α ≤ −1/D). The question of replacing the product step is left open: "We do not know whether this step can be replaced."

**What it does not say:** that sum certificates exist for every state, that they exist for distillable states, or that they carry no information.

## 2. Eriksson, Zenodo 24646536, Theorem 5.1 and Remark 5.2

Abstract item 5:

> "5. Exact d = 4 Rank-2 Separable-Mixture Gap. We construct an explicit d = 4 rank-2 separable mixture C = P+map ⊗ M1 + P−map ⊗ M2 yielding (−β) · 4 = 101/100 > 1 (NPT) and satisfying all four Choi-splitting conditions (2a)–(2d) across all five B3,1 (4) irreps. Its exact non-factorizability determinant p0 p3 − p1 p2 = −5,358,237 ̸= 0 pinpoints the single-tensor adjoint factorization of Faisal's Lemma 5 as the precise obstruction separating d = 4 from dmin = 8."

Introduction, question 4:

> "4. Origin of the Low-d Obstruction: If d ≤ 7 is impossible for product maps L ⊗ M , does the obstruction come from the Choi-splitting SDP (2a)–(2d) itself, or strictly from the rank-1 product constraint C = L ⊗ M ?"

Section 5.3:

> "Why does Theorem 3.2 forbid NPT solutions for d ≤ 7? A general U (d)-covariant separable (not necessarily rank-1 product) CP map C ∈ SepCP has a 4-parameter Choi vector p = (p0 , p1 , p2 , p3 ) that decomposes into a positive sum of two local product maps:"

From Theorem 5.1 (about the d = 4 output Werner state):

> "which is strictly NPT and 1-copy undistillable. Moreover, there exists an exact integer splitting Q = 1/20 ∑_{k=0}^{23} m_k B_k ∈ B3,1 (4) (Certificate C14, Lean thm19) satisfying all four Choi-splitting SDP constraints (2a)–(2d) across all five irreps of B3,1 (4). However, […] so C is non-factorizable as a rank-1 product map L ⊗ M (Lean thm20)."

Remark 5.2, in full:

> "Remark 5.2 (Structural Significance of Theorem 5.1). Theorem 5.1 (illustrated together with the universal contracted Sylvester minors in Figure 3) is a sharp diagnostic result, not a claim of d = 4 NPT bound entanglement: Faisal's Lemma 5 requires C † (Xi ⊗ Yj ) = Ei ⊗ Fj (a single tensor product for every separable POVM element Xi ⊗ Yj ), which holds automatically for rank-1 product maps C = L ⊗ M but fails for a rank-2 mixture P+map ⊗ M1 + P−map ⊗ M2 unless a multi-term separable-map extension of Lemma 5 is established. Our result proves that the Choi-splitting SDP (2a)–(2d) itself is already NPT-feasible at d = 4 within SepCP, and that the dimensional gap 4 → 8 arises exclusively from the algebraic rank-1 constraint p0 p3 = p1 p2 . Extending Lemma 5 to convex combinations of local product maps therefore represents a concrete mathematical pathway to lowering the certified NPT bound entanglement dimension from d = 8 to d = 4."

Figure 2 caption:

> "our d = 4 rank-2 separable mixture breaks the d ≤ 7 barrier at 101/100."

**What this says:** Eriksson finds an exact sum (separable-mixture) certificate at d = 4 and argues the opposite of our observation. He proposes that extending Lemma 5 to convex combinations is "a concrete mathematical pathway" to bound entanglement at d = 4. He does not notice that sum certificates exist for every state, distillable ones included. Our observation shows this pathway cannot work as stated: any extension of Lemma 5 to sums would also have to hold for distillable states.

## 3. Eriksson, Zenodo 24642264, 24642256, 24660095

None of these three records comments on sums or mixtures of product maps as the source map C. What they say about the product form:

- 24642264: "Faisal's proof [6] factors ρ⊗n ∝ C ⊗n (|un ihun |) through a product C = L ⊗ M of two U (d)-equivariant completely positive (CP) maps on d × d matrices,". Theorem 5.1 here is about the "4-Branch Uniqueness Barrier". Its "Convex Werner Intervals" mixes states, not maps: "any LOCC distillation protocol for ρ(d, α) can be simulated on ρ(d, αcert ) by local mixing with the separable state ρ(d, −1/d)".
- 24642256: "where J = JL⊗M is the Choi matrix of C = L ⊗ M on (Cd )⊗4". The only sum-type sentence is about the output-side separable operation, not about C: "extended here to arbitrary product Kraus operators Ak ⊗ Bk and summed over separable operations."
- 24660095 is about anchor sectors of the Werner endpoint partial-trace form. It says: "The support restriction remains substantive and no unrestricted finite-copy positivity or NPT bound-entanglement result follows." It does not touch the L⊗M certificate.

## 4. Faisal, arXiv:2611.34921

Only v1 exists. The paper has no remark on replacing L⊗M by a sum. The product form enters as follows:

> "and we let C = L ⊗ M . So L acts on Alice's system and M acts on Bob's system. For n copies, let Cn = C ⊗n and |un ⟩ = |u⟩⊗n ."

> "Proof. We follow the proof of Lemma 3.2 of Ref. [24]. That lemma assumes that the two local maps are completely copositive. We use Lemma 4 in place of this assumption."

Appendix B: "that Cn = Ln ⊗ Mn , where Ln = L⊗n acts on Alice's systems and Mn = M ⊗n acts on Bob's systems. Let L†n and Mn† be the adjoint maps for the inner product Tr(X † Y ), and let Ei = L†n (Xi ), Fj = Mn† (Yj )."

## 5. New: Gao, Zenodo 24663540 (created 29 Nov 2026, 21:37 UTC)

Title: "NPT entanglement with zero distillable secret key: Exact Werner certificates and a shield-independent converse". The description says it builds "on the certificate framework introduced by Islam Faisal (arXiv:2611.34921)".

**Main manuscript** (NPT-Werner-States-Sharp-Privacy-Bound.tex): only restricts itself to the product case.

> "The proof below uses a genuine product \(C=L\otimes M\) of completely positive maps and a Hermiticity-preserving comparison map \(S\) with \(C\pm S\) completely positive, \(S\circ T_{\rm in}\) completely positive for the transpose on \emph{all} input factors, and \(S(A)=C(A)\) for a positive anchor \(A\)."

**Supplementary audit note** (supplement/omega-cross-review/activation-archives/CROSS-REVIEW.md). This file has the only sentences found anywhere that say the sum relaxation fails:

> "Let \(C=L\otimes M\) with \(L,M\) completely positive, on a finite-dimensional bipartite input and output. Here \(C\) is a genuine **single product** of CP maps; a separable sum is not a substitute."

> "Positive sums/limits of resulting output states preserve (R) by triangle and two-factor Cauchy–Schwarz. Such sums/limits, rather than convexifying the map factorization condition on one common anchor, give a closed operational class. The known bilateral Bell-pinching counterexample shows why replacing \(C=L\otimes M\) arbitrarily with a separable map is invalid."

> "**Strongest unresolved item.** […] For arbitrary zero-key activation, classify a usable tensor-stable certificate strictly beyond the genuine-product condition without rebuilding the already refuted separable-sum relaxation."

Related, about a state class rather than maps (supplement/PPT-ACTIVATOR.md):

> "This activator cannot itself belong to Omega's compatible transfer class, including its closed convex stochastic-separable hull: if it did, heterogeneous transfer plus the Werner certificate would forbid precisely the strict mixed-copy witness above."

**What this says:** Gao's supplement states that the separable-sum relaxation is "already refuted" and that "a separable sum is not a substitute". It credits this to a "known bilateral Bell-pinching counterexample".

**What it does not say:**
- It gives no construction or source for that counterexample.
- It does not say that every state of the form Σ_k w_k (I⊗B_k)uu†(I⊗B_k)† has a sum certificate.
- It does not mention the Werner state at α = −1, a 1-design average, or Q = d⁻²uuᵀ⊗ρ̃.

So the claim that the relaxation is invalid appears, without proof, in a supplementary file posted about 25 minutes before this check. The universal triviality statement does not appear. The phrase "bilateral Bell-pinching" suggests an average over local unitaries (a twirl), similar in spirit to ours, but the fetched text says nothing more about it.

## 6. New: Xiong, Zenodo 24627728 (created 28 Nov 2026)

Section 8, "Faisal's Covariant Choi Framework and Exact d ≤ 7 Dual Obstruction", covers only the single product C := L_a ⊗ M_c:

> "consider the covariant local CP maps (a ≥ 1, c ≥ 0): La (X) = a Tr(X)Id − X T , Mc (X) = c Tr(X)Id + X, C := La ⊗ Mc ,"

> "Combined with Faisal's feasible d = 8 point (a = 5/3, c = 18/37, k = 23/3 < 8, from [Fai26]), dmin = 8 is the sharp minimal local dimension for (8.2) in the covariant family (8.1)."

There is no comment on sums or mixtures of product maps, and none in the open problems (9.3).

## 7. Phrases searched for and not found

None of the fetched texts contains any of these:
- "sum-of-products certificates are trivially feasible"
- a certificate for every state, or for a distillable state
- "Ω condition is automatic for separable maps"
- "Lemma 5 cannot be extended to convex combinations" (Eriksson says the reverse: an extension is "a concrete mathematical pathway")

## Verdict

**No.** No fetched source states that sum certificates are trivial, meaning that one exists for every state Σ_k w_k (I⊗B_k)uu†(I⊗B_k)†, distillable states included.

Closest statements, weakest to strongest:
1. Pullagurla, Remark 9(c): sums are numerically feasible at D = 3, 4, and "We do not know whether this step can be replaced."
2. Eriksson 24646536, Remark 5.2: an exact d = 4 sum certificate exists, but he treats this as promising ("a concrete mathematical pathway"). He does not see it as meaningless.
3. Gao 24663540, supplement CROSS-REVIEW.md: "a separable sum is not a substitute"; "The known bilateral Bell-pinching counterexample shows why replacing \(C=L\otimes M\) arbitrarily with a separable map is invalid"; "the already refuted separable-sum relaxation". This asserts that the relaxation fails, with no construction or citation, and does not claim that every state is certified.

Open items:
- Anand 24643490 is restricted and could not be read.
- The source of Gao's "known bilateral Bell-pinching counterexample" is not identified in the fetched package.
