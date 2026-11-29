# TRANSFERS3: literature extraction and theorem transfer (2026-11-29)

Scope: literature extraction and theorem transfer only. No proofs or calculations here.

Notation: q_k(t,C) = Σ_J (−t)^{|J|} ‖Tr_J C‖²_F. EP_k(d) is q_k(1/2,C) ≥ 0 for rank C ≤ 2. Song–Chen, Wu–Zou and Fu–Gao–Park write α = −t, so the endpoint is α = −1/2.

## 0. Verification protocol

- Each arXiv PDF was fetched from arxiv.org/pdf/<id> (the version served is the latest). The title on each PDF was checked against the ID. Scratch copies and text are in /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/ (pdftotext -layout output, *.txt).
- Quotes are copied from that text. Quotes marked [IMG] are also checked against a rendered page image of the PDF, because pdftotext drops or garbles symbols in those formulas (Costa Rico–Wolf Cor. 2, Prop. 10, Prop. 11; Song–Chen Prop. 8, Eq. (37)–(38) and the sector count 2^{n−1} on p. 7; Wu–Zou Eq. (33), Thm. 1.2 (9), Thm. 1.3 (10)–(12); Costa Rico LMP Prop. 3 on p. 10).
- A script checked every quoted sentence against the fetched text, with whitespace, hyphenated line breaks and combining marks normalized. Four quotes needed manual handling: Brinster's abstract has an arXiv side-stamp inside one sentence (removed in the quote), Brinster's definition sits in a two-column layout (checked by reading the text), and the Costa Rico LMP Prop. 3 subscript is a control byte in pdftotext (checked on the rendered page). The Zenodo description quotes are from the record metadata (zen.json), not the PDF.
- Zenodo: the DOI resolves to record 23134454 with the title given in the request. paper.pdf SHA-256 (ad2b11e9…) matches the SHA256SUMS file in the record. VERIFICATION_REPORT.json was read but not re-run. The code zip was not downloaded or unpacked, and none of its code was run.
- Extra source fetched because of a citation mismatch (see §0.1): Costa Rico, LMP 115:47 (2025), arXiv:2310.05726 (v5).

### 0.1 Discrepancies to resolve first

1. **The "opposite-sign theorem" is not in arXiv:2507.18278.** Searching the Costa Rico–Wolf text for "opposite" or "sign" finds no such theorem. The result is Proposition 3 of P. Costa Rico, LMP 115:47 (2025), arXiv:2310.05726. Costa Rico–Wolf cite that paper as [Ric25], and Wu–Zou cite it as [24, Prop. 3]. Its statement is in §6 below.
2. **Costa Rico's Conjecture 2 at rank 2 is exactly EP_n for all n.** arXiv:2310.05726 states it as: "Let C ∈ L((Cd)⊗n) be a matrix with rank C = r. Then, q(n)(α, C) ≥ 0, for every α ≥ −1/r." At r = 2 and α = −1/2 this is EP_n(d) for rank-2 C, for every n. It is still a conjecture in the fetched sources.
3. **The premise "EP_k known for k = 2, 3" is not supported by the fetched papers for k = 3 in general.**
   - Wu–Zou (arXiv:2608.02647 v1, 31 Jul 2026): "The three-copy endpoint α = −1/2 is the first unresolved layer beyond that threshold." Their closures for nonnormal rank-2 C are partial (Thm. 7.2, 7.3).
   - Song–Chen and Fu–Gao–Park: the k ≥ 3 case is open in both.
   - Zenodo 23134454: a computer-assisted certificate for d = 3 and k = 3 only, described by its own record as "Candidate computer-assisted proof" and "Not journal peer review".
   - So as of these sources, EP_3(d) for general d and general nonnormal rank-2 C is not established. Confirm the premise against Tomar before relying on it.
4. **The 2^{−k} per-copy bound is proven only for rank one** (Song–Chen Prop. 8; Wu–Zou's Hence q3(A_r) ≥ 1/8 for rank-one A_r). No fetched source proves q_k(1/2,C) ≥ 2^{−k}‖C‖²_F for rank-two C. The rank-two cross terms are the obstruction in every source.
5. **Normalization of the empty-set term.** Costa Rico (LMP) writes "we denote tr∅ = 1" in Theorem 1. Song–Chen and Wu–Zou use Tr_∅ C = C. The J = ∅ term must be ‖C‖²_F for the stated inequalities to match. Use Tr_∅ C = C.

---

## 1. Costa Rico & Wolf, arXiv:2507.18278 (v1, 24 Jul 2025)

Title: "Partial trace relations beyond normal matrices" (P. Costa Rico, M. M. Wolf). Title checked on the PDF.

**What it is.** Norm and dilation inequalities for partial traces of general (non-normal) matrices, with rank constraints. Section 4.3 uses them to reformulate the 2-copy Werner problem. Section 4.4 gives Schmidt-number witnesses and k-positive maps. It does not contain an "opposite-sign" theorem (see §0.1.1).

### Main statements (exact text, pdftotext, unless marked [IMG])

- **Thm. 1 (norm inequality template).** "Let M ∈ Md1 ⊗...⊗dn have rank r and partial traces (Mi ∈ Mdi )ni=1 . For any c ≥ 0 the following holds: Σ_i |||Mi||| ≤ c ∥M∥_1 + κ(c) |||M||| ." (eq. 12). κ(c) is the sup in eq. (13) over vectors Λ built from λ^{(i)}.
- **Lem. 1 (Kronecker-sum majorization).** σ_j(Σ_i C^{(i)}) ≺_w σ_j(Σ_i |C^{(i)}|) (eq. 16).
- **Prop. 8 (individual marginals).** "If M ∈ MdA ⊗dB has rank r and partial traces A = trB[M] and B = trA[M], then for every unitarily invariant norm: |||A||| ≤ ν|||M|||, |||B||| ≤ ν|||M|||." For Schatten norms, ν = r^{1−1/p}.
- **Prop. 9 (extended Audenaert, no rank).** "If M ∈ Md1 ⊗...⊗dn has partial traces (Mi ∈ Mdi )ni=1 , then for all p ∈ [1, ∞]: Σ_i ∥Mi∥_p ≤ (n − 1)∥M∥_1 + ∥M∥_p." (eq. 24)
- **Cor. 2 [IMG].** "If M ∈ Md1 ⊗...⊗dn has rank r and partial traces (Mi ∈ Mdi )ni=1 , then for all p ∈ [1, ∞] and γ ≥ 1: Σ_i ∥Mi∥_p^γ ≤ (1 + r^{γ(1−1/p)}(n − 1)) ∥M∥_p^γ." (eq. 25). Sharpness example given in the paper.
- **Prop. 10 (no rank constraint) [IMG].** "If M ∈ Md1 ⊗...⊗dn has partial traces (Mi ∈ Mdi )ni=1 of equal dimension di = d, then for all p ∈ [1, ∞]: Σ_i ∥Mi∥_p ≤ n · d^{(n−1)(1−1/p)} ∥M∥_p." (eq. 26)
- **Prop. 11 (rank one, 2-norm) [IMG].** "If M ∈ MdA ⊗dB has rank one and partial traces A ∈ MdA and B ∈ MdB , then for any γ ≥ 2: ∥A∥_2^γ + ∥B∥_2^γ ≤ ∥M∥_2^γ + |tr[M]|^γ." (eq. 28). The γ = 2 case is attributed to [Ric25].
- **Eq. (31)–(32), §4.3.** "an entangled Werner state ρα is 2-copy undistillable iff for every rank-2 matrix M ∈ Md⊗d" the 2-norm inequality (31) holds. Then "Cor. 2 (when inserting n = r = p = γ = 2) ... ∥MA∥²₂ + ∥MB∥²₂ ≤ 3∥M∥²₂." (eq. 32)
- **Cor. 3.** "Werner states are 2-copy undistillable for all α ≥ −1/3." The constant 3 is said to be best possible for eq. (32).
- **Cor. 4 and 5.** Schmidt-number witness W_k (eq. 33) and a k-positive map on (Md)^{⊗n} (eq. 35), both for all n. Not used here.

### All-k results and 2^{−k} factors

- Valid for all n: Prop. 9, Cor. 2, Prop. 10. These bound **sums of single-factor marginals** M_i ∈ M_{d_i}. The constants grow with n (for example 1 + r^{γ(1−1/p)}(n−1) and n·d^{(n−1)(1−1/p)}). There is no 2^{−k} factor.
- No result in this paper is for the full alternating sum q_k.

### What transfers to EP_k or Conj. 7.1

- **EP_2:** Cor. 2 with n = r = p = γ = 2 gives an upper bound on ‖M_A‖² + ‖M_B‖² that is 3 × ‖M‖². EP_2 needs the constant 2 together with a trace term ½|Tr C|². The result therefore reaches only α ≥ −1/3, not −1/2.
- **EP_k, k ≥ 3 (sign check from the paper's definitions, not computed here):** the single-factor marginals M_i are the traces over J = [k]∖{i}, so |J| = k − 1. The coefficient in q_k is (−1/2)^{k−1}. For k = 3 this is +1/4, so an upper bound on Σ_i ∥M_i∥ pushes q_3 in the wrong direction. The negative-coefficient terms are the two-factor marginals (|J| = 1), which Costa Rico–Wolf do not bound in the needed form. Treat the k ≥ 3 transfer as negative unless someone checks the signs.
- **Conj. 7.1 (co-range plane V, ν₃):** nothing. The paper has no co-range plane and no local reduced operator of P_V.

### Hypotheses to check

- Rank r exactly versus rank ≤ 2. Cor. 2 uses the rank of M, not of its marginals.
- The marginals are the single-factor reductions M_i ∈ M_{d_i}, not the |J| = 1 two-factor marginals in q_k.
- Norm exponent: Cor. 2 uses ∥·∥_p^γ; EP_2 needs the squared Frobenius form.
- Prop. 11 needs rank one, so it does not apply to EP at rank 2.

---

## 2. Song & Chen, arXiv:2607.23416 (v1, 26 Jul 2026)

Title: "A partial-trace matrix inequality and Werner-state distillability" (Z. Song, L. Chen). Title checked on the PDF.

### Main statements (exact text unless marked [IMG])

- **Thm. 1 (reduction, quoted from [Ref. 45, Thm. 1] and [Ref. 46, Thm. V.1]).** "For α ∈ R and C ∈ L(H), define q^{(n)}_α(C) := Σ_{J∈P({1,2,...,n})} α^{|J|} ∥Tr_J C∥²_F, where ... Tr_∅ C = C. Then for d ≥ 2 and −1 ≤ α ≤ 1, the Werner state ρ_{α,d} is n-copy distillable if and only if there exists C ∈ L((C^d)^{⊗n}) with rank C ≤ 2 such that q^{(n)}_α(C) < 0."
- **Eq. (3) (two copies, α = −1/2).** q^{(2)}_{−1/2}(C) = ∥C∥²_F − ½(∥Tr_A C∥²_F + ∥Tr_B C∥²_F) + ¼|Tr C|². This matches the problem's EP_2 with t = 1/2.
- **Thm. 5 (rank-two two-copy inequality).** "If C ∈ L(C^m ⊗ C^n) and rank C ≤ 2, then q^{(2)}_{−1/2}(C) in (3) is nonnegative, equivalently, ∥Tr_A C∥²_F + ∥Tr_B C∥²_F ≤ 2∥C∥²_F + ½|Tr C|²." (eq. 29). "Consequently, for every d ≥ 2 and −1 ≤ α ≤ 1, the Werner state ρ_{α,d} ... is two-copy undistillable if and only if α ≥ −1/2."
- **Prop. 2 (structure), Lemma 3, Lemma 4.** Lemma 4: for a two-dimensional subspace R ⊂ H and |ξ⟩ ∈ R ⊗ H, ∥P_{Sym2 R}|ξ⟩∥² ≤ 2∥P_{++}|ξ⟩∥² (eq. 25). The proof uses an explicit projection decomposition (eq. 16).
- **Cor. 6 (d ≥ 4 singular-value maximization).** Not used here.
- **Cor. 7 (two-parameter, two copies).** For rank C ≤ 2 and α, β ∈ [−1/2, 0]: q^{(2)}_{α,β}(C) := ∥C∥²_F + α∥Tr_A C∥²_F + β∥Tr_B C∥²_F + αβ|Tr C|² ≥ 0 (eq. 34). Mutual one-copy activation is excluded for two Werner states.
- **Sec. IV, eq. (37) (n-copy reduction).** "for every n ≥ 3, the n-copy undistillability of the endpoint Werner state follows if q^{(n)}_{−1/2}(C) = Σ_{J⊆{1,...,n}} (−1/2)^{|J|} ∥Tr_J C∥²_F ≥ 0 holds for every C ∈ L(H_1 ⊗ · · · ⊗ H_n) with rank C ≤ 2." [IMG]
- **Prop. 8 (rank one, every n) [IMG].** "Let H = H_1 ⊗ · · · ⊗ H_n be a finite-dimensional Hilbert space. If C ∈ L(H) has rank one, then q^{(n)}_{−1/2}(C) ≥ 2^{−n}∥C∥²_F > 0." (eq. 38)
  - Proof, as printed: C = |x⟩⟨y|, F_k swaps the two copies of H_k, and ∥Tr_J C∥²_F = ⟨x⊗y|F_J(x⊗y)⟩ (eq. 39). Then q^{(n)}_{−1/2}(C) = ⟨x⊗y| ∏_{k=1}^n (I − ½F_k) (x⊗y)⟩ (eq. 40). "The local swaps commute and I − F_k/2 ≥ I/2. It follows that ... ≥ 2^{−n}∥x∥²∥y∥² = 2^{−n}∥C∥²_F." (eq. 41)
- **Sec. IV, the rank-two obstruction (quoted).** "The two-copy proof does not extend directly because the simultaneous parity decomposition becomes more complicated. For n = 3, the even-parity sectors are (+ + +), (+ − −), (− + −), (− − +). For general n, there are 2^{n−1} even-parity sectors, producing several coupled obstruction terms rather than the single term controlled by Lemma 4."
- **Note added.** Song–Chen say Fu–Gao–Park [52] "solves this two-copy Werner-state distillability problem through a variational Schur-complement argument."

### All-k results and 2^{−k} factors

- **Valid for all n:** Prop. 8 (rank one, normalization: weights (−1/2)^{|J|}, Frobenius norm, Tr_∅ C = C, constant 2^{−n}). Eq. (37) is an all-n reduction, not a theorem about EP_n.
- **2^{−n} lower bound:** Prop. 8 only, and only for rank one.
- **Not proven:** for rank-two C, q^{(n)}_{−1/2}(C) ≥ 0 for n ≥ 3 is the open statement (eq. 37).

### What transfers to EP_k or Conj. 7.1

- **EP_k, rank one:** Prop. 8 settles the rank-one part of EP_n for every n (with a 2^{−n} margin). Rank-one C is a single product-type term.
- **Conj. 7.1 (m_k(V) ≥ 2^{−k} min_l ν₃^{(l)}(V)):** the 2^{−n} prefactor in Prop. 8 has the same form as the 2^{−k} in Conj. 7.1. The papers do not define m_k(V), ν₃ or the co-range plane. So any link is a guess and needs the Tomar definitions. Check whether a rank-one co-range is what Prop. 8 controls.

### Hypotheses to check

- The paper's Tr_J and ∥·∥_F must match the problem's conventions. Song–Chen's q^{(n)}_α(C) uses α^{|J|}, so the problem's q_k(t,C) has α = −t.
- Whether 2^{−n} is sharp is not stated in the paper.
- Prop. 8 holds for arbitrary local dimensions d_k, not only d.

---

## 3. Wu & Zou, arXiv:2608.02647 (v1, 31 Jul 2026)

Title: "Sharp Plücker Geometry for Three-Copy Werner Distillation" (T. Wu, Q. Zou). Title checked on the PDF.

### Main statements (exact text unless marked [IMG])

- **Def., eq. (2).** "q_k(α, C) = Σ_{J⊆[k]} α^{|J|} ∥Tr_J C∥²_2. Consequently, ρ_α is k-copy distillable if and only if q_k(α, C) < 0 for some C of rank at most two."
- **Eq. (3) (three copies, α = −1/2).** q_3(C) = ∥C∥²_2 − ½ Σ_i ∥Tr_i C∥²_2 + ¼ Σ_{i<j} ∥Tr_{ij} C∥²_2 − ⅛|Tr C|². Here Tr_i traces out site i, and Tr_ī leaves site i (Thm. 1.3 caption).
- **Thm. 1.1 (dimension-free, bipartite, no rank).** "For every X ∈ L(K ⊗ L): ∥Tr_K X∥²_2 + ∥Tr_L X∥²_2 ≤ ∥X∥²_1 + |Tr X|²." (eq. 5) "Neither coefficient on the right can be decreased while the other is held fixed."
- **Thm. 1.2 (exterior-square / Plücker inequality) [IMG].** "Every orthonormal tripartite pair satisfies 3p_3(u,v) − p_2(u,v) ≤ √(a(u)a(v))." (eq. 9) "The constant is optimal in every set of local dimensions containing a 2 × 2 × 2 subspace." Here p_2, p_3 and a(u) are defined in eqs. (6)–(8).
- **Thm. 1.3 (positive rank-two) [IMG].** "If C ⪰ 0 and rank C ≤ 2, then S(C) ≥ 0 (10), and q_3(C) ≥ (2 Tr C² − (Tr C)²)/8 ≥ 0 (11)," where S(C) = 3∥C∥²_2 + Σ_i ∥Tr_ī C∥²_2 − 2 Σ_i ∥Tr_i C∥²_2 (12).
- **Sec. 2–3, the rank-one tool.** R := ⊗_{i=1}^3 (I − ½F_i) on the two-copy space [IMG, eq. (33)]. "Every factor in (33) has eigenvalues 1/2 and 3/2, so R ⪰ I/8." (The factor I − ½F_i is confirmed from the rendered page.)
- **Cor. 6.1 (normal rank-two endpoint).** "Every normal tripartite operator C of rank at most two obeys q_3(C) ≥ 0." Its proof uses the opposite-sign result of Costa Rico, cited as [24, Prop. 3] (§6 below).
- **Cor. 6.2 (common initial–final two-plane).** "If dim ran C + ran C† ≤ 2 (30), then q_3(C) ≥ 0." Proof: a subspace E of dimension at most two contains both ranges, and C = P_E C P_E.
- **Prop. 7.1 (exact crossed-Gram reduction).** "Let u_1, u_2 and v_1, v_2 be orthonormal pairs and put A_r = |u_r⟩⟨v_r|. Then q_3(z_1A_1 + z_2A_2) ≥ 0 for all z_1, z_2 ∈ C if and only if G(u_1, u_2; v_1, v_2) = [[q_3(A_1), b_3(A_1,A_2)], [b_3(A_1,A_2), q_3(A_2)]] ⪰ 0 (31), equivalently |b_3(A_1,A_2)|² ≤ q_3(A_1)q_3(A_2) (32). Thus q_3(C) ≥ 0 for every rank C ≤ 2 if and only if (32) holds for every two orthonormal pairs."
- **Eq. (34)–(35).** q_3(A_r) = ⟨u_r⊗v_r, R(u_r⊗v_r)⟩ and b_3(A_1,A_2) = ⟨u_1⊗v_2, R(u_2⊗v_1)⟩. "Hence q_3(A_r) ≥ 1/8."
- **Thm. 7.2 (local output–input support overlap).** "Let ξ = vec C have Schmidt rank at most two across the output–input cut. Suppose that, for some site i, there are projections P_i, Q_i such that ξ = (P_i ⊗ Q̄_i ⊗ I_î)ξ (36), ... If τ_i = Tr(P_iQ_i) ≤ 2 (37), then q_3(C) ≥ 0. In particular, this holds if either rank P_i ≤ 2 or rank Q_i ≤ 2, and hence min(d_1,d_2,d_3) ≤ 2, rank C ≤ 2 ⟹ q_3(C) ≥ 0 (38)." [IMG for eq. 36–37]
- **Thm. 7.3 (product ray in either support plane).** "Let rank C ≤ 2. If either ran C or ran C† contains a nonzero fully product vector, then q_3(C) ≥ 0."
- **Lem. 7.4 (product-reference switched Schur complement).** Used in Thm. 7.3's proof.
- **Prop. 8.1 (nonnormal rank-two equality).** "Let m ≥ 2, assume the local dimensions contain a 2 × 2 × m subspace, and define C_m = E_{01} ⊗ E_{01} ⊗ I_m/√m (44). Then C_m is nonnormal, rank C_m = m, ∥C_m∥_2 = 1, and q_3(C_m) = 1 − m/2 (45)." At m = 2 this gives a rank-two nonnormal operator with q_3 = 0 on the 2 × 2 × 2 subspace.
- **Prop. 8.2 (anti-state saturation)** and **Prop. 8.3 (rank-three counterexample):** "There is a positive tripartite state C of rank three for which both S(C) < 0 and q_3(C) < 0." So the rank-two restriction in Thm. 1.3 cannot be dropped.
- **Open profile (§9, quoted).** "Consequently, any negative rank-two endpoint witness, if exists, must be genuinely nonnormal. Its initial and final two-planes must be distinct and product-ray-free; their local output–input overlap must exceed two at every site; no local partial trace may vanish; and the operator must lie outside the crossed locally orthogonal product-code sector." Also: "Beyond normality, Proposition 7.1 reduces the unrestricted question to one crossed-Gram determinant."
- **Abstract (quoted).** "For genuinely nonnormal operators, an exact crossed-Gram criterion proves nonnegativity when one local output–input support overlap is at most two, including every system with a qubit-sized factor, and when either support plane contains a product ray."

### All-k results and 2^{−k} factors

- **All k:** none. The paper is explicitly about k = 3 ("The three-copy endpoint α = −1/2 is the first unresolved layer beyond that threshold"). Its Thm. 1.1 is for two factors only.
- **2^{−k}-type bounds:** R ⪰ I/8 (eq. 33) gives q_3(A_r) ≥ 1/8 for rank-one A_r (eq. 34), that is 2^{−3} for ∥A_r∥ = 1. Thm. 1.3 gives (2 Tr C² − (Tr C)²)/8 for PSD rank-two C.
- **No 2^{−k} bound for general rank-two C** (the cross terms b_3 are handled only through Prop. 7.1).

### What transfers to EP_3 and Conj. 7.1

- **EP_3, nonnormal rank two:** the reduction is exact (Prop. 7.1). It turns the question into the PSD condition on G, equivalently |b_3|² ≤ q_3(A_1) q_3(A_2) for every pair of orthonormal pairs. Thm. 7.2 and Thm. 7.3 close two regions.
- **Sharpness:** Prop. 8.1 shows the nonnormal rank-two equality case q_3(C_2) = 0 at C_2 = E_{01}⊗E_{01}⊗I_2/√2. Any nonnormal k = 3 argument must be tight there.
- **Conj. 7.1:** no direct transfer. The paper has no m_k(V) and no ν₃. The closest structure is the orthonormal pair (u, v) and its two-plane geometry (Plücker, Thm. 1.2, Cor. 6.2). Tomar's co-range plane V could correspond to span{u, v}, but that is not established.

### Hypotheses to check

- Thm. 7.2 needs a site i with Schmidt rank ≤ 2 across the output–input cut for vec C, and τ_i ≤ 2. Check whether a given operator satisfies this.
- Thm. 7.3 needs a fully product vector in ran C or ran C†.
- The "tripartite" label refers to coefficient-space tensor structure, not a third communicating party (paper's own remark).
- Cor. 6.1 depends on the opposite-sign result (LMP Prop. 3, §6). If that result is wrong, Cor. 6.1 fails too.

---

## 4. Fu, Gao & Park, arXiv:2607.21367 (latest version; header says v3, 5 Oct 2026)

Title: "A solution to 2-copy distillability of Werner states" (J. Fu, L. Gao, S.-J. Park). Title checked on the PDF.

### Main statements (exact text unless marked [IMG])

- **Thm. 1.1.** "For every d ≥ 2, the Werner state ρ_α is 2-copy undistillable if and only if −1/2 ≤ α ≤ 1. In particular, it is NPT and 2-copy undistillable whenever −1/2 ≤ α < −1/d."
- **Thm. 2.4.** "Let d ≥ 2. For every bipartite pure state |ψ⟩ ∈ (C^d)^{⊗2}_{12} ⊗ (C^d)^{⊗2}_{34} with SR(ψ) ≤ 2, one has ⟨ψ|(Π_A^{(13)} ⊗ Π_A^{(24)})|ψ⟩ ≤ 1/2." (eq. 6)
- **Sec. 3.1, the rank-two operator on V.** For V = (V_1, V_2) Hilbert–Schmidt orthonormal, ∥V∥²_K = 2 and P_V := ½|V⟩⟨V|, P_{V⊥} := I_K − P_V. h_V, g_V and K_V are defined from S_V (eq. 8). S_V is defined before Eq. (7)–(8); its formula is garbled in pdftotext, so it is not quoted here.
- **Lem. 3.1.** "For d ≥ 2, the following statements are equivalent. (1) The Werner state ρ_{−1/2} is 2-copy undistillable. (2) [inequality (9) for every HS orthonormal pair V and every W ∈ K]. (3) For every Hilbert–Schmidt orthonormal pair V = (V_1, V_2), S_V^* S_V ≤ 2I_K + P_V (10). (4) ... h_V ≤ 3, 2I_{V⊥} − K_V ⪰ 0, |g_V⟩⟨g_V| ≤ (3 − h_V)(2I_{V⊥} − K_V) (11)."
- **Remark (k ≥ 3).** "Consequently, if a Werner state in the interval −1/2 ≤ α < −1/d is distillable at all, then at least three copies are required." Then: "while leaving the higher-copy and asymptotic questions open." Later: "This problem still remains open."

### All-k results and 2^{−k} factors

- **None.** The paper is 2-copy only. It explicitly leaves k ≥ 3 open.

### What transfers to EP_k or Conj. 7.1

- **Conj. 7.1 (co-range plane V and P_V):** Lem. 3.1 is the closest structural analogue. It is stated for HS-orthonormal pairs V (a 2-plane in K) and uses P_V = ½|V⟩⟨V| and the compression K_V of S_V^*S_V to V^⊥. "The local reduced operator of P_V" in Conj. 7.1 could match K_V, but the two objects are different: K_V is a compression to V^⊥, not a reduction of P_V. Check normalization and the definition of ν₃.
- **EP_3:** nothing directly. The paper says the higher-copy case is open.

### Hypotheses to check

- Normalization of V: ∥V∥²_K = 2 (HS-orthonormal pair), so P_V = ½|V⟩⟨V|. Conj. 7.1 may use a different normalization of V.
- Lem. 3.1 is for ρ_{−1/2} at k = 2. Its equivalences are for 2-copy vectors ψ with SR ≤ 2.
- Thm. 2.4 is stated for d ≥ 2 and SR(ψ) ≤ 2; the bound is ½.

---

## 5. Lami, arXiv:2610.12454 and Brinster et al., arXiv:2609.20698

### 5a. Lami, "On PPT entanglement distillation" (arXiv:2610.12454 v1, 8 Oct 2026)

Title and author (Ludovico Lami, SNS Pisa) checked on the PDF.

- **What it is.** Asymptotic entanglement distillation under PPT operations (completely positive under partial-transpose conjugation), in the standard regime of vanishing but nonzero error.
- **Main results (abstract, quoted):** "(a) a regularised formula for the PPT distillable entanglement in terms of a measured-relative-entropy-like quantity; and (b) two different single-letter converses." Thm. 1 is the regularised formula; Thm. 2 is a conditional quadratic converse; Thm. 3 is an analytic-family strong converse; Thm. 4 is a strict qutrit Werner separation.
- **Werner statement (abstract, quoted).** "A gap appears already for 3 × 3 Werner states: at antisymmetric weight 25/26, a certified upper bound of 0.62107 ebits lies below the (regularised) Rains bound, which equals (25/26) log_2 5 − log_2 3 ≈ 0.64766 ebits."

**Relevance to Werner k-copy distillability: none for EP_k.** The object is an asymptotic rate under PPT operations, not a finite-copy undistillability threshold. The paper uses a Werner parametrization by antisymmetric weight p, not α. The paper contains no k-copy statement (searching "k-copy", "n-copy", "copies" finds only asymptotic-regime context).

### 5b. Brinster, Kondra, Kampermann, Bruß, Wyderka, "Multinegativity and single-letter formulas for asymptotic entanglement" (arXiv:2609.20698 v1, 17 Sep 2026)

Title and authors checked on the PDF.

- **What it is.** A decreasing hierarchy of computable upper bounds on the asymptotic relative entropy of entanglement with respect to PPT states (abstract, quoted: "We introduce a decreasing hierarchy of computable upper bounds on the asymptotic relative entropy of entanglement with respect to positive-partial-transpose (PPT) states.").
- **Werner content (abstract, quoted):** "We establish such additivity at the first nontrivial level for two broad multiparameter families, both containing all Werner states." This is about relative entropy of entanglement, not distillability.
- **k-multinegativity:** "A quantum state ρ is called k-multinegative, if N_k(ρ) ̸≥ 0, where N_k is defined in equation (43)." The text before it gives "applying it twice gives the operator N_2(ρ) = |ρ^Γ|^Γ". So k is the depth of iterated absolute partial transpose, not a number of copies. (N_k for k ≥ 3 is defined in eq. (43), not reproduced here.)

**Relevance to EP_k: none.** No distillability or undistillability threshold is stated. The "k" in k-multinegative is a different index from the copy number k, so the names clash and should not be conflated. The paper's counterexamples are states that remain negative at arbitrary depth k; they do not bear on EP_k.

---

## 6. Costa Rico, "New partial trace inequalities and distillability of Werner states," LMP 115:47 (2025), arXiv:2310.05726 (v5, 21 Jul 2025)

Fetched because Wu–Zou and Costa Rico–Wolf cite it as [24] and [Ric25] (see §0.1.1 and §0.1.2). Title and author checked on the PDF.

### Main statements (exact text)

- **Thm. 1 (criterion).** "Let H be a finite-dimensional Hilbert space that can be decomposed as H = H_1 ⊗ . . . ⊗ H_n, with dim(H_i) = d_i, and define for α ∈ R the quadratic form q^{(n)}(α, C) = Σ_{J∈P({1,...,n})} α^{|J|} ∥tr_J C∥²₂ (17), where P(X) is the power set of X and we denote tr∅ = 1. Then, ρ_α is n-distillable if and only if there exists a matrix C ∈ L((C^d)^{⊗n}) with rank C ≤ 2 such that q^{(n)}(α, C) < 0, with α ∈ [−1, 1]." (See §0.1.5 on tr∅.)
- **Conj. 1 (Werner).** "Let α ∈ [−1, 1], d ≥ 2. A Werner state ρ_α ∈ L(C^d ⊗ C^d), is n-undistillable for every n ∈ N if, and only if α ≥ −1/2."
- **Conj. 2 (rank-r endpoint).** "Let C ∈ L((C^d)^{⊗n}) be a matrix with rank C = r. Then, q^{(n)}(α, C) ≥ 0, for every α ≥ −1/r." "Notice that proving Conjecture 2 for r = 1 and r = 2, proves Conjecture 1, due to Theorem 1."
- **Eq. (26) (n = 1).** "q^{(1)}(α, C) = ∥C∥²₂ + α|tr C|²", "which is positive for every matrix of rank r if α ≥ −1/r". At r = 2, "we get the expected boundary value α = −1/2 for the 1-distillability."
- **Remark 5 (n = 2, rank 2), eq. (48) [IMG].** For rank-2 C, q^{(2)}(−1/2, C) ≥ 0 is equivalent to ∥tr_1 C∥²₂ + ∥tr_2 C∥²₂ ≤ 2∥C∥²₂ + ½|tr C|². "Since we cannot prove (47) for a general rank 2 matrix yet, the problem of the 2-distillabilty remains open." (The paper's spelling.) This was the state of the art when the paper was written. Wu–Zou (Sec. 1) state that "Four recent works have established the exact two-copy threshold [26–29]", which include Fu–Gao–Park and Song–Chen.
- **Prop. 3 (opposite-sign theorem).** "If C ∈ L(H_1 ⊗ H_2 ⊗ H_3) is a self-adjoint rank 2 matrix with one positive and one negative eigenvalue, then q^{(3)}(−1/2, C) ≥ 0." Wu–Zou restate it as q_3(αP_u − βP_v) ≥ 0 for u ⊥ v and α, β > 0, and use it for the normal sector (their Cor. 6.1).

### 2^{−k} and all-k status

- **All-n statements:** Thm. 1 (equivalence) and Conj. 2 (conjectured positivity, all n). The conjecture at r = 2 is the all-k rank-≤2 endpoint.
- **2^{−k}:** none in this paper.

### What transfers to EP_k

- **Conj. 2 at r = 2 and α = −1/2 is exactly EP_k(d) for rank-≤2 C, for all k = n.** Rank 1 needs α ≥ −1, which holds at −1/2. This is the most direct all-k target found in the sources. It is still conjectured.
- **Prop. 3 gives the k = 3 opposite-sign case** (self-adjoint rank-2 with one positive, one negative eigenvalue). It does not cover general nonnormal rank 2.

### Hypotheses to check

- n = k and α = −1/2 ∈ [−1, 1]. Dimensions d_i equal for the Werner setting; the general statement uses H_i of dimension d_i.
- Conj. 2 is stated for rank exactly r; check that the rank-≤2 closure works as stated.
- The tr∅ convention (§0.1.5).

---

## 7. Zenodo record, "Three-copy undistillability of the boundary qutrit Werner state," doi:10.5281/zenodo.23134454 (Anonymous, 4 Oct 2026)

### What is claimed (from the record description and the paper, quoted)

- Record description: "Candidate computer-assisted proof of the unrestricted three-copy qutrit Werner endpoint and its full physical-parameter threshold, with exact rational data and a portable verifier." "Not journal peer review, exhaustive priority certification or an all-copy result."
- Abstract: "We give an explicit rational certificate for three-copy undistillability of the qutrit Werner state ρ = (2I − F)/15. Equivalently, the three-factor endpoint partial-trace form is nonnegative on every complex 27 × 27 matrix of rank at most two, without normality, Hermiticity, or local-support restrictions."
- Thm. 1 (unrestricted three-copy endpoint, d = 3): "For every complex vector ψ of Schmidt rank at most two across the partition (C³)^{⊗3}_A : (C³)^{⊗3}_B, ⟨ψ|(ρ^{T_B})^{⊗3}|ψ⟩ ≥ 0." (eq. 1), with ρ = ρ(3, −1/2) = (2I − F)/15.
- Cor. 7 (threshold, d = 3): "Let ρ(3, α) = (I + αF)/(9 + 3α), −1 ≤ α ≤ 1. Then ρ(3, α) is three-copy distillable if and only if α < −1/2."
- Scope (quoted): "The argument does not establish four-copy or all-copy undistillability, nor the unrestricted endpoint in higher dimensions." Also: "Four-copy and all-copy statements and unrestricted higher dimensions remain outside the result."

### Method (as described in the paper)

- Lifts the rank-2 input to physical moments, uses whole-replica partial transposes and a coupled quartic Gram map, and reduces the linear functionals by symmetry averaging to a 2,374-dimensional rational source space.
- A certificate of 716 positive multipliers and equalities is claimed to give the objective exactly (identity c = Σ multiplier functionals + B^T η). The verifier is said to check the identity exactly and to recompute the PSD checks.
- Not checked by us: the verifier output and the code. The VERIFICATION_REPORT.json is self-reported by the same record (it cites a GitHub CI run in the author's repository), so it is not independent.

### What transfers to EP_k or Conj. 7.1

- **EP_3 at d = 3 only.** It is a computer-assisted, unpublished candidate, not a general-d result and not an all-k result. If the premise "EP_3 known" relies on it, the premise is for d = 3.
- **Conj. 7.1 and EP_k for k ≥ 4:** no transfer. The paper states that four-copy and all-copy results are outside its scope.
- **Method:** an exact PSD certificate with symmetry averaging. It is a possible template for a computer-assisted k = 3 check, not a theorem usable for Conj. 7.1.

### Hypotheses to check

- d = 3 and k = 3 are fixed. Check the paper's index contraction (Sec. 1) against the problem's q_k(1/2, C).
- ρ(3, −1/2) = (2I − F)/15 is α = −1/2 with d = 3 (since d² + αd = 9 − 3/2 = 15/2).
- The result is not peer reviewed, and the verifier was not independently run.

---

## 8. Summary table of all-k and 2^{−k} content

| Source | Statement | All k? | 2^{−k} factor? | Rank | Status |
|---|---|---|---|---|---|
| Costa Rico LMP, Conj. 2 (r = 2) | q^{(n)}(α,C) ≥ 0 for α ≥ −1/2 | yes | no | ≤ 2 | conjecture |
| Song–Chen Prop. 8 | q^{(n)}_{−1/2}(C) ≥ 2^{−n}‖C‖²_F | yes | yes | rank 1 | proven |
| Song–Chen eq. (37) | all-n reduction to rank-≤2 nonnegativity | yes | no | ≤ 2 | reduction only |
| Wu–Zou eq. (33)–(34) | R ⪰ I/8, q_3(A_r) ≥ 1/8 | k = 3 | yes (1/8) | rank 1 | proven |
| Wu–Zou Thm. 1.3 | q_3(C) ≥ (2TrC² − (TrC)²)/8 | k = 3 | no | PSD rank 2 | proven |
| Costa Rico–Wolf Cor. 2, Prop. 10 | norm bounds on single-factor marginals | yes | no | rank r (Cor. 2) / none (Prop. 10) | proven, wrong sign for EP_k k ≥ 3 (check) |
| Costa Rico LMP Prop. 3 | q^{(3)}(−1/2,C) ≥ 0, opposite-sign rank 2 | k = 3 | no | rank 2, self-adjoint | proven (cited by Wu–Zou) |
| Fu–Gao–Park | 2-copy threshold | k = 2 | no | ≤ 2 | proven; k ≥ 3 open |
| Zenodo 23134454 | q_3(−1/2, C) ≥ 0 for d = 3 | k = 3 (d = 3) | no | ≤ 2 | computer-assisted candidate |

---

## 9. Hypotheses to check before any transfer to Conj. 7.1 or EP_k (k ≥ 4)

1. Tr_∅ C = C (not tr∅ = 1), ∥·∥_F (not ∥·∥_2 with a different constant), and weights α^{|J|} with α = −t. Re-derive the normalization from the problem statement.
2. Rank ≤ 2 versus rank exactly 2. Costa Rico LMP's Conj. 2 is stated for rank exactly r.
3. Whether any bound is a rank-one statement (Song–Chen Prop. 8, Wu–Zou eq. 34, Costa Rico–Wolf Prop. 11). None of these extends to rank two as printed.
4. Costa Rico–Wolf's marginals are single-factor and enter q_k with sign (−1)^{k−1}-type coefficients; the direction of any bound must match the sign of the term in q_k (§1).
5. The premise EP_3 known: resolve against Wu–Zou §9 and the Zenodo scope before using EP_3 as a base case.
6. Tomar's definitions of m_k(V) and ν₃: none of these six sources defines them. Any link to Conj. 7.1 is conditional on those definitions.

Not re-checked here: items from TRANSFERS2.md (Bharti et al. arXiv:2607.24479; Fraser et al. arXiv:2607.24309). Their quotes in TRANSFERS2 were summaries, not character-checked.
