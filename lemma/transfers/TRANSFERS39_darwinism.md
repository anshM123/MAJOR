# TRANSFERS39: Quantum Darwinism structure theorems (common POVM from redundant fragments)

Method. arXiv PDFs were downloaded into the scratchpad `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit39/` and read with pdftotext. Equations marked [render] were checked on rendered page images. No derivations are given. Journal references marked [search] come from web search, not from the PDF.

Notation for the cat application: A = logical qubit, so d_A = 2. Fragment j = disjoint pair (B_j = pair j), n = number of pairs. Log base: the papers do not fix it; both readings are given where it matters.

---

## 1. Brandão, Piani, Horodecki, arXiv:1310.8640

Journal: Nat. Commun. 6, 7908 (2015), DOI 10.1038/ncomms8908 (confirmed by citing papers and [search]).

**Theorem 1** (Eqs. 1–2; restated as Eq. 25 in the supplement) [render, text].
Let Λ: D(A) → D(B_1⊗…⊗B_n) be cptp. Set Λ_j := tr_{B̄_j} ∘ Λ. Fix δ > 0. Then there exist a POVM {M_k} (M_k ≥ 0, Σ_k M_k = I) and S ⊆ {1,…,n} with |S| ≥ (1−δ)n such that, for all j ∈ S,

‖Λ_j − E_j‖_⋄ ≤ [ 27 ln(2) · d_A^6 · log(d_A) / (n δ³) ]^{1/3},  E_j(X) = Σ_k tr(M_k X) σ_{j,k}, with σ_{j,k} ∈ D(B_j).

- The norm is the diamond norm. The "3" in the extracted text is a glyph artifact.
- Equivalent form: (27 ln2 · d_A^6 log d_A)^{1/3} / (δ · n^{1/3}), i.e. O(d_A² (log d_A)^{1/3} / (δ n^{1/3})).
- For d_A = 2: 27 ln2 · 64 · ln2 ≈ 830, cube root ≈ 9.4 (natural log). With log base 2 the constant is ≈ 1197, cube root ≈ 10.6.

**Dependence.** Independent of the dimensions d_{B_j}. Depends on d_A as d_A²(log d_A)^{1/3}. The paper states that a dimension-independent bound in d_A is impossible (noiseless channel counterexample). The POVM is independent of j. The exceptional set has measure δ, and the bound does not depend on n through δ.

**Theorem 2** (Eqs. 3, 43) [render, text]. Same conclusion for unions of t fragments S_t, for a fraction (1−δ) of the t-subsets. The bound becomes [27 ln2 · d_A^6 · log(d_A) · t / (n δ³)]^{1/3}. The POVM is common to all subsets.

**Hypotheses.** cptp Λ only, finite-dimensional A, no hypothesis on the fragments.

---

## 2. Knott, Tufarelli, Piani, Adesso, arXiv:1802.05719

Journal: Phys. Rev. Lett. 121, 160401 (2018) [search].

**Theorem 1** (energy-constrained version; Eq. 2) [render].
Norm: ‖Λ‖_⋄n̄ = sup over ρ with Tr(ρ n̂_A) ≤ n̄ of ‖(Λ_A ⊗ id_C)[ρ]‖_1 (Def. 1).
For cptp Λ: A→B_1⊗…⊗B_N and δ ∈ (0,1), there exist a POVM {M_k} and S with |S| ≥ (1−δ)N such that for j ∈ S and some finite n̄,

‖Λ_j − E_j‖_⋄n̄ ≤ (17/δ)(2/7)^{14/17} (n̄^7/N)^{1/17} ≈ (6.06/δ)(n̄^7/N)^{1/17}.

- Infinite-dimensional A and B allowed. The bound is dimension-free but decays only as N^{-1/17}.

**Theorem 2** (Eqs. 6–7) [text only, constants partly unverified]. Exponential energy cut-off Ω, ω: ‖Λ_j − E_j‖_{ω,Ω} ≤ (8γ_1/(δN))^{1/3} [1 + (1/4) ln(γ_2 N)]^{4/3}. The scaling is (ln N)^{4/3}/N^{1/3}. γ_1, γ_2 depend on ω, Ω, and a cut-off dimension. I did not verify their exact closed forms.

**Relevance.** Our system is finite-dimensional, so Brandão Thm 1 is the usable statement. Knott's bounds are weaker there.

---

## 3. Colafranceschi, Lami, Adesso, Tufarelli, arXiv:2003.08153

The id is 2003.08153, not 2003.xxxx.
Journal: J. Phys. A: Math. Theor. 53, 395305 (2020), DOI 10.1088/1751-8121/aba469 [search].

**Theorem 4** (Eqs. 10–12) [render].
Requires a Hamiltonian H_A satisfying the Gibbs hypothesis and the growth condition (Eq. 5). For cptp Λ: A→B_1⊗…⊗B_N and δ ∈ (0,1), there exist a POVM {M_l} and S with |S| ≥ (1−δ)N such that for j ∈ S and any integer truncation d:

‖Λ_j − E_j‖_{H,E} ≤ ζ/δ,  ζ = κ d (E²σ/(N c_f⁴))^{1/3} + (4E/c_f²) ε_d,  κ = 3(16 ln 2)^{1/3}.

Here c_f, σ, ε_d are defined in the paper's Eqs. (6), (7) and Definition 2.

- Leading decay is N^{-1/3}/δ, with the energy E entering the constant.
- Corollary 7 gives a mutual-information version for infinite-dimensional B. I did not check it in detail.
- The energy-constrained setting is designed for infinite dimensions. For our finite-dimensional qubit, Brandão Thm 1 is the cleaner statement.

---

## 4. Qi, Ranard, arXiv:2001.01507

Journal: Quantum 5, 555 (2021), DOI 10.22331/q-2021-09-28-555 [search]. The arXiv v3 matches the journal version.

**Theorem 1** (emergent classicality for channels; Eqs. 5–6) [render].
Let Λ: D(A) → D(B_1⊗…⊗B_n). For any ε > 0 and any |R| ∈ {1,…,n}, there exist a POVM {M_α} and an excluded set Q ⊂ {B_1,…,B_n} with

|Q| ≤ (2 d_A^6 ln(d_A)/ε²) |R|,

such that for every output subset R with |R| fragments and R ∩ Q = ∅,

‖Λ_R − E_R‖_⋄ ≤ ε,  E_R(X) = Σ_α tr(M_α X) σ^α_R.

- The POVM does not depend on R. The prepared states may depend on R.
- Variant (Eq. 7): |Q| ≤ (2 d_A ln d_A/ε²)|R| with max_ρ ‖Λ_R(ρ) − E_R(ρ)‖_1 ≤ ε.
- Dependence: no dependence on n or on dim B_i. The excluded set has constant size in n.

**Theorem 2** (states; Eqs. 10–11). For a state ρ_{AB_1…B_n} and any ε, |Q| ≤ (2 ln2 · S(A)/ε²)|R|, with the bound stated in the one-way LOCC norm.

The authors say Theorem 1 strengthens Brandão et al.'s Theorem 2 by making the excluded region O(1) rather than growing with n.

**Hypotheses.** Arbitrary channel; no dimension restriction on the fragments.

---

## 5. Monogamy and no-broadcasting bounds

**(a) Chiribella, D'Ariano, arXiv:quant-ph/0608007** "Quantum information becomes classical when distributed to many users." Read in full text.
Abstract: any transformation that equally distributes quantum information over M users is approximated by classical broadcasting of measurement outcomes, with accuracy O(M^{-1}).
Theorem 1 (Eq. 14): for SDI channels with outputs in the symmetric subspace, ‖ρ_out^{(k)} − ρ̃_out^{(k)}‖_1 ≤ 2(d−1)k/M for M ≫ kd.
Eq. (16): optimal cloning vs. estimation fidelity gap ≤ 2(d−1)/M for M ≫ d. The 1/M rate is optimal for universal cloning.
Journal: not verified.

**(b) Chiribella, arXiv:1010.1875** "On quantum estimation, quantum cloning and finite quantum de Finetti theorems". The correct id is 1010, not 1011. Only the search snippet was read, which gives an O(k/M) finite de Finetti error. Full text not read.

**(c) Piani, Horodecki, Horodecki, arXiv:0707.0848** "No-local-broadcasting theorem for quantum correlations." Read in full text.
Theorem 1: I_CC(ρ) = I(ρ) if and only if the conditional states σ^B_i commute, i.e. ρ is classical in the stated sense.
Theorem 2 characterizes local broadcastability. Its statement was not read in detail.
Journal: PRL 100, 090502 (2008) [search]. The multipartite version is PRA 82, 012338 (2010), as cited in Brandão et al. [25] (verified in the text).

---

## 6. Application to the cat example

**Does the theorem imply a common-POVM statement?** Yes, with the following qualifications.

1. Brandão Thm 1 with B_j = pair j and d_A = 2 gives: for all but δn pairs, ‖N_j − E_j‖_⋄ ≤ ~9.4/(δ n^{1/3}) (natural log). The hypothesis is not that the pair signal is non-negligible. Signal size enters only as the requirement that this error be small compared with ‖N_ij(σ)‖. "All pairs" becomes "all but a δ fraction of pairs."
2. Qi–Ranard Thm 1 is stronger in one respect. For |R| = 2 (one pair), the excluded set has |Q| ≤ 177/ε² sites (natural log). Every disjoint pair outside Q is ε-close to a common-POVM measure-and-prepare map. Only |Q| pairs are excluded, a constant independent of n. This is useful only when ε is below the signal strength.
3. The theorems fix only that the POVM is common. They do not force a single axis. A common POVM that carries both Z and X statistics, such as a 4-outcome rank-one POVM with elements ∝ |u_j⟩⟨u_j| (tetrahedral type), is consistent with them. The POVM must carry information about both Z and X, so an unsharp, non-projective common POVM is what the theorems predict.

**Does a common-POVM statement give a flag decomposition?** Partly.
- E_j(ρ) = Σ_k tr(M_k ρ) σ_{j,k} is a convex decomposition with a shared label set k across all pairs. This is a POVM-indexed branching, and the weights p_k = tr(M_k ρ) and conditional states σ_{j,k} give the branches.
- It is not a projective flag. The M_k are not orthogonal projectors on the logical qubit, so the branches are not orthogonal subspaces.
- The label k is not written into the fragments. The theorem provides no classical register unless σ_{j,k} includes one.
- The decomposition holds only up to the diamond-norm error above.

---

## Verification status

| Item | Source read | Status |
|---|---|---|
| Brandão Thm 1, 2, Eq. (1)–(2), (43) | Full text + supplement | verified |
| Brandão journal Nat. Commun. 6, 7908 (2015) | Citing papers, [search] | verified |
| Knott Thm 1, Eq. (2) | Full text + render | verified |
| Knott Thm 2, γ constants | Text only | partly verified (γ closed forms not checked) |
| Knott journal PRL 121, 160401 (2018) | [search] | verified (search only) |
| Colafranceschi Thm 4, Eq. (10)–(12) | Full text + render | verified |
| Colafranceschi journal J. Phys. A 53, 395305 (2020) | [search] | verified (search only) |
| Qi–Ranard Thm 1, Eq. (5)–(7) | Full text + render | verified |
| Qi–Ranard Thm 2 | Text | verified (statement only) |
| Qi–Ranard journal Quantum 5, 555 (2021) | [search] | verified (search only) |
| Chiribella–D'Ariano quant-ph/0608007 | Full text | verified; journal not verified |
| Chiribella arXiv:1010.1875 | Search snippet only | not fully read |
| Piani–Horodecki–Horodecki 0707.0848 | Full text | verified; PRL 100, 090502 (2008) from [search] |

BLOCKED: none. All arXiv sources were reachable.
