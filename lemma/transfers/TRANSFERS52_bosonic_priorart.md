# TRANSFERS52: prior art for the bosonic-sector result at s = 2/5

Scope: SYM.md §0–2 claims q_{n,s}(C) = Σ_J (−s)^{|J|}‖Tr_J C‖² ≥ 0 for every bosonic C (range and co-range in Sym^n ℂ³), any rank, at s = 2/5, for n ∉ {1,3}, via γ_{n,k}(s) = B(n+1,k+2)^{−1}∫(u−s)^{n−k}u^k(1−u)^{k+1}du.

Correspondence: ρ ∝ I − sF ∝ 5I − 2F at s = 2/5. In the literature's notation this is α = −s, so t = s = 2/5 is NPT (since 2/5 > 1/3) and sits strictly inside the two-copy undistillable window α ≥ −1/2.

Method: every source below was fetched as arXiv PDF or Zenodo PDF, then extracted with pdftotext into /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit52/. Items marked "abstract only" were read from the abstract page, not the full text.

## A. Sources with the same criterion or form

1. **Costa Rico**, arXiv:2310.05726 (Lett. Math. Phys. 115, 47, 2025). Theorem 1 (p. 5): q^{(n)}(α,C) = Σ_J α^{|J|}‖tr_J C‖₂², with ρ_α n-distillable iff some rank-≤2 C has q < 0. Relation to SYM: same form with α = −s. Classification: **identical criterion**. Bosonic restriction: none.

2. **Qi, Gupur, Wu, Guo**, arXiv:2402.18037 (PRA 110, 012406, 2024). Theorem V.1: ρ_w is N-undistillable iff Σ_S β^{|S|}‖Tr_S X‖² ≥ 0 for all X. Classification: **identical form**. Bosonic restriction: none. Dimension-free bound obtained by log N steps.

3. **Tomar**, Zenodo 10.5281/zenodo.23992387 (werner_copies.pdf, v5, 5 Nov 2026; preprint, not peer reviewed). Eq. in §2: q_k(t,C) = Σ_J (−t)^{|J|}‖Tr_J C‖²_F, with Corollary 2.4 (k-copy undistillability at t ≥ 0). Classification: **identical form**. The certificates are computer-assisted; I did not check them.

## B. Results covering s = 2/5 for all filters (not restricted to bosonic)

4. **Bharti, Gajjala, Haug**, arXiv:2607.24479 (27 Jul 2026). Two-copy undistillability for α ≥ −1/2 in every dimension. Corollary 9.3: α ≥ −γ_k implies k-copy undistillability. Table 1 values: γ_3 = 1/6, γ_4 ≈ 0.1241, γ_5 ≈ 0.0981, γ_6 ≈ 0.0820, γ_9 ≈ 0.0541. Covers n = 2 at s = 2/5. For k ≥ 3 no γ_k reaches 2/5, so nothing here covers n ≥ 3 at s = 2/5. Classification: **special case** (n = 2) for the rank-2 statement. Bosonic restriction: none.

5. **Fu, Gao, Park**, arXiv:2607.21367 v3 (Oct 2026). Werner states are 2-copy distillable iff 1-copy distillable. Classification: **special case** (n = 2). Abstract read in full.

6. **Fraser, Huber, Pozsgay, Vona**, arXiv:2607.24309 (27 Jul 2026). Two-copy undistillability of ϱ(d,α) iff α ≥ −1/2. Abstract read in full. Classification: **special case** (n = 2).

7. **Song, Chen**, arXiv:2607.23416 (26 Jul 2026). Two-copy undistillability of NPT Werner states in arbitrary local dimension. Abstract read in full. Classification: **special case** (n = 2).

8. **Tomar**, Zenodo 23992387, Theorem 1.1 (three copies). ρ(d,α) is three-copy distillable iff α < −1/2 for every d ≥ 3. Theorem 1.3: four-copy undistillable for α ≥ −79/160 and five-copy undistillable for α ≥ −9/20, in all dimensions. Theorem 1.5: k ≥ 6 copies undistillable for α ≥ −11/(5k); k ≥ 9 for α ≥ −56/(25k). At s = 2/5 this covers n = 3, 4, 5 for all rank-≤2 C. It does not cover n ≥ 6 (−11/30 ≈ −0.367 > −0.4).
   - **Conflict:** Wu–Zou (item 9) call the three-copy endpoint "the first unresolved three-copy layer" in their July 2026 preprint. Tomar's Theorem 1.1 claims to close it. I could not resolve this.

9. **Wu, Zou**, arXiv:2608.02647 (31 Jul 2026). Endpoint (α = −1/2) nonnegativity for every PSD rank-2 C and for the normal rank-2 sector. Negative endpoint witnesses must be nonnormal (§10). Classification: **partial overlap** (n = 3, endpoint only). Bosonic restriction: none.

10. **Clarisse**, quant-ph/0510035 ("The distillability problem revisited", v3 2006). Numerical evidence that 1-copy undistillable Werner states are 4-copy undistillable. Note: the search index had attributed this arXiv ID to Vollbrecht–Werner; the PDF shows it is Clarisse's paper. Classification: **numerical, general**. Not bosonic.

11. **Vianna, Doherty**, quant-ph/0608095 (PRA 74, 052306). Robust SDP numerics showing 2-undistillability in a previously conjectured region; bases for tensor products of Werner states. Full text grepped. Classification: **numerical, general**.

12. **Watrous**, quant-ph/0312123. Many copies may be required for distillation. Uses symmetric/antisymmetric projectors (S, R) only for the partial-transpose identities. No bosonic-filter restriction. Classification: **different**.

## C. Symmetric-subspace or symmetry-method papers (checked: none is the same result)

13. **Vollbrecht, Werner**, quant-ph/0010095 (PRA 64, 062307). UU-invariant states; entanglement of formation and relative entropy. No Sym^n filters. **Different.**

14. **Eggeling, Werner**, quant-ph/0003008. U⊗U⊗U-invariant tripartite states, separability and PPT. Full text grepped. No Sym^n filters. **Different.**

15. **Audenaert, De Moor, Vollbrecht, Werner**, quant-ph/0204143 (PRA 66, 032310). Asymptotic relative entropy of entanglement for O⊗O-invariant states. Full text grepped. **Different.**

16. **Christandl, König, Mitchison, Renner**, quant-ph/0602130. De Finetti theorems for permutation-invariant states. Full text grepped. No filter or distillability statement. **Different.**

17. **Louvet, Damanet, Bastin**, arXiv:2510.23480 (Oct 2025). PPT bound entanglement in symmetric random induced N-qubit states. Abstract read. Different problem (PPT, qubits). **Different.**

18. **Tabia, Chen, Hsieh**, arXiv:2608.08836 (v2, 6 Oct 2026). Two-copy distillable one-copy-undistillable NPT states in every d ≥ 3 (DiVincenzo family). Abstract read. Not bosonic. **Context only.**

19. **Faisal**, arXiv:2611.34921 (Nov 2026; AI-assisted, single author, unrefereed). Claims the Werner state (23I − 3·SWAP)/1448 on ℂ⁸⊗ℂ⁸ is NPT and bound entangled. Full text grepped. Not bosonic; the claim is at α = −3/23, far from s = 2/5. **Context only.**

## D. Repo notes (read-only, /home/user/anshm123/werner-npt-research)

- `bosonic-sector-notes/NOTES.md` §1(b): the same Beta-integral γ_{n,k} formula, **at t = 1/2 only**, with the sign pattern (−1)^{n−k} and the minimum −1/(2n). The s = 2/5 positivity theorem is not there.
- §2: sector theorem q_n(t,C) ≥ (1−2t)^n‖C‖² for range in one occupation sector. This is the analogue of SYM §0.4.
- §2 Remarks: attributes to Tomar [T2, Lemma 2.6] that q_n ≥ 0 for 0 ≤ t ≤ 1/2 when the range is in a product of ≤2-dimensional subspaces. I did not fetch T2.
- §3: numerics at t ∈ {1/3, 0.4, …, 1/2}, n ≤ 5. States that for n = 4 and n = 5 at t ≤ 0.4 the minimiser is a **different qubit-supported operator with a smaller value**. SYM §1 finds the minimiser at n = 4, s = 2/5 inside span{|0⁴⟩, W₄} (value 0.099293, also qubit-supported). **Needs reconciliation.**
- §4: "The bosonic sector itself" is listed as open.
- `real-balanced-reduction/README.md` line 13 and `four-replica-notes/FOUR_COPY_THEOREMS.md` lines 30–48 cover t = 2/5 and the four-copy status. They also say Tomar settles three copies.

## E. Verdict on novelty

- **Overlap with known results:** the criterion and form are identical to Costa Rico, Qi et al. and Tomar. For n = 2, the rank-2 consequence is covered by Bharti, Fu–Gao–Park, Fraser et al. and Song–Chen. For n = 3, 4, 5 the rank-2 consequence is covered for all filters by Tomar Thms 1.1 and 1.3, subject to the Wu–Zou conflict at n = 3 and to checking the certificates. In those cases the bosonic result is a **special case**.
- **Not covered:** I found no fetched source that states q_{n,2/5} ≥ 0 for bosonic C of any rank and any n ≥ 6, nor the Beta-moment positivity of γ_{n,k}(2/5). For n ≥ 6 the general bounds stop short of 2/5 (Tomar k ≥ 6: α ≥ −11/(5k); Bharti γ_k ≤ 0.082 for k ≥ 6). The all-rank statement for n = 4, 5 is also not implied by the rank-2 results cited.
- **Verdict:** the every-n bosonic statement at s = 2/5 (including all-rank, n ∉ {1,3}) appears **new** relative to every fetched source. It should be stated as a bosonic-sector result, with the rank-2 n ≤ 5 cases credited to Tomar and Bharti et al. Before any claim, resolve (i) the Tomar vs Wu–Zou conflict at n = 3, and (ii) the repo §3 discrepancy at n = 4.

## BLOCKED / not checked

- Blocked: none.
- Not fetched: Tomar T2 (Zenodo 10.5281/zenodo.23718037, Lemma 2.6 and Lemma 2.7); Tomar certificate tarballs (zenodo.org/records/23992387); Pullagurla, Zenodo 10.5281/zenodo.24610109; Eriksson, Zenodo 10.5281/zenodo.24646536, 24642264, 24642256; Rico–Wolf 2026 (α ≥ −1/3, reported only by a search summary, not checked); Liu–Qiao; certificate A3.
- No commit made. No file other than this one was written.
