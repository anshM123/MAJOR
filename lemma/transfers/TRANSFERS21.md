# TRANSFERS21: Hiroshima arXiv:0802.0329 (2×2 block reduction) and daily sweep for 27–29 Nov 2026

Scope: extraction only. No proofs or calculations were redone here. Quotations come from fetched text: the arXiv PDFs of v1, v2 and v4 (extracted with `pdftotext`, raw and `-layout`). v3 and v5 are withdrawn (arXiv pages read "This version ... has been withdrawn and is unavailable"); v5 is the current abstract page. Equation numbers are those printed in the named version. Where extraction garbles a formula, the text says so. Downloads are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit21/` and were treated as untrusted and not executed. This file did not exist, so it was created rather than appended.

---

## Part 1. Hiroshima, arXiv:0802.0329, "Bound entangled states with non-positive partial transpose exist"

### Versions
- v1 (4 Feb 2008, 12 pp), v2 (22 Feb 2008, 13 pp), v4 (31 Mar 2008, 11 pp): PDFs, read in full for the argument.
- v3, v5: withdrawn.
- The arXiv abstract gives the claim: "It is proven that there exist bound entangled states with non-positive partial transpose (NPPT) by identifying the NPPT yet undistillable Werner states."

### Setup (v4)
- Eq. (1): distillability criterion. "ρ is called N-copy distillable" if ⟨ψ₂^{[N]}| (ρ^{⊗N})^{T_B} |ψ₂^{[N]}⟩ < 0 for some N, where ψ₂^{[N]} is a Schmidt rank-2 vector in H_A^{⊗N} ⊗ H_B^{⊗N}.
- Eq. (2): ρ_W(α) = (1/(d² − dα)) (I − αF), with d ≥ 3 and −1 ≤ α ≤ 1.
- Eq. (3): the partial transpose is written with Λ(α) := I − dα P₊, where P₊ = |Ψ₊⟩⟨Ψ₊| and |Ψ₊⟩ = d^{−1/2} Σ_i |ii⟩. The text states the prefactor identity, but the extraction garbles it, so verify against the page image.
- Stated regimes (v4, Sec. I): "For −1 ≤ α ≤ 1/d ρ_W(α) is PPT and also separable, while for 1/d < α ≤ 1 it is NPPT." "for 1/2 < α ≤ 1 ρ_W(α) is 1-copy distillable but for 1/d < α ≤ 1/2 it is 1-copy undistillable."

### Parametrisation of the Schmidt-rank-2 vector (v4, Sec. II, Eqs. (4)–(5))
- The vector is written as ψ₂^{[N]} = Σ_{k=1,2} c_k |ψ_k⟩ with
  |ψ_k⟩ = Σ_{i₁…i_N=1}^d Σ_{j₁…j_N=1}^d u^{(k)}_{i₁…i_N} v^{(k)}_{j₁…j_N} |i₁…i_N⟩_A ⊗ |j₁…j_N⟩_B.
- Normalisation and orthogonality (as printed): Σ_{k=1,2} c_k² = 1 (the superscript is inferred from the layout; verify on the page image), Σ u^{(k₁)*} u^{(k₂)} = δ_{k₁k₂}, and Σ v^{(k₁)*} v^{(k₂)} = δ_{k₁k₂}.
- Vectors: w_k = (c_k u^{(k)}_{11…1}, c_k u^{(k)}_{11…2}, …, c_k u^{(k)}_{dd…d})^T.
- Eq. (4): ⟨ψ₂|Λ^{⊗N}|ψ₂⟩ = Σ_{k₁,k₂} c*_{k₁} c_{k₂} (…) = (w₁, w₂)† M^{[N]}(α) (w₁, w₂), with
  M^{[N]}(α) := [[M^{[N]}_{(1,1)}, M^{[N]}_{(1,2)}], [M^{[N]}_{(2,1)}, M^{[N]}_{(2,2)}]], M_{(2,1)} = M_{(1,2)}†.
  The layout of Eq. (4) is garbled; the 2×2 block structure is clear from the text.
- Eq. (5): V_k^{[1]} is a d² × d matrix, block-diagonal with the vectors v^{(k)} on the diagonal blocks, with v^{(k)} = (v₁^{(k)}, …, v_d^{(k)})^T.
- For N = 1: "M^{[1]}_{(k₁,k₂)} = V_{k₁}^{[1]†} Λ(α) V_{k₂}^{[1]}" (text after Eq. (5)).
- General N, Eq. (6)–(7): the blocks are M^{[N]}_{(k₁,k₂)} = V_{k₁}^{[N]†} Λ(α)^{⊗N} V_{k₂}^{[N]}, with V_k^{[N]} obtained from V_k^{[1]⊗N}. The text expands V_k^{[N]} = Σ ζ^{(k)}(i₁…i_N) V_{i₁} ⊗ … ⊗ V_{i_N} with Σ ζ^{(k)} … = 1 (Eq. (7)).

### Reduction to 2×2 block positivity (v4, Sec. III, Eqs. (8)–(10))
- Text: "The 2 × 2 block structure of M^{[N]}(α) reflects the constraint of Schmidt rank of ψ₂^{[N]} and this partitioned form is well suited to investigate the positivity of M^{[N]}(α)."
- Text (the standard criterion, cited as [42]): "the necessary and sufficient condition for M^{[N]}(α) ≥ 0 is (A) M^{[N]}_{(1,1)} > 0 and (B) ⟨x₁|M_{(1,1)}|x₁⟩⟨x₂|M_{(2,2)}|x₂⟩ ≥ |⟨x₁|M_{(1,2)}|x₂⟩|² for all x₁, x₂ ∈ C^{d^N}."
  The bra/ket placement of the cross term in (B) is reconstructed from garbled extraction; verify on the page image.
- Eq. (10): "To prove ψ₂^{[N]†} Λ^{⊗N} ψ₂^{[N]} ≥ 0, it suffices to show M^{[N]}(α) ≥ 0."
- Text: "We consider two conditions (A) and (B) separately although arguments are almost parallel."

### Condition (A): explicit steps
- Eq. (9): ⟨x_i|V_j† Λ(α) V_l|x_m⟩ = δ_{im} δ_{jl} − α δ_{ij} δ_{lm}.
- Text: choose |x_i⟩ = v_i* "due to the observation that v_i* is the eigenvector of V_i† Λ(α) V_i with the eigenvalue 1 − α."
- Eq. (11): Ω^{[N]} := ⟨x₁|M_{(1,1)}|x₁⟩, and Eq. (12): Ω^{[N]} = S(P^{(1)}), with
  Eq. (13): S(P^{(1)}) := Σ_{n=0}^{N} (−α)^n P^{(1)}_n.
- Eq. (14): P^{(1)}_n := P_{{1…N}} [ Σ_{l_{n+1}…l_N} ( Σ_{m_{n+1}…m_N} π^{(1)}_{{1…n}}(l; m) )² ] (layout garbled), with π^{(1)}_{{1…n}}(l; m) := Σ_{i₁…i_n} ζ^{(1)}(i₁…i_n, l_{n+1}…l_N) Σ_q (v_l)_q (v_m)*_q η^{(1)}(i₁…i_n, m_{n+1}…m_N) and the Eq. (9) identity.
- Eq. (15): Ω^{[N]} = Σ ζ^{(1)*}(i) ζ^{(1)}(j) Γ(i; j), with Eq. (16): Γ(i; j) := ∂²S(P^{(1)})/∂ζ^{(1)*}(i) ∂ζ^{(1)}(j). Γ is d^N × d^N Hermitian.
- Text: "The matrix Γ does not depend on ζ^{(1)} [ζ^{(1)*}] any longer so that the minimum of Ω^{[N]} with respect to ζ^{(1)} [ζ^{(1)*}] is given by λ_min(Γ), the minimum eigenvalue of Γ [42]."
- Text: "Since Γ is Hermitian, the value of the minimum diagonal element is always greater than or equal to the minimum eigenvalue of Γ [42]. Therefore, … the minimum of the minimum diagonal elements turns out to be the minimum eigenvalue of Γ if the optimal solution casts Γ into a diagonal form."
- Eq. (17): T^{(1)}_n := ∂²P^{(1)}_n / ∂ζ^{(1)*}(i′) ∂ζ^{(1)}(i′). Eq. (19): T^{(1)′}_n := P_{{1…N}} Σ′ |η^{(1)}(i′₁…i′_n, m_{n+1}…m_N)|², with the prime restricting m_{n+1}, …, m_N ≠ i′_{n+1}, …, i′_N.
- Eq. (20) (the key identity): S(T^{(1)}) = Σ_{n=0}^N (−α)^n T^{(1)}_n = Σ_{n=0}^N (1 − α)^n T^{(1)′}_n = 1 − Σ_{n=0}^N [1 − (1 − α)^n] T^{(1)′}_n. Text: "The last equality is due to Σ_{n=0}^N T^{(1)′}_n = 1 [43]."
- Optimisation step (the one the user asked about): "Since 1 − (1 − α)^n ≥ 0 for 1/d < α ≤ 1/2, the minimum of the right hand side of Eq. (20) is achieved for a set of T^{(1)′}_n such that Σ_{n=1}^N T^{(1)′}_n = 1, i.e., T^{(1)′}_0 = 0."
- Iteration: text gives a lower bound (Eq. (21)), then "Again, the minimum of the right hand side of Eq. (21) is achieved for a set of T^{(1)′}_n such that Σ_{n=1}^{N−1} T^{(1)′}_{n+1} = 1, i.e., T^{(1)′}_0 = T^{(1)′}_1 = 0", and "We repeat the above procedure to obtain" the chain of lower bounds ending in Eq. (22), S(T^{(1)}) ≥ (1 − α)^{N−p}…, and "≥ · · · ≥ (1 − α) > 0" in the first sub-step.
- Final sentence of the (A) minimisation (v4): "The last value (1 − α)^N of the right hand side of Eq. (22) is achieved only when T^{(1)′}_N = |η^{(1)}(i′₁…i′_N)|² = 1, i.e., T^{(1)′}_0 = … = T^{(1)′}_{N−1} = 0, which is equivalent to η^{(1)}(i′) = 1, i.e., η^{(1)}(i) = 0 for (i) ≠ (i′)."
- Diagonality at the optimum (v4): "… all matrix elements Γ(i₁…i_N; j₁…j_N) vanish, i.e., Γ is diagonal. As a result, (1 − α)^N is the minimum eigenvalue of Γ and it follows from the bilinear form [Eq. (15)] that min_{ζ^{(1)}, η^{(1)}} Ω^{[N]} = (1 − α)^N > 0."

### Condition (B): explicit steps
- Text: "We start by defining ∆^{[N]} := ⟨x₁|M_{(1,1)}|x₁⟩⟨x₂|M_{(2,2)}|x₂⟩ − |⟨x₁|M_{(1,2)}|x₂⟩|²" (form as garbled in extraction; the displayed result is below).
- Text (Sec. III.B): "∆^{[N]} = S(P^{(1)}) S(P^{(2)}) − |S(Q)|²" with P^{(2)} defined by the primed version of Eq. (14) using ζ → ζ^{(2)}, η → η^{(2)}, and Q_n := P_{{1…N}} Σ π^{(1)*}_{{1…n}} π^{(2)}_{{1…n}} (Eq. (25) region, layout garbled).
- Text: "Note that Q_0 = 0 because of the orthogonality between η^{(1)} and η^{(2)}."
- The same diagonal-minimisation pattern is applied to Θ (Eq. (26)–(27)), "parallel to those in the subsection (A)"; the same T^{(2)}_n and T^{(2)′}_n constructions are used.
- Text: "Since 1 − (1 − α)^n ≥ 0 for 1/d < α ≤ 1/2, the minimum … " reappears here with the same reasoning (Eqs. (20)–(22) applied to ∆).

### Where the constrained vs unconstrained minimum is asserted
- v1 (the most explicit version). Eq. (17) is the extremal condition ∂Ω/∂ζ^{(1)} = 0 "which determines a constraint or a hypersurface on ζ^{(1)} and ζ^{(1)*}". Eq. (22) is the normalisation Σ η^{(1)}(i) … = 1 (text). The text then states: "This is formally the extremal value of Ω^{[N]} with respect to ζ^{(1)} and ζ^{(1)*} without constraints [Eqs. (17) and (22)] … If the finally obtained optimal solution fulfills both Eqs. (17) and (22), then Ω^{[N]} … is the legitimate extremal value, and we will show that this is the case later." Later (v1): "This is the achievable minimum of Ω^{[N]} without constraints [Eqs. (17) and (22)]. If these constraints are taken into account, the true minimum of Ω^{[N]} could be larger than this. However, this is not the case." and then "It is easy to see that the constraints are satisfied for this solution."
- v2: "Since incorporating this constraint in the actual calculations is far from feasible, we further remove the constraint … It should be noted that, if the obtained solution for this unconstrained minimization problem of f satisfies the constraint [Eq. (16)], then the solution turns out to be the legitimate one, which gives the true minimum of the constrained f or Ω^{[N]} of Eq. (12)."
- v4: the explicit "without constraints … true minimum could be larger … this is not the case" sentence is absent. The v4 minimum is justified instead by (i) the Rayleigh/λ_min argument on the unit sphere (quoted above) and (ii) the diagonal-at-optimum statement. Nothing in v4 states the constrained/unconstrained comparison in words.

### Gap to check (possible, not verified)
- As printed in v4, the step "the minimum of all diagonal elements of Γ … is the minimum eigenvalue of Γ if the optimal solution casts Γ into diagonal form" gives: for every η, Γ_ii(η) ≥ λ_min(Γ(η)), hence min_η min_i Γ_ii(η) ≥ min_η λ_min(Γ(η)). This is an upper bound on the minimum eigenvalue. The chain Eqs. (20)–(22) gives Γ_ii(η) ≥ (1 − α)^N for every η, which is a lower bound on the diagonal, not on λ_min(Γ(η)). I did not find, in the text read, an explicit argument that λ_min(Γ(η)) ≥ (1 − α)^N for all η. The printed argument establishes that the value (1 − α)^N is attained at a diagonal Γ. Check the appendix or reference [42] before relying on min Ω = (1 − α)^N as a lower bound.

### Relation to the crossed-Gram form (our Prop 7.1 shape)
- Shape match: Hiroshima's (B) is |⟨x₁|M₁₂|x₂⟩|² ≤ ⟨x₁|M₁₁|x₁⟩⟨x₂|M₂₂|x₂⟩ "for all x₁, x₂", with the strict (A) condition M₁₁ > 0. The agents' form |⟨u₂v₁|G|u₁v₂⟩|² ≤ ⟨u₁v₁|G|u₁v₁⟩⟨u₂v₂|G|u₂v₂⟩ has the same structure, with the same diagonal and off-diagonal roles.
- Index pattern differs. In Hiroshima, each diagonal block carries one Schmidt index on both bra and ket: M_{(k,k)} = V_k†ΛV_k. The cross block M_{(1,2)} = V_1†ΛV_2 pairs Schmidt index 1 on the bra with index 2 on the ket, and the u and v indices move together (Eq. (4): the coefficient of u^{(k₁)*} u^{(k₂)} and v^{(k₁)*} v^{(k₂)}). In the agents' form the cross term is ⟨u₂v₁|G|u₁v₂⟩, which mixes u-index and v-index across k. I did not find in the text an identification of Hiroshima's x_k with the agents' u_k or v_k, so equivalence is not shown by the text. The shapes match; the index pattern in the cross term does not match directly.

---

## Part 2. Daily sweep, 27–29 Nov 2026 (today 29 Nov 2026)

### arXiv (quant-ph, math.OA, math-ph)
- Query: export.arxiv.org/api/query with sortBy=submittedDate, sortOrder=descending, and a keyword OR-list: Werner, distillab*, bound entangle*, partial transpose, positive partial transpose, NPPT, tensor-stable, endpoint, distillability. Also an unfiltered query on the three categories.
- Result: no arXiv item submitted 26–29 Nov 2026 appears. The newest item in both queries is dated 25 Nov 2026 (18:58 UTC). This may be an indexing lag over the weekend, so rerun before concluding that none exists.
- Nearest arXiv items (outside the window, listed because they matter):
  - arXiv:2611.34921v1 (25 Nov 2026, quant-ph, Islam Faisal), "Bound Entanglement with Negative Partial Transpose Exists". The abstract states: "We show that the Werner state ρ = (23 I − 3 SWAP)/1448 on C⁸ ⊗ C⁸ has a negative partial transpose and is bound entangled: no LOCC protocol can distill entanglement from any number of copies of ρ, and even with separable operations the fidelity of a two-qubit output with a Bell state never exceeds (1+√2)/4 ≈ 0.604. It follows that distillable entanglement is neither additive nor convex." In Hiroshima's convention ρ_W(α) = (I − αF)/(d² − dα), this state is the d = 8 member with α = 3/23 (identification read from the printed forms; not verified). That value lies in (1/d, 1/2]. The Zenodo records below use the opposite sign, α = −3/23.
  - arXiv:2611.34872 (25 Nov), "Bound magic in multi-qubit systems". Tangential.
  - arXiv:2611.30097 (23 Nov), "Positive-partial-transpose structure of completely entangled subspaces and their complements". Tangential.
  - arXiv:2611.33317 (24 Nov), "When does a noisy Bell pair attain the Rains bound?". Tangential.

### Zenodo (search "Werner distillability", "partial transpose", "bound entanglement", "NPPT entanglement", "distillable entanglement"; sorted by most recent; filtered by publication_date 27–29 Nov 2026)
Records in window that bear on the topic:
1. **10.5281/zenodo.24642264** (27 Nov 2026), Eriksson, Lluis. "Exact Walled Brauer Spectral Collapse, the d_min = 8 Impossibility Barrier, Closed-Form All-d ≥ 8 NPT Bound-Entangled Werner Families, and Equivariant Branch Uniqueness." Abstract (Zenodo record): builds on Faisal's arXiv:2611.34921v1 and reports machine-checked results in Lean 4.36.0 and exact-rational certificates. It is written with α = −3/23.
2. **10.5281/zenodo.24642256** (27 Nov 2026), Eriksson, Lluis. "Sharp Bell-State Fidelity Ceiling, Exact Dimensional Threshold d_min = 8, and Universal Θ(1/√d) Families of NPT Bound Entangled Werner States." Record abstract: derives a fidelity ceiling and a dimension threshold d_min = 8 for Werner families.
3. **10.5281/zenodo.24642003** (27 Nov 2026), Eriksson, Lluis. "Exact Directed-Torus DAG Obstructions, Universal All-n Partial-Transpose Indecomposability, and Fourier Collapse Thresholds for Tensor Powers of Generalized Choi Maps." Record abstract explicitly concerns tensor-stable positive (TSP) maps and their link to NPT bound entanglement, for tensor powers Φ[a,b,c]^{⊗n} on M_3(C).
4. **10.5281/zenodo.24646536** (27 Nov 2026), Eriksson, Lluis. "Exact Walled-Brauer B_{3,1}(d) Classification of Choi-Splitting NPT Bound Entanglement: Sharp Barrier d_min = 8, Universal All-d ≥ 8 Witness, Θ(√d) Depth Scaling, and the d = 4 Separable-Mixture Gap."
5. **10.5281/zenodo.24610109** (published 28 Nov 2026; Zenodo "created" 27 Nov), Pullagurla, Aditya Reddy. "Faisal's one-copy certificate for NPT bound entanglement: an exact check, a further Werner state in dimension 8, and no covariant certificate in dimensions 3 to 7." Record abstract: "Theorem 3 (exact check). Faisal's (L, M, Q) satisfies the four conditions exactly." It reduces the all-copy claim to a single-copy object on (C⁸)^{⊗4}.
6. **10.5281/zenodo.24643490** (29 Nov 2026), Anand, Prince. "NPT Bound Entanglement." The record has no abstract text; only the title and metadata were available.

Notes on the Zenodo records:
- Items 1–4 are by one author (Eriksson), item 5 by another (Pullagurla), item 6 by a third (Anand). Items 1–5 cite or build on arXiv:2611.34921v1. Treat all of them as unrefereed, and do not take their Lean or certificate claims as checked here.
- Of the records fetched, item 5 is the one that reduces the Faisal claim to a finite single-copy check. It is useful as a pointer, not as a verification.
- Sign convention: Zenodo items 1–2 write the state as α = −3/23. Hiroshima writes (I − αF). Do not mix conventions when transferring a parameter.
- Outside the window but relevant: Zenodo 24548702 (26 Nov, three-copy Werner certification), 24644555 (26 Nov, a PPT-bound XY-chain paper), and the Werner endpoint records from 2–6 Nov (23992370, 23992387, 23895072, 24114803).
- Tangential, in window, not listed above: 24618305 (28 Nov, trace-distance bound for squashed entanglement), 24628497 (28 Nov, midpoint entanglement of ordered qubit channels), 24658450 (29 Nov, absolute PPT for two qutrits).

### Not done
- No proofs, no numerics, no recomputation of the Werner identification.
- Nothing committed to git.
