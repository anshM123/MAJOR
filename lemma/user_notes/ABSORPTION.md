# User's results, 30 Nov 2026 (12): 2t ≤ S_B is false; corrected absorption identity; triangle-free reduction (taken as given)

## 1. Counterexample to 2t ≤ S_B (and to 2t − S_B ≤ S/4), n = 4
- Notation: e_i is the one-hot binary word, h_i its complement.
- Vectors: z = (e₁+e₂)/√2, a = (e₃+e₄)/√2, b = (h₃+h₄)/√2, v = −(h₁+h₂)/√2.
- C = zb† + av†, with s₁ = s₂ = 1 and S = 2. Both planes are product-free.
- Flattening: Z_JB_J† = ½|00⟩⟨11| = −A_JV_J† on the four cross pairs. The pairs (1,2) and (3,4) vanish individually.
- t = 1, S_B = 0, so 2t = 2 > 0 = S_B, and also 2 > S/4 = ½.
- Changing the SVD does not help: t = 1 − 2|αβ|² ≥ ½ while S_B stays 0.
- **Thick perturbation.** Use g = |2222⟩, f = (|2111⟩+|1211⟩+|1121⟩+|1112⟩)/2 and D̃₁ = (z+λg)(b+μf)†.
  - This stays on the slice, with t = 1 and S_B = λ² + μ²/4.
  - At λ = μ = ½: 2t − S_B = 27/16 > S/4 = 41/64.
  - The operator has full local support at every site, unequal singular values, and product-free planes. So thin-site stripping does not remove the counterexample.

## 2. Corrected absorption identity (exact)
- Write 𝒯(D) = ⊕_i Tr_i D and Δ = ‖s₁𝒯(D₁) − s₂𝒯(D₂)‖².
- Then **S₁(C) = 2S + 4t − 2S_B − Δ**.
  - This follows from s_k²‖𝒯(D_k)‖² = s_k² + t − s_k²‖B(x_k,y_k)‖² together with the parallelogram law.
- Full single-click EP ⟺ **4t ≤ 2S_B + Δ**   (A)
- At s = 2/5 on the slice ⟺ **4t ≤ 2S_B + Δ + S/2**   (B)
- The §1 example saturates (A): 4t = 4, S_B = 0, Δ = 4.

## 3. Triangle-free reduction
- Write E = s₁D₁ − s₂D₂. Then Tr_J E = 2s₁Z_JB_J† for every pair J.
- If the cancellation graph (edges J with Tr_J D₁ ≠ 0) is triangle-free, then:
  - all traces over three or more sites vanish;
  - with H_k the squared norm of the exactly-k-click sector of E, 4t = 9H₂ and Δ = 3H₁ + 6H₂.
- So (A) ⟺ **H₂ ≤ H₁ + (2/3)S_B**   (TF)

## Status
- Disproved: 2t ≤ S_B and its weak form, even on thick, product-free operators.
- Proved: the absorption identity, and the TF equivalence.
- Open: (A) in general.

# Addendum (13): integrated charging identity and a thin-contraction theorem (taken as given)

## Further counterexamples to 2t ≤ S_B
- **Skew one-excitation family.** For n ≥ 4 even, take u_i = 1/√n and w_i = (−1)^i/√n. Set z = Σu_ie_i, a = Σw_ie_i, b = Σw_ih_i, v = −Σu_ih_i.
  - Then t = 1 − 2/n and S_B = 0.
  - The same-parity pairs are genuinely intersecting.
- **Fully thick version.** Use α = √3/2, β = ½, e_i^± = 0…(α1 ± β2)…0 and h_i^± = 1…(α0 ± β2)…1.
  - t = α⁴(1 − 2/n) and S_B = 2β⁴(1 − 1/n) + 4α²β²/n.
  - At n = 8 (exact): t = 27/64, S_B = 13/64, 2t − S_B = 41/64 > S/4 = ½, while q_{8,2/5}(C) = 7/8.

## Exact charging identity
- Define T_i = Tr_i E with E = s₁D₁ − s₂D₂. On the slice, Tr_J E = 2s₁ Tr_J D₁ for |J| ≥ 2.
- **(C)** 4t = Σ_i [ ‖T_i‖² − ∫₀¹ q_{n−1,x}(T_i) dx ].
- **(D)** S₁(C) = 2S − 2S_B − Σ_i ∫₀¹ q_{n−1,x}(T_i) dx.

## Thin-contraction theorem
- **Hypothesis.** For each i and each j ≠ i, the local range and co-range supports P_ij, Q_ij of T_i satisfy Tr(P_ijQ_ij) ≤ 2.
- **Conclusion.** S₁(C) ≤ 2‖C‖². C itself need not be thin.
- **Proof idea.** Each integrated spectral coefficient ∫₀¹ ∏_{j∈L}(1 − xτ_ij) dx is ≥ 0 when τ ≤ 2: pair x with 1 − x and use 1 − xτ ≥ |1 − (1−x)τ| for x ≤ ½.

## New targets
- Full single-click EP: Σ_i ∫₀¹ q_{n−1,x}(T_i) dx ≥ −2S_B.
- At s = 2/5: Σ_i ∫₀¹ q_{n−1,x}(T_i) dx ≥ −2S_B − S/2.
- Remaining difficulty: the contracted pairs that are fully thick (τ = 3), which must be controlled jointly through the flattening relations.

# Addendum (14): a complete cancellation graph with no triple traces (taken as given)
- **Base example (n = 4).** u = ½(1,1,1,1), w = (1,2,3,−6)/√50, C = u_e w_h† − w_e u_h†.
  - Tr_J(u_e w_h†) = (u_iw_j + u_jw_i)|00⟩⟨11|, and all six coefficients are nonzero, so the cancellation graph is K₄.
  - Tr_{ijk}D_ℓ = 0 for every triple and both dyads.
- **Thick version.** C̃ = (u_e + λg)(w_h + μf)† − w_e u_h†, with g = |2222⟩ and f = ½(|2111⟩ + |1211⟩ + |1121⟩ + |1112⟩).
  - The graph is still K₄ and every triple trace still vanishes.
  - Singular values √((1+λ²)(1+μ²)) and 1.
  - Both planes are product-free, with full local support at every site.
- **Consequence.** The graph alone cannot detect genuine three-click contributions.

## Coordinator's note
- The (TF) reduction only needs Tr_J D₁ = 0 for |J| ≥ 3, i.e. E on the 2-click slice. It does not need the graph to be triangle-free.
  - Reason: on the slice, Tr_J E = 2s₁ Tr_J D₁ for |J| ≥ 2. So the identities 4t = 9H₂ and Δ = 3H₁ + 6H₂ hold whenever the triple and higher traces of D₁ vanish.
- So the right case split is:
  - (i) D₁ has no traces over three or more sites; (TF) applies, and this covers the user's K₄ example;
  - (ii) some genuine three-click sector is present.

# Addendum (15): triangle rigidity, weighted cut, partial (TF) results (taken as given)
1. **The K₄ example (Addendum 14) holds:** triangles do not force triple traces.
2. **Maximal-rank edge similarity.** If rank Z_J = rank B_J = 9, there is an invertible L_J on J with a = L_J z and v = −(s₁/s₂)L_J^{−†} b, so C = s₁(D₁ − L_J D₁ L_J^{−1}).
   - Two such edges that share a vertex force a single-site similarity, provided z has full Schmidt rank on the triple.
   - A third such edge then forces L to be a scalar, which is a contradiction.
   - **(TR)** For every triple T, min{rank Z_T, rank B_T} < 27.
3. **(TF) for factorised colour classes.** Assume the cancellation graph is bipartite, each dyad has x_ℓ or y_ℓ factorising across X:Y, and an extra local orthogonal rank-one decomposition exists. Then H₂ ≤ H₁ + (2/3)S_B. The extra condition holds automatically if, within each colour class, the two ket supports or the two bra supports are orthogonal.
4. **Weighted cut (WC).** Use edge weights w_ij = s₁²‖Tr_ij D₁‖² = s₂²‖Tr_ij D₂‖². When there are no traces over three or more sites (e.g. triangle-free), t = Σ_edges w_ij.
   - **(WC)** 2M_cut − t ≤ min(s₁², s₂²), proved from ⊗(I + ε_iF_i) ⪰ 0 by averaging over ±ε.
   - **(BP)** For a bipartite graph, t ≤ min(s₁², s₂²). This is sharp on the skew family.
5. **Imbalanced singular values.** In general √S₁ ≤ √(s₁²+t) + √(s₂²+t), so the endpoint holds if 8St ≤ (s₁² − s₂²)².
   - With (BP), triangle-free bipartite graphs satisfy (TF) whenever s₁/s₂ ≥ √(5+4√2) ≈ 3.264.
   - At s = 2/5 it suffices that s₂²/S ≤ (7 − 2√10)/4.
6. **Nonedge rank bound (NR).** If ij is not an edge, then rank Z_ij + rank B_ij ≤ 9 and rank A_ij + rank V_ij ≤ 9.
7. **Next target:** the balanced bipartite case, i.e. Δ ≥ 4t − 2S_B.

# Addendum (16): pairwise compensation, vertex-cover collapse, saturated edges (taken as given)
Assume no traces over three or more sites, e.g. a triangle-free cancellation graph. Let R = s₁zb†, T = s₂av†, D = R − T (this D is the earlier E), and t_ij = ‖Tr_ij R‖².
1. **Exact reduction.** ‖D⁽²⁾‖² = (4/9)t, Δ = 3‖D⁽¹⁾‖² + (8/3)t, and
   q_{n,1/2}(C) = S_B + (3/2)‖D⁽¹⁾‖² − (2/3)t.
   - Missing inequality **(TF′)**: S_B + (3/2)‖D⁽¹⁾‖² ≥ (2/3)Σ_edges t_ij.
2. **Weighted intersection compensation.**
   - Statement: Δ ≥ 4 Σ_edges t_ij (1/τ_{i→j} + 1/τ_{j→i}), where τ_{i→j} = Tr(P Q) is the local overlap at j of the supports of D_i = Tr_i D.
   - Proof: the compressed factor I − (1/τ)|ω⟩⟨ω| is PSD, and Tr_j D_i = 2Tr_ij R.
   - **Endpoint** holds if 1/τ_{i→j} + 1/τ_{j→i} ≥ 1 on every edge, e.g. when both overlaps are ≤ 2.
   - **Remaining (TF-budget):** S_B ≥ 2Σ t_ij(1 − 1/τ_{i→j} − 1/τ_{j→i})₊. Each coefficient is ≤ 1/3.
3. **No double spending (computational supports).** If the agreement graph on the supports U × V is triangle-free, all admissible charges to a fixed mismatched entry lie in a single pair.
4. **Pair-to-triple rank transport.**
   - Statement: r_X(K) + r_Y(K) + 3 rank Tr_J R ≤ 3[r_X(J) + r_Y(J)] + rank Tr_K R.
   - Triangle-free consequence: r_X(J∪k) + r_Y(J∪k) ≤ 54 − 3 rank Tr_J R.
5. **Graph realisation.** Every simple graph with at least two edges is the cancellation graph of some rank-2 slice operator with no triple traces, built from edge-indexed words with root-of-unity phases. These operators are positive witnesses, so the graph alone cannot force rigidity.
6. **Weighted cut at s = 2/5.** For bipartite graphs, q_{2/5} ≥ S/5 − (8/15) min s_k², so the sign holds if s₂/s₁ ≤ √(3/5).
7. **Zero-trace vertex-cover theorem (any graph).** If the cancellation graph has a vertex cover A with Tr_i C = 0 for every i ∈ A, then S₁ ≤ 2‖C‖².
   - Proof: run the Q_A separable contraction; the residual dyads are pair-traceless; then use rank-one positivity and Minkowski.
8. **Saturated edges.**
   - If rank Tr_ij X = 9, then a = O_J z and v = −(s₁/s₂)O_J^{−†} b, so C = X − O_J X O_J^{−1}.
   - **Two saturated edges meeting at i** (triangle-free): if supp ρ^z_{ijk} = ℂ³_i ⊗ U and the intertwiner space of U is trivial, then Tr_i C = 0. Combined with item 7, this proves (TF) for structured stars.
   - **A nontrivial intertwiner space** gives a simultaneous invariant-subspace structure, which is still open.
9. **Saturated triangles** force rank ρ^x_{ijk} ≤ 24 for x = z, a, b, v.
10. **Example.** Over 𝔽₃, take words w(a,b) = (a, b, a+b, a+2b), f_r = (1/3)Σ ζ^{r(3a+b)}|w(a,b)⟩ with ζ = e^{2πi/9}, and C = f₀f₂† − f₁f₃†. Every edge is saturated, the graph is K₄, and S₁ = ‖C‖² = 2. This is positive, with slack.

**Open:** the general triangle-free case (low-rank edges and nontrivial intertwiners), and triangles in general.

# Addendum (17): TF-budget refuted; diagonal-sector kernels (taken as given)

1. **TF-budget is false with support-overlap τ** (8 sites, exact integers).
   - Base vectors: z, a, b, v are k-scaled skew one-excitation vectors, plus 2-digit perturbations x_{01}, x_{21}, x_{03}, … .
   - Properties: the operator is on the slice, has no traces over three or more sites, and τ₀₂ = τ₂₀ = 3.
   - At k = 3: S_B = 148, but the {0,2} edge alone demands 216. In general S_B = 16k² + 4 against t₀₂ = 4k⁴.
   - The endpoint still holds: q_{8,1/2} = 366 > 0.
2. **Diagonal-sector decomposition of the integrated term.**
   - Split each T_i into sectors: fix the unequal positions and their letters; only the L equal-letter positions vary.
   - The integrated kernel is K_L(u,v) = (−1)^{d_H}/((L+1) C(L, d_H)).
   - So Σ_i ∫ q(T_i) dx = Σ_σ w_σ† K_{L_σ} w_σ exactly.
3. **Sector classification.**
   - L = 1: K₁ = I − J/2 restricted to the occupied letters; it is PSD iff at most 2 letters are occupied.
   - L = 2 (cells of a 3×3 array): 6K₂ has entries 2 on the diagonal, −1 at distance 1, 2 at distance 2. It is PSD iff the relation "equal or at distance 2" is transitive on occupied cells. The forbidden non-transitive triple has λ_min = (3 − √33)/12.
4. **Theorem (all n).** If, in some local bases, every sector of every T_i is
   - L = 0, or
   - L = 1 with ≤ 2 occupied letters, or
   - L = 2 and transitive, or
   - any L with ≤ 2 letters per position,

   then S₁(C) ≤ 2S − 2S_B.
   - Quantitative form, when there are no traces over four or more sites: S₁ ≤ 2S − 2S_B + ½R_bad, where R_bad is the norm of the uncovered sectors. So the endpoint holds if R_bad ≤ 4S_B, and the s = 2/5 sign holds if R_bad ≤ 4S_B + S.
5. **Corrected target:** control the norm of the forbidden sector patterns using the shared rank-2 factorisation.

# Addendum (18): simpler TF-budget counterexamples, spectral compensation, higher-click identity (taken as given)

## TF-budget counterexamples
1. **n = 2.** z = (√99|00⟩ + |22⟩)/10, a = |11⟩, C = zz† − aa†.
   - On the slice, t = 1 and τ = 3 in both directions.
   - S_B = 99/2500 < 2/3, while q_{2,1/2} = 99/5000 > 0.
2. **Product-free family.** Take u = ε² and z, b, a, v built from |00⟩, |11⟩, |22⟩ (cyclic, with ε weights). Set R = zb† and T = av†/(1−2u).
   - The singular values are distinct.
   - S_B/t = 4u + 4u²/(1−2u)² → 0.

## Spectral compensation (SC)
- Setting: no traces over three or more sites. Let Y_i = Σ_{j∼i} (I_j/3) ⊗ Tr_ij D and L_i = ‖Y_i‖² = (4/3)Σ_j t_ij.
- Let K_i be the top-6 Ky Fan sum of σ(Y_i)², and η_i = K_i/L_i.
- **Theorem.** Δ ≥ Σ_i L_i/η_i. (Proof: rank D_i ≤ 6, then von Neumann's trace inequality and Cauchy–Schwarz.)
- **Sufficient condition (SC-budget):** 2S_B + Σ_i L_i(1/η_i − 1) ≥ (4/3)t. In particular it suffices that η_i ≤ 2/3 for every i.
- **Disjoint edges:** the endpoint holds if σ₁(E_ij)² + σ₂(E_ij)² ≤ (2/3)‖E_ij‖² for every edge, where E_ij = Tr_ij R.

## Exact higher-click identity (H)
- Let h_k = ‖P_k D‖² and D = R − T. Then P_k D = 2P_k R for k ≥ 2, and
  **q_{n,1/2}(C) = S_B + (3/2)h₁ + ½ Σ_{k≥2} [1 − (−2)^k] h_k.**
- The coefficients are +3/2, −3/2, +9/2, −15/2, +33/2, … . Three-click sectors therefore help positivity.
- **(TC)**, with no four-click sectors: h₂ ≤ h₁ + 3h₃ + (2/3)S_B. The endpoint holds whenever h₃ ≥ h₂/3.
- At s = 2/5, (TC) weakens to h₂ ≤ h₁ + 3h₃ + (2/3)S_B + S/6.
- **Spectral version up to three clicks:** 2S_B + Σ_i L_i(1/η_i − 1) + 9h₃ ≥ 3h₂.

Open: universal spectral compensation, and the full single-click endpoint.

# Addendum (19): hypergraph removal, pure odd-sector theorem, weighted budget (WB), Gram-relaxation obstruction (taken as given)

1. **Hypergraph removal theorem.**
   - Definition: let 𝓗 be the hypergraph with a hyperedge T (|T| ≥ 2) whenever P_T(x_a y_b†) ≠ 0 for some a, b ∈ {1,2}. This includes the cross dyads.
   - Statement: S₁/‖C‖² ≤ 6χ_f(𝓗)/(1 + 2χ_f(𝓗)). Hence χ_f ≤ 5/2 implies q_{n,2/5} ≥ 0, for every n.
   - Proof idea: apply no-click removal of the complement of an independent set A. All four contracted dyads are pair-traceless on A, so one may re-SVD and get Σ_{i∈A} p_i ≤ 2p₀. Then use a fractional cover.
   - Consequences: bipartite gives ≥ 1/25; a 5-cycle gives ≥ 0; tripartite transversal triples give χ_f ≤ 3/2 and hence ≥ 1/10.
2. **Sector expansion of t.**
   - 4t = Σ_{k≥2} ((−2)^k − 1 + 3k) H_k. The coefficients are 9, 0, 27, −18, 81, −108, …
   - Three-click sectors contribute zero to t.
3. **Pure odd-sector theorem.** If the singular dyads have no even-click sectors of order ≥ 2, then S₁ ≤ 2S, for all n.
   - (TF3), valid when there are no sectors above order 3: H₂ ≤ H₁ + 3H₃ + (2/3)S_B. This is the same as (TC) in Addendum (18).
   - So it is enough to put only the EVEN-order sectors in 𝓗.
4. **Weighted budget.** Let F_ab = √(s_as_b) x_a y_b† and 𝓔(A) = Σ_{ab} Σ_{T⊆A, |T|≥2 even} (2^{|T|} − 1)‖P_T F_ab‖².
   - Then Σ_{i∈A} p_i ≤ 2p₀ + 2𝓔(A).
   - **(WB)** For any weighted cover with total weight Λ, the condition 2Λ + 12Σλ_A𝓔(A) ≤ 5 gives the s = 2/5 sign.
5. **Obstruction to the Gram relaxation.**
   - Construction: 21 sites, φ = (|00⟩+|11⟩)/√2, P = |φ⟩⟨φ|, Q = I₄ − P. Take G_∅ = I, G_i = (13/105)P + (1/7)Q, G_ij = (3/140)Q, and G_J = 0 for |J| ≥ 3.
   - Constraints satisfied: Gram positivity, the slice condition, click-sector positivity, and swap-sign positivity.
   - Formal score: −1/25.
   - Consequence: any proof needs tensor-factorisation identities beyond these constraints. This is consistent with agentCP's SDP finding.
6. **Priority:** control the EVEN-sector mass.
