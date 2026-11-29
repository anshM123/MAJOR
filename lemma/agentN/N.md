# Agent N: the replica/swap ("shadow") route to EP_k and M_k

Labels: **proved** (argument written here, checked by hand and numerically), **numerical** (optimisation / LP in
floating point; "holds" = no violation found), **conjectured**. Nothing committed. Known results (EP₂, EP₃, M₂, M₃,
Wu–Zou, Tomar) are used as stated and not re-verified. Agent M's Bernstein/induction route is not duplicated.

Notation. H = (ℂ^d)^{⊗k}. q(C) = q_k(t,C) = Σ_J (−t)^{|J|}‖Tr_J C‖², μ = μ_k(t) = (1−2t)(1−t)^{k−1}, 0 ≤ t ≤ ½.
Two replicas H⊗H; F_i swaps copy i, F = ⊗F_i, F_L = ⊗_{i∈L}F_i. P^s_i, P^a_i = (I ± F_i)/2, Π_S = ⊗_{i∈S}P^a_i ⊗_{i∉S}P^s_i.

    Ξ_t = ⊗(F_i − t) = Σ_S (−1)^{|S|} w_S Π_S,   R_t = FΞ_t = ⊗(I − tF_i) = Σ_S w_S Π_S,   w_S = (1−t)^{k−|S|}(1+t)^{|S|},

q(C) = Tr[(C⊗C†)Ξ_t] (swap identity), ‖C‖² = Tr[(C⊗C†)F]. Put **G := R_t − μ I**. Since w_S ≥ (1−t)^k,
G ≥ t(1−t)^{k−1} I > 0. Map form: q(C) = Tr[C†𝒦_t(C)], 𝒦_t = ⊗_i(id − t Tr_i(·)⊗I_i).

Scripts: `nlib.py` (𝒦_t, q), `n1_psdcond.py`, `n2_inspect.py`, `n3_stoch_d2.py` (+ `n3_k4.log`, `n3_k5.log`),
`n4_lp_d2.py`, `n5_lp_psd.py`, `n6_prodplane.py`, `n7_detproof.py`, `n8_prodplane_check.py`.

---------------------------------------------------------------------------------------------------------------

## 1. Exact reformulations (proved)

**1.1 Crossed Gram in swap form, every k and t.** Let u₁,u₂ and v₁,v₂ be orthonormal pairs, V = span u,
V′ = span v, and C = Σ_{rs} c_{rs}|u_r⟩⟨v_s| (every rank-≤2 C has this form with V = ran C, V′ = ran C†). Then

    q(C) − μ‖C‖² = Σ c_{rs} c̄_{r′s′} ⟨u_{r′}⊗v_s| G |u_r⊗v_{s′}⟩ .

For C = z₁|u₁⟩⟨v₁| + z₂|u₂⟩⟨v₂| this is |z₁|²G_{11} + |z₂|²G_{22} + 2Re(z₁z̄₂ b), G_rr = ⟨u_rv_r|G|u_rv_r⟩,
b = ⟨u₂v₁|G|u₁v₂⟩. So (Wu–Zou Prop. 7.1, extended to all k, t and with the margin μ):

    M_k ⟺ |⟨u₂⊗v₁|G|u₁⊗v₂⟩|² ≤ ⟨u₁v₁|G|u₁v₁⟩⟨u₂v₂|G|u₂v₂⟩  for all orthonormal pairs.          (CCS)

(Diagonal entries satisfy G_rr ≥ (1−t)^k − μ = t(1−t)^{k−1} > 0, the rank-one shadow bound.) EP_k is the case
t = ½, μ = 0, G = R_{1/2} = ⊗(I − ½F_i) (Song–Chen/Wu–Zou R).

**1.2 Separability form.** Let G_{V,V′} = (P_V⊗P_{V′}) G (P_V⊗P_{V′}), an operator on V⊗V′ ≅ ℂ²⊗ℂ². Then

    M_k for all C ∈ L(V′,V)  ⟺  G_{V,V′} is PPT  ⟺  G_{V,V′} is separable (Horodecki, 2×2).

Proof. q(C) − μ‖C‖² = Tr[(C⊗C†) F G_{V,V′}] = ⟨ψ_C|G_{V,V′}^Γ|ψ_C⟩, and ψ_C ranges over all of V⊗V̄′. ∎
The useful direction is constructive: **if G_{V,V′} = Σ_i A_i⊗B_i with A_i, B_i ≥ 0, then (CCS) holds**, by
⟨u₂v₁|A⊗B|u₁v₂⟩ = ⟨u₂|A|u₁⟩⟨v₁|B|v₂⟩, termwise Cauchy–Schwarz, then Cauchy–Schwarz over i. So M_k (all C) is the
statement "every 2×2 compression of R_t − μ across the replica cut is separable". A global separable
decomposition of R_t − μ cannot exist (R_t is not separable for t > 1/d, and M_k is false for rank ≥ 3), so any
proof must use the compression.

**1.3 Common plane ⇔ Hermitian.** If V = V′ (ran C, ran C† ⊆ V, includes all normal C), write C = H₁ + iH₂ with
H_j Hermitian on V. Since 𝒦_t is HS-self-adjoint and Hermiticity-preserving, q(C) = q(H₁) + q(H₂), and
‖C‖² = ‖H₁‖² + ‖H₂‖². So M_k on L(V) ⟺ M_k for Hermitian C on V.

**1.4 PSD sector.** For C = λ₁P₁ + λ₂P₂ ≥ 0 (f₁ ⊥ f₂): q = λ₁²T₁₁ + λ₂²T₂₂ + 2λ₁λ₂T₁₂ with
T_jl = ⟨f_jf_l|Ξ|f_jf_l⟩ = Σ_{K⊆[k]} (−t)^{k−|K|} Tr(ρ_j^K ρ_l^K) (ρ_j^K = reduced state of f_j on the kept set K).
Hence **M_k(PSD) ⟺ T₁₂ ≥ −√((T₁₁−μ)(T₂₂−μ))** (copositivity; only the negative side matters), which is (CCS) with
u = v = f. In sector form, f₁f₂ = (v₊+v₋)/√2 and ⟨v_±|F_L|v_±⟩ = τ(L) ± τ(L^c), τ(L) = Tr(ρ₁^Lρ₂^L), so

    T₁₂ = ½(⟨v₊|Ξ|v₊⟩ − m₋),  m₋ = Σ_{S odd} w_S ⟨v₋|Π_S|v₋⟩ = ⟨v₋|R|v₋⟩,  ⟨v₋|Π_S|v₋⟩ = 2‖Π_S(f₁⊗f₂)‖² (S odd),

the brief's decomposition (b): q = Σ_{S even} w_S a_S − λ₁λ₂ m₋. For C = P (projector) this reads
Σ_{T odd}(r^{|T|} − r) b_T ≤ 3 E_{g∈V} Σ_{S even}(r^{|S|} − 1)A_S(g), r = (1+t)/(1−t), b_T = ⟨v₋|Π_T|v₋⟩,
A_S(g) = ‖Π_S(g⊗g)‖² (Haar average over unit g ∈ V; uses E[gg†⊗gg†] = P^{sym}_{V⊗V}/3): the antisymmetric mass at
|T| ≥ 3 must be paid by the entanglement of the vectors of V.

**1.5 The "min" shortcut fails (numerical).** The tempting sufficient condition T₁₂ ≥ −min(T₁₁−μ, T₂₂−μ),
equivalently P𝒦_t(P)P ≥ μP for every rank-2 projector P, is **false** for k ≥ 3: min ⟨f|𝒦_t(P)|f⟩ − μ =
−0.0743 at (d,k,t) = (2,3,½), (3,3,½), −0.0728 at (2,4,½), −2.6e−4 at (2,3,0.3) (`n1_psdcond.py`). At the (2,3,½)
violator, T₁₂ + √((T₁₁−μ)(T₂₂−μ)) = +0.0304 (`n2_inspect.py`): the geometric mean in 1.4 is needed. So the PSD
case cannot be closed by any argument that bounds the antisymmetric cross term by one rank-one term alone.

---------------------------------------------------------------------------------------------------------------

## 2. Theorem N2: M_k on every common plane spanned by two product vectors (proved, all k, all d)

**Theorem N2.** Let f₁ = ⊗_i f₁^i, f₂ = ⊗_i f₂^i be linearly independent fully product vectors in (ℂ^d)^{⊗k} and
V = span(f₁, f₂). Then for every 0 ≤ t ≤ ½ and every C with ran C ⊆ V and ran C† ⊆ V (Hermitian, PSD, normal or
nonnormal):

    q_k(t, C) ≥ (1−2t)(1−t)^{k−1} ‖C‖².

Equality is attained (Π₂⊗|e⟩⟨e|^{⊗(k−1)} is of this type: f₁ = 0e…e, f₂ = 1e…e). In particular EP_k holds on
these planes, and M_k holds for all k for the PSD/Hermitian/normal operators supported on them.

*Proof.* Normalise f_j^i, and multiply f₂^i by phases so that x_i := ⟨f₁^i|f₂^i⟩ ∈ [0,1] (the product of the phases
is a global phase of f₂, absorbed in C). Only the Gram data enter. Write C = Σ_{jl} c_{jl}|f_j⟩⟨f_l|, c ∈ ℂ⁴ in the
order (11,12,21,22). For product vectors Tr_J|f_j⟩⟨f_l| = ∏_{i∈J}⟨f_l^i|f_j^i⟩ · |f_j^{J^c}⟩⟨f_l^{J^c}|, hence,
with Γ(y) = [[1, y],[y, 1]], x_J = ∏_{i∈J} x_i and D_s = diag(1, s, s, 1),

    q(C) = c† 𝐌 c,   𝐌 = Σ_J (−t)^{|J|} D_{x_J} (Γ(x_{J^c})⊗Γ(x_{J^c})) D_{x_J},   ‖C‖² = c†(Γ(P)⊗Γ(P))c,

P = x_{[k]} (checked against the direct computation: all four generalised eigenvalues agree to 8 digits, `n6_prodplane.py`). All matrices are real, so real c
suffice. In the basis e_±⊗e_± (e_± = (1,±1)/√2, eigenvectors of Γ) we have D_s = ½(1+s)I + ½(1−s)Z⊗Z and
Z⊗Z: e_{ab} ↦ e_{āb̄}, so both forms split into two 2×2 blocks. With y_i = x_i², Y = P², c₀ = t(1−t)^{k−1}:

*Block B* = span(e₊₋, e₋₊): diagonal in (e₊₋ ± e₋₊)/√2, giving the two scalar conditions

    B₁ = (1−t)^k − ∏(y_i − t) − μ(1 − Y) ≥ 0,     B₂ = ∏(1 − t y_i) − (1−t)^k Y − μ(1 − Y) ≥ 0.

*Block A* = span(e₊₊, e₋₋), in the basis (e₊₊ ± e₋₋)/√2: the J-term is [[1 + y_{J^c}, 2P],[2P, y_J + Y]]
(using x_J x_{J^c} = P), so the condition is N ⪰ 0 for

    N₁₁ = (1−t)^k + ∏(y_i − t) − μ(1+Y),  N₂₂ = ∏(1 − t y_i) + (1−t)^k Y − μ(1+Y),  N₁₂ = 2√Y c₀.

All of B₁, B₂, N₁₁ − 2c₀Y and N₂₂ − 2c₀ are **multi-affine** in (y₁,…,y_k) ∈ [0,1]^k, so each is ≥ 0 iff it is ≥ 0
at the vertices y ∈ {0,1}^k. Let Z be the set of zero coordinates; note μ + 2c₀ = (1−t)^{k−1}.
- B₁: Z = ∅ gives 0. Z ≠ ∅ gives (1−t)^k − (−t)^{|Z|}(1−t)^{k−|Z|} − μ ≥ (1−t)^{k−2}[(1−t)² − t² − (1−2t)(1−t)]
  = (1−2t)t(1−t)^{k−2} ≥ 0 for |Z| even (the worst even case is |Z| = 2; larger |Z| gives
  (1−t)^{k−|Z|}[t(1−t)^{|Z|−1} − t^{|Z|}] ≥ 0), and is larger for |Z| odd.
- B₂: Z = ∅ gives 0; Z ≠ ∅ gives (1−t)^{k−|Z|} − μ ≥ 0.
- N₁₁ − 2c₀Y = c₀ + ∏(y_i − t) − (1−t)^{k−1}Y: Z = ∅ gives c₀ + (1−t)^k − (1−t)^{k−1} = 0; Z ≠ ∅ gives
  c₀ + (−t)^{|Z|}(1−t)^{k−|Z|} ≥ t(1−t)^{k−1} − t^{|Z|}(1−t)^{k−|Z|} ≥ 0.
- N₂₂ − 2c₀ = ∏(1 − t y_i) + c₀Y − (1−t)^{k−1}: Z = ∅ gives 0; Z ≠ ∅ gives (1−t)^{k−|Z|} − (1−t)^{k−1} ≥ 0.
Hence N₁₁ ≥ 2c₀Y ≥ 0, N₂₂ ≥ 2c₀ > 0 and N₁₁N₂₂ ≥ 4c₀²Y = N₁₂², so N ⪰ 0. Both blocks are ⪰ μ·(Gram), i.e.
𝐌 ⪰ μ Γ(P)⊗Γ(P). ∎

Remarks. (i) At k = 1 the block-A inequality is an equality (N₁₁N₂₂ = N₁₂²), so the factorisation N₁₁ ≥ 2c₀Y,
N₂₂ ≥ 2c₀ is sharp. (ii) Random tests of all four inequalities (3·10⁵ points, k ≤ 9) give minimum −5e−14
(`n6_prodplane.py`, `n7_detproof.py`); a direct complex check at (d,k) = (3,2),(3,3),(3,4),(2,5) gives positive
minima (`n8_prodplane_check.py`). (iii) The class contains the extremal Π₂⊗e^{⊗(k−1)}, the GHZ planes
span(0…0, 1…1) (zeros of EP₃ at d = 2), and Kramers-type planes spanned by two product vectors. EP_k on planes
containing a product ray was already known (Wu–Zou Thm 7.3 at k = 3; WORKING_NOTES obs. 1 for all n); what is new is
the sharp margin μ_k for all k on product-spanned common planes, including nonnormal C inside V.
(iv) Where the proof uses the product structure: the Hadamard (site-wise) factorisation of the Gram data makes every
entry multi-affine in the local overlaps y_i. For a general plane this factorisation is lost.

**Not covered:** V ≠ V′ both product-spanned (the nonnormal Wu–Zou zero E₀₁⊗E₀₁⊗I₂/√2 is of this type). There
the same Hadamard form holds, 𝐌 = Σ_J(−t)^{|J|} D_{ω_J}^*(Γ_f(J^c)⊗Γ_g(J^c)^T)D_{ω_J} with ω_J = vec(∘_{i∈J}Ω_i),
Ω_i[l,j] = ⟨g_l^i|f_j^i⟩, but the block splitting uses Γ_f = Γ_g = Ω and fails. Numerically M_k holds there
(minimum generalised eigenvalues 0.03–0.18 on random structured samples, `n8_prodplane_check.py`).

---------------------------------------------------------------------------------------------------------------

## 3. d = 2: a stochastic-dominance strengthening of M_k (numerical, conjectured)

At d = 2, I − tΦ = (1−2t)P_Ω + P_Ω^⊥ per copy, so q(C)/‖C‖² = E[x^N] with x = 1 − 2t ∈ [0,1], where N is the
number of copies at which the Bell measurement of ψ_C = vec C on (H_i, H̄_i) returns Ω. Equivalently (proved,
Bell sampling): N = k − W, where W is the Pauli weight of a string α drawn with probability
|Tr(σ_α C)|² / (2^k‖C‖²). The product minimiser has W* ~ Bin(k−1, ½).

**Conjecture SD2.** For every rank-≤2 C on k qubits, W ≥_st Bin(k−1, ½), i.e. P(N ≥ m) ≤ P(1 + Bin(k−1,½) ≥ m)
for all m. Since x ↦ x^n is decreasing on [0,1], SD2 implies M_k at d = 2 for every t ∈ [0,½] (and the same
for every decreasing function of N). **Numerical:** max over rank-2 C of P(N ≥ m) equals the binomial bound to 6
digits for every m at k = 2, 3, 4, 5 (`n3_stoch_d2.py`, `n3_k4.log`, `n3_k5.log`). Proved pieces: m = k is
|Tr C|² ≤ 2‖C‖²; P(Ω at every site of T) = ‖Tr_T C‖²/(2^{|T|}‖C‖²) ≤ 2^{1−|T|} (Schmidt rank 2). These upper bounds
alone do not imply SD2 (inclusion–exclusion has alternating signs).

## 4. LP (Rains-shadow) relaxations: what the linear shadow data can and cannot prove (numerical)

Purify PSD C = Tr_a|X⟩⟨X| with a qubit ancilla a; the variables are the purities a(S) of X on k+1 parties. Valid
linear constraints: Bell/sector-length positivity with local dimensions (d,…,d,2), Rains/HESG swap-sector (shadow)
positivity, Schmidt symmetry a(S) = a(S^c). Minimising q − μ‖C‖² (`n5_lp_psd.py`):
- k = 2: optimum 0 for d = 2, 3, 4, 8, 50 (so the LP proves PSD M₂).
- k = 3: optimum 0 at d = 2 (LP proof of PSD M₃ on qubits), but negative for d ≥ 3 (−0.083 at d = 3, t = 0.3).
- k = 4: negative already at d = 2 (−0.012 at t = 0.3).
Without Schmidt symmetry (general nonnormal C = Tr_a|X⟩⟨Y|) the LP only gives (1−2t)^k (`n4_lp_d2.py`). So the
linear shadow/sector data do not determine M_k beyond k = 3 (this matches K's finding for RCS, and WORKING_NOTES
obs. 5–6). The coordinator's literature items: EHGS's continuous-weight maps ⊗(Tr_j(·)1 − α_j id) with α_j ≤ 1
correspond in replica form to Tr[(M₁⊗M₂)⊗(I − α_jF_j)], which is trivially ≥ 0 because ⊗(I − αF) ≥ 0 as an
operator; our q has the extra global swap (Ξ = FR), i.e. α = 1/t ≥ 2 in their parametrisation, outside their range.
Rains' Thm 3 (Hermitian idempotents in the group algebra) gives exactly Tr[(C⊗C)Π_S] ≥ 0 for PSD C, which is
already used in 1.4 and is not enough by itself (section 1.5, and the LP).

---------------------------------------------------------------------------------------------------------------

## 5. Status and the exact remaining gap

Proved for all k:
- the reformulations of section 1: (CCS) with margin, the separability/PPT form of M_k on 2×2 compressions of
  R_t − μ, the common-plane ⇔ Hermitian reduction, and the sector form of the PSD case;
- **Theorem N2**: M_k (hence EP_k) for every C (any normality) supported on a common plane spanned by two product
  vectors, all d, all t ∈ [0,½], sharp.

Not proved: PSD rank 2 for general planes and all k (task 1); Hermitian indefinite (task 2); general nonnormal.
The exact gap, in the form this route produces:

    For every pair of 2-planes V, V′ ⊂ (ℂ^d)^{⊗k}, the compression (P_V⊗P_{V′})(⊗_i(I − tF_i) − μ)(P_V⊗P_{V′})
    is separable on V⊗V′ ≅ ℂ²⊗ℂ²   (V = V′ and only the copositive part for PSD C).

Theorem N2 proves this for V = V′ product-spanned, where site-wise Hadamard factorisation makes all entries
multi-affine in the local overlaps. The first open cases are (a) V = V′ with V containing no product vector
(PSD case), and (b) V ≠ V′ both product-spanned (nonnormal, contains the Wu–Zou zero). Tested shortcuts that fail:
the min-bound (1.5), the linear shadow LP beyond k = 3 (section 4), and any global separable decomposition (1.2).
For d = 2, SD2 (section 3) is a clean all-k combinatorial target that would give M_k on qubits.
