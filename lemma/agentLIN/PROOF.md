# Agent LIN: proofs of the partial results on G_n-Lin

**G₂-Lin and G₃-Lin are NOT proved here.** This file proves the structural statements and the restricted inequalities that RESULTS.md labels PROVED.

Every step was checked numerically. Run the scripts as `python3 -I <script>` from inside `lemma/agentLIN/`:
- `checks.py` covers the tags [M1] [M2] [M3] [L1] [L2] [L3] [X1] [X2] [X3];
- `t11.py` covers [D2];
- `diagcert2_exact.py` covers [T7]. It does an exact rational verification.

Definitions are those of agentG3Q (PROOF.md §6):
- 𝒱_n = Λ²H ⊗ Λ²H with H = (C²)^{⊗n};
- Ψ ∈ 𝒱_n is read, after realignment, as a complex symmetric bilinear form on H_u⊗H_v;
- W_S consists of the vectors that are singlets on the site pairs (u_j, v_j), j ∈ S;
- f(A) := ‖A‖₁ − 2‖A‖ for a complex symmetric A, where ‖·‖₁ is the sum of the Takagi (= singular) values;
- F(Ψ) = Σ_{S⊆[n]} 2^{|S|} f(Ψ|_{W_S});
- N(Ψ) := Σ_S 2^{|S|}‖Ψ|_{W_S}‖₁.

## 1. Magic-basis form (all n)

Per site, take the orthonormal basis of C²_u⊗C²_v

  m₀ = s = (|01⟩−|10⟩)/√2,  m₁ = (|00⟩+|11⟩)/√2,  m₂ = i(|00⟩−|11⟩)/√2,  m₃ = i(|01⟩+|10⟩)/√2.

Let Mg = ⊗_j m (a unitary on H_u⊗H_v) and T := Mgᵀ Ψ Mg, so that T[k,k′] = Ψ(m_k, m_k′) with k ∈ [4]ⁿ. Write z(k) = #{j : k_j = 0} and I_S = {k : k_j = 0 ∀j∈S}.

**Lemma 1.**
- (a) T is complex symmetric. Ψ|_{W_S} has the same singular values as the principal submatrix T_S := T[I_S, I_S]. Hence F(Ψ) = Σ_S 2^{|S|} f(T_S).
- (b) At n = 1, the element E = ε⊗ε (the realigned 1-dimensional 𝒱₁) becomes T = I₄.
- (c) Let τ be the u-swap on M₄ written in the basis m. Then τ(k) = sym(k) − (Tr k/2)·I + ⋆alt(k), where ⋆ is the Hodge star on antisymmetric 4×4 matrices, (⋆a)₀₁ = a₂₃, and so on. Moreover 𝒱_n = {T = Tᵀ : τ^{⊗n}T = −T}.

*Proof.*
- (a) {m_k : k ∈ I_S} is an orthonormal basis of W_S, because m₀ = s. Two orthonormal bases B, B′ = BU (U unitary) give the matrices BᵀΨB and UᵀBᵀΨBU, which have the same singular values.
- (b) E(x,y) = Tr(Xᵀ εYεᵀ), and εYεᵀ = adj(Y)ᵀ. In the basis (ε, I, iZ, iX)/√2 the form 2det is the identity. [M1: error 2·10⁻¹⁶]
- (c) Realigned symmetric forms are the Y with Y[a,b,c,d] = Y[b,a,d,c]. 𝒱 = Λ²⊗Λ² is the subspace on which the u-swap (a↔b) acts as −1. The u-swap of ⊗_j C²_{u_j} is the product of the site swaps, so in the magic basis it is τ^{⊗n}. The formula for τ is a linear identity on the 16-dimensional space M₄; it was checked on random matrices [M2: error 1.4·10⁻¹⁵]. ∎

**Consequences.**
- Per site, M₄ = C·I ⊕ Sym₀ ⊕ Λ²₊ ⊕ Λ²₋. Here τ = −1 on C·I (the odd–odd part) and on one of Λ²_±, and τ = +1 on Sym₀ (traceless symmetric, even–even) and on the other.
- Real SO(4) conjugation per site commutes with τ, so it preserves 𝒱_n. The subgroup that fixes m₀ (local SU(2) acting as U⊗U on (u_j,v_j), i.e. SO(3) on the triplets) also preserves every sector.

## 2. The n = 2 block form and the reduced dual

**Lemma 2.** At n = 2,

  𝒱₂ = I⊗Sym₀ ⊕ Sym₀⊗I ⊕ (Λ²⊗Λ² of mixed parity),

with dimensions 9 + 9 + 18 = 36. Write P := T_{{1}}, Q := T_{{2}} and c := T_{{1,2}} (a scalar). Then

  T = I⊗P + Q⊗I − c·I₁₆ + Ω,   c = P₀₀ = Q₀₀ = (Tr P + Tr Q)/4,   Ω ∈ Λ²⊗Λ²,

  F₂(T) = f(T) + 2f(P) + 2f(Q) − 4|c|.

*Proof.*
1. T is symmetric and τ⊗τ T = −T. So T lies in (odd⊗even) ⊕ (even⊗odd).
2. The symmetric elements there are I⊗Sym₀, Sym₀⊗I and the antisymmetric⊗antisymmetric blocks. The pieces I⊗Λ² and Λ²⊗Sym₀ are antisymmetric matrices, so they are excluded.
3. Write T = I⊗N_A + N_B⊗I + Ω. Compressing site j to index 0 sends I ↦ 1, Sym₀ ∋ N ↦ N₀₀, Λ² ↦ 0.
4. This gives P = N_A + (N_B)₀₀·I, Q = N_B + (N_A)₀₀·I and c = (N_A)₀₀ + (N_B)₀₀. Since Tr N = 0, c = (Tr P + Tr Q)/4. ∎ [M3: error 2·10⁻¹⁶]

**Lemma 3 (reduced dual at n = 2).** Fix
- a unit x ∈ C¹⁶, viewed as a 4×4 matrix X with rows indexed by site 1 and columns by site 2;
- unit y, z ∈ C⁴, giving x_{{1}} = m₀⊗y and x_{{2}} = z⊗m₀;
- a phase w = x_{12}².

Symmetric contractions Z_∅ (16×16), Z₁, Z₂ (4×4) and a scalar z₁₂ (|z₁₂| ≤ 1) form a dual certificate (agentG3Q Lemma 6b) if and only if all of the following hold:
- (Ω) the Λ²⊗Λ² component of Z_∅ equals that of 2xxᵀ;
- (A) Tr₁Z_∅ + 2Z₁ + (2Tr Z₂ + 4z₁₂)E₀₀ ≡ 2XᵀX + 4yyᵀ + (4zᵀz + 8w)E₀₀ mod C·I;
- (B) Tr₂Z_∅ + 2Z₂ + (2Tr Z₁ + 4z₁₂)E₀₀ ≡ 2XXᵀ + 4zzᵀ + (4yᵀy + 8w)E₀₀ mod C·I.

All products are bilinear (no complex conjugation).

*Proof.* Pair the dual identity Σ_S 2^{|S|}Tr(T_S Z_S) = 2Σ_S 2^{|S|} x_Sᵀ T_S x_S with the three summands of 𝒱₂ in Lemma 2, using the sector formulas there. ∎

[D2] At the four exact tight points of agentG3Q (n2_tight.npy), the forced certificate Z_S = polar(T_S) satisfies (A) and (B) to 6·10⁻⁸ (t11.py).

## 3. Lemma 4: ‖Ψ‖₁ ≥ 4‖Ψ‖ on Λ²⊗Λ² (any D)

**Lemma 4.** For every Ψ ∈ Λ²(C^D) ⊗ Λ²(C^D) (realigned), ‖Ψ‖₁ ≥ 4‖Ψ‖. Equality holds at n = 1, and at Ψ = ω_U⊗ω_V for orthonormal frames.

*Proof.*
1. Let x be a top Takagi vector of Ψ. Take its u|v Schmidt form x = Σ_i λ_i a_i⊗b_i, and set e_ij := a_i⊗b_j, an orthonormal basis.
2. Ψ ∈ 𝒱 implies:
   - Ψ(e_ij, e_ij) = 0 (a product, of rank 1 in the u|v cut);
   - Ψ(e_ij, e_ji) = −Ψ(e_jj, e_ii) (the u-swap).
3. Define
   Z := Σ_{i,j}(2λ_iλ_j − δ_ij) e_ii e_jjᵀ − Σ_{i≠j} 2λ_iλ_j e_ij e_jiᵀ.
4. Z is block diagonal:
   - the block 2λλᵀ − I on span{e_ii} has eigenvalues ±1, because ‖λ‖ = 1;
   - each block [[0, −2λ_iλ_j], [−2λ_iλ_j, 0]] on span{e_ij, e_ji} has norm 2λ_iλ_j ≤ 1.
   So ‖Z‖ = 1.
5. Using step 2, Tr(ΨZ) = 2xᵀΨx + 2xᵀΨx = 4xᵀΨx.
6. Hence ‖Ψ‖₁ ≥ |Tr(ΨZ)| = 4‖Ψ‖. ∎

[L1: ‖Z‖ = 1.000000000000 and |Tr ΨZ − 4xᵀΨx| ≤ 2·10⁻¹⁵ at n = 2, 3. Adversarial minimum of ‖Ψ‖₁/‖Ψ‖ at n = 2 is 4.0000000 (t07.py).]

Consequence: f(T_∅) ≥ 2‖T_∅‖ for every Ψ ∈ 𝒱_n.

## 4. Diagonal pinching and the Bell-diagonal subspace

Let R := ½J₄ − I₄ on C⁴, where J₄ is the all-ones matrix, and η := (−1)^{n−1}.

**Lemma 5.**
- (a) diag(t) ∈ 𝒱_n ⟺ R^{⊗n}t = ηt. Call this subspace 𝒱_n^diag. Equivalently, the ANOVA components of t (uniform measure on [4]) are nonzero only on sets A with |A| ≡ n−1 (mod 2).
- (b) For T ∈ 𝒱_n, diag(T) ∈ 𝒱_n^diag.
- (c) For T ∈ 𝒱_n, Σ_k 3^{z(k)}|T_kk| ≤ N(T).

*Proof.*
- (a) For a diagonal per-site k = diag(d), τ(k) = diag(d) − (Σd/2)·I = −diag(Rd). So τ^{⊗n}diag(t) = (−1)ⁿ diag(R^{⊗n}t), and the condition τ^{⊗n}T = −T becomes R^{⊗n}t = ηt.
- (b) Let G be the Klein group of the per-site matrices diag(1,s₁,s₂,s₁s₂), with s_i = ±1. These lie in SO(4,R), so G^{⊗n} preserves 𝒱_n (§1). The four characters of G are distinct, so the G^{⊗n}-average of T is its diagonal.
- (c) Σ_{k∈I_S}|T_kk| = Re Tr(T_S D) for a diagonal unitary D, and this is ≤ ‖T_S‖₁. Then Σ_S 2^{|S|}·1[k∈I_S] = Σ_{S⊆Z(k)} 2^{|S|} = 3^{z(k)}. ∎

[L3: diag(T) ∈ 𝒱 to 4·10⁻¹⁶]

## 5. Theorem 6: top-point inequality (all n)

**Theorem 6.** For every n and every T ∈ 𝒱_n,

  2·3ⁿ·|T_{0ⁿ,0ⁿ}| ≤ Σ_k 3^{z(k)}|T_kk| ≤ N(T).

Equivalently, Σ_S 2^{|S|}(‖Ψ|_{W_S}‖₁ − 2|Ψ(s^{⊗n}, s^{⊗n})|) ≥ 0. This is G_n-Lin with every operator norm replaced by the value at the common singlet product s^{⊗n} ∈ ∩_S W_S. It is sharp: equality holds at n = 1, and at the n = 2 point [X2] below.

*Proof.*
1. Set h := (−1, ⅓, ⅓, ⅓) ∈ C⁴. Then Σh = 0, so Rh = −h and R^{⊗n}h^{⊗n} = (−1)ⁿh^{⊗n} = −ηh^{⊗n}.
2. Hence h^{⊗n} lies in the −η-eigenspace of the symmetric matrix R^{⊗n}, which is orthogonal to 𝒱_n^diag. So ⟨h^{⊗n}, t⟩ = 0 for t = diag(T).
3. Let c := δ_{0ⁿ} + (η/2)h^{⊗n}. Then t_{0ⁿ} = ⟨c, t⟩.
4. The entries of c are:
   - c_{0ⁿ} = 1 + (η/2)(−1)ⁿ = ½;
   - |c_k| = ½·3^{−(n−z(k))} for k ≠ 0ⁿ.
5. Therefore |t_{0ⁿ}| ≤ Σ_k ½·3^{z(k)−n}|t_k|.
6. Combine with Lemma 5(c). ∎

[L2: ||c_k| − 3^{z−n}/2| = 0 exactly, Tr(T·H^{⊗n}) ≤ 10⁻¹⁶ for H = diag h, both inequalities hold on random T at n = 1, 2, 3. radial.py: the reduced LP value is exactly 1 for n = 1, …, 16, and its optimal vertex is this c.]

In operator language:
- H = (I − 4E₀₀)/3 is traceless symmetric (even–even), so H^{⊗n} pairs to zero with 𝒱_n;
- the certificate is the common Z_S = Π_S·diag(sign c)·Π_S.

## 6. Theorem 7: Bell-diagonal G₂-Lin (computer-assisted, exact)

**Theorem 7.** For every T ∈ 𝒱₂ and every choice of points p_S ∈ I_S (S ⊆ {1,2}),

  Σ_S 2^{|S|}(‖T_S‖₁ − 2|T_{p_S p_S}|) ≥ 0.

In particular, G₂-Lin holds on 𝒱₂^diag. Here F = Σ_k 3^{z(k)}|t_k| − 2Σ_S 2^{|S|} max_{I_S}|t|, and the maxima are entries. By the SO(3)×SO(3) symmetry, the same holds in every rotated magic product basis.

*Proof.*
1. Let t = diag(T) ∈ 𝒱₂^diag (Lemma 5b), and let Π = (1 + ηR^{⊗2})/2.
2. For each of the 256 choices (p_S), diagcert2_exact.py produces rational vectors c_S such that:
   - (i) Π(c_S − δ_{p_S}) = 0, checked exactly in rational arithmetic;
   - (ii) Σ_S 2^{|S|+1}|c_S(k)| ≤ 3^{z(k)} for all k, checked exactly.
3. By (i), t_{p_S} = ⟨c_S, t⟩, so |t_{p_S}| ≤ Σ_k |c_S(k)||t_k|.
4. Summing with weights and using (ii) and Lemma 5(c): Σ_S 2^{|S|+1}|T_{p_S p_S}| ≤ Σ_k 3^{z(k)}|t_k| ≤ N(T). ∎

[T7: "exact certificates verified for 256/256 point choices". Many choices are tight (LP value exactly 1), for example all p_S = 00.]

The certificate is phase-independent (it uses the triangle inequality), so it covers complex T.

## 7. Exact refutations (each is a single explicit point)

1. **[X1] G-Strong is false.** The claim is N(T) ≥ 2‖T‖ + Σ_{S≠∅}2^{|S|}‖T_S‖, i.e. "every sector S ≠ ∅ needs only its operator norm". Counterexample: T = I⊗vvᵀ with v = (1, i, 0, 0)/√2 (isotropic, so T ∈ 𝒱₂).
   - ‖T‖₁ = 4 but the right side is 7.
   - F(T) = 0: this point is tight for G₂-Lin, with f(Q) = +1 > 0 paying for the others.
2. **[X3] The common-Z (Schur) relaxation is false.** The claim is ‖T∘G‖₁ ≥ 2Σ2^{|S|}‖T_S‖ with G = ⊗(J + 2E₀₀), i.e. Z_S = Π_S Z Π_S for one Z. It gives −0.459 and −0.561 at the exact tight points of agentG3Q.
3. **[X2] An exact rational tight point at n = 2.** Take t₀₀ = −1, t = −⅓ on the rest of row 0 and column 0, and t = +⅓ inside, with T = diag(t).
   - T ∈ 𝒱₂, F(T) = 0 exactly (sectors 4 + 0 + 0 − 4).
   - Its Plücker rank (rank of Y as a 6×6 matrix on Λ²) is full, so it is not a product ω_U⊗ω_V.
