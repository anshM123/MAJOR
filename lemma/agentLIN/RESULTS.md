# Agent LIN: G_n-Lin via dual certificates, results

Labels:
- **PROVED**: in PROOF.md, every step checked numerically;
- **NUMERICAL**: adversarial or LP/SDP evidence;
- **CONJECTURE**;
- **REFUTED**: an explicit counterexample.

## Verdict

**G₂-Lin and G₃-Lin are NOT proved.** No counterexample was found either: every search approaches 0 from above. So G₃, and hence the full qubit CGSL₃, remain open by this route.

What is new:

1. **An exact reformulation in a magic basis (all n, PROVED).** It reduces n = 2 to a very explicit problem.
2. **Two inequalities that hold for every n and every Ψ ∈ 𝒱_n (PROVED).**
   - ‖Ψ‖₁ ≥ 4‖Ψ‖.
   - The top-point inequality: G_n-Lin with all operator norms replaced by the value at s^{⊗n}. Its certificate is a closed-form product.
3. **Bell-diagonal G₂-Lin (PROVED, computer-assisted, exact rationals).**
4. **Evidence that no simple closed-form certificate Z_S(x) exists (NUMERICAL).**
   - On a large tight set (about 40 real dimensions at n = 2), the certificate is forced to be Z_S = polar(T_S).
   - Several natural certificate ansätze are refuted exactly.

## 1. Magic-basis form (PROVED, PROOF.md §1–2)

**Setup.**
- In the per-site basis m = (s, Φ⁺, iΦ⁻, iΨ⁺), the element ε⊗ε becomes I₄.
- Ψ ∈ 𝒱_n becomes a complex symmetric T on (C⁴)^{⊗n} with τ^{⊗n}T = −T, where τ(k) = sym k − (Tr k/2)I + ⋆alt k.
- **Every sector is a principal submatrix:** T_S = T[I_S, I_S], with I_S = {k : k_j = 0 on S}.
- So F(T) = Σ_S 2^{|S|} f(T_S), with f = ‖·‖₁ − 2‖·‖.

**n = 2 (36 complex dimensions).**
- The form is T = I⊗P + Q⊗I − cI + Ω.
- Here P = T_{1} and Q = T_{2} are 4×4 symmetric, c = P₀₀ = Q₀₀ = (Tr P + Tr Q)/4, and Ω ∈ Λ²₊⊗Λ²₋ ⊕ Λ²₋⊗Λ²₊ (18 dimensions).
- Then **F₂ = f(T) + 2f(P) + 2f(Q) − 4|c|**. Ω enters only the S = ∅ sector.

**The dual criterion at n = 2** reduces to three matrix identities (PROOF.md Lemma 3):
- (Ω): the Ω-part of Z_∅ equals that of 2xxᵀ;
- (A) and (B): partial-trace identities modulo C·I.

These were checked at agentG3Q's exact tight points, where the forced certificate polar(T_S) satisfies them to 6·10⁻⁸.

**Each piece of the 𝒱₂ structure is needed (NUMERICAL, t17.py).**
- Adding the kernel parts Λ²₊⊗Λ²₊ ⊕ Λ²₋⊗Λ²₋ gives min F/‖T‖ = −0.45.
- Dropping the trace constraint (adding γI) gives −1.33.
- On 𝒱₂ itself the minimum is 1.5·10⁻⁸.

## 2. Proved inequalities

| statement | n | proof |
|---|---|---|
| **L4:** ‖Ψ‖₁ ≥ 4‖Ψ‖ on Λ²⊗Λ², so f(T_∅) ≥ 2‖T_∅‖ | all | explicit Z = (2λλᵀ−I) ⊕ (−2λ_iλ_j pair blocks) from the u\|v Schmidt form of the top vector |
| **L5:** diag(T) ∈ 𝒱^diag = {t : R^{⊗n}t = (−1)^{n−1}t}, with R = ½J − I, and Σ_k 3^{z(k)}\|T_kk\| ≤ N(T) | all | Klein-group pinching |
| **Thm 6 (top point):** 2·3ⁿ\|T_{0ⁿ}\| ≤ Σ_k 3^{z(k)}\|T_kk\| ≤ N(T) | all | closed form: δ₀ ≡ δ₀ + (η/2)h^{⊗n}, h = (−1, ⅓, ⅓, ⅓) = diag(I − 4E₀₀)/3; H^{⊗n} is even–even, so it lies in the kernel; \|c_k\| = ½·3^{z(k)−n} exactly fills the capacities 3^{z(k)} |
| **Thm 7 (Bell-diagonal G₂-Lin):** Σ_S 2^{\|S\|}(‖T_S‖₁ − 2\|T_{p_S p_S}\|) ≥ 0 for all T ∈ 𝒱₂ and all basis points p_S ∈ I_S; in particular G₂-Lin on 𝒱₂^diag | 2 | exact rational LP certificates for all 256 point choices (diagcert2_exact.py) |

**Theorem 6** is G_n-Lin with every sector's top vector forced to s^{⊗n}, i.e. the case of a common x. Its certificate is the common Z_S = Π_S·diag(±1)·Π_S. **It is the only closed-form, all-n certificate found.**

## 3. Numerical evidence for G₂-Lin and G₃-Lin, and for the diagonal case

| test | result |
|---|---|
| n = 2, general 𝒱₂: L-BFGS with smoothed top singular value and an unsmoothed polish (t16.py), and t17.py | min F/‖T‖ = +1.2·10⁻⁸ … +1.5·10⁻⁸ (exact zeros, as in agentG3Q) |
| n = 2, real commuting case (Ω = 0, real P, Q), t09.py | min 0 (−5·10⁻¹⁵) |
| n = 3, general 𝒱₃: warm-restart L-BFGS (t15.py) and smoothed L-BFGS (t16.py), 12 random starts | min F/‖T‖ = +1.5·10⁻⁵ … +6.7·10⁻⁴; **no negative value** |
| n = 3: shape of the near-minimisers (t16.out) | **complement-paired**, f-weighted sector values S ↔ S^c nearly cancel, e.g. (7.888 \| 2.318, 2.053, 2.888 \| −2.888, −2.056, −2.320 \| −7.883). This is the GHZ/F2 pattern of agentG3Q |
| n = 3, local test at diagonal tight points (t10.py) | min directional quotient > 0 (5·10⁻⁴ … 2·10⁻³) |
| diagonal sub-family, CCP/LP (t06.py) | n = 2, 3, 4, 5 real and n = 2, 3, 4 complex: min ≥ 0 (n = 5: 4·10⁻¹³; n = 4 complex: 2.6·10⁻⁴), with tight points found |
| diagonal sub-family, phase-independent LP certificate (diagcert.py) | n = 2 all 25 classes ≤ 1 (exact, Thm 7); n = 3, 301 sampled configurations: worst value 1.000 (only at the all-zero configuration). n = 4: the all-zero configuration gives exactly 1; the sampled run was stopped because it was too slow on the shared machine (diagcert_n4.out) |
| mixed statement N(T) ≥ 2‖T‖ + 2(3ⁿ−1)\|T_{0ⁿ}\| (x_∅ free, all other x_S = s^{⊗n}), t18.py | n = 2: min 3·10⁻⁸; n = 3: min 2.8·10⁻⁶. **CONJECTURE** for all n. Not proved: the Theorem 6 certificate leaves sector ∅ no room |
| top-point LP, radial reduction (radial.py) | value exactly 1 for n = 1, …, 16, attained by the closed form above |

## 4. Why an explicit closed-form Z_S(x) is unlikely (NUMERICAL plus a proved remark)

**The certificate is forced at tight points.**
- Suppose T is tight (F = 0) and every T_S is invertible.
- Then complementary slackness forces Z_S = polar(T_S), the unique symmetric unitary with Tr(T_S Z_S) = ‖T_S‖₁.

**The tight set is large.**
- At the four exact n = 2 tight points, the Hessian of F on 𝒱₂ (72 real dimensions) has 41 zero eigenvalues and is otherwise positive (t14.py).
- Moving along these directions and re-minimising returns to F = 0 at distance O(s²) for several directions. So the tight set is a family of dimension roughly 40.

**Consequence.** Any formula Z_S(x-tuple) has to reproduce the polar decompositions of a generic-looking 40-dimensional family of T. The SDP certificates are not simple tensor products of n = 1 blocks.

**The diagonal case shows the same thing in miniature.** A "separable" certificate, where each sector's representation depends only on its own point, has LP value 1.0952 at n = 2 and 1.1026 at n = 3, so it fails. The working certificates depend on the whole configuration (diagsep.py).

## 5. Refuted routes (each is an explicit point)

| candidate | result |
|---|---|
| **G-Strong**: N(T) ≥ 2‖T‖ + Σ_{S≠∅}2^{\|S\|}‖T_S‖ (sectors S ≠ ∅ pay only their operator norm) | **FALSE**: T = I⊗vvᵀ with v isotropic gives 4 < 7, while F = 0 there |
| **Common-Z / Schur**: Z_S = Π_S Z Π_S for one Z, i.e. ‖T∘G‖₁ ≥ 2Σ2^{\|S\|}‖T_S‖ with G = ⊗(J+2E₀₀) | **FALSE**: −0.46 and −0.56 at the exact tight points (it works only at the top point, Thm 6) |
| Z_∅ = (1−τ)(xxᵀ) + Δ with Δ ∈ span{I⊗M, M⊗I}, ‖Δ‖ ≤ ¼. The ¼ is the spare capacity at n = 2: ‖(1−τ)xxᵀ‖ ≤ ¾, with numerical max 0.75000 | inadequate for y = z = m₀, w = 1. This is a hand argument with a symmetric diagonal ansatz (heuristic, not a full refutation). At the all-m₀ tuple the actual certificate is the diagonal ±1 matrix of Thm 6, not a perturbation of (1−τ)xxᵀ |
| Ω-removal: F(T) ≥ F(T − Ω) | **FALSE** in general (random T: −0.026, t02.py), although Ω is a flat direction at the tight points |
| separable diagonal certificate | **FALSE**: LP values 1.095 (n = 2), 1.103 (n = 3) |
| enlarged families (kernel parts, trace shift) | **FALSE**: −0.45 and −1.33 (t17.py) |

## 6. What a proof must do (lessons)

- Sector ∅ has surplus capacity 2‖T‖ (L4). The singlet-product direction can be paid exactly (Thm 6). The obstruction is the coherent combination of the two: the mixed statement in §3 is already unproved.
- A proof at n = 2 can work with F₂ = f(I⊗P + Q⊗I − cI + Ω) + 2f(P) + 2f(Q) − 4|c|. Ω only touches f(T_∅), and P, Q are generic symmetric 4×4 matrices tied by one trace condition. Even the real commuting case (eigenvalues p_j + q_i − c, with c a common convex combination) is open analytically, though true numerically.
- **Diagonal case for all n (CONJECTURE).** Phase-independent certificates exist for every configuration of basis points, so G_n-Lin holds on 𝒱_n^diag.
  - Proved at n = 2 (exact) and for the top configuration at every n.
  - Numerical at n = 3 (sampled LP certificates) and n = 4, 5 (CCP).
  - A general-n rule must depend on the configuration, since separable rules fail.

## Files (run `python3 -I <script>` from lemma/agentLIN/)

- **Libraries.**
  - lin.py: numpy, W_S bases, magic basis, F;
  - tlin.py: torch, magic basis.
- **Checks of the proofs.** checks.py ([M1] [M2] [M3] [L1] [L2] [L3] [X1] [X2] [X3]); t11.py (Lemma 3 at the tight points); diagcert2_exact.py (Thm 7, exact); radial.py (Thm 6 LP).
- **Searches.**
  - t05, t06 (diagonal), t09 (real commuting), t10 (local tests), t13, t15, t16 (adversarial n = 3), t14 (Hessian / tight-set dimension), t17 (enlarged families), t18 (mixed statement), diagcert.py and diagsep.py (diagonal LP certificates);
  - t01–t04, t07, t08, t12: exploration.
- **Outputs.** t06_*.out, t10_n3.out, t13_*.out, t15_n3.out, t16_n3.out, diagcert_n3.out.
- **Saved points.**
  - diag_tight_n2.npy, diag_tight_n3.npy: diagonal tight points;
  - adv*_best_n3.npy: best n = 3 points from the searches (float32 parameters for tlin.Mag.T_from_p).
