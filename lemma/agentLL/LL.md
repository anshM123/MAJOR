# agentLL: Lemma L (rank-one slice bound ‖D − Σ_i I_i⊗Tr_iD‖ ≤ 1)

Labels: **[proved]** = argument given here (user notes taken as TRUE); **[numerical]** = float optimisation
(LBFGS, complex128, random starts; "max 1" means 1 to ≥ 12 digits and never above); **[conjecture]**.
Only this directory was written. Nothing was committed. No background jobs were left running.

## 0. Verdict

- **Lemma L is neither proved nor refuted.** No violation was found [numerical]. The new evidence is indirect but
  stronger than before. L follows from a **slice-free** inequality U(n) (§3), and U(n) holds numerically at
  **n = 2, 3, 4, 5, 6**, with max exactly 1. U(n) is a plain search over four unconstrained vectors, with no penalty,
  so it is more reliable than slice-penalty searches. This extends the numerical support for L from n ≤ 4 to n ≤ 6.
- **Main reduction [proved].** On the slice, W(D) = Ψ(D) for the slice-free map
  **Ψ = 2·⊗_i(id − ½ Tr_i(·) I_i) − id**. This map agrees with W on sectors with |K| ≤ 1 and is defined on all operators.
  Hence
  **U(n): ‖Ψ(M)‖_∞ ≤ ‖M‖_1 for every operator M ⟹ L(n), and also the trace-norm version S(n):
  ‖W(E)‖_∞ ≤ ‖E‖_1 for every slice operator E of any rank.**
  The same holds for the one-parameter family Ψ_s = (1/s)⊗(id − s Tr(·)I) − (1/s − 1)id.
  - Every admissible s lies in [½, 2/3] [proved: necessary for d = 3, n large].
  - The whole interval works numerically at n ≤ 3; the endpoints s = ½, 2/3 also work at n = 4.
- **Duality [proved].** S(n) ⟺ for all unit a, b there is K ∈ span{I_{ij}⊗N} with ‖W_1(ab†) + K‖ ≤ 1.
  Here W_1(M) = M − Σ_i I_i⊗Tr_iM. So "vector-adapted certificates" are exactly the (a,b)-dependent K. The universal
  choice K = Σ_{|J|≥2} λ_J I_J⊗Tr_J(ab†) is the reduction above.
- **Obstructions [proved].**
  - (i) No Cauchy–Schwarz factorisation, by arbitrary operators G, H (not only functions of swaps), proves any
    universal certificate (§4). This sharpens G1 §5.2 in the universal setting.
  - (ii) The truncated map W_1 itself is not a contraction off the slice: W_1(|000⟩⟨000|) has norm 2. So L needs the
    slice at n ≥ 3; at n = 2 it does not [numerical].
  - (iii) The geometric certificate fails in local dimension d ≥ 5 (φ_d test). Yet L itself holds numerically at
    d = 5 (n = 2, 3) and d = 8 (n = 2). So a proof valid for all d cannot use s = ½. It must use qutrit dimension, or be
    vector-adapted.
- Step 4 of the brief (extend to G1) was not reached, because L is not proved. §5 records why the universal
  certificate does not transfer directly to G1.

## 1. Structure of the slice and of Z = W(D) [proved]

1. **Slice = orthogonal pair supports.**
   - Tr_J(xy†) = 0 ⟺ supp_J(x) ⊥ supp_J(y), where supp_J is the range of the J-marginal.
   - Proof: Tr_J(xy†) = XᵀȲ for the J × J^c matricisations. It vanishes iff every column ⟨k|_{J^c}x is orthogonal
     to every column of y.
   - Supports grow with J, so **D = xy† is on the slice ⟺ supp_{ij}(x) ⊥ supp_{ij}(y) for every pair {i,j}.**
     For n = 2 this is just x ⊥ y.
   - Equivalently (Π^x_{ij} ⊗ I) y = 0 for every pair. For fixed y the admissible x form a *linear* subspace.
2. **Consequences for n ≥ 3.**
   - Tr_ī(xy†) = 0, so T_i := Tr_iD maps supp_ī(y) → supp_ī(x). These are orthogonal subspaces, so T_i² = 0.
   - (I_i⊗T_i) y = (ρ^y_i ⊗ I) x and (I_i⊗T_i)† x = (ρ^x_i ⊗ I) y.
   - ⟨x, Z y⟩ = 1 − Σ_i Tr(ρ^x_iρ^y_i) = ‖B(x,y)‖² ∈ [0,1].
3. **Sector form (plan step 1).**
   - Let X_K be the sector with the trace direction exactly on K.
   - X ↦ X − Σ_i I_i⊗Tr_iX acts on X_K as **1 − 3|K|**.
   - W acts as (−2)^{|K|}, Ψ = Ψ_{1/2} acts as **2(−½)^{|K|} − 1**, and Ψ_{2/3} acts as **+1 on even |K| and −2 on
     odd |K|**. So Ψ_{2/3}(M) = M_even − 2M_odd = (3R(M) − M)/2, where R = ⊗(id − 2π_i) is the sector-parity reflection.
   - On the slice only |K| ≤ 1 occurs, so all of these maps coincide with W there. Checked to 1e-16 in `verify.py`.
4. **Four-vector form.**
   - ⟨a, (I_J⊗Tr_J(xy†)) b⟩ = ⟨a⊗y, F_J(x⊗b)⟩ = Tr[Tr_{J^c}(xa†) Tr_{J^c}(by†)].
   - L ⟺ |⟨a⊗y, (I − Σ_iF_i)(x⊗b)⟩| ≤ 1. Dually, L ⟺ |⟨x, W(ab†) y⟩| ≤ 1 for all unit a, b and slice pairs (x, y).
5. **One-site recursion.**
   - Write x = Σ_p x_p⊗|p⟩_n. Every block x_p y_q† lies on the (n−1)-slice, and Tr_nD is fully traceless.
   - Hence **W(D) = (W_{[n−1]}⊗id)(D) − I_n ⊗ Tr_nD.**
   - Block-norm lemma: ‖[B_{pq}]‖ ≤ ‖[‖B_{pq}‖]‖. So L(n−1) implies the ancilla version, ‖(W_{[n−1]}⊗id)(D)‖ ≤ 1.
   - So L(n−1) ⟹ ‖W(D)‖ ≤ 1 + ‖Tr_nD‖ ≤ 2. This is too weak to close an induction.
   - Iterating the slice gives, for any S ⊆ [n], Φ = ⟨B_S(a,y), (I − Σ_{j∉S}F_j) B_S(x,b)⟩. For example, at n = 3,
     Φ = Σ_r ⟨β_r(a,y), (I − F_1 − F_2) β_r(x,b)⟩, where β_r is the site-3 cross product.

## 2. Duality [proved]

- Let 𝒮 be the slice operators and 𝒦 = span{I_{ij}⊗N : N on the complement of {i,j}}. Then
  ⟨I_{ij}⊗N, E⟩ = ⟨N, Tr_{ij}E⟩, so 𝒮 = 𝒦^⊥.
- ⟨a, W(E) b⟩ = ⟨W(ab†), E⟩_HS, because W is HS-self-adjoint.
- Trace-norm/operator-norm duality then gives
  sup{|⟨a,W(E)b⟩| : E ∈ 𝒮, ‖E‖_1 ≤ 1} = min_{K∈𝒦} ‖W(ab†) + K‖ = min_{K∈𝒦} ‖W_1(ab†) + K‖.
- So **S(n) ⟺ ∀ unit a, b ∃ K ∈ 𝒦: ‖W_1(ab†) + K‖ ≤ 1**. Also S(n) ⟹ L(n).
- At n = 2, 𝒦 = ℂI, so the certificate has a single parameter.

## 3. Universal certificates

**Definition.** For λ = (λ_J) with λ_∅ = 1 and λ_{i} = −1:
- Ψ_λ = Σ_J λ_J I_J⊗Tr_J(·);
- Γ_λ = Σ_J λ_J F_J (two copies);
- U_λ(n): ‖Ψ_λ(M)‖ ≤ ‖M‖_1 for all M. Equivalently, |⟨x⊗b, Γ_λ(a⊗y)⟩| ≤ 1 for all unit x, b, a, y.

**Prop 3.1 [proved].** U_λ(n) ⟹ S(n) ⟹ L(n).
- Proof: Ψ_λ − W_1 maps into 𝒦. For slice E, Ψ_λ(E) = W(E), and convexity handles higher rank.

**The s-family.**
- λ_J = (−s)^{|J|}/s, i.e. Ψ_s = (1/s) E_{S∼Ber(s)}[W_S] − (1/s − 1) id, where W_S = ⊗_{i∈S}(id − Tr_i(·)I).
- In words: a random-subset antisymmetrisation, B_S = ×^{⊗S}.
- s = 1 gives the B-form W (fails, 4/3). s = ½ gives Ψ = 2⊗(id − ½Tr I) − id.

**Necessary conditions [proved].**
- Take all four vectors equal to |0ⁿ⟩. The value is 1 + ((1−s)ⁿ − 1)/s ≥ −1 ⟺ (1−s)ⁿ ≥ 1 − 2s. For all n this needs s ≥ ½.
- Take all four vectors equal to φ_d^{⊗m}. The value is (1/s)(1 − 2s/d + s²)^m − 1/s + 1 ≤ 1 ⟺ s ≤ 2/d.
- So for qutrits **s ∈ [½, 2/3]**. For s = ½ this forces **d ≤ 4**: at d = 5 the value is 3/2 − 2/5 = 1.1.

**Numerics [numerical]** (`lamtest.py`, `stest.py`, `lam6.py`, `dtest.py`, `dlam.py`; logs in `logs/`).

| certificate | d | n: max of \|⟨x⊗b, Γ(a⊗y)⟩\| |
|---|---|---|
| s = ½ (geometric) | 3 | 2: 1; 3: 1; 4: 1 (8 starts); **5: 1** (8); **6: 1** (3) |
| s = 2/3 (parity: M_even − 2M_odd) | 3 | 3: 1; 4: 1 |
| s = 0.55, 0.6, 0.65 / 0.7 / 0.8 / 1 | 3 | n = 2: 1 / 1.0333 / 1.1333 / 4/3, i.e. exactly 1/3 + s once s > 2/3 |
| s = 0.3 / 0.4 / 0.6 / 0.7 | 3 | n = 3: 1.19 / 1.06 / 1 / 1.033 |
| λ = (1, −1, ½, 0) (truncated) | 3 | 2, 3, 4: 1 |
| λ = (1, −1, 0) = I − F₁ − F₂ | **any d** (2–6) | n = 2: 1. Gives L(2) and S(2) in every dimension |
| λ = (1, −1, 0, 0) = W_1 | 3 | n = 3: 2 (attained by D = \|000⟩⟨000\|) |
| s = ½ | 2, 4 / 5 | n = 2, 3: 1 / n = 2: 1.1 |
| λ₂, λ₃ = (0.4, 0) and (0.4, 0.2) / six other pairs | 5 | n = 3: 1 / 1.02–1.2 |

**Other numerical checks.**
- S(n) by direct search, ranks up to 9: max 1 at n = 2 and 3 (`ssearch.py`).
- L at n = 2, d = 3: max 1; maximisers have Schmidt rank ≤ 2 (`n2search.py`). With x maximally entangled, the max is
  0.8414 (strict).
- L at higher local dimension: max 1 at d = 5 (n = 2, 3) and d = 8 (n = 2) (`wsearch_d.py`).
- L on the exact entangled slice family x ∈ (span{0,1})^{⊗3}, y ∈ span{|222⟩, one site in {0,1}}: max 1 (`fam.py`).
- Equality set of U: large and mostly entangled. For example ⟨x,y⟩ = ⟨b,a⟩ = 0, with x, b, a, y all entangled at
  n = 2, 3 (`uextr.py`).

**Conjecture U [conjecture].** For qutrits, U_{1/2}(n) and U_{2/3}(n) hold for every n, and probably every
s ∈ [½, 2/3]. This is a clean slice-free statement: **‖2·⊗(id − ½Tr_i(·)I_i)(M) − M‖_∞ ≤ ‖M‖_1**. It implies L and
the trace-norm version S.

## 4. Why U is hard: no Cauchy–Schwarz proof [proved]

**Prop 4.1.** Let n ≥ 2, d = 3, and λ admissible. There are no operators G, H on the two-copy space with
Γ_λ = G†H and ‖Gu‖, ‖Hu‖ ≤ 1 for all unit copy-product vectors u.

*Proof.*
1. Twirl the PSD block [[G†G, G†H],[H†G, H†H]] over local U⊗U (U ∈ U(3)^n). Copy-products are mapped to
   copy-products and Γ_λ is invariant.
2. So WLOG A = Σ a_SΠ_S and C = Σ c_SΠ_S are functions of the sectors (Π_S = antisymmetric on S), with
   |γ_S| ≤ √(a_Sc_S). Here γ_S is the eigenvalue of Γ_λ on Π_S.
3. Take u = |0ⁿ⟩⊗|1ⁿ⟩. Its sector weights are uniform, 2^{−n}, and ⟨u, Γ_λu⟩ = λ_∅ = 1. Then
   1 = Σ 2^{−n}γ_S ≤ Σ 2^{−n}√(a_Sc_S) ≤ 1.
4. Equality forces γ_S ≥ 0 for all S, i.e. Γ_λ ⪰ 0. Then p_S = 2^{−n}γ_S is a probability with E[(−1)^{[i∈S]}] = λ_i = −1.
   So p = δ_{[n]}, and Γ_λ is the B-form 2ⁿΠ⁻.
5. But ⟨u, 2ⁿΠ⁻u⟩ = 4/3 at u = (φ⊗|0⟩^{n−2})^{⊗2}. Contradiction. ∎

**Remarks.**
- The same twirl kills the realigned pairing at n = 1.
- A polarisation proof would need I − F₁ − F₂ ≤ I on copy-rank-2 vectors. That fails: ⟨w,(F₁+F₂)w⟩ = −‖w‖² is
  attained (`rank2.py`).
- So any proof of U (or of L via universal certificates) must use the product structure non-quadratically. An example
  is the user's complementary-pattern argument, which is CS adapted to the vector z.
- For L, G1 §5.2 already showed that swap-function CS fails. The remaining routes are:
  - (a) a non-CS proof of U;
  - (b) (a,b)-adapted K in §2;
  - (c) (x,y)-adapted splittings.

## 5. Status and next steps

**[proved]**
- slice ⟺ orthogonal pair supports;
- the sector multipliers;
- the one-site recursion and the ancilla lemma;
- duality S ⟺ certificates;
- U_λ ⟹ S ⟹ L;
- necessary conditions s ∈ [½, 2/d];
- the CS no-go for universal certificates (Prop 4.1);
- W_1 has norm 2 off the slice.

**[numerical]**
- U_{1/2} at n ≤ 6 and U_{2/3} at n ≤ 4, hence L and S at n ≤ 6 (d = 3);
- L in local dimension 5 and 8;
- I − F₁ − F₂ valid in every d at n = 2.

**[conjecture]**
- L (all n);
- U_s for s ∈ [½, 2/3], d = 3 (all n);
- the n = 2 inequality ‖ab† − I⊗Tr_1(ab†) − Tr_2(ab†)⊗I‖ ≤ 1 for all unit a, b in every dimension. This would give L(2);
  only the Hermitian case a = b was checked by hand.

**G1.**
- Not reached. The universal certificate does not transfer directly to G1. There γ − ⟨x₁⊗y₂, Γ_λ(x₂⊗y₁)⟩ =
  −(1/ρ)Σ_{|J|≥2}((−1)^{|J|} − λ_J) Tr(ρ^{x₁}_Jρ^{y₁}_J), which is not controlled as ρ → 0 unless λ_J = (−1)^{|J|}
  (the B-form, invalid).
- An "(x₁,y₁)-adapted universal λ" is impossible when D₁ has only pair overlaps: that would need λ₂ = 1 > 2/3.

**Most promising next step.** Prove U_{2/3} in the parity form ‖M_even − 2M_odd‖ ≤ ‖M‖_1 by induction on n. The
recursion is Ψ_n = Ψ_{n−1}⊗(id − θt) − (1−θ) id⊗t with θ = s. For scalar Ψ_{n−1} = γ ∈ [−1,1] the step is exactly
the n = 1 Binet–Cauchy bound [proved]. What is missing is an operator-valued version.

## Files
- `g1lib.py`, `wsearch.py`: copied unmodified from agentG1.
- `verify.py`: identity checks.
- `lamtest.py`, `stest.py`, `lam6.py`, `dtest.py`, `dlam.py`, `uextr.py`, `psv.py`: certificate searches and extremals.
- `ssearch.py`: trace-norm S(n).
- `n2search.py`, `wsearch_d.py`, `fam.py`: direct L searches.
- `rank2.py`: the polarisation no-go.
- `structured.py`: library check, n = 4: max 1.
- The L run at n = 3, d = 8 did not finish (about 18 CPU-min, no output) and was killed. It is not counted above.
- Logs in `logs/`.
