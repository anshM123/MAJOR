# agentUN: the slice-free inequality U(n)

Labels:
- **[proved]**: argument given here. User notes are taken as true.
- **[numerical]**: float optimisation. "Max 1" means 1 to ≥ 12 digits, and never above.
- **[conjecture]**.

Housekeeping: only this directory was written. Nothing was committed. No background jobs are left running. LL's
scripts are copied, unmodified, to `fromLL/`.

## 0. Verdict

- **U(n) is not proved for all n.** It is proved for:
  - n = 1, in every d and for every s (§2);
  - every n when d = 2, at s = ½ (§4);
  - every n in the "one shared vector" cases u = a or b = w, for s ∈ [½, 2/d] (§4).

  At n = 2 it is also proved in these shared-vector cases for every s ∈ [0, 2/d] and every d (§3). The general n = 2
  case is only [numerical].
- **Main structural finding [proved].** There is a natural operator-valued strengthening of Binet–Cauchy that
  implies U(n): 2-positivity, called C₂(n) below.
  - At s = ½, C₂(n) is *exactly* the statement that the Werner state ρ_W ∝ I − ½F on ℂ^d ⊗ ℂ^d is **not n-copy
    distillable**.
  - α = ½ is the boundary of the conjectured NPT-bound-entangled region of DiVincenzo–Shor–Smolin–Terhal–Thapliyal.
    To my knowledge this is open for every n ≥ 2. This is recalled from the literature, not checked here.
  - So the "operator-valued Binet–Cauchy" route to U(n) is at least as hard as a known open problem. U(n) itself is
    strictly weaker than C₂(n), so U might still be easier.
  - C₂(n) holds numerically for d = 3 at n ≤ 5, and for d = 4 at n ≤ 3.
- **The induction fails already at n = 2 [proved].** The abstract inductive step Γ' ↦ Γ'⊗(I − sF) − (1−s) I⊗F does
  not preserve N ≤ 1. It also fails when Γ' is required to satisfy every natural extra hypothesis: one-sided spectrum,
  C₂, even complete contractivity.
  - The witness is all four vectors equal to φ, the maximally entangled state on 2 sites, with Γ' = −I + (2/3)F.
    Then N(Γ') = 1 and ‖Γ'^{T₂}‖ = 1, but N(Λ(Γ')) = 10/9.
  - So the step must use the specific tensor structure Γ_{n−1} = (1/s)E^{⊗(n−1)} − (1/s − 1)I. The tensor-stable form
    of that information is C₂, which is the distillability problem above.

## 1. Set-up [proved]

- Notation:
  - F_J swaps the sites J between the two copies.
  - Γ_s = Σ_J λ_J F_J, with λ_∅ = 1 and λ_J = −(−s)^{|J|−1}. Equivalently Γ_s = (1/s)⊗_i(I − sF_i) − (1/s − 1)I.
- The 4-vector form: ⟨u, Ψ_s(ab†) w⟩ = ⟨u⊗b, Γ_s(a⊗w)⟩ =: V(u,b,a,w).
  - U_s(n) ⟺ N(Γ_s) := sup |V| over unit vectors ≤ 1.
  - The script `unlib.py` computes N by exact alternating top-singular-vector updates. It reproduces every LL number:
    1, 1, 1.1333, 1.1 (d = 5), 4/3 (`logs/t_basic.log`).
- **Partial transpose.** Let Θ := Γ^{T₂}, the transpose on copy 2. Then
  - V(u,b,a,w) = ⟨u⊗w̄, Θ(a⊗b̄)⟩;
  - F^{T₂} = dΩ, where Ω is the normalised maximally entangled projector of (copy 1 site i, copy 2 site i);
  - Θ_s = (1/s)⊗_i(I − sdΩ_i) − (1/s − 1)I.
  So **U(n) ⟺ |⟨x, Θy⟩| ≤ 1 for all unit product vectors x, y**, product across the copy-1 | copy-2 cut.
- The eigenvalues of Θ_s are the sector multipliers c_K of LL §1.3. Hence **Θ_s ≤ I ⟺ s ≤ 2/d**. The φ_d obstruction is
  exactly the failure of Θ ≤ I.

## 2. n = 1 [proved, every d and s]

- Ψ_s(M) = M − Tr(M)I does not depend on s.
- V = ⟨u,a⟩⟨b,w⟩ − ⟨u,w⟩⟨b,a⟩ = ⟨u∧b, a∧w⟩. So
  |V| ≤ √((1 − |⟨u,b⟩|²)(1 − |⟨a,w⟩|²)) ≤ 1.
- Equality holds iff u ⊥ b, a ⊥ w and span{u,b} = span{a,w}.
- **Unit ball of the one-site swap algebra.** N(αI + βF) ≤ 1 ⟺ |α|, |β|, |α+β| ≤ 1 (a hexagon).
  - Sufficiency: the six vertices give |p|, |q|, |p − q| ≤ 1.
  - Necessity: the tests u = a ⊥ b = w, u = w ⊥ a = b, and all four vectors equal.

## 3. n = 2

**Affine in s [proved].**
- V_s = V_0 + s⟨u,w⟩⟨b,a⟩. So U_s(2) for all s ∈ [0, 2/d] follows from the two endpoints s = 0 and s = 2/d.
- At d = 3 these endpoints cover s = ½ and s = 2/3. At s = ½ the bound must use d ≤ 4, because 2/d ≥ ½ ⟺ d ≤ 4.

**Matrix form [proved; checked to 1e-16 in `checkA.py`].** Write vectors as d×d matrices, a = vec A and so on. Then
V = tr(U†A)tr(B†W) + s·tr(U†W)tr(B†A) − tr(AU†WB†) − tr(AB†WU†).

**Shared-vector case u = a [proved; any d; 0 ≤ s ≤ 2/d].**
- V(a,b,a,w) = ⟨b, Γ_a w⟩, with the Hermitian operator Γ_a = I − ρ^a_1⊗I − I⊗ρ^a_2 + s·aa†.
- Take the Schmidt form a = Σσ_i e_i⊗f_i, with r ≤ d terms.
  - On e_i⊗f_j with i ≠ j, Γ_a acts as 1 − σ_i² − σ_j² ∈ [0, 1].
  - On span{e_i⊗f_i} it is diag(1 − 2σ²) + s·σσᵀ. Its quadratic form is 1 − 2Σσ_i²|β_i|² + s|Σσ_iβ_i|².
    - Upper bound: by Cauchy–Schwarz the form is ≤ 1 − (2 − sr)Σσ_i²|β_i|² ≤ 1. **This is where s ≤ 2/d enters.**
    - Lower bound: the form is ≥ 1 − 2 max σ_i² ≥ −1.
- So ‖Γ_a‖ ≤ 1. The case b = w follows from the symmetry V(u,b,a,w) = V(b,u,w,a).
- This covers the numerically typical extremals (u = a, b = w; see `ext2.py`).

**General n = 2.**
- [numerical] Max 1 at d = 3 (s = ½, 2/3) and at d = 4 (s = ½).
- [proved] The shared-vector bounds plus Θ ≤ I are not enough. On the 2⊗2 space spanned by the four vectors, those
  facts allow Θ_S = I − 4|Φ⟩⟨Φ| (Φ is a 2-qubit Bell vector). That operator gives |⟨00|Θ_S|11⟩| = 2.
- A full proof must therefore control entangled directions inside span{a,u} ⊗ span{w̄,b̄}. That is §4.

## 4. Operator-valued Binet–Cauchy = 2-positivity = Werner undistillability

**Lemma 4.1 [proved].** Suppose |⟨ξ, Θξ⟩| ≤ ‖ξ‖² for every ξ of Schmidt rank ≤ 2 across the copy cut. Call this
condition C₂(n). Then U(n) holds.
- Proof: x = a⊗p and y = u⊗q lie in S = span{a,u} ⊗ span{p,q}. Every vector of S has Schmidt rank ≤ 2.
- So P_SΘP_S is Hermitian with numerical range in [−1, 1]. Hence ‖P_SΘP_S‖ ≤ 1, and so |⟨x,Θy⟩| ≤ 1. ∎
- Equivalent form: C₂ says that the maps Tr(·)I ± 𝒢 are 2-positive, where 𝒢 is the map with Choi matrix Θ. The
  proof is then Cauchy–Schwarz adapted to span{a,u}. This does not contradict LL Prop 4.1: the factorisation depends
  on the 2-plane, and no global factorisation is involved.

**Proposition 4.2 [proved].** Let s ∈ [½, 2/d] and write W_s := I − sF ⪰ 0.
- (a) C₁ holds for all n: |⟨x, Θx⟩| ≤ 1 for product x. The reason is that
  I + Θ_s = (1/s)(W_s^{T₂})^{⊗n} + (2 − 1/s)I, and for product x, ⟨x, (W_s^{T₂})^{⊗n} x⟩ = ⟨x', W_s^{⊗n} x'⟩ ≥ 0.
  Hence **U(n) holds whenever u = a or b = w, for every n.**
- (b) **At s = ½:** C₂(n) ⟺ ⟨ξ, (W^{T_B})^{⊗n} ξ⟩ ≥ 0 for all ξ of Schmidt rank ≤ 2, where W = I − ½F.
  - This is the DiVincenzo et al. criterion for the Werner state ρ ∝ I − αF with α = ½ to be **n-copy
    undistillable**.
  - Equivalently, C₂(n) says the n-th tensor power of the 2-positive map X ↦ Tr(X)I − X/2 is still 2-positive.
- (c) **d = 2:** I − (d/2)Ω = I − Ω ⪰ 0, so ‖Θ_{1/2}‖ ≤ 1. Hence **U_{1/2}(n) holds for qubits for every n.**
- (d) **s = 2/3, d = 3:** C₂ reads ⟨ξ, (W_{2/3}^{T₂})^{⊗n} ξ⟩ ≥ −⅓‖ξ‖², with I − 2Ω a reflection. This is a
  quantitative form of the same problem.

**Numerics for C₂ [numerical]** (`c2psi.py`, `c2big.py`; logs in `logs/`).
- s = ½, minimum over Schmidt rank 2 of ⟨ξ, (W^{T_B})^{⊗n} ξ⟩:
  - d = 3: 0 (never negative) at n = 2, 3, 4, 5;
  - d = 4: 0 at n = 2, 3.
  - With Θ ≤ I (d ≤ 4), this gives U_{1/2}(n) for those n, consistent with LL.
- Compression norms at n = 2, d = 3, s = ½:
  - ‖P_{S₁⊗S₂} Θ P_{S₁⊗S₂}‖ = 1 for dim S_i ≤ 4, but 2 for dim S_i ≥ 5;
  - so the maps Tr·I ± 𝒢 are 4-positive but not 5-positive.
- At n = 3, Θ gives 1 for r = 2, 3 (s = ½) and for r = 2 (s = 2/3).
- d = 5: the lower half of C₂ still holds, but Θ ≤ I fails (eigenvalue 3.5). This is why s = ½ breaks at d = 5.
- The Choi matrix of Ψ itself, as opposed to 𝒢, is *not* 2-block-bounded: its value is 1.5 at r = 2.

## 5. The induction

**Recursion [proved].** Γ_n = Λ(Γ_{n−1}), with Λ(G) := G⊗(I − sF) − (1−s) I⊗F. In block form,
Ψ_n(ab†) = [Ψ'(a_kb_l†)]_{kl} − I⊗E'(Σ_j a_jb_j†), where E' = ⊗(id − sT).

**The abstract step fails at n = 2 [proved; exact values].** All four vectors are φ, so
⟨φφ, F_J φφ⟩ = 1, ⅓, ⅓, 1 for J = ∅, {1}, {2}, {1,2}.

| hypothesis on Γ' (1 site) | witness Γ' | N(Λ(Γ')) at s = ½ / 2/3 |
|---|---|---|
| N(Γ') ≤ 1 | −I + F = −Γ₁ | 7/6 / 11/9 |
| + spec Γ'^{T₂} ⊂ [−2, 1] (preserved by Λ) + C₂ + even ‖Γ'^{T₂}‖ ≤ 1 | −I + (2/3)F | 10/9 / 10/9 |

- In the second row Γ'^{T₂} = −I + 2Ω, with spectrum {±1}. So Γ' is "completely contractive" in the Θ-identification.
- Complete boundedness fails as a tool for two reasons:
  - ‖Ψ₁‖_cb = ‖I − F‖ = ‖I − 3Ω‖ = 2, in either identification CB(S₁, B) ≅ B(H⊗K);
  - Λ is affine, and its constant part −(1−s) I⊗F breaks contractivity even for cb-contractive inputs.

**What extra information is needed.**
- (i) The step needs the pair (E^{⊗(n−1)}, I), i.e. the "pencil" ball ℬ_m = {(α,β) : N(αE^{⊗m} + βI) ≤ 1}
  (`pencil.py`, `pencil2.py`) [numerical]:
  - ℬ_m shrinks with m. The radius in direction β/α = −1 is 2.83, 1.89, 1.62 for m = 1, 2, 3; in direction −0.75 it
    is 2.5, 2.5, 2.0.
  - The point Γ_s = (2, −1) stays on the boundary for every m. The binding product test is |0^m⟩, which gives
    α2^{−m} + β ≥ −1.
- (ii) The only tensor-stable operator-valued hypothesis found is C₂, i.e. "2-positivity tensorises for this Werner
  map". That is the n-copy distillability question.
- So the smallest n at which the inductive inequality fails is **n = 2**, under every hypothesis class tested. At the
  same time U(n) holds numerically to n = 6 (LL), and C₂ to n = 5.

## 6. Status

**[proved]**
- U(1);
- the hexagon unit ball;
- U_s(2) is affine in s;
- U(2) when u = a or b = w (any d, 0 ≤ s ≤ 2/d);
- U(n) when u = a or b = w (all n, s ∈ [½, 2/d]);
- U_{1/2}(n) for d = 2;
- C₂ ⇒ U;
- C₂ at s = ½ ⟺ n-copy undistillability of the Werner state at α = ½;
- the abstract induction fails at n = 2;
- ‖Ψ₁‖_cb = 2.

**[numerical]**
- U(2) in general;
- C₂(n) for d = 3, n ≤ 5, and for d = 4, n ≤ 3.

**[conjecture]**
- U(n) for all n;
- C₂(n) for all n. This is the NPT-bound-entanglement conjecture at its boundary point. A proof of U that avoids C₂
  must use product structure beyond Schmidt rank 2.

## Files
- `unlib.py`: the N-norm optimiser.
- `t_basic.py`: sanity checks.
- `ext2.py`: n = 2 extremals.
- `checkA.py`: matrix form and the u = a operator.
- `c2test.py`, `c2psi.py`, `c2big.py`: C_r tests.
- `step1.py`, `witness.py`: the induction witnesses.
- `pencil.py`, `pencil2.py`: pencil balls.
- `kron.py`: complement block. It is unbounded (2), so it is a dead end.
- `fromLL/`: copies of LL.md and its scripts.
- `logs/`.
