# Agent CG3: proof of the first Bernstein profile G₁ for qubit sites, all n

**Theorem G1 (d = 2, every n, every frame).**

  Σ_{j=1}^{n} g(P_j) ≥ −½ √(Σ_j C(ρ_{jL})²) · √(Σ_j C(σ_{jL})²) ≥ −2 D_U D_V.

For orthonormal frames, D_U = D_V = 1. So this is the profile G₁ = Σ_j g(P_j) ≥ −2 of CGSL_n. It holds for every n. It implies AH_n(0) (= T₁) for qubit sites, all n.

The proof uses three ingredients:
- the P1 mechanism (agentAH2, Theorem P1, Steps 0–5), keeping the Wootters roof value instead of bounding it by ‖λ‖;
- the Osborne–Verstraete monogamy theorem for n+1 qubits;
- one Cauchy–Schwarz.

The physical picture: **the first-order part of CGSL is a monogamy statement for the logical qubit L.**

Every step was checked numerically. Run scripts as `python3 -I <script>` from `lemma/agentCG3/`; §5 lists the checks.

---

## 0. Notation

- Sites 1..n, each C² (d = 2). H = (C²)^{⊗n}.
- U = [u₀ u₁] and V = [v₀ v₁] are arbitrary (not necessarily orthonormal) frames in H.
- L_j = I − F_j on H⊗H.
- P_j[(k,l),(k′,l′)] = ⟨u_k v_l|L_j|u_{k′} v_{l′}⟩.
- g(P) = r₂ + r₃ + r₄ − r₁ = inf_{|det M| = 1} vec(M)† P^Γ vec(M) (lemma verified in agentCGSL/lemma_check.py; re-verified in sanity.py).
- **Logical register.** ψ = Σ_k u_k ⊗ |k⟩_L and φ = Σ_k v_k ⊗ |k⟩_L in H⊗C²_L. Marginals: ρ_{jL} = Tr_{[n]∖j}|ψ⟩⟨ψ| and σ_{jL} likewise (4×4 PSD, unnormalised). ρ_L = Tr_H|ψ⟩⟨ψ| = (⟨u_l|u_k⟩)_{kl}, so det ρ_L = det Gram(U) = D_U².
- **C(·): Wootters concurrence, homogeneous of degree 1.**
  - Pure x ∈ C²⊗C² with 2×2 coefficient matrix X: C(x) = |xᵀ(σ_y⊗σ_y)x| = 2|det X|.
  - PSD ρ: C(ρ) = max(0, λ₁ − λ₂ − λ₃ − λ₄), where λ are the square roots of the eigenvalues of ρ(σ_y⊗σ_y)ρ̄(σ_y⊗σ_y).
  - Wootters' theorem: C(ρ) = min over decompositions ρ = Σ_s x_s x_s† of Σ_s C(x_s). This holds for unnormalised ρ by homogeneity.

## 1. A sector is a bilinear form in the two marginals

Fix M ∈ C^{2×2}, put X = UM (x_k = Σ_i u_i M_{ik}) and ψ^M = Σ_k x_k⊗|k⟩ = (I⊗Mᵀ)ψ. By the polarised form (agentAH2 (0.1), Step 0),

  vec(M)† P_j^Γ vec(M) = ℓ_j(XV†) = Σ_{k,l}⟨x_k v_l|L_j|x_l v_k⟩ = ⟨ψ^M φ|L_j⊗F_L|ψ^M φ⟩ = 𝔅(ρ^M_{jL}, σ_{jL}),

with 𝔅(ρ, σ) := Tr[(L_j⊗F_L)(ρ⊗σ)] on (C²_j⊗C²_L)^{⊗2}. Here ρ^M_{jL} = (I⊗Mᵀ)ρ_{jL}(I⊗Mᵀ)†.

L_j⊗F_L acts as the identity on every other site of both copies, so only the (j, L) marginals enter (agentAH2 Step 1). 𝔅 is real and bilinear in (ρ, σ).

## 2. Pure bound

For pure x, y ∈ C²_j⊗C²_L with coefficient matrices X, Y (rows j, columns L), 𝔅(xx†, yy†) is ℓ_j of the single-site operator A = XY† with no ancilla. That is, ℓ = ‖A‖² − |Tr A|². For a 2×2 matrix,

  |Tr A| ≤ ‖A‖₁  and  ‖A‖₁² = ‖A‖² + 2σ₁σ₂(A).

Hence

  𝔅(xx†, yy†) ≥ −2σ₁σ₂(A) = −2|det X||det Y| = −½ C(x) C(y).   (2.1)

## 3. Roof bound

Decompose ρ = Σ_s x_s x_s† and σ = Σ_t y_t y_t†. By bilinearity and (2.1),

  𝔅(ρ, σ) = Σ_{s,t} 𝔅(x_s x_s†, y_t y_t†) ≥ −½ (Σ_s C(x_s)) (Σ_t C(y_t)).

Minimise over both decompositions and apply Wootters' theorem:

  𝔅(ρ, σ) ≥ −½ C(ρ) C(σ).   (3.1)

This is exactly Steps 3–5 of agentAH2's proof of P1. There the roof value |Σλ_k e^{iθ_k}| was bounded crudely by ‖λ‖₂; here we keep its exact minimum, max(0, λ₁ − Σ_{k≥2}λ_k) = C.

## 4. SL(2) invariance, and the per-sector bound

C((I⊗A)ρ(I⊗A)†) = |det A| C(ρ), because σ_yAᵀσ_y = (det A)A^{−1} for 2×2 A. So for |det M| = 1, (3.1) gives ℓ_j(UMV†) ≥ −½C(ρ_{jL})C(σ_{jL}). Taking the infimum over M:

  **g(P_j) ≥ −½ C(ρ_{jL}) C(σ_{jL})  for every j.**   (4.1)

(In the entanglement-swapping picture, P_j is, up to partial transposes and a factor of 2, the logical two-qubit state obtained by projecting the two copies of site j onto the singlet. g is minus its concurrence, or a non-negative number. (4.1) says that a swap through one singlet produces at most the product of the concurrences.)

## 5. Monogamy, then Cauchy–Schwarz

**Osborne–Verstraete theorem** (PRL 96, 220503 (2006); the n-qubit CKW inequality). For every pure state of n+1 qubits L, 1, …, n:

  Σ_j C(ρ_{Lj})² ≤ 4 det ρ_L.

Here ρ_L is normalised; both sides have degree 4 in ψ, so the inequality also holds unnormalised. Apply it to ψ and to φ:

  Σ_j C(ρ_{jL})² ≤ 4D_U²,  Σ_j C(σ_{jL})² ≤ 4D_V².

Sum (4.1) over j and apply Cauchy–Schwarz:

  Σ_j g(P_j) ≥ −½ Σ_j C(ρ_{jL})C(σ_{jL}) ≥ −½ √(Σ_j C(ρ_{jL})²) √(Σ_j C(σ_{jL})²) ≥ −½ (2D_U)(2D_V) = −2D_U D_V. ∎

**Corollaries.**
- **G₁ holds for qubit sites at every n.** For n = 3 this is the vertex (1,0,0) of the Bernstein triangle. It is the AH_n(0) = T₁ statement in its strongest (CGSL, independent SL(2) per sector) form.
- **The 4-qubit star inequality** (the coordinator's anticommuting-family proof) is the u = v, no-phase shadow of FO♯. Theorem G1 is a different, sector-wise statement: it covers all u ≠ v and independent M_j, but **not** the −3D^{123}D^{123} sharpening of FO♯. See RESULTS.md §4: the negative-only chain (4.1) is too lossy for FO♯, G₂ and G₃.

## 6. Qutrit sites (d = 3): reduction to a compressed CKW inequality (CONJECTURE)

Steps 1–4 go through at d = 3 after the plane decomposition of agentAH2 Step 2.

For any orthonormal basis of site j with coordinate planes π:
- 𝔅(ρ, σ) = Σ_π 𝔅₂(ρ^π, σ^π), where ρ^π = (P_π⊗I_L)ρ(P_π⊗I_L)† is a 2⊗2 marginal;
- hence g(P_j) ≥ −½ Σ_π C(ρ^π_{jL}) C(σ^π_{jL}).   (6.1)

(6.1) is PROVED; it is checked adversarially in g1adv3.py.

G₁ at d = 3 would then follow by Cauchy–Schwarz from:

**CONJECTURE cCKW (compressed CKW).** For every pure ψ ∈ (C³)^{⊗n}⊗C²_L and a fixed orthonormal basis at each site:

  Σ_j Σ_{π ⊂ site j} C(ρ^π_{jL})² ≤ 4 det ρ_L.

- At n = 1 it is an equality (Cauchy–Binet: Σ_π |2×2 minors|² = det).
- NUMERICAL: ckw3.py gives a maximum ratio of 0.99998 at n = 2 and 0.99999997 at n = 3, with no violation.
- A Kraus-measurement reduction to Osborne–Verstraete proves it only with an extra factor (d−1)² = 4. The loss is the step Σ_π(Σ_{o_j = π} c_o)² ≤ (Σ_o c_o)². A sharper argument would need a 2⊗3⊗N analogue of the Osborne–Verstraete lemma.

## 7. Checks (all run; outputs in RESULTS.md)

| Step | Script | Result |
|---|---|---|
| g(P) = inf_{\|det M\|=1} ℓ, P_S against brute-force partial traces | sanity.py | ℓ error ≤ 3·10⁻¹⁵; g = min to 10⁻⁹ |
| (4.1) per-sector bound, adversarial L-BFGS | g1adv.py | min of g_j + ½CC: −1·10⁻⁸ (n = 3), +2·10⁻⁸ (n = 4) |
| (4.1), (OV), final, random frames | g1chain.py | all gaps ≥ 0 |
| OV ratio Σ_jC²/4detρ_L, adversarial | ckw3.py (d = 2) | max 0.99999999 (n = 3) |
| Theorem for **non-orthonormal** frames, adversarial | g1adv.py (iii) | min [Σg_j + 2D_UD_V]/(D_UD_V) = +7·10⁻⁵ (n = 3), +3·10⁻⁴ (n = 4) |
| (6.1) at d = 3 | g1adv3.py, g1chain.py | min +8·10⁻¹⁰ (adversarial, n = 2) |
| cCKW at d = 3 | ckw3.py | max ratio 0.99998 (n = 2), 0.99999997 (n = 3) |
