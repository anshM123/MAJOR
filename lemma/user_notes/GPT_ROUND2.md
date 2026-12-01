# Round 2 of the parallel chats (tasks A2–E2), Dec 2026 (taken as given)

## C2: H₁ CLOSED at the sharp margin [proved]
**Theorem.** For all n, every rank-≤2 C with ran C ⊆ H₁ and arbitrary co-range satisfies q_{n,2/5}(C) ≥ (1/5)(3/5)^{n−1}‖C‖².

Ingredients:
- **Two-site core (C2.1).** K₀ = A and K₁, K₂ ⪰ (3/25)A, on the whole domain A₁ + A₂ ⪯ I.
- **Shifted core.** L_H(z) = rA_H + s·Vac_H − sT_H + s²(α_H + z)†(α_H + z).
  - It is a two-copy range compression with frame X_z = X_H − (s/√r)|0⟩z (C2.6).
  - The two-copy endpoint at s = ½ plus the identity L^{(2/5)} = (16/25)L^{(1/2)} + (7/25)A_H + (2/25)(Vac − T) give L_H(z) ⪰ (3/25)A_H for every z (C2.8).
- **Phase-POVM absorption.**
  - Rank-one site: the POVM E_j = (1/3)|0 + ω^j 1⟩⟨·|, E_* = |2⟩⟨2| gives E[z†z] = α_L†α_L + Vac_L, and the error is a positive vacancy term (C2.4). This handles any number of light sites with no loss.
  - Rank-two site: a nine-outcome POVM η_pq = |0⟩ + ω^p|1⟩ + ω^q|2⟩ (C2.9) leaves a remainder B_i. Its negative part is bounded locally (C2.10): B_i − γA_i ⪰ (8/25)b_i I − ((2/5)d_i + (6/25)b_i)P_i^+.
- **Shared logical qubit.** ‖P_i^+ P_j^+‖ ≤ ½ ⇒ ‖Σ w_i P_i^+‖ ≤ (Σw + max w)/2 (C2.11).
- **Two global estimates.**
  - (C2.12) K_c ⪰ (1/5)(1 − X)I, with X = Σe_i + max(d_i + b_i).
  - (C2.13) K_c ⪰ (3/25 − Y_M/5)I.
- **Scalar dichotomy, closed by a rational certificate.**
  - Retain j = argmax(d + b) and k = argmax d among the rest.
  - Combine the two failures with weights 8/25, 17/25 and 59/100 against t = 1016/3125.
  - The four 2×2 determinants are all positive.
- Sectors c ≤ 4 follow from the earlier sector theorem.

## E2: hunt [numerical + proved pieces]
- **No negative value, and no value below μ_n, anywhere.**
- **D1 tensor amplification excluded [proved].** S_n ≥ 189/65 for every branchwise tensor extension, and S_n > 2.58 within Frobenius distance 1/100.
- **Anchor-free three-component family.** Schmidt rank ≥ 2 across every bipartition, for every vector in the plane. Minimum S_n: 1.141 (n = 3), 1.195 (n = 4), 2.12 (n = 6), 2.78 (n = 8).
- **H₁ with several heavy blocks, n = 14–20:** S ≥ 13.5. (Superseded by C2.)
- **Weighted-swap H₁ condition [proved]:** D = d_max + Σ(d_i − b_i) ≤ (1 − 0.6^c)/2. (Superseded by C2.)

## D2: Hadamard 4×4 [proved]
- **Kernels.** G_i = A_i ⊗ B̄_i and H_i = G_i − (2/5)t_i t_i†.
- **Best local constant.** c_i = 1 − (2/5)Tr(P_iQ_i) = 3/5 − (2/5)cos²θ_i. Bounded-block constant products fail by the exact factor Π[1 − (2/3)^{k_j}].
- **Sharp inequality.** ⊙H ⪰ μ_n ⊙G, via a Schur reduction plus the product-anchor theorem. (The span of product vectors contains a product vector, so this was already covered by item 8.)
- **NEW: D2+ [proved].** ⊙H ⪰ (1/3)⊙((3/5)G + (2/5)E) + (2/3)⊙E, where E_i = A_i ⊗ B̄_i^⊥ is the local leakage.
  - Consequence: R ≥ μ_n(1 + (2/3)Σ_i ℓ_i), with ℓ_i = ‖C(I − P_i)_i‖²/‖C‖².
  - This is stability uniform in n, within product spans.

## B2: pinned Schur invariant [proved + REFUTED]
- **Block tensorization criterion (BT) [proved].** β + Σ_{ℓ≥1} 3^{−ℓ} Π_j(ν_j η_{j,ℓ}) ≤ 2/3 ⇒ B3 for a tensor-product anchor.
- **GHZ trimer anchors g^{⊗k} [proved, exact rational certificates].** The bounds are β ≤ 2/5, ν ≤ 201/100, η₁ ≤ 37/100 and η_ℓ ≤ 1/4. The result covers an open neighbourhood of the GHZ trimer, uniformly in k.
- **Approximate anchors.** An O(ε) operator-norm bound is proved. Quadratic error in operator norm is FALSE: there is an exact derivative 22/25. Numerically, however, λ_min grows like δ².
- **B3 is FALSE in general.**
  - Counterexample: n = 21, anchor GHZ₂ on 21 sites, v = Σ_{x≠0,1} |x⟩|x̄⟩; the value is ≈ −3.274e−5. An exact rational script exists.
  - The test vector has huge Schmidt rank, so it says nothing against the conjecture itself.
- **Every in-plane anchor fails** on E = GHZ₂₁ ⊗ span{|0⟩, |1⟩} (n = 22), and on an open neighbourhood of planes. Yet the sharp margin holds on E by tensor factorisation.
- **Suggested fix:** require positivity only on test vectors that come from rank-2 witnesses (Schmidt rank ≤ 2). This is non-convex.

## A2: SCI_κ [partly proved]
- **D1 [proved].** m = 9/25 exactly; κ_* = 364016/369243. Over the whole ε family, inf κ_* = 62/65.
- **Random C [numerical].** Minimum κ_*: 10.5 (n = 3), 2.32 (n = 4), 1.70 (n = 5).
- **New near-equality family [proved].** R/μ → 1.0662 and κ_* = (1 − z^N)/(1 − z^{N−1}) → 1.
- **Exact 36×36 formulation.** m_i = min over rank Z ≤ 2 of the quotient ⟨Z, H_i Z⟩/⟨Z, N_i Z⟩, together with the trace identities (4).
- **Obstruction [proved].** The twirled spectral, PPT and two-block-positive constraints alone admit κ = 0 (abstract H_*, N_*, n ≥ 8). Any proof must use the compatibility of the physical slice frames.
- **C-dependent certificate [proved].** ℓ_i N_i ⪯ H_i ⪯ u_i N_i ⇒ R ≥ ℓ_i(1 − p_i/3) − u_i p_i/15, which gives κ_cert in (8).
  - It certifies 5/5 random C at n = 4, 5 and fails at n = 3, where the unrestricted minimum is negative.
