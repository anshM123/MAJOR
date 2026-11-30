# agentSC: single-click EP (Target 1)

Labels: **[proved]** (argument given here; user notes, H4, TRANSFERS45/46 taken as true), **[numerical]** (float optimisation, "max" = best found), **[conjecture]**. Nothing committed; only this directory touched.

Notation. C on H = (ℂ^d)^{⊗n}; S_k(C) = Σ_{|J|=k} ‖Tr_J C‖²; T = S₁. Slice 𝒮 = {C : Tr_J C = 0 ∀|J| ≥ 2} (pairs suffice). Clicks: E_i = Ω̂_iΩ̂_i† on vec C, K = Σ X_i, P(X_J = 1) = ‖Tr_J C‖²/(d^{|J|}‖C‖²). On 𝒮: K ≤ 1, P₁ = T/(d‖C‖²), q_{n,s} = ‖C‖² − sT.

**SC (single-click EP).** rank C ≤ 2, C ∈ 𝒮 ⇒ T ≤ 2‖C‖² (d = 3: P₁ ≤ 2/3).

## 0. Verdict

- SC is **not proved for all n**. No counterexample: SC holds numerically for n ≤ 5 (d = 3).
- Proved here:
  - (i) rank one, every n and d (§2);
  - (ii) P(K=1) ≤ n/(n+1) for **every** rank-2 C on n qutrits (FO1 up to a vanishing loss), so q_{2/5} ≥ 0 on the slice for n ≤ 5 (§3);
  - (iii) the slice is preserved by residuals, so a minimal counterexample is all-thick (§1);
  - (iv) several obstructions (§6).
- Main new finding [numerical]: SC is **dimension-free and rank-free**, unlike FO1. It appears to be a special case of the clean inequality

  **(BON)**  S₁(X) − S₂(X) ≤ ‖X‖₁²  for every operator X on n factors, any dimensions,

  which gives SC at once (S₂ = 0 on 𝒮, ‖X‖₁² ≤ 2‖X‖² at rank 2). At n = 2 BON is exactly Wu–Zou Thm 1.1 with its trace term. It is numerically sharp (max = 1.0000) at every n, d tested (§4).
- Repo check: SC is the repo's "pair-traceless slice" (four-replica-notes §5). FO1 there is the general version, a conjecture for n ≥ 4. Nothing refutes either.

## 1. Reductions [proved]

1. **Equivalent forms.** On 𝒮: SC ⇔ EP_n(s=½) on 𝒮 ⇔ q_{n,1}(C) ≥ −‖C‖². Here q_{n,1} = Σ_J(−1)^{|J|}‖Tr_J C‖². EP_s on 𝒮 ⇔ P₁ ≤ 1/(3s); at s = 2/5 only **P₁ ≤ 5/6** is needed.
2. **Residuals stay on the slice.** C_xy = ⟨x|_i C |y⟩_i satisfies Tr_J C_xy = ⟨x|Tr_J C|y⟩ = 0 for |J| ≥ 2 and J ∌ i. With the thin-site identity (H4 §1.3), a minimal counterexample (any s ≤ ½) has every site thick (τ_i = 3), and no zero-density site.
3. **Click step.** On 𝒮, T_i = Tr_i C is fully traceless, so r(T_i) = 1. Then
   P₁ = P(X_i=0, K′=1) + p_i, and the first term is ≤ (1 − p_i)·a_{n−1},
   where a_m is the slice maximum on m sites. Hence P₁ ≤ 2/3 + p_i/3 under SC_{n−1}. The step loses exactly p_i/3.
4. **Dual of the trace-norm form (SC-tn, §4).** SC-tn ⇔ for every Z = Σ_i I_i ⊗ Y_i (Y_i fully traceless) there is M ∈ Z + V_{≥2} with ‖M‖_∞ ≤ (Σ_i‖Y_i‖₂²)^{1/2}. This is Hahn–Banach, since (𝒮, ‖·‖₁)* = B(H)/V_{≥2}.

## 2. Rank one, all n, all d [proved]

**Theorem R1.** If X = xy† ∈ 𝒮, then T ≤ ‖x‖²‖y‖² (P₁ ≤ 1/d).

*Proof.*
- Swap trick: ‖Tr_J(xy†)‖² = Tr(ρ^x_J ρ^y_J) = ⟨w, F_J w⟩, with w = x⊗y and F_J the swap of the J-factors of two copies. This agrees with DIM's formula.
- The commuting F_i define a probability measure μ on antisymmetric-site patterns B, with Fourier coefficients μ̂(J) = ⟨w, F_J w⟩.
- On 𝒮, μ̂(J) = 0 for |J| ≥ 2. Then 0 ≤ 2^n μ([n]) = 1 − Σ_i μ̂(i) = 1 − T. ∎

For rank 2 the same identity holds with an auxiliary qubit (Θ = X̃ ⊗ Ỹ, F_aux). But 2^n g([n]) = ‖C‖² − T comes from the **signed** measure g = μ_sym − μ_anti, and positivity is lost. This is where rank 2 is hard.

## 3. An unconditional bound for every n [proved]

**Theorem U.** For every rank-≤2 C on (ℂ³)^{⊗n}, n ≥ 2: P(K = 1) ≤ n/(n+1). On 𝒮 this reads T ≤ 3n/(n+1)·‖C‖².

*Proof.* Let a_n be the sup of P(K=1) over rank-≤2 C (FO1 quantity).
- a₂ = 2/3: EP₂ is Bharti–Gajjala–Haug / Song–Chen (TRANSFERS46), and EP₂ ⇒ FO1₂ by the repo identity.
- Write q_i = P(X_i = 1, K = 1), so Σ_i q_i = P₁. Pick i with q_i ≤ P₁/n.
- No-click branch at i: it is a separable POVM with rank-≤2 residuals, so P(X_i=0, K′=1) ≤ (1−p_i)a_{n−1} ≤ (1−q_i)a_{n−1}.
- Hence P₁ ≤ a_{n−1} + (1 − a_{n−1})P₁/n. With a_{n−1} ≤ (n−1)/n this gives P₁ ≤ n/(n+1). ∎

**Corollary.** EP_s holds on 𝒮 for n ≤ 1/σ, σ = 3s − 1. At s = 2/5 that is **n ≤ 5**, since n/(n+1) ≤ 5/6. The user's delocalised law (P₁ = (1+δ)/(1+r) > 5/6) is supported on K ≤ 1. Every K ≤ 1 law is exactly a slice operator, so SC (rank 2) alone excludes it. Theorem U excludes it only for small n.

## 4. Strengthenings: SC-tn and BON [conjecture, strong numerics]

- **SC-r:** on 𝒮, rank r ⇒ T ≤ r‖C‖². This is trivial if r ≥ d (P₁ ≤ 1). The case r = 1 is §2.
- **SC-tn:** on 𝒮, T ≤ ‖X‖₁² (any rank).
- **BON:** S₁ − S₂ ≤ ‖X‖₁², for all X.
- Implications: BON ⇒ SC-tn ⇒ SC-r ⇒ SC.
- BON on rank 2 gives the **robust** single-click law E[K] ≤ 2/3 + 3E[C(K,2)], so P₁ ≤ 2/3 + 3E[K(K−1)/2], usable when P(K ≥ 2) is small but nonzero.

| test (max found; bound) | values |
|---|---|
| SC rank 2, d=3 | n=2,3,4,5: P₁ = 0.666667 (`run1.py`, `n4.log`, `n5.log`) |
| SC rank 2, other d | d=2 (n≤4): 1 = 2/d; d=4 (n≤3): 0.5; d=5 (n≤3): 0.4; d=6: 0.333 (`slice_d.log`, `rankr.log`) |
| SC-r | (d,r)=(4,3): 0.75; (5,3): 0.6; (5,4): 0.8; i.e. P₁ = r/d (`rankr.log`) |
| SC with untraced aux factor | n=1,2: T/‖C‖² = 2 (`auxtest.py`) |
| SC-tn | (n,d) = (2,3), (3,2), (3,3), (4,3), (5,2), (2,5): 0.9999–1.0000; optima have rank 2 with σ₁ = σ₂ (`tntest.py`, `tn*.log`) |
| BON | (n,d,rank) = (3,3,6), (4,2,8), (4,3,4), (3,4,6), (5,2,6), (6,2,4); rank 1: (4,3), (5,3), (4..7,2); all ≤ 1.0000 (`bontest.py`, `bon*.log`) |

Contrast:
- FO1 fails at d = 5 (repo). SC does not.
- So proofs of SC through the FO1 Z-form (Ky Fan of Z ∈ V₁ alone) cannot work in a d-free way. The step T = ⟨Z, C⟩ ≤ ‖Z‖_{(2)}‖C‖ uses only Z ∈ V₁, and is exactly FO1-dual, which is false at d = 5. **Any proof of SC must use C ⊥ V_{≥2} a second time** [proved].

BON partial results [proved]:
- n = 2: this is exactly Wu–Zou Thm 1.1, ‖Tr_K X‖² + ‖Tr_L X‖² ≤ ‖X‖₁² + |Tr X|², because S₂ = |Tr X|² at n = 2.
- Rank one, n ≤ 3: 2^n μ([n]) ≥ 0 and μ̂ ≥ 0 give S₁ − S₂ ≤ 1 − S₃ ≤ 1.
- Rank one, n ≥ 4: μ-positivity plus μ̂ ≥ 0 is **not** enough. The LP optimum is 4/3, 5/3, …, 2.59 for n = 4, …, 12 (`lp1.py`). Genuinely two-copy-product structure is needed.

## 5. Why the natural proofs fail

1. **Wu–Zou SVD template for BON.** It needs Re B(X_α, X_β) ≤ 1 on SVD-orthogonal rank-one pairs, with B = S₁ − S₂ bilinear.
   - This holds at n = 3 (d = 2, 3) [numerical].
   - It **fails at n = 4**: sup = 2.000 (d = 2, 3), `lemL.log`.
   - The template therefore cannot give BON for n ≥ 4 [numerical], although BON itself still holds there.
2. **Template with K ⪯ I.** Forcing Wu–Zou's shape K = I − Λ, Λ ⪰ 0, fixes Λ = 2^nΠ_{all-antisym}, i.e. ‖X‖² − q_{n,1}(X) ≤ ‖X‖₁². This is false: min q_{3,1}/‖C‖² = −4/3 at rank 2 (`q1min.py`) [proved + numerical]. The same example shows q_{n,1} ≥ −‖C‖² fails off the slice, so the slice is essential.
3. **Bilinear absolute BON** |B(R,S)| ≤ ‖R‖₁‖S‖₁ fails: R = S = |0⁴⟩⟨0⁴| gives −2 [proved]. Only the one-sided quadratic form can hold.
4. **Rank-one splitting.** "∃ C = C₁ + C₂ with T(C₁) + T(C₂) ≤ ‖C‖²" would give SC by Cauchy–Schwarz. It fails at the maximisers: the best value is 1.27–1.46 (`decomp2.py`) [numerical].
5. **Local click-diagonal witnesses cannot certify FO1_n or SC_n** [proved].
   - Take nonnegative combinations of products ∏_i(1 − c_i X_i), with c_i ≤ 1 (separable), except on ≤ m sites with c_i ≤ 3/2 (EP_m inputs).
   - These satisfy Σ_i w({i}) ≥ −(m/2)·w(∅).
   - The target 2 − 3[K=1] needs ratio −n/2, so m ≥ n is forced. Genuinely n-site input is necessary (compare the repo's n = 2 remark).
6. **Fixed contraction ensembles** (E|Tr UX|² ⪰ S₁ − S₂ as an operator) are impossible by a Frobenius-mass count: r({i}) ≤ d^n/(n(d²−1)^{n−1}) ≪ d [proved].

## 6. What remains

- Prove BON, or at least SC-tn, for all n.
  - Rank-one BON (equivalently ‖(ΣF_i − 1)(x⊗y)‖² ≥ n − 1) is the cleanest open core.
  - It needs a quantum input beyond μ ≥ 0, μ̂ ≥ 0.
- The dual §1.4 asks for an explicit V_{≥2}-correction of Σ I_i ⊗ Y_i with ℓ²-type operator norm. At n = 2 it is centring by a scalar.
- FO1 itself (d = 3 specific) is untouched beyond Theorem U.

Files: `sclib.py` (sectors, gradients), `run1.py`, `auxtest.py`, `tntest.py`, `bontest.py`, `bil.py`/`bil3.py`/`bilscan.py` (bilinear certificates), `lemL.py`, `lp1.py`, `q1min.py`, `decomp*.py`, `dual3.py` (cvxpy dual at n=3), and the logs.
