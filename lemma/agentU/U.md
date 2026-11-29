# Agent U: Lemma 5 for sums of products. Verdict: the lemma is FALSE

Labels: **[proved]** full proof below; **[exact]** checked in exact rational arithmetic by
`verify_sum.py` (an extension of `../verifier/verify.py`, which it imports without changes);
**[num]** numerical; **[conj]** conjectured.

## 0. Summary

1. **The target lemma is false, and the unflagged sum certificate is vacuous.** **[proved, exact]**
   - Every bipartite state ρ on ℂ^d⊗ℂ^d has the form ρ ∝ C(|u⟩⟨u|), with C = Σ_t L_t⊗M_t a sum of products of CP maps.
   - For that C there is a Q satisfying (2a)–(2d).
   - This includes the maximally entangled state and the antisymmetric Werner state ρ(3, −1), which is 1-copy distillable.
2. **Consequences.**
   - Ω_{v,w} ⪰ 0 for all v + w = u_n and all n (Lemma 4), together with separability of C, does not imply
     undistillability. No replacement for Lemma 5 can exist under these hypotheses alone.
   - agentL's −0.34480 at d = 3 and Eriksson's d = 4 certificate at β = −101/400 are statements only about the
     covariant ansatz. Neither is evidence for NPT bound entanglement.
3. **Exact checks.** `verify_sum.py` passes the certificate at d = 3 for α = −17/50 (inside the window
   (−0.3448, −1/3)), for α = −1/2, and for α = −1 (distillable). **[exact]**
4. **A rigorous extra condition: per-term certificates**, meaning each L_t⊗M_t has its own Q_t. **[proved]**
   - It does imply undistillability, through Lemma 5 for each string of terms and Cauchy–Schwarz in Lemma 6.
   - Through the U⊗U twirl, it certifies an NPT Werner state only if a *single-product* Faisal certificate already
     exists for some NPT 3⊗3 state. That is also what the flag dilation gives.
   - So every known rigorous route reduces to one question: **does a single-product Faisal certificate (with
     non-covariant L and M allowed) exist for some NPT state on 3⊗3?** That question is open.
5. **Status of qutrit NPT bound entanglement: open.** No valid certificate below α = −1/3 is known at d = 3.

## 1. The counterexample **[proved]**

Notation: u = Σ_i |ii⟩ (unnormalised) on ℂ^d⊗ℂ^d. Ad_K(X) = K X K†.

**Twirl.** Let 𝒢 be any finite set of real orthogonal d×d matrices, with weights p_V > 0 summing to 1, that form a
unitary 1-design: Σ_V p_V V X Vᵀ = Tr(X) I/d for all X.
- Example: V = D_s Z^k, with D_s a diagonal sign matrix with first entry +1 and Z the cyclic shift, uniform weights.
  The 2^{d−1}·d such matrices form a 1-design: the signs kill the off-diagonal entries, and the shifts average the
  diagonal.
- Vectorising the 1-design identity gives Σ_V p_V V⊗V = uuᵀ/d, because vec(V X Vᵀ) = (V⊗V) vec X and vec I = u.
- Define T = Σ_V p_V Ad_V ⊗ Ad_V. This is a sum of products of CP maps.

**State preparation.** Write the target as ρ̃ = Σ_k w_k ψ_k ψ_kᵀ, with w_k ≥ 0.
- Each ψ_k equals (I⊗B_k)u, where B_k is the transpose of the coefficient matrix of ψ_k.
- Define E = Σ_k w_k Ad_I ⊗ Ad_{B_k}, so that E(uuᵀ) = ρ̃.

**Certificate.**
- C = E∘T = Σ_{V,k} p_V w_k Ad_V ⊗ Ad_{B_k V}. This is a sum of products of CP maps, so it is separable.
- S(X) = d⁻² (uᵀXu) ρ̃. Its Choi matrix, in the ordering (in, out), is Q = d⁻² uuᵀ ⊗ ρ̃.

**Checks.**
- (P0) (V⊗V)u = u for orthogonal V, so T(uuᵀ) = uuᵀ and C(uuᵀ) = ρ̃.
- (2d) T(|z⟩⟨u|) = (Σ p_V V⊗V)|z⟩⟨u| = d⁻¹(uᵀz) uuᵀ, so C(|z⟩⟨u|) = d⁻¹(uᵀz) ρ̃ = S(|z⟩⟨u|).
  The same holds for |u⟩⟨z|. As agentL notes, this is equivalent to (J−Q)(u⊗I) = 0 together with Hermiticity.
- (2b) J_T is the second moment of the vectors x_V = vec(V⊗V), and J_{S₀} = x̄x̄†, where x̄ = Σ p_V x_V and
  S₀(X) = d⁻²(uᵀXu)uuᵀ. So J_T − J_{S₀} is a covariance matrix, which is ⪰ 0, and T − S₀ is CP.
  Since S = E∘S₀, the map C − S = E∘(T − S₀) is CP.
- (2a) C + S is a sum of CP maps.
- (2c) S∘transpose has Choi matrix d⁻² uuᵀ ⊗ ρ̃ ⪰ 0, because u is real.

**Conclusion.** Taking ρ̃ = I − F at d = 3, i.e. ρ(3, −1) ∝ P_antisym, gives a distillable state: it is 1-copy
distillable through the Schmidt-rank-2 vector ψ = |00⟩ + |11⟩, with ⟨ψ|ρ^Γ|ψ⟩ = −2 < 0 (ρ^Γ ∝ I − uuᵀ). So the lemma is false. ∎

Exact verification (`make_twirl_cert.py d α out.json`, then `verify_sum.py out.json`):

| file | α | terms | result |
|---|---|---|---|
| `certs/twirl_d3_-17_50.json` | −17/50 | 108 | all checks PASS, c = 399/50 |
| `certs/twirl_d3_-1_2.json` | −1/2 | 108 | all checks PASS |
| `certs/twirl_d3_-1.json` | −1 (distillable) | 36 | all checks PASS |

Controls:
- `verify_sum.py` rejects a copy with one Q entry perturbed, failing (2b) and (2d).
- It rejects a copy with the wrong α, failing P0.
- `check_omega_twirl.py` **[num]** (`omega_twirl.log`), at α = −1:
  - G₁(z) has λ_min ≈ −3e−15 for 50 random complex z, and G₂(z) has λ_min ≈ −1e−14 for 2 random z.
  - So Lemma 4's conclusion holds, at round-off level.
  - The witness gives ⟨ψ|ρ^Γ|ψ⟩ = −2 < 0.

**Verifier format.** `../verifier/verify.py` accepts only a single product (L, M), so it cannot hold a sum.
`verify_sum.py` adds a `"terms": [{"weight", "L", "M"}]` field. It checks separability by construction: every weight
is ≥ 0 and every J_{L_t} and J_{M_t} is exactly PSD. It then runs the same P0 and (2a)–(2d) checks, reusing the
verifier's exact routines. The single-product verifier would need exactly this extension.

## 2. What exactly fails, and the answer to the three angles

**Angle 2, direct criterion (and the coordinator's question about DiVincenzo et al., Theorem 4 and Lemma 7).**
**[proved]**

What Lemma 4 gives:
- G_n(z) ⪰ 0 for all z is equivalent to C_n∘transpose being CP on B(V) for every 2-dimensional subspace V of the
  *middle* space that contains u_n. Write ξ = a⊗u + b⊗z; use invertible maps on the qubit flag; and use that
  2-positivity equals complete positivity on M₂.

What DiVincenzo et al. need:
- 2-positivity of Λ^{⊗n} = (T∘S_ρ)^{⊗n}, where ρ = (1⊗S_ρ)(Φ⁺).
- This tests ρ against every Schmidt-rank-2 vector of the *output*.

These are different tests:
- For the twirl certificate, C(|z⟩⟨u|) ∝ (uᵀz) ρ̃. The plane through u collapses, so the Ω test is passed for free.
  Yet Λ is not 2-positive at α = −1.
- So the family v + w = u_n does **not** cover the β-pairs of Lemma 7 for a general C, even a separable one, and
  Lemma 5 is not redundant.
- Ω ⪰ 0 plus separability of C implies nothing about undistillability (§1).

For a product C = L⊗M, Faisal's Lemma 5 is the bridge. It works because:
- the filters pull back separately to E_i = L_n†(X_i) and F_j = M_n†(Y_j);
- one Alice-side projection P, commuting with E_0′ and E_1′, gives a split of u_n that diagonalises all four
  populations at once.

For a sum, the pulled-back operators are Σ_τ E_i^τ ⊗ F_j^τ, and no common P exists. The counterexample shows this is
not a technicality.


**Coordinator follow-up (Choi 1980, Thm 4.5; Kye; Majewski–Marciniak).** **[proved]**
- Requiring the swapped-block matrix ⪰ 0 for *all* v and w is 2-copositivity of C_n. Faisal's Ω gives it only on
  the anchored family v + w = u_n.
- No bridge from the anchored family to DiVincenzo's Lemma 7 can exist when the only extra hypothesis is
  separability of C, whether through linear-dependence results such as Choi's Thm 4.5 or otherwise.
- Reason: the twirl map of §1 satisfies the anchored Ω for every n, because its certificate is tensor-stable. It is
  separable. Yet ρ(3, −1) is 1-copy distillable, so Λ = T∘S_ρ is not 2-positive.
- Any bridge must use more structure of C: the product form (Faisal's Lemma 5), or per-term certificates (§2).
- The twirl C is not 2-copositive. The anchored test passes only because C(|z⟩⟨u|) ∝ (uᵀz)ρ̃ collapses every
  plane through u.

**Angle 1, term by term with Hölder.** **[proved]**
- The per-term condition needed is a full certificate for each product: Q_t with (2a)–(2d) for
  J_t = J_{L_t} ⊗ J_{M_t}.
- A summed Ω with Faisal's v and w cannot be enough, whatever v and w are chosen: in §1, Ω ⪰ 0 holds for *every*
  split.

The per-term statement:

> **Proposition.** Let ρ ∝ Σ_t (L_t⊗M_t)(uu†), where each (L_t, M_t) admits its own Q_t with (2a)–(2d). Then every
> two-qubit output of a separable operation on ρ^{⊗n} has Bell fidelity ≤ (1+√2)/4. Hence ρ is undistillable.

*Proof.*
1. ρ^{⊗n} = Σ_τ σ_τ, where τ runs over strings, σ_τ = (L_τ⊗M_τ)(u_n u_n†) and L_τ = ⊗_i L_{τ_i}.
2. Q_τ = ⊗_i Q_{τ_i} certifies the product C_τ:
   - the odd-sign identity ⊗J_i − ⊗Q_i = 2 Σ_odd ⊗ J^{(i)}_{c_i} works with different factors;
   - (2c) is a tensor product of PSD matrices;
   - (2d) holds because J_i(u⊗I) = Q_i(u⊗I) in each factor.
3. So Lemma 4, and then Lemma 5 (product form), apply to each σ_τ:
   K_τ ≤ (p^τ₀₀ p^τ₀₁ p^τ₁₀ p^τ₁₁)^{1/4} ≤ ½√(s_τ r_τ).
4. For a Kraus operator A⊗B, |⟨00|τ_AB|11⟩| ≤ Σ_τ ½√(s_τ r_τ) ≤ ½√(Σs_τ · Σr_τ), by Cauchy–Schwarz. This also
   follows from generalised Hölder applied to the fourth roots.
5. Lemma 6 then goes through verbatim. ∎

Its reach: the Proposition only certifies mixtures of product-certified states.
- If the target is Werner with α < −1/3, then Tr(Fρ) < 0, so some σ_t has Tr(Fσ_t) < 0.
- That σ_t is NPT, because a PPT σ has Tr(Fσ) = d⟨Φ|σ^Γ|Φ⟩ ≥ 0.
- σ_t is single-product certified, so it is itself an NPT bound entangled 3⊗3 state.
- Hence **per-term sums reach the d = 3 NPT region iff single products do** (non-covariant ones allowed).
- The flag dilation (agentL S3) is literally a single product on a larger middle space. Its anchor ũ can be moved
  into L by an input congruence, which preserves (2a)–(2d).

So every rigorous route found so far is "single-product Faisal certificate, general L and M".

**Angle 3, sanity / counterexample.** Done in §1. The distillable state ρ(3, −1) has an exact unflagged sum
certificate. The covariant-family SDP's infeasibility at α ≤ −1/2 is an artefact of the covariant ansatz: the twirl
terms Ad_V ⊗ Ad_{B_k V} are not covariant.

## 3. The open problem that remains

Find L and M (CP, any middle dimensions, not necessarily covariant) and Q with (2a)–(2d) for J = J_L ⊗ J_M, such that
(L⊗M)(uu†) is NPT on 3⊗3.

Known facts:
- Covariant L and M are excluded below α₁(3) = −0.1836 by agentL's n = 1 obstruction. **[exact]**
- For 2⊗N outputs no such certificate can exist. **[proved]** Every NPT 2⊗N state is distillable (Dür et al.;
  DiVincenzo et al.), while Faisal's theorem makes certified states undistillable.
- So 3⊗3 is the first open case.
- `alt_prod.py` **[num, heuristic]** alternates SDPs over (J_L, Q), (J_M, Q) and the witness φ. It minimises
  λ_min(ρ^Γ) for a general (non-Werner) 3⊗3 target. Results are in §4.

## 4. Single-product non-covariant search (heuristic)

`alt_prod2.py 3 0 0 2` **[num, heuristic; one start only]**:
- Setup: middle dimension k = 3; start at the covariant point (b, e) = (−0.5, 1).
- Each SDP block step takes about 3–5 min on this machine.
- Result: the alternation is stationary at once. λ_min(ρ^Γ) = +0.0556 and Tr(Fρ) = +0.167, with no decrease after
  2 sweeps (`altprod2_k3_s0.log`).
- `alt_prod.py`, the slower first implementation, gives the same value at iteration 0.
- This matches agentL's `alt.py` finding: the covariant optimum is a stationary point of the bilinear problem.
- Not done: random or perturbed starts (eps > 0), and middle dimension k = 4.
- This is **not** evidence either way about non-covariant single products. It is the obvious next computation.

## Scripts

| file | purpose |
|---|---|
| `make_twirl_cert.py` | exact rational unflagged sum certificate for any Werner ρ(d, α) |
| `verify_sum.py` | exact checker for sum-of-products certificates (imports `../verifier/verify.py` unchanged) |
| `certs/*.json` | the d = 3 certificates at α = −17/50, −1/2 and −1 |
| `check_omega_twirl.py` | numerical check of Lemma 4's G(z) ⪰ 0 for the counterexample, plus the distillability witness |
| `stmtA.py` | SDP: maximal Bell fidelity of C(uu†) on 2⊗2 output, over certified C (none / PPT relaxation). The value is 1, consistent with §1 |
| `alt_prod.py`, `alt_prod2.py` | alternating search for a single-product NPT 3⊗3 certificate (`alt_prod2.py` uses sparse index maps); log in `altprod2_k3_s0.log` |
