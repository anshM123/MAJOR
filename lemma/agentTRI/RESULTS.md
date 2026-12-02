# Agent TRI: (⋆) in the frustrated-triangle case: results

Labels:
- **PROVED** means written out in PROOF.md, with every step checked numerically (proofchk.py → proofchk.out).
- **NUMERICAL** means search or adversarial optimisation only.
- **CONJECTURE** means open.
- **REFUTED (num.)** means a saved state or a dense re-check violates the statement.

Notation is that of agentSTAR:
- h(n) = C(σ_{n⊥})², and the LHS of (⋆) is Σ_c h(e_c);
- p(n) = ⟨n|ρ_B|n⟩;
- V₂(n) is the variance of the two-outcome measurement {nn†, I − nn†};
- P3(n) = h(n)/(1−p(n)) + V₂(n) ≤ V (agentSTAR Prop. 3);
- C_roof is the 2⊗3 convex-roof concurrence (min over decompositions of Σ_k C(y_k)).

## Verdict

**(⋆) in the triangle case is still not proved.** Two new things were found.

1. **A proved reduction to a basis-free monogamy statement.** The frame CAF lemma gives Σ_j w_j h(e_j) ≤ C_roof(σ)² for every rank-one POVM. Hence

     **(OV3): C_roof(σ)² ≤ V(σ)** ⟹ (Q) ⟹ (⋆).

   (OV3) is the Osborne–Verstraete lemma with B a qutrit: C²_roof(ρ_LB) + τ_roof(ρ_LC) ≤ τ(L|BC).
   - It is PROVED for rank ≤ 2 (any d) and for the Prop-2 family.
   - It is NUMERICAL everywhere else, including d = 4.
2. **A V-free sufficient condition that holds in every test.**

     **(P3*): sup_n [h(n)/(1−p(n)) + V₂(n)] ≥ Σ_c h(e_c).**

   - This implies (⋆), since P3(n) ≤ V.
   - It involves only one direction n, the closed-form two-outcome variance V₂, and h. There is no optimisation over POVMs.
   - It is tight exactly where (⋆) is tight on the Prop-2 family (the OV-tight σ_F).
   - It holds on all saved counterexample states of agentSTAR and on 186 random triangle-case states.
   - It holds under seeded near-pure adversarial search: min (supP3 − ΣC²)/(εT) = **+0.0021** (r = 3) and **+0.0063** (r = 4). The corresponding (⋆) slack is +0.0041 (r = 3).

   Status: CONJECTURE.

## 1. Proved (PROOF.md)

| result | statement |
|---|---|
| Lemma T | τ(n) = Σ_j n_jM_j with (M_j)_{kl} = [U_k×V_l + U_l×V_k]_j is linear in n. Wootters' λ of σ_{n⊥} are its singular values, so h(n) = (λ₁−λ₂−λ₃−λ₄)₊² of a linear pencil |
| Lemma B | for pure y ∈ C²⊗C³: C(P_{n⊥}y) = \|n·m(y)\| and ‖m(y)‖ = C(y) (Cauchy–Binet) |
| **Lemma FC** (frame CAF) | for every decomposition {y_k} and rank-one POVM {w_je_je_j†}: Σ_j w_j h(e_j) ≤ (Σ_k C(y_k))². The explicit quadratic majorant is H = Σ_k m̄_km_k^T/q_k, with Tr H = (ΣC(y_k))². Hence sup_POVM Σw h ≤ C_roof² and **(OV3) ⇒ (Q) ⇒ (⋆)** |
| **Prop OV≤2** | (OV3) for rank σ ≤ 2, any d: C_roof² ≤ τ_roof(ρ_LB) ≤ T − C(ρ_LC)² = V. Also on the Prop-2 family, where it is OV itself |
| Prop P3₀ | P3(n) = T − t(n) − [T(σ_{n⊥}) − h(n)]/(1−p(n)). P3 ≡ T for pure σ, so near pure states the P3 maximiser is set at first order. On the Prop-2 family, sup_n P3 = V(σ_F) |
| Lemma N3 | rank-3 normal form ψ = Σ_i a_i⊗b_i⊗c_i (generic). range σ is spanned by 3 product vectors, and τ(n) = cᵀD(n)c with D zero-diagonal, D_ij = det(a_i,a_j)det(n,b_i,b_j). If the b_i are orthonormal, (⋆) holds termwise (V = T) |
| (trivial) | (P3*) ⇒ (⋆); (P3-plane*) ⇒ (P3*) |

## 2. Numerical findings

### Key states

All values with Trσ = 1. V, V₃ and supP3 are lower bounds from optimisation; C_roof² is an upper bound.

| state | ΣC² | C_roof² | supP3 | supP3_plane | V₃ | V |
|---|---|---|---|---|---|---|
| twoout_counter | 0.195753 | 0.195806 | 0.196380 | 0.195794 | 0.196535 | 0.196598 |
| plane_counter | 0.898582 | 0.899622 | 0.917143 | 0.901553 | 0.936800 | 0.936800 |
| starA_counter | 0.150034 | 0.189766 | 0.393910 | — | 0.426690 | 0.426690 |
| npT_3_9 (near pure, ε = 10⁻²) | 0.88341583 | 0.88343774 | 0.88343771 | 0.8834342 | 0.8834495 | 0.88345192 |
| npT_4_9 | 0.95590415 | ≤ 0.95598288 | 0.95597344 | 0.9559406 | 0.9560689 | 0.95606756 |
| p3plnp_4_1e-2_10 (adversarial for P3*_plane) | 0.95592325 | ≤ 0.95603280 | 0.95597664 | 0.95592478 | — | 0.95608444 |

### Conjectures tested

| statement | result | files |
|---|---|---|
| **(OV3)** C_roof² ≤ V, d = 3 | holds on all saved states and 20 random states (min margin +7.9·10⁻⁴ on twoout_counter); on npT_3_9 heavy re-check gives (V − C_roof²)/T = +1.6·10⁻⁵ (normalised by ε: +1.6·10⁻³); seeded adversarial near-pure search did not go below that. NUMERICAL, **CONJECTURE** | t_ov3.py, t_evalov3.py, adv_ov3np.py → ov3np_*.out |
| (OV_d) for d = 4 | holds on 12 random states (rank 2–7) | t_ov3d.py |
| **(P3*)** sup_n P3(n) ≥ Σ_c h(e_c) | holds everywhere tested. Saved states: min (supP3−ΣC²)/T = +2.2·10⁻⁵ (npT_3_9). 186 random triangle-case states over 4 families, including near-pure and near-Prop-2 with leakage: min +7.8·10⁻⁵. Near-pure adversarial, min (supP3−ΣC²)/(εT): +0.0021 (r = 3, ε = 10⁻² and 10⁻³, consistent with a first-order limit), +0.0063 (r = 4); random-start runs stalled ≥ 0.018. **CONJECTURE** | t_p3.py, t_p3saved.py, t_p3batch.py → p3batch_1.out, adv_p3np.py → p3np_*.out |
| (P3*_plane): n restricted to a coordinate plane span{e_a,e_b} | holds on all tests, but **barely**: the adversarial near-pure search drove (supP3_plane − ΣC²)/(εT) to +1.4·10⁻⁴ (r = 4, state p3plnp_4_1e-2_11.npy), where it plateaued. At the nearby state p3plnp_4_1e-2_10.npy (heavy re-check: plane margin +1.6·10⁻⁶·T), the full P3* margin is still +5.5·10⁻³·εT. Weak evidence | t_p3plane.py, adv_p3plnp.py → p3plnp_*.out |
| P3* with n on a coordinate axis (n = e_c) | **REFUTED (num.)**. plane_counter gives 0.897895 < 0.898582 | t_p3plane.py |
| (P3-roof) sup_n P3 ≥ C_roof² (would imply both) | inconclusive, probably false: npT_4_9 gives C_roof² ≤ 0.95598288 vs supP3 0.95597344, and npT_3_9 is equal within 3·10⁻⁸ | t_p3roof.py, t_recheck.py, t_evalov3.py |

### Refuted routes

| route | result | files |
|---|---|---|
| Rotated forest bound: Theorem F in any orthonormal basis f gives V ≥ Σ_kh(f_k) − min_kh(f_k). Does sup_f of this dominate Σ_ch(e_c)? | **REFUTED (num.)**. twoout 0.195135 < 0.195753; plane 0.897235 < 0.898582 | t_forestrot.py |
| Embedding B ⊂ (C²)^{⊗m} plus OV's N-qubit monogamy gives V ≥ Σ_iC(ρ_{LB_i})² | **REFUTED (num.)** as a route: best 0.195069 < 0.195753 (twoout) and 0.870885 < 0.898582 (plane) | t_emb.py |
| Fixed measurement bases (coordinate basis; ρ_B eigenbasis) | **REFUTED (num.)**. 7 and 9 violations out of 303 states | t_coordbasis.py |
| sup_n h(n)/(1−p(n)), i.e. P3 without V₂ | **REFUTED (num.)**. twoout 0.195156 and plane 0.886424 | t_hp.py |
| Superadditivity of √V (would give C_roof² ≤ V for every d) | **REFUTED**. superadd_counter.npy has V(σ₁+σ₂) ≤ 0.44997 < (√V₁+√V₂)² = 0.51369. The left side uses the rigorous upper bound V ≤ T − Σ_{C-planes}C², and the V_i are exact closed forms (rank ≤ 2) | chk_superadd.py, t_superadd.py |
| Brief idea 1, shape of h on great circles | h and √h are neither convex nor concave along any of the 115 tested circles. h minus its best "trig-quadratic" A + B cos2t + C sin2t changes sign every time. No convexity or concavity route | t_circle.py |
| Brief idea 3, an algebraic relation among C_π for singular σ | not found. The only structure obtained is Lemma N3 (rank 3: product-vector range, zero-diagonal pencil) | — |

## 3. What the results say about a proof

1. **(P3*) is the most concrete target.** It reduces (⋆) to: find one direction n with h(n)/(1−p(n)) + V₂(n) ≥ Σ_c h(e_c).
   - Every quantity in it is explicit: h via the linear pencil of Lemma T, and V₂ in closed form.
   - The maximiser n* mixes all three coordinates. It is not the kernel direction of ρ_B: on npT_4, |⟨n*, v_min⟩| = 0.36.
   - Since P3 ≡ T on pure states, n* is selected only by the first-order terms. A natural next step is the first-order near-pure version:

       ∃n: g(n) + [Q_n + 2‖N(n)‖_*]/(1 − |φ(n)|²) ≤ Q + 2Σ_c‖N(e_c)‖_*.

     Here N(n) = α(n)Γ(n) − β(n)β(n)ᵀ is a quadratic pencil (α|S|), g is the first-order steered tangle, and Q_n, Q are the first-order F_C terms. This expansion is only sketched; it is not in PROOF.md and has not been checked.
2. **(OV3) is the cleanest basis-free target.** It is a qutrit Osborne–Verstraete lemma. It cannot come from:
   - superadditivity of √V (refuted);
   - qubit embeddings (refuted);
   - a single qutrit→qubit channel or instrument (LOCC monotonicity forces Σ_o C(σ_o) ≤ C_roof, and the embedding bound fails).

   A proof must couple a C-decomposition with a B-measurement. The tensor form of that coupling is

     (Σ_k C(y_k))² + Σ_j t(e_j) ≤ T

   for some C-frame and B-frame. Plücker relations plus Theorem A bookkeeping reproduce exactly the triangle obstruction, Σ(c_a² − 2c_ac_b) ≥ ?, so a phase-sensitive argument is needed.
3. (OV3) is nearly tight on the near-pure adversarial states: (V − C_roof²)/T ≈ 1.6·10⁻⁵ at ε = 10⁻². So it is a much stronger statement than (⋆) in that regime, and a refutation by a stronger adversary cannot be excluded.

## Files (run `python3 -I <script>` from lemma/agentTRI/)

- **Helpers.** tri.py: Croof (frame optimisation, upper bound); Vlow (POVM optimisation, lower bound); Mmats/hn/CnT (linear pencil h); V2eT, P3, supP3.
- **Proof checks.** proofchk.py → proofchk.out.
- **Conjecture tests.**
  - (OV3): t_ov3.py, t_ov3d.py, t_evalov3.py, adv_ov3np.py (→ ov3np_*.out).
  - (P3*): t_p3.py, t_p3saved.py, t_p3batch.py (→ p3batch_1.out), adv_p3np.py (→ p3np_*.out), adv_p3.py, adv_p3W.py.
  - Plane variant: t_p3plane.py, adv_p3plnp.py (→ p3plnp_*.out).
  - P3-roof: t_p3roof.py (→ t_p3roof.out), t_recheck.py.
  - Other: t_p3F.py (Prop-2 family), t_nstar.py.
- **Refutations.** t_forestrot.py, t_emb.py, t_coordbasis.py, t_hp.py, t_superadd.py, chk_superadd.py (→ superadd_counter.npy), t_circle.py.
- **Saved states** (all < 2 KB): superadd_counter.npy; the adversarial end states p3np_*.npy, p3plnp_*.npy, ov3np_*.npy and advp3_*.npy, stored as Ψ (2,3,r) with σ = sigma(Ψ).
