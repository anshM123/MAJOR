# Agent TUBE2: results (the cubic term)

Setting and notation as in `lemma/agentTUBE/RESULTS.md`: s = 2/5, r = 3/5, μ_n = (1/3)r^n = (1/5)r^m with m = n − 1,
K = W^{⊗n} − μ, C₀ = (P/√2) ⊗ |0⟩⟨0|^{⊗m}. Polynomial chart C(t) = C₀ + tL₁ + t²L₂ with
L₁ = [[A,B],[E/√2,0]] and L₂ = [0;E][A,B]. F = q − μ‖·‖² = t²Q₂ + t³Q₃ + t⁴Q₄ exactly.
Norms: ‖θ‖_F = ‖L₁‖, and ‖θ‖_w² = ‖A‖² + Σ_y a_{k(y)}(|B_{·y}|² + |E_{y·}|²/2), with a_k = (5/3)^k.

Labels: **PROVED**, **NUMERICAL**, **CONJECTURE**.

## 0. Summary

| Question | Answer |
|---|---|
| Is \|Q₃\| ≤ K·μ‖θ‖_w²‖θ‖ with K uniform in n (Task 2)? | **No. PROVED (§1).** In the factorised sign-flip family, which lies inside Lemma F's family, sup \|Q₃\|/(Q₂‖θ‖_F) ≥ (1/√2)e^{g* m} − o(1), with g* = 0.007950. The same growth holds for \|Q₃\|/(μ‖θ‖_w²‖θ‖_F) and for any norm ‖·‖ ≤ C‖·‖_F. At points inside ANY fixed tube d ≤ δ₀, \|t³Q₃\| exceeds t²Q₂ by an arbitrarily large factor once n is large. |
| Can Q₄ ≥ 0 be replaced by Q₄ ≥ −(something)μ‖θ‖⁴ (Task 1)? | **No. PROVED (§1.3).** On the same family, a tube argument needs Q₄ ≥ Q₂(δκ₃ − 1)‖θ‖²/δ². That lower bound is positive and exponentially large, so no negative lower bound on Q₄ can close the argument. The quartic term must be used as a large positive term. |
| Does (T) fail where κ₃ blows up (Task 4)? | **No.** The blow-up family is X ⊗ \|p⟩⟨q\|, where (T) is PROVED globally with c = 11/3105 (Lemma F). There R/μ − 1 is enormous (≫ d²): the quartic term, which is ≈ (cubic)²/(4·quadratic·ρ) with ρ → 0, swamps the cubic. NUMERICAL (§3): exact computations at d ≤ 0.2 and m ≤ 300. |
| Why the chart fails, and what replaces it | **PROVED (§2): two-copy identity.** q(UV†) = Σ_{c,c′}⟨u_c⊗v_{c′}\|𝒲\|u_{c′}⊗v_c⟩ with 𝒲 = ⊗_j(I − s·Swap_j) ≥ r^n = 3μ. In the Lemma F family this makes F/μ = ‖𝒢^{1/2}(w − w₀)‖² EXACTLY QUADRATIC in the Segre coordinate w = p⊗q. The polynomial-chart cubic is an artefact of expanding a square. In general F/μ = Σ_sym ⟨Φ_σ,𝒦Φ_σ⟩ − ⟨Φ_a,𝒦Φ_a⟩ with 𝒦 = 𝒲/μ − 1 ≥ 2. The only negative piece is the single logical-antisymmetric vector Φ_a = (u₀⊗v₁ − u₁⊗v₀)/√2. |
| Entangled families, n = 2…13 and large m | **NUMERICAL (§3).** κ₃ grows (1.00, 1.09, 1.22, 1.46, 1.70, 1.87 at n = 2, 3, 4, 6, 9, 13). The discriminant ρ = Q₃²/(4Q₂Q₄) stays < 1 but approaches 1 (1 − ρ ≈ 1e−7 at m = 5), and Q₄ ≥ 0 throughout. Tube ratios in exact entangled searches up to n = 101 are all ≥ 1.19 at δ ≈ 0.3–0.5 (§3.3). |
| (T) itself | Still **CONJECTURE**. No violation was found. The cubic/quartic route as specified cannot prove it; §4 states the reformulated gap. |

## 1. The cubic is NOT uniformly bounded [PROVED]

### 1.1 The family

Fix ψ = (1, ε, 0) and φ = (1, −ε, 0) on one spectator site, and set x = ε². Let ψ̃ = ψ^{⊗m} − |0^m⟩ and φ̃ = φ^{⊗m} − |0^m⟩. Define

  C(t) = (P/√2) ⊗ (|0^m⟩ + tψ̃)(⟨0^m| + tφ̃†)  =  U V†,  U = [I; tE],  V† = [I/√2, tB].

- This is the polynomial chart with A = 0, E_{·c} = |c⟩⊗ψ̃ and B_{c·} = ⟨c|⊗φ̃†/√2. L₂ = (P/√2)⊗|ψ̃⟩⟨φ̃| has rank 2.
- **Normality.** L₁ is normal to the cone tangent. The only tangent constraints touching L₁ are the spectator rotations Σ_x[B_{x,(x,a_j)} + conj(E_{(x,a_j),x})/√2] = 0, and these hold iff φ(a) = −ψ(a). This is the Dicke/product sign flip. Checked densely against `agentTUBE/tube_core.tangent_basis` at m = 2, 3 (`check_famF.py`): max |Re⟨T,L₁⟩| ≤ 2e−17. The same script confirms the closed forms below against brute-force q (rank C = 2).
- **Membership.** C(t) = (P/√2) ⊗ |p⟩⟨q| is in Lemma F's family, so (T) holds on it for every n (PROVED in agentTUBE §4.1).

### 1.2 Exact closed form

Use Lemma F step (c): F/μ = ⟨w, 𝒢 w⟩, where w = p⊗q and 𝒢 = ⊗_j[(5/3)I − (2/3)Swap_j] − I ≥ 0. Expand w = w₀ + tw₁ + t²w₂ with 𝒢w₀ = 0. Then

  Q₂ = ⟨w₁,𝒢w₁⟩,  Q₃ = 2Re⟨w₁,𝒢w₂⟩,  Q₄ = ⟨w₂,𝒢w₂⟩.

The single-site kernel is κ(a,b;c,d) = (5/3)⟨a|c⟩⟨b|d⟩ − (2/3)⟨a|d⟩⟨b|c⟩. Write a₇ = 1 + 7x/3, a₅ = 1 + 5x/3, a₂ = 1 + 2x/3, a₁ = 1 + x. Then, in units of μ:

  Q₂ = 2(a₅^m − a₁^m) + 2(a₂^m − 1),
  Q₃ = 4(a₇^m − a₅^m − a₂^m + 1),
  ‖θ‖_F² = 2(a₁^m − 1),   ‖θ‖_w² = 2(a₅^m − 1).

Verification: `obstruction.py:closed_form`. The closed form agrees to 1e−13 relative with:
- a direct two-copy kernel computation (`obstruction.py:Qs`);
- an independent chart computation with W^{⊗n} (`fam_F.py`, built on `prodalg.py`);
- dense brute force at m = 2, 3 (`check_famF.py`).

The base a₇ = κ(ψ,0;ψ,φ) = (5/3)(1+x) − (2/3)⟨ψ|φ⟩, with ⟨ψ|φ⟩ = 1 − x. **The sign flip that makes θ normal is exactly what turns −(2/3)(1+x) into −(2/3)(1−x).** For tangent data (φ = ψ) the same base would be 1 + x, and there would be no growth.

### 1.3 Statements

**Proposition O (PROVED).**

  κ₃ := |Q₃|/(Q₂‖θ‖_F) ≥ [a₇^m − a₅^m − a₂^m]/(√2·a₅^m·a₁^{m/2}) = (1/√2)[e^{m g(x)} − (a₂/a₅)^m a₁^{−m/2} − a₁^{−m/2}],
  g(x) = log(1 + 7x/3) − log(1 + 5x/3) − ½log(1 + x).

The maximum is g* = max g = 0.0079500, attained at x* = 0.10799 (ε* = 0.3286). Hence sup_θ κ₃ ≥ (1/√2)e^{0.00795 m} − o(1) → ∞. Using ‖θ‖_w² ≤ 2a₅^m, the same bound with the prefactor 1/√2 replaced by √2 holds for |Q₃|/(μ‖θ‖_w²‖θ‖_F).

Values (`factorised_kappa.out`, sup over x):

| n | 3 | 4 | 6 | 9 | 13 | 21 | 51 | 101 | 201 | 401 | 1001 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sup κ₃ (F) | 0.379 | 0.583 | 0.827 | 1.044 | 1.231 | 1.479 | 2.075 | 3.129 | 6.934 | 34.00 | 4008 |

The asymptotic √2·e^{g* m} matches to 4 digits for m ≥ 100.

**Consequences (PROVED).**
1. **No uniform cubic bound.** No K independent of n satisfies |Q₃| ≤ K Q₂ ‖θ‖, or |Q₃| ≤ K μ‖θ‖_w²‖θ‖, for any norm with ‖·‖ ≤ C‖·‖_F. A norm that is not dominated by Frobenius cannot help either: the tube is a Frobenius (d-) ball, and the conclusion "radius ≳ 1/K in that norm" would not cover it.
2. **The cubic beats the quadratic inside every fixed tube.** Take the point t = −sgn(Q₃)·δ/‖θ‖_F, which satisfies d ≤ ‖C − C₀‖/‖C‖ ≤ δ + δ². There |t³Q₃|/(t²Q₂) = δκ₃. For example (`obstruction_tube.out`): 1.39 at δ = 0.2, n = 201, and 1.54 at δ = 0.1, n = 301. This ratio → ∞ as n → ∞ for any fixed δ.
3. **Task 1 is impossible as posed.** At that point, F ≥ 0 requires t²Q₄ ≥ Q₂(δκ₃ − 1). So any proof of the tube through this chart must show Q₄ ≥ Q₂(δκ₃ − 1)‖θ‖²/δ², which is exponentially large and positive. A bound of the type Q₄ ≥ −(const)μ‖θ‖^4 is useless. "Choose a chart in which the quartic is controlled by Q₂" also cannot work for any reparametrisation t ↦ t + O(t²): such a change alters Q₃ only by a multiple of Q₂.

### 1.4 What actually happens on this family [PROVED + NUMERICAL]

- Because 𝒢 ≥ 0, Cauchy–Schwarz gives Q₃² ≤ 4Q₂Q₄ on the whole family (PROVED). The ratio ρ := Q₃²/(4Q₂Q₄) is 0.20 at n = 3, 0.047 at n = 21 and 2e−23 at n = 401 (NUMERICAL).
- So the quartic term overwhelms the cubic. Within the tube, R/μ − 1 is astronomically larger than d². For example, at n = 301 and d ≈ 0.1, R/μ − 1 = 7.06e22 (`obstruction_tube.out`).
- The blow-up therefore lives in directions that are extremely expensive. It has nothing to do with the near-extremal directions (the Dicke flips with few active spectators, ratio ≈ 1.165 at δ = 1/2).

## 2. The two-copy identity: the right coordinates [PROVED]

**Identity.** For C = Σ_{c=0,1} u_c v_c† (rank ≤ 2),

  q_n(C) = Σ_{c,c′} ⟨u_c ⊗ v_{c′} | 𝒲 | u_{c′} ⊗ v_c⟩,  𝒲 = ⊗_{j=1}^n (I − s·Swap_j)  on (ℂ³)^{⊗n} ⊗ (ℂ³)^{⊗n},
  ‖C‖² = the same with 𝒲 → I.

Proof:
- ⟨Tr_J(u_c v_c†), Tr_J(u_{c′}v_{c′}†)⟩ = ⟨u_c⊗v_{c′}|Swap_J|u_{c′}⊗v_c⟩ (expand the indices).
- Σ_J(−s)^{|J|}Swap_J = ⊗_j(I − s·Swap_j). ∎

Verified for random complex U, V at n = 1, 2, 3 (`twocopy_check.py`).

**Consequences.**

(a) Since Swap has eigenvalues ±1, 𝒲 ≥ r^n = 3μ_n. Hence 𝒦 := 𝒲/μ − I ≥ 2I is POSITIVE DEFINITE.

(b) Split the logical C²⊗C² into its symmetric and antisymmetric parts:

  F/μ = Σ_{σ ∈ {00, 11, (01+10)/√2}} ⟨Φ_σ, 𝒦 Φ_σ⟩ − ⟨Φ_a, 𝒦 Φ_a⟩,  Φ_a = (u₀⊗v₁ − u₁⊗v₀)/√2.

All indefiniteness, and hence everything that can make R < μ, sits in ONE vector, Φ_a.
- For rank one, Φ_a = 0, which gives q ≥ 0 at once.
- At C₀, Φ_a = ((|01⟩ − |10⟩)/2)_{site 1} ⊗ |0^m 0^m⟩. This is a 𝒦-eigenvector with eigenvalue 6, against 2 on the symmetric part. The exact cancellation 3·(3/5)/2 − (7/5)/2 = 1/5 is the equality q(C₀) = μ.

(c) **In chart coordinates Φ is quadratic in t**, since U and V are affine in t. So F/μ = ⟨Ξ(t), (𝒦⊗Swap_logical) Ξ(t)⟩ with Ξ = U⊗V = Ξ₀ + tΞ₁ + t²Ξ₂, and Q₃ = 2Re⟨Ξ₁,(𝒦⊗Sw)Ξ₂⟩.

On the factorised family (X ⊗ |p⟩⟨q|), the site-1 part factors out. What remains is F/μ = ⟨w,𝒢w⟩ with 𝒢 ≥ 0 and w = p⊗q, an exact positive quadratic form in the Segre coordinate w. Its "cubic term" is a Cauchy–Schwarz cross term and is harmless.

**This is why the polynomial-chart approach fails and what should replace it.** The correct tube variables are two-copy (Segre-lifted) vectors, in which F is exactly quadratic. The nonlinearity then moves into (i) the Segre constraint Ξ = U⊗V and (ii) the distance d.

(d) **Mechanism of the blow-up.** Relative to the vacuum budget r per spectator, the kernel (5/3)I − (2/3)Swap has eigenvalue 7/3 on spectator-antisymmetric pairs (|a0⟩ − |0a⟩). The excitation-weighted norm charges only 5/3 for such a pair. The ratio 7/5 > 1 per spectator is not bounded in any excitation-weighted norm. This is the per-site factor behind e^{g* m}: the cubic pairs Ξ₁ (one copy excited) with Ξ₂ (both copies excited, sign-flipped).

## 3. Numerics

### 3.1 Task 2 measurements: sup |Q₃| ratios, n = 2…13 [NUMERICAL]

**Entangled family** (`fam_site2.py`, `kappa_fam.py` → `kappa_fam.out`). This family is exact for any m:
- u_c = |c,0^m⟩ + t h_c |2⟩⊗ψ_c^{⊗m};
- v_c† = ⟨c,0^m|/√2 + tΣA_{cc′}⟨c′,0^m| + t g_c ⟨2|⊗⟨φ_c|^{⊗m};
- normal (Tr A = 0, g_c = −h̄_c/√2), with site 1 entangled with the spectators.

BFGS maximisation, 8 starts per entry:

| n | 2 | 3 | 4 | 6 | 9 | 13 |
|---|---|---|---|---|---|---|
| sup \|Q₃\|/(Q₂‖θ‖_F) | 0.999 | 1.091 | 1.221 | 1.455 | 1.703 | 1.871 |
| sup \|Q₃\|/(μ‖θ‖_w²‖θ‖_F) | 3.98 | 4.83 | 5.61 | 6.96 | 8.36 | 9.29 |

Comparison with agentTUBE, which used generic full search at n = 2, 3 (Frobenius): 1.046 and 1.321. The entangled family grows faster than the factorised one at small n (1.87 vs 1.23 at n = 13). Both grow.

### 3.2 Discriminant and Q₄ sign [NUMERICAL]

Same entangled family (`disc_fam.py` → `disc_fam.out`, `disc_fam2.out`):

| m | sup ρ = Q₃²/(4Q₂Q₄) | min Q₄/(μ‖θ‖_w²‖θ‖_F²) |
|---|---|---|
| 1 | 0.99831 | 2e−12 |
| 2 | 1 − 2.2e−5 | 2e−12 |
| 3 | 1 − 1.1e−6 | 2e−13 |
| 5 | 1 − 8.6e−8 | 3e−13 |
| 8 | 1.00000 | 3e−12 |

So ρ < 1 always (F ≥ 0: no counterexample), but sup ρ = 1. The polynomial t ↦ Q₂ + tQ₃ + t²Q₄ can have an almost-double root, corresponding to far-away near-equality points (other cone points). Also Q₄ ≥ 0, with infimum 0.

**Implication.** No uniform "strict discriminant" bound ρ ≤ 1 − η holds globally. Any usable discriminant-type statement must be localised to |t|‖θ‖ ≤ δ₀ (see §4).

### 3.3 Tube ratios in exact large-m entangled searches [NUMERICAL]

`tube_ent.py`: an 80-real-parameter family, exact for any m.
- u_c = |c,0^m⟩ + Σ_{x∈{0,1,2}} h_{cx}|x⟩⊗(ψ_{cx}^{⊗m} − [x<2]|0^m⟩), and v_c similarly with A.
- So E rows and B columns may carry any site-1 value, with independent spectator vectors. Site 1 is entangled with the spectators.
- d_up is obtained by maximising the cone overlap over the site-1 plane and a symmetric spectator product. Since d_up ≥ d, the printed ratio (R/μ−1)/d_up² is ≤ the true ratio.
- Method: alternating inner cone fit and outer BFGS.

| m (n = m+1) | target δ | starts | best (R/μ−1)/d_up² | at d_up | reference: agentTUBE profile at that δ (Dicke/product extremisers) |
|---|---|---|---|---|---|
| 3 | 0.5 | 3 | 1.194 | 0.489 | 1.165 (n = 4) |
| 10 | 0.3 | 3 | 1.332 | 0.292 | ≈ 1.256 |
| 30 | 0.3 | 2 | 1.318 | 0.300 | ≈ 1.255 |
| 100 | 0.3 | 2 | 1.329 | 0.296 | ≈ 1.255 |

Notes:
- Every value is ≥ 1, so (T) with c = 1 holds at every point found. Each value is a certified lower bound for the true ratio at that C, because d_up ≥ d.
- The searches never went below the factorised (Lemma F) profile. This is consistent with CONJECTURE (X) of agentTUBE: the extremisers are product across site 1 | rest.
- These are crude local searches (alternating BFGS, 2–3 starts), not a proof.
- An earlier m = 30 run with O(1) spectator amplitudes drifted to a degenerate point (d_up = 1; `ent_m30_d0.5_failed_unscaled.out`). The amplitudes were then initialised at size ~ 1/√m.

**Conclusion for Task 4 (NUMERICAL).** In the entangled families, κ₃ grows with n but (T) shows no sign of failing. In the factorised family, κ₃ grows exponentially and (T) is PROVED there.

## 4. What remains, and the reformulated gap

**Status of (T): CONJECTURE.** It is unchanged by this round. There is no counterexample, and the families where the cubic blows up satisfy (T) by Lemma F with an enormous margin.

**What is now PROVED about the method.** The plan "Q₂ coercive + |Q₃| ≤ Kμ‖θ‖_w²‖θ‖ + non-circular Q₄ ≥ −…" cannot give a radius independent of n (Proposition O). Any successful local argument must use the quartic term as a large positive quantity.

**Assembly lemma (PROVED, conditional; records how ‖θ‖ relates to d).** Let C = αC₀ + N with N normal, ‖C‖ = 1, d = ‖N‖ ≤ 1/2, α = √(1−d²) (normal-slice theorem (D)). Then C/α is in the polynomial chart with:
- tA = N_SS/α (traceless);
- tB = N_S⊥/α;
- tE = (N_⊥S/α)(I/√2 + tA)^{−1}.

Since ‖tA‖ ≤ d/α ≤ 1/√3, we get ‖X‖ := ‖√2 tA‖ ≤ 1.64 d ≤ 0.82 < 1. Hence, with N₁ the part of N outside the ⊥⊥ block:
- ‖tL₁ − N₁/α‖ = ‖(N_⊥S/α)((I+X)^{−1} − I)‖ ≤ (d/α)·‖X‖/(1−‖X‖) ≤ 10.3·d² (crude);
- ‖tθ‖_F ≤ d/α + 10.3 d², and ‖tθ‖_F ≥ d/α − 10.3 d²;
- the same holds row-wise in ‖·‖_w, because right multiplication by a 2×2 matrix preserves excitation levels;
- the tangent part of tL₁ is O(d²), and Q₂ ignores it (no tangent–normal cross terms).

Therefore any inequality of the form

  (CS-tube)  Q₃² ≤ 4(1−η) Q₂ (Q₄ + Bμ‖θ‖_w²‖θ‖_F²)  for all normal θ, with η > 0 and B uniform in n,

implies F/t² ≥ ηQ₂ − Bμt²‖θ‖_w²‖θ‖_F² ≥ μ‖tθ‖_w²·((12/25)η − B t²‖θ‖_F²)/t². That is, (T) holds with c ≈ (6/25)η (up to the O(d) corrections of the assembly lemma) and δ₀ ≈ √(6η/(25B)), uniformly in n. This is conditional on (H) (Q₂ ≥ (12/25)μ‖θ‖_w²) and (D). Here we use Q₂ + tQ₃ + t²Q₄ ≥ Q₂ − 2√((1−η)Q₂(Q₄+Λ))|t| + t²Q₄ ≥ ηQ₂ − t²Λ.

(CS-tube) is consistent with every computation here:
- on the factorised sign-flip family it holds with B = 0 and η ≈ 0.78: there ρ ≤ 0.214, the maximum over an ε-grid for m ≤ 50, attained at m = 3 and decreasing in m (NUMERICAL);
- it is NOT implied by any bound on Q₃ alone.

**CONJECTURE (CS-tube)** is the precise remaining algebraic gap. The natural route to it is §2: write F/μ = ‖𝒦^{1/2}Ξ_sym(t)‖² − ‖𝒦^{1/2}Φ_a(t)‖². Then show that, near C₀, the antisymmetric vector satisfies

  ‖𝒦^{1/2}Φ_a(t)‖² ≤ (1 − η)·(symmetric part) + (zeroth-order cancellation) + Bμ t⁴‖θ‖_w²‖θ‖_F².

The symmetric part is a genuine sum of squares, so its own cubic cross term is controlled by Cauchy–Schwarz, as in the factorised case.

**Most promising next step.** Work in the two-copy coordinates. Treat (P/√2)⊗|p⟩⟨q| (the Lemma F family, which is exactly SOS) as the base. Expand only the logical-antisymmetric vector Φ_a, which vanishes identically on rank one and carries the full sign problem, around it. The obstruction in §1 shows that this has to be done non-perturbatively in the spectators: excitation weights cannot see the 7/3 eigenvalue.

## Files (all in lemma/agentTUBE2/)

- `prodalg.py`: exact algebra for sums of M₁ ⊗ X^{⊗m} (any m).
- `fam_F.py`, `fam_F_rate.py`, `obstruction.py` (closed forms), `obstruction_tube.py` → `obstruction_tube.out`, `factorised_kappa.out`: §1.
- `twocopy_check.py`: §2 identity.
- `check_famF.py`: dense checks for the §1 family.
- `fam_site2.py`, `check_fam.py`, `kappa_fam.py` → `kappa_fam.out`; `disc_fam.py` → `disc_fam.out`, `disc_fam2.out`: §3.1–3.2.
- `tube_ent.py`, `check_ent.py` → `ent_*.out`, `ent_best_*.npy`: §3.3.
