# Agent OVR: results (operator-valued pattern law, case (E), t = 2/3)

**Labels.**
- **PROVED**: in PROOF.md, with every step checked in a `chk_*.out` file.
- **NUMERICAL**: adversarial L-BFGS through the exact g. Seeds are random frames plus all of agentTWB's structured families with noise: onesite, GHZ_n, recombination, W-core, F1/F2/F4 with Bell/GHZ/W/BB spectators, GHZ_k cores, Bell⊗0.
- **CONJECTURE**.
- **REFUTED**: an exact or saved counterexample.

**Scripts.**
- `oadv.py` runs the adversarial frame searches: `n d t mode nrand seed maxiter noise class`.
- `fourstate.py` runs the four-state searches: `m d t statement nrand seed`.
- Logs are in `adv1.out`, `adv2.out` and `fs1.out` to `fs4.out`.

## 0. Reformulation: verified (PROVED, `chk_reform.out`)

Q_T := (U⊗V)†Π_T(U⊗V) is a 4×4 POVM. Its properties:
- Σ_T(−1)^{|T|}Q_T = (O⊗O†)SWAP, with O_{kl} = ⟨u_k|v_l⟩;
- Σ_{T∋j}Q_T = ½P_{{j}};
- Σ_{S≠∅}t^{|S|}P_S = Σ_T((1+2t)^{|T|} − 1)Q_T =: A.

AH_tw ⟺ g(A) ≥ −2tB_t.

Checks:
- The AH excess agrees with agentTWB's `twb.excess(form='AH')` to 1·10⁻⁸, which is the round-off of g.
- This holds on 122 frames: n = 3..6 at d = 2 and n = 3 at d = 3, all families plus random frames.

**Basis form.** g(A) = 2·min over orthonormal bases of (√(ab) − |z|) (CE_tw). Checked to 6·10⁻¹⁵ (`chk_refute.out` [C1]).

## 1. The brief's candidate splits (tested FIRST, adversarially)

Each entry is the max excess of the split statement, so > 0 means REFUTED. t = 2/3.

| split | n=3 d=2 | n=4 d=2 | n=5 d=2 | n=3 d=3 | verdict |
|---|---|---|---|---|---|
| true AH_tw (reference) | +1·10⁻⁸ | +2·10⁻⁹ | +8·10⁻⁹ | (TWB) | holds (tight) |
| level split Σ_k h(k)g(Q^{(k)}) | +4.58 (GHZ₃) | +9.35 | +17.2 | +4.58 | **REFUTED**, closed form ((1+t)ⁿ−1)/t − B_t on GHZ_n |
| parity split g(A_even) + g(A_odd) | +4.58 | +9.35 | +17.2 | | **REFUTED** (same values on GHZ_n) |
| tail split 2tΣλ^{m−1}g(S_m) | +1.92 | +3.91 | +7.11 | +1.92 | **REFUTED**, closed form (1+t)^{n−1} − B_t |
| (i) linear-minorant split g(Φ) + g(R) | **+1/4** (GHZ₃, exact) | +0.240 | +0.250 (GHZ₃ core) | +0.250 | **REFUTED** |
| (i) remainder alone, g(R) ≥ −2tΣ_{\|K\|≥3}t^{\|K\|−1}DD | **+7/9** (recomb.) | +1.69 | +2.54 | +0.89 | **REFUTED**; GHZ₃: g(R) = −28/27 vs budget −4/27 |
| (i) first-order part, g(Φ) ≥ −2tΣ_jD^jD^j | −3·10⁻⁹ | +1.5·10⁻⁸ | +7·10⁻⁹ | +8·10⁻⁹ | **NUMERICAL** (holds, tight); its t→0 limit is AH-form FO♯ (open) |
| Schur split at the 00 entry | +4.58 (common anchor) | | | | **REFUTED**; also loses 2e on every spectator frame |
| K1 "Π^C_∅⊗Â_R" split | +1.78 | +3.63 | | | **REFUTED**; loses 2e on every spectator frame |

Closed forms and the exact GHZ₃ rationals are in `chk_refute.out` [R1], [R2]. On GHZ_n:
- g(Φ) = −2^{3−n}t²;
- g(R) = −2^{1−n}|(−2t)ⁿ − 4t²|;
- lin-excess = t^{n−1} + 2^{3−n}t[n odd] − B_t.

**Why every level split fails.** The GHZ_n cancellation Σ_k(−1)^kC(n,k)h(k) = (−2t)ⁿ runs **across** levels. Any nonnegative regrouping of levels replaces (2t)ⁿ by up to (2+2t)ⁿ − 2ⁿ.

## 2. What survives and is PROVED (all n, all d)

**Lemma 1 (anchor lemma).** P ⪰ 0 and P|00⟩ = 0 ⇒ g(P) = −2|P_{01,10}|, exactly.
- Checks: 4000 random P; identity to 3·10⁻¹³; equality to 1.4·10⁻⁶.

**Theorem 1 (common product anchor).** span U ∩ span V ∋ a product vector ⇒ CGSL_tw(t) and AH_tw(t) for all t ∈ (0, 1]. Exact values:
- g(P_S) = −2|Σ_{supp x=S}d̄_xc_x|;
- g(A) = −2|Σ_x d̄_xc_x(−t)^{|x|}|.

Checks:
- 45 random anchored frames: n = 2..6 at d = 2 and n = 2..4 at d = 3, random local bases, dense and sparse, six values of t. All slacks ≥ −2·10⁻¹⁵.
- Every identity to ≤ 2·10⁻¹⁵ (`chk_anchor.out`).

Equality manifold:
- All single-excitation anchored frames with parallel site amplitudes are CGSL_tw-tight at every t. At d = 2 this is every u₁ = Σα_j|1_j⟩, v₁ = Σβ_j|1_j⟩; checked to 2·10⁻⁸.
- The manifold contains the W-core and the one-site frames.
- GHZ_n is reproved, with slack → 0 only at t = 1.

**Corollary 2.** (anchored core, any size) ⊗ (any spectator pair) satisfies CGSL_tw / AH_tw at t ≤ 1/√2. The proof is agentTWB Thm A + agentSLT Thm 1. Checked on 24 frames, min slacks 0.61 / 1.61 (`chk_k1.out` [C2]).

**Coverage at t = 2/3, all n.** Every frame that is known to be tight is now covered by a proof:
- one-site frames and the W-core: Theorem 1;
- the single-excitation manifold: Theorem 1;
- F1-W, asymptotically tight: agentSLT.

## 3. Operator-valued Lemma R candidates (the classes K1 ⊃ O1 ⊃ half-spectator)

**K1** is the class u₀ = |0⟩φ, v₀ = |0⟩χ with u₁, v₁ arbitrary. It contains the anchored frames, all one-site-core spectator frames, and F1-W.
- **PROVED.** A = A_Y + A_Z with A_Z|00⟩ = 0, and an exact formula for (A_Z)_{01,10}.
- **NUMERICAL.** The K1-chain g(A_Y) − 2|(A_Z)_{01,10}| ≥ −2tB_t holds with max excess ≤ −1.7·10⁻⁸, tight on spectator families:

| n | d | t | max excess |
|---|---|---|---|
| 3 | 2 | 2/3 | −5·10⁻⁸ |
| 4 | 2 | 2/3 | −4·10⁻⁷ |
| 5 | 2 | 2/3 | −1.7·10⁻⁸ |
| 3 | 3 | 2/3 | −1.5·10⁻⁷ |
| 4 | 2 | 0.7 | −1·10⁻⁷ |
| 4 | 2 | 0.75 | −1.4·10⁻⁸ |

- **OPEN.** A lower bound on g(A_Y), an inert-ancilla AH quantity.

**O1 (orthogonal site)** is the class u_k = |k⟩φ_k, v_k = |k⟩χ_k.
- **PROVED.** A is an X-state, and AH_tw ⟺ (O1): t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e₀₀e₁₁). Checked to 2·10⁻¹⁵ (`chk_fourstate.out` [F1], [F2]; `chk_k1.out` [P5]).
- (O1) contains SL_t and the anchored orthogonal-site case.

Four-state statements on O1 (`fs*.out`), max gap (> 0 means REFUTED):

| statement | m=2 | m=3 | m=4 | m=5 | m=6 | d=3 | label |
|---|---|---|---|---|---|---|---|
| (O1) = AH_tw on O1 | −7·10⁻¹⁰ | −2·10⁻⁹ | −8·10⁻⁹ | −5·10⁻⁹ | −2·10⁻⁸ | −1·10⁻⁹ (m=2) | NUMERICAL, tight only at onesite |
| (O1p) same-pair energies | −1·10⁻⁹ | −2·10⁻⁹ | −1·10⁻⁹ | | | | NUMERICAL (not an AH instance) |
| (S) \|⟨φ₀\|φ₁⟩⟨χ₀\|χ₁⟩\| ≤ B + κ√(e₀₁e₁₀) | −3·10⁻¹⁰ | −5·10⁻¹⁰ | −3·10⁻⁹ | −2·10⁻⁹ | | −7·10⁻¹⁰ | NUMERICAL; (S) ⇒ (O1p) PROVED |
| (S2) Lemma-R reduction of (S), ∅-term budget | −2·10⁻¹⁰ | −2·10⁻⁸ | −2·10⁻⁹ | | | | NUMERICAL |
| Osplit t·ov + t\|⟨p\|Â\|q⟩\| ≤ tB + √(e₀₀e₁₁) | −1·10⁻⁹ | −3·10⁻⁹ | −3·10⁻⁹ | | | −9·10⁻¹⁰ | NUMERICAL |
| (S1) three-state SL_t (half-spectator) | −3·10⁻¹¹ | −4·10⁻¹⁰ | −2·10⁻¹⁰ (also −2·10⁻⁹ at t = 1/√2) | −2·10⁻⁹ | −2·10⁻⁹ | −1·10⁻¹⁰ (m=2), −5·10⁻¹⁰ (m=3) | NUMERICAL; (S1) ⇒ AH on half-spectator PROVED |
| (S3)/(S30) purity reduction of (S1) | −4·10⁻¹³ | **+0.0067** | **+0.032** | +0.053 | +0.066 | −1·10⁻¹⁰ | **REFUTED** (`cx_S30_m4.npy`) |

The (S3)/(S30) failures were found by the φ-product search `S30p`, for which (S3) = (S30) = (S30p). A direct (S3) search started from random φ misses them: it reports −8·10⁻¹² at m = 3 (fs4.out). This shows that random-start searches can under-report.

**Pairing obstruction (PROVED remark).**
- Lemma R plus Cauchy–Schwarz bounds the cross entry ⟨u₀v₁|Â|u₁v₀⟩ by the energies of the **same** pair, which gives (O1p).
- AH needs the energies of the **complementary** pair (u₀v₀, u₁v₁), which is (O1).
- In the scalar spectator case the pairs coincide. On anchored frames the complementary energy is zero. On half-spectator frames the pairs coincide again.

## 4. Final status

**PROVED for all n, all d, every t ∈ (0, 1].** CGSL_tw and AH_tw hold when span U ∩ span V contains a product vector (Theorem 1). This is a case-(E) class containing GHZ_n, the W-core and the whole single-excitation tight manifold, with exact values.

**PROVED for all n at t ≤ 1/√2.** The same holds for (anchored core) ⊗ (any spectator) (Corollary 2).

**Single remaining gap (energy-floor transfer).** CE_tw for frames whose spans share no product vector, i.e. positive energy floor min⟨u₀v₀|Â|u₀v₀⟩ > 0, and that are not product across a common cut:

  |⟨u₀v₁|Â|u₁v₀⟩| ≤ tB_t + √(⟨u₀v₀|Â|u₀v₀⟩⟨u₁v₁|Â|u₁v₁⟩) in every basis.

Smallest instances with full operator structure, in order of difficulty:
1. **(S1)**, the three-state SL_t on half-spectator frames. Here the pairing problem is absent, but a three-state Lemma R is needed, because the truncated Lemma R bound (S30) is REFUTED.
2. **(O1)**, the four-state inequality on orthogonal-site frames.
3. **K1**, an anchored site plus an operator-valued spectator.
