# agentTB: truncated Bonferroni TB_2

Labels: **[proved]** means an argument is given here. The inputs taken as true are DDE.md, SC.md, the user notes, EP_2
(literature) and, where marked, Tomar's EP_3. **[numerical]** means float optimisation or LP, with "min" the best value
found. **[exact]** means a rational-arithmetic check. **[conjecture]** is a conjecture. Nothing was committed, and only
`lemma/agentTB/` was written.

Notation:
- σ = 3s − 1, Q = I − Φ (separable), W = W_s = Q − σΦ = I − 3sΦ.
- A click pattern X ⊆ [n] has projector M_X = ⊗_{X}Φ ⊗_{X^c}Q, so P_k = Σ_{|X|=k}⟨M_X⟩/‖C‖².
- Every operator below is click-diagonal, Σ_X f(X) M_X. It is identified with its *click function* f on {0,1}^n; for
  example W ↔ (1, −σ) and Q ↔ (1, 0).
- TB_M(σ) on n sites is the statement ⟨vec C, T vec C⟩ ≥ 0 for every rank-≤2 C, where T = T^{(M)}_n(σ) has click
  function c_{|X|} with c_k = (−σ)^k for k ≤ M and c_k = 0 for k > M.
- F := TB_2-value = P₀ − σP₁ + σ²P₂, and G := P₀ − σP₁ (the TB_1-value).

## 0. Verdict

1. **TB_2 is not proved for all n, at either s = ½ or s = 2/5.**
   - It is at least as hard as single-click EP at the same s (§1.3). At s = ½ that is SC-EP (open, SC.md). At s = 2/5 it
     is P₁ ≤ 5/6 on the 1-slice, which is open for n ≥ 8 even with Tomar's EP_3.
   - No counterexample was found [numerical]. The new searches cover:
     - full rank-2 optimisation at n = 6: min 0 at s = ½, and the product value 0.0176 at s = 2/5;
     - structured (tensor-rank-≤3) rank-1 and rank-2 families at n = 36, which give the product value.
2. **Proved, small n (§2).** From EP_2: TB_2(σ) holds on n sites whenever σ ≤ min(1/n, ½). So TB_2(2/5) holds for n ≤ 5,
   with an exact identity at n = 5:

       T_5(1/5) = avg_{i<j} W_½,i W_½,j Q_rest + (3/200)·M_{K=2}.

   From Tomar's EP_3: TB_2(σ) holds for σ ≤ 3/(2n), which gives **TB_2(2/5) for n ≤ 7**. By-product: **EP_m ⇒
   P₁ ≤ 2n/(2n+m) for every rank-2 C.** For m = 2 this is SC's Theorem U, now in one line. For m = 3 it gives SC-EP at
   s = 2/5 for n ≤ 7, not just n ≤ 5.
3. **Proved, sharp obstruction (§3).**
   - Idea 1 fails beyond these sizes. No decomposition T = Σ(2-positive on ≤ m sites) ⊗ (separable) + (PSD diagonal)
     exists once n > m/(2σ). So the §2 thresholds are sharp: n ≤ 5 from pairs at s = 2/5, and n ≤ 2 from pairs at s = ½.
   - TB_2 is "different" from FO1 only through the factor 2σ.
   - The obstruction survives adding the bounded-density constraint E K ≤ L, which is the (BD) input. The user's diffuse
     law passes every W-product block constraint for n ≥ 9m/2.
4. **Proved, induction (§4).**
   - The click branch enters TB_2 with a *negative* coefficient for every admissible splitting. So it needs an **upper**
     bound on P'₀ − σP'₁ of the rank-6 branch, not a lower bound. The trivial upper bound 1 is attained, so no scalar
     constant c_r closes the induction.
   - The lower constants of Idea 3 are c_r = σ for r ≥ 3 (exact, attained by I₃), c₂(½) = 2/27 and c₁(½) = 32/729, the last
     two [numerical]. They enter on the wrong side.
   - The Theorem-U mechanism gives only F ≥ −σ(P₁ − 2σP₂)/n.
5. **Rank one is already not law-level (§5) [exact].** For C = uv†, take the two natural positivity families together:
   the antisymmetric-pattern law w ≥ 0 and the click law P_k ≥ 0. At σ = ½ they admit TB_2 < 0 at n = 36, 40 and 50,
   with exactly verified feasible points. So even rank-one TB_2(½) needs the product structure of u ⊗ v.

## 1. Sector form and structural identities [proved]

### 1.1 Sector form
- T = Σ_{|S|≤2}(−σ)^{|S|} M_S. TB_2 says T is **2-block-positive** for the row|column cut, i.e. ⟨ψ, Tψ⟩ ≥ 0 for every ψ
  of Schmidt rank ≤ 2.
- Single-site facts, writing aQ + bΦ with β = b/a:
  - aQ + bΦ is separable iff 0 ≤ b ≤ 4a, since it is isotropic with fidelity b/(8a+b) ≤ 1/3.
  - It is 2-positive iff b ≥ −a/2, because ⟨Φ⟩ ≤ 2/3 on Schmidt rank 2.
  - It is 1-positive iff b ≥ −2a.
- Local twirls U ⊗ Ū preserve rank and separability. So every certificate can be taken click-diagonal without loss.

### 1.2 Peeling identity
For M even and any site i:

    T^{(M)}_n = W_i ⊗ T^{(M)}_{n−1} + σ^{M+1} Φ_i ⊗ M'_{K'=M}.

- Proof: compare click functions at X_i = 1. We get c_{k+1} + σc_k = −(−σ)^{M+1}[k = M]. For n = 3 this reads
  T₃ = W^{⊗3} + σ³M₃.
- **Splitting family.** For λ ∈ [−½, 4],

      F(C) = ⟨(Q_i+λΦ_i) ⊗ T'_{n−1}⟩ − p_i[(σ+λ)·G(T_i) + λσ²·P'₂(T_i)],

  with T_i = Tr_i C of rank ≤ 6 and the law P' taken for T_i.
  - For λ ∈ [0, 4] the first term is an average of TB_2 over rank-2 residuals on n − 1 sites.
  - At λ = 0: F = Σ_y w_y F(C_y) − σp_i G(T_i).
  - At λ = −σ: F = ⟨W_i ⊗ T'⟩ + σ³p_i P'₂(T_i), which is the peeling identity.

### 1.3 Hardness
- On the 2-slice (K ≤ 2 a.s.), TB_2 = r_s. Hence TB_2(s) ⇒ BC_2(s) ⇒ SC-EP_s, i.e. P₁ ≤ 1/(1+σ) on the 1-slice.
- At s = ½ this is exactly SC-EP, which agentSC could not prove. At s = 2/5 it is P₁ ≤ 5/6 on the 1-slice. That follows
  from Theorem U for n ≤ 5 and from EP_3 for n ≤ 7 (§2), and is open beyond.
- **Consequence for the endgame.** TB_2(2/5) for all n contains the exclusion of every delocalised single-click witness.
  Any proof of TB_2 is in particular a proof of single-click EP at s = 2/5.

### 1.4 Thinning
For λ ∈ [0, 1],

    T_{λσ} = Σ_A λ^{|A|}(1−λ)^{n−|A|} T_{σ,A} ⊗ Q_{A^c}.

- Proof: at a pattern X of size k only the sets A ⊇ X contribute, giving Σ_{A⊇X} λ^{|A|}(1−λ)^{n−|A|}c^σ_k = (−λσ)^k.
- Hence TB_2(σ) on all ≤ n-site systems ⇒ TB_2(σ') for every σ' ≤ σ. This confirms that DDE (1.3) applies to TB. For
  σ ≤ 0, T ⪰ 0 trivially.

## 2. Small n: certificates from EP_2 and EP_3 [proved; identities exact]

Let Σ_m := avg over |B| = m of W_½^{⊗B} ⊗ Q^{⊗B^c}.
- By EP_m and separability of Q, ⟨Σ_m⟩ ≥ 0 for every rank-2 C.
- Its click function is f_k = C(m,k)(−½)^k / C(n,k).

**Theorem 2.1.**
- (a) For 2 ≤ n and σ = 1/n:

      T_n(1/n) − Σ₂ = (1/n² − 1/(2n(n−1)))·M_{K=2} ⪰ 0.

- (b) For n ≥ 3 and σ = 3/(2n): T_n − Σ₃ ⪰ 0 pointwise. The coefficients are 0, 0, 9/(4n²) − 3/(2n(n−1)) ≥ 0, and
  +3/(4n(n−1)(n−2)), then 0.
- (c) Combining (a), (b) with thinning (1.4) by induction on the number of sites:
  - TB_2(σ) holds on n sites if σ ≤ min(1/n, ½), given EP_2;
  - it holds if σ ≤ min(3/(2n), ½), given EP_3.
- At s = 2/5: **TB_2 holds for n ≤ 5 (EP_2) and for n ≤ 7 (EP_3)**. At s = ½: n ≤ 2 and n ≤ 3, which is trivial.
- At n = 5, s = 2/5 the identity is T₅ = Σ₂ + (3/200)M_{K=2}, so F ≥ (3/200)P₂.
- Checked for n = 2..39 by `verify.py`. The LP `certlp.py` confirms that the thresholds 5 and 7 are exactly where
  feasibility stops.

**Corollary 2.2 (FO1 from EP_m).** For n ≥ m and every rank-2 C, P₁ ≤ 2n/(2n+m).
- Proof: (2n/(2n+m))·Σ_m ⪯ (2n/(2n+m))·I − M_{K=1} pointwise. At k = 1 there is equality; at k ≥ 2 the bound is
  |f_k| ≤ 1.
- m = 2 is Theorem U (SC §3) without induction.
- m = 3 (Tomar) gives P₁ ≤ 2n/(2n+3) ≤ 5/6 for n ≤ 7, i.e. SC-EP at s = 2/5 for n ≤ 7.

## 3. Obstruction to Idea 1 (local / block certificates) [proved]

**Proposition 3.1.**
- Let 𝒞_m be the cone generated by operators (2-positive on a block B, |B| ≤ m) ⊗ (separable on B^c), together with PSD
  click-diagonal operators.
- Every click function f of an element of 𝒞_m satisfies Σ_i f({i}) ≥ −(m/2)·f(∅).
- Hence T_n(σ) − f is pointwise ≥ 0 for some f ∈ 𝒞_m only if n ≤ m/(2σ).

Proof:
- Twirl first.
- A 2-positive block function h has h(∅) ≥ 0. Testing h on C = diag(1,1,0)_i ⊗ |0⟩⟨1|^{⊗rest}, whose law is 1/3 no
  click and 2/3 a click at i alone, gives h(∅) + 2h({i}) ≥ 0.
- Separable factors have nonnegative click functions.
- Sum over i ∈ B. Then f({i}) ≤ −σ and f(∅) ≤ 1 give −nσ ≥ −m/2. ∎

So:
- TB_2 is **not** different from FO1 in kind (SC §5.5). The certificate size must grow linearly, m ≥ 2σn. The only gain
  is the factor 2σ (2/5 at s = 2/5).
- §2 shows that W-products attain the bound, so the thresholds n ≤ ⌊m/(2σ)⌋ are sharp.
- The Theorem-U induction is not stronger than this linear certificate (Cor. 2.2 reproduces it exactly).

**Proposition 3.2 (density does not help) [proved].**
- Take the diffuse law y = (1/15, 3/5, 1/3) on uniformly placed sites. It has E K = 19/15 and TB_2(1/5) = −1/25.
- For n ≥ 9m/2 it satisfies ⟨y, f⟩ ≥ 0 for every symmetrised W-product generator: W_½ on ≤ m sites, Q or Q + 4Φ elsewhere.
  Proof: the value is 1/15 + (3/5)e₁/n + (1/3)e₂/C(n,2). The terms in t (the number of Q + 4Φ sites) are ≥ 0 once
  n ≥ 1 + 5m/9, and the rest is ≥ 1/15 − 3m/(10n). The exact scan (`diffuse_dual.py`) gives n ≥ 9 for m = 2, n ≥ 13 for
  m = 3 and n ≥ 18 for m = 4.
- So no EP_m-product certificate proves TB_2(2/5) at n ≥ 9m/2, even for witnesses with E K ≤ L, L ≥ 19/15.
- This holds even with the (BD) reduction, which only bounds E K.

## 4. Induction (Idea 2) and the rank-r constants (Idea 3)

### 4.1 Sign problem [proved]
- In the splitting family (1.2), the coefficient of G(T_i) is −p_i(σ+λ). This is < 0 for every λ ≥ 0, and for every
  separable λ ∈ [0, 4].
- So the click branch needs **sup** G(T_i), and sup G = 1 is attained (the branch of a product C = c_i ⊗ C' with C'
  click-free).
- A lower bound "P'₀ − σP'₁ ≥ −c_r" therefore enters only an *upper* bound on F, and cannot close the induction.
- Choosing λ = −σ < 0 removes the sign, but the main term becomes ⟨W_i ⊗ T_{n−1}⟩. This is TB_2 with one extra W-site,
  of the same type. Iterating it moves towards W^{⊗n}, i.e. EP_n.
- Products close because their two branches coincide. For C = c_i ⊗ C' with p_i ≤ 1/(1+σ),

      F(C) = (1−(1+σ)p_i)F(C') + σp_i·σ²P₂(C') ≥ 0.

- A general proof needs exactly such a **coupling** between the no-click residuals C_y and the click branch T_i, namely
  Σ_y w_y F(C_y) ≥ σp_i F(T_i). This is ⟨W_i ⊗ T'⟩ ≥ 0 again.

### 4.2 Theorem-U mechanism [proved]
- Σ_i p_iG(T_i) = P₁ − 2σP₂. Given TB_2 on n − 1 sites, choosing the best i gives only F ≥ −σ(P₁ − 2σP₂)/n ≥ −σ/(n+1).
- Unrolling the induction loses Σ σ/(k+1), which is logarithmic in n.
- The underlying reason is that inf F → 0 as n → ∞. The products Bern(2/3) ∗ Bin(n−1, 1/3) give F = 0.0277, 0.0176,
  0.0114, … at s = 2/5 [exact]. So there is no margin to absorb the loss.

### 4.3 Constants c_r(σ) := −inf_{rank r} (P₀ − σP₁)
- c_r = σ for r ≥ 3 [proved]: G ≥ −σP₁ ≥ −σ, with equality at C = I₃ ⊗ (click-free).
- c₂(½) = 2/27 [numerical, n = 3, 4, `cr_s05.log`]. It is attained by Bern(2/3) ∗ Bin(2, 1/3) and by diffuse variants with
  the same law.
- c₁(½) ≥ 32/729 ≈ 0.0439, from Bin(6, 1/3). At n ≤ 4 the rank-1 minimum is ≥ 0.
- The rank-6 branch has c₆ = σ, which is the trivial value. As 4.1 shows, it sits on the wrong side anyway.

## 5. Rank one: law-level relaxations fail [exact + numerical]

Setup for C = uv†:
- ‖Tr_J C‖² = ⟨u⊗v, F_J u⊗v⟩. The antisymmetric pattern A has a law w ≥ 0, and given A the click generating function
  factorises as ((2+z)/3)^{n−|A|}((4−z)/3)^{|A|}.
- Relaxation R1: w ≥ 0 together with the click law P_k ≥ 0. Fourier positivity μ̂ ≥ 0 is implied, because
  t_J ∝ P(J ⊆ clicks).

Results:
- At σ = ½, R1 has exactly verified feasible points with TB_2 < 0 (`r1lp3.py`, rational repair):
  - n = 36: TB_2 = −9.6e−7;
  - n = 40: −8.7e−5;
  - n = 50: −1.6e−3.
  - Up to n = 26 the R1 minimum is the product Bin(n, 1/3). Without P_k ≥ 0, negativity starts already at n ≈ 30
    (`r1exact.py`).
- At σ = 1/5 no violation was found up to n = 120. The float LP is unreliable for n ≳ 80.
- **Consequence.** Rank-one TB_2(½), if true, needs the two-copy product structure (as in DDE §3.3 for CS_2). The same
  then holds for rank 2.

## 6. Numerics on TB_2 itself [numerical]

| class | s | n | min TB_2 found | minimiser law |
|---|---|---|---|---|
| full rank 2 (`fulltb.py`, 3 starts) | ½ | 6 | 0.0000 | K ≤ 2, on P₁ + P₂/2 = 2/3 (e.g. (0.285, 0.618, 0.097)) |
| full rank 2 (2 starts) | 0.4 | 6 | 0.017558 | product Bern(2/3) ∗ Bin(5, 1/3), exact value 0.0176 |
| rank 1/2, tensor rank ≤ R of u_a, v_a (`sop.py`) | ½ | 6; 36 | 0.0000 (rank 2), 0.0384 (rank 1); 1.44e−5 | n = 36 lands on the product Bin(36, 1/3) (exact 1.44e−5), not on the R1 violator |
| translation-invariant version | ½ | 10 | 0.0225 | Bin(10, 1/3)-like |
| rank-1 GHZ (exact, `ghz.py`) | ½ | ≤ 40 | ≥ 0.50 | P₀ ≈ ½ |
| products Bern(2/3) ∗ Bin(n−1, 1/3) (exact) | ½ / 0.4 | ≤ 12 | 0.0093–0.027 / 0.0019–0.12 | |

Earlier data (DDE §2.3): 0 at s = ½ and 0.0444 / 0.0277 at s = 0.4 for n = 4, 5. Both are product minimisers.

## 7. What a proof must do
- (i) Contain SC-EP_s (§1.3).
- (ii) Use genuinely n-site, nonlinear input: no block certificate works (§3), not even with (BD).
- (iii) At rank one, use the product structure of u ⊗ v beyond the positivity of w and of the click law (§5).
- (iv) In an induction, couple the no-click residuals to the click branch, i.e. prove ⟨W_i ⊗ T_{n−1}⟩ ≥ 0 for a suitable
  i. This is a "one exempt site" form of TB_2.
  - [conjecture, W-TB] For every rank-2 C there is a site i with F(C) ≥ σ³P(X_i = 1, K = 3).
  - It is stronger than TB_2, but adaptive in i, so it escapes §3.

## 8. Files
- `certlp.py`: block-certificate LP.
- `verify.py`: exact identities of §2.
- `diffuse_dual.py`: §3.2.
- `r1lp.py`, `r1lp2.py`, `r1lp3.py`, `r1exact.py`: rank-one relaxations.
- `ghz.py`.
- `fulltb.py`: full torch optimiser, validated against agentDDE/ddelib.
- `sop.py`: tensor-rank-R ansatz, any n, validated.
- `symtb.py`: Dicke-sector ansatz, validated but slow.
- Logs: `*.log`.
