GOAL: prove (or refute with an exact counterexample) the FOUR-STATE INEQUALITY (O1) below, for every number m of sites and every local dimension d, at t = 2/3 (ideally every t ≤ 1/√2). It is the smallest open instance of the last open case of a proof of NPT bound entanglement in d = 3. Everything listed under PROVED is checked and audited; use it freely.

BACKGROUND (why it matters; all PROVED)
- For C of rank ≤ 2 on (C^3)^{⊗n}: q_n(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖²_F. Proving q_n > 0 for all n proves the qutrit Werner state at α = −2/5 (which is NPT) is undistillable: NPT bound entanglement.
- Reduction chain: q_n > 0 for all rank-2 C follows from a "t-weighted AH" inequality AH_tw for all orthonormal 2-frames U, V on n sites. AH_tw is now PROVED for all n on:
  - frames that factorise across a cut (via a sharp spectator lemma);
  - frames whose spans share a product vector;
  - one-sided products with a one-site core.
- The frames with orthogonal supports at one site c are u_k = |k⟩_c⊗φ_k and v_k = |k⟩_c⊗χ_k (k = 0, 1), with φ_k, χ_k arbitrary unit vectors on the other m = n−1 sites. On these frames AH_tw is EXACTLY (O1). (PROVED: the 4×4 matrix is an X-state, then the Wootters formula.)

NOTATION (m sites, each C^d; two copies of (C^d)^{⊗m})
- F_j swaps site j between the copies. P^s_j = (1+F_j)/2 and P^a_j = (1−F_j)/2. Π_E = ⊗_{j∈E}P^a_j ⊗ ⊗_{j∉E}P^s_j for E ⊆ [m].
- Constants: t = 2/3, λ = 1+2t, κ = (1−t)/t, β = max(2t−1, 0).
- Operators: G = ⊗_j(1 + 2tP^a_j) = ⊗_j((1+t)·1 − tF_j) = Σ_E λ^{|E|}Π_E, and Â = G − 1 ⪰ 0.
- Vectors: p = φ₀⊗χ₁, q = φ₁⊗χ₀, A₀ = φ₀⊗χ₀, A₁ = φ₁⊗χ₁.
- Quantities:
  - Z = ⟨p|G|q⟩;
  - e_kl = ⟨φ_k⊗χ_l|Â|φ_k⊗χ_l⟩ ≥ 0;
  - pattern laws π^U_E = ⟨φ₀φ₁|Π_E|φ₀φ₁⟩ and π^V_E = ⟨χ₀χ₁|Π_E|χ₀χ₁⟩ (each sums to 1 over E).
- Weights: w_E = t^{|E|} if |E| is even, t^{|E|−1} if |E| is odd.
- Budgets: B_t = Σ_E w_E √(π^U_E π^V_E) ≤ 1, and B′_t = Σ_E β^{|E|} √(π^U_E π^V_E) ≤ B_t.

THE TARGET
  (O1)   t·|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ t·B_t + √(e₀₀·e₁₁).
The cross pairing (p | q) must be paid by the budget plus the COMPLEMENTARY energies e₀₀ = e(φ₀,χ₀) and e₁₁ = e(φ₁,χ₁).
- NUMERICAL status: no violation found.
  - Free searches: m ≤ 6 at d = 2, m ≤ 3 at d = 3.
  - Searches with φ's fixed to products: m = 4, 5.
  - Permutation-symmetric qubit quadruples: m up to 24.
  - Tight only at one-site frames and anchored GHZ.
- Stronger conjectures, both NUMERICAL:
  - (Pk): |Z| ≤ B′_t + √(e₀₀e₁₁)/t (m = 2, 3; d = 3 at m = 2).
  - TPA: |Z| ≤ B′_t + √(e₀₀e₁₁) whenever φ₀ and χ₀ are product states (m ≤ 4).

PROVED TOOLS (use freely)
1. Spectator lemma (SLT). For unit φ, χ: κ·e(φ,χ) ≥ 1 − √(s_∅ s′_∅), where s_E = ⟨φφ|Π_E|φφ⟩ and s′ likewise for χ; this holds for all m, d and t ≤ 1/√2 (sharp).
   - Proof: let X = |T| with T ~ ⟨φχ|Π_T|φχ⟩. Then e = Eλ^X − 1, and P(X odd) = (1−|⟨φ|χ⟩|²)/2 ≤ ½ because Σ(−1)^{|T|}Π_T is the global swap. EX = ½Σ_j(1 − Tr ρ_jρ′_j), and √(s_∅s′_∅) ≥ max(P(X=0), √(1−EX)).
   - Then a one-variable lemma: for any law on {0,1,2,…} with P(odd) ≤ ½, κ(Eλ^X − 1) ≥ 1 − max(p₀, √((1−EX)₊)). It uses the linear minorant λ^k − 1 ≥ (λ−1) + (λ²−λ)(k−1) and two concavity checks.
2. Half-spectator case (PROVED). If φ₀ = φ₁ or χ₀ = χ₁, (O1) holds at every t ≤ 1/√2.
   - Key step, the three-state lemma: |⟨χ₀|χ₁⟩| ≤ √(s_∅ν_∅) + κ√(e(φ,χ₀)e(φ,χ₁)), with ν the pattern law of χ₀⊗χ₁.
   - Proof: polarise 4αβΠ_∅(χ₀⊗χ₁) = Π_∅(ψ₊⊗ψ₊) − Π_∅(ψ₋⊗ψ₋), with ψ_± = αχ₀ ± βχ₁ (using Π_∅F = Π_∅). Apply the triangle inequality, then SLT ONCE to (φ, ψ₊), whose energy α²e₀ + β²e₁ + 2αβRe w is exact, then AM–GM in α/β.
3. Anchored case (PROVED). If φ₀ = χ₀ = z is a product (or φ₁ = χ₁ is), then |Z| ≤ B′_t, with no energy needed.
   - In product bases adapted to z, Z = Σ_x d̄_x c_x (−t)^{|x|} and π^U_E = Σ_x|c_x|²2^{−|x|}[E ⊆ supp x].
   - Then Cauchy–Schwarz, and Σ_{E⊆S}β^{|E|}2^{−|S|} = t^{|S|}.
   - Related exact lemma: if P ⪰ 0 is 4×4 with P|00⟩ = 0, then inf_{|det M|=1}⟨vec M|P^Γ|vec M⟩ = −2|P_{01,10}|.
4. Lemma W (wedge Ptolemy, PROVED). For unit a, b, c, f in any Hilbert space,
     |⟨a|b⟩⟨f|c⟩ − ⟨a|c⟩⟨f|b⟩| ≤ ‖a∧b‖‖c∧f‖ + ‖a∧c‖‖b∧f‖,   with ‖x∧y‖ = √(1 − |⟨x|y⟩|²).
   - Proof: v = ⟨a|b⟩c − ⟨a|c⟩b = v₁ + v₂ with v₁ ⊥ c, v₂ ⊥ b, ‖v₁‖ ≤ ‖a∧b‖ and ‖v₂‖ ≤ ‖a∧c‖.
   - At m = 1 this is exactly the pairing transfer: ‖a∧c‖‖b∧f‖ = √(e₀₀e₁₁)/t. It proves (O1) in the stronger form (P1): |Z| ≤ B′_t + √(e₀₀e₁₁).
   - It does NOT lift through any fixed operator (Remark W′: no N ≠ 0 has |⟨y|N|x⟩| ≤ δ‖x∧y‖).
5. Tensor stability (PROVED). Across any product cut Q = Q₁⊗Q₂ (all four states factor): (P1)⊗(P1) ⊆ (P1) and (O1)⊗(P1) ⊆ (O1).
   - It uses e_kk = e¹_kk + e²_kk + e¹_kk·e²_kk, then ε₁ + ε₂ + ε₁ε₂ ≤ √(e₀₀e₁₁), and the weight lemma w_{k₁}β^{k₂} ≤ w_{k₁+k₂}.
   - Hence (P1), and so (O1), holds for ALL-PRODUCT quadruples and for the whole tensor closure 𝒫 of one-site and anchored quadruples.
6. Complementary overlap bound (PROVED). |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ √(π^U_∅π^V_∅) + √(e₀₀e₁₁)/(2t).
   - Feed the ENTANGLED superposition aA₀ + bA₁ into the operator inequality Â ⪰ 2t(1 − Π_∅).
   - Lemma: |⟨A₀|Π_∅|A₁⟩| ≤ √(π^U_∅π^V_∅), via Π_∅ = 2^{−m}Σ_R F_R and Hilbert–Schmidt Cauchy–Schwarz.
   - This gives the κ-form for t ≤ ½ only; for entangled Ψ the odd mass can exceed ½.
7. Pairing-averaged bound (PROVED): |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ B_t + (κ/2)[√(e₀₀e₁₁) + √(e₀₁e₁₀)].

THE OBSTRUCTION (understand this before choosing a method)
- Any argument that feeds PRODUCT superpositions Φ⊗X (Φ ∈ span{φ₀,φ₁}, X ∈ span{χ₀,χ₁}) into SLT produces the energies of ALL FOUR pairings with equal geometric weights. So it can only give the pairing average (tool 7), never the complementary pairing alone.
- SLT/κ handles entanglement but sees one pairing. Ptolemy (tool 4) transfers the pairing but works site by site with energy coefficient 1, and cannot see entanglement. Tool 6 accepts entangled superpositions but loses the κ constant.
- The missing statement must combine BOTH mechanisms inside one entangled block.
- For REAL qubit states the Plücker identity is multilinear. Each sector term t^{|S|}⟨p|L_S|q⟩ then expands into 4-cycle tensor networks φ₀–χ₀–χ₁–φ₁, with complementary bonds on F ⊆ S. For complex states Z is antilinear in φ₀ and χ₁ while the contractions are bilinear, and this expansion breaks.
- F1-W (φ₀ = φ₁ = W_m, χ₀ = χ₁ = |0^m⟩, embedded) is asymptotically tight at t = 1/√2. So any proof must contain the SLT bound, and must fail for t > 1/√2.

ABOUT t = 1 AND WHY ALL-t ARGUMENTS CANNOT WORK
- (O1) fails for t close to 1. This was already implied by the known thresholds:
  - At t = 1, κ = 0 and (O1) reduces to B ≥ 1, which fails on every entangled half-spectator. Example: φ₀ = φ₁ = |00⟩, χ₀ = χ₁ = Φ⁺ gives gap +0.134 at t = 1, −0.0099 at t = 0.9, −0.207 at t = 2/3.
  - Pattern-diagonal budgets fail for t > 0.8229 at n = 3, and for t > 1/√2 as n → ∞ (F1-W).
- The stronger form (P1), with energy coefficient 1, also fails near t = 1 INSIDE the class "φ₀, χ₀ products" (TPA), even though that class excludes half-spectators.
  - Counterexample (m = 2, d = 2, real; c = (cos 1.18, sin 1.18)): φ₀ = |00⟩, χ₀ = c⊗c, φ₁ ∝ (1, −0.36, −0.36, 0.33), χ₁ ∝ (−0.13, 0.05, 0.05, 1).
  - Gap: +3.5e−3 at t = 1, −0.025 at t = 0.99, −0.58 at t = 2/3.
- So the all-t (P1)-type mechanisms (Lemma W, tensor stability, energy–Ptolemy) cannot close (O1). A proof must exploit t < 1, as the κ-mechanism of SLT does (sharp at 1/√2). Test candidates at t = 1 too.
- MORE PROVED CLASSES, all t ≤ 1/√2, any m, d, with χ's arbitrary:
  - (P1) when φ₀ and χ₀ are products and φ₁ or χ₁ is a product across blocks with at most one non-anchored site each.
  - Energy–Ptolemy: t(Σ_y‖f_y∧g_y‖)² ≤ e(f,g).
  - Orthogonal-flip lifting: if (φ′₀, φ′₁) satisfies (Pk) against every V-pair, so does (z₀⊗φ′₀, z₁⊗φ′₁), where z₀ = ⊗a_j and z₁ = ⊗b_j with a_j ⊥ b_j. Hence (O1) holds for φ_k = z_k⊗φ′ with φ′ arbitrary.
- SMALLEST UNCOVERED FAMILY: a product U-pair (φ₀, φ₁ products) with intermediate overlaps 0 < |⟨a_j|b_j⟩| < 1 at two or more sites, and V entangled. It is numerically true for t ≤ 1/√2.
  - The obstruction: Z couples the zero-energy amplitude to singly-energetic ones with weight (1+t)c_js_j, which only the budget can pay.
  - But the budget is bilinear in (χ₀, χ₁) while Z is sesquilinear. The same mismatch breaks complex Plücker: the network's U/V bonds see law(φ̄₀⊗φ₁), not π^U.

REFUTED (exact; do not retry)
- (P1) for general quadruples: all four states equal to a Bell pair (m = 2) gives gap (1−β²)/4 = 2/9.
- Splitting (O1) into overlap + cross energy, i.e. |⟨p|Â|q⟩| ≤ (B_t − √(π^U_∅π^V_∅)) + c·√(e₀₀e₁₁) with c = 1 or 1/(2t). At m = 1 with φ₀ = χ₀ = |0⟩ and φ₁ = χ₁ = |1⟩ the gap is t − ½.
- (O1)⊗(O1) ⊆ (O1) by the tensor argument: the ε₁ε₂ term carries 1/t² where only 1/t is available, and the budgets do not multiply.
- Reducing the three-state lemma to purities, i.e. bounding each κe_k by 1 − √(s_∅s^k_∅) separately (m = 4, gap +0.032). Linear growth of e must be kept.
- Level-by-level, parity, tail and Loewner linear-minorant splits of Σ(λ^{|T|}−1)Q_T. These fail exponentially on GHZ, whose (−2t)^n cancellation runs across levels.
- "Every critical point lies in a proved class": Dicke pairs (D_k, D_l) are exact critical points outside the classes.

SUGGESTED ATTACKS (others welcome)
A. A state-dependent Lemma W. Apply the v = v₁ + v₂ split not per site but to Schmidt decompositions across a cut (or to the whole m-site vectors, with wedges measured by pattern laws). Then induct on m with Theorem-T-type estimates that keep the 1/t energy slack.
B. TPA first. With φ₀ and χ₀ products (different ones), expand φ₁ and χ₁ in product bases adapted to φ₀ and χ₀. Aim for an exact formula like tool 3 plus a one-site Ptolemy correction at each site where φ₀ and χ₀ differ. Then Theorem T enlarges the proved class to everything with product "0-states".
C. Complex Plücker. Prove the real-qubit route rigorously, then handle complex states by realification (C^d → R^{2d}, which doubles sites and must be compatible with Π_E), by phase averaging, or by an antilinear (time-reversal) version of the contraction.
D. An operator inequality on the two-copy space that, unlike SLT, accepts entangled Ψ = aA₀ + bA₁ AND keeps κ: a refinement of Â ⪰ 2t(1−Π_∅) using parity, Σ(−1)^{|T|}Π_T = F_[m], restricted to span{A₀, A₁, p, q}.
E. Go straight for the general case (E), which (O1) is the first instance of: |⟨u₀v₁|Â_n|u₁v₀⟩| ≤ tB_t + √(⟨u₀v₀|Â|u₀v₀⟩⟨u₁v₁|Â|u₁v₁⟩), in every basis.

TEST FAMILIES (every candidate step must pass these at m = 2..5, d = 2, and m = 2, 3, d = 3)
- one-site frames: all states equal to products except at one site;
- anchored GHZ: φ₀ = χ₀ = |0^m⟩, φ₁ = χ₁ = |1^m⟩ (tight);
- F1-W: W_m against |0^m⟩ (tight as m → ∞ at t = 1/√2);
- Bell products (refutes (P1));
- the m = 1 split counterexample;
- W, Dicke, GHZ± in various slots;
- random states, and random states with φ's fixed to products. Random-start searches have MISSED counterexamples before, so also run structured searches.

RULES
- Test every candidate inequality numerically and adversarially BEFORE investing in a proof. Every earlier lemma that looked fine on random samples died on a targeted family.
- Label every claim PROVED / NUMERICAL / CONJECTURE / REFUTED. Give exact counterexamples.
- End with: what is proved for all m (exact statements), and the single remaining gap.
