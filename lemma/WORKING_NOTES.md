# NPT bound entanglement: Werner endpoint, all copies (working notes, started 2026-10-28)

**Target.** Show q_n(C) = sum_{J subset [n]} (-1/2)^{|J|} ||Tr_J C||_F^2 >= 0 for every rank-<=2 C on (C^d)^{(x)n}, for all
n (at least for one d >= 3). Any single d >= 3 suffices for existence of NPT bound entanglement. It also suffices to
prove all-n undistillability at ANY alpha in [-1/2, -1/d), i.e. tensor-stable 2-positivity of Phi_lambda(X) =
Tr(X) I - lambda X for one lambda in (1/d, 1/2].

**Bar set by the user (2026-10-28).**
- Every n.
- Arbitrary Schmidt-rank-2 vectors, including the nonnormal sector.
- An independent agent reconstructs the proof and hunts for counterexamples before any claim.

## Literature status (checked 2026-10-28)
- **n = 2 solved (July 2026):**
  - Song-Chen 2607.23416: Prop 2 decomposition + Lemma 4.
  - Fu-Gao-Park 2607.21367.
  - Fraser-Huber-Pozsgay-Vona 2607.24309: balanced decomposition + crossed polarisation.
  - Bharti-Gajjala-Haug 2607.24479: double-skew Ky Fan inequality.
- **n = 3, Wu-Zou 2608.02647.**
  - Proven cases:
    - PSD C;
    - normal C;
    - nonnormal C if some site has local overlap tau_i <= 2 (Gurvits-Barnum);
    - nonnormal C if ran C or ran C^* contains a product vector (switched Schur complement + complete copositivity).
  - Reduction: the full case is equivalent to the crossed-Gram inequality
    |<u1 (x) v2|R|u2 (x) v1>|^2 <= <u1 v1|R|u1 v1><u2 v2|R|u2 v2> for orthonormal pairs, with R = (x)(I - F_i/2).
- No resolution was found through Oct 2026, from:
  - GitHub issue the-omega-institute/trureturing#13057 (preregistration);
  - the QIQCOP zoo page;
  - Fu-Gao-Park v3 (Oct 5);
  - searches.
- Simon quant-ph/0608250 (2006) claims existence. It has a single version and is not accepted; the 2026 papers treat
  the question as open.

## Observations (ours)
1. **Wu-Zou product-ray and local-support theorems hold for every n.**
   - Product ray: the switched Schur complement factorises site by site, and (x)(Lambda_i - M_i) is completely
     copositive. So any rank-2 C whose range or corange contains a fully product vector has q_n(C) >= 0, for all n.
   - Local support: if some site has tau_i <= 2, Gurvits-Barnum reduces to n-1 copies.
   - MPS view: if EVERY site's local compression is PPT (tau_i <= 2 at every site), then sigma is PPT. This is the
     contraction of PPT local transfer objects by local Bell projections on bonds.
2. **"Good u" property: S(u) <= R**, equivalently Psi_u = Phi^{(x)n} - M_u is completely copositive.
   - n = 1: Psi_u = R_red o Ad_{Q_u} exactly (reduction map on u^perp).
   - n = 2: holds for all u tested.
   - n = 3: holds for random u, but FAILS for some u, e.g. the W state (lambda_max = 1.1177, for d = 2 and d = 3).
     - d = 2: 21% of random u are bad; d = 3: 0/60 random u bad.
     - The lower sandwich -R <= S fails for entangled u already at n = 2.
3. **Hessian at known zeros is PSD (no second-order counterexample).**
   - Zero families tested: P2 (x) product, P2 (x) nilpotent, P2 (x) entangled rank-1, the Wu-Zou C2 type,
     qubit-embedded random zeros, and Kramers pairs P_u + P_{Theta u} (n odd, Theta = (i sigma_y K)^{(x)n}).
   - Kramers pairs give exact zeros for all odd n on qubits.
   - Note: use real^2 + imag^2, not abs()^2, in autograd Hessians. abs is not twice differentiable at 0, which
     produced spurious negative eigenvalues.
4. **Numerics.** The minimum of q/||C||^2 over rank-2 C is 0 (to 1e-16) for:
   - (n, d) = (3, 3), (3, 4), (4, 3);
   - (5, 3), running;
   - (4, 4), (3, 6), (6, 3), queued.

   Minimisers are qubit-embedded (tau_i = 2 at all sites), i.e. trivial zeros.
5. **The PPT (DPS level-1) relaxation is NOT exact even for n = 1** (-0.143 at d = 3). Decomposable certificates fail.
6. **Linear combinations of 1- and 2-copy partial-trace inequalities cannot give n = 3.** The N_empty budget argument:
   one needs >= 3/2 units of ||C||^2 but only 1 is available.
7. **Exact identities.**
   - Even-subset form: H_n = 2^{1-n}(I - rho) + 2^{2-n} sum_{|S| even >= 2} g(S), where
     g(S) = (Lambda^S (x) id_Q)(rho_QS^{T_S}) = [(id_Q (x) Lambda^S)(conj rho_QS)]^{T_Q}.
   - Song-Chen generalised: 2^{n-1} q = sum_{|S|>=2} e(|S|) Tr[Pi_S V P_t V^*]
     + [2 sum_{S even} p_S(w) - 1/2 sum e(|S|) p_S(w) - ||P_{Sym^2 S} w||^2].
     - Here V = E (x) X, w = e1 (x) x2 - e2 (x) x1, P_t is the triplet projector,
       e(m) = (3^m + (-1)^m)/2 - 1, and p_S(w) = ||Pi_S w||^2.
     - At n = 2 this is exactly Song-Chen (Lemma 4 closes it).
     - The naive n = 3 Lemma 4 (||P_Sym2R xi||^2 <= 2||Pi_empty xi||^2) FAILS: ratio 2.12 at d = 3, 3.11 at d = 2.
   - Twirl reduction: 2-block-positivity of W^{(x)n} is equivalent to sum_S (-beta)^{|S|} p_S >= 0 for all
     twirled SN_2 sector distributions p (beta = d/2 - 1).
   - Near-PPT regime alpha just below -1/d: q = sum_S (-eta)^{|S|} w_S with eta = lambda d - 1 small. This suffices
     for existence, but there is no uniform w_empty lower bound, because product C has w_empty -> 0 exponentially.

## More results (2026-10-29)
8. **Large-n / large-d numerics: no counterexample anywhere.**
   - Full Adam searches give min q/||C||^2 ~ 0 (>= -3e-16) at (n, d) = (5, 3), (4, 4), (3, 6), (6, 3), (3, 8), (4, 5),
     (3, 10).
   - TI-MPS filters (`mps_probe.py`), bond dims up to 4, d = 3, 4, n = 10, 20, 40: min >= -1.7e-16.
   - The probe does find negatives below the endpoint (alpha = -0.7).
   - Perron-Frobenius: the Werner transfer map preserves the cone PSD^Gamma, so its dominant eigen-operator is
     Z_*^Gamma with Z_* >= 0. The large-n TI case is equivalent to Z_* being 2-undistillable.
9. **Copy-reduction via LO simulation is IMPOSSIBLE.**
   - Let S1 = cone{ (A (x) B) rho~_G (A (x) B)^dag : any G }; every member is 1-copy 2-undistillable.
   - The would-be induction "rho~_F (x) rho~_d in S1 for all F" would give all n.
   - It FAILS: the double-antisymmetric fraction Tr(X P_aa)/Tr(X) has sup exactly 1/3 over S1 (all G = 1..9 at
     F = d = 3), but equals 0.36 for rho~_3 (x) rho~_3 (`paa_frac.py`, `star_colgen.py`). The separating witness is
     I - 3 P_aa.
   - Hence k+1 copies cannot be LO-simulated by k copies, by the same fraction argument.
10. **The canonical spin-coherent P-function for 2 (x) N compressions sigma_U fails.**
    - It would need Phi^{(x)n}(2xx^* - yy^*) >= 0 for orthonormal x, y.
    - True for n = 1; false for n = 2 (x = |00>, y = |11> gives -1/2).
11. **The rank-free bound q_n(C) >= c(||C||_2^2 - ||C||_1^2/2) is impossible for n = 2**: c >= 1 from rank 3, c <= 1/2
    from rank 1.

12. **d = 4 stabilizer sector.**
    - For C = projector onto a [[2n,1]] code (rank 2, PSD), with sites = qubit pairs:
      q proportional to Q(S) = sum_{g in S} (-1)^{#identity pairs of g}.
    - By MacWilliams, Q = |S| 8^{-n} sum_{h in N(S)} 7^{n - wt(h)} (-1)^{wt(h)}.
    - Local search over codes (`stab_fast.py`): Q >= 0 always. Min 0 for n <= 6 (product-type codes); min found 1088
      for n = 7. No counterexample.
13. **NEW all-n partial theorem (MPS / tree filters with small bonds).**
    - Setup: Alice's filter K_A: C^2 -> (C^d)^{(x)n} and Bob's K_B are MPS in the same site order, qubit at the left
      end. Bond dims at cut k are D_k, D'_k.
    - Hypothesis: for every k, either min(D_k, D'_k) = 1 or D_k D'_k <= 6.
    - Conclusion: the 2-qubit compression of rho~^{(x)n} is PPT, for ALL n.
    - Proof, by downward induction on the cut:
      - The bond operator Y_k = (compression of rho~^{(x)(n-k)} to D_k (x) D'_k)^Gamma. It is PSD because that
        compression is PPT: for min <= 2, PPT is equivalent to all 2x2 sub-compressions being PPT, which is the
        induction hypothesis on fewer sites. Its own partial transpose is a compression of a state, hence PSD.
      - So Y_k is PPT on 2x2 or 2x3, hence separable (Horodecki), i.e. a sum of products.
      - The transfer step E_k^Gamma maps each product bond state to the PT of a 2-dim compression of ONE Werner state,
        which is PSD by the 1-copy theorem.
    - Extends to tree tensor networks. Covers only low-entanglement filters; generic filters have large bonds.


## 2026-10-29 (continued)
14. **MPS theorem v2: separability propagation** (`MPS_THEOREM_DRAFT.md`). One-copy lemma: a local image of rho~ whose
    Alice (or Bob) map has rank <= 2 is SEPARABLE, because (P_12 (x) I) rho~ (P_12 (x) I) = [2-qubit Werner at
    beta = 1/2, which is PPT hence SEP] (+) product.
    - So E_k(SEP) is contained in SEP whenever min(D_{k-1}, D'_{k-1}) <= 2. All-n theorem: if
      min(D_k, D'_k) <= 2 at every cut, then sigma is separable.
    - Equivalent elimination form: nested sets S_m with min(dim supp_{S_m} V_A, dim supp_{S_m} V_B) <= 2.
    - Scope: forces some site with one-party local support <= 2. Generic C is not covered. Sent to the auditor as an
      addendum.
15. **Qubit-sided PPT activation (verified).** A 2 (x) 4 PPT entangled state Z (rank 5, PT rank 5; found as 2 (x) 6
    with Bob marginal rank 4) makes rho~ (x) Z 1-copy distillable at d = 3. After exact PPT repair:
    lambda_min(S^Gamma) / Tr S = -1.0e-2, with well-conditioned filters and the negativity coming from the rank-5 part.
    - Hence the (NA) non-activation route is dead. PPT bond states are not enough; SEP is the right invariant.
16. **SEP-conjecture.** Every Alice-qubit compression of rho~^{(x)n} (Bob uncompressed) is separable. Equivalent forms:
    - Theta^{(x)n} is 2-entanglement-breaking, where Theta(X) = Tr(X) I - X^T / 2;
    - H_n(psi) = sum_S (-1/2)^{|S|} rho_{QS} (x) I is separable (Q | rest) for every pure psi on Q (x) H^{(x)n}.

    It implies the conjecture, and SEP(m) bridges runs of < m thick cuts in the MPS chain.
    - Numerics at n = 2, d = 3 (`sep_test.py`): DPS k = 4 with PPT on B; adversarial search drives tau to the PPT
      boundary.
    - t*_ext = t*_PPT everywhere seen: the extension constraint never binds before PPT. No entanglement found
      (supports SEP(2) weakly).
    - Canonical P-function fails (item 10), so any SEP proof needs higher-harmonic P-functions.
17. **cdf mechanism (Pankowski et al. Prop 1) holds for all n and ANY Schmidt rank.** Suppose that at every site, in some
    U (x) U-bar rotated basis, (<jj| (x) I) psi = 0 for all j outside a set I_i with |I_i| <= 2. Then
    <psi|W^{(x)n}|psi> >= 0, because W acts as I - (|I_i|/2) P_{Omega_I} >= 0 on such psi.
    - For generic rank-2 C at n >= 2 no such basis exists (overdetermined), so this is again a structured family only.
18. **Qi-Gupur-Wu-Guo 2402.18037** ("log N steps"): only a regrouping (2^k copies by repeated pairing) plus N-dependent
    bounds. Nothing new for all n.
19. **Tiles UPB state activates rho~ (d = 3); general A2SEP closure (Claim C) is FALSE.**
    - Define A2SEP = {S : every Alice-qubit compression of S is separable}. 3x3 PPT states are in A2SEP, since their
      2x3 compressions are PPT and hence separable.
    - With S = Tiles bound-entangled state (I - sum of 5 UPB projectors, exactly PPT), min over Alice-qubit compressions
      K: C^2 -> C^3 (x) C^3 of lambda_min(tau^Gamma) / Tr tau = -5.4e-3. All 20 Adam starts agree; numpy re-check
      gives -5.376e-3 (`tiles_activation.py`, `tiles_activation_K.npy`).
    - So rho~ (x) Tiles is 1-copy distillable: PPT bound entanglement activates the endpoint Werner state.
    - Hence "A2SEP closed under (x) rho~" fails; 2-entanglement-breaking is not tensor-stable. An all-n proof via
      separability must use structure specific to Werner-generated states.
    - The alternating-SDP activation search (`activation33.py`) MISSED this, so treat alternating searches as weak
      evidence.
20. **Frame / Schur-product form (exact).** Write Alice's range in a product frame, X = sum_k l_k (x) U_k with U_k
    product vectors and l_k in C^2. Then
    H_n(X) = sum_{kk'} |l_k><l_k'| (x) (x)_i Phi(|u_k^i><u_k'^i|) = V (R_1 o ... o R_n) V^dag,
    a Schur product over the frame index of single-site Werner compressions R_i.
    - Frame rank 2 is contained in the product-ray case.
    - Orthonormal-per-site frames (the GHZ type) are proven for all n: the SR-2 constraint becomes rank(M) <= 2 for an
      effective m x m matrix, and |Tr M|^2 <= 2 ||M||^2 closes it.
    - General frame rank 3 is open.

21. **Few thick sites (all n, rigorous).** Iterate the Wu-Zou Thm 7.2 Gurvits-Barnum step. Thin sites (tau_i <= 2) can
    be removed one at a time, and the tau_j only shrink. So all but <= 2 thin implies q_n >= 0 by the dimension-free
    2-copy theorem. Check: `allcopy/thin_sites_check.py`.
22. **The two-copy proof does not iterate.** The skew Ky Fan max on Alt^{(x)3} is (d-1)/2d (needed 1/4); on
    Alt(C^3)^{(x)4} it is 1/6 (needed 1/8). Check: `allcopy/skew_kyfan.py`.
23. **PSD n = 4 profile LP** (`psd_lp2.py --fid --sub --spec --mob`).
    - Uhlmann fidelity nu_T = ||Tr_T|u><v|||_1^2 is monotone, and nu <= rank * t.
    - With these cuts the LP goes -0.464 -> -0.25, then stalls on a non-convex product-cut artefact.
    - Frank-Wolfe separation: `psd_fw.py`.
24. **Equal-weight PSD identity.** 2^n q(P_V) = sum_j (9^j - 1)(E_{2j} - 3 O_{2j+1}), with E_k the parity weights of
    Sym^2 V and O_k those of u wedge v.
    - n = 3 is Wu-Zou's Plücker inequality.
    - The levelwise inequalities fail at n = 4.
    - The sharp n = 4 inequality is E_2 + 6 E_4 >= 3 O_3, forced by the GHZ pair and tight on beta = B/S1 in [3/4, 1].
    - Files: `allcopy/levelwise_plucker.py`, `sharp4*.py`.
25. **Four-copy PSD theorem (conditional, rigorous).**
    - Identities: a2 = B/4, a4 = (S1 - B)/8, and 3p3 - p2 - 6p4 = (3 sum t3 - sum t2)/4.
    - Cutwise Wu-Zou over the six pairs gives 3 sum t3 - sum t2 <= 2 sqrt(B B'). Hence q_4 >= 0 if
      4 B B' <= (5 S1 - 4B)(5 S1' - 4B').
    - Files: `allcopy/n4_*`.
    - At beta = 1 the cutwise bound overshoots by 2.
      - A "joint cut lemma" is false: a single bipartition can saturate both sides.
      - The global bound sqrt(B B') is false: ratio 2 at beta = 3/4.
26. **n = 5 obstruction.** The cutwise (levels 3, 4) estimates leave a positive p_5 remainder for every weight. So n = 5
    needs control of the fully antisymmetric part of u wedge v through multi-cut estimates.
27. **Dead.**
    - Lee-Yang disk |z+1| < 2: roots appear inside at n = 2.
    - Compression to top-2 local supports is not q-monotone.
    - "Joint cut lemma".
    - Global sqrt(B B').
    - Interpolation sqrt(B B') + 3 sqrt((S1 - B)(S1' - B')): ratio 1.33 at beta = (1, 3/4), `allcopy/interp_test.py`.
      The sharp product form 4 sqrt(A A'), A = a2 + 6 a4, is the right shape.
    - Basis choice for equal weight. q(P_V) depends only on V, so a good basis would suffice. But random planes have
      every vector at beta ~ 1, and the worst plane's best basis still violates the condition by +5.0
      (`allcopy/basis_choice_test.py`).
    - Two-regime LP (`psd_lp2.py --regime c`). The chain fails only if both beta > 5/8. Adding B >= c S1 for both
      (c = 5/8, 3/4, 5/6) leaves the LP at -0.25, at the same product-cut artefact (site pure for u and v,
      t_2 t_013 != 0).
      - Product-across-a-site configurations are in fact fine: they reduce exactly to Wu-Zou's n = 3 normal sector.
        For <a|b> = 0, q_4 = q_3(lam P_u' - mu P_v')/2; for <u'|v'> = 0, use |m_3| <= sqrt(q_3 q_3').
      - So a branch-and-bound proof would need near-product continuity estimates. Not attempted.
28. **Level 1 is a pairwise conditional linear MI, i.e. a sum of partial state inversions (29 Oct, morning).**
    - S_n(C) = 4 L_1 = sum_{i<j} <C, R_i R_j C>, with R_i = id - Tr_i(.) (x) I_i = -Red_i, where Red is the reduction map.
      For a state this is sum_{i<j} I_L(i:j | rest), and via the qubit purification it is sum_{i<j} I_L(i:j | Q).
    - Red = Phi o T with Phi(Y) = Tr(Y) I - Y^T completely positive (Choi matrix I - F = 2 P^a). So
      R_i R_j = (Phi_i (x) Phi_j) o T_{ij}: a partial state inversion on the pair. For qubits Red(X) = Y X^T Y and
      S_n = sum_{pairs} Tr[rho theta_ij(rho)]. This is exactly the Wyderka-Guehne map M (their Thm 8, n = 3 qubits,
      all ranks; proved by SDP). Our level 1 is its n-site version.
    - ANOVA form: S_n = sum_K ||C_K||^2 sigma(|K|), sigma(k) = ((dk - (d-1)n)^2 - k - (d-1)^2 (n-k))/2.
      n = 4, d = 3 gives 24 A0 + 6 A1 - 3 A2 - 3 A3 + 6 A4 >= 0. For qubits, n = 3 is WG Thm 8 and n = 4 reads
      A2 <= 3(A0 + A4).
29. **Product (block-positivity) form of the whole problem.** For C = A B^* (A, B : C^2 -> H) put x = sum_k |k> a_k,
    y = sum_k |k> b_k in C^2 (x) H. Then q_n(C) = <x (x) y| F_2 (x) rho~^{(x)n} |x (x) y>, and
    L_m(C) = <x (x) y| F_2 (x) C(N_a, 2m) |x (x) y>. So the conjecture is: F_2 (x) rho~^{(x)n} is block-positive across
    (C^2 H) | (C^2 H) for all n (PSD sector: x = y). Also rho~ = I/2 + P^a.
30. **Convex certificates tested (all fail even where the inequality is known).**
    - Twirled PPT (two copies of the qubit purification, U(2) x U(d)^n twirl, PPT across the copy cut;
      `allcopy/twirl_ppt_lp.py`): objective L_1 gives -0.107 (n = 3, d = 2), -0.263 (n = 3, d = 3),
      -0.333 (n = 4, 5, d = 3). Objective q certifies at d = 2 only (where it is trivial).
    - Level-3 symmetric extension in (x)_sites C[S_3] (`allcopy/level3_cert.py`; d-independent for d >= 3, the rank-2
      constraint enters as "no global sign component"): min eigenvalue -1.0 at n = 3, -1.17 at n = 4, -3.2 at n = 5.
    - So no low-level SOS / DPS certificate exists. Wu-Zou's n = 3 proof is non-polynomial (nuclear norms), and an
      n = 4 proof will need the same kind of input.
31. **Nonnormal sector: the levels do not split.** At n = 3, L_1(C) reaches -1/4 ||C||^2 for nonnormal rank-2 C (with
    Tr C = 0 and equal singular values), so 8 q_3 = [2||C||^2 - |Tr C|^2] + 8 L_1 is tight and the 1-copy slack is
    essential (`allcopy/nonnormal_levels.py`, `allcopy/nonnormal_n3_structure.py`). Minimisers of q_3 are partial
    isometries with a qubit-embedded (tau = 2) site; a soft penalty could not push all three sites thick.
    - Consequence: the PSD four-copy sector with one thin site does NOT reduce to the PSD three-copy theorem. The
      Gurvits-Barnum decomposition of I - P_Omega on a 2-dim support only has terms |a><a| (x) |b-bar><b-bar| with
      a perp b, so the contracted operators <a|C|b> are nonnormal. Wu-Zou's open nonnormal n = 3 case (all tau_i > 2,
      no product ray) is therefore the bottleneck for both "n = 3 complete" and "n = 4 PSD with a thin site".
    - Per-pairing split at n = 4: one pairing term I(i:j|kl) + I(k:l|ij) reaches -1/3 (`allcopy/pairing_split_test.py`).
32. **Qubit-site identity (exact, checked to 10 digits; `allcopy/qubit_site_identity.py`).**
    - Setup: Psi = |0>_s x + |1>_s y, where site s is a qubit (or a 2-dim joint local support), and C~ = Tr_Q |Psi><Psi|.
    - Basis form: q_{m+1}(C~) = 2 q_m(Tr_Q|x><y|) + (1/2) q_m(Tr_Q|x><x| - Tr_Q|y><y|).
    - Twirl form: q_{m+1}(C~) = 3 E_U q_m(<u0|C~|u1>), with u0 perp u1 Haar-random.
    - So nonnormal m-copy implies PSD (m+1)-copy with a qubit site, but not conversely.
    - Converse via a GL(2) gauge on (x, y) fails. For random C, min_G q_3(X_G - Y_G)/||.||^2 is about +0.5
      (`allcopy/gauge_reduction_test.py`).
33. **Fraser-Huber-Pozsgay-Vona's two-copy method does not lift to n = 3 directly.**
    - Their method: balanced decomposition with equal Gram matrices, then a crossing identity, Cauchy-Schwarz, and a
      rank-one bound.
    - The crossing identity <a e|F_S|c b> = <e a|F_{S^c}|c b> needs a complement-symmetric PSD form. For n = 3, writing
      q_3 = alpha ||C||^2 + beta |Tr C|^2 - ||Phi(C)||^2 + (PSD) with Phi complement-symmetric forces c_1 = 5 c_2 - 4 c_3
      on the ANOVA coefficients. This is solvable, but then the rank-one constant of Phi is about alpha, whereas the
      method needs alpha/2. Product rank-one operators put 12/27 of their weight on two-body components.

34. **Filtered-Werner cone induction: false (29 Oct, `allcopy/werner_cone_test.py`, `allcopy/werner_cone_opt.py`).**
    - Idea: K = cone{(A (x) B) rho~_{D'} (A (x) B)^*} + SEP. Every element of K, and (by the dimension-free two-copy
      theorem) every element of K (x) K, is one-copy undistillable. If rho~_D (x) rho~_d were in K for all D, d, induction
      would give rho~^{(x)n} in K for every n, i.e. the full conjecture.
    - After the local twirl, membership is a question about four sector weights (ss, sa, as, aa). rho~_3 (x) rho~_3 has
      aa-weight 0.36. Optimising over filters (D' <= 4) and product states gives aa-weight at most 1/3 (attained by
      x = y maximally entangled). In the direction aa - ss the target exceeds the generators by 0.10, so rho~^{(x)2} is
      not in K.
    - This is the same 1/3 versus 0.36 double-antisymmetric obstruction as dead route 3 (LO simulation of k+1 copies
      by k). Any self-similar cone that is two-copy compatible must already contain rho~^{(x)2}, which brings back the
      original problem.

35. **Hermitian-part reformulation: the strengthening is false (`allcopy/signature_test.py`).**
    - Identity (any C): q(C) = q(H) + q(K), with H = (C + C^*)/2 and K = (C - C^*)/(2i) (Wu-Zou Cor 6.2 trick). With
      C_theta = e^{i theta} C this gives q(C) = 2 E_theta q(H_theta).
    - For rank-2 C, H has signature <= (2,2). But "q_n(H) >= 0 for all signature-(2,2) Hermitian H" fails already at
      n = 2: -1/2 for signature (2,2) and -1/4 for (2,1). It holds at n = 1.
    - So the phase-averaged pairing of H and K is essential; Hermitian pieces cannot be treated separately.

36. **Indefinite Hermitian sector, C = lam P_u - mu P_v (`allcopy/indefinite_levels_test.py`).**
    - L_1 reaches -1/4 (lam^2 + mu^2) at n = 3 and n = 4, and L_2 reaches -1/12 at n = 4.
    - The one-copy term is (lam + mu)^2 here, and at n = 3 the sharp requirement is exactly L_1 >= -(lam + mu)^2/8
      (Costa Rico's opposite-sign theorem; tight at lam = mu).
    - So only the PSD sector separates level by level. Every other sector (indefinite, normal, nonnormal) needs the
      one-copy slack together with the levels.

37. **Symmetric sector (range and corange in Sym^n(C^d)): exact representation-theoretic form (29 Oct).**
    - Multipole form (`allcopy/sym_multipole_spectrum.py`). On L(Sym^n(C^d)), q_n is SU(d)-equivariant, so
      q = sum_{k=0}^n f_n(k) ||C_k||^2 over multipole sectors k. Partial traces of symmetric operators are particle
      loss: Tr_1 C = (1/n) sum_a a_a C a_a^*.
      - f_n(n) = 1 and f_n(n-1) = -(d-2)/(2n) (checked for d = 3, 4).
      - Signs alternate in n - k for d >= 3.
      - For d = 2 the odd steps vanish exactly and the even steps are positive (f_n(n-2) = 1/(2n)).
      - For d = 3, f_n(n-2) = 1/(2(n-1)) and f_n(n-3) = -3/(4 n (n-2)).
    - Two-row form (`allcopy/sym_two_row_check.py`, checked n = 2, 3 and d = 2, 3, 4).
      - The compression of rho~^{(x)n} to Sym^n (x) Sym^n is sum_m r_n(m) Pi_m over the U(d)-isotypic components
        (2n-m, m), m = 0..n.
      - The weights r_n(m) do NOT depend on d: r_2 = (1/4, 3/4, 7/4), r_3 = (1/8, 3/8, 23/24, 15/8).
      - Hence q(C) = sum_m (-1)^m r_n(m) Tr[(C (x) C^*) Pi_m]. For PSD C, u (x) u lies in the even-m components and
        u wedge v in the odd-m components.
      - At d = 2 the form is >= 0 for every C (the endpoint is PPT there). At d >= 3 only the irreps grow. So the
        symmetric-sector conjecture is a pure U(d) statement: "rank 2 behaves like d = 2". Its zeros are exactly the
        qubit-embedded configurations seen numerically.

38. **Slice identity (exact; checked by Monte Carlo, `allcopy/slice_identity_check.py`).**
    - q_n(C) = (d^2-1) E_{a perp b} q_{n-1}(<a|C|b>_i) - ((d-2)/(2d)) q_{n-1}(Tr_i C), with every slice of rank <= 2.
    - Equivalently q_n(C) = (3d(d-1)/2) E_{a perp b} q_{n-1}(<a|C|b>) - (d(d-2)/2) E_phi q_{n-1}(<phi|C|phi>).
    - At n = 3 it gives a rigorous criterion: q_3(C) >= 0 if q_2(Tr_i C) <= 0 at some site i.
    - The criterion is useless in practice: it holds for 0 of 400 random nonnormal C, where min_i q_2(Tr_i C) lies in
      [0.13, 0.27]. Dead as a covering tool; kept as an identity.

39. **Literature: three copies settled at d = 3, 4 by computer (found 29 Oct 07:15).**
    - Sources: anonymous certificate (d = 3, Zenodo 23134454); Liu (d = 4); MacCormack-Bao (PSI): sharp curve, Lean at
      d = 3, alpha <= 37/80 in all d. Clones in lit/psi_batch_clone, lit/up_d3_clone, lit/up_d4_clone.
    - Their method is a four-replica moment SDP with PPT words and a coupled block, in the Brauer algebras. So the
      "convex certificates fail" of item 30 holds only for the low levels tested there.
    - Upgrade (rigorous given the three-copy theorem):
      - at d in {3, 4}, at most three thick sites implies q_n >= 0;
      - four copies hold whenever one site is thin.
      - Checked: `allcopy/four_copy_thin_check.py`.
    - New frontier: four copies at d = 3 with full local supports at all sites.

40. **Four-copy sharp curve (numerical) and the monogamy LP (29 Oct, 08:00-08:45).**
    - Sharp curve, four copies (`allcopy/sharp_curve_n4.py`): min q_alpha over unit rank-2 C at n = 4, d = 3 equals
      (1-2a)(1-a)^3 at a = 0.3, 0.4, 0.45 (gaps 0, 2e-12, 2e-6). Conjecture: min q_alpha^{(n)} = (1-2a)(1-a)^{n-1} for
      every n, with product minimisers. The naive four-copy continuation identity (endpoint + one-site + cut forms)
      needs a negative multiplier, (8/3) a (4a^2 - 1).
    - PSI App. B Step 1 (anticommuting Pauli families on the purifying qubit, ||M||^2 <= (||M||_1^2 + (Tr M)^2)/2,
      Latin-square count) gives a 10-line proof of q_3(P) >= (lam-mu)^2/8, i.e. Wu-Zou's sharp PSD n = 3 inequality.
    - Monogamy LP (`allcopy/monogamy_lp.py`, `allcopy/inspect_mono.py`). Variables: purity profile of the purification
      plus Bloch-marginal trace/HS norms. Constraints:
      - Pauli completeness;
      - Hermitian norm and rank bounds;
      - all anticommuting families;
      - partial-trace monotonicity;
      - five-party Tsallis-2 subadditivity;
      - Rains parity non-negativity and twirled PPT;
      - per-nu Schmidt duality of the conditional vectors;
      - conditional pure-state profiles (duality, rank, subadditivity, shadow).
    - Results:
      - n = 2, 3: certified (min exactly 0 for q and for S_n), so the code is validated.
      - n = 4: min q_4 = -1/16 and min S_4 = -1/2 at r = 0, unchanged by the last three constraint families.
      - The optimum saturates every Latin family with an X-heavy profile (||M_1^(S)||_1^2 = 2/3 for all S, 1/6 for
        nu = 2, 3).
      - Obstruction: four sites but only three anticommuting Paulis, so no four-site Latin square exists. A four-copy
        proof along these lines needs operator-valued, multi-site monogamy.

41. **Copy-number amplification theorem (29 Oct; independently audited PASS; `COPY_AMPLIFICATION_NOTE.md`).**
    - General form (Theorem 2 of the note): A separable, B m-copy undistillable, A + vB separable  =>  A + uB is
      n-copy undistillable for u <= (n/(n-m)) v, for every n >= m.
    - Proof: absorb the separable factors into the filters; the polynomial lemma says (1+tw)^n lies in
      cone{w^e (1+w)^c : e <= m} iff t <= n/(n-m).
      - Sufficiency: Taylor remainder, then moments M_j(y_j) with the IBP recursion
        (k+m+j) M_j = (j-1) y_j [M_{j-1} + (1-y_j) M_{j-2}].
      - Necessity: the functional [w^{n-1}] - (n-m)[w^n].
    - Werner form: kappa = (1-alpha)/(1+alpha) interpolates linearly in m/n between the input and the PPT value
      (d-1)/(d+1).
    - Results: qutrit four copies alpha <= 5/11, n copies (n+1)/(3n-1); every d, from two copies, four copies
      (d+4)/(5d+2); from PSI 37/80, (117n + 111d - 240)/(117nd - 111d + 240).
    - Optimal among decompositions into products. A crude endpoint lower bound on q_4 to admit E^{(x)4} terms gains
      only ~1e-5 in the window: only O^{(x)4} has a positive margin, and every E- or S-containing product has margin 0.

42. **Per-pair mutual-information bound: false (`allcopy/pairwise_IL_test.py`).**
    - P1: f(X_ij) <= sqrt(I_L(i:j)(u) I_L(i:j)(v)), with X_ij = Tr_rest|u><v|.
    - Fails at n = 4, d = 2: f = 0.5 while I_L(0:1) = 0 for one of u, v.
    - So no per-pair splitting of the four-copy PSD inequality works with either e_ij (stalls at beta = 3/4) or
      I_L (false).

43. **Low-degree lift certificates for the PSD level-1 inequality fail even where it is a theorem**
    (`allcopy/psd_lift_cert.py`, `allcopy/psd_ppt_lift_sdp.py`).
    - Setting: Tr(C)^j L_1(C) = Tr[C^{(x)k} Sym(Y (x) M)], with Y = F e_2(P^a). Rank <= 2 kills global S_k components
      with >= 3 rows.
    - k = 3, no PPT words: min eigenvalue -1 at n = 3.
    - k = 4 with multipliers a (Tr C)^2 + b Tr C^2: still -1 or worse at n = 3 for all (a, b) tried.
    - k = 3 with PPT words (Gamma_c Z_c >= 0, SDP in C[S_3]^{(x)3}, d = 3): best margin -0.2318, independent of the
      trace bound (1e2 vs 1e4).
    - Conclusion: Wu-Zou's n = 3 PSD inequality has no degree-3 PPT certificate. Degree >= 4 with PPT words is needed
      (PSI-type), and at n = 4 that means about 3e5-dimensional algebras without symmetry reduction. Not attempted.

44. **Literature re-check (29 Oct ~09:15): nothing new.**
    - Sources searched: web (extended), the GitHub API repo search, and the arXiv API (abstract searches for
      Werner + distillab* and for "NPT bound entanglement").
    - Liu's d4 repo was re-committed on 28 Oct, with the same three-copy content.
    - Omega Institute preregistration issue #13057 (three copies, open, no result).
    - Tomar's preprint was still not found. No four-copy or all-copy claims anywhere.

45. **Budget form of copy amplification (29 Oct ~09:35; `allcopy/pipage_constructor.py`, `allcopy/hetero_cone_lp.py`).**
    - Cone lemma: prod_i (s_i + z_i) lies in cone{z^E (1+z)^C : |E| <= m} iff sum_i (1 - s_i)_+ <= m.
      - Necessity uses weighted top-two coefficients.
      - Sufficiency is pipage rounding on the face sum(1-s) = m. Along e_i - e_j the product is quadratic with
        leading coefficient -Psi, so an interior point is a convex combination of the segment endpoints plus a
        positive multiple of Psi, the (n-2)-site product, which lies in the cone by induction.
    - Theorem: A separable, B m-copy undistillable, A + vB separable  =>  (x)(A + u_i B) undistillable if
      sum (1 - v/u_i)_+ <= m.
    - Werner budget: beta_i = (kappa_PPT - kappa_i)_+/(kappa_PPT - kappa_0), sum beta_i <= m.
    - Identical copies recover alpha_n. The constructive proof was checked exactly on 800 random instances.
    - Failed side-tests the same morning:
      - per-site sandwich -Gamma_tau(A) <= Gamma_tau(B) <= Gamma_tau(A) (it would give all n at once): fails for
        d >= 3 at every tau, though it holds at d = 2, tau = {0,2} (`allcopy/per_site_sandwich.py`);
      - symmetric-sector multipole LP with the bounds ||Tr_J C||^2 <= 2||C||^2: fails from n = 2 (-1/4)
        (`allcopy/sym_multipole_lp.py`).
    - Frames certificate (`allcopy/frames_core.py`, `frames_sdp.py`): K = A^{(x)n} - B^{(x)n} validated against
      det H. The n = 1 certificate exists (eps* = -3e-8). n = 2 was running. n >= 3 needs symmetry reduction beyond
      what was feasible today.

46. **Thickness margin, four qutrit copies (numerical evidence; `allcopy/thick_margin_probe.py`,
    `thick_margin_sweep.log`).**
    - Setup: minimise q_4/||C||^2 at the endpoint over rank-2 C, subject to every site's local reduced operators
      (range and corange, normalised) having smallest eigenvalue >= delta. Penalty method, 4 starts x 1500 steps.
    - Results:

      | delta | min q_4/||C||^2 |
      |---|---|
      | 0.3 | +0.195 |
      | 0.2 | +0.066 |
      | 0.1 | +0.028 |
      | 0.05 | +0.0138 |
      | 0.02 | +0.0053 |
      | 0.005 | +0.0013 |

    - The margin is roughly linear in delta for small delta, about 0.27 delta. So robustly thick filters keep a strict
      positive margin, and the zero set (sharp-curve minimisers P_2 (x) rank-1) is approached only through thin
      configurations.
    - This supports a "minimisers are thin" principle. It is evidence, not proof: a rigorous version would need a
      Lojasiewicz-type growth bound near the zero set.

47. **Self-similar SEP cone below the endpoint (29 Oct ~10:10; `allcopy/selfsimilar_cone_cg.py`, log
    `allcopy/selfsimilar_scan.log`).**
    - **Why it matters.** Put K_beta = cone{(A (x) B) rho_beta^{(G)} (A (x) B)^* : G <= 3} + SEP. Every element is
      one-copy undistillable for beta <= 1/2.
      - K_beta is closed under separable maps.
      - If rho_beta^{(3)} (x) rho_beta^{(3)} lies in K_beta, then K_beta (x) K_beta lies in K_beta, because products
        of cores of dimension <= 3 are compressions of rho_beta^{(3)} (x) rho_beta^{(3)}.
      - Induction then puts rho_beta^{(x)2^k} in K_beta for every k. For any beta in (1/3, 1/2] that would be
        ALL-COPY undistillability, i.e. NPT bound entanglement.
      - At beta = 1/2 this fails (dead route 3 and item 34: aa-weight 0.36 versus 1/3). Below the endpoint it was
        untested.
    - **Test.** Exact reduction to the twirled 4-sector profile hull (ss, sa, as, aa), then LP column generation with
      a nonconvex filter oracle. Cores have dimension 2..4 (a superset of the needed <= 3); separable product states are
      included.
    - **Result (gap > 0 means NOT in the hull).**

      | beta | gap |
      |---|---|
      | 0.50 | +0.117 |
      | 0.45 | +0.076 |
      | 0.40 | +0.041 |
      | 0.37 | +0.040 |
      | 0.35 | +0.019 |
      | 0.34 | +0.0075 |
      | 0.335 | +0.0019 |

      The gap scales like 1.1 (beta - 1/3) and closes only at the PPT boundary. In the separating directions the best
      generator is a separable state (value
      -1/3); filtered same-beta cores never beat it.
    - **Conclusion.** Dead at d = 3, with the usual caveat that this is numerical (nonconvex oracle, 3 starts x 300
      steps). It is the same budget principle again: one core cannot supply the per-site negativity of two copies.

48. **Pair simulation by one 9-dimensional endpoint core (29 Oct ~10:20; `allcopy/pair_sim_cg.py`,
    `pair_sim_fine.log`, `pair_sim_scan.log`).**
    - **Question.** Is rho_beta (x) rho_beta (two qutrit sites) in cone{filtered E_9} + SEP? If so, four qutrit copies
      at beta are undistillable from the TWO-copy theorem at d = 9 (human proofs): products of two pair-images are
      images of E_9 (x) E_9.
    - **Baseline.** The budget theorem (m = 1, n = 2) already gives membership up to 7/17 = 0.41176, since an endpoint
      at one site with a separable partner is such an image.
    - **Result.** In the hull at 0.4118 and 0.415; not in the hull at 0.42 (+0.005), 0.43 (+0.018) and 0.44 (+0.032).
      So beta*_pair lies in (0.415, 0.42). Spreading one core beats product decompositions, but only by about 0.004.
    - **Upper bound.** The aa-cap would allow up to 0.464, and 5/11 = 0.4545 is NOT beatable this way.
    - An exact certificate at beta = 83/200 is being extracted (`allcopy/pair_sim_extract.py`).

49. **Degree-4 frames certificate: fails already at TWO copies (29 Oct ~11:30; `allcopy/frames_admm2.py`,
    `allcopy/frames_face_ipm.py`, `allcopy/frames_upper_bound.py`).**
    - The frames SDP (K - eps A^{(x)n} = sum_tau Gamma_tau(PSD) + orthogonality ideal, 4 replicas per site) has no
      Slater point: the ideal forces every feasible moment functional into a face of the PSD cones. That is why SCS
      reported eps* = -6.6e-5 at n = 2 ("optimal" at tolerance 1e-5) and why a first ADMM drifted slowly.
    - Fix:
      - Hilbert-Schmidt-normalised coordinates, in which every Gamma_tau map is an orthogonal 23 x 23 matrix (checked).
      - Facial reduction using L0 = average of point evaluations at 300 random frames. The forced kernel equals the
        ideal: rank 123 of 529 at n = 2.
      - Restriction to transpose-symmetric functionals.
    - Result: Clarabel (interior point) solves the reduced problem to 1e-9 accuracy:
      - n = 1: eps* = 1.5e-9, i.e. 0.
      - **n = 2: eps* = -2.998e-3.**
    - Rigorous (floating-point level) confirmation. The IPM moment functional, mixed with t = 1.6e-6 of L0, is exactly
      feasible:
      - ideal residual 2e-16; face eigenvalues >= +9.6e-10;
      - full blocks >= -8e-17, i.e. the exact kernel;
      - <k, L> = -2.997e-3 < 0.
    - **So no certificate of this degree exists even at n = 2, where the theorem is true.** The frames route would need
      higher-degree (extended) certificates; scaling to n = 4 is out of reach. The roadmap in STATUS section 4 is
      corrected accordingly.

50. **Symmetric sector: contraction generators do not suffice (29 Oct ~11:50; `allcopy/sym_gen_lp.py`).**
    - Question: on L(Sym^n(C^3)), is q_n a nonnegative combination of rank-2-safe pieces plus a PSD remainder? The
      pieces are q_1 and q_2 applied to coherent contractions <e_i a^{n-1}|C|e_j b^{n-1}> and
      <e_i e_j a^{n-2}|C|e_k e_l b^{n-2}>, and the PSD remainder is multipole-diagonal.
    - Exact multipole weights after the SU(3) twirl; LP over |<a|b>| = cos(theta), 13 angles.
    - n = 2: margin 0. The two-copy contraction at theta = 0 is q_2 itself.
    - n = 3, 4, 5, 6: margins -0.125, -0.111, -0.094, -0.080. Infeasible.
    - Reason: the multipole weights f_n(k) alternate in sign at every order k, e.g.
      f_3 = (-1/4, 1/4, -1/6, 1). A single contracted one- or two-copy form cannot produce that pattern.
    - Same obstruction as the self-similar cone (item 47): fewer-copy theorems applied to contractions cannot carry
      n copies' sign structure. A symmetric-sector proof needs a genuinely n-site ingredient.

51. **Symmetric sector = a positive mixture of post-selected beam splitters (exact for n <= 12;
    `allcopy/sym_bs_mixture.py`, `allcopy/sym_bs_moments.py`).**
    - Picture: Sym^n(C^d) (x) Sym^n(C^d) is the weight-0 space of two "species" a, b of bosons, with d modes each.
      The species su(2) commutes with U(d). Let BS(phi) be the mode-wise beam splitter a -> c a + s b, b -> -s a + c b,
      and Rot_n(t) = P_{n,n} BS(phi) P_{n,n} its post-selection on n photons per output, with t = cos 2phi.
    - Exact expansion (permutation count C(n,j)^2 (n!)^2 / (2n)!):
      Rot_n(t) = sum_j C(n,j)^2 c^{2(n-j)} (-s^2)^j P F_[j] P, while P rho~^{(x)n} P = sum_j C(n,j) (-1/2)^j P F_[j] P.
    - Hence P rho~^{(x)n} P = int_{-1}^{1} mu_n(t) Rot_n(t) dt, where mu_n is the unique degree-n polynomial with
      int nu B_{j,n} dx = 2^{-j}, nu(x) = 2 mu_n(1 - 2x), x = s^2, B_{j,n} the Bernstein basis.
      - Equivalently E_nu[x^k] = sum_{j=k}^{n} 2^{-j} C(j,k) / C(n,k).
      - The Legendre form is mu_n = sum_J r_n(n-J) (2J+1)/2 P_J(t). It agrees with the d-independent two-row
        weights r_n(m).
    - **mu_n >= 0 on [-1, 1] for every n <= 12 (exact rational polynomials).**
      - n = 1: (3/4)(1+t). n = 2: (3/16)(5t^2 + 6t + 3). n = 3: (5/32)(1+t)(7t^2 + 2t + 3).
        n = 4: (5/256)(63t^4 + 84t^3 + 42t^2 + 36t + 23).
      - Odd n: a simple root at t = -1, the pure species swap, which is where the qubit-embedded zeros live.
        Even n: mu_n(-1) = (n+1)/2^{n+1}.
      - For large n the density concentrates at small mixing angles (mean of x about 2/n).
    - So the symmetric-sector endpoint operator is a positive mixture of Hong-Ou-Mandel-type post-selected beam
      splitters. The conjecture there becomes: for any u0, u1, w0, w1 in Sym^n(C^d), the 2 x 2 matrix
      int mu_n(t) <u_j (x) w_i|Rot_n(t)|u_i (x) w_j> dt is PSD.
      - At n = 1 this gives a two-line proof: G(t) = c^2 (Gram_u^T o Gram_w) - s^2 |z><z| with z_i = <w_i|u_i>.
        Integrating gives Gram o Gram - (1/2)|z><z|, which is PSD for rank 2 because sum_i |z_i|^2/||w_i||^2 <= 2.
      - For n >= 2 no per-angle argument is known: Rot_n(t) has negative diagonal values for large angles.
    - **Upgrade (all n, proven): an explicit positive density.** Only the n+1 Bernstein moments matter, so any density
      with int nu B_{j,n} = 2^{-j} works. nu(x) = 2(n+1)/(1+x)^{n+2} on [0, 1] has exactly these moments.
      - Proof: substitute x = u/(2-u). Then nu(x) dx (1 - x(1-y))^n = (n+1)(1 - u(1 - y/2))^n du, which integrates to
        sum_{j<=n} (y/2)^j.
      - Hence, for every n and d: P (I - F/2)^{(x)n} P = int_0^1 2(n+1)/(1+x)^{n+2} Rot_n(x) dx, with x = sin^2 phi
        the reflectivity.
      - Checks: symbolic moments for n <= 15 (`allcopy/sym_bs_density_check.py`). The C(n,j)^2 expansion and the full
        mixture identity were checked against actual bosonic beam splitters, built by polynomial substitution, for
        d = 2, 3 and n <= 4, to 8e-16 (`allcopy/sym_bs_rot_check.py`).
      - n = 1: I - F/2 = int_0^1 4/(1+x)^3 [(1-x) I - x F] dx.
    - Status: an exact reformulation of the symmetric sector as Hong-Ou-Mandel-type post-selected interference with
      a positive mixing density. It is not a proof: per-angle positivity fails (already at n = 1 for x > 1/3).

52. **Joint core simulations of four qutrit copies (29 Oct ~11:20; `allcopy/two_core_4site_cg.py`,
    `allcopy/three_core_4site_cg.py`, `allcopy/three_core_extract.py`).**
    - Setup: rho_beta^{(x)4} in the hull of twirled, site-symmetrised images (A (x) B) core (A (x) B)^T with joint
      (non-product) filters.
      - Profiles are the 16 parity-sector weights, aggregated to P_k = weight on k antisymmetric sites.
      - They are computed as 4-tensor ring contractions and checked against dense brute force to 1.5e-16 and
        2.7e-16.
    - **Two 9-dimensional endpoint cores (input: human two-copy theorem at d = 9).**
      - Products of the 83/200 pair generators reproduce 83/200 (gap 0).
      - Joint filters do not reach 0.42 (gap stuck at +0.0038).
      - For beta >= 0.425 the LP witness is w = (-1, -1, -1, 1, 1): no generator found has P_3 + P_4 > 0.39, while the
        target needs 0.39 already at beta ~ 0.418.
      - So joint two-core simulation adds essentially nothing over the pair product; human-only four copies stay at
        ~0.415-0.418.
    - **Three qutrit endpoint cores (input: three-copy theorem at d = 3, computer-assisted by others).**
      - Product generators give exactly 5/11. The exact extractor reproduces that certificate.
      - Heuristic cap: if joint filters cannot beat the product value max P_4 = (3/5)^3 (1/2) = 0.108, then
        beta <= ~0.4575.
      - Runs at beta = 0.457, 0.46, 0.465, 0.47 started 11:24.
      - Outcome: exact certificates at 57/125, 21/46 and 457/1000 (d = 3); 43/100, 54/125 and 217/500 (d = 4).
      - The best joint generator is exactly E (x) E (x) Sigma. Its filters are rank-9 partial isometries: one core
        is projected to a fixed vector, and sites (0, 1) carry a maximally entangled pair on each side. Its profile
        is (8, 24, 22, 12, 9)/75.

53. **Correlated separable factors: the named-factor budget (29 Oct ~12:00-13:15; `allcopy/named_factor_lp.py`,
    `named_factor_ncopy.py`, `corr_budget_cert.py`, `verify_corr_cert.py`, `corr_sep_lp.py`).**
    - Factors: E (core), O = P^s, X(b) and Sigma = Phi_A (x) Phi_B on two sites. Sigma's distribution is
      (D_s, 0, D_a)/d^2. The twirled, site-symmetrised operators reduce to distributions of #antisymmetric sites, and
      products to convolutions.
    - LP thresholds:
      - d = 3, m = 3: 0.457779 (n = 4), 0.432705 (5), 0.416177 (6), 0.395440 (8), 0.383009 (10), 0.374727 (12),
        0.364379 (16), 0.354034 (24). n(alpha - 1/3) ~ 0.497, against 4/9 for the budget.
      - GHZ blocks up to 4 sites add almost nothing (0.4973).
    - Exact certificates (all VALID, independent checker) for d = 3, m = 2, 3, n = 4, 6, 8, 10, 12 and for d = 4,
      m = 3, n = 4..10.
      - Certification at n >= 16 failed on LP precision (tiny binomial tails). The all-n statement uses n = 12.
    - Exact rational simplex (`allcopy/exact_simplex_cert.py`, about 1-6 s): n = 16 at 9109/25000; n = 24 at
      35403/100000 (m = 3) and 4339/12500 (m = 2). Fed back with m = 24: (135403n + 149016)/(406209n - 149016) and
      (16839n + 12408)/(50517n - 12408), with limits 0.4891 and 0.3275. alpha = 0.34 needs more than 73 copies.
    - All n >= 12 via Corollary 2 with m = 12:
      - three-copy input: (137451n + 148236)/(412353n - 148236), with n(alpha - 1/3) -> 0.4793;
      - two-copy input: (13607n + 9852)/(40821n - 9852), with n(alpha - 1/3) -> 0.3218.
    - Ceiling: n(rho-b)/(rho+b) <= m(3-b)/(3+b), from the mean number of antisymmetric sites (separable sites <= 1/2).
      - At d = 3, m = 3 the asymptotic constant is 8/15 = 0.533; Sigma reaches 0.497 and products 0.444.
    - The general correlated-separable search (arbitrary product states on up to 4 sites) stops at the same
      four-copy threshold (0.4577-0.458), so Sigma is optimal there.
    - The same holds at n = 6 (`allcopy/corr_sep_lp_n.py`, separable blocks on up to 6 sites, plus the named family):
      at beta = 0.4165 the gap stays +0.0001, while the Sigma threshold is 0.41618. So Sigma pairs are numerically
      optimal there too.
    - Every d (`allcopy/corr_every_d.py`):
      - two-copy input, four copies: certified 0.4160 / 0.3730 / 0.3467 / 0.3290 / 0.3065 / 0.2928 / 0.2651 / 0.2481 /
        0.2424 / 0.2373 at d = 3/4/5/6/8/10/20/50/100/1000. The limit is about 0.23679.
      - MB 37/80 input: d = 100 gives 0.34009 (budget 0.3152).
      - Sigma closes 56-74% of the budget-to-ceiling gap, more at larger d.
    - d -> infinity, two-copy input, four copies: on the support X^4, O^4, G Sig O, G^2 X^2, G^2 Sig the X^4 weight is
      (alpha + 1)(29 alpha^3 - 6 alpha^2 - 72 alpha + 17)/17. The threshold is its root alpha = 0.2367861, matching
      the LP limit.
    - Uniform in d (`allcopy/uniform_d_cert.py`): alpha = 59/250 for all d. The five-term symbolic certificate is
      valid for d >= 1000 (the same support fails at d = 6, which is covered by compression from d = 1000).

54. **Self-similar step k = 3 (29 Oct ~13:00; `allcopy/self_similar_k3.py`).**
    - Question: is rho_beta^{(x)3} a convex combination of separable-operation images of rho_beta^{(x)2} (joint filters
      (C^3)^{(x)2} -> (C^3)^{(x)3}, which include correlated separable parts)?
    - If yes for some beta > 1/3, induction from the two-copy theorem would give all copies.
    - Result: NOT in the hull at beta = 0.34, 0.36, 0.40, 0.45. The gaps (+0.0038, +0.0151, +0.0382, +0.0673) equal
      the products-only gaps: joint filters never helped.
    - Binding witness: P(at least 2 of 3 sites antisymmetric).
    - For products of (k-1) cores with one separable site, that weight falls short of Binomial(k, p_beta) by exactly
      p^{k-2}(1-p)(k-1)(p - 1/2) > 0, for every k and every NPT beta.
    - So self-similar induction fails at k = 2 (item 47) and k = 3, by margins linear in (beta - 1/3). A proof that
      joint filters never beat products on this tail functional would make it a general no-go; not pursued.

55. **More ququart certificates and mixed inputs (29 Oct ~13:30).**
    - Exact simplex: d = 4, m = 3 at n = 12 (31171/100000) and n = 24 (14043/50000). For every n >= 24 this gives
      (64043n + 148128)/(256172n - 148128), with n(alpha - 1/4) -> 0.7228 against 0.625.
    - Mixed inputs in every d (E^{<=2}, E (x) G, G^{<=3}) gain at most +0.0001 over the better single input.

56. **Twelve copies uniform in d (29 Oct ~13:50; NOT in the paper, not audited).**
    - Twelve copies are undistillable for alpha <= 797/10000 = 0.0797 in every d, from the two-copy theorem.
    - The proof has the same three-range structure as for four and eight copies:
      - d <= 12 is PPT;
      - an exact certificate at d = 10^6 at 319/4000 (`allcopy/corr_cert_d1000000_m2_n12.json`) covers smaller d by
        compression;
      - a 13-term symbolic certificate positive for all d >= 10^6
        (`allcopy/uniform_d_symbolic_weights_797_10000_D1000000_n12.txt`).
    - Fed back, it gives dimension-free windows 9564/(10797n - 9564), about 0.886/n, for n >= 12. That beats
      1912/(2239n - 1912) for every n >= 12.
    - Update 14:10: now IN THE PAPER (Prop. 11, Cor. 12), after two checks.
      - `allcopy/verify_uniform_symbolic.py` was written separately from the generator. It rechecks the identity
        exactly in d, and positivity of every weight on [10^6, oo) by exact root counting. PASS on the n = 4, 8 and 12
        files.
      - The audited `verify_corr_cert.py` passes the d = 10^6 certificate.
      - This is not a new agent audit; the checker is new, the method is the audited one.

57. **Limits of the method, and the four-copy moment SDP (29 Oct ~14:00-14:20).**
    - d = infinity LP (`allcopy/dinf_limit_lp.py`), with two-copy cores and the factors O, X(b), Sigma:
      - n alpha_n = 0.947 (n = 4), 0.956 (8), 0.957 (12), 0.958 (16), 0.959 (24), 0.9595 (32). The float LP breaks
        down beyond n ~ 40.
      - So the limit is n alpha ~ 0.96, below the proved ceiling n alpha <= m/2 = 1. Larger uniform certificates would
        move the dimension-free constant from 0.886 (n = 12) towards about 0.96 at most; not worth pursuing.
    - Four-copy endpoint by the anonymous/PSI four-replica moment relaxation (`allcopy/moment_sdp_sizes.py`,
      `allcopy/moment4r.py`):
      - Exact source dimensions at d = 3 (31/22/13): n = 3: 577/1220/577 (matches the published certificate);
        n = 4: 3391/7346/3391 = 14128; n = 5: 72006.
      - Per-site machinery is built and checked: A_3 (dim 23), A_2 (14), the cut block sizes, and the coupled
        index rule (19) = (Y V_p)^{Gamma_3} with p = (2,3,1,0).
      - Unreduced, one cut acts on Sym^4(A_3) (x) A_2, of dimension 209,300, against 3391-7346 source coordinates.
      - CORRECTED 14:35 (`allcopy/moment_sdp_reduced_sizes.py`): after the full reduction, the sizes are moderate.
        - The reduction: the site-symmetric algebra, cut by the pointwise-stabiliser projector e and the
          setwise-stabiliser commutant K.
        - The exact sum of (block size)^2 per cut, n = 3 -> n = 4:
          - 31 and 13: {} 924 -> 5936; {3} 924 -> 5936; {0} 8094 -> 52546; {0,1} 16140 -> 104780;
          - 22: {} 2094 -> 13420; {0} and {2} 8094 -> 52546; {0,1} 4162 -> 26658; {0,2} 32200 -> 209300 (no
            symmetry);
          - coupled Gram (2x2, (01)-symmetric, Gamma_{3}): 32376 -> 210184.
        - Totals: n = 3: ~139k PSD entries for 2,374 variables, which the anonymous authors solved. n = 4: ~903k PSD
          entries for 14,128 variables, about 6.5x in each.
      - Verdict: a four-copy solve is feasible on a workstation with an interior-point solver. The work is in building
        the reduced blocks (Schur-Weyl copies over sites plus e and K), the maps from source coordinates to every cut,
        and then rationalising. Plan: distillability/FOUR_COPY_PLAN.md.
      - 14:50: the pipeline is BUILT and VALIDATED (moment4r_blocks.py, moment4r_sdp.py, moment4r_sdp2.py,
        moment4r_physical_test.py).
        - Exact block counts hold for n = 1..4.
        - Physical end-to-end tests pass at n = 1 and n = 2: the objective equals q_n(C), and every equality and PSD
          block holds.
        - Relaxation values: n = 1: -3.9e-9; n = 2: -1.1e-7, i.e. 0.
        - A debugging lesson: blocks that vanish identically on physical inputs make per-block relative eigenvalues
          meaningless. Normalise by a global scale.
        - The n = 4 obstacle is density: the per-site maps are 80-100% dense, so explicit data is about 7e9 numbers.
          It needs a matrix-free solver or a large-memory machine.

564. (2026-11-06 17:45) AGENT ST5 (generic marked-copy families MT/MU, dominance certificates) DONE, NOTHING PROVED:
     Q2g positive definite but NOT an H-matrix at 6 MT members (gauges CM, W0, U0; smallest (4,4,2,2,1)) and 5 MU
     members (exact; so no diagonal scaling gives dominance). Best structure: eliminate 5 hub coordinates (U1, C, DM1,
     G, CM): Schur complement H-matrix radius < 8/25 at 12 members, worst 0.306 over 6300 float points; but the
     cancelled closed form is huge (complement entries degree 29-55, det Q2g degree 65-72), symbolic elimination
     crashed. MU has no small hub set (best 0.967 for <= 9 hubs). Soft directions per limit tabulated in
     agent_st5/NOTES.md. Suggested next: box certificate in coordinates (4/q0)^1/2, (4/t)^1/2, 2/i, 2/tau', sigma^1/2/(1+sigma^1/2).
     DEAD ROUTE for now: plain/weighted dominance for MT, MU. Not pushed (negative only).
565. (2026-11-06 18:05) PUSHED 64a3707: THEOREM DG (dossier I.4/I.5, verified): Ghat_tt - (2/3)(1 - theta_t) I > 0 for
     every k, every weight vector, every type I block of (R_inf)_{k-1} (certificate W_L03395 sfP6Verify: 54 minors,
     551 849 positive coefficients, guards PASS, wrong-center control inertia (5,1)); our own G: min ratio 0.750 (729
     blocks), u = 1, 2: 0.751, 0.751. Lemma GG (weighted Gershgorin) needs ||Ghat_ij||_op <= (2/3) sqrt(theta_i theta_j):
     OPEN; float max ratio 0.258 (821 blocks); regime scan (scratchpad/offdiag/probe.py): op <= 0.273, Frobenius <= 0.293,
     largest at sigma/S >> 1, ~0.027 at sigma/S << 1; m up to 8, u up to 20 fine. Folder relative-anchors/code/typeI_G_diag/.
     Earlier note (FOUR_COPY_PLAN.md): unrestricted 4-copy moment SDP needs ~7e9 dense numbers, infeasible here.

566. (2026-11-06 18:15) PUSHED a844cc4 whole-problem-routes/ (dossier II.6-II.11): fusion ratio (subexp bound suffices),
     monotone minima + GHZ padding, real skew lift, harmonic/Casimir (pair bound m <= 26 all N; N <= 4 from FOUR_COPY), map
     route P_a = a Tr I - (X+X^T)/4 (a* in [3/4,1]; a* < 1 => NPT BE via MRW Thm 4; state (67I-25F)/528; mu_n = m^n
     equivalence; flag identity). MRW Thm 2 = no nontrivial tensor-stable maps with input OR output dim 2 (checked in the
     paper, ar5iv 1502.05630). route_checks.py 95 checks PASS. Floats: mu_n(a) = m^n at n = 2, 3 even for a = 0.70
     (violations below 3/4 need large n). Lit check: no all-copy result (2606.03561 is a 2-copy saturation paper).
567. (2026-11-06 18:38) AGENT OD (off-diagonal of G) DONE, no all-weight proof: Lemma Q (shift q by R/2: delta_t = C_t +
     (1/2)C e_q e_rho^T vanishes at w_t = 0; cancels the 1/2 e_rho e_rho^T term exactly, ~500x the total) + Lemma GG'
     (G = R_raw - S_free, R_raw = after eliminating psi, q, p only; (O) ||Rhat_raw,tt'|| <= k sqrt(th th') and
     (D) Ghat_tt - ((1-th)/th) Shat_free,tt > k(1-th) => G > 0). Floats: (O) sup 0.2772, (D) inf 0.477, so k = 3/8
     has room both sides; dossier's 1/3+1/3 split = DG + S_free <= th/3, which is tight for formal measures (1/3).
     Exact checks at rational points (I reran with fresh seeds: lemmaq 6 points PASS, gg2 kappa 3/8 10 points PASS).
     AGENT O launched 18:45 on (O) with kappa = 3/8 for all weights (formal/physical measure, certificates).
568. (2026-11-06 18:45) CYCLIC CODE Theorem B now every n >= 4: n = 14..17 exhaustive exact (meet-in-the-middle split,
     float64 BLAS exact below 2^53; least Z 1715902704, 8381487231, 42407784576, 208290223359), n = 27..29 by
     P (length 13, rows m_i >= 2773116) x Q (length 14/15/16 products all coefficients >= 0, exhaustive): margins
     1.51e-3 (27), 1.25e-3 (28). Control reproduces transfer_certificates minima n = 4..13. Script
     cyclic-code-planes/code/gap_certificates.py (scratch: cyc_gaps/cyclic_gaps.py).

569. (2026-11-06 18:57) PUSHED 34f88ce: THEOREM DG with H = 3/4 (same certificate, sfq(2,3) -> sfq(3,4): 54 minors,
     533 525 positive coefficients, aux PASS; H = 4/5 FAILS at family (0,0) minor 3 = control; H = 18/25, 7/10 pass).
     Numerical inf lambda_min(Ghat_tt)/(1-theta) = 0.750012 (theta -> 0): 3/4 looks sharp. Lemma GG now needs
     ||Ghat_ij|| <= (3/4) sqrt(th th') (float 0.258). With DG(3/4), condition (D) of Lemma GG' follows from
     S_free,tt <= (3/4 - kappa) theta_t I; kappa = 3/8 -> S_free <= (3/8) theta (formal sup 1/3 per dossier, physical
     0.279): ROOM. So off-diagonal route = (O) kappa = 3/8 [agent O running] + (S) S_free,tt <= (3/8) theta_t (single copy).
570. (2026-11-06 19:01) PUSHED 3d31fe0: cyclic-code Theorem B at EVERY n >= 4 (gap_certificates.py; margins 27-29:
     1.51e-3, 1.24e-3, 1.02e-3). Repo HEAD 3d31fe0.

571. (2026-11-06 18:50) Dossier I.8 symmetric free branch VERIFIED EXACTLY (scratch thmC/halfshell_exact.py): our
     q-eliminated (C_u) form on symmetric X equals A0 + H+(Y) + 2<Y,R> (ratio exactly 1) and the square identity
     (=> H_c,+ >= I/2, sharp) holds at 90 rational cases (u = 2..5, t in {1/9, 4, 49/25}). Float: lambda_min of the
     q-eliminated free form >= 6 sigma/(12(sigma+S)) (min ratio exactly 6 at sigma/S -> inf, i.e. -> 1/2).
     Elementary Theorem C (margin sigma/(12(sigma+S))) needs the antisymmetric branch (I.7: H_- >= 1/2 - 1/((3K+1)(6K+5)),
     d-channel loss t/(8K^2(K+1)^3), => H_c,- > 4/9) -- NOT yet verified; not pushed.
     Plan for (S): S_free,tt <= theta C_up (half-shell), so (S) <= C_up <= (3/8) N; dossier: local multiplier
     m(s) < 1/3 proved, 11x11 moment criterion for the correction (I.12). Next agent after O.

572. (2026-11-06 19:10) PUSHED 72bfb26: THEOREM C' (elementary Theorem C, margin sigma/(12(sigma+S)); dossier I.7-I.8
     verified: symmetric SOS identity exact at 90 cases vs our cf.TypeI block (ratio exactly 1), antisymmetric
     H_c,- >= h - delta > 4/9 float at 200 configs (tight 3e-8), scalars exact (sympy; one of my own check formulas was
     wrong at first: difference is t^2/(3(t+1)(2t+3))), margin float ratio >= 6, F(X) = F(X^T)).
     Folder relative-anchors/code/thmC_elementary/. Repo HEAD 72bfb26.

573. (2026-11-06 20:00) PUSHED baa460e: whole-problem-routes Section 6 (map route numerics): 2-positivity of P_{3/4}^n
     no failure n <= 5 (a = 0.74 fails at once; calibration P_{9/10} (x) S found -1.6e-3); CONJECTURE MM: min over SR-2
     of <chi|C_a^n|chi> = (a - 3/4)(a - 1/2)^(n-1) (exact to 8 digits a = 0.8, 0.9, n <= 5). C_a = (a - 1/2) I + N, N fixed;
     n = 2 reduces (affine in a) to a = 3/4 and a = 1. 2 C_{3/4} = M + P_anti (M = endpoint operator). Map at a ~ Werner at
     t = 1/(4a-1) + antisymmetric boost. a = 1: C_1^n >= (3/4)^n (I - P_Omega)^n so MM(a=1) <= RF (rank-free t = 1/3
     conjecture of first-order-bound paper: ||P_tl^n Z||^2 >= (2/3)^(n-1)(||Z||^2 - ||Z||_1^2/3)).
574. (2026-11-06 20:30) AGENT O (interval certificate for (O)) DONE: NOTHING CERTIFIED (Lemma S statistics box, regular
     rewritings, 1296 codegen checks, kappa = 0.26 control fails at sigma = infinity; 2-3e5 boxes certified in sub-runs,
     est. 1e6-1e7 boxes needed; fixes listed in agent_o/NOTES.md Part II). PARKED (user: focus on whole-problem routes).
575. (2026-11-06 20:45) RF BLOCK LEMMA: induction RF(n-1) -> RF(n) works iff for every Z on C^3 (x) K some basis of C^3
     gives (*) sum_al ||Z_al - delta_al T/3||_1^2 + ||T||^2 <= ||Z||^2 + (2/3)||Z||_1^2 (T = Tr_1 Z). FAILS in a fixed
     basis (slack -0.008, rank-2 Z, K = 2) but HOLDS in canonical bases (eigenbasis of Tr_K|Z|, Tr_K|Z*|, Tr_K(|Z|+|Z*|))
     at all violators, and adversarial L-BFGS against basis C: min slack +0.012 (K=2), +0.0023 (K=3). AGENT RF launched
     20:45 to prove (*). Note: RF is the PPT-point (t = 1/3) case only; past 1/3 the rank-free form fails (paper) and the
     product structure must be resummed exactly (perturbation in eps = 3t - 1 fails at order 1/n).

576. (2026-11-06 20:45) PUSHED fdc6179: relative-anchors/code/typeI_G_offdiag (Lemma Q, GG', reduction to (O)+(S) with
     kappa = 3/8 and DG(3/4), closed form R_raw (exact check), Lemmas L, B; exact checks kappa 3/8 pass, 1/4 control fails).
577. (2026-11-06 20:40) verifyST4 DONE: all PASS except sd 2e 10/11: MU/sym/2,n,0,n killed by the 1.2 GB guard after 2264 s
     (NOT a math failure); single-family rerun under guard_big22.sh (2.2 GB) started 20:40 (logs/rerun_2n0n.out).
     integrate_ST4.sh adapted (accepts 10/11 + rerun PASS + killed log); topk/st4_rerun_paragraph.md written.
578. (2026-11-06 20:50) Structure past t = 1/3 (product-min, Werner): identity-sector distribution of rank-2 X has PGF
     G_X(z) = Werner form at t = (1 - z)/3; minimisers at z = -0.2 (n = 3) have EXACTLY the product |S|-distribution.
     First-order bound = B_1 <= B_1^prod; paper's Corollary (all m) = all binomial moments B_j <= B_j^prod (upper
     bounds). For z < 0 the expansion alternates, so LOWER bounds on even moments are needed = the graded levels A_k.
     Level 2 per pair: q^(ij) = (1/4)(1 - e_i)(1 - e_j) + (1/4)(t_ij - t_i t_j) (e_i = ||Tr_i C||^2 - 1, budget sum e_i <= 1).
     Map MM near threshold (a = 0.76, n = 3): optimiser stalls above the product value; never below.
579. (2026-11-06 21:20) PUSHED 59d75e7: type I families stage 4 (Lemma S', Thms Q3, S3, SD2, MD, Props D1-D3); rerun from
     clean copy all PASS, MU/sym/2,n,0,n passed alone under the 2.2 GB guard (guard_big22.sh), both logs kept.
580. (2026-11-06 21:40) agent_rf DONE: block inequality (*) is FALSE in every basis (Z = |u><v| (x) I_k, k > d: needs
     k <= d; checked by hand). One-site induction for RF dead. RF special cases proved by the agent (rank one all n,
     product-diagonal, products, I (x) Y equality family); RF(n >= 2) general open. Priority check 21:30: July 2026
     two-copy preprints already cited; openai/math (last push 2026-10-30) has nothing on distillability.
581. (2026-11-06 22:10; PUSHED d3d6ed8 22:22) MAP ROUTE, NEW (whole-problem-routes Section 7): n-copy POSITIVITY thresholds of P_a.
     - THM 7.1 (every n, exact): x = GHZ in Y-eigenbasis (real), y = x or Y_1 x: value 2^-n((2a-1/2)^n - 1/2) ->
       not positive for a < a_n = (1 + 2^(1-1/n))/4 (-> 3/4 from below, 3/4 - a_n ~ ln2/(2n)).
     - THM 7.2 (n = 2, exact): positive iff a >= (1+sqrt2)/4 (SVD normal form, blocks); non-decomposable for
       a < (7 + 2 sqrt15)/22 (PPT witness 5,10,4,10 /29).
     - PROP 7.3: decomposability of P_a^n = LP (O(3)^n twirl, commutative per-copy commutant; G = Gamma in projector
       basis). Qutrit thresholds 0.5, 0.6703, 0.7562, ... 0.9276 (n = 12) -> 1: decomposability can never give TSP.
       Qubit compression: decomposability threshold = a_n EXACTLY (8 digits, n <= 12).
     - OBS 7.4: qutrit positivity threshold = a_n for n = 2..6 (searches seeded at GHZ_Y + perturbations, continuation);
       negative minimisers always per-copy rank 2.
     - CONJ QT: P_a^n positive iff a >= a_n. => P_{3/4} TSP => Werner 11I - 5F NPT + undistillable => NPT BE EXISTS.
     - Rem 7.5: exact plane identity P_a = sum_pi iota Q'_a c, Q'_a not CP (Choi min -(1-a)/2) -> no term-by-term proof.
     - Rem 7.6: icosahedral 4-design: <sigma, P^n(rho)> = (a+1/4)^n E[(-r)^N], N = collision count, r = (9/4-a)/(a+1/4).
     Dead: decomposability certificates (LP), plane-by-plane decomposition, one-copy split with PL (fails at a_n).
     Open: QT for n >= 3 (non-decomposable positivity needed even at a = 3/4 from n = 3).
     Also dead: P_a^k (x) id_2 decomposable only at a = 1 (k <= 6), so the Prop M(4) step (2-pos of P^{n-1} => pos of P^n)
     cannot be certified by decomposability. Identity: P_{3/4} = (1/2) R_{1/2} + (1/4)(D - T), Choi of R_{1/2} = M (endpoint).
582. (2026-11-06 22:39) PUSHED 0d08d85 (22:31) (full-support structured inputs stay positive, n = 3..6) and a5cd4fe:
     LEMMA 7.7 (from a relayed idea, proved here): every plane-input compression Y -> P_a(V Y V*) has Choi
     a I - (|w><w| + S_V)/4, Gamma-invariant, >= (a - 3/4) I -> PPT on 2x3 -> ENTANGLEMENT BREAKING for a >= 3/4.
     PROP 7.8: thin copies are free at a >= 3/4 (EB (x) positive is positive). COR 7.9: TSP at 3/4 <=> positivity
     on inputs with rank-3 marginals at EVERY copy; smallest failure needs n >= 3. Agent MM2 (2-positivity of
     P_{3/4}^2 => positivity of P^3) running since 22:40; told about the reduction.
     Also: M = sum_pi (I_4 - Omega_2 Omega_2*/2)_pi - (1/2) sum_k |kk><kk| (planes PSD minus product lines).
     MRW Thm 6 capacity test does not apply (P_a not surjective).
583. (2026-11-06 22:44) PUSHED 6295e71 Corollary 7.10: TSP at 3/4 <=> for every n >= 3 some global minimiser of
     f_n(x) = lambda_min(P^n(xx^T)) is thin at a copy. thick_inputs.py n = 3: thick inputs (marginal floor tau)
     >= 0.116/0.087/0.058/0.045 at tau = 0.25/0.15/0.08/0.04, constraint always active (min only near thin).
     DEAD: (i) 'plane >= half its lines' (PL) via a modified plane map: Choi min a/2 - 1/2 < 0; (ii) pointwise
     squeezing monotonicity: at n = 2 thinning (drop least marginal direction) never increases f (adv. -1e-14),
     but at n = 3 an adversarial x has every thinning INCREASE f by >= 1.7e-3 (squeeze_test.py) -> no pointwise
     monotonicity; only minimiser-level statements can work. Running: thick_n7.py (n = 7 thick descents, a = 3/4).
584. (2026-11-06 22:52) n = 7, a = 3/4: 4 descents from fully thick starts all end at the product value 4^-7 (or 2x)
     at THIN inputs within 6-7 iterations. PUSHED 0a9255f: quantitative Prop 7.8 via MRW Thm 9 (EB (x) positive):
     lambda_min >= (a-1/2)^{n-|K|} mu_|K|(a); mu_2(a) = min{(a-1/2)^2, (a-1/4)^2 - 1/8}; at 3/4 every input thin
     at all but two copies has lambda_min >= 4^-n EXACTLY (sharp; descent inside the class reaches 4^-n).
     MRW Thm 9 (EB x CP min-output-eigenvalue multiplicativity) is in their paper; our Lemma 7.7 + thin
     reduction is not (checked their text 22:50). k8_NOTES: NEG filled (26/26 caught); E2E, CROSS pending.
585. (2026-11-06 22:58) PUSHED 18de52f: output vector thinning (self-adjointness): <y|P^n(xx*)|y> >= 0 once
     P^{|K_x cap K_y|} positive; smallest failure needs x AND y thick at every copy; adversarial n = 3 (x thin at
     copy 1, y thin at copy 2) gives exactly 4^-3. Told agent MM2 (working: LP explorations lp_n56 etc.).
586. (2026-11-06 23:10) AGENT MM2 DONE (verified by me: reran all exact checks in a separate folder, PASS, certificates
     byte-identical; my own matrix check rebuilds the 4 separable twirls from the icosahedral group (60 rotations) and
     checks n = 2, 3 certificates as 81x81 / 729x729 matrices: least eigenvalues +1.0e-2, +4.1e-3). PUSHED be93277:
     Prop 7.11: P_a^2 2-positive for a >= (23 + 6 sqrt35)/68 ~ 0.8602 (closed identity C(x)C = lam(M(x)S + S(x)M) + sum
     w_jk P_j(x)P_k, all hand-checked); n = 3, 4, 5 at 0.91, 0.93, 0.95 (exact certs 10, 28, 94 terms); thresholds of
     the M-block family rise (0.8602, 0.9031, 0.9259, 0.9400). Remark 7.12: X_w = M + (w-1)P_an; X_w(x)X_w SR2-pos
     exactly for w in [1, 2] (numerics); corner (1,1) = July 2026 two-copy endpoint, (2,2) = target; thin marginal
     covered (B-side via F X_w F = X_w on the operator, not on chi). Agent: 'M or Thm A (x) separable + PSD'
     certificates impossible at 3/4 (zero families). Next (running b1zbem0fl): recursive LP with blocks
     C^{(x)K} (x) separable (|K| < k) + M blocks: do thresholds stabilise below 1? (uniform single-S recursion fails
     at J = Omega^k, odd k.)
587. (2026-11-06 23:21) DEAD: recursive certificates (blocks C^{(x)K} (x) separable twirls, |K| < k, plus M blocks) give
     EXACTLY the M-only thresholds 0.86024/0.90310/0.92586/0.93996 (k = 2..5): LP never uses recursive blocks.
     All certificate families so far degrade like 1 - c/n (M-family c ~ 0.30, decomposability c ~ 0.88); TSP needs a
     certificate that does not degrade with n. At a = 3/4 exactly, NO block (SR2-positive factor) (x) (nonempty
     separable factor) can appear (zeros: one-copy zero Q at any copy, real products elsewhere).
588. (2026-11-06 23:40) PUSHED f46b774: TI MPS searches (D = 2, 3; x, y free) n = 9, 15, 21: below a_n min = plane witness
     exactly; above a_n and at 3/4 nothing negative (product value at n = 9, 15). Agent DPS (positivity of P_{3/4}^3 via
     symmetric extension, Brauer B_3(3) blocks) launched 23:25. DEAD (23:30): P_a = coCP + EB (any a < 1) impossible:
     forces C_a >= 0; C_a - lam M separable needs lam <= 2(a - 1) < 0 (OO-invariant separable rectangle).
589. (2026-11-07 01:55; PUSHED 4143669 02:02) AGENT DPS DONE (01:26), VERIFIED BY ME: Theorem 7.13: P_{3/4}^{(x)n}(rho) >= 4^-n Tr(rho) I
     for n = 3, 4, 5 (equality at real products), i.e. mu_n(3/4) = 4^-n, n <= 5; P_a^{(x)3} positive for a >= 81/125
     (3-copy threshold in [a_3, 0.648]). Certificate = DPS level 2 on the OUTPUT side: P[W(x)I - tI - Gamma_A(QA') -
     Gamma_B(QB)]P = Z >= 0, QA' = PQAP, QB >= 0; operators in B_3(3)^{(x)n} (15 Brauer diagrams per copy on strands
     A_s B_s B'_s), positivity on SO(3) m = 0 spin blocks (mult 1,3,2,1), forced kernel = Sym^3 part (blocks in {1,3}^n).
     n = 3: Gamma_A-only and Gamma_B-only certs; n = 4 Gamma_B-only (Gamma_A-only reaches 0.0029 < 1/256); n = 5 both.
     MY CHECKS: verify_independent.py (from matchings + definition of P_a, explicit 27x27 ops, exact spin bases, exact
     Bareiss + exact congruence/Gershgorin) PASS on all 9 certs; crosscheck3 (LHS from the map definition, entangled
     complex x, y) 2e-16; negative controls (t = 1/63, 1/255, 1/1023) FAIL as they should; agent verifiers rerun PASS.
     Cor 7.14: failure of TSP at 3/4 needs n >= 6 and x, y thick at >= 6 common copies. Level 1 (decomposability LP
     with t) is exact at n = 1, 2 (1/4, 1/16) and gives -0.0036 at n = 3. Level 2 exact at 3/4 for n <= 5; not near
     a_n (n = 3 level-2 threshold 0.64798 vs a_3 0.646850). n = 1 closed form Z = (3/8)(P - Pi_sym3) (checked).
     No closed form for n >= 2; obstacles to induction: cone not closed under (x); global P != (x) P_s (anti (x) anti
     sectors). Real reformulation (checked algebra): f_n - |x|^2|y|^2 = Tr[((3I - 2F)^{(x)n} - I)(s_x (x) s_y)],
     s = Sym^{(x)n}(xx^T) = PT-average, so the bound holds whenever both PT-averages are PSD. k8: lane 1 saved-blocks
     check killed by the 2.5 GB guard (memory, not a failure; rerun queued bxy11l613); end2end h1 4/13 families PASS.
590. (2026-11-07 02:25) LEVEL-2 LIMITS (floating point, sym_sdp.py; scratch levels/). Threshold l_n of the complex
     level-2 relaxation: l_2 = a_2 EXACTLY (value = mu_2(a) at every a tested), l_3 = 0.64799 (a_3 0.646850), l_4 ~ 0.6864
     (values -0.00370, -0.00335, -0.00288, -0.00218, -0.00102 at a = 0.6705, 0.672, 0.674, 0.677, 0.682; slope 0.233;
     a_4 = 0.670448). PROVED: l_{n+1} >= l_n (dual points multiply: v_{n+1}(a) <= v_n(a)(a - 1/2)). Increments 0.044,
     0.038 decay slowly -> extrapolation l_6 ~ 0.748, l_7 > 3/4: level 2 probably FAILS at 3/4 from n ~ 7, so it cannot
     give every n (Thm 7.13 is near its limit). n = 5 at a = 0.72: t* = -5.8e-5 (SCS, 1511 s) -> l_5 ~ 0.720 (a_5 0.6853);
     increments 0.044, 0.038, 0.034 -> l_6 ~ 0.75. PUSHED e1cddea (02:58: Remark 7.15 + table row + logs). Agent BOS
     (bosonic sector: QT for x, y in Sym^n(R^3), all n; numerics n <= 6 = min(witness, product)) launched 02:50.
     REAL level 2 (one real G, orbit sums over
     <Gamma_A, Gamma_B, Gamma_B', S., .S>) = complex level 2 at n = 3 (-4.687e-4 at 0.6469, 6.63e-6 at 0.648): DEAD.
     Factorisation (exact, 1e-16): P_{3/4} = Psi o W_-, Psi = D/4 + Sym, W_-(X) = (Tr X I - X^T)/2 = (1/2) sum_k J_k X J_k
     (d = 3 Werner-Holevo antisymmetric channel = spin-1 angular-momentum channel); so 4^n P^n(rho) = sum_U 4^|U|
     Sym_U(s_U) (x) I, s = W_-^n(rho): positivity would follow if outputs of W_-^n had PSD PT-averages -- FALSE
     (min PT eigenvalue -0.125 at n = 2 on the antisymmetric input, PT-average -0.061 at n = 2, -0.029 at n = 3).
     Collision form again: C_{3/4} = I - (5/2)Pi, Pi = sum_j E_j (x) E_j = (I + F + Om)/10 (icosahedral), separable.
591. (2026-11-07 04:00) AGENT BOS DONE (bosonic sector), VERIFIED BY ME, PUSHED 0d9ce67: Prop 7.16. (i) every n: the
     Thm 7.1 witness pair is symmetric ((Y(x)I)x = i(p^n - pbar^n)/sqrt2) -> positivity fails below a_n on Sym^n. (ii) n <= 8,
     a = 3/4, x, y in Sym^n: value >= 4^-n, equality only at real v^{(x)n}; least value (a-1/2)^n for a >= 3/4. Certificate:
     C = I/4 + A/2 + B/2 (A = P_an, B = A^Gamma), compressed words depend on counts (k,s,t), Gamma swaps s,t; greedy Q_n =
     words s > t + half of s = t >= 1; Q_n + Gamma Q_n = K_n - 4^-n; Q_n PSD, kernel Sym^{2n}, n <= 8 (exact). MY CHECK
     (verify_bosonic.py): coherent-state symbols X^k (alpha/2)^s (beta/2)^t expanded with fmpz_mpoly, identity
     (X+alpha+beta)^n - X^n = (T + T(w<->w'))/2 exact, ker J_z by exact null space (dims 8,16,29,47,72,104,145,195), Bareiss:
     PSD with kernel n+1 for n = 2..8, NOT PSD at n = 9 (as the agent found). Greedy fails at 9, first-letter at 7, 9;
     float split search works at 9. Numerics: QT holds on Sym (n <= 7) and with y arbitrary (n <= 6); SOS on Sym (x) Sym
     cannot reach a_n (best t -0.011, -0.014, -0.005, -0.002 at a_n, n = 2..5). DMRG non-TI MPS (D 4, 6), n = 6, 8, 10:
     least = product value at a_n + 0.002 and 3/4 (n = 12 running). Free agent slot.
592. (2026-11-07 04:37) PUSHED a9ca1cb: Obs 7.4 + general (non-TI) MPS DMRG search (dmrg_search.py): n = 6, 8, 10, 12,
     D = 4, 6, 19 starts, at a_n + 0.002 and 3/4: least = product value (a - 1/2)^n in all 16 runs. Agent SYM2 launched
     04:05 (symmetric sector every n via Howe duality (O(3), sp(4,R)), SDP up to n ~ 30, then a structured family).
     k8 INCIDENT 02:43: TaskStop of bxy11l613 left finish_k8_saved.sh alive; it started a 2nd crosscheck C next to mine
     (both 2.68 GB, same log -> garbled; first_attempt copy emptied by the cp race). Killed both chains by PID 04:10,
     restarted ONE sequential script finish_k8_rest.sh (saved C, then end2end j4m0..j5m3) under guard_big (bflxaa23z).
     integrate_K8b.sh adapted (no first_attempt check). Memory feedback note updated.
593. (2026-11-07 05:06) PUSHED 426dd29 (04:39) (explicit PPT entangled state: decomposability dual at n = 3, weights
     OOO 1/27, OOs 10/117, Oaa 4/13, sss 200/351, Tr C^3 rho = -3/832 exact) and 22a603e: AGENT SYM2 (Howe duality /
     coupled angular-momentum blocks) -> Prop 7.16(ii) for n <= 21 (symmetric sector, a = 3/4, exact min 4^-n, kernel
     Sym^{2n}); greedy fails n >= 9 in ONE spin block (L=0 odd n, L=1 even n), repaired by re-splitting words with <= 1
     (n <= 20) or <= 2 (n = 21) letters I; rational splits in many_n/certificates.txt. Verified by me: reran
     verify_exact (n = 10, 15, 21) + full driver n = 9..21 from the repo (all PSD, kernel n+1) + check_cpl/check_words
     PASS; n <= 9 two independent exact checks, n >= 10 one (stated in README). Margin (4^n Q off Sym^{2n}) 1.09 -> 0.97
     (n 9 -> 21), and <= 2 for ANY certificate (checked the second-order argument by hand). Best constant = PPT relaxation
     on Sym (x) Sym. Open: all-n rule; T1 (threshold a_n on the sector) needs non-SOS ideas.
594. (2026-11-07 05:10) DEAD (quickly): using Prop M(4)'s weak criterion (s_N >= -eps_N a^N |z|^4 with eps_N -> 0 along
     a subsequence suffices for TSP; re-derived the padding z_k = x e0^k + y e1^k, s_{n+k} ~ 2 a^k b_n(x,y)) with a
     relaxation whose value decays faster than a^N. Impossible: a dual point tensored with |e0><e0| (x) |e1><e1| on more
     copies stays feasible (PPT, extension, products) and multiplies the value by <e0 e1|C|e0 e1> = a; so a relaxation
     that fails at some N0 has v_N <= -c a^N for all N >= N0. Data (scratch maproute/ppt_value.py, type-reduced LP):
     decomposability t_N / a^N = -0.0085 (N=3), -0.071, -0.096, -0.105, -0.110, -0.111, -0.114, -0.092, -0.144 (N=11);
     float LP breaks down for N >= 12. So any relaxation proof must be EXACT for every N (level 2 is not).
595. (2026-11-07 05:40) AGENT SYM2 follow-up done (all-n on the symmetric sector: NOT proved). PUSHED d0fbad7 (top README
     row) and 89d3f63 (CORRECTION: the 1.09 -> 0.97 margin drift was an artefact of restricted repairs; with all splits
     free the max margin INCREASES: 0.833 (n=3), 1.550 (4), 1.805 (12), 1.825 (20) -> limit ~1.83-1.85 < 2 = proved
     ceiling; max-margin certs n = 12, 18 exact PSD kernel n+1). Greedy: exactly one negative eigenvalue (L=0 odd, L=1
     even n) for n = 9..24, bad direction at top GL(3) types j = n-1, n-3, n-5; failure exponentially small relative to
     the local scale. Dead (agent): one-pair repair (fails n = 15), bounded repair depth (region grows with n), Bernstein
     /moment route (would give positivity on Sym for all a >= 1/2, contradicting witnesses), rank-one repair, manifestly
     positive cones, n -> n+1 recursion (= first-letter split). All-n proof would need a three-regime (multi-scale)
     analysis: near products (margin <= 2, quadratic limit), top GL(3) types, exponential bulk.

596. (2026-11-07 06:17) PUSHED 9e660ee: PROP 7.17 (by hand, every n): reducible pairs (x or y thin at a copy, recurse on
     all contractions <e|_s x, <f|_s y, base n <= m, m <= 2 by Thm 7.2, m <= 5 by Thm 7.13) give value >= (a-1/2)^n|x|^2|y|^2
     for a >= 3/4. Proof = Lemma 7.7 EB decomposition with rank-one products applied one copy at a time (pure conditional
     states; MRW Thm 9 iterated). Corollary: open MPS of bond dimension 2, every n (e.g. open AKLT chain: bulk marginals
     I/3, NOT covered by Cor 7.14); a counterexample needs Schmidt rank >= 3 across some cut {1..k}|rest, k <= n-5, in
     every ordering, for both x and y. code/bond_two_check.py (float): AKLT ratios 20-320 x product value (n = 4..7).
     LEE-YANG side study (scratch leeyang/, NOT pushed): C_a = (4a-1)/4 (I + zeta N), N = (I - F - Om)/2, zeta = 2/(4a-1),
     a = 3/4 <-> zeta = 1. Plane witness: h(zeta) = 1 - zeta^n/2 exactly (zeros on |zeta| = 2^(1/n); in a: on circles
     |a - 1/4| = 2^(-1-1/n), real root a_n). DISK version (no zeros |zeta| < 1) FALSE for large n: GHZ_n (x = y =
     sum|iii>/sqrt3) has h = (2/3)(1+z/2)^n + (1/3)(1-z/2)^n + (4/3)(-z/2)^n, zeros near zeta ~ +-i pi/n (Re < 0); search
     min |zeta-root| 1.309 (n=2, x=y max entangled), 1.087 (n=3, GHZ_3). HALF-PLANE version HP_n (all zeros Re a <= a_n)
     holds in searches n = 2, 3 (max Re = a_n exactly, at the witness). HP_n => QT. At n = 2 HP is automatic (bivariate
     multi-affine with nonneg coefficients); from n = 3 it adds Routh-Hurwitz UPPER bounds on marginal values, so it is
     strictly stronger than QT and gives no proof route by itself. Kept as an observation only.

597. (2026-11-07 06:39) (a) PUSHED a9ca489 (cite MRW Thm 3: non-trivial TSP exists iff one exists among
     W_p (x) (theta o W_p)), 9ec6824 (REMARK: an inductive certificate P^(k+1) = sum CP o (P^j (x) EB) o CP, j <= k, would
     give TSP, but for k <= 2 it forces every power decomposable -> impossible for every a < 1; any such certificate needs
     a non-decomposable building block, >= 3 copies), fa07f41 + aa94f30 (CREDIT: Filippov-Magadov, J Phys A 50 055301
     (2017), arXiv 1604.01716: on a real plane P_a/(2a-1/2) is the Pauli map lam1 = lam3 = -1/(4a-1), lam2 = 0; their
     GHZ necessary condition (Prop 7, Example 3) is exactly a >= a_n; exact at n = 2, numerical at n = 3. Theorem 7.1 =
     their obstruction lifted to qutrits. Missed in the 11-06 priority check -- search arXiv for the qubit version of any
     witness before claiming).
     (b) Lee-Yang numerics: n = 4 min |zeta-root| = 0.8165 = sqrt(2/3) < 1 (disk version dead, as predicted); HP_n max
     Re(a-root) = a_n at n = 2, 3, 4 (searches).
     (c) Nonnegative inputs (x, y >= 0 entrywise): min V / 4^-n = 1 for n <= 4 (L-BFGS, 8 starts), but the Moebius
     coefficients o-hat_L go negative (-1/15 at n = 2, -0.14 at n = 3), so no 'probability of events' proof.
     (d) k8: saved check stopped by hand (block j4m0_0_4 stuck 2.5 h in exact LDL at q = 1e8: float Cholesky fails,
     scaled block PD with relative min eig ~5e-18). NEW pd_cert2 in crosscheck.py (power-of-2 diagonal pre-scaling +
     shifted Cholesky, same exact diagonal-dominance test): certifies that case in 6 s; negative controls rerun PASS for
     both. finish_k8_v2.sh running (neg PASS 06:38, then saved C, then end2end h1rest); integrate_K8b.sh + k8_fill_draft.md
     updated (requires run_k8_neg.out PASS).

598. (2026-11-07 06:48) QUBIT QT (plane sector, all n) -- target, NOT proved. Family Y_t = Pauli (1, t, 0, t) =
     (1-t) D0 + t (id + T)/2, t = 1/(4a-1); claim Y_t^n positive iff (2t)^n <= 2 (FM 2017: exact n = 2, numerical n = 3;
     general n open there). Scratch qubitqt/: reduced Bell-diagonal LP (count classes, gamma = PT matrix, M^2 = I, Mf = f)
     is feasible exactly up to t_n = 2^(1/n)/2 for n <= 8 (margin 0 at t_n); the SYMMETRIC split P = f/2 + z (z in the
     (-1)-eigenspace of Gamma) also works at t_n (n <= 5). One-product ansatz z = (H_c - H_-c)/4 FAILS (negative at
     classes with two Psi-). Useful exact forms: (i) Y-eigenbasis picture: 2^n Y_t^n(rho) = sum_D (2t)^|D| G_D (x) I with
     G_D = anti-diagonal part of rho_D (||G_D|| <= 1/2; GHZ_y saturates at D = [n] -> eigenvalues 1 +- (2t)^n/2);
     (ii) agreement form: value = E_theta E[prod (1 + 2t alpha_s beta_s)], alpha, beta = outcomes of cos X + sin Z;
     (iii) spin-flip diagonal case = (D_n): sum_{P in {I,X,Z}^n} (-t)^|P| Tr(rho P)^2 >= 0 (true for products and GHZ;
     not shown to imply the general case). Crude norm/EB expansions all fail (exact threshold needs cancellation).

599. (2026-11-07 07:05) THEOREM 7.18 PROVED AND PUSHED (640c943, credit fix 6a1e669): on a real plane the n-copy
     threshold is exactly a_n for EVERY n, and positivity = decomposability there. Certificate (found from the min-norm
     symmetric split, n = 2, 3, 4): u = 2t = 2^(1/n); Bell-diagonal P with eigenvalues 4^-n [ (F + F~)/2 - R ],
     F = prod(1+u, 1, 1, 1-u), F~ = prod(1+u, 1, 1, u-1), R = prod(2/u, 1, 1, 0) over Bell labels (Phi+, Phi-, Psi+,
     Psi-). gamma (PT on Bell-diagonal) fixes F, maps F~ -> u^n R, R -> F~/u^n, so P + P^Gamma = F + (u^n/2 - 1)R +
     (1/2 - u^-n)F~ = F iff u^n = 2. p >= 0: (1+u)^k0 (1-u)^k3 for even k3 >= 2, 0 for odd k3, (1+u)^k0 - (2/u)^k0 for
     k3 = 0. Smaller t: convex combination with the depolarizing map + induction. Settles FM's Pauli family (1,t,0,t)
     for all n (they: n = 2 exact, n = 3 numerical); n = 2 decomposability also in Mueller-Hermes 2006.14543 (positive
     tensor squares of qubit maps are decomposable). Checks code/plane_threshold_check.py PASS (gamma from explicit PT;
     identities exact; P + P^Gamma = C^n exact in Q(2^(1/n)) n <= 4; explicit 4^n matrices n <= 5; control +1% fails).
     Priority: arXiv 'tensor-stable positive' (4 papers) + web search (extended): no all-n result for this family.
     Consequence: QT holds on the real-plane sector for every n; the remaining QT question is thick inputs only.

600. (2026-11-07 07:31) After 7.18 (scratch canon/, qubitqt/, diag/; pushed dfa70cd = code/pauli_maps numerics):
     (a) UNIVERSAL IDENTITY: for any C with C^Gamma = C and any one-copy Ct, Q_n = [C^n + Ct^n - (Gamma Ct)^n]/2 has
     Q_n + Gamma Q_n = C^n (non-Gamma-invariant C: P = E_n(C) - (Gamma|Gamma C|)^n/2, Q = E_n(Gamma C) - (Gamma|C|)^n/2,
     E_n(M) = (M^n + |M|^n)/2). Theorem 7.18 = Ct = |C| on the plane. Qutrit full space: diagonal in the product basis,
     so it is decomposability (fails n >= 3). Sym sector: Ct = |C| fails from n = 3 (least eig -1.48 4^-n, same as full
     space); BEST one-copy Ct = (1/4, 1/4, 3/4) on (Omega-hat, s0, an) = I/2 - F/4 gives least eigenvalue exactly
     4^-n/2 for n <= 4 (sharp bound 4^-n!) but -0.735 4^-n at n = 5; optimisation over n = 3..6 running (canon_opt.py).
     (b) PAULI MAPS: decomposability of Y^n == FM GHZ condition in all random samples n = 2, 3, 4 and along 65 rays
     (0.1%): conjecture 'n-TSP qubit Pauli maps = GHZ condition = decomposable' (FM open problem; n = 2 = Mueller-Hermes).
     Single tensor-power correction suffices at n = 2, not at n = 3 for (t, 0, s), t != s. Recorded in README as
     evidence only.
     (c) DEAD quickly: CCNR/realignment on the -3/832 PPT state = exactly 1 (not detected); diagonal case x = y real
     (twirl Gamma-invariant + global-swap symmetric) LP relaxation fails at n = 3 with the same -3/832 state.
     (d) Audit agent (one) on Props 7.17/7.18 + credit search running since ~07:28.

601. (2026-11-07 08:07) AUDIT DONE (agent, scripts in scratch audit_717_718/), fixes PUSHED bf6eaf7. 7.17 correct
     (AKLT escapes Cor 7.14 only for n >= 8; added n = 8 check: ratio 794). 7.18 correct for a >= 0; REAL BUG: QT and
     7.18 need 'a >= 0' (for a <= -1/4, -P_a is CP, so even tensor powers are positive below a_n). Added the different-
     planes extension (compressed map = K Q_a K^T + a Tr(.)(I - KK^T), K = V_y^T V_x contraction). Credits: FM Example 1
     eq. (18) already decomposes the n = 2 case; FM GHZ condition = Prop. 7 eq. (38) (not eq. (7)); FM's n = 3 is
     numerical despite their abstract; Mueller-Hermes J. Math. Phys. 62, 092204 (2021), his Section 9 open question
     (positive non-decomposable tensor cube of a qubit map?) -- 7.18 answers it for the family (1,t,0,t), all n; our
     Pauli numerics are evidence for a positive answer in general. No earlier all-n result found (agent: arXiv,
     Semantic Scholar citers of FM, openai/math).
     Sym sector side study: mixtures of tensor-power corrections reach the sharp 4^-n bound for n = 3..6 (SDP over a
     27-operator grid, n-dependent weights); single Ct fails at n = 7. Bosonic -> parked.

602. (2026-11-07 08:11) DEAD (quickly): 'level 2 + peeling' (subtract sum_s S_s (x) C^{(n-1)}, S separable one-copy
     O(3)-twirls, valid by positivity of n-1 copies; scratch peel/sym_sdp_peel.py). n = 3, a = 0.647: t = -4.26e-4 with
     or without peeling, optimal mu = 0. Reason (general): the conditionals of a level-k dual state are level-k dual
     states, so peeling adds nothing whenever level k already certifies n-1 copies; at a = 3/4, level 2 certifies n = 5,
     so peeling cannot rescue n = 6. Same closure principle as the decomposability remark (9ec6824). Also noted: MH's
     open question (positive non-decomposable tensor CUBE of a qubit map?) is a bounded side target: n = 3 Pauli maps,
     GHZ(3) region vs decomposability; needs extreme rays of the 64-dim Bell-diagonal PPT cone or parametric LP
     certificates (no cdd installed; not started).

603. (2026-11-07 08:16) Pauli-map structure note (for the side target 'MH tensor cube / FM all n'). Bell eigenvalues x4
     f = (1+l1+l2+l3, 1-l1-l2+l3, 1+l1-l2-l3, 1-l1+l2-l3) on (Phi+, Phi-, Psi+, Psi-). For an axis pairing of the Bell
     labels (Z: {Phi+,Phi-}|{Psi+,Psi-}; X: {Phi+,Psi+}|{Phi-,Psi-}; Y: {Phi+,Psi-}|{Phi-,Psi+}) use pair coordinates
     sigma = v_a + v_b, delta = v_a - v_b. The partial transpose gamma SWAPS the two deltas (Z and X pairings) or the two
     sigmas (Y pairing) and fixes the rest. FM's GHZ condition for axis i with p = n reads
     sigma_1^n + sigma_2^n >= |delta_1|^n + |delta_2|^n in that axis' pairing. Positivity of a function on Bell strings
     = for every type string, the Walsh transform over the delta-set is >= 0, and products stay products under both
     the Walsh transform and gamma, so tensor-power ansatze reduce to finitely many product inequalities over count
     vectors. Theorem 7.18 = Y pairing with sigma_1 = sigma_2 = 2 (l2 = 0). Next: other binding axes / p, q splits.

604. (2026-11-07 08:18) Timeboxed test (scratch qubitqt/two_prod.py): two-product certificates P = (F + A - Gamma B)/2,
     Q = (Gamma F + B - Gamma A)/2 (exact identity for any products A = a^n, B = b^n) are NOT enough for general Pauli
     maps at the GHZ boundary, already at n = 2 (8/8 boundary points infeasible, best -3e-3 .. -1e-2 relative) and n = 3.
     So a general all-n Pauli certificate needs sums of many products (cf. Mueller-Hermes' 252 extreme rays at n = 2).
     Side target parked.

605. (2026-11-07 08:24) PUSHED 4cb2f9a: relative-anchors/code/middle_k8 integrated (Theorem 8_2 + Corollary 8_2: all
     of (R_inf) at k = 8, two weight values; Conjecture 12 for single excitations on <= 8 copies with two weight values).
     Second check complete: neg PASS (now also pd_cert2), torus blocks a/b/c PASS, saved blocks 266/266 PASS in 5499 s
     (pd_cert2 at one q in 7 blocks; exact LDL never). End to end at points: 17/26 families PASS (h2 13 + h1 first 4);
     the remaining nine (j4m0..j5m3) rerunning under guard_big in finish_k8_v2.sh since 08:09 (~4 h per family at this
     size; 12 h cap). TODO when it ends: copy logs/run_end2end_first_k8_h1rest.log + run_k8_h1rest.out + full
     run_k8_v2.out into middle_k8/logs and replace the 'seventeen of the twenty-six' paragraph in middle_k8/NOTES.md.

606. (2026-11-07 08:33-09:10) Thick inputs + weak criterion. (a) scratch thick/thick_min.py: least value over inputs whose
     one-copy marginals all have least eigenvalue >= 0.1 (L-BFGS, penalty, 6 starts): V x 4^n = 3.12, 4.03, 6.16, 11.71
     for n = 2..5 (per-copy rate ~0.40 vs product 0.25) -- thick inputs are far from the boundary; the danger is the
     transition region. (b) DEAD: Prop M(4) weak criterion (s_N >= -o(a^N)) via |E[(-r)^N_hits]| <= E[r^N_hits]
     = <z|P_b^n(zz^T)|z>: padded GHZ states (x (x) 0^k + y (x) 1^k) saturate the EB max-output bound, gamma(1) = 1,
     so the absolute-value bound is never o(a^N). Sign information of the cross terms is essential (as expected).
     (c) Priority (WebSearch extended): NPT bound entanglement still open; no Nov 2026 result.

607. (2026-11-07 09:10-09:40) MULTI-PARAMETER STRUCTURE, PUSHED 53b7f15. f(a_1..a_n) = <y|(x)P_{a_s}(xx^T)|y> is
     multi-affine. Findings: (i) THEOREM 7.19 (proved, every n): on real planes (x)Q_{a_s} positive <=> decomposable <=>
     prod_{s in S}(2a_s - 1/2) >= 1/2 for all S (7.18 certificate with tau_s = 1/(2a_s - 1/2) per copy; product < 2 by
     raising one tau + convex combination with Y_0 + induction on |L|; copies with a_s >= 3/4 are EB). Checked exactly
     (plane_products_check.py PASS). (ii) CONJECTURE QT_m: same rule for qutrit (x)P_{a_s}; necessity proved (plane
     witnesses); n = 2 PROVED (Thm 7.2 blocks: det = K^2 - 1/256 - delta^2 (Delta^2 - 1/64), K = a1a2 - (a1+a2)/4,
     Delta = (a2-a1)/2; endpoint a1a2(a1-1/2)(a2-1/2)); n = 3, 4 numerical 21 + 17 vectors 0 mismatches; 3000 pairs n=2.
     (iii) PROP 7.20: P_{1/2} (x) Phi positive <=> id_2 (x) Phi positive on real inputs (Q_{1/2} = sigma_y Re(.) sigma_y/2
     on the plane; P_{1/2} = R + T o R). So the vertices of QT_m (one copy at 1/2, rest 3/4) = real 2-positivity of
     P_{3/4}^(n-1); vertices for all n <=> TSP. In t = log(2a - 1/2) the region is a polyhedron; QT point = barycentre of
     vertices, so log-convexity of the positivity set + 2-positivity(n-1) => QT(n) sharp. Convexity unknown.
     (iv) DEAD: complex/Lee-Yang version (zero-free for Re a_1 > 1/2, Re a_s > 3/4): numerically exact (sup Re a_1 = 1/2)
     for n = 3, 4, 5 but FALSE from n = 7: x = sqrt(p) e2^7 + sqrt(1-p) e1^7, y = e1^7, f = p prod a + (1-p) prod (a-1/2)
     = 0 at a_s = 0.76 + 0.2510i, p = 0.0038 (phase -25.7 deg per copy). Mixed-state MS also fails (same mechanism).
     Lesson: complex strengthenings die by phase accumulation over >= 7 copies.

608. (2026-11-07 09:45-10:15) After QT_m. (a) Audit agent launched on 7.19-7.21 (scratch audit_719/). (b) VERTEX = 2-POSITIVITY
     probes: DMRG with per-copy parameters (scratch vertex/dmrg_vertex.py), special copy at 1/2, rest 3/4, n = 6, 8, 10, 12,
     D = 4, 6, special copy at an end or in the middle: least value >= -1e-14 (products give 0). CONTROL (one more copy
     at 0.74) negative, BUT only from the GHZ seed (random/thick seeds converge to product-type minima) -> the search is
     not sensitive enough to count as evidence; not put in README. (c) Reduction noted: given QT_m(n-1), f is increasing
     in every a_s on the region, so QT_m(n) <=> f >= 0 on the hyperbolic simplex prod(2a_s - 1/2) = 1/2, a_s in [1/2, 3/4]
     (a simplex in t = log(2a - 1/2)); plane GHZ is a zero at EVERY point of it, products only at its vertices; open part
     = no interior dips. (d) DEAD/structural: GHZ-type inputs with r copy-wise product branches -> value = psi^*(G_1 o ... o
     G_n)psi (Hadamard product of r^2 x r^2 compressions, psi = conj(c) (x) d); r = 2: thin, fine every n (2-positivity on
     sums of two copy-wise products follows from Schur's product theorem); r = 3 = TSP of compressions (no reduction);
     translation-invariant 3-branch GHZ cannot be an asymptotic counterexample at 3/4 (each off-diagonal entry sits in a
     2x2 branch block, which is thin -> Prop 7.8). (e) DEAD: fixed-level DPS at some a < 1 for all n: 1 - l_n = 0.396,
     0.352, 0.314, 0.280 (ratio ~0.89 per copy) -> l_n -> 1 geometrically, l_6 ~ 0.75. Budget lemma (copy-amplification)
     only frees copies at a >= 1 -> windows -> 1, not TSP. (f) Literature: no prior work on tensor stability of this O(3)
     family found (WebSearch extended). (g) Level-2 SDP at the 3-copy vertex (1/2, 3/4, 3/4) = 2-positivity of P_{3/4}^2
     (scratch vertex_sdp/level2_multi.py, SCS) running; 2-copy vertex (1/2, 3/4): t* = -1.3e-10 (exact, as expected).

609. (2026-11-07 10:15-10:26) PUSHED 30b7cc0 PROP 7.22 (by hand, every n): on the facet prod(2a_s - 1/2) = 1/2, a_s in
     [1/2, 3/4] (QT_m reduces to it, given fewer copies, by monotonicity in each a_s), the plane witness (x0, y0) of
     Thm 7.1 has f = 0 and its Hessian in the FULL qutrit space is PSD. Proof: split perturbations by the set T of copies
     where they point along e3; blocks decouple; T = {} is Thm 7.19; T != {}: reduced states of the GHZ decohere,
     Q_{a}(pp*) = (a - 1/4) I_2, diagonal A_T = prod_T a_s prod_{T^c}(a_s - 1/4); in the p, conj p basis the cross term is
     2(-1/4)^|T| sum_sigma w_sigma beta_sigma conj(alpha_sigma); 2x2 forms with least eigenvalue A_T - 4^-|T| |w_sigma|;
     |w|/prod(a - 1/4) <= x + R/x <= 1 + R, R = 2 prod_T (2a_s - 1/2); need prod_T 4a_s >= 1 + 2 prod_T (2a_s - 1/2):
     identity for |T| = 1 (zero modes = rotations), >= 2^t vs <= 3 for t >= 2. Check plane_witness_hessian.py PASS
     (n <= 6, closed-form thick gap matches to 1e-9; kernel 2n + 3 off vertices). Local support for QT/QT_m only.

610. (2026-11-07 10:42-10:54) AUDIT of 7.19-7.21 done (agent, scripts scratch audit_719/): 7.19 PASS (exact identities n<=5,
     LP over 330 parameter vectors, logic incl. L empty, a_s = 1/2); QT_m n = 2 PASS (SymPy + 400 direct searches);
     Prop 7.20 PASS; polyhedron paragraph PASS; no novelty overclaim (FM: exact two-map criterion only for depolarizing
     pairs; MH 2006.14543 Thm 8.4: (1,t,t,t) (x) (1,b,0,b) positive & NOT decomposable for t <= 1/(2b), 3 < 2b + t + 2bt --
     verified in the PDF by me). REAL ERROR: Remark 7.21 complex version fails already at n = 5 (a1 = 0.53 + 0.09945i,
     a2..a5 = 0.76 + 0.4445i, p = 0.022046; verified by me, direct value 2e-17; Re parts inside QT_m region): a copy with
     Re a near 1/2 gives up to -90 deg. My n = 5 adversarial search (3 starts) MISSED it -> lesson: complex zero searches
     need structured families. PUSHED 753cbe3: Remark 7.21 + table corrected, QT_m for a_s > 0, '(iii)' wording, MH
     Thm 8.4 contrast after 7.19, script verifies the n = 5 zero. Next: audit of Prop 7.22 (agent).

611. (2026-11-07 10:55-11:04) VERTEX vs LEVEL 2: per-copy level-2 SDP (code/dps/level2_multi.py; Clarabel fails in this
     environment with direct_solve_method='qdldl' -- also the ORIGINAL level2_sdp.py at n = 2 -- default solver works;
     SCS for n = 3). 2-copy vertex (1/2, 3/4): t* = 0 (Clarabel). 3-copy vertex (1/2, 3/4, 3/4): t* = -4.71e-3 (SCS eps
     1e-5, 3425 iterations, 1391 s; earlier eps 1e-7 run did not converge in 45 min). => level 2 cannot certify
     2-positivity of P_{3/4}^2 (the vertex is much harder than a = 3/4 diagonal, where level 2 gives 1/64 exactly).
     PUSHED eb77cb3 (README remark after the polyhedron paragraph + script + logs). n = 6 diagonal level 2 infeasible
     here (n = 5 took 2.3 GB; n = 6 has a 729 block for Q_B). Two-copy endpoint relation: 4<Z, C^2 Z> = q_2(Z) +
     mixed terms + ||(Pi_a (x) Pi_a)Z||^2 (since 2C_{3/4} = O + Pi_a on M_3): endpoint theorem covers q_2 only.

612. (2026-11-07 11:05-11:20) AUDIT of 7.22 (agent, scratch audit_722/): monotonicity/facet PASS; Hessian PSD PASS (n = 2..6,
     8-16 points each, finite differences n = 2, 3); proof (a)-(d) PASS (block spectra = A_T +- 4^-|T| |w| to 3e-16).
     ERRORS fixed, PUSHED c0fa7db: kernel off the plane = exactly the 2n rotations only when every a_s < 3/4; copies
     with a_s = 3/4 (edges AND vertices) add zero directions (|T| = 1 least eigenvalue = (1/4) prod (a - 1/4)
     (x - 1)(R - x)/x); closing sentence now 'to second order'; even n: w carries -i. Auditor notes the interior claim
     (all a_s < 3/4) can be upgraded to f >= 0 in a full neighbourhood by a slice argument (not written up).
     TI-MPS transfer test (scratch ti_spec/ti.py): V_n = Tr(E^n); TSP => (Pringsheim) spectral radius of E is a positive
     eigenvalue. Max ratio (largest |non-positive eigenvalue| / largest positive) at a = 3/4: exactly 1.000000 for D = 2
     and D = 3 (attained in the plane-GHZ limit), never above; control a = 0.74: 1.0204 = 1/(2a - 1/2). D = 4 and a = 0.8
     running.

613. (2026-11-07 11:20-11:36) CONJECTURE PM PUSHED 0b7575b (planar minimum): for a_s >= 1/2 the least value of
     (x)P_{a_s} is m(a) = min{prod(a_s - 1/2), min_{|S|>=2} 2^-|S|[prod_S(2a_s - 1/2) - 1/2] prod_{not S} a_s} (aligned
     products / plane witnesses on S with orthogonal products elsewhere). Implies QT_m (m >= 0 iff (iii)); at 3/4 = Thm 7.13
     for n <= 5. Numerics (code/planar_minimum.py, random + thick starts, NO planar seeds): n = 3 (11 vectors), n = 4 (8):
     never below m(a) (max 2.4e-16), reach it to 3e-8; minimisers thin at every copy except the vertex (1/2,3/4,3/4)
     (value 0 on a large set). Even at a = 1/2 (all copies) random starts converge to the plane GHZ: min = 2^-n(2^-n - 1/2)
     for n = 2, 3, 4 (scratch mstab/half_min.py). n = 5: never below m(a) but search does not always reach it (0.66^5,
     0.6854^5 missed the GHZ basin). At 1/2: P_{1/2}^n(rho) = W_-^n(R^n(rho)) (W_- antisymmetric Werner-Holevo) -- no proof.
     k8: j4m0 end-to-end PASS at 11:34 (12280 s); j4m1-4, j5m0-3 continue.

614. (2026-11-07 11:36-11:40) PM n = 2 PROVED (README edited, push pending with the TI paragraph): first block least eig
     (a1-1/2)(a2-1/2); 2x2 block least eig K - sqrt(1/256 + delta^2 (Delta^2 - 1/64)) monotone in delta^2 -> endpoints:
     delta = 0 gives (1/4)[(2a1-1/2)(2a2-1/2) - 1/2], delta^2 = 1/4 gives min{a2(a1-1/2), a1(a2-1/2)} >= product. Checked:
     400 random pairs, min over all real inputs = m(a) to 5e-16. Basin-hopping (scratch mstab/pm_basin.py, n = 3, 5 vectors):
     never below m(a), reaches it to 1e-6. Intro of whole-problem-routes updated (efe5324).

615. (2026-11-07 11:41-12:43) Pushed 906448c (PM n = 2 + TI transfer test) and 90d21d3 (top README). Then three cheap
     whole-problem ideas, all KILLED fast (scratch sr2words/, enumlp/, diag/):
     (a) 2-positivity of P_{3/4}^{(x)2} from the two-copy endpoint: X2 = M + Pan (M = I - Omega/2), so
         X2(x)X2 = M(x)M + M(x)Pan + Pan(x)M + Pan(x)Pan; but M(x)Pan is NOT positive on Schmidt-rank-two vectors
         (min -1/6, real and complex). Controls: M(x)M min 0, X2(x)X2 min 0, X0.95^2 -1.2e-2, X2.01^2 < 0. DEAD.
     (b) Word expansion (M + Pan)^{(x)N} block-positive termwise: M(x)Pan(x)Pan is not block positive (min -1/24). DEAD.
     (c) Two-replica weight-enumerator LP (Rains-type shadow inequalities for product CP maps + pure-state purity and
         partial-transpose identities Tr(Z Z^{T_S}) = Tr Z_S^2, qubit ancilla with the classical flip so that the
         diagonal value equals V(x,y)/2): LP min at a = 3/4 is 0 (n = 2) but -3/832 at n = 3 = exactly the PPT state of
         Remark 7.15. So two-replica constraints = decomposability here. DEAD (needs >= 3 replicas, i.e. DPS level 2).
     Side facts: (i) diagonal problem y = x: numerically min = min{(a-1/2)^n, odd-|S| plane GHZ (x) aligned products}
     (n = 2..5), so its threshold is a_{n'} with n' the largest odd number <= n; V(x,y) = 2 x diagonal value of
     P^{(x)n} (x) Psi on z = (x e1 + y e2)/sqrt2 with Psi the classical flip (EB), so the diagonal problem with one EB
     ancilla bit is the full problem. (ii) Spin form: P_a = (3a - 1/2) Pi_0 - (1/2) Pi_2 on M_3(R) (0 on spin 1);
     V = sum_U a^{n-|U|} (-1/2)^{|U|} <Sym^U rho^x_U, Sym^U rho^y_U> (PT-averaged marginals). (iii) Plane average:
     P_{3/4} = (1/kappa) E_planes[iota Q_b c], b = 23/36 (< a_3), kappa = (7 - 4b)/15: termwise only n <= 2.
     (iv) Level-2 trend: increments of l_n ~ n^{-1/2} (0.044, 0.038, 0.034), so l_6 ~ 0.751 > 3/4 likely and l_n -> 1;
     fixed-level DPS cannot give every n.
     k8: still running (PID 45796), j4m0 passed.

616. (2026-11-07 12:43-13:19) PUSHED d12790b: PROPOSITION 7.23 (squeeze paths through critical points, every n, every a,
     by hand): at a joint critical point (P^n(yy^T)x = lam x, P^n(xx^T)y = lam y) and G_v = I - (1 - sqrt(1-v)) ww^T at
     copy s: f(G_v x, G_v y)/(|G_v x|^2 |G_v y|^2) = lam + v^2 [(a-1/2) f_{n-1}(xi, eta) - lam al be]/[(1-v al)(1-v be)]
     (xi = <w|_s x, al = |xi|^2). Proof: f(x_u,y_u) even quartic (reflection), u^4 coeff (a-1/2)f_{n-1}, value lam at
     u = 1, derivative 2 lam(al+be) by the critical equations. COROLLARY 7.24: a smallest failure at a >= 3/4 is a
     strict minimum along every one-copy squeeze (all contractions satisfy (a-1/2) f_{n-1} > lam al be); TSP if no thick
     critical point below (a-1/2)^n is. OBSERVATION 7.25: n = 3 thick critical points (residual minimisation; biased
     search code/thick_critical_points.py) values 0.122-0.21, all saddles along a one-copy squeeze (margins 0.076-0.12);
     one-copy compression g(G_1 y) <= g(y) in every test (n = 2 full Schmidt scan max gap -9e-5; n = 3, 4 adversarial
     -1.3e-2, -1.6e-2); joint version with fixed optimal input tight near thin y; basis-average (BSI) false at n = 2.
     Map analogue of orbit-notes item 2 (rank-one squeezes monotone there too; README says so). Endpoint has copywise
     counterexamples at n = 3 (orbit-notes); for the map none found yet. Also: at joint critical points
     N = lam (rho^x_s + rho^y_s) and D(w) = lam al be - (a-1/2)<ww|Z|ww> (Z = 3x3 compression of C^{n-1}); the
     finite-dim relaxation (Z PSD + 3x3 critical identities) is too weak (Z = c I/9 + lam' Omega family).

617. (2026-11-07 13:19-13:28) k8 END-TO-END COMPLETE: finish_k8_v2.sh h1rest (j4m0-j5m3) PASS, 19 061 s; all 26 families
     pass end to end. PUSHED 12e4be2 (middle_k8/NOTES.md paragraph replaced, logs run_end2end_first_k8_h1rest.log,
     run_k8_h1rest.out, run_k8_v2.out). Also pushed 1bc3dc8 (Cor 7.24 condition must be about thick critical points at
     ANY value: below (a-1/2)^n the contraction inequality is automatic, so the old wording was vacuous).
     Copywise search for the map (scratch copywise/): thick critical points at n = 3 so far all have a one-copy
     squeeze lowering the value; smallest margins 0.043 (balanced point lam = 0.136818, marginals ~ I/3) and 0.0625
     (lam = 9/64 exactly, balanced); random-start enumeration (40 starts): values 0.174-0.241, margins >= 0.11.
     Joint squeeze Hessian Q(H) at critical points derived and checked (Q(I) = 0, Q(-ww^T) = -8 Phi): negative
     already inside single copies at all thick points tested.

618. (2026-11-07 13:28-13:58) PUSHED 5bd25b0 Prop 7.23(ii): trace of the one-copy squeeze Hessian over traceless H at
     a joint critical point = -4[lam(4a-1+2Tr rho^x_s rho^y_s) - (a-1/2)(1+4a) tau_s] (exact; checked vs closed-form
     Hessian and finite differences). r_s = (a-1/2)(1+4a)tau_s/[lam(...)] < 1 at all thick critical points found
     (n=3 <= 0.70, n=4 <= 0.66; scratch up to 0.86); r_s = 4/3 at plane GHZ pairs (thin, every n, a=3/4); =1 at
     products. NOT a proof: at a failure's minimiser r_s > 1 automatically (lam < (a-1/2)^n, tau >= (a-1/2)^{n-1});
     second-order conditions can never exclude a failure on their own. USER asked 'did we finish npt?' (another AI
     claimed solved): answered NO, explained. Another agent (relayed by user) reports an EXACT n=4 balanced critical
     pair (all one-copy marginals I/3) uphill along every one-copy squeeze, value above product -> the 'at any value'
     condition of Cor 7.24 is false; we could not reproduce (AME(4,3) x=y is critical, lam = 67/768 = 0.08724 =
     least eigenvalue, but margin +0.036; balanced/diagonal/rotated-AME searches: margins ~ +0.07). README reworded
     (c462f69): condition not expected to hold; only the below-product version matters (= the problem).
     Census pushed: n=3 10 thick crit pts 0.151-0.239, n=4 6 thick 0.113-0.118 (product 1/256), margins >= 0.07.
     n=6 level-2 SDP: current sym_sdp.py materialises 15^6 x 1440 keys (131 GB) -> needs a multiset rewrite; ell_n
     trend says level 2 likely fails at n=6 anyway; not started.

619. (2026-11-07 13:58-14:26) THICK SECTOR. (a) Another agent's n = 4 balanced uphill critical pair REPRODUCED and
     made exact: spin singlets x = p3 - p1, y = p2 - c(p1 + p3) (p1 = W01W23, p2 = W02W13, p3 = W03W12 products of
     unnormalised Omega's), 36c^2 + 142c - 49 = 0 (c = (sqrt6805 - 71)/36), lam = (151 - sqrt6805)/1536 = 0.0446013
     (least eig of P(yy^T); = least value over singlet pairs). Rises along every one-copy squeeze (margins -0.0168)
     AND every joint squeeze (squeeze Hessian PD 0.0118), full Hessian 5 negative eigs (-0.0028): squeeze-orbit
     arguments (one copy or joint) are dead for the map (unlike endpoint ORB). code/thick_sector.py PASS (exact part
     modulo minpoly). (b) THICKNESS COST: min f under tau-floor per-copy factor ~ n-independent (0.30 @0.02, 0.35
     @0.05, 0.40 @0.1, 0.45 @0.2, 0.46-0.5 @0.3; n = 2..5). Singlet minima n=2..7: 23/48, 7/32, 0.04460, 0.02962,
     0.01179, 0.006630 (7.7x..109x of 4^-n); per-copy >= 0.4596 (n=4; n=8 search found 0.0030 > product bound
     0.00199 -> unreliable). Balanced searches n=2..6 per-copy >= 0.4596. (c) CONJECTURE TC: f >= prod(1/4 + tau_s/2);
     adversarial OK n=2,3,4 (kappa=1/2), fails kappa=0.7 (singlet pair) and kappa=1 (n=2 balanced min 11/36);
     sqrt-bonus fails near thin (gain linear there). README updated (Obs 7.26, 7.27, Conj TC), push after
     thickness_floor.log completes.

620. (2026-11-07 14:26-15:56) TC AT THREE COPIES: FLOAT CERTIFICATE FOUND AND CHECKED. (a) Linear surrogates fail:
     K = C^{(x)3} - 4^-3[I + (k'/2) sum_s (I - F_s)] is not block positive (planar max-ent y, in-plane singlet x:
     16 f = 2, sum(1 - Tr) = 1); no nonnegative quartic in y can dominate tau (it must vanish to 2nd order on rank<=2
     marginals, ideal generated in degree 3). (b) Conditioning loses thickness (other agent says the same): Kronecker
     pencil y = (1/2)[e1(e1e1 + e2e3) + e2(e1e2 + e3e3)] is thin at copy 1, tau = 1/4 at copies 2, 3, every conditional
     is planar max-entangled; lambda_min = 0.0774 vs TC 0.0352 (EB bound only 1/32). (c) LEAST-EIGENVECTOR CERTIFICATE
     (scratch tc3w/): variables w_s, constraint G_s = |w_s|^2 rho_s - <w_s|rho_s|w_s> I >= 0 with PSD multiplier
     Lambda_s(x, y'), DPS level 2 in y (strands x, y, y', w; 105 diagrams span 91 at d = 3); identity imposed on orbit sums
     under relabelings (x legs, the four y legs, w_s legs, copy permutations) plus operator relations. n = 2: level 1
     gives k' = 0.33, level 2 gives k' = 5.000 = exact best (Schmidt formula; attained at Omega-hat). Restricted form
     (w non-trivial at one copy per term, Z = Z0 (x) I_w + sum_s Z_s, Lambda_s without w): n = 2 still 5; n = 3 k' = 4.13
     >= 98/27 (needed: prod(1 + 2 tau) <= 1 + (98/27) sum tau on [0, 1/3]^3). True best linear k' at n = 3 ~ 5.0005
     (e (x) Omega-hat). Facial reduction (forced kernels: Sym^3 per 3-strand copy; span{e e e w : w perp e} =
     V1+V2+V3+V4 at the w copy; e(x)e at the multiplier's 2-strand copies; 32 vectors) and the relation span reduced to
     its 19-dim basis (3150 redundant free variables broke CLARABEL): STRICTLY FEASIBLE at k' = 98/27, least reduced
     eigenvalue 0.00213, residual 7e-11 (190 constraints, 39 s). Independent float check check_cert3.py (direct operator
     evaluation, S_3-averaged, no orbit code): relative difference 2e-10 at random points. Bugs fixed on the way:
     multiplier sign (target = Z + sum Tr[Lambda G]), transposed einsum in polynomial evaluation. NEXT: exact rational
     certificate + independent exact verifier, then README Theorem (TC at n = 3, computer-assisted).

621. (2026-11-07 15:56-16:40) THEOREM 7.29: TC AT n = 3 PROVED (exact, computer-assisted). Exact pipeline with
     python-flint: integer spin bases (k = 2, 3, 4 strands), Gram-block map Phi and right inverse Psi (denominators
     <= 156800), forced kernels exact (4-strand: Sym^3 (x) R^3 orthogonal to T_A(e,e,e,w) = (e^T A e)(e.w), dims 1,1,1,1 in
     spins 1..4), integer complement bases R; float SDP in this parametrisation (least eigenvalue 0.0069); round Y to
     2^-26; residual 5e-8; the 190 orbit equations have rank 189 on reduced variables, left null vector u with
     u.target = 0 exactly; exact correction in 189 variables (max 5.3e-5); all 190 equations exact, all 174 reduced
     blocks PD (least LDL pivot 0.0069). Independent verifier (own diagrams, target, multiplier images, group/orbits,
     spin bases via stacked nullspace, forced kernels from exact rational samples, Gamma K = 0 and Gamma + K K^T > 0):
     PASS. Float check at random points from the definition: 3.4e-15. Compact certificate 102 KB (R, Y, V, Psi;
     expanded coefficients would be ~11 MB, 228-digit rationals). Scheme optimum kappa 4.1253 (n = 3), 5.0000 (n = 2).
     Repo: whole-problem-routes/code/tc3/ + Theorem 7.29 in the routes README + top README. User relayed another AI
     claiming the n = 3 result settles every n via tangent-class/: FALSE (told the user; tangent-class/ itself says its
     one-copy route is closed; positivity n <= 5 was already known; failure needs n >= 6).

622. (2026-11-07 16:40-17:20) Every-n exploration after Thm 7.29 (all floating point, scratch alln/). PUSHED 15eeb10
     (Thm 7.29 + code/tc3) and c85cff1 (OBSTRUCTIONS: TC does not induct: pencil input; ancilla example
     (1/sqrt3) sum_i |i> e_i^{(x)n} measured -> least eigenvalue 4^-n/3, no bonus; linearised TC needs
     k >= (3/n)((5/3)^n - 1) = 5.04 at n = 4 > best linear constant 5). Best linear constant: 5 at n = 2 (exact), 5 to
     search accuracy at n = 3, 4 (worst e^{(x)(n-2)} (x) Omega-hat; n = 5 search found nothing below 5.54, the value at
     e^{(x)3} (x) Omega-hat is exactly 5). DEAD: real-rootedness of a -> f_a(x,y) (complex roots for most random pairs,
     n = 2..5). Reformulations rederived (not new): P_{3/4} = E_f[3<f|X|f> (I - (5/4) f f^T)] (plane average of the
     planar EB maps gives exactly this), so f(x,y) = E[(-1/4)^K], K = hits when f ~ Husimi(y) and x is measured along
     f vs f-perp; crude bounds lose (7/4..13/12)^n factors; cancellation is essential. TC at n = 4 by the w-scheme
     would need pairwise products tau_s tau_t (w at two copies, Z with ~1.9e6 coordinates): too big for now.

623. (2026-11-07 17:30-18:20) Goal check-in: only the memory watchdog (PID 39924, idle, last kill 11-05) runs; kept.
     More every-n probes (scratch alln/), all DEAD or neutral: (1) real-rootedness of a -> f_a also fails on
     permutation-symmetric pairs. (2) Univariate half-plane property (all roots Re a <= a_n): adversarially sharp at
     n = 2 (proved by hand: complex roots have Re = sum_s Tr(rho^x_s rho^y_s)/4 <= 1/2), n = 3 (0.646850 = a_3), n = 4
     (0.670445 ~ a_4), but Remark 7.21's family x = sqrt(p) e2^n + sqrt(1-p) e1^n, y = e1^n (f = p a^n + (1-p)(a-1/2)^n)
     reaches Re a ~ 0.75 > a_6 at n = 6 and 0.76 > 3/4 at n = 7: dead. (3) Complex positivity == real positivity
     (P^{(x)n} kills i*antisymmetric parts: Sym^{(x)n}(A) = 0 for real antisymmetric A), so the REAL level-2 relaxation
     with all S_4 permutations of the four y legs is valid; but it equals the complex DPS-2 numerically (n = 3, a = 0.647:
     -4.2555e-4 vs -4.26e-4; n = 4, a = 0.682: -1.0184e-3 vs -1.02e-3). Useful: the real orbit form is compact
     (110 orbit constraints at n = 4, 45 s) -> the formulation to use for an n = 6 attempt at a = 3/4 (needs S_6
     coordinate-orbits via permanents and S_6-reduced 729x729 blocks; level-2 threshold extrapolates to ~0.751, a coin
     flip). D4-only relaxation (no single-side y<->y' swap) is much weaker (-5.5e-3).

624. (2026-11-07 18:30-20:05) User: "try the whole-problem routes" / "finish TC". User relayed another agent's file
     C:/Users/anshm/Downloads/TC_all_copy_GHZ_proof_and_remaining_gap.md. CHECKED BY HAND, CORRECT: Sec 2 (TC every n on
     sum_i sqrt(p_i) e_i^n: blocks constant/two-letter/three-letter, chord of (1+2t)^n); Sec 8 (y = sqrt p q^n + sqrt(1-p) x,
     x in (x)_s q_s^perp, n >= 4: sectors S <-> S^c only, Q EB with min 1/4, F_{A,B} concave, depends on p(1-p),
     g_n = (2sqrt2/3)3^{n/2} - 1); Sec 9 (entrywise |W| comparison fails, exact), Sec 10 (stability lemma, |C| = 1).
     Restricted families only. NEW (mine, scratch alln/peel_test.py, vtc_test.py; floats unless marked):
     (a) MIXED TC lambda_min(Phi_n(rho)) >= prod_s(1/4 + tau_s(rho)/2) for MIXED rho: holds n = 2 (min ratio 1.0000000014,
         12 starts), n = 3 (1.0000000155, rank 27; other local minima ~1.2655). Stronger than TC, no conditioning needed.
     (b) PROVED every n: mixed TC on classical states (diagonal in a product basis): output diagonal with entries
         4^-n E[3^{d_H(u,W)}] >= 4^-n 3^{E d_H} >= 4^-n prod_s 3^{2 tau_s} >= prod(1/4 + tau_s/2) (Jensen; 3^{2t} >= 1+2t).
         Also: in ANY product basis diag(Phi_n(rho)) = diag(Phi_n(dephased rho)) (sign-flip covariance), and coherences can
         only lower lambda_min (dephased output = group average) -> all difficulty is in coherences.
     (c) DEAD: PEEL lambda_min(Phi_n(rho)) >= (1/4 + tau_1/2) lambda_min(Phi_{n-1}(Tr_1 rho)): ratio 0.9069 at n = 2
         (rank-2 rho, copy-1 spectrum (1/4,1/4,1/2), copy-2 (0,1/2,1/2): marginal mixedness bonus does not transfer);
         best-copy PEEL 0.9688. Operator-valued TC Phi_n(rho) >= (x)_s (I/2 - rho_s/4) fails at planar max-entangled
         (1/8 < 9/64). Lesson: induction may carry THICKNESS only, not the marginal's lambda_min or mixedness.
     (d) EXACT REDUCTION: P_{3/4} = D/4 + P_{1/2}, so Phi_n(rho) = (1/4) I (x) Phi_{n-1}(Tr_s rho) + (P_{1/2}^{(s)} (x)
         Phi_{n-1})(rho). Hence mixed TC_n <= mixed TC_{n-1} + VTC_n, where VTC_n: lambda_min(vertex_s(rho)) >=
         (tau_s/2) prod_{t != s}(1/4 + tau_t/2) for SOME copy s (factors add to exactly 1/4 + tau_s/2: this is why TC has
         coefficient 1/2). VTC at fixed s = 1 FAILS (0.9467 at n = 2: copy-1 (1/6,1/6,2/3), copy-2 I/3); VTC at the BEST
         copy HOLDS: n = 2 min 1.087, n = 3 min 1.239 (12 starts each). So TC every n <= VTC^best every n.
     (e) Plane identity (proved): on a plane, Q_{1/2} = (1/2) Ad_J o Sym (J = 90 deg rotation), Q_{3/4} = D/4 + Q_{1/2}.
         So for rho thin at copy 1: lambda_min(Phi_n(rho)) >= (1/4) lambda_min(Phi_{n-1}(Tr_1 rho)) GIVEN real 2-positivity
         of Phi_{n-1} -- thin-copy peeling through the MARGINAL (no conditional thinning), at the price of 2-positivity.
     (f) Core: VTC with all tau = 0 is positivity of the vertex map P_{1/2} (x) Phi_{n-1} = real 2-positivity of
         Phi_{n-1} = operator PEEL Phi_n(rho) >= (1/4) I (x) Phi_{n-1}(Tr_1 rho) (equivalent to TSP at 3/4). The vertex is
         on the boundary of the QT_m region; splitting another copy gives the double vertex P_{1/2}^{(x)2}, which is
         negative (-1/16 at n = 2, cancelled exactly by the D-term at planar max-entangled), so VTC cannot be closed by
         D-splitting. Vertex positivity at n = 3 (= 2-positivity of P_{3/4}^{(x)2}) is itself OPEN (level 2 -4.7e-3).
     (g) PROVED every n: TC (mixed input) holds for every PRODUCT test vector x: Phi_n(xx^T) = (3/4)^n 3^{-N},
         N = sum_s x_s x_s^T (commuting projectors), so <x|Phi_n(rho)|x> >= (3/4)^n 3^{-sum_s <x_s|rho_s|x_s>} >=
         prod_s (1/4) 3^{2 tau_s} >= prod_s (1/4 + tau_s/2). With (b): failure of TC needs an entangled test vector AND a
         coherent input.
     (h) DEAD (extrapolation): Prop 7.11's 2-positivity certificates (M at one copy (x) separable twirls + P_J)
         have 1 - a_LP(n) = 0.280, 0.291, 0.296, 0.300 x (1/n) for n = 2..5, i.e. a_LP(n) ~ 1 - 0.3/n -> 1: the same
         "finite core + separable" ceiling as the Werner budget principle. No a < 1 from that class.

625. (2026-11-07 20:15-21:00) Stop hook: continue. (a) User relayed the other agent's updated file
     C:/Users/anshm/Downloads/TC_all_copy_GHZ_proof_and_remaining_gap (1).md, new Secs 12-15, CHECKED: Sec 12 = my 624(g)
     (product-probe Jensen, found independently); Sec 13 correct (singlet pair (151-sqrt6805)/1536 = 0.0446 <
     4^-4 3^{8/3}; exponential coefficient kappa_n <= (3/4) log((151-sqrt6805)/6) = 1.826 < 2 needed near thin inputs:
     no exp(kappa sum tau) bound gives TC at n >= 4); Sec 14 = TI-MPS spectral-radius necessary condition + searches,
     no violation (matches our Obs 7.4). Both agents end at the same gap: entangled probes x coherent inputs.
     (b) Lit check (WebSearch standard, 2 queries): NPT BE still open; no TSP qutrit map result. NEW REFERENCE to cite:
     Filippov-Magadov, "Spin polarization-scaling quantum maps and channels", Lobachevskii J. Math. 39, 65-70 (2018),
     arXiv:1907.11878: spin-j maps scaling the SPIN-1 sector (lambda_i on J_i), spin-2 killed; Prop 5: Phi (x) Phi positive
     => Phi^2 CP (necessary only); qutrits differ from qubits. Different family from P_a (which kills spin-1 and scales
     spin-2 by -t): no overlap with Thm 7.2, cite as related work (not yet added to README).
     (c) Real level-2 for real 2-positivity (vertex) with mixed copy types (scratch alln/rebit_l2.py; O(2) blocks for the
     rebit copy, 5 Brauer relations at d = 2 as slack): controls m = 1: t* = -3e-8 (rebit), -4e-9 (qutrit vertex);
     TWO_2 (2-positivity of P_{3/4}^{(x)2}): rebit form t* = -8.32e-3 (x 1/2 normalisation ~ -4.2e-3), full qutrit vertex
     -4.64e-3 (reproduces the complex -4.7e-3: code validated). So level 2 does NOT certify the first open case of the
     core even after restricting the vertex copy to a plane; 2-positivity is harder for fixed levels than positivity
     (POS_3 is exact at level 2). Computational frontier should stay with POS_n (n = 6), conceptual core = TWO_m.

626. (2026-11-07 21:00-21:35) User relayed file "(2)" (other agent, Secs 16-18): Sec 16 quartic-SOS obstruction for
     s_n(z) (n >= 3) = our PPT state (-3/832) in SOS language (checked: 351*25 + 621*(-14) - 54*3 = -81); all-parameter
     version via padding + closedness + MUELLER-HERMES JMP 59, 102203 (2018), arXiv:1805.11570 Thm 1.1 (tensor-stable
     decomposable => CP or coCP; verified via the abstract/HTML) -- we did NOT cite this paper: credit gap fixed. Sec 17:
     8-copy searches (singlet subspace, balanced parity inputs) above TC. PUSHED 9814a0b: Prop 7.30 (product probes,
     every n, mixed inputs), Remark 7.31 (peeling one copy, vertex core, numerics), MH + Filippov-Magadov citations,
     OBSTRUCTIONS bullets, code/peeling (product_probe.py PASS; peel_search logs: n2 tc 1.0000000006, peel1 0.9069,
     peelbest 0.9535, vtc1 0.9467, vtcbest 1.0902; n3 tc 1.0000000159, vtcbest 1.2390; n4 tc 1.2232 (8 starts, no
     convergence to products: weak); vertex_level2 m=1: -3.1e-8 / -4.1e-9, m=2: -8.32e-3 rebit / -4.64e-3 qutrit).

627. (2026-11-07 21:40-22:30) User relayed file "(3)" (other agent Secs 19-22): Sec 19 balanced searches with all amplitudes
     free n = 4, 5, 6 (no violation; n = 4 min = singlet pair); Sec 20 TC in a ball of radius 4^-n/16 around every product
     (local, correct as stated); Sec 21 FLAG CRITERION (checked: with x_k = v (x) e0^k, y_k = sqrt(1-t^2) e (x) e0^k +
     t u (x) e1^k the value is exactly (1-t^2) b 4^-k - t^2 delta (3/4)^k): positivity on all inputs within distance r_N of
     the product set with limsup 3^{N/2} r_N = infinity implies TSP. Near products at the critical radius 3^{-N/2}
     the 3^weight amplification makes this as hard as the original; their radius is far below.
     NEW TOOL (scratch alln/sym_real_l2.py + gtbasis.py): the real level-2 relaxation reduced by ALL symmetries -- the
     48 relabelings acting on every copy, S_n on copies (orbits of multisets: 32, 110, 346, 1042, 2889 for n = 3..7),
     O(3)^n -- with Z parametrised by Gelfand-Tsetlin blocks (spin types (k0..k3) x partitions lam1 of k1 (<= 3 rows),
     lam2 of k2 (<= 2 rows), sizes d_lam1(GL3) d_lam2(GL2) <= 35 at n = 6). Coefficients G[O,type,lam] = sum over tuples
     of (x)_j B^{(j)}_lam(nu_j), B_lam(nu) = sum_T W_T^T ((x) M_nu) W_T, M^{(j)}_d = Phinv block. VALIDATED: n = 3: t* =
     1/64 (a = 3/4), -4.2555e-4 (a = 0.647); n = 4: 1/256, -1.018425e-3 (0.682); n = 5: 9.765623e-4 = 1/1024, -5.785e-5
     (0.72) -- all equal to the earlier unreduced/complex values; n = 5 in ~1 min (complex SCS: 1511 s, 2.3 GB). n = 6 at
     a = 3/4 launched 22:30 (log scratch alln/sym6_a34.log).
628. (2026-11-07 23:00) n = 6, a = 3/4, reduced real level 2 (217 blocks, max size 48, 20412 variables, 1042 orbit
     equations; assembly 1029 s, Clarabel 800 s): status optimal_inaccurate, t* = 1.374856e-4 > 0 (4^-6 = 2.441e-4).
     So level 2 is NO LONGER EXACT at 3/4 from n = 6 (n <= 5 gave exactly 4^-n) but still POSITIVE: if confirmed, it
     certifies positivity of P_{3/4}^{(x)6} (first open case; Cor 7.14 would push failures to n >= 7) and l_6 < 3/4.
     Re-solving with tight tolerances + centering at t = 0 (scratch sym_solve.py, data symdata_n6.npz). User relayed
     file "(4)" (other agent Secs 23-26): Sec 24 positivity radius ~ beta^{-N/2}, beta = 2 + 2/sqrt3 (correct, still
     < 3^{-N/2} criterion); Sec 25 eta_N = o(3^N) <=> TSP (exact). Note: for ANY output/input congruence the padding
     factor c is a max over PRODUCT vectors of the weighted Choi form, hence c <= lambda_max = beta, so spectral bounds
     can never give o(c^N): that route is closed in general, not only for their weighting.
629. (2026-11-07 22:05-22:40) SIX COPIES DONE (exact): Theorem 7.32 <y|P_{3/4}^(x)6(xx*)|y> >= 4^-7|x|^2|y|^2.
     maxt t* = 1.374855744e-4 (Clarabel optimal_inaccurate, residual 1.8e-8), center at t = 0 margin 1.378e-4
     (residual 1.3e-8). Certificate = theta*maxt + (1-theta)*center, theta = 4^-7/t* = 0.4439, rounded to 2^-50, orbit
     residual (<= 1.2e-8) put on the max-ordering multiset of each orbit, then (Z+Z^T)/2 (needed: the representative
     correction breaks transpose symmetry). Exact checks: cert_l2.py check (Young-symmetrizer images, exact LDL, 46 s)
     and verify_l2.py (independent: 27x27 target, 48-group from point permutations, JM eigenbases by exact null
     spaces, rank-2 random identity 4.7e-15; 148 s). Both PASS. Pushed 79256c0 (code/dps6, README Thm 7.32, Cor 7.14 ->
     n >= 7 thick copies, Rem 7.15 level-2 not exact at n = 6). Priority check (web, 22:05): nothing on six-copy
     positivity of this map. Told user plainly: six copies does not solve NPT (finite n; level 2 fading; vertex core).
     User relayed TC_STATUS.md (another agent): all exact claims verified (eps/sqrt6 charpoly (x-21)^3(x-36)^7(x-42)^17
     for 192W; Dicke-over-pairs (2,1) root of x^2-126x+1940 for 512W; (3,1) 9/1024; singlet pair lambda_min(W_x) =
     (151-sqrt6805)/1536 with balanced bottom vector). Folded in: Prop 7.33 (TC for every separable input, every n),
     Obs 7.27(d), OBSTRUCTIONS convexity bullet (code/exact_extremal_values.py, PASS). Their assessment (TC = whole
     problem; no softer intermediate) agrees with ours.
630. (2026-11-07 22:45-23:30) Next target after six copies: the (2,2) corner of Remark 7.12 = 2-positivity of
     P_{3/4}^(x)2 = first vertex-core case (m = 2). Numerics: least eigenvalue of (P(x)P(x)id_2)(rho) is 0 (1e-16),
     attained only where both copies are thin (rank-2 marginals). BGH (arXiv 2607.24479) read: two-copy Werner endpoint
     via H_psi = (Lam(x)Lam)(rho^{T_UV}) + (I - rho)/2 and the double-skew Ky Fan bound. Found and checked (3e-15):
       Q(C) := <vec C|X2(x)X2|vec C> = q2(C_ss) + T_sa + T_as + 4|C_aa|^2 = 2 q2(C) + 2|C_aa|^2 - q2(C_ss)
             = q2(C) + (T_sa + T_as)/2 + 3|C_aa|^2,
       T_sa = 2|C_sa|^2 - |Tr_U C_sa|^2 (C_xy = sector of C symmetric/antisymmetric under T_U, T_V; q2 = BGH form);
       operator form 2H' = 2H_psi + Lam_U Lam_V(rho) - Lam_U(rho) - Lam_V(rho) + 2 Lam_U(rho_UQ)(x)I + 2 I(x)Lam_V(rho_VQ),
       H' = 8 (P(x)P(x)id)(rho), H_psi = BGH's operator >= 0.
     Dead (killed fast): bidegree-(1,1) SOS + constraint multipliers (fails for BGH's own case too: -0.115; ours -0.061);
     each sector term alone (min -1/4, -1/3, -1/3 |C|^2); Q >= c q2 (ratio -> 0 along a second zero family where all
     sectors but aa are nonzero); the split Lam_U(2 rho_UQ(x)I - rho) >= 0 (min -1/3). At the first zero family every
     sector term vanishes. So the corner needs a new sharp inequality (two zero families), not a rearrangement of BGH.
     Scratch: corner22/ (explore.py, sos_test.py, identity_check.py, sectors.py, ratio.py, split_test.py).
631. (2026-11-07 22:50-23:30) User: "CAN U JUST WORK FOR THE EVERY NUMBER OF COPIES THING". Every-n survey: rate /
     fusion / QC / TC / vertex forms all equivalent to the open problem (QC is strictly stronger than EP: at a negative
     minimiser no compression can help). Near-PPT (a -> 1, alpha -> -1/3) every-n form: E[theta^{|Phi|}] >= 0 for the
     random set Phi of 'traced' copies of an SR2 vector (commuting per-copy phi+ tests); upper-orthant bounds
     Pr[S in Phi] <= 2*3^{-|S|} alone allow |Phi| = 1 a.s., so the SR2 structure must enter (as in BGH). Copy-amplification
     windows shrink ~1/n (doubling map has no fixed point). NEW LINE (Morse / descent): TSP <= "no thick local minimum of
     g(x) = lambda_min(P^{(x)n}(xx^T))". At the n = 4 singlet pair (Obs 7.26) the 5 negative Hessian directions (spin-2
     multiplet, -0.002845) are: a = sum_s Q_s x (ONE global symmetric traceless Q at every copy = global squeeze of x),
     b = 0.5695 sum_s Q_s y + two-copy correction (31% of |b|^2). One-copy filters (even independent on x and y) give no
     descent (restricted min 0); one-copy on x + two-copy on y gives exactly the full min. As a statement on g: global
     squeeze of input x lowers g (second derivative -0.0059, all 5 Q) but at the partner y every global squeeze RAISES g
     (+0.047): single-input GS false, pair-GS open. n = 6 singlet-sector critical point: bottom multiplicity 3 -> first-
     order descent (Wigner-Eckart: spin-2 perturbation traceless on a multiplet). Scratch: morse/ (hess_singlet.py,
     descent_form.py, gs_test.py, gs_n6.py). Lesson: (QR rank bug) always use SVD for span bases.
632. (2026-11-07 23:30-23:55) Descent route continued. Global squeeze PATHS from the n = 4 singlet input p3 - p1
     descend monotonically 11.42 -> 4.00 (x 4^-4) to a plane-supported limit (x is orthogonal to every u^(x)4, so the
     limit lives on span{u,v} at every copy); beyond e ~ 12 the normalised vector is rounding noise (values below 4^-4
     there are artefacts: Thm 7.13). n = 6 singlet sector (dim 15), 4 Nelder-Mead starts: three converge to a
     critical point with bottom multiplicity 3 (g = 49.5 x 4^-6, first-order descent by splitting); one is
     non-degenerate (g = 48.40 x 4^-6) with EVERY global squeeze raising g (+0.049) but the partner's W_y has a lower
     eigenvalue (0.011787 < 0.011816), so g descends toward that eigenvector. Three distinct escape mechanisms
     (degenerate splitting / non-mutual partner / mutual minimum via global squeeze + two-copy response); no thick
     local minimum found; no uniform descent move -> no every-n proof from this line yet. Only mutual minima (x bottom
     of W_y and y bottom of W_x, both thick) are hard; the n = 4 singlet pair is the only one known.
633. (2026-11-07 23:35-23:55) User relayed another agent's L2_THRESHOLDS.md: they reran both exact verifiers on
     Thm 7.32 (PASS, same as ours) and measured level-2 thresholds l_3..l_6 = 0.6480, 0.6865, 0.7204, 0.7483 (dual
     solve; consistent with Rem 7.15 and our positive t* at 3/4) and exactness t* = (a-1/2)^n above threshold (n = 6
     from a ~ 0.752; we confirmed a = 0.95 exact for n = 2, 3, 4). Their extrapolation l_inf ~ 0.88-0.95 (-> an
     n-independent level-2 certificate at a ~ 0.97 would give TSP) is NOT supported: (i) 1 - l_n ratios 0.888, 0.891,
     0.892, 0.900 fit a geometric approach to 1 (1 - l_n ~ 0.5*0.89^n) and sqrt(n)(1 - l_n) = 0.61, 0.63, 0.63, 0.62 fits
     1 - l_n ~ 0.62/sqrt(n) as well as their l_inf ~ 0.92; (ii) the SAME extrapolation applied to the level-1
     (decomposability) thresholds at n = 3..6 (0.7562, 0.8069, 0.8401, 0.8637; increment ratios 0.66, 0.71) predicts
     d_inf ~ 0.92, but d_n -> 1 (MH theorem; LP to n = 12: 0.9276, increment ratios rising 0.77..0.84). So fixed-level
     routes likely die like level 1. Decisive test (cheap): lower bounds on l_n at larger n from explicit dual
     witnesses in symmetric sectors.
634. (2026-11-08 00:00-00:15) User relayed a parallel agent's archive "Balanced hard instances -- quantitative
     all-copy reductions" (working proofs 47-56, audits 42-54, repo reviews). No all-copy result. Useful: (i) independent
     exact re-verification of Thm 7.32 (separate JS implementation: 1042 orbit identities, 217 blocks PD by Bareiss,
     spin bases regenerated) and of Prop 7.33 + singlet-pair numbers; (ii) correction: the n = 6 level-2 optimum
     0.563*4^-6 is floating point (Clarabel optimal_inaccurate) -> relabelled as numerical, PUSHED 6a049b4;
     (iii) their reductions (transfer of any counterexample to pure floor(N/128)-uniform codes; would close the endpoint
     given q_N(P) >= -exp(-N/16)|P|^2 there) and method obstructions (SONC, Grassmannian quadratic, local curvature at
     negative minima: padding keeps Hessian PSD) -- consistent with our OBSTRUCTIONS, not proofs.
635. (2026-11-08 00:15-00:25) n = 6 level-2 DUAL witness at a = 0.745 (sym_dual.py; t* = -2.93e-4, optimal_inaccurate,
     residual 2e-9): weight spread over many blocks (top block 5.4%, top 12 ~45%), all with k0 = 0 (no spin-0 copy),
     mostly totally symmetric copy irreps (2),(3),(4) plus some (3,1); ranks ~40-50% of block size. Looks like a
     near-product-across-copies pseudo-state plus correlations, not one simple block -> no quick every-n extension, so
     level 2 is NOT ruled out rigorously; evidence stays the level-1 analogy (entry 633). Log scratch alln/
     sym6_dual_a0745.log, dual vector symdual_n6_149_200_maxt.npy.

## Files
- probe_ncopy.py, probe_form.py: Adam searches.
- hessian_zero.py, hessian_kramers.py: second-order tests.
- switched_schur_test.py, good_u_scan.py: S(u) <= R tests.
- ppt_relax.py: DPS level 1.
- lemma4_test.py: generalised Song-Chen Lemma 4.
- analyze_min.py
- lit/: papers.

58. **Evening 29 Oct: minimal relaxations and low-rank certificate search (`allcopy/moment4r_minimal.py`,
    `moment4r_bm_cert.py`, `moment4r_bm_all.py`).**
    - Equivalent forms of the target (recorded for orientation):
      - 2-positivity of psi^{(x)n} with psi(X) = Tr(X) I - X/2 (tensor-stable 2-positivity, Mueller-Hermes-Reeb-Wolf);
      - sum_S (-1/2)^{|S|} rho_{QS} (x) I_{S^c} >= 0 for every pure state on a qubit Q (x) n qudits;
      - for d = 3, E[(-1/2)^{#clicks}] >= 0, where site i "clicks" if A_i B_i is projected onto phi+ (commuting
        measurement) and the state has Schmidt rank <= 2.
    - Minimal relaxations (interior point, exact):
      - {} cut + equalities only: n = 1 gives 0; n = 2 gives -0.13; n = 3 diverges. Positivity alone is far too
        weak.
      - {} cut + coupled Gram + equalities: n = 2 gives 0 (-1.2e-9). No partial-transpose cut is needed at two
        copies. n = 3 is running.
    - The n = 2 interior-point certificate is not sparse: 62/96 source and 30/38 coupled multipliers, total ranks
      116 and 202. No pattern is visible in a maximal-rank solution.
    - Low-rank dual search: factor every multiplier as R R^T, eliminate lambda by projection, L-BFGS on
      ||P_perp(c - A^*(R R^T))||^2.
      - n = 2: relative residual 1e-10 in 3,000 iterations ({} + coupled) and 8e-11 in 2,500 (all cuts).
      - Each gradient costs one forward and one adjoint map, so it scales to n = 4 (~6 s per gradient with all
        cuts, ~3 s with {} + coupled).
      - n = 3 ({} + coupled) is running: relative residual 2e-6 after 1,000 evaluations and still falling.

59. **Zero-family facial reduction of the dual (29 Oct ~17:45-18:10; `allcopy/moment4r_zero_spans.py`,
    `moment4r_thin_zeros.py`, `moment4r_polish.py`).**
    - Complementary slackness: every certificate multiplier Theta_c must annihilate the block images of every zero of
      q_n. So multipliers live in N_c = (span of zero images)^perp.
    - Structure of the zeros (numerical, analytic gradients, q ~ 1e-17):
      - n = 2: most zeros have operator-Schmidt rank 2 across the two sites, so they are not product.
      - n = 3: most zeros are genuinely three-site, with operator-Schmidt rank 4 across every site cut.
      - Every zero found is ALL-THIN: column and row local supports are exactly 2-dimensional at every site, the
        two singular values are equal, and C is non-normal.
      - So zeros seem to occur only when every site is thin. That is the sector covered by the few-thick-sites
        theorem.
    - Size of the reduction (Gram variables, i.e. the sum of r(r+1)/2):
      - n = 2: 9,694 -> 3,902 with product zeros D' (x) R only, -> 2,109 with general zeros (547/662 blocks forced to
        zero).
      - n = 3: 74,678 -> 28,700 with product zeros only. General zeros were running.
      - n = 4: 470,222 -> 161,033 with product zeros only (2,648/4,387 blocks forced to zero).
    - Polish = the small restricted dual: maximise mu_1 s.t. c = sum_c w_c A_c^*(N_c Z_c N_c^T) + B^T mu, Z_c >= 0.
      - n = 1 (general zeros): exact (mu_1 = -9e-15, positive definite Grams, Clarabel).
      - n = 2 (general zeros): SCS solves it in 100 iterations with mu_1 = 6e-12, residual 7e-8, Grams PSD. Clarabel
        fails numerically on the same problem.
      - Facial reduction makes the dual well conditioned. This is the route to n = 3 (independent reproduction) and
        n = 4.
    - Moments of general zeros are computed in the restricted 16-dimensional per-site replica spaces. Checked:
      objective/trace ~1e-16, contrast residual ~1e-14.

60. **Evening 29 Oct (~19:00-20:15): three bugs found, an interior-point pipeline that works.**
    - **BUG 1, the important one: thread-dependent bases.** The symmetry-adapted block bases (`F` matrices) come
      from eigendecompositions with degenerate eigenspaces. With multi-threaded OpenBLAS their choice depends on the
      thread count: fingerprints differ at 1, 4 and 8 threads. Consequence: every N-file, image file and equality basis
      used in a process with a different thread count was expressed in the wrong coordinates. That covers all of today's
      restricted solves and the old `moment4r_eqbasis_n*.npy` and affine caches; those were renamed `*_noncanonical`.
      The full, unrestricted solves were self-consistent within one process and stay valid.
      - Fix: `Problem.__init__` builds everything under `threadpool_limits(1)` and prints a basis fingerprint. It is
        `980e176541c3` at n = 3, `2c4cea58addc` at n = 2 and `371c46f6d1b5` at n = 4.
    - **BUG 2: per-image span thresholds.** In blocks that a zero leaves exactly at zero, the image is pure rounding
      noise, and normalising by that image's own maximum turned the noise into "span" directions. Those blocks were
      wrongly killed. The fix is one global scale per zero, in all span builders.
    - **BUG 3: inexact zeros.** L-BFGS zeros sit about 1e-7 from the zero set. Gauss-Newton on the critical-point
      system Phi(AB*)B = 0, Phi(AB*)*A = 0 (`moment4r_refine.py`) reaches residual ~5e-17 in 2-3 steps.
    - **Span threshold rule.** A kept direction mixes with noise directions at about 1e-15/tau. Mixing with genuine
      zero-image directions is harmless. So use tau = 1e-7 relative to the global scale; leftover under-reduction is
      removed by the IPM loop.
    - **Check against the published n = 3 certificate.** With tau = 1e-7, thin + product zeros kill exactly 36/100
      coupled blocks, as many as the anonymous exact certificate has zero coupled multipliers (64 nonzero).
    - **New tools.**
      - `moment4r_ipm.py`: dense-Schur NT primal-dual IPM with Mehrotra correction. It reports a RIGOROUS bound for
        the full relaxation, LB = mu_1 - |res| sqrt 17, valid for any choice of ranges.
      - `moment4r_reduce_from_ipm.py`: keeps eigendirections of the certificate whose CONTRIBUTION
        lambda |Zmat_c svec(vv^T)| exceeds tau |ct|. Eigenvalue thresholds fail because block scales differ by about
        1e8.
      - `moment4r_fr_loop.sh`: iterates the two scripts above.
      - `moment4r_build_zmat.py`: batched builder, about 5x faster at n = 3, for n = 4.
      - `moment4r_spans_from_imgs.py`: recomputes spans offline.
    - **n = 2 in canonical bases:** first IPM pass gives min Gram eigenvalue +2.5e-3, residual 4e-11, LB -1.6e-10.
    - **n = 3 FULL unreduced IPM (valid):** LB -3.05e-4 before a numerical breakdown at relgap 1e-4. The relaxation
      is degenerate on both sides, so this is not informative beyond that.
61. **Certificate anatomy at n = 2, 3, and the non-thin zeros (29 Oct ~21:00; `allcopy/cert_structure.py`).**
    - **Certificate use per cut.** Allowed = blocks surviving the zero reduction; used = blocks with a nonzero
      multiplier after the contribution test.
      - Every cut is used.
      - (0,1) cuts are used sparsely. At n = 3: 31:(0,1) 39/170, 22:(0,1) 22/127. At n = 2: 22/69 and 13/48.
      - Coupled blocks used at n = 3: 64/100, exactly the published certificate's count.
      - Blocks used at n = 3: 717 (653 cut + 64 coupled). The published certificate has 716 (652 + 64).
    - **Non-thin zeros exist.** About 15% of the refined n = 3 zeros are NOT all-thin. Projecting onto the top-2 local
      supports moves C by ~10%, yet the projection is again a zero (q ~ 1e-17). So zeros come in families that
      retract onto thin zeros.
    - **Reformulation.** Thin C reduce to a qubit form with contraction overlaps O_j = F_j^dag E_j, already covered by
      the "column dimension <= 2 at every site" result. The open content is how thickness interacts with q_n.
62. **ALL-N LEAD (29 Oct ~21:15-21:45): "no collective gain" past the endpoint (`allcopy/uniform/`).**
    - **Reformulations (exact).**
      - q_n >= 0 on rank 2 <=> (psi^{(x)n} (x) id_2)(|alpha><alpha|) >= 0 for all alpha in (C^3)^{(x)n} (x) C^2, with
        psi(X) = Tr(X) I - X/2. Explicitly, M_alpha = sum_J (-1/2)^|J| rho_{J+aux} (x) I_{J^c} >= 0.
      - psi is co-CP: psi o T = (5/2) times a Werner-Holevo-type channel with parameter 1/2.
      - Click generating function G_C(t) = E[t^|S|] = sum_J (t-1)^|J| ||Tr_J C||^2 / (3^|J| ||C||^2). q_n/||C||^2 =
        G_C(-1/2); Werner parameter a = (t-1)/3.
      - Per-site superoperator P_0 - P_I/2 = (1/4) id + (3/4) Rt, where Rt(X) = X - (2/3) Tr(X) I is an HS reflection. So
        q_n = E_K <C, Rt_K C>, with K a random subset (each site independently with probability 3/4).
    - **Exact compression identity.** For Haar-random rank-2 projectors Pi on site i (two-sided):
      E_Pi[q_n(Pi_i C Pi_i)] = (3/8) <C, (P_0^{(i)} (x) Phi_rest) C>, hence
      q_n(C) = (8/3) E_Pi[q_n(Pi_i C Pi_i)] - (1/6) q_{n-1}(Tr_i C).
      One-sided rank-2 compression gives factor 5/8 on P_0, rank-1 compression gives (1/24)(P_0 + 4 P_I). Checked on
      D' (x) R. Compressions kill the identity (click) channel; the deficit sits in q_{n-1}(Tr_i C).
    - **NEW NUMERICAL FACT (P).** For t below -1/2 (Werner a < -1/2, one copy already distillable),
      min over rank-2 C of G_C(t) = 1 + (2/3)(t - 1), the value of the single-site product D' (x) (click-free rank-1).
      - Checked: n = 1..4 at t = -0.52, -0.6, -0.8, -1.1, -1.5 (n = 2, 3); n = 4 at t = -1; n = 5 at t = -0.52.
      - All 4-10 random starts per case agree to 6 digits; ratio to the product value 1.0000.
      - Meaning: NO collective gain. Just past the endpoint, n copies are exactly as negative as one copy. At t = -1/2
        (P) is the endpoint conjecture itself, so (P) is a one-parameter strengthening (envelope: every zero has
        G'_C(-1/2) <= 2/3; GHZ_n has (2n/3) 2^{1-n}).
    - **Thinning form of (P).** Keep each click independently with probability theta = (1 - t)/2. Then (P) <=>
      P(#kept clicks odd) <= (2/3) theta. The endpoint is theta = 3/4 (P(odd) <= 1/2).
    - **PARITY CONJECTURE (theta = 1).** P_C(|S| odd) <= 2/3 for every rank-2 C on any number of qutrit sites, i.e.
      max over SR-2 psi of <psi|Pi_odd|psi> = 2/3, with Pi_odd = (I - R^{(x)n})/2 and R = I - 2P+ a reflection.
      - True at n = 1 (SR-2 fidelity bound) and at n = 2 (from the two-copy hull: 2 p_1 + p_2 <= 4/3).
      - Numerically true at n = 3, 4.
      - The naive one-site induction fails, as does the q-recursion: the conditioned remainder has SR <= 6.
    - **Dead routes.**
      - Real-rootedness / Poisson-binomial structure of G_C fails for most random C.
      - Local-marginal LPs cannot work: the "exactly one click" distribution passes every k-marginal test for
        k <= 2n/3 but has G(-1/2) = -1/2. W-type structure is what must be excluded globally.
    - **GHZ.** C = sum_r |r><r|^{(x)n} gives q_n = 2^{-n}(1 + (-1)^n), an exact zero for every odd n. Its click moments
      coincide with those of the product zero D' (x) |Phi_2><Phi_2|.
    - **Click-moment hulls.**
      - n = 2: vertices (M1, M2) = (0,0), (4/9,2/9), (1,2/9), (2/3,0). Facets: M2 >= 0, M2 <= 2/9, M2 <= M1/2, and q.
      - n = 3: vertices found (units 1/27): (0,0,0), (9,6,2), (12,6,0), (18,0,0), (27,6,0), (36,15,2). The q = 0 face
        is spanned by product-zero click vectors. A dense sweep is running (click_n3_dense.log).
63. **Multiplicativity conjecture (Q') and monogamy (29 Oct ~21:30-22:00; `allcopy/uniform/`).**
    - **(Q').** For s in [0, 3/2]: min over SR-2 psi of <psi|(I - s P+)^{(x)n}|psi> = (1 - 2s/3)(1 - s/3)^{n-1}.
      - Equivalently, for t in [-1/2, 1]: min over rank-2 C of G_C(t) = ((1+2t)/3)((t+2)/3)^{n-1}.
      - The minimizer is FULLY PRODUCT: D' (x) |0><0|^{(x)(n-1)}.
      - Checked to 1e-16 at n = 2, 3, t = -0.4, -0.25, 0, 0.5 (`product_minimizer_test.py`). The rank-1 minimum is the
        product ((t+2)/3)^m, which is the known rank-1 operator inequality.
      - The endpoint conjecture is the boundary case s = 3/2. Together with (P) (s > 3/2) this is a full
        "no collective gain" picture.
    - **First-order form (s -> 0): sum_i ||Tr_i C||^2 <= (n+1) ||C||^2 for rank-2 C.** Sharp at D' (x) product; numerically
      max = n+1 at n = 2, 3, 4.
      - It follows from the aux-qubit MONOGAMY: for a pure alpha on (sites) (x) C^2 with maximally mixed aux,
        sum_i lambda_max(rho_{i,aux}) <= (n+1)/2. Numerically max = (n+1)/2 at n = 2, 3, 4.
      - Proof route: Tr[rho^a rho^b] <= lambda_max(rho^a) Tr rho^b, plus ||Tr_i C||^2 = Tr[R^alpha_{i,aux} R^beta_{i,aux}].
      - Possibly a known singlet-fraction monogamy; not yet proved here.
    - **Dead routes.**
      - Integrating the derivative condition (DC_u) fails: max Y_u = 2/3 for every u, attained at D' (x) click-free.
      - "Mixture of independent clicks" fails at the n = 2 vertex (7/9, 0, 2/9), which is harmless (q = 5/6).
    - **n = 3 click hull (380 directions + GHZ).**
      - Vertices (x27): (0,0,0), (9,6,2), (12,6,0), (18,0,0), (18,6,2), (18,7.5,0), (24,7,2), (27,6,0), (36,15,2).
      - The q-functional is a facet. Its zero vertices are all product zeros D' (x) |u><u|: u = |00> (36,15,2),
        u = |Phi_3> (24,7,2), u traceless (18,0,0), u = |0>|e> (27,6,0). GHZ_3 lies on that face.
64. **(Q') at n = 4, and failed proof architectures (29 Oct ~21:45).**
    - **(Q') at n = 4** holds to 1e-16 at t = -0.45, -0.25, 0. The unrestricted minimum equals the fully product value
      ((1+2t)/3)((t+2)/3)^3. So (Q') is numerically exact for n = 2, 3, 4 on t in [-0.45, 0.5], and (P) for n <= 5
      just below -1/2.
    - **Tail form.** Since G_C(1) = 1, G_C(t) - G*(t) = (1 - t) H_C(t) with
      H_C(t) = sum_j t^j Delta_j and Delta_j = P(K* > j) - P(K_C > j), where K* = Bern(2/3) + (n-1) Bern(1/3)
      independent.
      - At t = 1: the monogamy inequality E[K] <= (n+1)/3.
      - At t = 0: P(K = 0) >= (1/3)(2/3)^{n-1}.
      - At t = -1/2: the endpoint.
      - Sufficient for the endpoint: Delta_j >= 0 and Delta_{2k+1} <= 2 Delta_{2k} (untested).
    - **Dead: EGS** ("exists a good site": some i with q_{N-1}(Tr_i C) <= sum_xy q_{N-1}(C_xy)). It would give (Q') by
      one-site peeling, via q_N = sum_xy q_{N-1}(C_xy) - (s/3) q_{N-1}(Tr_i C), but it fails:
      - N = 2: min_C max_i E_i = -1/2, at an anti-correlated 2-site zero (each site clicks with probability 1/3, never
        both);
      - N = 3: -1/3 (GHZ-like).
      One-site peeling cannot see genuinely multi-site zeros.
    - **Dead: derivative integration (DC_u), and mixtures of independent clicks** (item 63).
    - **Lemma K2 (open, numerically sharp).** lambda_1 + lambda_2 of S = sum_i I_i (x) |zeta_i><zeta_i| is <= n+1, for
      d = 2, 3 and n = 3, 4. This is equivalent to the monogamy lemma, via purification duality and Ky Fan.
      - lambda_2 <= 1 is FALSE (about 2 at n = 3).
      - Pairwise principal-angle bounds (||M_ij||_HS <= 1) are insufficient: an unrealizable block configuration gives
        2 sqrt 2. The proof needs the multipartite consistency of the zeta's.
    - **Novelty of (Q') unverified.** DiVincenzo-Shor-Smolin-Terhal-Thapliyal 2000 and Shor-Smolin-Terhal
      quant-ph/0010054 do not state it in their abstracts; the full texts are not read.
65. **Literature: Chattopadhyay-Sarkar, quant-ph/0609050 (2006), read 29 Oct ~21:50.**
    - **Versions.**
      - v1: "Bound Entangled States With Negative Partial Transpose Exist!".
      - v3: "NPT Bound Entanglement - The Problem Revisited", which retracts v1 to a conditional statement; the problem
        stays open.
      - Their family rho(alpha) ~ (1+alpha) I - alpha F is exactly the NPT Werner family; alpha = 1 is our endpoint
        a = -1/2.
    - **v1 argument.** The assumption: any SR-2 state on two copies with <I (x) P+> > 1 (unnormalised P+, so 1 is the
      SR-1 maximum) must be exactly phi (x) psi. FALSE by continuity: small cross-copy perturbations keep <> > 1. They
      dropped it in v2/v3.
    - **Moment bounds (assumptions in v3, with numerics).** (m): sum_{|J|=m} <P+_J> <= 2 C(n-1,m-1) + C(n-1,m),
      i.e. every binomial moment M_m of the click count is <= that of the product optimum
      K* = Bern(2/d) + (n-1) Bern(1/d).
      - (i) (m = 1) IS OUR FIRST-ORDER INEQUALITY: sum_i ||Tr_i C||^2 <= (n+1) ||C||^2 for rank-2 C. Our numerics make it
        sharp for n = 2..4, and we prove it at n = 2 via Ky Fan. The all-n proof is open; route: monogamy lemma K2,
        item 64.
      - CREDIT THEM for (i) if we ever prove it.
      - Our n = 3 hull satisfies their bounds with equality at D' (x) |00><00| (M = (36,15,2)/27).
    - **Why the moment bounds cannot close the argument.** <(2I - P+)^{(x)n}> = sum_m 2^{n-m} (-1)^m sum_{|J|=m} <P+_J>.
      Upper bounds control only the odd-m terms; even-m terms need LOWER bounds.
      - Explicit failure at n = 2: (M1, M2) = (1, 0) satisfies all their bounds but q = 1 - 1.5 + 0 = -1/2. It is
        excluded only by the joint constraint, which is exactly the two-copy theorem (2026).
      - v3 concedes this: positivity is shown only on the "optimal set" attaining all bounds, plus a conjecture that this
        suffices.
    - **Section 3** (a combinatorial property of rho^{(x)N} in the computational basis) only shows nonnegativity for SR-2
      states written in that basis; they say so.
    - **Relation to (Q').** (Q') (our multiplicativity: G_C(t) >= G*(t) on [-1/2, 1]) implies their (i) (first derivative
      at t = 1) and the endpoint. Their bounds neither imply nor are implied by (Q'). They never state multiplicativity at
      negative t, or (P).
66. **(Q') at n = 5; superadditivity refuted; monogamy-lemma reductions (29 Oct ~22:00-22:15).**
    - **(Q') at n = 5, t = -0.45:** unrestricted min 2.375311e-3 = product prediction (diff 4e-16). (Q') is numerically
      exact for n = 2..5 near the endpoint.
    - **Superadditivity of mu(X) = lambda_max(rho_{X,aux}) - 1/2 is FALSE.**
      - Our numerics: the defect reaches ~1.0 with an environment.
      - External exact example (user relayed another AI's message; verified here): u = (|000> + |110>)/sqrt2,
        v = (|000> + |101>)/sqrt2 on A X Y, rho = (|u><u| + |v><v|)/2. Then rho_A = I/2,
        lambda_max(AX) = lambda_max(AY) = (3 + sqrt5)/8, lambda_max(AXY) = 3/4, defect (sqrt5 - 2)/4. After
        purifying with a qubit Z, lambda_max(AZ) = 1/2 and sum (2 lambda - 1) = (sqrt5 - 1)/2 < 1, so the lemma holds
        there.
    - **Monogamy lemma reductions.**
      - (a) Reduction to QUBIT sites: each phi_i has Schmidt rank <= 2; the dual operator is block diagonal over
        S_i (+) S_i^perp, and the all-qubit block dominates.
      - (b) Dual form ("central spin"): for all two-qubit pure phi_i there is a field b such that
        lambda_max(sum_i |phi_i><phi_i|_{i,aux} - b.sigma_aux) <= (n+1)/2.
        - If all phi_i are maximally entangled, the aux unitary moves to the site side (V^T trick), giving the
          Heisenberg star (n - sigma_a.S)/4 with lambda_max = (n+1)/2 exactly (total spin n/2).
        - Product phi_i: field b = -((n-1)/2) e works.
        - Naive split into "max-entangled + product" parts loses up to 1.207n; needs exact accounting.
      - (c) The first-order form of (Q') is lambda_max(sum_i rho^alpha_{i,aux} (x) I_rest) <= (n+1)/2, equivalent to
        C-S Assumption (i). The PSD special case is the purity monogamy sum_i Tr rho_{i,aux}^2 <= (n+1)/2, tight on
        Phi_{1a} (x) product.
    - **n = 4 four-replica data** verified at rows 6000, 10800, 12450, 13990 (<= 4e-15). The streaming IPM started
      22:04 (ipm_n4_c.log).
67. **First-order inequality, PSD case = a quantum-code enumerator bound (29 Oct ~22:20).**
    - For C = P_W/2 (W a 2-dim subspace of n qubits, i.e. a K = 2 code), C-S Assumption (i) is exactly
      B_1 = K^{-1} sum_{wt E = 1} Tr(E P E^+ P) <= n + 2 (Shor-Laflamme enumerator).
      - Equivalently sum_i ||Tr_i P||^2 <= 2(n+1), or sum_i [pi_i^(0) + pi_i^(1) + 2||X_i||_2^2] <= 2n + 2, with pi
        the single-site purities of an orthonormal basis w_0, w_1 of W and X_i = Tr_{not i}(|w_0><w_1|).
      - Equality for the product code (qubit (x) |0..0>); the GHZ code gives n.
    - **LP bound** (MacWilliams B = K A((x+3y)/2, (x-y)/2), shadow >= 0, B_j >= A_j): max B_1 = 4, 5 at n = 2, 3 (TIGHT,
      so the PSD case is proved there by LP), but 6.25 at n = 4 and 17.78 at n = 14 (~1.27n). Standard LP bounds are
      insufficient for n >= 4; rank-2-specific / SDP constraints would be needed.
    - `allcopy/uniform/code_lp_B1.py`.
68. **Song-Chen two-copy proof vs n copies (29 Oct ~22:30; lit/2607.23416.txt, `allcopy/uniform/sc_lemma4_n.py`).**
    - Their Prop 2: q_2(C) = [P-- terms >= 0] + ||P++ w||^2 - (1/2) ||P_{Sym^2 S} w||^2, with C = sum_r |x_r><e_r|,
      S = span(e), w = e1 x2 - e2 x1.
      - By their (A4)-(A5), ||P_{Sym^2 S} w||^2 = ||G||^2 - |Tr G|^2/2 = q_1(P_S C P_S): the single-copy form of the
        compression of C to its row space.
      - Lemma 4: ||P_{Sym^2 R} xi||^2 <= 2 ||P++ xi||^2 for xi in R (x) H. Their outlook: for n copies the 2^{n-1}
        even-parity sectors must be controlled "collectively in a spectator-stable way".
    - **NEW (numerical, exact constants).** The naive n-copy Lemma 4 holds with constant 2^{n-1}:
      max ||P_{Sym^2 R} xi||^2 / ||P_{+...+} xi||^2 = 2 (n = 2, d = 3), 4 (n = 3, d = 2 and 3).
      - At the endpoint the all-symmetric sector weight in K = (x)(I - F_k/2) is 2^{-n}, so the product
        2^{n-1} * 2^{-n} = 1/2 is n-independent. This is a hint that a spectator-stable generalization might balance.
    - **General sector form.** q = sum_sigma k_sigma A_sigma - (1/2) sum_sigma k_sigma B_sigma, with
      k_sigma = (1 - s/3)^{#+} (1 + s/3)^{#-}, A_sigma = ||P_s u11||^2 + ||P_s u22||^2 + (1/2)||P_s (u12 + u21)||^2,
      B_sigma = ||P_s (u12 - u21)||^2, u_rs = x_r (x) e_s.
      - Next step: find the n-copy analogue of Prop 2 by fitting q_n against sector invariants numerically, then test a
        w-only reduction.
69. **(Q') at n = 6** (t = -0.45; 729-dim sites): unrestricted min 1.227244e-3 = fully product prediction (diff 6e-16;
    3 random starts). (Q') is numerically exact for n = 2..6 near the endpoint.
    - Operator form used: (Q') <=> lambda_min( sum_J (-s/3)^|J| rho^alpha_{J+aux} (x) I_{J^c} ) >= (1/2)(1 - 2s/3)(1 - s/3)^{n-1}
      for all pure alpha with maximally mixed qubit aux.
    - Binomial view: psi_s = (1 - s/3) Tr(.)I + (s/3) R, with R the reduction map. R is NOT 2-positive at d = 3, so no
      termwise proof; only the mixture can work, consistent with the a = -1 antisymmetric state being distillable.
70. **n-copy Song-Chen decomposition by exact fitting (29 Oct ~22:40; `allcopy/uniform/sc_decomp_fit.py`).**
    - Invariants: a_sigma (label-symmetric sector norms), b_sigma = ||P_sigma w||^2, c = ||P_{Sym^2 S} w||^2.
    - **n = 2:** exact identity family of dimension 2. The minimal-gamma nonnegative member is EXACTLY Song-Chen Prop 2:
      q_2 = 2 a_{--} + b_{++} - c/2. The method recovers their structure from scratch.
    - **n = 3:** q_3 is an exact combination (residual 1.6e-12; family of dimension 2), but NO member has all a, b >= 0
      with a single -gamma c.
      - Requiring only a >= 0, the best w-only form Q_w = sum beta b - gamma c still has min -0.53 over (S, w).
      - b_{---} carries a large negative weight (-1.51).
      - So the two-copy mechanism (one negative term, one lemma) does not extend with these invariants. Richer
        sector-resolved S (x) S invariants would be needed. This matches Song-Chen's "coupled obstruction terms" remark.
71. **n = 3 decomposition: structural negative.**
    - With 16 extra sector-resolved invariants (cSS_sigma = ||P_sigma (P_S (x) P_S) w||^2, cHS_sigma =
      ||P_sigma (I (x) P_S) w||^2), the identity family has dimension 12. Still NO member with a >= 0, b >= 0 and only
      S-projected negative terms.
    - So at n = 3 some full-w sector norm ||P_sigma w||^2 must carry a negative coefficient. The obstruction cannot be
      confined to the S (x) S part.
    - The Song-Chen mechanism (manifest positives plus one Sym^2 S lemma) does not extend with these invariant families.
      Any n-copy proof needs control of several full-w sector terms at once.
72. **Late 29 Oct (22:40-00:00): n = 7, the stalled four-copy run, the competition, and Han-type reductions.**
    - **(Q') at n = 7** (t = -0.45): unrestricted min 6.340761e-4 = fully product prediction (diff 2e-15). (Q') is
      numerically exact for n = 2..7.
    - **n = 4 four-replica IPM STOPPED** (PID 69980) at iteration 7. Step sizes fell from 0.4 to 0.07, mu rose, and
      pinf/dinf stalled near 200 while the dual side diverged (-3.6e8). The restricted face is probably infeasible.
      - This is consistent with Tomar (below), who gets only alpha >= -0.4979 at four copies, d = 3, from
        fourth-moment relaxations. The four-replica level may not reach the exact endpoint at n = 4.
      - Not pursued: four copies do not settle all-copy (user, 29 Oct).
    - **COMPETITOR: T. S. Tomar, two Zenodo records dated 2026-10-28.**
      - 23718035, "Undistillability of Werner states from three, four and five copies":
        - three copies at the exact endpoint for every d (fourth-moment SDP certificates; Lean for d = 3..8);
        - four copies: alpha >= -79/160 for all d, -4979/10000 for d = 3;
        - five copies: -9/20 for all d, -47/100 for d = 3;
        - k >= 6: -11/(5k).
      - 23718037, "Equality cases and every-copy results for the Werner endpoint inequality":
        - two-copy equality cases classified;
        - EP_k at the endpoint for ALL k on the class ran C = span{f0 in V0, f1 in V1}, with V_c = span{c^k, single flips
          to 2}, co-range arbitrary;
        - if EP_{k-1} holds and EP_k fails, there is a zero at some t < 1/2 that is thick at EVERY copy (copy removal via
          the Gurvits-Barnum ball);
        - Conjecture 7.1: m_k(V) >= 2^{-k} min_l lambda_3^{(l)}(V);
        - "the endpoint inequality is open from four copies on". They do NOT state multiplicativity (Q').
      - Also on Zenodo: Anonymous 23134454 (three copies, d = 3), Wang 23178611 (dimension lifting), Washburn 22680120.
      - Saved to lit/tomar_2026/ (PDFs + txt).
      - openai/math: only "Entanglement with zero distillable secret key in local dimension ten" (bound key; a different
        problem). No all-n NPT claim anywhere as of 29 Oct.
    - **Jorquera-Kolla-Kordonowy-Sandhu-Wayland, Quantum 10, 2088 (2026), arXiv 2410.15544, Prop. 3.6.**
      - Star bound for projectors onto MAXIMALLY entangled pairs: sum_{b in S} <h_ab> <= (|S| + d - 1)/d.
      - SOS certificate: {EPR_1a, EPR_1b} = (1/d)(EPR_1a + EPR_1b) - (2(d-1)/d^2) P with P a projector, so
        H^2 <= ((n+d-2)/d) H.
      - At d = 2 this is the EPR case of our monogamy lemma, with constant (n+1)/2.
      - The general (non-maximally-entangled) case needs a field on the centre. Central-spin form:
        min_w lambda_max(sum_i h_i + w.sig_a) <= n + 2 with h_i = -[c_i sig_a^perp.sig_i^perp + (m_i.sig_i)(m_i.sig_a + s_i)]
        and (c_i, s_i) = (cos 2th, sin 2th). Numerically true (`star_spin_form.py`, n <= 4).
      - Failed explicit certificates: Y = sum P^2 + max det I; ((n+1)/n) sum P^2; the distinguished-leaf
        (Tr P*) P* + sum_{i!=*} P_i^2; the field w = -sum s_i m_i.
      - Convexity in u = (cos 2th, sin 2th) with polygon vertices fails: outside vertices give v = 3.41 > 3 at n = 2
        (`star_vertex_test.py`).
    - **Reduction of the first-order lemma (C-S Assumption (i)) to its PSD case (proof sketch, exact).**
      - Use GL(2) on the aux (X -> (1 (x) T) X, Y -> (1 (x) T^{-*}) Y leaves C fixed) to make rho^X_a = rho^Y_a = sigma.
      - Then ||Tr_i C||^2 = Tr(rho^X_{ia} rho^Y_{ia}) <= (1/2)[Tr(rho^X_{ia})^2 + Tr(rho^Y_{ia})^2].
      - So the PSD case, sum_i Tr[(Tr_i rho)^2] <= (n+1) Tr rho^2 for rank-2 states rho, implies the general rank-2 case.
    - **First-order Han inequality (numerically true for EVERY rank; `han_purity_test.py`):**
      sum_i Tr[(Tr_i rho)^2] <= 1 + (n-1) Tr rho^2 for every state on n parties.
      - Rank 2 has Tr rho^2 >= 1/2, so it implies the PSD case and hence C-S Assumption (i) for all n.
      - n = 2 is Tsallis-2 subadditivity: F_A + F_B - F_A F_B = 1 - 4 P_A^A P_A^B <= 1.
      - The classical version holds pointwise (Hamming distance). For separable states it holds via product
        decompositions: f(c) = 1 + (n-1) prod c - sum_i prod_{j!=i} c_j >= 0 is multilinear and >= 0 at vertices.
      - Sector form: Z = sum_m z_m Pi_m with z_m = 1 + (-1)^m (2m-1) = (0, 0, 4, -4, 8, -8, ...); Z = F G with
        G = 4 floor(m/2) >= 0. Not PSD + F*SEP (twirl argument: s_0 = 0 is impossible).
    - **All-order Han: FALSE in general, numerically TRUE for rank 2 (`quantum_han_all_order.py`).**
      - The classical pointwise bound: sum_J a^|J| Tr[(Tr_J rho)^2] >= (1+a)^{n-1} (Tr rho^2 + a) for a in [-1/2, 0].
      - At a = -1/2, for rank 2, this is q_n(rho) >= 2^{-n} (sigma_1 - sigma_2)^2: the PSD case of the endpoint with a
        sharp margin (tight on D' (x) product).
      - Violator (n = 3, d = 3): rho = (I/3) (x) Phi_3 (rank 3), F = -1/9.
      - Rank-2 tests at n = 3, 4, 5 (d = 2, 3): min F -> 0+.
      - Separable states satisfy it for every rank: 1 + prod(2c_i - 1) - 2 prod c_i >= 0 at all vertices.
    - **Endpoint restricted to Hermitian rank-2 C <=> the 4x4 form of Phi = phi^{(x)n} on Herm(U) is PSD for every
      plane U.** The PSD-only case is Lorentz-cone copositivity (S-lemma: A_U >= lambda_U J).
73. **First-order lemma: a clean chain down to one spectral conjecture (30 Oct ~00:30; `allcopy/uniform/`).**
    - Chain (each arrow proved here):
      **(SPEC)** for every pure phi on n sites, lambda_1 + lambda_2 of G_phi := sum_i Tr_i(|phi><phi|) (x) I_i is <= n+1
      => **(T-min)** for orthonormal phi, psi: T := sum_i ||Tr_{not i}(phi psi^*)||^2 <= 1 + B_phi,
         with B_phi = sum_i (1 - Tr rho^phi_i^2). Note T = <psi|G_phi|psi> and <phi|G_phi|phi> = n - B_phi.
      => **rank-2 first-order Han**: T <= 1 + sqrt(B_phi B_psi), i.e. sum_i Tr[(Tr_i rho)^2] <= 1 + (n-1) Tr rho^2 for
         rank-2 rho (copositivity of [[B_phi, 1-T], [1-T, B_psi]]; min(B) <= sqrt(B B))
      => **purity monogamy**: sum_i Tr rho_{ia}^2 <= (n+1) Tr rho_a^2 for pure states on n sites (x) qubit a
      => **first-order inequality** (C-S Assumption (i)) for ALL rank-2 C, via the GL(2) + Cauchy-Schwarz reduction
         (item 72).
    - Numerics (L-BFGS, many starts): (SPEC) max lambda_1 + lambda_2 = n+1 exactly, for (n,d) = (2,2) (3,2) (2,3)
      (3,3) (4,2) (5,2) (4,3) (`g_phi_test.py`). (T-min) max excess -1e-10 (`pair_transition_test.py`). Tight on
      product phi (eigenvalues n, 1, 1, ...) and on (product, W) pairs.
    - Equivalent forms of (SPEC):
      - lambda_max(sum_i Tr_i(P_U) (x) I_i) <= n+1 for every rank-2 projector P_U;
      - (lambda-Han) lambda_max(sum_i Tr_i(rho) (x) I_i) <= 1 + (n-1) lambda_max(rho) at rho = P_U/2.
      - The general lambda-Han is equivalent to the Ky Fan bounds lambda_1 + ... + lambda_k (G_phi) <= n + k - 1 for
        all k, i.e. spec(G_phi) weakly majorised by (n, 1, 1, ...).
    - Proof status: n = 2 done by hand (T <= p_1 + p_2, the top two Schmidt coefficients; then 2 sum p^2 + p_1 + p_2
      <= 3). The product case is a counting argument (orthogonality sits at one site). The general n case is OPEN.
    - Dead routes for these purity inequalities:
      - subadditivity alone, as an LP over all splittings: gives 3 instead of 1 at n = 3 (`han_from_sa_lp.py`);
      - conditional shadows Tr[(rho x rho) P_A^K F_L] can be negative (-1/16 at rank 2; `cond_shadow_test.py`);
      - PSD + F*SEP certificates (twirl argument).
74. **Spectral forms: what is true, what is false (30 Oct ~00:30-01:00).**
    - **(EXC) TRUE numerically:** Tr(G_phi - 1)_+ <= n-1 for every pure phi (`g_phi_excess.py`; n <= 5, d = 2, 3; tight
      at product phi, spectrum (n, 1, 1, ...)). Equivalent to spec(G_phi) weakly majorised by (n, 1, 1, ...), and to
      lambda_max(sum_i Tr_i(A) (x) I_i) <= Tr A + (n-1) ||A|| for all 0 <= A <= 1.
    - **n = 2 proof (one line):** lambda_max(A_X) + lambda_max(A_Y) = Tr[A(|x><x| (x) 1 + 1 (x) |y><y|)]
      = Tr[A R] + <xy|A|xy> <= Tr A + ||A||, where R = projector onto span(x (x) C, C (x) y).
    - **(K-EXC) FALSE:** with ARBITRARY zeta_i on the complements, S = sum_i 1_i (x) |zeta_i><zeta_i| reaches
      Tr(S-1)_+ = 2.1213 (n = 3), 3.2361 (n = 4), 4.3723 (n = 5) > n-1 (`k_exc_test.py`).
      - So subadditivity lambda_max(sum D_i A) <= sum lambda_max(Tr_i A) is too lossy for all Ky Fan levels together.
      - The k = 2 level survives: lambda_1 + lambda_2 of S <= n+1 (this is old Lemma K2, i.e. the monogamy lemma), and
        K2 => (SPEC) via lambda_max(G(P)) <= sum_i lambda_max(Tr_i P).
    - **(E-min) FALSE at the endpoint:** lambda_min(Q_v on v^perp) + <v|Q_v|v> reaches -0.0743 at n = 3, 4
      (Q_v = sum_J (-1/2)^|J| Tr_J(vv^*) (x) I_J; `e_min_test.py`). It holds at n = 2.
      - So the PSD endpoint does NOT reduce to a single-state spectral bound. It needs the geometric-mean 2x2 coupling
        (GHZ-type pairs). First order does reduce (T-min).
75. **Proof attempts for (SPEC)/(EXC) and the purity Han inequality (30 Oct ~01:00-01:50).**
    - **Spectator version holds numerically:** for pure phi on [n] (x) S, sum_i rho_{(n u S) minus i} (x) 1_i has
      Tr(G-1)_+ <= n-1 and lambda_1 + lambda_2 <= n+1 (n <= 3, s <= 4; `g_phi_spectator.py`). Consistent with an
      induction on n, but the naive step (lambda_max subadditivity) loses a factor d.
    - **Schmidt-dephasing certificate FAILS:** G <= 1 + (n-1) sigma with sigma = average over cuts of the Schmidt-dephased
      phi gives min eig -0.5 (n = 3) and -1 (n = 4) (`schmidt_deph_cert.py`). It works for product and GHZ phi only.
    - **Slack structure:** n-1 - Tr(G-1)_+ is 0 only at product phi. GHZ and W have slack 1. Random phi have slack ~0.6-1.5
      (`g_phi_structure.py`).
    - **Certificate classes that cannot prove purity Han for n >= 3 (twirl argument):** two-copy PSD operators plus
      F*(Choi^Gamma of CP maps), i.e. "PSD + CP superoperator". After the U(x)U twirl per site, every such term has a
      strictly positive all-symmetric (m = 0) coefficient. The target Z has z_0 = 0 and z_3 < 0.
      - A proof needs degree >= 3 structure (rho^{(x)3}, rank or positivity beyond two copies), or an operator-convexity
        argument.
    - **Uhlmann relaxation (untested as a theorem):** (SPEC) follows from sum_i F(rho^phi_{not i}, rho^X_{not i}) <= (n+1)/2
      (X = qubit purification of P/2). This is a no-splitting monogamy: the aux cannot be split off two different sites
      with high fidelity. Tight on D' (x) product.
    - Literature: no source found for sum_i Tr rho_{[n] minus i}^2 <= 1 + (n-1) Tr rho^2. Searched:
      - Morelli-Kloeckl-Eltschka-Siewert-Huber 1903.11887: dimension-sharp linear-entropy SSA, not this;
      - Audenaert 2007: Tsallis subadditivity (the n = 2 case).
76. **First-order lemma, 30 Oct (~01:10-01:55): sharper forms, more dead certificates (`allcopy/monogamy/`).**
    - **Weakest sufficient statement for C-S (i).** The GL(2)+CS reduction only needs purity monogamy
      sum_i Tr rho_{ia}^2 <= (n+1) Tr rho_a^2 (qubit a), i.e. for rank-2 rho: sum_i Tr[(Tr_i rho)^2] <= (n+1) Tr rho^2.
      In eigenvector form (W'): T(v1,v2) <= sqrt((1+B_1)(1+B_2)) for orthonormal v1, v2, where
      T(v1,v2) = sum_i ||(v1 v2^*)_i||^2 (single-site marginals) and B_v = sum_i (1 - Tr rho_i(v)^2).
      (W') <= Han (T <= 1 + sqrt(B1 B2)) <= T-min (T <= 1 + min B).
    - **T-min = COV = a local uncertainty relation (exact equivalences).**
      - COV: Var_phi(sum_i O_i) <= (1 + B_phi) sum_i ||O_i||_HS^2 for local O_i (P_perp G_phi P_perp is the frame
        operator of the fluctuation vectors (O - <O>) phi).
      - With Gamma = covariance matrix of an HS-orthonormal traceless local basis: Tr Gamma = n(d-1) + B, so T-min is
        lambda_max(Gamma) <= Tr Gamma - n(d-1) + 1: dropping ANY one collective direction leaves total variance
        >= n(d-1) - 1. Qubits: lambda_max(Gamma_Pauli) <= 2 + sum_i tau_i (one-tangles).
      - It is also lambda_max(sum_i Tr_i(rho_{0i}^2)) <= (n+1)/4 on the aux qubit when rho_0 = I/2 (K2 implies it via
        Tr_i(rho^2) <= lambda_max(rho) Tr_i rho).
    - **Sharp constant:** sup_phi (lambda_max(P_perp G P_perp) - 1)/B_phi = (n-2)/n (0.33333 at n=3, 0.5 at n=4,
      attained by GHZ). Legendre scans: maximisers only at product (B=0) and GHZ (B=n/2), so the upper envelope is the
      line 1 + (n-2)B/n. lambda <= max(1, B) is FALSE (excess 0.32 at n=3). `tmin_ratio.py`, `tmin_envelope.py`.
    - **COV holds for MIXED states** too (n = 2, 3; ranks 2..8; max excess ~ -1e-8; `cov_mixed.py`), so a spectator
      induction is not excluded.
    - **Induction bookkeeping (partial).** Schmidt-decompose phi across ([n-1] | n): phi = sum_a sqrt(l_a) f_a e_a.
      Then B_phi = sum_a l_a B_{f_a} + sum_{i<n} V_i + (1 - sum l_a^2) with V_i = sum_a l_a ||rho_i(f_a) - rho_i||^2.
      The "coherent" part of the marginals (sum_a sqrt(l_a) gamma_a rho_i(f_a), gamma_a = <f_a|g_a>) is bounded
      exactly by ||gamma||^2 sum V_i, and the variance of conditional means by V ||O'||^2. The obstacle: the
      cross-Schmidt covariance terms are O(sqrt(eps)) near product states while the available slack is O(eps); COV
      needs a first-order cancellation there that crude Cauchy-Schwarz bounds lose.
    - **Dead certificates for the centre-field dual (monogamy lemma K2):**
      - (C1) Y = I/2 + sum_i tau_i: FAILS (2.2e-2, 4.9e-2, 7.1e-2 at n = 2, 3, 4). Worst case: all t_i equal.
      - (C2) Y = ((n+1)/n) sum_i tau_i: FAILS (7.7e-2 at n=2). Worst case: one entangled leaf plus product leaves, all
        t_i parallel.
      - (C3) Y = sum tau_i + (det-weighted average of tau_i): FAILS (1.6e-3 at weight power 2, smaller for larger power).
      - Optimal fields are always nearly parallel to sum t_i (cos ~ 0.9995-1.0) with length ratio between 1 and (n+1)/n.
      - Identical leaves y_i = y are TIGHT for every Schmidt angle (v* = (n+1)/2 exactly), forcing Y = (n+1) tau there.
    - **Abstract K2 is FALSE:** zero-diagonal block matrices with off-diagonal blocks of trace norm <= 1 reach
      lambda_1 + lambda_2 = 1 + sqrt2 at n = 3 (`abstract_k2.py`). The real blocks M_ij = V_j V_i^* need their
      cycle consistency.
    - **Quantum Tsallis-2 strong subadditivity fails** (P(AB) + P(AC) - P(ABC) - P(A) = 1/4 on 2x2x2; `tsallis_ssa.py`),
      so the purity Han inequality cannot come from merging two sites.
    - **Two-copy PSD certificate fails:** K_O = 2||O||^2 (I + 2N) - D^dag D is not PSD (lambda_min/||O||^2 = -0.47 at
      n=2, -0.86 at n=3; `cov_psd_test.py`). COV needs the rho (x) rho structure.
77. **COV via a classical/quantum split (30 Oct ~02:00-02:10; `allcopy/monogamy/qf_test.py`, `joint_test.py`).**
    - **Classical part, PROVED (all n).** Split O_i = D_i + F_i, with D_i diagonal and F_i off-diagonal in an
      eigenbasis of rho_i. Var_phi(sum D_i) = Var_P(sum D_i(X_i)) for the joint distribution P of local-eigenbasis
      outcomes; its site-i marginal is spec(rho_i). The triangle inequality plus
      Var(g(X_i)) <= lambda_max(diag p - p p^T) ||g||^2 <= (1 - Tr rho_i^2) ||g||^2 give
      Var(sum D_i) <= B sum ||D_i||^2 (no "+1"). Hence COV holds for locally dephased (classical) states with constant
      max(1, B).
    - **Quantum part alone FAILS:** lambda_max of the off-diagonal frame reaches 1.5 (n=3), 2.0 (n=4). The maximisers
      are near-degenerate (X-GHZ with a tiny Z tilt), so the eigenbasis split is unstable there.
    - **Joint form FAILS for n >= 3:** lambda_D + lambda_F <= 1 + B holds at n = 2, and is tight there (lambda_D = B and
      lambda_F = 1 at once), but reaches +0.083 (n=3) and +0.105 (n=4). The D-F cross terms must be kept.
    - Literature: Descamps-Keller-Milman 2408.16356 has only Var(sum H_i) <= n^2 max Var(H_i). We found no source for
      COV or T-min (the Quantum 2024 covariance-matrix paper has only trace bounds).
78. **T-min/COV for permutation-symmetric qubit states: PROVED (30 Oct ~02:10; elementary).**
    - Write the Pauli covariance matrix as Gamma = I_n (x) A + (J_n - I_n) (x) C, with A the one-site block and C the
      two-site block (real symmetric for symmetric states). Its spectrum is spec(A + (n-1)C) on the symmetric sector and
      spec(A - C) on its complement. Both blocks are PSD covariances.
    - Symmetric sector: A + (n-1)C = (4/n) Gamma^J, with Gamma^J the 3x3 covariance of the collective spin J. Then
      lambda_max <= Tr = (4/n)(<J^2> - |<J>|^2) = n + 2 - 4|<J>|^2/n = 2 + 2B exactly, because <J^2> = (n/2)(n/2+1) and
      |r|^2 = 4|<J>|^2/n^2. Equality iff Gamma^J has rank 1 (GHZ: J_z).
    - Complement: Tr(A - C) = (3 - |r|^2) - (<sig_1.sig_2> - |r|^2) = 3 - 1 = 2 (the pair is in the triplet), so
      lambda_max(A - C) <= 2.
    - Hence lambda_max(Gamma) <= 2 + 2B, which is T-min (Pauli normalisation) for symmetric states, all n.
    - Qudits: the same argument gives Tr(A - C) = d - 1 (HS normalisation), which exceeds the needed 1 + B. So the
      complement sector needs more work for d >= 3.
    - Product and GHZ, the two extremals of the sharp form, are symmetric. Non-symmetric states have no block structure;
      there is no known way to symmetrise a pure state.
79. **Tomar's finite-copy bounds plus our budget theorem: better all-n windows at fixed d (30 Oct ~02:12-02:18).**
    - Inputs (Tomar, Zenodo 23718035, computer-assisted with exact certificates, partly in Lean): three copies at the
      endpoint for every d; four copies alpha <= 79/160 (every d) and 4979/10000 (d = 3); five copies 9/20 (every d)
      and 47/100 (d = 3); k >= 6 copies 11/(5k). The last bound leaves the NPT range once k >= 11d/5.
    - Our correlated-budget LP (`corr_budget_cert_core.py`, `exact_simplex_cert_core.py`; core = rho_{a0} with
      a0 = Tomar's m-copy value) gives exact certificates. Independent checker: `verify_core_certs.py`, all VALID.
      Invalid float leftovers were deleted.
      - Qutrits, core 47/100 (m = 5): n = 6: 0.44697; 7: 0.43062; 8: 0.41845; 10: 0.401; 12: 0.39; 16: 0.3758;
        24: 226/625 = 0.3616. Tomar's direct six copies: 11/30 = 0.3667. Our old windows: 0.41616 at n = 6.
      - Qutrits, core 4979/10000 (m = 4): n = 5: 0.4645; 6: 0.44245; 8: 0.41516.
      - Ququarts, core 9/20 (m = 5): n = 6: 0.41594; 8: 0.3742; 12: 0.33269; 24: 2913/10000. Core 79/160 (m = 4):
        n = 5: 0.44357, 6: 0.41076.
    - All n >= 24, via the budget theorem with the n = 24 certificate as input (exact closed forms, checked):
      - qutrits: alpha_n = (851 n + 1272)/(2553 n - 1272), so n(alpha_n - 1/3) -> 0.664 (was 0.489);
      - ququarts: alpha_n = (12913 n + 39648)/(51652 n - 39648), so n(alpha_n - 1/4) -> 0.960 (was 0.723).
      These are NPT windows for every n, which Tomar's own k >= 6 bound does not give at fixed d.
    - Dimension-free (d -> infinity) windows: Tomar's 11/(5k) ~ 2.2/k beats ours (budget from the 9/20 core gives
      about 1.55/n). So the paper's "about 0.89/n in every d" claim is SUPERSEDED, and so are its four- and five-copy
      every-d numbers. The paper must be updated before any posting.
    - These windows are conditional on Tomar's computer-assisted theorems. State this explicitly.
80. **More COV attempts (30 Oct ~02:20-02:50; `allcopy/monogamy/s1_test.py`, `hc_test.py`, `hc2_test.py`).**
    - **Per-site sharpening FAILS:** lambda <= 1 + (sum of all but the two largest beta_i), the natural extension of the
      n = 2 bound, has excess 0.125 (n = 3) and 0.174 (n = 4). The averaged form (S3) lambda <= 1 + ((n-2)/n) B
      holds; it is the average of the per-pair bounds over all pairs, so a proof cannot pick one pair.
    - **Identity:** Var(O) - Var(O^dag) = sum_i <[O_i^dag, O_i]>, which is LOCAL. So
      Var(O) = Var(A) + Var(B) + (1/2) sum_i <[O_i^dag, O_i]> with O = A + iB.
      At product states this is tight with Hermitian constant 1/2 plus commutator constant 1/2.
    - **Hermitian route FAILS for qubits:** after local rotations the Hermitian case is the Z-measurement covariance.
      - lambda_max(Cov_Z) <= 1 + sum tau_i fails (excess 0.125 already at n = 2).
      - The weighted form Cov_Z + diag|r_i| <= 2 + sum tau_i, which would give COV through the identity, also fails
        (excess 0.10 at n = 2).
      - The Hermitian and commutator maxima are not attained together. The split loses even at n = 2, where COV
        holds with constant 1.
    - Bharti-Gajjala-Haug (2607.24479) state the lifted hierarchy H_k(psi) >= 0 (pure states with a maximally mixed
      qubit marginal), our lifted form, but prove nothing all-n about it.
81. **Weighted centre certificates get WORSE at large weight powers** (C3 with w_i = (4 det tau_i)^p): the excess is
    1.6e-3 at p = 2, then 1.9e-2, 3.7e-2, 4.5e-2 at p = 6, 20, 60 (n = 2). The "most entangled leaf" rule is not a
    certificate. No weighted-average Y of the tau_i works. (30 Oct ~02:45.)
82. **The two-copy certificate fails even on Sym^2(H)** (`allcopy/monogamy/cov_psd_sym_test.py`). Restricted to the
    symmetric subspace, K_O = 2||O||^2 (I + 2N) - D^dag D still has lambda_min/||O||^2 = -0.472 (n = 2) and -0.861
    (n = 3). The negative eigenvectors are already symmetric. COV is a statement about product vectors phi (x) phi,
    i.e. a biquadratic (degree-4) positivity. This holds even at n = 2, where COV is proved through the Schmidt
    decomposition. No linear two-copy certificate exists, so a proof must use the rank-one structure of phi phi^*.
83. **Top-line reduction of COV (30 Oct ~02:50-02:58; `allcopy/monogamy/lw_test.py`, `flip_test.py`).**
    - Exact operator facts (proved), using the cut-i Schmidt data phi = sum_x sqrt(p_x) e_x (x) f_x:
      - rho_{not i} (x) 1 <= p_2 1 + (p_1 - p_2) L_i, with L_i = f_1 f_1^* (x) 1_i;
      - P L_i P = (1 - p_1)|phi_i^perp><phi_i^perp| + F_i, with F_i = f_1 f_1^* (x) (1 - e_1 e_1^*), the flip space;
      - (p_1 - p_2)(1 - p_1) + p_2 <= beta_i = 1 - sum p_x^2.
    - Hence COV follows from (LW-slack): lambda_max(P sum_i w_i L_i P) <= 1 + sum_i (beta_i - p_2^(i)), with
      w_i = p_1 - p_2. (LW-slack) holds numerically for n <= 5, d = 2, 3 (excess -1e-4 at n = 5 with few starts).
    - The clean form lambda_max(P sum w_i L_i P) <= 1 is FALSE from n = 5 on. W_n with the Dicke-2 vector gives
      2 - 4/n, i.e. 1.2 at n = 5. (A first run reported excess n-1; that was a Schmidt-vector conjugation bug, now fixed.)
    - (FLIP) lambda_max(sum_i w_i F_i) <= 1 is FALSE from n = 5 on, by the same W_n mechanism. The flip vectors
      s_i = 1_i (x) W_{n-1} have mutual overlap 1/(n-1), and their Gram matrix has lambda_max = 2.
    - Lesson: three mechanisms must be paid for at once.
      - product states: orthogonal flips, variance 1, B = 0;
      - W: coherent flips into Dicke-2, variance about 2, B about 2;
      - GHZ: classical correlations, variance n/2, B = n/2.
      Splitting the bound into a flip part and the rest loses the slack that W needs.
84. **COV and its sharp form at n = 6 qubits** (`allcopy/monogamy/cov_n6.py`, 6 adversarial starts each):
    max [lambda_max(PGP) - 1 - B] = -5.6e-8, and max [lambda_max(PGP) - 1 - (n-2)B/n] = -4.8e-8. Both hold.
    The sharp form at n = 2 is exactly the proved bound lambda <= 1, so lambda <= 1 + ((n-2)/n) B is the natural
    n-site generalisation. Unbalanced GHZ (sqrt p 0^n + sqrt q 1^n) is not tight for it (4pq <= 1); the tight cases
    are product states and balanced GHZ.
85. **The sharp form holds for MIXED states** (`allcopy/monogamy/cov_mixed_sharp.py`): lambda_max(Gamma_rho) <=
    1 + ((n-2)/n) B_rho, with B from the marginals. Max excess: n = 2: -2e-12 (d = 2, rank 4), -4e-10 (d = 3);
    n = 3: -9e-10 (rank 4), -5e-8 (rank 8).
    - In particular, for every bipartite state rho_AB (any purification, any entanglement with an environment),
      Var_rho(A (x) 1 + 1 (x) B) <= ||A||_HS^2 + ||B||_HS^2 (numerical; proved only for pure rho_AB).
    - Pair-averaging does not induct. Var(sum O_i) = sum_{pairs} Var(O_i + O_j) - (n-2) sum Var(O_i) needs
      sum Var(O_i) >= x(1 - B/n), which is false (diagonal Hermitian O_i at a product state have zero variance).
    - At n = 1 the formula would read lambda_max(rho) <= Tr rho^2, which is false. The sharp form is an n >= 2
      statement: a convex combination of 1 (weight 2/n) and 1 + B (weight (n-2)/n).
    - Tomar's two-copy question (side check, `allcopy/tomar_k2/k2_ratio.py`): the minimum of m_2(V)/lambda_3(V) at
      d = 3 is 0.29291 = (4-2sqrt2)/4, attained at a thick plane (lambda_3 = 1/2). This matches his Thm 7.2 class
      infimum. Not pursued further.
86. **Degree of SOS certificates for COV** (`allcopy/monogamy/cov_sym3_test.py`). Z_O = P_Sym3 (K_O (x) 1) P_Sym3
    reproduces <phi phi|K_O|phi phi> on phi^{(x)3}.
    - n = 2 (d = 2): min lambda_min(Z_O)/||O||^2 = +9e-12. PSD, so COV at n = 2 has a level-3 (degree-6) symmetric
      certificate. Level 2 fails (item 82).
    - n = 3 (d = 2): -4.3e-3. Level 3 already fails at n = 3.
    - So the certificate degree grows with n, as for the endpoint moment SDPs. An all-n proof of the first-order lemma
      needs structure that a fixed-level moment relaxation cannot see (Schmidt decompositions, Casimirs, ...).
87. **Rotated-frame Casimir bound (qubits) does not give COV in general.** For O = kappa sum_i c.(R_i sigma_i)
    (one direction in rotated local frames), J_U = sum_i R_i sigma_i / 2 is a genuine spin, so
    Var <= kappa^2 (n(n+2) - |sum_i R_i r_i|^2). COV would need n sum|r_i|^2 <= |sum R_i r_i|^2. That is the reverse
    of Cauchy-Schwarz, with equality only when all R_i r_i coincide. So the Casimir route proves COV exactly in the
    "aligned" case (which contains the symmetric case) and not otherwise. Splitting Gamma = Re Gamma + i Im Gamma with a
    scalar commutator shift also fails, since it is weaker than the already-failed (HC'').
88. **(IND) holds numerically** (`allcopy/monogamy/ind_test.py`): Var_rho(sum O_i) <= sum_i (1 + B - beta_i) ||O_i||^2
    (each site weighted by 1 + the impurity of the OTHER sites). Max of lambda_max(W^-1/2 Gamma W^-1/2) = 1.000000 for
    n = 2, 3, 4 (pure) and n = 3 (rank 4), attained at product states. This is between COV and the sharp form.
    - The induction on n with (IND) fails in the near-product regime. The realigned-correlation bound
      |Cov(A,B)| <= sqrt(beta/2) ||A|| ||B|| (exact for pure two-qubit states: ||R(rho_AB - rho_A rho_B)|| =
      sqrt(p1 p2)) is O(sqrt eps), while the available slack is O(eps). Every simple induction tried so far breaks on
      this first-order cancellation, which only holds for the operators that nearly saturate the hypothesis.
89. **Minimax forms (30 Oct ~03:02).**
    - max over all states rho of Var_rho(X) = min_c ||X - c 1||_op^2 (Var_rho = min_c Tr rho|X-c|^2, linear in rho and
      convex in c). So the n = 2 mixed case (item 85) is the matrix inequality
        min_c ||A (x) 1 + 1 (x) B - c 1||_op^2 <= ||A||_HS^2 + ||B||_HS^2   for traceless A, B.
      - It holds for NORMAL A, B. The enclosing radius of the eigenvalue sets is subadditive under Minkowski sums,
        and r(A)^2 <= ||A||^2/2 for traceless normal A. Then (x+y)^2 <= 2(x^2+y^2).
      - The nilpotent case A = B = |0><1| is tight (||X||^2 = 2). The general non-normal case is unproved.
    - COV(mixed) <=> for all local Hermitian X_i there is c in C with
        (O - c)^dag (O - c) + 2 ||O||^2 sum_i X_i <= ||O||^2 (1 + n + sum_i Tr X_i^2) 1
      (Legendre transform of the purities: 1 - Tr rho^2 = min_X [1 - 2 Tr rho X + Tr X^2]).
      The triangle inequality loses, and c must depend on X; the GHZ test needs c = sqrt(n/2).
90. **COV for pure states implies COV for mixed states (proved, 30 Oct ~03:10).**
    - Take rho = sum_k p_k phi_k phi_k^*. Then Var_rho(O) = sum_k p_k Var_{phi_k}(O) + Var_k(<O>_k).
    - The Jensen gap of B is B_rho - sum_k p_k B_{phi_k} = sum_i V_i, with
      V_i = sum_k p_k ||rho_i^k - rho_i||^2.
    - By Cauchy-Schwarz, Var_k(<O>_k) = Var_k(sum_i Tr rho_i^k O_i) <= (sum_i ||O_i|| sqrt(V_i))^2
      <= ||O||^2 sum_i V_i.
    - So Var_rho(O) <= sum_k p_k (1 + B_k)||O||^2 + ||O||^2 sum V_i = (1 + B_rho)||O||^2.
    - Hence COV(pure) <=> COV(mixed). The sharp form does NOT transfer this way, because the Jensen gap enters with
      coefficient 1 and not (n-2)/n, although numerically the sharp form holds for mixed states too.
    - **Near-product mechanism** (heuristic, from the exact decomposition (*) of item 76):
      - the dangerous cross terms sqrt(l_a l_b) conj(X_ba) N_ab are O(sqrt eps);
      - raising-type O' (which saturate Var) have X_{1b} = 0;
      - lowering components leave slack in Var(O') of the same size as their square.
      An induction therefore needs a hypothesis that remembers the raising/lowering split. A Hermitian two-sided
      hypothesis cannot do this: the Hermitian variance grows at first order in the entanglement amplitude, which is
      why (HC) fails already at n = 2.
91. **Symmetric states, every d: half proved (30 Oct ~03:10).** Write Gamma = I_n (x) A + (J_n - I_n) (x) C, as in
    item 78.
    - **Complement sector, PROVED for all d.** A - C is the covariance of (O_1 - O_2)/sqrt2, and
      (1/2) Tr(rho_12 D^dag D) = sum_k p_k Var_{phi_k}((O_1 - O_2)/sqrt2), where rho_12 = sum_k p_k phi_k phi_k^* with
      phi_k in Sym^2 and <D> = 0. The proved n = 2 pure bound (constant 1) gives lambda_max(A - C) <= 1 <= 1 + B.
    - **Uniform sector, OPEN for d >= 3.** In second quantisation (n bosons in d modes, gamma = one-body density
      n rho_1) we need Var(dGamma(O)) + Tr(gamma^2) <= n(n+1) for ||O||_HS = 1. The Casimir/trace bound gives only
      lambda_max <= (d-1) + B. That is exact for d = 2 but too weak for d >= 3.
      - Heuristic support: for exact de Finetti mixtures rho_12 = int sigma (x) sigma dmu, the classical bound gives
        Cov_12(O_1,O_2) <= (1 - Tr rho_1^2)||O||^2, which is what large n needs.
      - Finite-n de Finetti errors are O(d^2/n) per pair, too large for the exact constant.
    - Pair-wise use of the n = 2 bound in the uniform sector gives (n-1)||O||^2: far too generous, because the pairs add
      coherently.

92. **New sufficient condition for (W): a Han-type purity inequality, and an operator form (30 Oct ~03:15-04:05).**
    *Symmetric qudit uniform sector (item 91):* numerics (sym_uniform.py, after fixing a conj bug) confirm
    lambda_max(M) <= n(n+1) - n^2 Tr gamma^2 and the sharp form for d=3 (n<=16), d=4 (n<=10), d=5 (n<=6); extremals
    product (COV form) and GHZ (sharp form). Still unproved for d>=3; diagonal-in-gamma O is easy (sum_a <N_a^2> <= n^2).
    *Han-type inequality (REDISCOVERED: it is the "first-order Han inequality" of item 72; the new material below is
    the mixed/ancilla version, the positive-map / trace-norm form (spade) and the reduction to (R)).*
    For every rho >= 0 on n sites (any rank):
        (H_n)  sum_i Tr[(Tr_i rho)^2] <= (n-1) Tr rho^2 + (Tr rho)^2.
    Rank-2 rho has (Tr rho)^2 <= 2 Tr rho^2, so H_n => (W) => FO. Equivalent forms: Tsallis-2 Han inequality
    sum_i S_2(not i) >= (n-1) S_2(all); two-copy E_mu[c(N)] >= 0 with c = (0,0,4,-4,8,-8,...); "sum of Tsallis-2
    conditional MIs along a chain >= 0". Classical case is trivial (Pr(|D|<=1) <= 1). Separable rho trivial. Numerics:
    no violation, n<=8 (d=2), n<=5 (d=3), n=3 (d=4), all ranks (han_tsallis.py, han_check2/3.py; gradient checked).
    No level-2 certificate (PSD + realignment-PSD) exists (han_cert_lp.py); Rains A/B + shadow constraints, even with
    the purification, do not imply it (han_rains_lp.py, han_rains_lp2.py). Literature (1710.02473, 1903.11887): only
    dimension-dependent tri/bipartite linear-entropy inequalities; H_n looks new.
    *Mixed version.* (H*_k) for every state on 0 (x) 1..k: sum_i P(0i) <= (k-1) P(0) + 1 (P = purity of marginal).
    Pure case = H_k. Numerically true (hstar_test.py). No level-2 certificate either (hstar_cert_lp.py).
    *Operator / positive-map form (the strongest, cleanest).* Y* = 1 + (k-1) F_0 - sum_i F_0 F_i is BLOCK-POSITIVE across
    the copy cut numerically (min over product vectors = 0, never negative; k<=5 qubits, qutrits k=3; hstar_blockpos.py,
    ystar_blockpos2.py). Equivalently the map Lambda(s) = Tr s * 1 + (k-1) s_0 (x) 1 - sum_i s_0i (x) 1 is POSITIVE.
    Optimising the ancilla (Schmidt) data shows this is equivalent to
        (spade)  sum_i ||Tr_i Z||_2^2 <= (n-1) ||Z||_2^2 + ||Z||_1^2   for EVERY operator Z (not nec. Hermitian).
    (spade) => FO for every rank-2 C directly (||C||_1^2 <= 2||C||_2^2), no GL(2) normalisation needed; rank-r version
    sum_i ||Tr_i C||^2 <= (n+r-1)||C||^2. Y* is NOT decomposable (ystar_decomp_lp.py; sanity k=1 passes), so a proof
    needs more than PSD + PPT. Equality: Z = e^{i theta} (P_1 (x) |c><c|), P_1 >= 0 on one site, c pure product.
    The operator inequality with INDEPENDENT sigma_i (common marginal only) is false (opH_test.py, +0.09): the joint
    state matters.
    *Induction idea under test:* (spade)_n <= (spade)_{n-1} on each block Z_ab plus
        (R)  sum_ab ||Z_ab||_1^2 + ||sum_a Z_aa||_2^2 <= sum_ab ||Z_ab||_2^2 + ||Z||_1^2   (blocks w.r.t. site n).
    Proved: ||Z||_1 >= ||N||_F^2/||N||_op >= ||N||_F with N_ab = ||Z_ab||_1 (dual X = N/||N||_op with polar blocks).
    Equality in (R) for Z = |alpha><alpha| (x) W (any W).
    *Agent result (02:42-~03:10):* (W) <= MIX-EQ' (operator ineq. for states with common maximally mixed qubit marginal)
    <=> sum_i 2^{-H_min(A_i|B)} <= n+1 for a qubit B; proved special cases T1 (equal filters, Jucys-Murphy
    X = sum_i (0 i) >= -1 on qubits), T2, C1, C2. See allcopy/agent_cov/PROOF.md.

93. **(spade) => all Chattopadhyay-Sarkar bounds; (spade_full) is false (30 Oct ~04:30).**
    *Higher m (proved, given (spade)).* For every operator Z on n sites and every m:
        S_m := sum_{|J|=m} ||Tr_J Z||_2^2 <= C(n-1,m) ||Z||_2^2 + C(n-1,m-1) ||Z||_1^2 .
    Proof: induction on m. S_m = (1/m) sum_i sum_{|J'|=m-1, J' not containing i} ||Tr_{J'}(Tr_i Z)||^2; apply the
    (m-1) statement to the (n-1)-site operator Tr_i Z, use ||Tr_i Z||_1 <= ||Z||_1 and (spade) for sum_i ||Tr_i Z||^2;
    the coefficients collapse by Pascal's rule ((n-1)C(n-2,m-1)/m = C(n-1,m) and
    [C(n-2,m-1) + n C(n-2,m-2)]/m = C(n-1,m-1)). For rank-2 C (||C||_1^2 <= 2||C||_2^2) this is exactly
    Chattopadhyay-Sarkar's assumption (m): S_m <= 2C(n-1,m-1) + C(n-1,m) (q0609050 v3, Sec. 2.2), for EVERY m.
    Their final step still needs an extra conjecture (the "optimal set" is the worst case), so this does not give
    n-copy undistillability; it settles all of their assumed bounds.
    *Full-strength trace-norm form is false.* (spade_full): Tr[(Z(x)Z^+)(2(-1)^N - (-3)^N)] <= ||Z||_1^2 would imply
    q_n >= 0 for rank 2, but it fails at d=3, n=2 (excess +0.94; spade_full_test.py). (spade) is its linearisation
    (3^N -> 1+2N). Rank-1 Z satisfies the r-family for every r >= 1 (Tr[(Z(x)Z^+)(-r)^N] = <xy|r^N|xy> >= 1).
    *Status:* (spade) and (R) unproved; numerics strong (R: max excess exactly 0 over Powell runs, 4000 structured
    probes; Fd: d=2, e=2,3 no violation). A second agent (agent_R/) is attempting a proof, cap ~2.5 h from ~04:15.

94. **(R) PROVED, hence (spade) and the first-order lemma for all n (30 Oct ~04:45; allcopy/proof_R/).**
    Balanced SVD factorisation Z = P Q^* (P^*P = Q^*Q = Sigma), Z_ab = P_a Q_b^*, R_a = P_a^*P_a, S_b = Q_b^*Q_b.
    (1) ||Z_ab||_1^2 - ||Z_ab||_2^2 = 2||wedge^2 Z_ab||_1 <= 2||wedge^2 P_a||_2 ||wedge^2 Q_b||_2
        = sqrt((alpha_a^2 - p_a)(beta_b^2 - q_b))   [alpha = Tr R, p = Tr R^2; Hoelder + Tr wedge^2 R = e_2]
    (2) sqrt((alpha^2-p)(beta^2-q)) <= alpha beta - sqrt(pq)   [AM-GM after squaring]
    (3) |<Z_aa,Z_bb>| <= ||P_a^*P_b||_2 ||Q_b^*Q_a||_2 <= (p_a p_b q_a q_b)^{1/4} <= (sqrt(p_a q_b)+sqrt(p_b q_a))/2.
    Sum: RHS-LHS of (R) = sum_ab[alpha_a beta_b - delta(Z_ab)] - sum_ab Re<Z_aa,Z_bb> >= sum sqrt(p_a q_b) - same = 0.
    Induction on n gives (spade) for every operator, every n, every local dimension. Consequences: C-S (i) and all
    C-S (m); rank-r FO; Tsallis-2 Han inequality for all states; Lambda positive (non-decomposable).
    Checked step by step numerically (check_proof_R.py). Write-up PROOF_SPADE.md. Priority: closest is Wu-Zou
    2608.02647 Thm 1.1 (bipartite, different RHS |Tr X|^2), FHPV 2607.24309, BGH 2607.24479, Costa Rico-Wolf
    2507.18278 Prop 9 (different multipartite inequality). NOT YET INDEPENDENTLY AUDITED. Does not give the endpoint.

95. **Trace-norm form at intermediate Werner parameters: threshold falls to PPT (30 Oct ~04:50).**
    T_r(Z) = Tr[(ZxZ^+)(2(-1)^N - (-r)^N)] - ||Z||_1^2 <= 0 for ALL Z would give n-copy undistillability at
    alpha = (r-1)/(r+1) (rank 2: ||Z||_1^2 <= 2||Z||_2^2). r*(n) is non-increasing in n (embed Z (x) |c><c|).
    Smooth factorised search (rstar_scan2.py, analytic gradients; the first scan rstar_scan.py was unreliable):
    d=3: r*(2) in [2.5605, 2.5625] (alpha 0.438), r*(3) in [2.3535, 2.3555] (alpha 0.404). Roughly r* ~ 2 + 1.1/n,
    i.e. alpha* ~ 1/3 + 0.24/n: weaker than the existing windows and tending to PPT. Dead end for all n; do not retry.
    Time labels earlier today ran ~2 h fast; corrected against file timestamps (proof of (R) at ~04:40).

96. **Correction to the deficit remark (30 Oct ~04:55).** The maximiser of D_2 - 2D_1 at n = 3, d = 3 has
    D = (D_1, D_2, D_3) = (2, 5, 2), S = (S_0..S_3) = (1, 2, 0, 0), not (0, 1, 2) as guessed in the memory note.
    q_3 = D_1/2 - D_2/4 + D_3/8 = 0: an endpoint zero off the C-S optimal set (all partial traces over >= 2 sites
    vanish). f_C(t) - (1-2t)(1-t)^2 >= 0 on [0, 1/2], zero only at both ends, so (Q') is consistent. Minimising
    D_1 - lambda D_2 returns D = 0: D_1 = 0 forces D_2 = 0 numerically (deficit_check2.py).

97. **Rank-free relaxations of the endpoint all fail (30 Oct ~04:58).**
    - Trace-norm ratio: q_n(X) >= 0 whenever ||X||_1^2 <= 2||X||_2^2? FALSE at d = 3: n = 2 gives -0.056||X||^2 and
      n = 3 gives -0.081, at ratio exactly 2 (ratio_endpoint.py). d = 2 holds (PPT point).
    - PSD purity: q_n(rho) >= 0 for every state with Tr rho^2 >= 1/2? n = 2 essentially holds (-1.25e-5, a penalty
      artefact), but n = 3 is -0.0315 and n = 4 is -0.018 at purity 1/2 (purity_endpoint.py).
    - So rank <= 2 is essential for the endpoint, unlike the first-order lemma, which holds rank-free with the trace
      norm. The trace-norm method stops at first order. Exact PSD reformulation (useful later): with orthonormal
      eigenvectors u, v, the PSD endpoint <=> -<u (x) v|(-3)^N|u (x) v> <= sqrt(<uu|3^N|uu><vv|3^N|vv>); first order
      is the same with 3^N -> 2N+1.

98. **Why (spade) stops at first order, and the sharp rank-2 multipartite conjecture (30 Oct ~05:00).**
    - Exact slack expansion. Let sigma_J >= 0 be the (spade)-slack of Tr_J C, N_k = sum_{|J|=k} ||Tr_J C||_1^2 and
      Sigma_k = sum_{|J|=k} sigma_J. Then (k+1) S_{k+1} = (n-k-1) S_k + N_k - Sigma_k (exact).
    - Hence q_n = 2^{1-n}||C||^2 + sum_j c_j (N_j - Sigma_j). At n = 2 the endpoint needs (spade)-slack >= 1 - |TrC|^2/2
      at ||C||_1^2 = 2, i.e. exactly the rank-2 sharp bound of FHPV/BGH: S_1 <= 2||C||^2 + |TrC|^2/2. The trace norm
      cannot see the |Tr C|^2 gain.
    - **Conjecture (sharp, multipartite FHPV/BGH):** for rank-r C, S_1 = sum_i ||Tr_i C||^2 <= (n-2+r)||C||^2 + |Tr C|^2/r.
      Sharp at I_U (x) |c><c| (dim U = r). For r = 2 it is numerically exact, max 0 at n = 2, 3, 4 and d = 2, 3
      (sharp_rank2_S1.py), and it is stronger than C-S (i).
    - The block induction with this hypothesis fails: it would need the asymmetric bipartite bound
      ||Tr_A C||^2 + ||Tr_B C||^2/2 <= ||C||^2 + |Tr C|^2/2, false for I_U (x) |c><c| with U on A. Averaging over the
      peeled site also fails.
    - Even this would not give the endpoint for n >= 3: that needs LOWER bounds on the even levels. For example, at
      n = 3 it needs S_2 >= 2 + 3|TrC|^2/2 given the sharp S_1 bound.
    - (05:10) The naive multipartite Wu-Zou form sum_i ||Tr_i Z||^2 <= (n-2)||Z||^2 + ||Z||_1^2 + |Tr Z|^2 is FALSE for
      n >= 3 (excess +0.0245 at n = 3, +0.035 at n = 4; n = 2 reproduces their Thm 1.1; wz_multi.py). So (spade) is the
      form that tensorises; Wu-Zou's |Tr X|^2 form does not. For PSD rank-2 rho the sharp multipartite bound follows
      from the Han form (Tr rho^2 >= (Tr rho)^2/2); the open case of the sharp conjecture is non-PSD, e.g. traceless,
      rank-2 C, where it says S_1 <= n||C||^2.
    - (05:15) Tsallis-q Han: sum_i Tr[(Tr_i rho)^q] <= (n-1) Tr rho^q + (Tr rho)^q holds numerically for q = 1.5 and 3
      (all ranks, n <= 4; tsallis_q_han.py). The operator form sum_i ||Tr_i Z||_q^q <= (n-1)||Z||_q^q + ||Z||_1^q also
      showed no violation (weak search). Conjecture: a quantum Han inequality for every Tsallis q > 1. n = 2 PSD is
      Audenaert's q-subadditivity. Our proof is specific to q = 2 (Hilbert-Schmidt + second compounds).
    - (05:10) Positive-map picture. The full endpoint <=> id_{C^2} (x) psi^{(x)n} is positive, psi(X) = Tr(X)1 - X/2
      (2-positivity of psi^{(x)n}; Lambda'(sigma) = sum_J (-1/2)^{|J|} sigma_{J u a} (x) 1 has
      <phi|Lambda'(psi psi^*)|phi> = q_n(Tr_a(psi phi^*)), and Tr_a(psi phi^*) ranges over all rank <= 2 operators).
      Theorem A <=> the FIRST-ORDER map Lambda is positive with an ancilla of ANY dimension. The endpoint fails for
      3-dimensional ancillas (rank-3 counterexamples). This is the structural reason the first order is rank-free and
      the endpoint is not.

99. **Audit of the (R)/(spade) proof: PASS with fixes (30 Oct ~05:10; allcopy/agent_R/AUDIT_R.md).** No gap.
    Independent numerics: 4000 instances x 2 factorisations, adversarial lifted searches up to 5 qubits, Corollary C for
    all m, Lambda positivity, equality and sharpness. Credit: n = 2 of (A) from Costa Rico-Wolf Prop. 9 (p = 2) plus a
    squaring step; Step 1 = Wu-Zou Lemma 5.1; C-S (m = n-1) = CRW Cor. 2; C-S two-copy Eq. 3 from the FHPV/BGH rank-2
    bound. The auditor's simpler Step 3: bound only ||Z_aa||_2^2 = Tr(R_a S_a) <= sqrt(p_a q_a), then triangle inequality
    and Cauchy-Schwarz. Draft first_order_tex/main.tex (7 pp) updated with all fixes.

100. **Priority check, high-d hunt, and the n-copy double-skew bound (30 Oct ~05:25-06:05; allcopy/highd/, allcopy/dskf/).**
    - Priority check (web, extended): no all-copy endpoint result anywhere. Two-copy papers (FHPV 2607.24309, BGH
      2607.24479, Song-Chen 2607.23416, Fu-Gao-Park 2607.21367) and Tomar (three copies, Zenodo) are still the frontier.
    - **High-d counterexample hunt (ep_search.py, analytic gradients, L-BFGS, checked against brute partial traces).**
      Every run converged to the product value: (Q') at t = 0.45 for (d,n) = (3,4),(3,5),(4,3),(4,4),(4,5),(5,3),(5,4),
      (6,3),(6,4) and the endpoint t = 1/2 for (4,4),(5,4),(6,4) (gauss and near-product starts; diff <= 2e-13).
      No violation; the landscape looks benign (L-BFGS reaches the product value in 30-50 iterations from random starts).
    - **n-fold double-skew Ky Fan bound FAILS.** BGH's key lemma (n = 2): max over SR-2 psi of <psi|P_A (x) P_A|psi>
      = 1/2. The natural n-copy version (2^{1-n}) is false: n = 3 gives 1/3 (d = 3) and 3/8 (d = 4); n = 4, d = 3
      gives 1/6 (dskf_test.py; n = 1, 2 reproduce 1 and 1/2). So BGH's proof does not iterate.
    - **Operator forms (exact).** With rho a state on qubit 0 (x) n sites:
      - endpoint: M_n(rho) = sum_K (-1/2)^|K| rho_{0K} (x) I >= 0;
      - (Q'): (id_2 (x) (tau - t id)^{(x)n})(rho) >= (1-2t)(1-t)^{n-1} rho_0 (x) I (the w-expectation is q_n(t, C) with
        C = Tr_0(alpha w^*) and <w|rho_0 (x) I|w> = ||C||^2);
      - sharp rank-2 multipartite FHPV (T1): sum_i rho_{0i} (x) I <= n rho_0 (x) I + rho/2 (n = 2 is BGH's H_psi >= 0);
      - (Q') <=> for every plane V in H^{(x)n}: (id_2 (x) Lambda^{(x)n})(F_V) >= (1-2t)(1-t)^{n-1} I, with
        Lambda(Y) = Tr(Y) I - t Y^T (CP) and F_V the swap between the qubit and V. So the endpoint says: Lambda^{(x)n}
        restricted to any 2-dim input subspace is a PPT channel.
    - **Two-term product witnesses (easy, all n).** If C = x_1 y_1^* + x_2 y_2^* with x_1, x_2 product across blocks of
      <= 2 copies, then q_n(C) >= 0 for ALL y (Khatri-Rao compression of per-block PSD 2x2 block operators; physically:
      Alice's filter is per-block then a repetition-code projection, and each filtered block is PPT). Covers GHZ-type
      zeros. Folklore-level; BGH Thm 8.3 is the single-product case.

101. **(spade_1/2) and adaptive peeling (30 Oct ~06:05-06:15; allcopy/half/).**
    - (spade_1/2): sum_i ||Tr_i Z||^2 <= (n-1)||Z||^2 + (||Z||_1^2 + |Tr Z|^2)/2. Implies the sharp rank-2 bound
      S_1 <= n||C||^2 + |Tr C|^2/2 (T1) and matches it on projector (x) product for EVERY rank. Numerics: holds for
      qubits at every rank (n = 2, 3, 4), holds at rank <= 2 for d = 3 (n = 2, 3; max excess 0), FAILS at rank >= 3
      for d = 3 (excess +||Z||^2/2).
    - Block induction for it needs the step (R1/2): (1/2) sum_ab ||Z_ab||_1^2 + (1/2)||Tr_A Z||^2 + ||Tr_B Z||^2 <=
      ||Z||^2 + (||Z||_1^2 + |Tr Z|^2)/2. FALSE: excess +||Z||^2/2 at traceless two-copy zeros (dims 2x2 .. 9x3),
      and still +1/2 when the peeled site is chosen adaptively (rhalf_adaptive.py). Dead as an induction.
    - Operator form of T1: sum_i rho_{0i} (x) I <= n rho_0 (x) I + rho/2 (qubit ancilla). Linear combinations of BGH on
      pairs and on groupings do not give n = 3 (computed; the margin is wrong by I/2).

102. **Bernstein-graded form of (Q') (30 Oct ~06:20; allcopy/graded/graded_test.py).**
    - Exact identity: with u = 1 - 2t, b_k(u) = u^{n-k}(1-u)^k and q^{(S)}(C) = sum_{K in S} (-1/2)^|K| ||Tr_K C||^2,
      f_C(t) - (1-2t)(1-t)^{n-1}||C||^2 = sum_k b_k(u) [A_k(C) - C(n-1,k) 2^{-k} ||C||^2],  A_k = sum_{|S|=k} q^{(S)}.
    - So (Q') on all of [0, 1/2] follows from the n graded inequalities
      Q_k:  sum_{m<=k} (-1/2)^m C(n-m, k-m) S_m >= C(n-1,k) 2^{-k} S_0   (rank-2 C).
      Q_1 is the first-order theorem (PROVED). Q_n is the endpoint. In click language Q_k <=> E[kappa_k(|K|)] >=
      E[kappa_k(K*)], kappa_k(j) = [z^k] (1+z)^{n-j} (1-z/2)^j.
    - Numerics: every Q_k holds with minimum exactly 0 (product), n = 2..5, all k, d = 2, 3, 4.
    - Q_2 <=> 9 E[K^2] - (12n-3) E[K] + (n-1)(3n+2) >= 0: a VARIANCE lower bound for the click count given its mean
      (Var K >= 2n/9 when E K = (n+1)/3). Summing the two-copy theorem over pairs gives Q_2 without its margin
      (12 instead of 11 at n = 3); the margin "not all pairs tight at once" is the missing piece.
    - The graded induction (peel a site; blocks satisfy Q_k and Q_{k-1}) closes iff
      (1/2) A_{k-1}(Tr_n C) <= C(n-2,k-1) 2^{-k} ||C||^2 + block slacks; for k = 1 this is Lemma (R); for k >= 2 it
      needs lower bounds on even levels of Tr_n C (the same obstruction).

103. **Routes to the second rung Q_2 (30 Oct ~06:22-06:31; allcopy/bgh3/, allcopy/q2route/).**
    - BGH-type n = 3 decomposition (exact identity, checked to 4e-16):
      M_3 = (1/2) Lambda^3(rho^{T_123}) + (1/4)[I - sum_i rho_{0,hat i} (x) I_i] + (3/8) rho  (rho_Q = I/2).
      The BGH-like sufficient condition Lambda^3(P_-) <= I - sum_i rho_{0 hat i} + (3/2) rho FAILS (-0.25 at d = 2, hence
      at every d by embedding); the "rest" term is not PSD either. Qubit-supported states (positive for a different
      reason: psi is CP at d = 2) break any such certificate.
    - Q_2 <= (i) + (ii'): (i) q_2(X) >= (2||X||^2 - ||X||_1^2)/4 for rank-2 two-site X (this is (spade_1/2) at n = 2;
      numerically true at rank 2); (ii') sum over pairs of the spectator-block trace norms min_basis N^{(ij)} <=
      ((n-1)(n+2)/2)||C||^2. (ii') FAILS: fixed basis gives the trivial max 2 C(n,2) (6 at n = 3, 12 at n = 4); basis
      optimisation still gives ~5.05 > 5 at n = 3 (blocknorm_basis.py). Dead.
    - **Exact n = 3 relation:** 11 S_0 - 4 S_1 + S_2 = (1/2)(8 S_0 - 4 S_1 + 2 S_2 - S_3) + 2(3 S_0 + S_3/2 - S_1)
      + (1/2)(2 S_0 - S_3). So Q_2^{(3)} follows from EP_3 (Tomar) and the sharp first-order bound T1 at n = 3. The
      LP over (S_0..S_3) with FO, C-S, EP_3 and pair sums of EP_2 but WITHOUT T1 does not give Q_2 (point (1,4,4.5,0)).
    - (06:35) Adaptive single-site induction for T1 itself (base FHPV): need some site j with
      ||Tr_{hat j} C||^2/2 + ||Tr_j C||^2 <= ||C||^2 + |Tr C|^2/2. FALSE for n = 3, 4 (d = 2, 3): there are rank-2 C
      with excess +||C||^2/2 at EVERY site (t1adapt/t1_adaptive.py). So T1, Q_2 and the endpoint all need a global
      argument; no peeling scheme of the (R) type works beyond first order.
    - Crossing identity (exact, all n): ||Tr_S C||^2 = Tr[rho^X_{aS} rho^Y_{aS}] with X = sum_i |i> x_i, Y = sum_i |i> y_i
      (C = sum_i x_i y_i^*); FHPV's crossed polarization is the case n = 2 (S <-> S^c symmetric only there).

104. **T1 holds for every NORMAL rank-2 C (proved, 30 Oct ~06:43; now in the paper's remark).**
    - C = l1 uu^* + l2 vv^* (u, v orthonormal), a = |l1|, b = |l2|, r = Re(conj(l1) l2), C_+ = a uu^* + b vv^*.
      S_1(C) = a^2 S_1(uu^*) + b^2 S_1(vv^*) + 2rc with c = sum_i <Tr_i uu^*, Tr_i vv^*> >= 0.
      r <= 0: rank-one bound S_1(xx^*) <= n gives S_1 <= n||C||^2. r > 0: theta = r/(ab) <= 1 and
      S_1(C) = (1-theta)(a^2 S_1(uu^*) + b^2 S_1(vv^*)) + theta S_1(C_+) <= n(a^2+b^2) + theta (a+b)^2/2
      <= n||C||^2 + |Tr C|^2/2 (PSD case from Han: (Tr rho)^2 <= 2 Tr rho^2). Numerically checked (3000 samples).
    - Open: nonnormal rank-2 C (e.g. traceless nonnormal, where T1 says S_1 <= n||C||^2).
    - T1 <=> 2-positivity of Q'_n = n tau^{(x)n} + (1/2) id - sum_i tau^{(x) hat i} (x) id_i (positive, not CP);
      equivalently the operator inequality sum_i rho_{ai} (x) I <= n rho_a (x) I + rho/2 (qubit a).
    - (06:50) Reduction of T1 to the best bipartite split, S_1^{(n)}(C) - (n-2)||C||^2 <= max_{A|B}(||Tr_A C||^2 +
      ||Tr_B C||^2), is FALSE: excess +1/3 ||C||^2 at n = 3 (d = 2, 3, rank 2), +0.29 at n = 4 (allcopy/bipmax/).

105. **More numerics and one more reformulation (30 Oct ~06:40-06:55).**
    - Graded rungs at n = 6, d = 3: k = 2, 3, 4, 5 all exact (min 0 to 1e-14; graded/glog_d3_n6_k*.txt).
    - Endpoint d = 4, n = 5: min 0 (4.6e-15). (Q') t = 0.45: d = 4, n = 5 and d = 5, n = 5 exact (7e-11); t = 0.47,
      d = 3, n = 6 exact (random and GHZ starts); d = 4, n = 5 exact (eps and W starts).
    - "Lambda^{(x)n} restricted to planes is entanglement-breaking" (EB_n; stronger than the endpoint, which is PPT):
      true at n = 1 (2x3 PPT = SEP); at n = 2 DPS-2 (qubit-side extension + PPT) is feasible for random and
      near-zero planes (ebplanes/eb_test.py), and at the two-copy zeros (qubit-supported, Tomar Thm A) it holds since
      tensor products of EB channels are EB. No inductive structure found.
    - Priority (06:50, web): no multipartite version of T1 or of (spade) found anywhere.

106. **Positive (PSD) rank-two endpoint for all n: reductions, no proof (30 Oct ~06:55-07:00).**
    - PSD endpoint WITH margin (= "all-order Han for rank 2", q_n(rho) >= 2^{-n}(s1-s2)^2) <=> the n-copy
      Plucker inequality for orthonormal u, v:
        R_n(u,v) := sum_{|S| odd} (3^|S| - 3) p_S - sum_{|S| even} (3^|S| - 1) p_S  <=  sqrt(Q_n(u) Q_n(v)),
        Q_n(u) := sum_{|S| even} (3^|S| - 1) a_S(u),  p_S = ||Pi_S(u (x) v)||^2, a_S = ||Pi_S(u (x) u)||^2.
      Equivalently R_n = -1 - (-1)^n q^{(2)}(uv^*), Q_n(u) = (-1)^n q^{(2)}(uu^*) - 1, q^{(2)} = form at t = 2.
      n = 3 is exactly Wu-Zou Thm 1.2 (24p_3 - 8p_2 <= 8 sqrt(a(u)a(v))), proved there cutwise.
    - n = 4: R_4 = 24p_3 - 8p_2 - 80p_4, Q_4 = 8a_2 + 80a_4 = 10 sum_i e_i - 4 sum_{pairs} e_ij (linear entropies).
      Wu-Zou's atoms generalize to every cut K (second-compound bound ||X_K||_1^2 - ||X_K||^2 <= sqrt(e_K(u) e_K(v)),
      X_K = Tr_K(uv^*)), but they only give UPPER bounds on higher overlaps T_J; with alternating 2^|J| weights the
      n = 4 bookkeeping needs lower bounds on T_{ij}. Summing Wu-Zou over the 6 coarse-grainings (a|b|cd) leaves
      +16 p_2. Dead as stated.
    - Normal C reduces to PSD plus the indefinite Hermitian case C = a uu^* - b vv^* (linear in Re(conj l1 l2)).
    - (07:03) T1 adversarial searches (allcopy/t1num): max excess <= 4e-15 at (d,n) = (2,6), (3,4), (3,5), (3,6), (4,4), (5,3).
    - (07:07) n-copy Plucker numerics (allcopy/plucker/plucker_n.py): target holds at n = 3 (d = 2) and n = 4 (d = 2),
      max 0. Per-pattern split R_n <= sum_{|S| even} (3^|S|-1) sqrt(a_S(u) a_S(v)) HOLDS at n = 3 (d = 2, 3; a
      strengthening of Wu-Zou Thm 1.2) but FAILS at n = 4 (+0.95); per-size split fails at n = 4 (+0.99). So at n >= 4
      the Plucker inequality does not split into cut-wise or pattern-wise geometric means.
    - (07:08) The graded expansion is Tomar's Lemma 2.3 expansion ((I - t) = (1-2t) I + 2t (I - 1/2)); credited in the
      paper. A "localization lemma" (weights r_i, sum <= 1, q^{(S)} >= 2^{-|S|}(1 - sum_{i in S} r_i)||C||^2) would give
      all rungs but FAILS at the traceless two-copy zero (needs r_1 = r_2 = 0 and r_1 + r_2 = 1).
    - (07:12) More dead ideas: (i) root location Re(w) <= -1/2 for the click pgf fails already for rank-1 C = |Phi><Phi|
      at n = 2 (pgf 8/9 + w^2/9, roots +-i sqrt 8), although EP holds there; (ii) multivariate stability of the
      shifted click polynomial fails (coefficient 3^{-1} q_{n-1}(Tr_1 C) < 0 for C = |Phi><Phi|); (iii) W/Dicke ranges
      built from levels {0,1} are qubit-supported, so they are covered by Tomar Lemma 2.6 (no new information).
    - (07:16) Deficit language: D_m = S_m* - S_m >= 0 (proved). EP_n <=> sum_m (-1)^{m+1} 2^{-m} D_m >= 0; rung k <=>
      sum_m (-1)^{m+1} 2^{-m} C(n-m,k-m) D_m >= 0; T1 <=> D_1 >= D_n/2 (= q_1(C)/||C||^2 normalised); rung 2 <=>
      D_2 <= 2(n-1) D_1 <=> (slack expansion) Sigma_1 + (N_1* - N_1) <= (3n-2) D_1, where Sigma_1 = sum_i spade-slack of
      Tr_i C and N_1 = sum_i ||Tr_i C||_1^2, N_1* = 2n||C||^2; also D_1 = (2||C||^2 - ||C||_1^2) + sigma(C). Numerically
      exact (max 0 at n = 3, d = 2). Slack propagation sum_i sigma(Tr_i Z) <= K sigma(Z) holds only with K ~ 4 at n = 3
      (rank 4), so a proof of rung 2 needs a sharper, rank-2 ingredient (slackprop/slack_prop.py).

107. **Rung propagation scheme (30 Oct ~07:10-07:22; candidate route to every rung k < n, NOT a proof).**
    - Averaging over spectator sites (exact): for k < n and any choice of site j and basis {|a>} at j, with blocks
      C^{(j)}_{ab} = <a|_j C |b>_j,
        A_k^{(n)}(C) = (1/(n-k)) sum_j sum_b A_k^{(n-1)}(C^{(j)}_{bb})  ... plus off-diagonal blocks: precisely
        A_k^{(n)}(C) = (1/(n-k)) sum_j sum_{a,b} A_k^{(n-1)}(C^{(j)}_{ab})
      (a copy outside S is untraced, so its contribution is the sum over ALL blocks; basis-free).
    - Inductive hypothesis with flatness margin phi(X) = 2||X||^2 - ||X||_1^2 = (s1 - s2)^2 for rank <= 2:
        H_k(m):  A_k^{(m)}(X) >= 2^{-k} [C(m-1,k) ||X||^2 + C(m-1,k-1) phi(X)]   (X of rank <= 2 on m sites).
      Blocks of a rank-2 C have rank <= 2, so H_k(n-1) applies blockwise. The step H_k(n-1) => H_k(n) closes iff
        (II')  sum_j min_{U_j} N_j(C; U_j) <= ||C||^2 + (n-1) ||C||_1^2,   N_j = sum_{ab} ||C^{(j)}_{ab}||_1^2.
      Coefficients checked by hand: n = 4, k = 2 (9 = 9); n = 5, k = 2, 3 (14 = 14, 16 = 16).
    - Base: H_k(k) is EP_k with flatness margin, EP+_k: q_k(X) >= 2^{-k}(2||X||^2 - ||X||_1^2). H_1(1) trivial.
      The top rung EP_n is NOT reached by the scheme (it needs H_n(n) = EP+_n itself).
    - Numerics (allcopy/rung2/): (a) H_2(m) at m = 3 (d = 2, 3), m = 4 (d = 2): max violation 0. EP+_k: k = 2
      (d = 3, 4), k = 3 (d = 3), k = 4 (d = 2, 3): holds (max -6e-9 .. -4.6e-5). (b) (II') in the STANDARD basis
      fails (+1.0 ||C||^2); after basis optimisation at the fixed-basis maximisers the gap is -0.16 .. -0.57.
      True max-min run launched (maxmin_II.py, d = 2, n = 3).
    - WZ1/2 (S_1 <= ||X||_1^2 + |Tr X|^2/2 for rank 2) is FALSE (+0.5), so EP+_2 is not the average of FHPV and WZ1/2.
    - (07:30) **(II') is FALSE, so the scheme as stated is dead.** In balanced form C = XY^*, X^*X = Y^*Y = S:
      N_j = ||C||^2 + 2 alpha_j beta_j, alpha_j = sum_a sqrt det X^*(|a><a| (x) I)X (row and column bases may be chosen
      independently). Hence (II') <=> sum_j alpha_j* beta_j* <= (n-1) s1 s2. At a 2-dim subcode of a code correcting one
      erasure (((3,3,2))_3 at d = n = 3; [[4,2,2]] at d = 2, n = 4) every X^*(M (x) I)X is prop. to Tr M, so
      alpha_j = beta_j = sqrt(s1 s2) at every site in every basis and g = +||C||^2 (rung2/code_check.py). Those C have
      huge rung slack (A_2 - target = +2.25, +1.75, +3.25); the blockwise hypothesis is what is lossy (flat blocks get no
      margin).
    - Exact bookkeeping (useful later): for any margin functional mu, the step H_k^mu(n-1) => H_k^mu(n) closes iff
      sum_j sum_ab mu_{n-1}(C_ab) >= (n-1) mu_n(C) + ||C||^2 (independent of k). For mu = psi := (m+1)||X||^2 - S_1(X)
      (= flatness margin + (spade) slack) this holds with EQUALITY, but the base EP_2 with margin psi/4 fails at the
      traceless zero P (x) |c><c'| (q_2 = 0, psi = 2). For margins linear in the S_r the scheme only reproduces sums of
      k-site inequalities (circular). So the scheme needs a nonlinear margin that is small at two-copy zeros and large
      at codes; none found.

108. **T1 agent report (30 Oct ~07:35; agent could not write REPORT.md, report taken from its final message).**
    T1 NOT proved for general nonnormal C; no counterexample (max excess 0 to 1e-15 at n = 3, 4, d = 2). Proved:
    - (A) rank one, all n: S_1(xy^*) <= (n-1)||x||^2||y||^2 + |<y,x>|^2, i.e. sum_i rho_i (x) 1 <= (n-1) Tr(rho) 1 + rho
      for every PSD rho (induction from FHPV Lemma 6.4, the n = 2 case). Sharper than (spade) at rank one.
    - (B) T1 whenever ran C = ran C^*: write C = Z1 + i Z2 (Hermitian parts, rank <= 2); every term of
      F = S_1 - n||C||^2 - |Tr C|^2/2 is additive because <Tr_S X, Tr_S Y> is real for Hermitian X, Y, so
      F(C) = F(Z1) + F(Z2) <= 0. (My check: for general rank-2 C the Hermitian part has inertia (2,2) and F(Re C) can be
      positive, e.g. P_U (x) cc^* - P_U (x) c'c'^* with c ⊥ c' gives F = +4 at ||Z||^2 = 4; the imaginary part
      compensates. So this route needs ran C = ran C^*.)
    - (C) localisation: if ran C or ran C^* lies in H_G (x) c (c fixed on G^c, |G| = m) then T1(m) => T1(C);
      unconditional for m <= 2. Corollary: a minimal counterexample has local support dim >= 2 at every site for both
      the range and the corange.
    - (D) T1 is closed under C -> C (x) xy^* on new sites.
    - No linear certificate at n = 3 from 85 known witnesses (+ decomposable slack): LP infeasible for d = 2, 3, 10.
    - Tight set at n = 3, d = 2: all maximisers flat (s1 = s2), traceless, nonnormal. Suggests the flat-sharp form
      T1+: S_1 <= (n-1)||C||^2 + (||C||_1^2 + |Tr C|^2)/2 (= T1 with margin phi/2; at n = 2 it is EP+_2).
    - (07:40, me) T1+ adversarial search (allcopy/t1plus/t1plus_search.py): max excess +6e-16 at (d,n) = (2,2), (3,2),
      (2,3), (3,3), (2,4). So T1+ holds numerically and is tight.
    - T1+ is set up for one-site peeling: with blocks at site 1 and T1+(n-1) on the blocks, the step closes iff
      (R')  ||Tr_A C||^2 + ||Tr_B C||^2/2 + a* b* <= ||C||^2 + s1 s2 + |Tr C|^2/2   (A = site 1, B = rest),
      a* = min_bases sum_a sqrt det X^*(|a><a| (x) I)X, b* likewise for Y. (R') is a bipartite statement; it is an
      equality whenever C = (rank one on A) (x) C'. Being tested (t1plus/rprime_test.py).

109. **T1+ (T1 with flatness margin) and the peeling test (30 Oct ~07:40-08:15).**
    - T1+: S_1 <= (n-1)||C||^2 + (||C||_1^2 + |Tr C|^2)/2 for rank C <= 2. Adversarial L-BFGS (t1plus/t1plus_search.py):
      max excess <= 6e-16 at (d,n) = (2,2), (3,2), (4,2), (2,3), (3,3), (2,4), (3,4), (2,5). Tight on the WHOLE product
      family rho (x) (cc^*)^{(x)(n-1)}, rho >= 0 of rank two on one site, any spectrum (T1 is tight there only when
      rho is flat). At n = 2, T1+ <=> EP+_2: q_2(C) >= (s1 - s2)^2/4.
    - EP+_n: q_n(C) >= 2^{-n}(s1 - s2)^2 is the natural sharp endpoint conjecture (tight on the same product family);
      it holds for rank one (block-positivity of (I-P)^{(x)K}: q_n(xy^*) >= 2^{-n}||xy^*||^2) and is closed under
      C -> C (x) (rank one on new sites).
    - Peeling fails. One-site step (R') fails at n = 2 by +||C||^2/2 at the traceless zero P (x) |c><c'| when the
      P-site is peeled (peeling the other site is an equality). At n = 3, d = 2 the best-site version also fails: a C
      with E_j = +0.140, +0.142, +0.140 at all three sites while T1+ holds there with slack -0.12
      (t1plus/rprime_fast.py, closed form alpha(n) = (sqrt(a + nQn + b.n) + sqrt(a + nQn - b.n))/2 on the Bloch sphere;
      cross-checked against the slow version). So T1+(n-1) applied blockwise is too lossy; no peeling proof of T1/T1+.
    - Paper: the sharp rank-two remark now covers every C with ran C = ran C^* (C = VMV^*, any 2x2 M) by the additivity
      of ||Tr_J .||^2 over C = Z1 + iZ2 (Hermitian parts); the same splitting reduces EP_n for such C to Hermitian rank
      two. check_remarks.py extended (VMV^* near equality: max excess -0.006; additivity error 2e-15). README updated.
    - Remark: EP_n for C that is locally qubit-supported at some site (range and corange) follows from EP_{n-1}: the
      2x2 filtering of one Werner copy is PPT hence separable, and contracting with product vectors keeps Schmidt
      rank <= 2. (This is the mechanism of Tomar's copy-removal lemma; not new.)

110. **Large-n numerics, priority re-check, EP+ vs Tomar's conjecture (30 Oct ~08:15-08:35).**
    - New vector-based search allcopy/highd/vep_search.py: never forms D x D matrices; ||Tr_J C||^2 =
      sum_kl Tr[conj(X_k) X_l^T conj(Y_l) Y_k^T] with d^|J| x d^(n-|J|) reshapes, evaluated on the smaller side;
      analytic gradients; matches ep_search.py to 2e-16 (f) / 3e-17 (grad) at (3,3), (2,5), (3,4). Cost per evaluation
      at d = 3: n = 8 0.24 s, n = 9 1.1 s, n = 10 12 s.
    - d = 3, n = 8, t = 1/2: 4 random starts, best f = +2.9e-13 (product value 0). n = 9, 10 running.
    - Priority (web, ~08:35): still nothing after 2608.02647 / Tomar's Zenodo records; the all-copy endpoint is open
      publicly; nothing on multipartite squared-partial-trace bounds beyond CRW (whose Prop. 9 is about one-site marginals
      and gives only our n = 2 case after the squaring step a^2 + b^2 <= A^2 + B^2 for a + b <= A + B, a, b <= A).
    - Tomar's Conjecture 7.1 (werner_endpoint.txt l. 1577): m_k(V) >= 2^{-k} min_l lambda_3^{(l)}(V), a THICKNESS margin
      (third local eigenvalue of P_V). Our EP+_k is a FLATNESS margin (s1 - s2)^2 2^{-k}. Both vanish on the known zeros
      (product zeros and qubit-supported planes, which are flat). They are independent strengthenings; neither implies
      the other. Tomar: "Even for two copies we know no linear lower bound m_2(V) >= c lambda_3(V)".
    - (08:37) Product-range case: if ran C = span{x1, x2} with x1, x2 PRODUCT vectors (corange arbitrary), then
      q_n(C) = <Y| Delta^* (x)_i T^i Delta |Y> with T^i = Gamma_i (x) I - (1/2)|xi_i><xi_i| >= 0 (Schmidt rank two;
      xi_i = sum_l |l>|x_l^i>, Gamma_i its qubit marginal), Delta: |k> -> |k...k>, Y = sum_k |k>|y_k>. So EP_n (and
      q_n(t) >= (1-2t)^n ||C||^2) holds for all n there. NOT NEW: it is a special case of Tomar's Lemma 2.6 (range
      inside a product of local subspaces of dimension <= 2). Recorded only as a short direct proof.
    - (08:41) Large-n numerics (vector code; allcopy/highd/vlog_*, vsharp_*.txt):
      endpoint d = 3: n = 8 (4 random) +2.9e-13; n = 9 (3 random) +1.9e-12, (2 near-product) -2.0e-15; n = 10 (1 random)
      +1.5e-10 -- always the product value 0, no counterexample.
      vsharp_search.py (EP+, T1, T1+ with analytic gradients incl. d(s1 s2) = d sqrt(det X^*X det Y^*Y), gradchecked):
      EP+_n holds (min >= 0, ~1e-16..5e-13) at d = 3, n = 4, 5, 6 and d = 4, n = 4; T1 holds (max <= 0) at d = 3,
      n = 6, 8, 10 and d = 4, n = 6; T1+ holds at d = 3, n = 6, 8, 10 (max -6.4e-10) and d = 4, n = 5.
    - (08:46) Higher d, endpoint (vep_search, 2 random starts each): d = 5, n = 6: +2.8e-12; d = 6, n = 5: +5.2e-13;
      d = 4, n = 7: +1.4e-12 -- product value, no counterexample.
      Sharp forms at higher d: EP+ holds at d = 5 (n = 3, 4) and d = 6 (n = 3); T1+ at d = 5, 6 (n = 3).

111. **EP+_2 PROVED (sharp two-copy bound with flatness term), 30 Oct ~08:48 (helper agent) + 08:50 (my check).**
    - Statement: for rank C <= 2 on H1 (x) H2 (any dims), ||Tr_1 C||^2 + ||Tr_2 C||^2 <= ||C||^2 + (1/2)||C||_1^2 +
      (1/2)|Tr C|^2, i.e. q_2(C) >= (s1 - s2)^2/4. Rank r: <= ||C||^2 + (1 - 1/r)||C||_1^2 + |Tr C|^2/r. Equality on
      rho (x) |c><c|, rho >= 0 of rank r, any spectrum; improves FHPV Thm A by (1 - 1/r)(r||C||^2 - ||C||_1^2).
    - NOT a new mechanism: FHPV (2607.24309) eq. (65) reads ||Phi(C)||^2 <= (Tr G)^2 + |Tr C|^2/r + 2 sum_{i<j}|g_ij|^2
      for their balanced decomposition (Lemma 7.1: G = Q^* Sigma Q, so Tr G = ||C||_1, Tr G^2 = ||C||^2); then
      sum g_ii^2 >= (Tr G)^2/r gives the claim. FHPV's last step throws this away by ||C||_1^2 <= r||C||^2.
    - r = 2 exact SOS identity (agent; re-derived by hand and re-checked by me, allcopy/ep2plus/mine/verify_epr.py,
      error 2.8e-15): RHS - LHS = (1/2)(g11 - g22)^2 + 4(|Pi(x1 y1)|^2 + |Pi(x2 y2)|^2 + |Pi(x1 x2)|^2 + |Pi(y1 y2)|^2)
      + ||Phi(x2 x1^* - y2 y1^*)||^2, Pi = (I - F_1)(I - F_2)/4. Ingredients: rank-one identity
      ||Phi(xy^*)||^2 = |x|^2|y|^2 + |<y,x>|^2 - 4|Pi(x (x) y)|^2 and crossed polarization
      <Phi(uv^*), Phi(st^*)> = <Phi(tv^*), Phi(su^*)> (both re-derived). Adversarial check of the rank-r bound (mine):
      max excess <= -2e-11 .. -4e-5 for (d1,d2,r) = (2,2,2), (3,3,2), (2,4,2), (4,4,2), (3,3,3), (2,3,3).
    - Agent extras: q_2 >= (s1-s2)^2 (1 + n_z^2)/4; equality families F1 rho (x) cc^*, F2 P (x) |c><c'|, F3
      mu1|a1b1><a1b1| - mu2|a2b2><a2b2|, F4 (traceless flat); more equality points exist (unclassified).
      Files: allcopy/ep2plus/agent/ (ep2plus_proof_check.py, exact_identity_check.py, ep_r_check.py, ...).
    - Now a remark in the paper ("Sharp forms with a flatness term", credited to FHPV's proof) with the n-factor
      conjectures EP+_n and T1+ and their numerics; check_remarks.py item 5 checks it. Paper is 9 pp.
    - EP+_2 = T1+(2). Multipartite T1+ / EP+_n remain open (peeling fails; FHPV crossed polarization does not close for
      n >= 3, as noted before).

112. **Tomar's two-copy margin question vs the SOS identity (30 Oct ~08:52-08:58).**
    - Tomar (werner_endpoint, Sec. 7-8): m_k(V) = min{q_k(C) : ||C|| = 1, ran C^* in V}; Conjecture 7.1:
      m_k(V) >= 2^{-k} min_l lambda_3^{(l)}(V); "even for two copies we know no linear lower bound m_2 >= c lambda_3".
    - From the r = 2 SOS identity: q_2(C) >= (s1-s2)^2/4 + 2||Pi(y1 (x) y2)||^2 with (y1, y2) the balanced corange
      pair, hence m_2(V) >= mu(V)/2 (mu <= 1/2), mu(V) := lambda_min of Pi compressed to Sym^2 V. Checked numerically
      (allcopy/tomar71/m2_mu_lambda3.py: min(m2 - mu/2) = +7.5e-7 over 300 planes, d = 3).
    - But mu/lambda_3 can be ~0.02 while m_2/lambda_3 stays >= ~0.3 (adversarial Nelder-Mead min of m_2/lambda_3 =
      0.317 at d = 3, consistent with Tomar's (4 - 2 sqrt 2)/4 = 0.293). So mu alone does not give a linear bound in
      lambda_3; the x-dependent SOS terms are needed. Not pursued further (side question; not on the all-n path).
    - Why the n = 2 SOS does not extend: crossed polarization maps the t = 1/2 form on n copies to (-1/2)^n times the
      t = 2 form, which is indefinite even on rank one, so the polarization step 2Re<a,b> = |a|^2 + |b|^2 - |a-b|^2
      has no positive form to work with for n >= 3 (for n = 2 the |J| = 1 part Phi is self-dual and positive).

113. **SOS-identity search for T1 / T1+ at n = 3 (30 Oct ~08:58-09:11): no identity of the n = 2 type.**
    - LP over a fixed library (allcopy/sos_search/sos_lp.py: |P_eps(u (x) v)|^2, crossed combos with w in {+-1, +-i},
      ||Tr_J(A + wB)||^2, scalars; u in {x1, x2, y1, y2} balanced): recovers the n = 2 EP+_2 identity exactly
      (coefficients 2, 2, 2, 2, 1, 1, 1/2 = the known SOS), but at n = 3 (d = 2) both targets are infeasible
      (min max-residual 0.066 for T1, 0.062 for T1+ over 900 samples).
    - SDP with general Gram blocks (sos_sdp.py: sector blocks M_eps >= 0 on {P_eps(u_a (x) u_b)}, crossed blocks
      N_J >= 0 on {Tr_J(u_a u_b^*)}, scalars): recovers an n = 2 identity (fresh-sample error 2e-7); at n = 3, d = 2,
      1200 samples: min max-residual 0.032 (T1) and 0.032 (T1+). So neither has a degree-4 two-copy SOS certificate on
      balanced decompositions; a proof would need multipliers (higher degree) or a different idea.
    - Verified balanced-pair formula (t1_balanced_form.py, error 3e-12): for n = 3,
      T1 slack = (d1+d2)^2 + 6|g|^2 + r_1 + r_2 + sum_i ||(y2y1^* - x2x1^*)_i||^2 - 4[p+++ + p---](y2 (x) y1)
                 - 4[p+++ + p---](x2 (x) x1),  r_k = 4 p_{m>=2}(x_k (x) y_k), (M)_i = one-site marginal.
      General n: T1 slack = d1^2 + d2^2 + 2n|g|^2 + r_1 + r_2 + sum_i ||(y2y1^* - x2x1^*)_i||^2
                 - sum_eps (-1)^m (n - 2m) [p_eps(y2 (x) y1) + p_eps(x2 (x) x1)],  m = #antisymmetric sites.
    - (09:15) **T1+ holds for every NORMAL rank-2 C, all n (proof).** C = l1 uu^* + l2 vv^*, a = |l1|, b = |l2|,
      r = Re(conj(l1) l2); RHS(T1+) = (n-1)(a^2+b^2) + (a+b)^2/2 + (a^2+b^2+2r)/2 = n(a^2+b^2) + ab + r.
      r <= 0: S_1 <= n(a^2+b^2) <= RHS (ab + r >= 0). r > 0: with theta = r/(ab) and (spade) for C_+ = a uu^* + b vv^*,
      S_1 <= (1-theta) n(a^2+b^2) + theta[(n-1)(a^2+b^2) + (a+b)^2] = n(a^2+b^2) + 2r <= RHS (r <= ab).
      The same estimate gives T1 too (2r <= (a^2+b^2+2r)/2 since r <= ab <= (a^2+b^2)/2), slightly cleaner than the
      paper's version. Numerical check (t1plus/t1plus_normal.py): max excess -1.5e-6 .. -3e-5 at (d,n) = (2,3), (3,3),
      (2,4), (3,4) (adversarial over normal C). TO ADD to the paper remark after the audit returns.
    - (09:14) More conjecture numerics: EP+_n holds at d = 3, n = 7, 8 (min +6e-15, +6e-13) and d = 4, n = 5; T1+ at
      d = 4, n = 6 and d = 5, n = 4; T1 at d = 5, n = 5. (allcopy/highd/vsharp_*_more.txt)

114. **Independent audit of both drafts (30 Oct ~08:54-09:16) and fixes (09:16-09:22).**
    - Audit (scripts in distillability/audit_1030/): NO mathematical errors; nothing presented as proved without proof.
      Part A (first-order paper, Sec. 5-6): normal-T1 proof PASS; VMV^* extension PASS (wording: the proof covers
      dim(ran C + ran C^*) <= 2, which is the VMV^* class, larger than ran C = ran C^*); SOS identity verified
      SYMBOLICALLY (also generalises exactly to r = 3, 4); rank-r bound from FHPV (65) PASS; Bernstein identity PASS
      (sympy n <= 6); n = 3 identity PASS; Section 6 rank-free failures reproduced; citations PASS; package scripts pass.
      Part B (copy-amplification revision): all 10 new certificates valid (independent exact checker), all-n formulas
      re-derived; FAILs were text-level: Tomar's six-copy LP value (0.3687, not 11/30), his 56/(25k) (k >= 9) and
      ~9/(4k) (k >= 47) bounds omitted ("k < 11d/5" false), stale four-copy table (m = 3 endpoint column), supersession
      wording, d >= 3 caveat, (iv) "widest" scope; three invalid JSON certificates (negative weights, unused).
    - Fixes applied: paper A wording (VMV^*, Lemma 2.3(b), S_3 = |Tr C|^2, rank-two Z, numerics ranges; n = 2 dropped
      from the conjecture list; T1+ for normal C added with proof sketch), README (r < d; "in our searches"; VMV^*;
      normal T1+), check_remarks.py item 6 (normal T1+). Paper B: all text fixes, table now 7/17, 3/8, 1/3 for
      d = 5, 10, inf; computer-assisted flags in the abstract; concept DOI; figure relabelled "(superseded)"; the three
      invalid certificates moved to allcopy/invalid_certs/ (not deleted). Pre-fix copy: main_2026-10-30_preaudit.tex.
    - Missing logs regenerated: T1 (d,n) = (2,3), (2,4), (2,5), (3,3); rungs d = 3 n = 3, 4, 5 (all k), d = 2 n = 3, 4,
      d = 4 n = 3, 4; EP+ d = 3 n = 3 -- all at machine-precision zero, no violation.
    - Both PDFs recompile with no overfull boxes. Neither paper posted; package NOT pushed.

115. **More on the sharp forms (30 Oct ~09:24-09:36).**
    - SOS search for the ENDPOINT form itself (sos_sdp.py target ep): d = 3, n = 2 finds an identity (fresh error
      4e-8), but d = 3, n = 3 has min max-residual 0.0095 (1200 samples): no degree-4 sector+crossed SOS on balanced
      decompositions for EP_3 either (Tomar's three-copy proof needs his heavier quartic moment relaxation; our
      generator set lacks partial-transpose-type blocks). (d = 2 is trivial: W >= 0 there.)
    - Indefinite Hermitian rank 2 (herm/herm_cases.py) also reaches ~0 at n = 3, 4 (d = 3): not an easier class.
    - Rank-r interpolation T1+_r(n): S_1 <= (n-1)||C||^2 + (1-1/r)||C||_1^2 + |Tr C|^2/r for rank <= r. Equality on
      rho (x) (cc^*)^{(n-1)}, rank rho = r; r -> inf gives (spade); n = 2 from FHPV (65); r = 1 PROVED for all n:
      sum_i rho_i (x) I <= (n-1)(Tr rho) I + rho (one-factor marginals rho_i), by induction from FHPV Lemma 6.4 using the
      cut [n-1] | n (re-derived; check_remarks.py item 7 checks the operator inequality, max eig 3e-15). Numerically
      true for r = 3, 4 at n = 3, 4 (t1plus/t1plus_rankr.py, max excess -1e-6 .. -6e-5). Added to the paper remark and
      README.
    - (09:37) Staged publish/NPT-Copy-Amplification-v2 (NOT pushed; v1 folder untouched): revised paper (audited +
      fixed), figure, 24 core certificates + corr_budget_cert_core.py, exact_simplex_cert_core.py, verify_core_certs.py
      in code/correlated_core/ (all 24 VALID there), README with Tomar inputs, "what Tomar supersedes", status of the
      revision; CITATION version 2.0. AI-mention scan clean.
    - (09:45) FHPV's balanced bound (65) does NOT extend verbatim: S_1 <= (n-1)||C||^2 + 2 g11 g22 + |Tr C|^2/2 (balanced
      gauge; stronger than T1+) FAILS at n = 3, d = 2 (+0.034 at a point with unique gauge g11 = s2, g22 = s1, where T1+
      holds with slack -0.26). (sos_search/balanced_fhpv_n2.py)

116. **T1 as a two-qubit PPT statement (30 Oct ~10:15; exact reformulation).**
    - Let R = ran C and S = ran C^* (planes, each in one copy of H = (C^d)^{(x)n}), with orthonormal bases a_k, b_l,
      C = sum M_kl a_k b_l^*. Let Pi be the projector onto R (x) S in H (x) H, N = sum_i P_i^- (number of locally
      antisymmetric sites), and k_kl = <b_l, a_k> (so Tr C = <k, vec M>, ||k||^2 = Tr P_R P_S <= 2). Then
          T1 slack = n||C||^2 + |Tr C|^2/2 - S_1(C) = 2 vec(M)^* [ (Pi N Pi)^{Gamma} + (1/4) |k><k| ] vec(M),
      Gamma = partial transpose on the S factor. So
          T1  <=>  (Pi N Pi)^Gamma >= -(1/4)|k><k|   for every pair of planes R, S.
      Derivation: S_1 = vec(M)^*(Pi sum_i F_i Pi)^Gamma vec(M), (Pi F_H Pi)^Gamma = |k><k|, and n I - sum F_i + F_H/2
      = 2N + (I - F_H)/2... equivalently (agent's form) I - |k><k|/2 + (Pi R_1 Pi)^Gamma >= 0 with
      R_1 = (n-1)I + F_H - sum F_i = 2N - 2P_A^{glob} = 4 floor(N/2) >= 0.
    - Nilpotent case (R perp S, k = 0): T1 <=> Pi N Pi is PPT, i.e. SEPARABLE (2x2), for every product R (x) S of
      orthogonal planes. n = 1: compression of P^- is I/2 (separable). n = 2: this is the two-copy theorem restricted to
      nilpotent C. General n: open; Gurvits-Barnum ball is too crude (needs ||Pi sum F_i Pi||_F <= n, have <= 2n).
    - Since (Pi N Pi)^Gamma = (n/2) I - (1/2) sum_i Gram{Tr_i(a_k b_l^*)}, the nilpotent case is just S_1 <= n||C||^2;
      the PPT language is a reformulation, not a reduction.
    - (10:20) SOS search with maximally-entangled-sector blocks added (sos_sdp_phi.py: Gram of Pi_eta(u_a (x) conj u_b),
      eta in {Phi, perp}^n, 16 pairs; plus the swap-sector and crossed blocks): n = 2 identity found (d = 3); n = 3:
      T1 d = 2 residual 0.032 -> 0.009, T1 d = 3 0.0128, EP_3 d = 3 0.0095 -> 0.0081. Still no exact degree-4
      certificate. The full LU-invariant degree-4 cone also has "mixed" blocks ((|u_a><u_b|)^{T_K} with swap
      projectors on K and Phi projectors off K: 4^n blocks), too large to test today. Direction closed for now.
    - (10:23) Nilpotent T1 via the crossed term (allcopy/nilp/crossX.py). For C = s1 u1 v1^* + s2 u2 v2^* with u's, v's
      orthonormal and span(u) perp span(v): S_1(C) = s1^2 a1 + s2^2 a2 + 2 s1 s2 Re X, a_k = S_1(u_k v_k^*) <= n-1
      (rank-one bound), X = sum_i <u1 (x) v2|F_i|u2 (x) v1> = sum_i <(v2 v1^*)_i, (u2 u1^*)_i> (one-site marginals,
      both traceless). Nilpotent T1 <=> (Re X)_+^2 <= (n - a1)(n - a2); sufficient: |X| <= 1.
      Numerics: max |X| = 1.0000 at n = 3 (d = 2, 3) -- so nilpotent T1(3) would follow from |X| <= 1 -- but
      max |X| = 1.5 at n = 4 (d = 2); the exact condition still holds there (-4e-4). At n = 3, X = 4<a|Pi_{<=1}|b>,
      Pi_{<=1} = projector onto <= 1 antisymmetric site = I/2 + (sum F_i)/4 - F_H/4, a = u1 v2, b = u2 v1. Unproved.
    - General T1 as a compression statement: with Xi = sum_i Tr_i^* Tr_i (= d x number of identity sites on the click
      basis), T1 <=> Xi compressed to L(S,R) = P_R L(H) P_S (dim 4) is <= n 1 + (1/2)|P_R P_S>><<P_R P_S| for all planes
      R, S. (n = 1: |I>><<I| compressed, ||P_R P_S||^2 <= 2.)
    - (10:28) Maximisers of |X| at n = 3 (d = 2): all four vectors are product across one site (local spectrum (1,0)),
      so the n = 3 extremum is a two-site configuration; at n = 4 two active sites push |X| to 1.5.
    - Launched d = 3, n = 11, t = 1/2 endpoint search (vep_search, 1 random start) in the background.
    - (10:27) Symmetric class (range and corange in Sym^n(C^3); allcopy/symm/sym_min.py): min q_n/||C||^2 = 0 at
      n = 2, 3, 4, 5 -- the class contains zeros (qubit-supported symmetric operators), so it is not easier.
    - At n = 3 the crossed term splits as X = 4<a|P+++ - P---|b> (a = u1 v2, b = u2 v1), and the companion
      Y = sum_k <v2 u1|F_k|u2 v1> = 4<a|P+++ + P---|b>. Plain Cauchy-Schwarz gives |X| <= 4, so |X| <= 1 needs the
      orthogonality structure; not proved.

117. **(Q') FOR THREE COPIES AT EVERY t, given Tomar's EP_3 (30 Oct ~10:28-10:32). New, verified, in the paper.**
    - Exact identity (any C): 11S_0 - 4S_1 + S_2 = (5/6)*8q_3 + (2/3) sum_i [2S_0 + S_3/2 - ||Tr_i C||^2 -
      ||Tr_{jk} C||^2] + (1/6)(2S_0 - S_3), {j,k} = complement of i. The bracket is the slack of the TWO-COPY theorem for
      the cut {i} | {j,k} (two factors of dims d and d^2; FHPV/BGH hold for arbitrary factor dims). So rung 2 at n = 3
      holds for every rank-2 C given Tomar's three-copy theorem; with rung 1 (first-order theorem) and rung 3 (= EP_3),
      the graded ladder gives (Q'): f_C(t) >= (1-2t)(1-t)^2 ||C||^2 for all t in [0,1/2], n = 3, every d.
      Checked: identity 2-3e-15 (cutlp/check_n3_rung2.py, check_remarks.py item 4); LP finds exactly this combination
      (cutlp/cut_lp.py: G2(1,2) 1/3, G3(1,1,1) 5/18, CS3 1/24 in the normalised target).
    - I had missed the CUT inequalities (grouping two copies into one factor) in the earlier n = 3 LP; T1 is NOT
      needed. Earlier claim "needs T1-weak" was relative to an incomplete set of inputs.
    - n >= 4: LP over the two- and three-copy theorems for ALL groupings (with spectators), C-S bounds, S_n <= 2S_0,
      (spade), the sharp flatness cuts (spectator-free) and N1 bounds: NO level 2 <= k <= n derivable at n = 4, 5
      (cutlp/cut_lp.py, cut_lp_n1.py; packaged as code/rung_lp.py).
    - Paper: graded-form remark rewritten (identity + conclusion + LP negative result); README paragraph added.
    - (10:33) Bootstrap LP (cutlp/boot_lp.py): for every grouping of the copies into m super-copies (others spectators),
      add the first-order bound (all m), the endpoint form (m = 2, 3) and the NEW three-copy middle rung (m = 3). Still
      NO rung 2 <= k <= n derivable at n = 4, 5, 6. Linear bootstrapping from <= 3-copy information is exhausted;
      four-copy information (EP_4) is genuinely needed, consistent with Tomar's experience.
    - (10:38) Bootstrap LP with BLOCK TRACE-NORM variables (cutlp/boot_lp_blocks.py): variables n_k = average of
      sum_blocks ||block||_1^2 w.r.t. k sites; facts n_0 <= 2S_0, n_n = S_0, S_0 <= n_k, monotone in k, the chained
      block lemma (R), (spade) with spectators, the sharp two-group bound with spectators. Still NO rung at n = 4, 5.
    - (10:43) INDEPENDENT VERIFICATION of item 117 (agent, scripts + logs in audit_1030/n3/): PASS on all four items.
      (1) identity exact in sympy with the six cut norms as independent symbols (no rank condition), numerics 3.7e-15;
      (2) each bracket is exactly the two-copy slack for the cut H_i | H_j (x) H_k after a unitary reordering (1.9e-15);
      FHPV Thm A and BGH Thm 1.1 are stated for arbitrary finite factor dimensions; Tomar's Thm 1.2 is stated for
      arbitrary H_1, H_2, H_3 and any rank-2 C (normal or not); (3) ladder identity symbolic n = 1..7 and general n;
      brackets at n = 3 are 0, (4S_0 - S_1)/2, (11S_0 - 4S_1 + S_2)/4, q_3; (4) counterexample hunt d = 2, 3, t in
      [0.02, 0.5] (random + near-equality starts): min f_t in [-7e-16, 0]; P (x) cc* (x) cc* is a strict local min
      (f/eps^2 >= 11.6 at d = 3, >= 3.26 at d = 2); random starts stall at positive local minima near t = 1/2 (evidence,
      not a certificate). Wording point taken: abstract now says "So, given that theorem, the multiplicative form holds
      for three copies." Recompiled, synced to the package.
    - (10:40) "Trace-norm multiplicativity" for ALL operators, g_Z(t) >= (1-t)^{n-1}(||Z||^2 - t||Z||_1^2)
      (allcopy/tmc/tmc_search.py): FALSE at t = 1/2 for rank 3 (d = 3, n = 2: -1/2 vs -1/4) and at t = 0.8 (d = 2).
      Same as the "all-order Han" item 60s (violator (I/3) (x) Phi_3). Rank 2 is essential. Closed.

118. **Midday (30 Oct ~10:50-11:20).**
    - Blockwise EP+_2 relaxation of rung 2 (allcopy/rung2blk/blk_relax.py): q_S(C) >= (1/4) sum_ab (s1-s2)^2(C_ab)
      for any bases of the untraced copies, so rung 2 would follow from sum_{|S|=2} w_T(X) w_T(Y) <= (n-1)/2 ||C||^2
      (w_T = min over bases of the local Pluecker mass sum_a |^2 X_a|). Tight on P_U (x) cc^* (x) cc^*, but FALSE for
      random C at d = 3, n = 3 (1.03-1.06 > 1 with BFGS inner minimisation, 12 restarts) while the true rung-2 slack is
      ~1.8. The blockwise flatness margin throws away too much. Closed.
    - Priority re-check (web + GitHub search, ~11:05): nothing beyond three copies. New only: GLiuax/d4-three-copy-werner
      (Ao-Xiang Liu, three copies at d = 4, computer-assisted, released 15 Oct, metadata 28 Oct; explicitly no claim for
      four or more copies) -- covered by Tomar's every-d three-copy theorem. ipitchford/three-copy-werner-undistillability
      (d = 3, three copies, 26 days old). No all-copy claim anywhere.
    - T1 restated as a crossed Cauchy-Schwarz: T1 <=> |<x1 y2|Nt|x2 y1>|^2 <= <x1 y1|Nt|x1 y1><x2 y2|Nt|x2 y2> for all
      x's, y's, with Nt = sum_i P_i^- + F/4 (EP is the same statement for (I - F/2)^{(x)n}). With SVD vectors this is
      copositivity of the 2x2 matrix [[n11 + |t1|^2/4, Re N12 + Re(t1 conj t2)/4], [., n22 + |t2|^2/4]] -- the item-116
      crossed-term form again. No new proof.

119. **TWO-COPY THICKNESS MARGIN PROVED (30 Oct ~11:20-12:00; answers Tomar2 Sec. 8: "Even for two copies we know no
     linear lower bound m_2(V) >= c lam_3(V) with c > 0 on all planes").** Scripts: allcopy/thick2/.
    - Statement: rank C <= 2 on H1 (x) H2 (any dims), V a plane containing ran C (or co-range): q_2(C) >= c min(tau_1(V),
      tau_2(V)) ||C||^2 with c = 1/(60 + 24 sqrt 2) > 1/94; tau_l = sum of the eigenvalues beyond the top two of the
      reduction of P_V on factor l (tau_l >= lam_3^(l)). So m_2(V) >= min_l lam_3^(l)(V)/94. (Numerical inf of the ratio
      ~0.29, Tomar's conjectured constant 1/4.)
    - Step 1: from the r = 2 SOS identity in the paper, q_2 >= (s1-s2)^2/4 + 2||Pi(x1 (x) x2)||^2 (balanced range vectors).
    - Step 2 (pair lemma): orthonormal w1, w2 spanning V: Delta := 4||Pi(w1 (x) w2)||^2 >= min(tau_1, tau_2)/3
      (numerically sharp constant 1/2, equality at W_j = U_j/sqrt d).
      (a) exact identity Delta = 1 - Tr(A1 A2) - Tr(B1 B2) = 1 - Tr rho_2^2/2 + ||A1 - A2||^2/2 (A, B = marginals,
          rho_2 = B1 + B2); (b) spectra with sum 2: 2 - Tr rho^2 >= tau + (1 - mu1)(mu1 - mu2);
      (c) LEMMA B: for A >= 0 on C^2 (x) K with Tr_K A = I_2: lam_max(A) <= 1 + ||A_00 - A_11||_F / sqrt 2 (sharp; equality
          on lam Phi Phi^* + (2-lam) Phi' Phi'^*, Bell-type; for qubit K it is the Bell-tetrahedron facet inequality).
          Proof: dual certificate. Top eigenvector psi = sqrt p q1 a + sqrt(1-p) q2 b, rotate so q1 = (cos th/2, sin th/2);
          Z = I/2 + (p - 1/2) sin th sigma_x, Y = [cos th (aa^* - bb^*) - 2 sqrt(p(1-p)) sin th (ab^* + ba^*)]/sqrt 2;
          Tr Z = 1, ||Y|| <= 1, and K := Z (x) I + sigma_z (x) Y/sqrt 2 restricted to C^2 (x) span(a,b) is a RANK-TWO
          PROJECTOR with K psi = psi (checked entry by entry: each entry of K^2 - K is a multiple of c^2 + s^2 - 1), so
          K - psi psi^* >= 0. Applied to A = sum_jk |j><k| (x) Tr_2(w_j w_k^*) (same nonzero spectrum as rho_2).
      (d) pivot bound: for unit f in H2, Delta >= lam_min(Gamma_f) tau_1, Gamma_f = compression of I (x) ff^* to V
          (mixed-sector part of Pi(w1 (x) w2) w.r.t. f / f-perp; Ky Fan). f = top eigenvector of rho_2: lam_min >= mu1 - 1.
      Combine: mu1 <= 1: Delta >= tau_2/2; mu1 > 1: Delta >= max((2 - mu1) tau_2 / 2, (mu1 - 1) tau_1) >= min/3.
    - Step 3: non-flat interpolation: x_j = sum_k sqrt(s_k) Q_kj v_k; ||Pi(x1 x2) - s Pi(w1 w2)|| <= (1/sqrt2 + 1/2) delta;
      minimise delta^2 + 2(s sqrt(m/12) - b delta)^2 -> q_2 >= s^2 m / (6(1 + 2b^2)), ||C||^2 <= 4 s^2.
    - Numerics (chain_check.py): certificate PSD (min eig -1e-9, rounding on near-degenerate draws), Lemma B max
      violation +1e-13 over 9000 random A, pair ratio >= 0.787 (random), final ratio >= 1.13 (random); optimisers:
      pair inf 1/2 (g_probe, g2_probe), Lemma B sup ratio exactly 1/sqrt 2 (l1_probe), SDP optimum exactly 1 (l1_sdp).
    - (11:57) Side observation (allcopy/monog/eig_monog.py): for pure psi = (|0>alpha + |1>beta)/sqrt2 on a qubit (x)
      n sites, sum_i (lam_max(2 rho_{a i}) - 1)_+ <= 1 numerically (max exactly 1 at d = 2, n = 2, 3 and d = 3, n = 2).
      It implies the first-order bound (ancilla form sum_i (2 rho_ai - 1) (x) I <= I) but nothing new for the endpoint;
      Lemma 8 reduces it to sum_i min_n ||S_n^(i)||_F <= sqrt 2 (Bloch-operator monogamy). Not pursued.
    - T1 in ancilla form (rho_a = I/2): rho + sum_i (I - 2 rho_ai) (x) I >= 0; at n = 2 this is the two-copy theorem.
    - (12:02) INDEPENDENT REFEREE (agent; scripts + logs in audit_1030/thick/): PASS on all four items, no
      counterexample, no math error. Lemma 8: sympy P = Z(x)I + sz(x)Y/sqrt2, P^2 = P, P psi = psi; SDP/local/random hunts:
      max gap -5e-10 / 3e-14 / 1e-12. Lemma 9: steps (i)-(iv) checked, inf Delta/min tau = 0.50000 (d = 3x3, 3x4, 4x4).
      Proposition: constant arithmetic confirmed (60 + 24 sqrt2 = 93.94); exact m_2(V) search gives inf m_2/min tau =
      m_2/min lam_3 = 0.29289 = 1 - 1/sqrt2 at d = 3 and 3x4 (= Tomar's value). Tomar Sec. 8 quote verified; wording fair.
      GAP (presentation): the SOS identity was only "one checks" -> now DERIVED in the paper (rank-one relation from
      4 Pi = I - F1 - F2 + F1F2 and crossed polarization <Phi(uv*),Phi(st*)> = <u t|F1 + F2|v s>). Also fixed: rank <= 1
      case cites SongChen Prop. 8; Bell-diagonal remark removed; block labels in (iii); L = span{g1,g2} (was G); "both
      sides commute with I (x) E" added; abstract quotes. Recompiled (12 pp), package synced, README bullet + check_thickness.py.
    - (12:07) PSD-case shortcut dead (allcopy/psdcase/cross_min.py): for rho = p uu* + (1-p) vv*, the cross term
      R(u,v) = <u v|(x)(F_s - 1/2)|u v> reaches -4 * 2^{-3} at n = 3 (d = 2, 3), so R >= -2^{-n} is false and Song-Chen's
      rank-one bound alone cannot give the PSD case; it is the n-copy Pluecker inequality (open for n >= 4).
    - (12:10) n = 11 endpoint search finished (allcopy/highd/vlog_d3_n11_t0.5_gauss.txt): d = 3, 1 random start, 59 its
      (5877 s): f = +1.0e-6 (product value 0). Positive, no counterexample; endpoint search now covers n <= 11 at d = 3.
    - (12:13) STANDALONE NOTE drafted: distillability/thickness_note/main.tex (6 pp): "A thickness margin for the two-copy
      Werner inequality" (Theorem 1 = Prop. thick, Lemma 2 = qubit lemma, Lemma 3 = SOS identity with derivation,
      Lemma 4 = pair lemma; remarks on constants, Choi-state reading, k >= 3 open). Same refereed text. Staged package
      publish/NPT-Two-Copy-Thickness (paper, code/check_thickness.py, README, MIT LICENSE, CITATION.cff), NOT pushed.
      AI-mention scan clean. Priority searches (web, 12:13): nothing on Tomar's two-copy question; QIQCOP open-problem entry
      on the endpoint Holevo-Werner channel (no prize, last edit 15 Sep) lists k >= 3 as unsolved.

120. **Trace-norm multiplicativity BELOW the PPT point (30 Oct ~12:15-12:23; allcopy/tmc/).**
    - Conjecture (TMC-PPT): for EVERY operator Z on (C^d)^{(x)n} and 0 <= t <= 1/d,
        sum_J (-t)^{|J|} ||Tr_J Z||^2 >= (1-t)^{n-1} (||Z||^2 - t ||Z||_1^2).
      t -> 0 derivative = (spade) (Theorem 1). Equality on P (x) (cc^*)^{(x)(n-1)}, P >= 0 of any spectrum. For rank <= 2
      it gives (Q') on [0, 1/3] for every n (d = 3); at t = 1/d it says the fully traceless part satisfies
      ||Pi^{(x)n} Z||^2 >= (1-1/d)^{n-1}(||Z||^2 - ||Z||_1^2/d). At d = 2, t = 1/2 it contains EP+_n for qubits.
    - Numerics (tmc_search.py, min of the smooth factorised gap): holds at (d,n,t) = (3,2,{0.25,0.3,1/3}),
      (3,3,{0.2,0.3,1/3}), (4,2,{0.2,0.25}), (2,2,{0.4,0.5}), (2,3,0.5), (2,4,0.5): min gap +4e-12 .. +3e-10, equality reached.
      FAILS immediately above 1/d for rank 3: d = 3, n = 2 at t = 0.34, 0.35, 0.37, 0.40, 0.45 (g = 1 - 3t < RHS); so no
      window above the PPT point from this route (as expected: rank 3 = full Schmidt rank at d = 3).
    - Induction attempts: splitting M_t = (1 - dt) id + dt Pi at one site reduces the step to a block inequality
      (1-dt) sum f(Z_ab) + dt sum f(Z_ab - delta_ab Y/d) >= (1-t) f(Z), f = (||.||^2 - t||.||_1^2)_+; at t = 0 it is the
      block lemma (R). FAILS in a fixed block basis (rank 2: -0.045 at d = 3, t = 1/3; -0.037 at d = 2, t = 1/2;
      block_ppt.py) but every fixed-basis minimiser turned positive (+0.04..+0.08) after optimising the basis
      (block_ppt_basis.py) -- a basis-dependent statement, not proved. The SVD shortcut (pairwise cross terms
      Re<u1 v1^*, M_t^n u2 v2^*> >= -t(1-t)^{n-1}) FAILS (reaches -t; cross_ct.py).
    - (12:26) Alternative one-site split (Z = Z' + (I/d) (x) Tr_n Z; block_ppt2.py) gives the same failures at t = 1/d
      (the two splits coincide there) and worse at t = 0.2 (-0.026). One-site fixed-basis induction is dead for TMC-PPT.
      Added to the paper as a conjecture remark ("Below the PPT point"), with the numerics and the failure above 1/d.
    - (12:42) PSD case of TMC-PPT = "all-order Han for a in [-1/d, 0]". In sector form (weights W_m of rho (x) rho in
      the sectors with m locally antisymmetric sites): sum_m W_m phi_t(m) >= 0, phi_t(m) = (1-t)^{n-m}(-1)^m(1+t)^m -
      (1-t)^{n-1}((-1)^m - t); phi(0) = phi(1) = 0, phi(2) > 0, phi(3) < 0, alternating. n = 2: trivial (= Audenaert /
      Tsallis-2 subadditivity). n = 3: W_3 <= ((1-t)/(1+t)) W_2. Side branch, not pursued.
    - (12:40) Natural basis rules for the block step (eigenbases of site marginals of ZZ*, Z*Z, |Z|+|Z*|, Re Tr_K Z) all
      fail (~ -0.04, basis_rules.py); min over Z of the OPTIMISED-basis gap is positive in the first outer start
      (+0.024, d = 2, t = 1/2, minmax_basis.py), so the step plausibly holds with a Z-dependent basis. Not proved.
    - (12:45) Convexity route dead (allcopy/convex/convex_f.py): f_C(t) = q_n(t,C)/((1-t)^{n-1}||C||^2) has f(0) = 1 and,
      by TMC-PPT, f(1/3) >= 1/3; convexity on [0,1/2] would give f(1/2) >= (3/2) f(1/3) - 1/2 >= 0 (the endpoint). But f
      is NOT convex: min f'' = -5.9 at d = 3, n = 2 (at C with f(1/3) ~ 0.74-0.84, f(1/2) ~ 0.52-0.68, i.e. far from the
      boundary). No uniform-in-n slack argument available.
    - n = 2 case of TMC-PPT is equivalent (affine in t) to its t = 1/d endpoint: S_1(Z) <= ||Z||^2 + (1 - 1/d)||Z||_1^2 +
      |Tr Z|^2/d for EVERY Z on C^d (x) C^d (t = 0 is (spade)). Equality at I_d (x) cc^*. This is the FHPV rank-r bound with
      r = d but for ALL ranks -- stronger than FHPV for rank > d; numerically true (tmc_search n = 2). Unproved.
    - (12:47) Click-mixture idea dead (by hand): if the click distribution P(K) = ||C_K||^2/||C||^2 were a mixture of
      product Bernoulli laws with p_i <= 2/3, EP_n would follow (each component gives prod(1 - 1.5 p_i) >= 0), and with one
      p_i <= 2/3 and the rest <= 1/3 even (Q'). But C = Phi Phi^* (n = 2, d = 3, rank one) has P(empty) = 8/9,
      P({1,2}) = 1/9, P({1}) = P({2}) = 0 (perfectly correlated clicks), which is not such a mixture.
    - Background: vsharp ep+ d = 3 n = 9 and t1 d = 3 n = 12 launched 12:46 (allcopy/highd/vsharp_epplus_d3_n9.txt,
      vsharp_t1_d3_n12.txt).
    - (12:50) Literature check, tensor-stable positivity: van der Eyden-Netzer-De las Cuevas, "Halos and undecidability
      of tensor stable positive maps" (arXiv 2110.02113, J. Phys. A 2022): essential tsp maps over the HYPERcomplex
      numbers via an infinitesimal eta below all n-copy windows eps_n (C_P - eta I, C_P separable, rank-deficient, no
      product vector in its kernel); NPT bound entanglement "in the halo"; nothing transfers to C because "for all n" is
      not first-order. Conjecture: tsp is undecidable (which would imply essential tsp maps over C). No usable mechanism.
      Also Mueller-Hermes et al. 1805.11570: tensor-stable decomposable maps are trivial. No 2025-26 all-n progress found.
    - Rank-penalising potential (allcopy/potential/potential_k*.py): N_k(Z) = (s1 + s2 + k sum_{i>=3} s_i)^2 (= ||Z||_1^2 on
      rank <= 2). Rank-free endpoint statement q_n(Z) >= 2^{1-n}(||Z||^2 - N_k(Z)/2) for ALL Z (would give EP+_n for
      rank 2). Thresholds at d = 3: n = 2: k* in (1.3, 1.5); n = 3: (1.85, 2.0); n = 4: (2.0, 2.5). Grows ~0.4-0.5 per
      copy: no universal potential of this form (k = 1, the trace norm, fails at every n >= 2). An n-dependent k_n is
      harmless for rank 2 but gives no induction mechanism (peeling's -t g(Tr_n Z) term needs an upper bound at the
      2^{-n} scale; M_{1/2} <= I only gives ||Tr_n Z||^2). Closed.
    - (12:56) Background sharp-form runs done: EP+_9 at d = 3 holds (min +5.2e-11, 2 starts; vsharp_epplus_d3_n9.txt);
      T1 at d = 3, n = 12 holds (max excess -4.8e-8, 1 start; vsharp_t1_d3_n12.txt). Paper numerics updated
      (EP+ for 3 <= n <= 9 at d = 3; T1 adds n = 12). Recompiled, package synced.
    - (12:56) Min-max of the optimised-basis block step (d = 2, t = 1/2, rank 2; minmax_basis.py, 3 outer starts):
      +2.4e-2, +4.4e-3, +4.3e-4 -- decreasing toward 0 from above (tight at the equality family), no violation found.
      For qubits the PPT-side conjecture at t = 1/2 reads: the weight-n Pauli mass satisfies
      ||Pi^{(x)n} Z||^2 >= 2^{-(n-1)}(||Z||^2 - ||Z||_1^2/2) (a "high-pass" Pauli energy vs trace norm inequality);
      possibly reachable with hypercontractivity-type tools. Not pursued today.
    - (13:02) Tomar lifted form CHECKED (allcopy/thick2/lifted.py): m_2(V) = lambda_min(L),
      L = I - rho1Q (x) I - rho2Q (x) I + Xi Xi^*/2 on C^2_Q (x) H1 (x) H2, Xi = (|0>w1 + |1>w2)/sqrt2, rho_iQ the (Q,H_i)
      marginals of Xi Xi^* (so 2 rho_iQ has qubit marginal I and the spectrum of the OTHER copy's reduction of P_V).
      Matches the direct m_2 to 6 digits on 6 random planes; minimiser nearly orthogonal to Xi (overlap^2 1-10%).
      Route to Tomar's 1/4: (sharp pair constant 1/2 would give 1/4 for PSD flat C via Tr(Pi|Sym^2 V) >= 2||Pi(y1 y2)||^2
      >= m/4); general C needs the mixed terms. Left for a future session.

121. **Afternoon, 30 Oct (~13:05-13:40): background run done; three all-n ideas killed; two-copy margin refined.**
    - (13:07) EP+ at n = 10, d = 3 HOLDS: min of q_n - 2^-n (s1-s2)^2 = +4.1e-10 (1 start, 358 s;
      allcopy/highd/vsharp_epplus_d3_n10.txt). Paper numerics now "3 <= n <= 10 at d = 3"; recompiled, synced.
    - Cross-term lemma for the n = 2 PPT-side inequality (allcopy/tmc2/ctl.py) FALSE: pieces Z1, Z2 with orthogonal
      ranges and co-ranges have Re<Phi(Z1),Phi(Z2)> - [(1-1/d)|Z1|_1|Z2|_1 + (1/d)Re(TrZ1 conj TrZ2)] up to
      +0.333 |Z1|_1|Z2|_1 (d = 3, r = 1), +0.50 (d = 2). Decomposition route to TMC-PPT n = 2 closed.
    - Pairwise (off-diagonal) bound for TMC-PPT (allcopy/tmc2/pairwise.py) FALSE: -Re G12 reaches 2x, 4x the needed
      t(1-t)^{n-1} at (d,n) = (2,2), (2,3); 1.5x at (3,2). Copositivity-by-entries route closed.
    - Zero-free region (allcopy/stability/roots.py): t -> q_n(t,C) has complex roots with Re t < 1/2 (e.g. 0.28+1.69i
      at n = 3, d = 3; optimised Re root 0.24; 0.33 already at n = 2). No half-plane stability; closed.
    - Pair lemma, sharp form (allcopy/pair_sharp/additive.py, iii_plus.py, ql_plus.py): numerically
        Delta >= (1/2)(2 - mu1) tau2 + (mu1 - 1) tau1   (mu1 > 1), tight;  hence Delta >= (1/2) min(tau1, tau2) (sharp).
      It reduces to a refined qubit lemma (L2): ||A00 - A11||^2 >= 2(lam-1)(lam-1+tau(Tr_{C^2} A)), numerically tight
      (min gap 0.000 at dim K = 3, 4), while the stronger (L1) ||D||/sqrt2 >= (lam-1) + tau/2 is FALSE (-0.22). Not proved.
      Value: constant 1/94 -> ~1/37 (with also the normalisation ||C||^2 = 2s^2 + 2 delta^2 instead of 4 s^2, which alone
      gives ~1/53). Not applied to the refereed text.
    - MAX-VERSION of the margin (allcopy/pair_sharp/maxtau.py, thinthick.py, golden.py): numerically
        m2(V) >= ((3 - sqrt5)/4) max_l tau_l(V),     (3 - sqrt5)/4 = 0.190983...,
      with the infimum attained at V* = span{|00>, (|01> + |12>)/sqrt2} (rho1 = diag(1.5, .5, 0), rho2 = diag(1, .5, .5),
      tau1 = 0, tau2 = 1/2, m2 = (3-sqrt5)/8 to 7 digits; same value at d = 4). Consistent with Tomar's equality
      classification (zeros need BOTH local supports <= 2). Our proof cannot give it: on V_eps =
      span{g1 f + eps g2 x, g2 f + eps g1 y} (tau1 = 0) the pair term Delta ~ tau2^2 while m2/tau2 -> 1/2; the margin
      sits in the mixed SOS terms 4||Pi(x_j (x) y_j)||^2 and ||Phi(x2x1* - y2y1*)||^2 (sos_terms.py).
      inf m2/min tau = 0.2937 (= 1 - 1/sqrt2, Tomar's class), inf m2/(tau1+tau2) = 0.1476.
    - Thin-copy reduction (EP_{k-1} => EP_k when a local support of ran C or ran C^* has dim <= 2, via the separable
      compression I - |Omega_W><Omega_W|/2 of X at that copy): already in Tomar (a first failure must have all local
      supports >= 3). Not new.

122. **SHARP PAIR LEMMA PROVED (30 Oct ~13:40-13:51): Lemma 2(b) refined qubit lemma; Theorem constant 1/94 -> 1/37.**
    - Convex reformulation: for a FIXED unit psi (Schmidt p, frame angle th) and eta = <psi|A|psi> - 1, minimise
      ||A00 - A11||^2 - 2 eta Tr(E^perp rho) over {A >= 0, Tr_K A = I, <psi|A|psi> = 1 + eta}: cvxpy optimum = 2 eta^2
      EXACTLY at every grid point (l3_sdp.py, l3_detail.py; equality with eps > 0 in general).
    - Dual certificate read off numerically (l3_dual.py): Y = (mu/4) Yhat, Z = -mu Z0 (Z0, Y0 the qubit-lemma
      certificate), mu = 2 eta / ell, ell = lambda_min(Z0) = 1/2 - |p-1/2| sin th.  Key identity
      ||Y0||^2 = cos^2 th + 4 r^2 sin^2 th = 1 - 4u^2 = 4 ell (1 - ell),  u = |p-1/2| sin th.
    - PROOF (Lemma 2(b)): mu(Z0 (x) I + sz (x) Y0/sqrt2 - psi psi^*) - 2 eta I (x) E^perp >= 0 (blocks: mu(P - psi psi^*) on
      C^2 (x) E, (mu Z0 - 2 eta) (x) E^perp >= 0). Pair with A: Tr(Y0 D)/sqrt2 >= eta + ell eps. Cauchy-Schwarz:
      ||D||^2 >= 2(eta + ell eps)^2/(4 ell(1-ell)) >= 2 eta(eta + eps), last step
      (eta + ell eps)^2 - 4 ell(1-ell) eta(eta+eps) = ((1-2ell) eta - ell eps)^2.  Holds for ANY unit psi.
      Random check (verify_l3.py, 6671 instances incl. non-eigenvectors): all three steps >= -2e-13.
    - Consequence (iii+): ||A1 - A2||^2 >= 2(mu1-1)(mu1-1+tau1)  =>  Delta >= (1/2)(2-mu1) tau2 + (mu1-1) tau1 (mu1 > 1)
      => Delta >= (1/2) min(tau1, tau2), SHARP (orthogonal unitaries: Delta = 1 - 2/d = tau/2). Step (iv) no longer needed.
    - Theorem constant: with kappa = m/8 <= 1/4, ||C||^2 = 2 s^2 (1 + x^2), two cases in x = delta/s:
      q2/||C||^2 >= kappa/((1+2beta^2)(1+kappa/beta^2)) >= kappa/(6 - sqrt2) = m/(48 - 8 sqrt2) ~ m/36.7.
      So m2(V) >= min_l lambda3/37 (was /94).
    - Applied to thickness_note/main.tex (6 pp) and first_order_tex/main.tex (13 pp, + one sentence on the max-version
      numerics), both recompiled clean; backups *_2026-10-30_presharp.tex. New remark in the note: max-version numerics
      ((3-sqrt5)/4 at V*, m2(V*) = (3-sqrt5)/8 to 15 digits, vstar.py) and the V_eps obstruction (wording checked:
      over ALL bases of V_eps the pair term is O(tau2) (veps_basis.py), but at the minimising C the kept terms are
      O(tau2^2) (sos_terms.py)).
    - Packages: check_thickness.py rewritten (adds Lemma 2(b) test, ||Y||^2 = 4l(1-l), refined pair bound, orthogonal
      unitaries, new constant) -> all pass; synced to both publish/ packages with their labels; READMEs updated;
      AI-mention scan of PDFs/READMEs clean.
    - One referee agent launched ~13:50 on the changed parts (Lemma 2(b), Lemma 4 sharp, new constant, remark numerics).

123. **PSD case of Tomar's Conjecture 7.1 (k = 2) with the conjectured 1/4; priority re-check (30 Oct ~13:50-13:57).**
    - For C >= 0 of rank two with range V: q_2(C) >= (1/4) min_l tau_l(V) ||C||^2 (hence >= (1/4) lambda_3 ||C||^2).
      Proof: for PSD C the decomposition has Y = X, so 2q2 = 2 delta^2 + 4 sum_{j,k} ||Pi(x_j (x) x_k)||^2; this sum is
      invariant under x -> xU, so equals the eigenbasis value: 2q2 = 2 delta^2 + 2 s1^2 E(v1) + 2 s2^2 E(v2) + 2 s1 s2
      Delta(v1,v2), E(v) = 1 - Tr rho_v^2 (identity checked to 1e-14, psd_quarter.py). Sharp pair lemma: Delta >= m/2.
      Need delta^2 (1 - m) + s1^2 E(v1) >= 0: trivial if m <= 1; if m > 1, Ky Fan gives m <= tau_1 <= 2 - p1 - p2,
      so E(v1) >= 1 - p1 >= m - 1, and s1 >= delta. Numerically the PSD ratio is >= 0.57 (d=3), 0.44 (d=4), 0.40 (d=5).
      To be added to the note/paper after the referee of item 122 returns.
    - Priority re-check (~13:55): arXiv API (Werner AND distillability, newest first): nothing after 2610.12454 (Lami,
      PPT distillation, unrelated); Zenodo: Tomar's two records unchanged since 28 Oct (rev. 3); GitHub: nothing new.
      No competing result on the thickness margin or n >= 4 endpoint found.

124. **tau-version of Tomar's 1/4 is FALSE for d >= 5; normal C (30 Oct ~13:58-14:06).**
    - Normal rank-2 C = l1 v1v1* + l2 v2v2*: q2 = |l1|^2(1/4 + E1) + |l2|^2(1/4 + E2) + |l1 l2| cos(phi)(Delta - 1/2)
      (checked to 3e-15, star.py). cos(phi) = +1 is the PSD case (item 123). cos(phi) = -1 needs
      (star) (2 Delta - 1)^2 <= (1 + 4E1 - m)(1 + 4E2 - m) when Delta > 1/2 (copositivity of the 2x2 form).
    - Hermitian example v1 = |00>, v2 = sum_{i>=1} |ii>/sqrt(d-1), C = v1v1* - t v2v2* (d5_example.py):
      min_t q2/(tau ||C||^2) = 0.2929 (d=3, = Tomar's extremal 1 - 1/sqrt2 at t = sqrt2 - 1), 0.2500 (d=4),
      0.2324 (d=5), 0.2229 (d=6), 0.2128 (d=8). So q2 >= (1/4) min_l tau_l ||C||^2 FAILS for d >= 5 (random/NM searches
      had missed it: normal_quarter.py reported 0.261 at d=5). With Tomar's lambda_3 the ratios are 0.70, 0.89, 1.28 —
      no conflict with his Conjecture 7.1. At d = 3, tau = lambda_3. Consequence: the right target for the 1/4 is
      lambda_3 (Tomar's form); our PSD theorem with tau is still fine (PSD excludes the example); the note's sentence
      "the same number comes out with tau" is a d = 3 statement and gets a caveat. (star) itself fails at d = 5 for the
      same configuration ((1-m)(1+4E-m) = 0.8125 < 1); the lambda_3-version of (star) is what normal C would need.

125. **Referee 2 PASS; TOMAR'S 1/4 PROVED FOR ALL NORMAL C (30 Oct ~14:06-14:27).**
    - Referee of item 122 (Lemma 2(b), sharp Lemma 4, constant 1/(48-8sqrt2), remark numerics): PASS on all four items.
      Exact check: m2(V*) is the smallest root (3-sqrt5)/8 of det(M - xG) (factorised; next root (2-sqrt2)/4). Wording
      fixes applied: normalisation sentence moves psi too (eta, E, eps unchanged); "Hilbert-Schmidt-orthogonal
      unitaries", d >= 3 for sharpness; the 'both cases' step 2beta^2 + 2nu <= (1+2beta^2)(1+nu/beta^2) made explicit;
      notation: Lemma 2's mu -> gamma, Section 5's kappa -> nu, x -> zeta; V_eps -> V_xi, "every operator that attains",
      pair (y1,y2) of the co-range; flatness term defined; unused label eq:pair removed.
    - NEW THEOREM (note Section 6, Theorem 5; paper paragraph "Normal operators"): for normal C of rank two with range V,
      (a) C >= 0: q2 >= (1/4) min_l tau_l ||C||^2 and q2 >= (1/10) max_l tau_l ||C||^2;
      (b) general: q2 >= (1/4) min_l lambda_3^{(l)} ||C||^2 = Tomar's conjectured inequality.
      Proof: q2 = s1^2(1/4 + E1) + s2^2(1/4 + E2) + s1 s2 cos(phi)(Delta - 1/2) (direct); Ky Fan tau_l <= E1 + E2;
      Weyl lambda_3 <= lambda_2 + lambda_2 <= min(1/2,E1) + min(1/2,E2); cos(phi) = +1 is (a) (uses Delta >= m/2 from the
      sharp pair lemma); cos(phi) = -1 uses Delta <= 1 and (1+3e1-e2)(1+3e2-e1) = 1 + e1(2-3e1) + e2(2-3e2) + 10 e1e2 >= 1.
      The d = 3 extremal example of Tomar (|00><00| - (sqrt2-1)|psi><psi|) is Hermitian, so this covers it.
      Numerics: normal_lam3.py (ratios >= 0.293, 0.301, 0.313, 0.380 at d = 3..6), psd_quarter.py, psd_max.py.
    - Documents: note now 8 pp (Section 6), paper 13 pp (paragraph + abstract/intro sentences); check_thickness.py adds
      check 4 (formula, (a), (b), the d >= 5 example); both packages synced; READMEs updated; AI scan clean.
    - Referee 3 launched ~14:26 on the normal-operator section only.

126. **General-C structure at two copies (30 Oct ~14:28-14:35).**
    - Random planes (d = 3, nonnormal_gap.py): m2/lam3 min 0.561, median 0.732; the best NORMAL C with range V gives
      min 1.40, median 2.19 -> the minimiser is far from normal for every random plane; the normal theorem is not a
      reduction. Within C = VMV* (range = co-range) the minimiser IS normal (vmv_quarter.py: inf 0.2930 at d = 3,
      0.2957 at d = 4, non-normality ||[M,M*]||/||M||^2 = 0.013, 0.003) -> VMV* class looks provable next.
    - SOS split at the minimiser over 25 random planes (sos_random.py; term / lam3 ||C||^2): Pi(y1y2) (co-range pair)
      0.48-1.29; Pi(x_j y_j) 0.02-0.48; Pi(x1x2) 0.02-0.26; Phi 0.08-0.36; flatness <= 0.22; total 2q2 >= 1.09 (Tomar
      needs 0.5). Pi(y1y2) + flatness >= 0.54 > 0.5 on these planes, but at Tomar's extremal planes all terms matter.
    - BUG FOUND AND FIXED in sos_terms.py lifted_min: the polarised Hermitian form's eigenvector must be conjugated for
      complex planes (eigenvalue was right). The V_xi analysis (item 121/122) used REAL planes, where it does not matter;
      referee 2 independently confirmed those numbers. dbg_cmp.py checks the fix.

127. **Re/Im splitting: Tomar's 1/4 for every C with range and co-range in one plane (30 Oct ~14:35-14:39).**
    - Identity for EVERY operator C and every n: q_n(C) = q_n(Re C) + q_n(Im C), ||C||^2 = ||Re C||^2 + ||Im C||^2
      (partial traces of Hermitian operators are Hermitian, Tr(PQ) real) -- reim.py, rel. error 4e-16 (n = 2, 3).
    - Hence for C = V M V^* (range and co-range in the plane V, M any 2x2): Re C, Im C are Hermitian with range in V, so
      Theorem 5(b) (Hermitian case) + rank-one q2(lambda vv*) = lambda^2(1/4 + E(v)) give q2(C) >= (1/4) min lam3 ||C||^2.
      Explains vmv_quarter.py (minimiser normal). Drafted as a corollary (scratchpad cor_vmv.tex); to be added after
      referee 3 returns. Does NOT reach general C: Re C, Im C can have rank 4.
    - Sharp constant at d = 3 for this class (1 - 1/sqrt2, attained by Tomar's Hermitian example) reduces to the qutrit
      inequality (*_A): 1/2 - 2 Tr A1A2 <= 2 sqrt((1/4 + E1 - k l)(1/4 + E2 - k l)), l = lambda_min(A1 + A2),
      k = 1 - 1/sqrt2, for density matrices on C^3 (apply to both factors and average; PSD side holds with crude bounds).
      Numerically TRUE and tight (star_A.py, min gap 0.000000; orthogonal-support case checked by hand). Not proved.

128. **SHARP CONSTANT 1 - 1/sqrt2 for the plane class (30 Oct ~14:38-14:42).**
    - Elementary lemma: u = 1/4 + 2x(1-x) - k(x+y), w = 1/4 + 2y(1-y) - k(x+y) on [0,1/2]^2, k = 1 - 1/sqrt2. u, w > 0 and
      concave, so sqrt(uw) (geometric mean) is concave; its minimum is at a vertex: 1/4 at (0,0), sqrt((1/4-k/2)(3/4-k/2))
      = 1/4 at (0,1/2), (1/2,0) [<=> k^2 - 2k + 1/2 = 0], 3/4 - k at (1/2,1/2). So uw >= 1/16 (spectra_ineq.py: min -4e-17).
    - Theorem (all d): for C with range and co-range in a plane V, q2(C) >= (1 - 1/sqrt2) min_l lambda_3^{(l)}(V) ||C||^2,
      sharp (Tomar's example at d = 3, embedded in any d). Proof: Re/Im -> Hermitian; cos(phi) = -1: Delta <= 1,
      E_j >= 2x_j(1-x_j) (x_j = 2nd eigenvalue of rho_{v_j}), Weyl m' <= x1 + x2 -> k1 k2 >= uw >= 1/16; cos(phi) = +1:
      a(1-t)^2 + m' t^2 - c m' t >= 0 with a = 1/4 - k m', c = 3/2 - sqrt2, discriminant <= 0 iff
      m'(2 sqrt2 - 7/4) <= sqrt2 - 1/2, true since m' <= 2/3. All steps checked on 10000 random planes (sharp_normal.py).
    - Supersedes the 1/4 in Theorem 5(b) (referee 3 is checking the 1/4 version; the revision will go to it after).

129. **Referee 3 report + final form of Section 6 (30 Oct ~14:44-14:50).**
    - Referee 3 (normal-operator section, 1/4 version): (1) formula, (2) facts, (3) PSD (a), (4) normal (b), (5) d >= 5
      example all PASS; (6) numerics paragraph FAIL: PSD minima are (d-1)/(4(d-2)) = 1/2, 3/8, 1/3 (near rank one,
      C = |00><00| + s v2v2*, s -> 0), not 0.57/0.44/0.40 (my searches missed near-rank-one C); normal lambda_3 minima are
      1 - 1/sqrt2 in every d (Tomar's example embeds), not 0.30. It independently found the SHARP constant with a shorter
      proof: |cos(phi)(Delta - 1/2)| <= 1/2 then (1/4 + e1 - k s)(1/4 + e2 - k s) - 1/16 = ((sqrt2-1)/4)s(1-2s) + e1e2
      (k = 1 - 1/sqrt2, s = e1 + e2, e_j = min(1/2, E_j)), and the max-tau bound with k = (3 - sqrt5)/4 (1/4 - k/2 =
      k(1-k)): q2 >= ((3-sqrt5)/4) max_l tau_l ||C||^2, sharp as d -> infinity (closed form h(e)/(4e), e = (d-2)/(d-1)).
      Both identities checked with sympy (ref3_checks.py). At V* the general minimiser is NOT normal (0.39), so the
      golden constant there is attained by a non-plane operator; for the plane class it is sharp only as d -> infinity.
    - Section 6 rewritten ("Operators with range and co-range in one plane"): Theorem 5 (a) 1 - 1/sqrt2 with lambda_3,
      sharp all d >= 3; (b) (3 - sqrt5)/4 with max tau, sharp as d -> inf; (c) PSD 1/4 with tau, sharp as d -> inf. Proof:
      Re/Im reduction, formula, three facts, product identities. Remarks updated. Paper paragraph "Range and co-range in
      one plane" (abstract + intro). Note 8 pp, paper 13 pp, compile clean; check_thickness.py check 4 extended (4a-4f,
      closed forms, PSD s -> 0); packages synced. Referee 3 resumed ~14:50 for a final check of the rewrite.

130. **General C at two copies: the plane-class route does not extend (30 Oct ~14:51-14:53).**
    - Write C = s1 u1v1^* + s2 u2v2^* (SVD). q2 = s1^2 Q1 + s2^2 Q2 + 2 s1 s2 X12, Q_j = q2(u_j v_j^*) >= 1/4 (rank one),
      X12 = Re B(u1v1^*, u2v2^*). Plane class: |X12| = |cos(phi)(Delta - 1/2)|/2 <= 1/4, which with Q_j >= 1/4 + E_j gives
      everything. General orthonormal pairs: max |X12| = 1/2 (cross_general.py), so the trade-off needs larger diagonal
      terms (Q(u,v) - 1/4 >= ~0.56 E(v) on random pairs) -- this is the full two-copy problem with margin. Open.
    - Also: for Hermitian/plane-class C at n copies the analogous bound |X12| <= 2^{-n} FAILS at n = 3 (4 x 2^{-3}, item
      on the PSD shortcut), so the all-n plane-class endpoint is the n-copy Pluecker inequality (Wu-Zou n = 3). Open.
    - (~14:54) Split C = P_V C + (1-P_V) C at minimisers over 15 random planes (orth_part.py): the plane part has
      45-70% of ||C||^2 with q2/(lam3 ||.||^2) = 1.6-5; the range-orthogonal part has q2/||.||^2 = 0.37-0.55 (its class
      infimum is 0.27-0.38 per plane); the cross term is -0.4 to -2.1 lam3. The minimiser balances large positive parts
      against a large negative cross term: no shortcut from the plane theorem. General C left open.
    - (~14:57) k = 3, d = 3, Hermitian C (= plane class at three copies by Re/Im): min of 8 q3/(min_l lam3 ||C||^2)
      ~ 1.405 over 300 random + 10 L-BFGS starts (k3_plane.py); Tomar's Conjecture 7.1 needs >= 1. Thin-copy products
      (lam3 = 0 at a copy) excluded. Next all-n lead: n-partite exterior-square inequality (roadmap 1c).
    - (~14:58) Re/Im route for general C fails at the first step: Hermitian H with inertia <= (2,2) (as Re C, Im C of a
      rank-2 C) reach q2(H)/||H||^2 = -1/2 (inertia22.py). The two parts must be handled jointly.

131. **Referee 3 re-check of the rewritten Section 6: PASS on all items (finished ~15:52; fixes applied by 15:55).**
    - Reduction (Re/Im, rank-one parts), (a) sharp 1 - 1/sqrt2, (b) golden (3 - sqrt5)/4, (c) PSD 1/4, examples, closing
      paragraph, remark, abstract/intro, and the paper paragraph: all PASS; no counterexamples. It minimised the exact
      form over all operators with range and co-range in the plane (non-normal included): 0.2928932 at d = 3, 4, 5, equal
      to the Hermitian minimum to 1e-15. m2(V*) = (3 - sqrt5)/8 exactly; its minimiser is unique and non-normal.
    - Fixes applied: "one of X, Y may be zero"; e := (d-2)/(d-1) renamed vartheta (clashed with e_j); "1/4 < 1 - 1/sqrt2
      at d = 4" stated; Ky Fan wording ("top eigenvectors of the two summands"); "about three times" now dimension-
      specific (median 3.1 at d = 3, 2.35 at d = 4, 2 at d = 5); Wu-Zou cited in the note (their n = 3 normal result
      extends to the plane class by the Re/Im identity). Paper paragraph rewritten with the shorter proof for both
      bounds (fixes "(b) by the same argument", lambda_j -> omega_j, Tr(PQ) real). Both recompiled; packages synced;
      checks pass; AI scan clean.

132. **Wrap-up (30 Oct ~15:55-15:57).** Priority re-check at ~15:56: arXiv API (Werner + distillability / bound
    entanglement, newest first) shows nothing after 2610.12454; Tomar's Zenodo records unchanged since 28 Oct. Both PDFs
    sent to the user (note 8 pp, paper 13 pp). Wu-Zou n = 3 mechanism recorded in ALLCOPY_ROADMAP 1c
    (q3 = S/4 + (2S0 - S3)/8, S = sum over pairs of Y_ij, Y_R = <vec C| prod_{i in R}(I - D_i) |vec C>, and in general
    q_n = 2^{-n} sum_R Y_R). Main problem: still OPEN.

133. **NEW CONJECTURE TS (tensor stability of crossed Cauchy-Schwarz) -- would give the plane class for ALL n
    (30 Oct ~16:00-16:32; allcopy/ccs/).**
    - For a PSD operator Wop on H (x) H commuting with the copy swap G define g(u) = <u u|Wop|u u>, f(u,v) = <v u|Wop|u v>
      (real). CCS(Wop): f(u,v)^2 <= g(u) g(v) for all u, v in H. Equivalently Tr[(C (x) C) G Wop] >= 0 for every
      Hermitian C of rank <= 2. With Wop = W^{(x)n}, W = I - F/2: G Wop = (F - 1/2)^{(x)n} and Tr[(C(x)C)(F-1/2)^{(x)n}]
      = q_n(C). So CCS(W^{(x)n}) <=> endpoint for Hermitian rank-2 C <=> (Re/Im identity) endpoint for every C whose range
      and co-range lie in one plane, at n copies. CCS(W) at n = 1 holds with equality (b = 3a is the boundary of
      CCS(a P_S + b P_A) <=> -a <= b <= 3a).
    - CONJECTURE TS: CCS(Wop1) and CCS(Wop2) imply CCS(Wop1 (x) Wop2) for swap-invariant PSD operators. TS + CCS(W)
      => CCS(W^{(x)n}) for all n => the endpoint for the whole plane class (incl. all normal C) at every n.
    - Evidence: qubit factors are trivial (CCS = full positivity on Herm(C^2), which tensorizes). Qutrit factors
      (genuinely rank-2-restricted, not positive on rank-3 Hermitian): 7 validated near-boundary CCS operators (6 random
      swap-invariant + Werner): all 28 pairs and 4 triples satisfy CCS (min gaps ~ +1e-16, the trivial u = v equality);
      adversarial runs with 150 starts incl. entangled starts on 3 products: no violation (ccs_d3_valid.py,
      ccs_adversarial.py). Apparent violations in earlier runs came from factors that themselves violated CCS (weak
      individual check; random symmetric parts need not satisfy CCS) -- fixed by strong checks.
    - Proof attempts so far: slicing along the new site reproduces the slice identity (diagonal slices Hermitian rank 2
      fine, off-diagonal slices non-Hermitian, Tr_2 C high rank); Kraus-type decomposition of Wop2: symmetric rank-one
      pieces |phi phi><phi phi| give PSD contributions by CCS(Wop1), antisymmetric pieces have the wrong sign. Open.
    - (~16:40) d = 4 mixed evidence (ccs_d4.py 41): 3 validated near-boundary CCS operators on C^4 and 2 on C^3;
      11 mixed products (C^4 x C^3, C^4 x Werner_3, C^4 x Werner_4): min normalised CCS gap +3.5e-16. No violation.
    - (~16:43) 4-vector version |<y x'|Wop|x y'>|^2 <= <x x'|Wop|x x'><y y'|Wop|y y'> (ccs4.py): for Wop = W^{(x)n}
      this is exactly Schmidt-rank-2 positivity of (W^Gamma)^{(x)n}, i.e. the FULL n-copy problem (phi = x (x) conj x',
      psi = y (x) conj y'); checked numerically for W and W (x) W (gaps +2e-13, +1e-10). Adds nothing new.

134. **Reformulations of CCS (30 Oct ~16:45-17:00).** Put Z = F Wop (Hermitian, Z >= 0 on Sym, <= 0 on Antisym).
    - Q_Wop(X) = Tr[Z (X (x) X)] for Hermitian X, so CCS <=> Tr[Z (X (x) X)] >= 0 for Hermitian rank <= 2 X, and
      Z(Wop1 (x) Wop2) = Z1 (x) Z2. For the endpoint Z_n = (F - 1/2)^{(x)n}.
    - CCS is literally Cauchy-Schwarz for h(u,v) = <u v|Z|u v>: h(u,v)^2 <= h(u,u) h(v,v).
    - CCS(Z) <=> every 2-dimensional local compression (P_V (x) P_V) Z (P_V (x) P_V) is a positive combination of
      A (x) A with A Hermitian on V ("2-locally Gram"). The Gram cone S = {sum A_k (x) A_k} = {Z : Tr[Z(X(x)X)] >= 0
      for ALL Hermitian X} is tensor-stable and contained in CCS; for qubits CCS = S. F - 1/2 on C^3 is not in S.
    - Without the PSD condition TS is FALSE: Z1 = I (x) I (Wop1 = F, not PSD) is CCS, but CCS(I (x) I (x) Z_W) fails
      (u = e1 u1 + e2 u2 with u1 perp u2 gives h(u,u) = 0 while h(u, e1 u3) = -1). So the PSD condition is essential.
    - Bloch form (d = 3): with G_0 = I/sqrt3 and an orthonormal traceless basis, F - 1/2 = sum_a G_a (x) G_a
      - (1/2) G_0 (x) G_0, so h(x,y) = <b(x), E b(y)> with E = diag(-1/2, 1, ..., 1)^{(x)n}: a Lorentzian form per
      site. CCS(Z_n) <=> any two pure-state Bloch vectors span an E-positive plane. Weight form:
      q_n(X) = sum_T (-1/2)^{n-|T|} ||X^{(T)}||^2, X^{(T)} = component traceless exactly on the sites T.
    - Which half binds: at n = 1 only the PSD half (X = u u* + v v*; indefinite X has min q_1/||X||^2 = 1/2). From
      n = 2 on BOTH halves reach 0 (psd_half.py, n = 2, 3): PSD zeros like |0><0|^{(x)(n-1)} (x) P_2, indefinite zeros
      like |00><00| - |11><11| (q_2 = 0, consistent with q_2 >= (sigma1 - sigma2)^2/4). The PSD half reads, for
      orthonormal y1, y2 and p_T = ||Pi_T (y1 (x) y2)||^2 (Pi_T = P_A on T, P_S off T):
      sum_T (-3)^{|T|} p_T >= -sqrt(g(y1) g(y2)); equivalently, for every pure state Y on (C^3)^{(x)n} (x) C^2,
      sum_{K in [n]} (-1/2)^{n-|K|} Tr rho_K^2 >= 0 (alternating purity sum of a rank-2 state).

135. **Conjecture TS is FALSE (30 Oct ~17:05-17:20; allcopy/ccs/ts_seesaw2.py, ts_validate.py, ts_robust.py).**
    - Method: see-saw search. An SDP with cutting planes finds Wop1 >= 0, swap-invariant, Tr = 1, that minimises the
      product form for a given test X; then a local search finds X for the new Wop1.
    - Result: the SDP found Z1 = F Wop1 on C^3 x C^3. W = F Z1 has rank 5 on Sym (eigenvalues 0.019 .. 0.291) and rank
      1 on Antisym (0.2775). Z1 nearly satisfies CCS, and its product with the Werner Z_W = F - 1/2 violates CCS by
      about 1e-2.
    - Repair: add eps P_S, with Tr[P_S (Y(x)Y)] >= ||Y||^2/2.
      | eps  | CCS(Z1 + eps P_S) margin (400 local searches) | product min q / ||X||^2 |
      |------|-----------------------------------------------|-------------------------|
      | 1e-3 | +4.5e-4                                       | -1.98e-2                |
      | 5e-3 | +2.4e-3                                       | -1.81e-2                |
      | 1e-2 | +4.9e-3                                       | -1.60e-2                |
    - The product values are the same with the QUBIT Werner (F - 1/2 on C^2, a Gram operator) as the second factor.
    - Restarts with seeds 11 and 23 reproduce violations of about 1e-2.
    - So CCS is not stable under tensor products, not even with a Gram partner. This is numerical: CCS of the repaired
      factor is checked by local search with a margin, not certified. Data: allcopy/ccs/ts_counterexample_Z1_eps1e-2.npy.
    - Consequence: the all-n plane class (CCS of (F - 1/2)^{(x)n}) cannot follow from CCS of the factors alone. A proof
      must use Werner-specific structure, e.g. invariance under local unitaries. The statement itself still holds
      numerically: general-C searches reach n = 11.
    - Also ruled out this hour:
      - The spectral sufficient condition w_a(V) <= 3 lambda_min(W'^n on Sym^2 V) holds at n = 1, 2 and FAILS at n = 3
        (slack -0.75; spectral3.py).
      - The rank ladder: min q_n over Hermitian rank-r X at n = 2 is -1/4 already for rank 3 (rank_ladder.py), so it is
        not inductive in any simple way.
    - (~17:25) What survives:
      - Partners in the separable-symmetric cone cone{|phi phi><phi phi|} DO preserve CCS, trivially: slice the extra
        site along phi.
      - Hence Z (x) P_S is CCS whenever Z is. Numerically W (x) P_S, W (x) W and W (x) W (x) P_S are CCS (li_class.py).
      - F - 1/2 = 3 Int |phi phi><phi phi| dphi - (3/2) P_A on C^3. The P_A part is where CCS can be lost.
    - The counterexample factor FAILS the 4-vector CCS: gap -8.5e-3 (cex_4ccs.py), i.e. Wop1^Gamma is not
      Schmidt-rank-2 positive.
    - So the variant "4CCS(Z1) and CCS(Z2) imply CCS(Z1 (x) Z2)" is false too: take Z1 = W (4CCS at n = 1) and Z2 = the
      counterexample.
    - An all-n induction for the plane class therefore needs an invariant stronger than CCS that reproduces itself
      under (x) W. The obvious candidate, 4CCS, is the full problem. TS route CLOSED.
    - (~17:35) TS fails even INSIDE the local-unitary-invariant class (ts_lu.py). Write Z = sum_S b_S F_S, so that
      Tr[Z (X (x) X)] = sum_S b_S ||X_S||^2.
      - Example: b = (b_empty, b_2, b_1, b_12) = (1, -1/2, -1/2, 1), i.e. Z = Z_W (x) Z_W + (3/4) I (x) I on 2 qutrits.
        It is CCS (q_2 + (3/4)(Tr X)^2 >= 0) and PSD-W (F Z has eigenvalues 1, 0, 0, 3 on the four sectors). But
        Z (x) Z_W has CCS minimum -1/4: the extra term (3/4) q_1(Tr_{12} X) is negative when the site-3 marginal has
        rank 3.
      - Example: b = (0.4, -0.8, -0.2, 1) gives -0.6.
      - So the CCS of the Werner powers (true numerically) does not come from any of the natural tensor-stable cones
        (all CCS, LU-invariant CCS). A proof must see the specific coefficients (-1/2)^{n-|S|}.

136. **Wu-Zou chain for n >= 4 (30 Oct ~17:25-17:32).** Their n = 3 proof:
     - apply Thm 1.1, ||Tr_K X||^2 + ||Tr_L X||^2 <= ||X||_1^2 + |Tr X|^2 (two sites), to the transition operators
       X_S = Tr_S |u><v|;
     - add Lemma 5.1, ||X_S||_1^2 - ||X_S||_2^2 <= sqrt(e_S(u) e_S(v)) with e_S = 1 - Tr rho_S^2;
     - finish with Cauchy-Schwarz.
     Here ||Tr_S |u><v| ||^2 = O(S) = Tr[rho^u_S rho^v_S].
     - For m sites, our (spade), or its conjectural strengthening (WZ_m): sum_i ||Tr_i X||^2 <= (m-2)||X||^2
       + ||X||_1^2 + |Tr X|^2, gives for every S
       (I_S): sum_{i notin S} O(S + i) - a_m O(S) <= sqrt(e_S(u) e_S(v)), with a_m = m (spade) or m - 1 (WZ).
     - Target: -h = -sum_k (-1/2)^{n-k} o_k <= sqrt(g(u) g(v)), where o_k = sum_{|S|=k} O(S).
     - Size-symmetric multipliers reproduce Wu-Zou exactly at n = 3, with equality in the pure-state step.
     - At n = 4 the scheme FAILS. The +o_1/8 in -h can only be dominated by (I_empty) (o_1 <= a_4), which forces a
       constant gamma >= a_4/8 - 1/16 >= 5/16. But the product configuration (u, v orthogonal on one site) is tight with
       g = 1/16 and e_S = 0. A lower bound of o_2 in terms of o_1 would be needed, and the (I_S) family only bounds
       o_{k+1} from above by o_k.
     - This agrees with ALLCOPY_ROADMAP ("per-size split fails at n = 4").

137. **Credit fix (30 Oct ~17:31-17:36).** Tomar's Thm 7.2 (Zenodo 23718037) PROVES m_2(V) >= (1 - 1/sqrt2) lambda_3(V)
     for planes V = span{sum_i alpha_i a_i b_i, sum_i beta_i a_i b_i} (common Schmidt bases), for every C with ran C in V
     (his m_k uses the range; no condition on the co-range). The note said only that he "found" this value.
     - Now fixed in the note (abstract clause, Section 1, Section 6 opening) and in the paper (intro sentence and the
       plane paragraph).
     - Both now say: Tomar's class is special planes with arbitrary co-range; ours is arbitrary planes with range and
       co-range in the plane. The two are incomparable. Example: the golden plane span{|00>, (|01>+|12>)/sqrt2} is not
       in his class.
     - Recompiled with tools/tectonic (8 pp / 13 pp), packages synced, both READMEs amended, AI scan clean.
     - Priority re-check (~17:30):
       - arXiv quant-ph (bound entanglement / undistillable / distillability / Werner): nothing new on the problem;
         Schmitt-Sutter 2610.35722 "Distillable entanglement is continuous" (26 Oct) is related but does not touch
         NPT bound entanglement.
       - Zenodo: Tomar's records unchanged since 28 Oct; nothing new.

138. **Second credit fix (30 Oct ~17:36-17:38).**
     - Wu-Zou 2608.02647, Cor. 6.2 ("common initial-final two-plane"), already has the Re/Im splitting
       q_3(C) = q_3(H) + q_3(K) with H = (C + C*)/2 and K = (C - C*)/2i, and with it q_3 >= 0 for every C with
       dim(ran C + ran C*) <= 2.
     - The note wrongly said that "by the identity above their result extends" to the plane class.
     - Fixed:
       - the note credits Wu-Zou at the reduction step and in the closing paragraph (their Cor. 6.2);
       - the paper credits them at the reduction step and in the introduction (plane class at n = 3 is theirs);
       - the thickness README credits them.
     - Our new content is unchanged: the sharp two-copy constants for the plane class (a), (b), (c), with the n = 2
       formula, Ky Fan/Weyl and the product identities.
     - Recompiled (8 pp / 13 pp) and synced.
     - Lesson: re-read cited papers for the exact scope of their corollaries before writing "extends".

139. **Even full positivity of the factor does not propagate (30 Oct ~17:44).**
     - Z = Z_W (x) Z_W + (3/4) I (x) I on two qutrits (note 135) satisfies the FULL two-copy positivity:
       Tr[Z (C (x) C*)] = q_2(C) + (3/4)|Tr C|^2 >= 0 for every rank-2 C, i.e. 4CCS (Wop^Gamma Schmidt-rank-2 positive).
       It is also PSD-W.
     - Yet Z (x) Z_W fails even the Hermitian CCS (-1/4).
     - So "full endpoint at n" does not by itself give "plane class at n + 1". Any invariant P with
       P(Z_n) => P(Z_n (x) Z_W) must be strictly stronger than 4CCS + PSD-W. It must control how positive the form is on
       high-rank (e.g. maximally mixed) marginals, which the term -(1/2) q_n(Tr_{n+1} X) in the slice identity
       q_{n+1}(X) = sum_{ij} q_n(X_ij) - (1/2) q_n(Tr_{n+1} X) sees.
     - Margin probe (plane_margin_k3.py): at k = 2 the plane-class inf of 2^k q_k/(min lambda_3 ||X||^2) is 1.1716 =
       4 - 2 sqrt 2, matching Thm 5(a), which validates the probe. At k = 3 the plane-class minimum found from 40 random
       starts is 1.4055 (Tomar: about 1.0003 for general C). This supports Conjecture 7.1 on the plane class at k = 3
       with room to spare; it is data, not a proof.

140. **Next concrete target: three-copy margin on the plane class (30 Oct ~17:45-18:02; plucker_margin*.py).**
     - Wu-Zou's formula for Hermitian C = l P_u + m P_v (u, v orthonormal in (C^3)^{(x)3}):
       q_3 = l^2 a(u) + m^2 a(v) + 2 l m (p_2 - 3 p_3) + (l - m)^2/8.
     - Numerically, min 2^3 q_3/(||C||^2 min lambda_3(V)) = 1.40 (two probes, 40 and 30 starts, minimiser at
       lambda_3 = 0.5). Tomar's Conjecture 7.1 asks for 1 here, so on this class it holds with room.
     - PSD case with l = m: q_3 = q_3(P_V) = a(u) + a(v) - 2(3 p_3 - p_2). A margin there is the arithmetic-mean
       Pluecker inequality with a thickness term:
           3 p_3(u,v) - p_2(u,v) <= (a(u) + a(v))/2 - c lambda_3(V),
       i.e. q_3(P_V) >= 2c lambda_3(V). Numerically c >= 0.385 (minimiser at lambda_3 = 2/3).
     - Wu-Zou's geometric-mean form has NO such margin: its slack/lambda_3 reaches 0.003 at lambda_3 = 0.39. The
       arithmetic-mean form is the one to prove.
     - Proving it (plus the l != m and indefinite cases, where (l - m)^2/8 helps) would give Tomar's Conjecture 7.1 at
       k = 3 on the plane class: the first margin beyond two copies.
     - Possible route: refine the cutwise estimate y_ik + y_jk - x_k <= ||X_k||_1^2 - ||X_k||_2^2 <= sqrt(e e)
       (Thm 1.1 + Lemma 5.1) with a lambda_3-dependent slack, in the way the qubit lemma refined FHPV at k = 2.
     - Linear-entropy form (18:03): for a rank-2 state rho, set T(S) = 1 - Tr rho_S^2 (T(empty) = 0). Then
       q_n(rho) = 2^{-n} - sum_S (-1/2)^{n-|S|} T(S), so the PSD half of EP_n reads
           (-1)^n sum_{S in [n]} (-2)^{|S|} T(S) <= 1.
       - n = 1: T <= 1/2.
       - n = 2: 4 T(AB) <= 1 + 2 T(A) + 2 T(B).
       - n = 3: 4 sum_l T(lbar) - 2 sum_l T(l) >= 8 T(ABC) - 1.
       - For a flat rank-2 state (P_V/2): 2 sum_l T(lbar) - sum_l T(l) >= 3/2. The margin target is
         ">= 3/2 + c'' lambda_3".
       - In the 4-party purification psi in ABCR (R a qubit), T(lbar) = T(lR).
     - Slack split (slack_split.py, ~18:05).
       - The AM-Pluecker slack is exactly (1/4) sum_k (s1_k + s2_k + s3_k), with
         - s1 = Thm 1.1 slack ||X_k||_1^2 - y_ik - y_jk;
         - s2 = Lemma 5.1 Hoelder slack;
         - s3 = AM-GM slack.
         Verified to 4 decimals, so Wu-Zou's chain is reconstructed correctly.
       - At the minimiser of AMslack/lambda_3 (= 0.3820, lambda_3 = 0.661, i.e. nearly flat local reductions):
         s1/lambda_3 = 0.6186, s2/lambda_3 = 0.909, s3 = 0.
       - CORRECTION (18:07): the golden guess is WRONG. The explicit plane V = span{GHZ, GHZ_omega} (phases
         1, omega, omega^2) has lambda_3 = 2/3 and AMslack = 1/4, so the ratio is 3/8 = 0.375 < 0.382 (ghz_plane.py).
         There s1/lambda_3 = 3/2 and s2 = s3 = 0: all of the margin sits in Thm 1.1's slack.
       - Spanning GHZ with its cyclic shift, or a W-type pair, gives 9/8.
       - So the projector-margin infimum is <= 3/8 (Tomar's units: <= 3). The local optimiser had missed this
         symmetric point. The 120-start run is still pending.
       - A proof of the margin must extract lambda_3 from Thm 1.1's slack and/or Lemma 5.1's slack.
     - (~18:20) The GHZ plane is a LOCAL MINIMUM of AMslack/lambda_3 at exactly 3/8: 24 perturbed restarts at scales
       1e-3 to 0.15 never go below (ghz_local.py). 120 random starts give best 0.3802, median 0.413 (pm3_long.py).
       Conjecture (projector case, three copies):
           q_3(P_V) >= (3/4) lambda_3(V)   for every plane V in (C^3)^{(x)3},
       with equality at V = span{GHZ, GHZ_omega}. In Tomar's units this is a ratio of 3, against his conjectured 1.
       The full plane-class minimum (about 1.40) comes from unequal or indefinite weights.
     - (~18:27) 120-start run of the full plane-class ratio 2^3 q_3/(||C||^2 lambda_3): best 1.4013, next 1.4036,
       median 3.16 (pm3_long.py). On the GHZ planes, scanning the weights in the GHZ basis gives 3.0 and 6.0. So the
       plane-class minimum, about 1.40, is not at a GHZ plane.
     - (~18:31) Does the pair lemma give the margin? NO, not directly (s1_diag.py).
       - Thm 1.1's slack for X_k = Tr_k |u><v| splits into a diagonal part
         D_k = sum_a s_a^2 4||Pi(ut_a (x) vt_a)||^2, which our pair lemma can bound, and an off-diagonal part
         sum_{a != b} s_a s_b (1 - Re Gamma_ab).
       - At the GHZ plane D_k = 0: X_k = (1/3) sum_j omega^{-j} |jj><jj| has product singular vectors.
       - There all of s1 = 1 comes from the off-diagonal phases: 1 - Re Gamma_ab = 1 + cos(2 pi (a - b)/3) = 1/2,
         giving 6 x (1/9) x (1/2) = 1/3 per cut.
       - Optimising sum D_k / lambda_3 drives it to 0 at lambda_3 = 0.36 while s1/lambda_3 stays at 3.0.
       - So a three-copy margin must come from the off-diagonal (phase) part of Thm 1.1's slack. Since Tr X_k = 0,
         the transition operator's singular structure cannot be phase-coherent.
     - (~18:33) No single step carries the margin (s1_only.py). Thm 1.1's slack alone gets down to 1e-4 lambda_3 at a
       thick plane (lambda_3 = 0.415), where the margin then sits in s2 (0.24 lambda_3) and s3 (1.53 lambda_3).
       - So a three-copy margin needs JOINT control: the three Wu-Zou slacks cannot vanish together on thick planes.
       - If simultaneous equality forces a qubit-supported plane (their equality families are qubit-supported), then
         compactness gives a NON-explicit margin c(delta) on {lambda_3 >= delta}.
       - A linear margin c lambda_3 needs a local analysis near thin planes. That is where Tomar's ratio tends to 1,
         near the product zeros.
       - Next steps:
         - classify the joint equality set (s1 = s2 = s3 = 0);
         - do second-order expansions at thin planes, as in Tomar Sec. 5 (Morse-Bott near zeros).
     - (~18:36) Near thin planes (near_thin.py; starts at perturbed product zeros, lambda_3 floor 1e-6) the optimiser
       leaves the thin region and ends at thick planes with ratio 0.38-0.41 (lambda_3 about 0.5). So the projector
       margin looks linear everywhere, with constant 3/8 attained at the GHZ plane.
     - Compact form: with pi_T = Tr[Pi_T (P_V (x) P_V)] (sector weights of V (x) V; even total 3, odd total 1),
           q_3(P_V) = sum_{pairs p} pi_p - 3 pi_{ABC}.
       Here pi_{ABC} = ||Pi_{ABC}(u ^ v)||^2 is the all-antisymmetric weight of the decomposable bivector.
       Conjecture: sum_p pi_p - 3 pi_{ABC} >= (3/4) lambda_3(V).
       In general q_n(P_V) = 2^{-n} sum_T (-3)^{|T|} pi_T.
     - (~18:37) Per-site identities. Sum_{T contains i} pi_T = 2 - ||rho_i||^2/2, where rho_i is the one-site marginal
       of P_V (trace 2). These give
           q_3(P_V) = 5/2 - (1/4) sum_i ||rho_i||^2 - 4 pi_{ABC},
       so the projector case of EP_3 reads
           pi_{ABC}(u ^ v) <= (10 - sum_i ||rho_i||^2)/16,
       i.e. the all-antisymmetric weight of the decomposable bivector is bounded by the local purity deficits of the
       plane.
       - Equality at product zeros: pi = 0 and sum ||rho_i||^2 = 10.
       - GHZ plane: pi_{ABC} = 1/4 against the bound 3/8.
       - Margin conjecture: pi_{ABC} <= (10 - sum ||rho_i||^2)/16 - (3/16) lambda_3.
       - The analogous general-n statement bounds the odd-sector content of u ^ v by even-sector data.

141. **Profile LPs for the projector case at n = 4 FAIL (30 Oct ~18:40-18:43; chain_lp.py, profile_lp.py).**
     - New ingredient: sector positivity of u (x) v gives LOWER bounds such as O_ij >= O_i + O_j - 1, tight at the
       product zero. That is the bound the n = 4 Wu-Zou chain was missing (note 136).
     - Size-symmetric chain LP with all sector-positivity constraints and the pure-state sector certificate: feasible
       at n = 2, 3 (it recovers Wu-Zou exactly, gamma = 1/8, c_1 = 1/4), INFEASIBLE at n = 4, 5, 6. This holds even
       with the conjectural WZ_m (a_m = m - 1).
     - Full-subset primal LP with EVERY proved inequality minimises q_n(P_V) over subset profiles
       (O(S), Pu(S), Pv(S)). Inputs:
       - boundary values and P(S) = P(S^c);
       - sector positivity of u(x)v, u(x)u and v(x)v;
       - the chain (I_S), AM-linearised;
       - the two-copy theorem on every bipartition;
       - Wu-Zou's PSD three-copy theorem on every partition into 3 blocks.
       LP minimum: n = 3: 0 (tight); n = 4: -0.60; n = 5: -2.29.
     - So the projector case at four copies does NOT follow from marginal-purity profiles plus all known two- and
       three-party inequalities. Realisability by an actual plane must enter.
     - The natural next relaxation: the compressions Psi_T = (E (x) E)* Pi_T (E (x) E) form a 2^n-outcome POVM on
       C^2 (x) C^2 with parity supports, and the plane class at n copies <=> sum_T (-3)^{|T|} Psi_T is Gram. Without
       product-structure constraints this POVM relaxation already fails at n = 2: it allows <t|Psi_12|t> = 1 where the
       physical maximum is 1/2.
     - (~18:45) Projector case as a parity statistic: measure the local swap parity of (P_V/2)^{(x)2} at every site
       and let #A be the number of antisymmetric outcomes. Then q_n(P_V) = 2^{-n} 4 E[(-3)^{#A}], with P(#A odd) = 1/4.
       Equivalently q_n(P_V) = 2^{-n} sum_R (-4)^{|R|} m_R, where m_R = Tr[(prod_{i in R} P_A^{(i)})(P_V (x) P_V)] and
       m_empty = 4.
       - The two-copy projector case is trivial: q_2(P_V) = 2 pi_{12} >= 0.
       - At three copies: 6 m_{123} <= sum_{i<j} m_{ij}.
       - Lee-Yang shortcut ruled out: f_V(z) = sum_k pi_k z^k is NOT real-rooted. At the GHZ plane,
         4 f = z^3 + 5 z^2 + 3 z + 7 has a pair of complex roots.
     - (~18:46-18:53) Zero set of q_3(P_V) (zeros_q3P.py, max_margin2.py).
       - Unconstrained minimisers are zeros that are qubit-supported at EVERY site (local spectra (1,1,0) at all three
         sites, like Wu-Zou's anti-state families).
       - There are also exact zeros (q_3(P_V) = 0 to 4 decimals) that are THICK at two sites (lambda_3 = 0.059 there)
         and thin at the third.
       - So a margin in terms of max_l lambda_3^(l) is FALSE. The min_l form (Tomar's) is the right one, matching his
         "every zero has a copy with local support of dimension <= 2". The three-copy margin target stays
         q_3(P_V) >= c min_l lambda_3^(l).

142. **First zeros and the plane class (30 Oct ~18:55).** By Tomar Thm 6.3, if EP_{k-1} holds and EP_k fails, there
     is a first zero C at t* in (1/3, 1/2) (PPT below 1/3).
     - If ran C = ran C*, the Re/Im identity (valid at every t) and EP_k(t*) force Re C and Im C to be zeros too. A
       nonzero one, H, is a Hermitian rank-2 first zero (rank one is impossible since q_k(t, ff*) >= (1 - t)^k).
     - H then satisfies Thm 6.3(b): local supports of dimension >= 3 and d/ds q_k(s, H) < 0 at t*. It saturates the
       crossed Cauchy-Schwarz inequality at t*: h_t(u,v)^2 = g_t(u) g_t(v).
     - So "no Hermitian first zero" plus induction would give the plane class for all k. Nothing found that excludes
       it. The per-site form at t is ||X_0||^2 + (1/d - t)(Tr X)^2, Lorentzian for t > 1/d, the same geometry as at
       t = 1/2.
     - (~18:55) First-order conditions at a Hermitian first zero H (range U). Stationarity of q_k(t*, .) on the rank-2
       manifold gives P_U Phi_t(H) = Phi_t(H) P_U = 0, with Phi_t(H) = sum_J (-t)^{|J|} (Tr_J H) (x) I_J. So the dual
       operator vanishes on U.
       - Product zeros satisfy this only at t = 1/2: phi_t(P_2) = (1 - 2t) P_2 - 2t |2><2|.
       - A thick H with Phi_t(H) U = 0 at t < 1/2 is a square-ish system (2 x 3^k equations, the same order of
         unknowns), so critical points may exist. Excluding them requires the global minimality, which is the hard
         part. Not pursued further today.
     - (~18:55) Four-copy plane-class margin probe (plane_margin_k3.py 4, only 8 local searches in 324 real dimensions):
       min 2^4 q_4/(||X||^2 lambda_3) found = 6.27. NOT reliable as an infimum: too few starts. For general C, Tomar
       finds ratios near 1 close to product zeros. Recorded only as a lower-confidence data point.

143. **Three-copy projector case = a monogamy inequality (30 Oct ~18:57-19:00; monogamy_C.py).**
     - Purify P_V/2 as psi = (u|0> + v|1>)/sqrt2 with R a maximally mixed qubit. Let alpha_l, beta_l be the one-site
       marginals of u, v and tau_l = Tr_{rest}(u v*). Then, EXACTLY (checked to 1e-10),
           q_3(P_V) = 3/2 - sum_{l=1}^{3} C_l,   C_l = (1/4)||alpha_l - beta_l||^2 + ||tau_l||^2 = 2||psi_{lR} - psi_l (x) I/2||_2^2.
       C_l is the Hilbert-Schmidt correlation between R and site l. So EP_3 for flat rank-2 operators is the monogamy
       inequality sum_l C_l <= 3/2 (= C_{[3]}, the total correlation of R).
     - It is tight at product planes (one site carries 3/2) AND at GHZ planes span{|000>,|111>} (1/2 each).
     - Conjectured sharp margin: sum_l C_l <= (3/2)(1 - min_l lambda_3(psi_l)), with equality at span{GHZ, GHZ_omega}.
     - General n: with R maximally mixed, Pur(S) = (C_S + 2 C_{S^c})/3 for every S, so
           q_n(P_V) = (4/3) sum_S [(-1/2)^{n-|S|} + 2(-1/2)^{|S|}] C_S.
       The pair coefficient vanishes at n = 3, which is why that case is purely single-site.
     - For n >= 4 the single-site sum reaches n/2 (GHZ), so there is no plain monogamy; the endpoint mixes C_S over
       all sizes.
     - Proof idea, not done: correlation complementarity (anticommuting sigma_i^R (x) O) gives sum_l C_l <= 3 only, a
       factor 2 off. The HS normalisation of the local observables has to be used.
     - (~19:00) Weight-enumerator form. With W = traceless Hermitian operators supported on V (3-dim), the identity
       sum_l Tr_W(||rho_l(.)||^2) = 9 Tr[P_W Pi_{wt1}] turns the three-copy projector case into
           Tr[P_W Pi_{wt1}] = sum_{E wt-1 ONB} ||P_V E P_V - (1/2) Tr(P_V E) P_V||^2 <= 1/3.
       The "Knill-Laflamme deviation" of V over weight-1 errors is at most 1/3; distance-2 codes give 0.
       - This does NOT follow from Rains-type shadow/sector positivity alone: profile LP with sector positivity only
         gives min -3 at n = 3 (0 at n = 2, -1.5 at n = 4). The Pluecker/Wu-Zou input is genuinely needed.
     - (~19:02) Channel form, and how far complementarity gets.
       - With the isometry V_iso: C^2 -> ABC (columns u, v) and its one-site marginal channels N_l (qubit -> qutrit),
         C_l = (1/4) sum_i ||N_l(sigma_i)||^2.
       - So the three-copy projector case says: sum_l sum_i ||N_l(sigma_i)||^2 <= 6 for the three marginals of any
         qubit isometry, a no-cloning bound for Hilbert-Schmidt Bloch transmission. It is tight for the identity on one
         site and for the GHZ (dephasing) embedding.
       - Correlation complementarity: traceless HS-unit observables on a qutrit have operator norm <= sqrt(2/3).
         Splitting the nine operators into three anticommuting triples then gives sum_l C_l <= 2 (target 3/2,
         earlier bound 3). The remaining factor 4/3 needs the su(2) relations among the images X_i = E sigma_i E*/2,
         i.e. that sum_i X_i (x) X_i = (1/4)(P_{Sym^2 V} - 3 P_{Lambda^2 V}).
       - For local dimension d the same argument gives sum_l C_l <= 3(d-1)/d (operator norm^2 <= (d-1)/d). That is
         exactly 3/2 at d = 2, so it PROVES the three-qubit projector case (known, since PPT). At d = 3 it gives 2,
         i.e. q_3(P_V) >= -1/2.
     - (~19:03) Mutually-unbiased-pair form. Let (e_i, f_i), i = 1, 2, 3, be the eigenbases of the three Paulis on the
       plane V, three mutually unbiased bases of V. Then
           sum_l C_l = (1/4) sum_l sum_i ||rho_l(e_i) - rho_l(f_i)||_2^2,
       so the three-copy projector case is a no-cloning bound: the total single-site HS-distinguishability of the three
       conjugate pairs, summed over the three sites, is at most 6.
       - Each pair alone can reach 6: z-pair under the GHZ embedding, 2 per site.
       - One site can reach 6 alone: product, 2 per pair.
       - There is no per-site bound and no pairwise-in-i bound that sums correctly. It is a joint uncertainty/no-cloning
         statement.
       - The analogue for correlation tensors of qubits is in the "correlation complementarity / Bell monogamy"
         literature (Kurzynski-Paterek-Ramanathan-Laskowski-Kaszlikowski, PRL 106, 180402 (2011)). Check there for a
         d = 3 HS version.
       - Literature pointers (~19:05 search, qubit versions only):
         - correlation complementarity, Kurzynski-Paterek arXiv:1010.2012 (PRL 106, 180402): sum of squared
           expectations of anticommuting observables <= 1;
         - Bell monogamy in qubit networks arXiv:1801.03071;
         - "Complementary quantum correlations are universal for qubits" arXiv:2608.04916 (Aug 2026), to read next
           session.
         None states the qutrit HS bound needed here.
     - (~19:06) Two more attempts at closing 2 -> 3/2. Both fall short.
       (i) FHPV rank-2 flatness bound on each cut l | lbar, applied to the traceless Pauli images W_k (rank 2,
           ||W||^2 = 1, ||W||_1^2 = 2): ||rho_l(W)||^2 + ||rho_lbar(W)||^2 <= 2. It bounds one-site marginals only
           given LOWER bounds on two-site marginals, which is the wrong direction.
       (ii) Wu-Zou Thm 1.1 on each two-site marginal (traceless): ||rho_l'(W)||^2 + ||rho_l''(W)||^2 <= ||rho_lbar(W)||_1^2.
           Summing over pairs gives 2 sum_{k,l} ||rho_l(W_k)||^2 <= sum_{k,l} ||rho_lbar(W_k)||_1^2. It is tight per pair,
           but at product planes the right side is 12, against the needed 6: a factor 2 lost by double counting.
       The known proof (Wu-Zou chain: Thm 1.1 on Tr_k|u><v| + Lemma 5.1 + Cauchy-Schwarz) works on the TRANSITION
       operators, not on the Pauli images. That is the structure to keep.

144. **The three-copy projector margin is PROVED on the diagonal (GHZ-type) family (30 Oct ~19:06; diag_family.py).**
     - Setting: V = span{sum_j a_j |jjj>, sum_j b_j |jjj>} with a, b orthonormal in C^3. Let c be the unit vector
       orthogonal to both and p_j = |c_j|^2. Then P_V = sum_{jk} G_jk |jjj><kkk| with G = I - c c*.
     - Every partial trace kills the off-diagonal terms, so all one- and two-site marginals have norm^2 equal to
       sum_j g_j^2, with g_j = 1 - p_j and sum_j g_j^2 = 1 + sum_j p_j^2. Hence
           q_3(P_V) = 3/2 - (3/4) sum_j g_j^2 = (3/4)(1 - sum_j p_j^2),   lambda_3(V) = min_j g_j = 1 - max_j p_j.
     - Since sum p_j^2 <= max p_j, we get q_3(P_V) >= (3/4) lambda_3(V). Equality holds iff the nonzero p_j are equal,
       e.g. p = (1/3, 1/3, 1/3), which is the GHZ_omega plane.
     - So the conjectured sharp constant 3/4 is attained, and is correct, on this whole family. Checked on 200 random
       planes (error 1e-15). This is a small rigorous piece of target 1.
     - (~19:08) The second diagonal equality point V = span{(|000> - |111>)/sqrt2, |222>} (p = (1/2,1/2,0),
       lambda_3 = 1/2, q_3 = 3/8) is also a LOCAL MINIMUM of q_3/lambda_3 = 3/4 in all directions. 24 perturbed
       restarts at scales 1e-3 to 0.15 never go below (eq_point2.py).
       - So both equality types predicted by the diagonal-family proof are local minima over all planes.
       - Conjecture (three-copy projector margin): q_3(P_V) >= (3/4) lambda_3(V) for every plane V in (C^3)^{(x)3}.
         Equality holds on the diagonal family exactly when p is uniform on its support. Proved on that family.

145. **Triple-cross-product form of the three-copy projector case (30 Oct ~19:09; cross3.py, exact to 3e-15).**
     - For orthonormal u, v in C^3 (x) C^3 (x) C^3, define the antisymmetric bilinear triple cross product
           (u [x] v)_{pqr} = sum eps_{p i i'} eps_{q j j'} eps_{r k k'} u_{ijk} v_{i'j'k'}
       (it depends only on the plane V), and let psi_l be the one-site marginals of (uu* + vv*)/2. Then
           q_3(P_V) = 5/2 - sum_l Pur(psi_l) - ||u [x] v||^2.
     - So EP_3 for rank-2 projectors <=> ||u [x] v||^2 + sum_l Pur(psi_l) <= 5/2. This is tight at product zeros
       (0 + 1/2 + 1 + 1) and at GHZ zeros (1 + 3/2).
     - Margin conjecture: the left side is <= 5/2 - (3/4) lambda_3(V). Proved on the diagonal family, where
       ||u [x] v|| = |a x b| = 1.
     - Lagrange-type expansion: ||u [x] v||^2 = sum_S (-1)^{|S|} Tr[rho^u_S rho^v_S], i.e. 8 x the all-antisymmetric
       sector weight.
     - (~19:11) Entanglement form. For x Haar-random in V, E[xx* (x) xx*] = P_{Sym^2 V}/3. This gives
       E_x[sum_l S_L(x_l)] = (4/3) sum_p pi_p, with S_L = 1 - Tr rho^2 of the one-site marginals of the pure state x.
       Together with ||u [x] v||^2 = 4 pi_ABC:
           q_3(P_V) = (3/4) ( E_{x in V}[ sum_l S_L(x_l) ] - ||u [x] v||^2 ).
       - So EP_3 for projectors says: the triple cross-product norm of the plane is at most the AVERAGE total
         single-site entanglement of the states in it.
       - Margin conjecture: E_x[sum_l S_L(x_l)] - ||u [x] v||^2 >= lambda_3(V).
       - Checks:
         - product plane: 0 - 0 = 0;
         - GHZ plane span{|000>,|111>}: 1 - 1 = 0;
         - GHZ_omega plane: 5/3 - 1 = 2/3 = lambda_3 (equality).
       - Monte Carlo check (ent_form.py, 40 planes, 4000 samples each): agreement to 2.6e-3, within sampling error.
         The derivation itself is exact.
       - The two-copy analogue is q_2(P_V) = 3 E_{x in V}[S_L(x)] >= 0, trivially nonnegative. The three-copy form
         adds the cross-product penalty, which is what makes it nontrivial.
     - (~19:12) Cross-product (Lagrange) dictionary. Let x [x]_S y be the cross product taken at the sites in S
       (one eps per site in S, other indices free). Then ||x [x]_S y||^2 = sum_{R in S} (-1)^{|R|} <xy|F_R|xy>.
       In particular S_L(x_l) = ||x [x]_l x||^2 for a pure state x.
       - The three-copy projector case reads
             ||u [x]_ABC v||^2 <= E_{x in V} sum_l ||x [x]_l x||^2
                               = (1/3) sum_l [ S_L(u_l) + S_L(v_l) + 2 ||(u [x]_l v)_sym||^2 ]
         (Haar average on V; (.)_sym = symmetrisation in u <-> v).
       - Every term is a cross-product norm, so a proof could be a single chain of Cauchy-Schwarz/Lagrange steps for
         eps-contractions. Not found today.
       - (~19:13) A per-site strengthening ||u [x]_ABC v||^2 <= R_l for EACH l (R_l = S_L(u_l) + S_L(v_l)
         + 2||(u [x]_l v)_sym||^2) is FALSE: min = -4/3 (persite.py). Only the site average holds (min +1e-9). Any
         proof must average over the three sites, as Wu-Zou's does (sum over cuts, then Cauchy-Schwarz).
       - (~19:14) The two equality points of the sharp projector margin use DIFFERENT slacks (eq_slacks.py):
         - GHZ_omega plane (lambda_3 = 2/3): s1 = 1, s2 = s3 = 0 (all in Wu-Zou's Thm 1.1 step);
         - V = span{(|000> - |111>)/sqrt2, |222>} (lambda_3 = 1/2): s3 = 3/4, s1 = s2 = 0 (all in the AM-GM step,
           e_k(u) != e_k(v)).
         In both cases sum_k (s1 + s2 + s3) = (3/2) lambda_3 exactly. So a proof of the sharp margin must bound the
         SUM s1 + s2 + s3 from below jointly: neither the Thm 1.1 slack nor the AM-GM slack alone suffices.
       - (~19:15) Permutation-symmetric planes V in Sym^3(C^3) (contains both equality points; sym_family.py, 30 starts):
         min q_3(P_V)/lambda_3(V) = 0.75017, approaching the conjectured 3/4 from above. Natural family for a first
         proof beyond the diagonal one: everything reduces to cubic polynomials in 3 variables.
       - (~19:16-19:19) Counterexample hunt for q_3(P_V) >= (3/4) lambda_3(V) (margin_hunt.py): 30 full-space local
         searches started from random symmetric planes, unperturbed and perturbed (0.1, 0.3). Minimum found 0.758 > 3/4.
         No counterexample. Evidence so far:
         - proof on the diagonal family;
         - two exact local minima at 3/4;
         - symmetric family down to 0.75017;
         - full-space searches >= 0.758;
         - near-thin starts >= 0.77.
     - (~19:20) The diagonal-family margin holds in EVERY local dimension d. For V in span{|jjj>, j = 1..d}, with g
       the diagonal of the rank-2 projector G on C^d: q_3 = 3/2 - (3/4) sum g_j^2 and lambda_3 = g_(3), the third
       largest entry. The margin is equivalent to sum g^2 + g_(3) <= 2 on the Schur-Horn polytope {0 <= g <= 1,
       sum g = 2}.
       Proof: write t = g_(3) and r = sum_{j>=3} g_j, so sum_{j>=3} g_j^2 <= t r.
       - If g_1 + g_2 = 2 - r >= 1, then g_1^2 + g_2^2 <= 1 + (1 - r)^2.
         - For r <= 1/2 (t <= r): total <= 2 - r + 2 r^2 <= 2.
         - For r >= 1/2 (t <= g_2 <= 1 - r): total <= 3 - 2r <= 2.
       - If g_1 + g_2 = s < 1: total <= s^2/2 + 3s/2 < 2.
       Equality cases: (1,1,0..), (1,1/2,1/2,0..), (2/3,2/3,2/3,0..). Sampling over d = 3..8 agrees (max 0).

146. **Push + next attempts (30 Oct 19:25-19:29).**
     - PUSHED everything to github.com/anshM123/werner-npt-research (commit 1155542; user request "post all results
       here so we can claim priority").
     - Purity-deficit bounds suggested by the diagonal family, where q_3(P_V) = (3/4)(2 - ||rho_l||^2), all FAIL in
       general (purity_bound.py):
       - q_3 >= (3/4) max_l(2 - ||rho_l||^2): min -0.5;
       - with min_l: -0.071;
       - with the mean: -0.33;
       - max_l(2 - ||rho_l||^2) >= min_l lambda_3: -0.89.
       The diagonal identity does not extend as a bound. The margin needs the cross-product term.
     - (~19:30-19:31) Local margin near the zeros (near_zero_ratio.py, near_zero_opt.py). Perturb the plane by eps = 3e-3.
       - Product zero span{|000>,|100>}: q_3/lambda_3 >= 3.77 over 400 random directions; optimised over directions,
         1.517.
       - GHZ zero span{|000>,|111>}: >= 3.04 over random directions; optimised, 1.513.
       So the local constant near both zero types is about 3/2, twice the conjectured global 3/4. The global minimum
       3/4 is attained only at the THICK equality planes (lambda_3 = 1/2, 2/3).
       A proof strategy: a local second-order lemma near the zero set (constant about 3/2), plus a global argument
       on thick planes. Still needs a certificate method in the about 100-dim space of planes.
     - (~19:32) Probabilistic form of the endpoint (all n). The projectors Phi+_i on different copy pairs commute. So
       for psi = vec(C)/||C|| with C of rank 2,
           q_n(C)/||C||^2 = E[(-1/2)^N],
       where N is the number of copies whose pair projects onto Phi+, with P(all i in S click) =
       ||Tr_S C||^2/(3^{|S|} ||C||^2).
       - The endpoint is "the click-count generating function is >= 0 at z = -1/2".
       - Lee-Yang shortcut ruled out: G(z) = E[z^N] is NOT real-rooted for most rank-2 C (221/300 at n = 2, 289/300
         at n = 3; phi_count.py), though G(-1/2) > 0 there.
       - The bare Schmidt-number bounds P(all of S) <= 2/3^{|S|} are not enough even at n = 2. An LP over click
         distributions with only these constraints reaches -1/2.
     - (~19:34) "No thick zeros" at three copies. By Tomar's Lemma 6.1, a zero with a thin site reduces to a
       two-copy zero, whose structure he classifies (Theorem A). So the three-copy margin for projectors is
       equivalent to:
       (i) no zero of q_3(P_V) is thick at every site;
       (ii) a local second-order bound near the thin zeros, numerically about 3/2;
       (iii) compactness.
       - Statement (i) is a consequence of Tomar's Conjecture 7.1 that he states but does not prove, even for
         general C. A proof for projectors or the plane class would be new.
       - In Wu-Zou terms, (i) says that simultaneous equality in their three steps (s1 = s2 = s3 = 0 at every cut)
         forces a thin site.
       - Next: classify the joint equality analytically, starting from
         - (E3) e_k(u) = e_k(v);
         - (E2) Hoelder equality for Lambda^2 U vs Lambda^2 V;
         - (E1) Thm 1.1 equality, z_ab = -1/4 off the diagonal and Q(u_a (x) v_a) = 0 on it.

147. **Session of 30 Oct, 19:40 onward (user: "keep going. I need a full NPT solve").**
     - Clean form. Every rank-2 C is Tr_R |y><z| with y, z in (C^3)^{(x)n} (x) C^2, and
           q_n(Tr_R |y><z|) = <y (x) z| W^{(x)n} (x) F_R |y (x) z>,   W = I - F/2 >= 0.
       So NPT says W^{(x)n} (x) F_R is block-positive across y|z for every n, which is equivalent to Lambda^{(x)n}
       being 2-positive, with Lambda = Tr(.) I - id/2. This is the standard formulation, rederived.
       - With y_c = <c|_R y, z_c = <c|_R z: q_n = <y0 z0|W|y0 z0> + <y1 z1|W|y1 z1> + 2 Re <y0 z1|W|y1 z0> (the 4-vector
         CCS).
     - Twirled PPT relaxation (allcopy/hier/ppt_lp.py, an exact LP after the Werner/U(2) twirl): min = -1/7 already
       at n = 1, then -0.208 (n = 2) and -0.234 (n = 8). Plain PPT on y|z is far too weak.
     - Tomar's working relaxation (werner_copies Sec. 3):
       - lift to unit a, b in H (x) C^2 with Tr_H aa* = I/2 (isometry);
       - FOURTH moments on 4 replicas (families X31, X22, X13, plus X40, X04 for 4 copies);
       - PPT on whole-replica cuts, two coupled Gram blocks, Stiefel contrasts, common marginals.
       It reaches only alpha = -0.4979 at 4 copies (d = 3). Closing that gap needs either new valid Gram classes at the
       fourth-moment level or a sixth-moment level: a large representation-theoretic build, multi-session.
     - (~19:44-19:50) Critical-point route.
       - Stationarity of q_k(t, .) on the rank-2 set gives the fixed-point equation C = M_t(C) P_V, with
         M_t(C) = sum_{J != 0} (-1)^{|J|+1} t^{|J|} (Tr_J C) (x) I_J. By Euler, every critical point has q = 0.
       - So NPT would follow from "no nonzero solution for t < 1/2 at every k", via Tomar Thm 6.3. At k = 1 this holds
         by a norm bound: ||M_t(C) P_V|| <= 2t ||C||.
       - The tempting strengthening ||M_{1/2}(C) P_V|| <= ||C||, equivalently 2 q_k(C) >= ||Phi_k(C) P_V||^2
         ("gradient domination"), holds numerically at k = 1..4 (allcopy/hier/contraction*.py). But it is EQUIVALENT
         to EP_k.
       - Reason: for a fixed co-range plane V, ALL operators with co-range in V have rank <= 2. They form a linear
         space L_V, on which q_k is the form of the Hermitian compression G_V of Phi_k = phi^{(x)k}, whose spectrum
         lies in [-1/2, 1]. Gradient domination is spec(G_V) in [0, 2], i.e. G_V >= 0, i.e. EP_k.
       - The contraction factor at t = 0.45 is 0.893 (k = 2) and 0.940 (k = 3): strict, but rising with k.
       - Dead end as an independent route. Useful reminder: m_k(V) = lambda_min(G_V) is a compression eigenvalue.
     - (~19:51) Inductive structure.
       - Writing E = sum_j E_j (x) |j> for the last copy gives
             G^{(k+1)} = (id (x) Lambda)(GG),   GG = [(I (x) E_j*)(W^Gamma)^{(x)k}(I (x) E_j')]_{j,j'}.
         GG is only 2-positive with respect to A_k | (C^2 (x) C^3) by EP_k. Applying Lambda to the block index needs
         more than that, which is the obstruction once more.
       - The operator strengthening M(P_V) <= I for the three-copy projector case (q_3 = Tr[P(I - M)],
         M = (1/2) sum sigma_l (x) I - (1/4) sum rho_l (x) I + I/4) is FALSE: lambda_max reaches 1.096 (Mspec.py).
         Only the compression to V is <= 1.
       - At a zero, stationarity gives M(P_V)|_V = id_V.
     - (~19:53) "No thick zeros" from stationarity, projector case.
       - k = 2 (proved): M(P_V) = (1/2)(rho_1 (x) I + I (x) rho_2) - I/2. The zero condition M|_V = id_V means V lies
         in the eigenvalue-3 eigenspace of rho_1 (x) I + I (x) rho_2, whose eigenvalues are r_i + r'_j with sum r = sum
         r' = 2 and r, r' <= 2.
         - Two independent eigenvalue-3 pairs force either r'_1 = 2 (site 2 one-dimensional) or r'_1 = r'_2 = 1,
           r'_3 = 0 (site 2 two-dimensional), or the same at site 1.
         - So every zero of q_2(P_V) is thin at some site. This re-derives the projector case of Tomar's Theorem A in a
           few lines.
       - k = 3: M|_V = id_V with N = (1/2) sum sigma_l (x) I_l - (1/4) sum rho_l (x) I_lbar has two-site terms, so pair
         counting does not apply. Necessary conditions: for every unit x in V,
             <x|N|x> = (1/4) sum_l Pur_x(l) + (1/2) sum_l O_lbar(x, x_perp) - (1/4) sum_l O_l(x, x_perp) = 3/4,
         and <x_perp|N|x> = 0.
         In particular the dipole part of x -> sum_l Pur_x(l) on the Bloch sphere of V must vanish. Next: show these
         force a thin site.
     - (~19:54) AM-GM step tight for EVERY basis at a zero. q_3(P_V) is basis-independent, so at a zero every slack
       vanishes for every orthonormal basis (x, x_perp) of V. Hence:
       - Pur_x(k) = Pur_{x_perp}(k) for all unit x in V and every site k;
       - equivalently P_V (rho_k (x) I) P_V = (||rho_k||^2/2) P_V at every site;
       - equivalently Tr[rho_k rho_k(x)] is constant on the unit sphere of V.
       Both known zero types (GHZ, product) satisfy it. Still to combine with the Thm 1.1 and Lemma 5.1 equality
       conditions.
     - (20:47) CORRECTION to the critical-point remark above. "By Euler, every critical point has q = 0" is true only
       for critical points of q itself on the rank-2 CONE (no Lagrange multiplier). Critical points of the normalised
       quotient q/||C||^2 can have any value. So the fixed-point equation C = M_t(C) P_V describes a minimiser only when
       its value is 0, i.e. at the first parameter t* where the minimum reaches zero. (Caution from the user, 30 Oct.)

148. (20:00-20:50) BOSONIC SECTOR: range and co-range in Sym^n(C^3). Code: allcopy/bosonic/.
     - Formula checked against direct partial traces (n = 2, 3, 4):
           q_n(C) = sum_j (-1/2)^j (n-j)!/(j! n!) ||A^j C||^2,   A(C) = sum_i a_i C a_i^dag.
     - The user's SU(3) spectrum is confirmed exactly for n <= 6 (sym2.py). The superoperator Q has eigenvalue
           gamma_{n,k} = sum_j (-1/2)^j C(n-k,j) C(n+k+2,j) / C(n,j)
       with multiplicity (k+1)^3. Closed forms: gamma_{n,n} = 1, gamma_{n,n-1} = -1/(2n), gamma_{n,n-2} = 1/(2(n-1)),
       gamma_{n,0} = 2^{-n-2} (1 + (-1)^n (2n+3)). The sign of gamma_{n,k} is (-1)^{n-k}.
     - Pictures:
       - two-species bosons, with |C>> in Sym^n H (x) Sym^n Hbar, A = K_- = sum_i a_i b_i the su(1,1) pair
         annihilator, and q = <<C| (-1/2)^{N_Phi} |C>>;
       - Lorentzian form q = sum_j (-1/2)^j ||Q_j C||^2;
       - 1-copy undistillability of the U(x)U-invariant state P (I - F/2)^{(x)n} P on Sym^n (x) Sym^n, i.e. every 2 (x) 2
         compression to Y (x) Z, with Y, Z planes in Sym^n, is PPT.
     - Numerics:
       - min over rank-2 bosonic C of q_n/||C||^2 is 0, with |value| <= 6e-16, for n = 2..7.
       - All 12 zeros found at n = 3 are qubit-supported (zeros_sym.py). C has equal singular values. The one-site
         marginal of range + co-range is exactly flat on a qubit K, with spectrum (1/2, 1/2, 0). Every zero has
         p_0 = p_1 and p_3 = p_2/6.
       - Inside Sym^n(K), q = ||P_tl^{(x)n} C||^2 is PSD. So the qubit zeros are exactly the rank-2 C in the sum of the
         SU(2) spins l with l != n (mod 2). This is a continuous family.
     - Pairwise split fails (pairs.py). The top pair p_n - p_{n-1}/(2n) >= 0 holds on rank-2 C (n <= 6). The lower pairs
       go negative: (1,0) at n = 3 reaches -0.05; (2,1) at n = 4 reaches -0.031.
     - No decomposable certificate exists.
       - At n = 2, no Werner-pullback term q_1(A^dag C B) can vanish on the whole zero set: it forces A^dag|uu> = 0 for
         every u.
       - Contraction terms q_{n-j}(<phi|C|phi'>) cannot vanish on all zeros either.
       - Twirled one-site contractions give a trace-channel ratio of at least -1/3, while q_n needs -1/2.
       - So a proof must be nonlinear in C, like the n = 1 Cauchy-Schwarz with the range projector.
     - Werner family (tfamily.py), t in {1/3, .4, .45, .48, .49, .5} and n = 2..5. The min over ALL rank-2 bosonic C
       equals the min over qubit-supported C to 6 digits. Near t = 1/2 the min is ~ n 2^{1-n} (1 - 2t), which is the
       GHZ operator's first-order term. So the worst case is qubit-supported for every t <= 1/2.
     - FACT (proved; any rank, any n, not only bosonic).
       - B(X) = ||X||^2 - t|Tr X|^2 is PSD on S_z = {X : <z|X|z> = 0} for t <= 1/2. Reason: Tr X = Tr X_KK and
         |Tr X_KK|^2 <= 2||X_KK||^2 for the 2x2 block on K = z^perp.
       - Hence q_n(t, C) >= 0 for every C in S_{z_1} (x) ... (x) S_{z_n}. This includes every C with
         <z_i|_i C |z_i>_i = 0 at every site, e.g. range or co-range in K_1 (x) ... (x) K_n.
       - Bosonic case: q >= 0 whenever a_z C a_z^dag = 0 for a single z. So only rank-2 C that are thick on BOTH sides
         remain.
     - Compression conjecture (QC, the user's): there is a z with R(C_z) <= R(C), where C_z = E_z C E_z.
       - n = 1: holds with z perpendicular to the range, since q_1(C) - q_1(C_z) = ||Cz||^2. The user's principal-plane
         failure at n = 1 is not a counterexample to QC.
       - Near a zero, take z = z_0. The U(1) charge of mode z decouples the in-qubit and out-of-qubit perturbations
         at second order. So QC near zeros is equivalent to local minimality; perturbation tests cannot separate them.
       - Random C at n = 3: min_K R(C_K) lies far below R(C) (compress.py).
       - Adversarial tests of rule-based z (compress_rules.py): running.
     - (20:50-21:00) More bosonic results.
       - Occupation sectors (sector_psd.py, oblique_sector.py). For z with K = z^perp, or any complementary pair
         (z', K'), q is PSD on Hom(Sym^n, z'^l . Sym^{n-l}(K')) for every l (n <= 5, resp. n <= 4), of any rank. For
         l >= 1 it is strictly positive. This includes THICK ranges.
       - Every two-sided occupation block (l, m) is PSD. So negativity only comes from coherences between different
         blocks of the same U(1) charge.
       - Charge sectors themselves are indefinite (charge_psd.py): each |delta| < n has eigenvalue -1/(2n).
       - "Forms through m generic points" (points_sector.py) are PSD only once the space is already a plane
         (m = D - 2). So simple base points do not give good sectors; only the graded pieces of 2+1 splittings do.
       - Pair-boson form: q(C) = <<C| Gamma(B) |C>>, with B = I - 3t|Phi><Phi| on C^3 (x) C^3bar. By Schur, q >= 0
         whenever |C>> lies in Sym^n(S) for a subspace S with ||P_S Phi||^2 <= 1/(3t). This recovers the thin and
         coherent-plane cases. For thick C the one-pair support contains Phi.
       - QC on the hardest operators (qc_thick.py: minimise R subject to thickness >= tau, then the best z).
         - The gap min_z R(C_z) - R(C) is negative everywhere: n = 2 for tau in [0.005, 0.2], n = 3 for tau in
           [0.0075, 0.15].
         - Thick minimisers sit next to thin zeros, and their compressions reach about 0.
         - R grows about linearly in thickness: about 2 tau at n = 2 and about 1 tau at n = 3 for small tau.
       - The difference form q(C) >= q(C_z), with z the weakest eigenvector of the range marginal, is FALSE at n = 2:
         gap -0.130 ||C||^2 at a C with R(C) = 0.27 (compress_rules.py). This is not a counterexample to positivity.
       - Equal-weight averaging over a basis {z_a} fails already at n = 1:
             sum_a q_1(C_a) = q_1(C) + (1-t) sum_i |C_ii|^2,   sum_a ||C_a||^2 = ||C||^2 + sum_i |C_ii|^2.
         So any weighted compression bound needs weights that depend on C and concentrate on the good z.
     - (21:05) THEOREM (proved, all n, all t in [0,1/2], any rank): occupation-sector positivity in the bosonic
       sector.
       - Pair-boson form: q(C) = <<C| Gamma(B) |C>>, with B = I - 3t|Phi><Phi| on C^3 (x) C^3bar.
       - Fix a unit z and K = z^perp. Then Phi = sqrt(2/3) Phi_K + sqrt(1/3) zeta, with Phi_K = (|00b>+|11b>)/sqrt2
         and zeta = |z zb>.
       - So B = B_T (+) I_7, with B_T = [[1-2t, -sqrt2 t], [-sqrt2 t, 1-t]] in the basis (f = Phi_K, g = zeta), and
         Gamma(B) = Sym(B_T) (x) I on the seven spectator modes.
       - An f <-> g transfer changes Alice's z-number by +-1. So on any subspace with fixed Alice z-number l, Gamma(B)
         is DIAGONAL in the occupation basis, with entries
             d(a,b) = sum_j C(a,j) C(b,j) (1-2t)^{a-j} (2t^2)^j (1-t)^{b-j} >= 0.
         At t = 1/2, d(a,b) = C(b,a) 2^{-b}.
       - Hence q >= 0 whenever the range lies in z^l Sym^{n-l}(z^perp), or the co-range does, or C has at most one
         nonzero occupation block on each diagonal l - m = delta (different diagonals are orthogonal by U(1) charge).
       - The user's block eigenvalues Gamma_{n;r,s,h}(t) are Rayleigh quotients of this diagonal operator, so they are
         >= 0 for all n, r, s, h. This explains their smallest positive value 2^{-n}.
       - Check (diag_pattern.py), n <= 4, all 2- and 3-block patterns: one block per diagonal gives min eig >= -2e-15.
         A repeated diagonal goes negative: -0.25 (n=2), -0.235 (n=3), -0.125 (n=4).
       - The proof is genuinely BOSONIC. For distinguishable sites, "exactly l z's at free positions" is indefinite:
         the exchange (f at 1, g at 2) <-> (g at 1, f at 2) gives [[0, 1/2], [1/2, 0]] at t = 1/2.
       - REMAINING: interference between blocks on the same diagonal. Per spectator configuration sigma,
             q(C) = sum_sigma <v_sigma| Sym^{N_sigma}(B_T) |v_sigma>,
         where Sym^N(B_T) has eigenvalues (-1/2)^j. Rank two must stop the slices v_sigma from aligning with the
         odd-j eigenvectors.
     - (21:15-21:35) After the push (5aa66b3). Leads and dead ends.
       - User's strengthening (CORRECT): d_t(a,b) >= (1-2t)^a (1-t)^b >= (1-2t)^n, and the pair vectorisation is an
         isometry. So q_n(t,C) >= (1-2t)^n ||C||^2 in all three cases of the sector theorem. To be added to the notes
         after the audit.
       - At t = 1/2 the zero set inside a fixed range-occupation sector is exactly the set of amplitude vectors
         supported on a > b (more f than g).
       - Crossed CCS |B(YZ*, AB*)|^2 <= q(AZ*) q(YB*) is FALSE globally: take AZ* = 0 with A, Z != 0
         (crossed_ccs.py). It holds only in the charge-separated form that appears near zeros.
       - Exact inclusion-exclusion over the split Y = Y0 + Y+, Z = Z0 + Z+ (charge orthogonality):
             q(C) = q(Y0 Z0*) + q(Y+ Z*) + q(Y Z+*) - q(Y+ Z+*) + 2 Re B(Y0 Z0*, Y+ Z+*).
       - Row Gram: for every z, the matrix G_{ll'} = B(E_l C, E_l' C) is PSD for rank-2 C if and only if q >= 0 on the
         family f(N_z) C, all of which have rank <= 2. Its diagonal is >= 0 by the theorem.
       - The torus U(1)^3 charge sectors of End(Sym^n) are indefinite. Even the 3-dimensional ones carry the
         eigenvalue -1/(2n) (torus_blocks.py).
       - Spectator-resolved q (spectator_resolve.py, n = 3, z = weakest direction).
         - At the thinnest minimiser every term is >= 0.
         - At thicker minimisers the negative terms sit in configurations made of s1 = (|00>-|11>)/sqrt2 pairs and
           f/g pairs. They are paid for by the all-s1 configuration (3,0,...), which carries +0.07.
       - At t = 1/2, S_N = Sym^N(B_T) is sparse: S(a,a') = 0 unless a + a' <= N, where a = #f. It equals D H D with H
         Hankel, H_{bb'} = 1/(b+b'-N)! (b = #g), i.e. D e^L J D. Even the f-light block (a, a' <= N/2) is
         indefinite, so this gives no sign pattern.
       - Compressed Werner on Sym^n (x) Sym^n (wnk.py): eigenvalue w_{n,k} on the irrep (2n-k,k), with swap parity
         (-1)^k.
         - Values: w_{n,0} = 2^{-n}, w_{n,1} = 3 2^{-n}, w_{n,n} = 2 - 2^{-n}.
         - n = 3: (1/8, 3/8, 23/24, 15/8). n = 4: (1/16, 3/16, 1/2, 9/8, 31/16).
       - PSD plane case in purity form: for every rank-2 state rho on Sym^n(C^3),
             sum_m C(n,m) (-1/2)^{n-m} Tr(rho_m^2) >= 0.
         It vanishes on (GHZ, GHZ') because P_m = 1/2 for every m >= 1.
       - Plane class (range = co-range = Y), bosonic: the 2 (x) 2 compression to Y (x) Y is sigma_e (+) c |s_Y><s_Y|,
         with sigma_e the restriction of W to Sym^2(Y) and c = <y1 ^ y2| W |y1 ^ y2>. It is PPT iff c is at most a
         function of sigma_e. The tight case is the GHZ plane.
     - (21:37) User's GHZ-supported theorem (from the user's analysis, verified by hand).
       - Let C live on D_n = span{|0^n>, |1^n>, |2^n>}, with D = sum |c_aa|^2 and O = sum_{a != b} |c_ab|^2.
       - Then q_n = O + 2^{-n} |Tr C|^2 for n even, and q_n = O + 2^{-n} (2D - |Tr C|^2) for n odd.
       - For rank <= 2 this gives q_n >= (1 - 2^{1-n}) O >= 0, for every n and nonnormal C too.
       - Proof: every partial trace kills the off-diagonal terms |a^n><b^n|. This is a bosonic special case.
     - (21:37) Range in E_0 (+) E_n at t = 1/2.
       - The only interference is between the all-f amplitude 2^{-n/2} Tr(E_0 C E_0) and the all-g amplitude
         <z^n|C|z^n>. Their coupling is S_n(n,0) = (-1)^n 2^{-n/2}.
       - Against it stand the fully spectator part of E_0 C (the qubit form) and 2^{-n} |<z^n|C|z^n>|^2.
       - For C = X (+) c|z^n><z^n| with X of rank one on Sym^n(K), positivity follows from the rank-one floor
         q(X) >= 2^{-n} ||X||^2 >= 2^{-n} |Tr X|^2. Equality holds exactly at GHZ.
       - The rank-one floor 2^{-n} is confirmed: (W + i Wbar)/sqrt2 gives q_3 = 1/3, and the minimum over 2000 random
         3-qubit pure states is 0.154 (rank1_check.py).
       - Mechanism: the rank-one floor pays for single-transfer interference. A general version would need
         |q_12| <= sqrt(q_11 q_22) in a good gauge, which is just the 4-vector CCS again.
     - (21:40) Dead: "|h(u,v)| <= 2^{-n} for orthonormal u, v" (hbound.py). Combined with the rank-one floor it would
       have given the plane class for every n.
       - True at n = 2, by Wu-Zou Thm 1.1.
       - Fails at n = 3: max 2^n (-h) = 4, both bosonic and general. Fails at n = 4 (bosonic): 7.
       - So the plane class needs the geometric-mean structure, as in Wu-Zou Thm 1.2.
     - Literature (21:40): tensor-stable positivity.
       - Mueller-Hermes, Reeb, Wolf (arXiv 1502.05630): a nontrivial tensor-stable positive map implies NPT bound
         entanglement.
       - van der Eyden, Netzer, de las Cuevas (arXiv 2110.02113): tensor-stable positivity on the matrix
         multiplication tensor is undecidable.
       - No new tool for us.
     - (21:41) First-zero consequence (bosonic, proved given the setup).
       - Setting: a first zero (t*, C*) with t* < 1/2. Then for every z, the occupation Gram matrix
         G_{ll'} = B(E_l C*, E_l' C*) is PSD with the all-ones vector in its kernel. Reason: every f(N_z) C* has rank
         <= 2 and min = 0 at t*.
       - Its diagonal satisfies G_ll >= (1-2t*)^n ||E_l C*||^2 by the sector theorem.
       - Hence sqrt(G_00) <= sum_{l>=1} sqrt(G_ll), so for EVERY z:
             ||E_0 C*|| <= (1-2t*)^{-n/2} sum_{l>=1} ||E_l C*||.
         This uses |q(X)| <= ||X||^2, since ||B||_op = max(1, |1-3t|) = 1 for t <= 2/3.
       - So a first zero is quantitatively thick in every direction. This is not yet a contradiction; it needs an
         upper bound on interference for thick C.
     - (21:45) z-dressing across levels (dressed.py). Let J = a_z^dag (N_z+1)^{-1/2} : Sym^{n-1} -> E_{>=1}, an isometry.
       - The form X -> q_n(J X J^*) is indefinite on End(Sym^{n-1}) for n >= 3 (lambda_min = -0.194 at n = 3), so no
         linear comparison with q_{n-1} exists. At n = 2 it is PSD and dominates c q_1 for c <= 1/2.
       - On RANK-TWO X the comparison holds numerically: q_n(J X J^*) >= (1/4) q_{n-1}(X) for n = 2..5, with min ~ 0.
       - This is a cross-level lead for an induction, but it is itself a rank-two statement of the same difficulty.
     - (21:47) Dead: inductive step q_n(C) >= lam q_{n-1}(J_z^* C J_z) (induct_test.py).
       - With z FIXED it fails: -0.140 at lam = 1/4, -0.309 at lam = 1/2, -0.707 at lam = 1, the same for n = 2, 3, 4.
         So the adversary lives in the top sectors.
       - With z chosen from C it is circular: choosing z to make the right side 0 leaves q_n >= 0 itself.
     - (21:49) Quick priority check (web): no new four-copy or all-copy endpoint result found.
     - (21:57) Cross-diagonal compensation is ESSENTIAL (bobz1.py). Class: co-range in E_0 (+) E_1, so each diagonal has
       exactly two blocks.
       - Single diagonals go negative: -0.164 at n = 2, -0.114 at n = 3, -0.088 at n = 4.
       - The total is >= 0 (min 0).
       - So negativity on a diagonal is paid for by blocks on OTHER diagonals, through the shared rank-two factors. The
         same thing happens in the second-order analysis near zeros.
     - (21:57) Exact reformulation for the 4-block class: range in E_l (+) E_{l+1}, co-range in E_0 (+) E_1.
       - Write R_i = E_i Y and Z_j = E_j Z. The interfering pair is X = R_l Z_0^*, Y = R_{l+1} Z_1^* (same diagonal).
         The crossed pair is X' = R_l Z_1^*, Y' = R_{l+1} Z_0^*.
       - Rescale the range slices and the co-range slices independently and use AM-GM twice (tight). Positivity of the
         whole class is then EQUIVALENT to
             |B(X, Y)| <= sqrt(q(X) q(Y)) + sqrt(q(X') q(Y')).
       - This is a two-geometric-mean form of the 4-vector CCS.
       - In the W-picture, B(X,Y) = <beta(x)gamma| W~ (x) F_R |alpha(x)delta> with alpha, beta, gamma, delta the slice
         vectors. W~ conserves the total (Alice + Bob) z-number. Candidate for a direct proof via the pair-boson
         diagonal structure.
       - Check (fourblock.py, n <= 4, all l):
         - T2 = sqrt(qX qY) + sqrt(qX' qY') - |B(X,Y)| >= 0 everywhere. It is tight (about 1e-7) at l = n-1 and at
           n = 2, l = 1.
         - The crossed GM alone FAILS: sqrt(qX' qY') - |B| reaches -0.5. Both GMs are needed.
       - At t = 1/2 the cross term is very sparse.
         - It pairs only the one-Phi_K-pair components of X (a K-trace at one site) with the one-|zz>-pair components
           of Y (a z-contraction at one site), with all other pairs spectators. Up to normalisation it is
           <Pi0 A_K(X), Pi0 A_z(Y)> at n-1 sites.
         - q(X) does NOT see the one-f components, since d(1,0) = 0. That is why the crossed blocks X', Y' must pay.
       - Next: relate Pi0 A_K(X), for X = R_l Z_0^*, to the crossed block Y' = R_{l+1} Z_0^*, which shares Z_0, and
         Pi0 A_z(Y) to X' = R_l Z_1^*, which shares Z_1.
       - Why both GMs appear. In the 4-block class the sector indices act like two qubits: A for {l, l+1}, B for {0, 1}.
         Positivity is block-positivity of an X-shaped matrix: diagonal M_{ij} = q(R_i Z_j^*), one coherence between
         (l,0) and (l+1,1). For such matrices, positivity on products is exactly
         |coh| <= sqrt(M_{l0} M_{l+1,1}) + sqrt(M_{l1} M_{l+1,0}).
         - PSD alone would need only the first GM.
         - PPT alone would need only the second GM.
         - Here we need the operator-valued version, with shared 2-column factors.
     - (22:10) SU(2) reduction of the one-z class (Alice z <= 1, Bob z <= 1), t = 1/2. Verified exactly for n = 2, 3
       (su2_reduction.py). Strip the z's: X_00 on Sym^n(K), X_11 on Sym^{n-1}(K), qubit operators.
       - q(C_00) = ||P_tl^{(x)n} X_00||^2, the qubit form.
       - B(C_00, C_11) = -(1/2) <Tr_1 X_00, P_tl^{(x)(n-1)} X_11>. The constant -1/2 is independent of n. It pairs the
         one-identity component of X_00 (invisible to q(C_00)) with the traceless part of X_11.
       - Structural fact: the qubit form's partial transpose is (I - F/2)^{(x)m} >= 0 (the qubit Werner endpoint is
         PPT). Hence the crossed CS |<p q^*, r z^*>_tl| <= ||p z^*||_tl ||r q^*||_tl holds for rank-ONE pieces.
       - For rank two the vector CS gives sums over ALL column pairs (a,b), while q(C_01), q(C_10) involve MATCHED sums
         sum_a. This mismatch is exactly the gap. Next: use the GL(2) column gauge to align matched and all-pairs sums,
         or find a direct rank-2 inequality for the PPT qubit form.
     - (22:11) Dead: "filter to the separable limit".
       - Positivity of the n-copy problem is invariant under invertible local filters A_eps = diag(1,1,eps). As
         eps -> 0, W_A -> (P_K (x) I) W (P_K (x) I), which is separable.
       - But the limit form's zero set contains every test vector whose Alice part has z components (P_K kills them).
         There the eps-expansion starts at eps^{2k} times the ORIGINAL problem restricted. Circular.
     - (22:12) General qubit reduction (general_qubit_reduction.py, non-symmetric C, n = 2, 3).
       - For t in {1/3, 0.4, 0.45, 0.49}, the min over all rank-2 C equals the min over C on K^{(x)n}. Both equal the
         product value (1-2t)(1-t)^{n-1}, attained at P_K (x) (rank one)^{(x)(n-1)}.
       - The only mismatch (n = 2, t = 0.49: 0.0200 against 0.0102) is the unrestricted search missing that product
         minimum; qubit-supported operators are a subset.
       - So the principle "the worst case is qubit-supported" holds in general, not only in the bosonic sector. In
         sharp form it is the roadmap's (Q'+): f_C(t) >= (1-t)^{n-1} [(1-2t) ||C||^2 + t (s1-s2)^2].
       - The bosonic extremals differ (GHZ-type for t >= 0.45, other qubit operators below), because products are not
         bosonic.
149. (22:30-23:40) SITE-CONTRACTION INEQUALITY (SCI) and the dephasing condition (E). Code: allcopy/bosonic/.
     - SCI (conjecture): for rank-2 C on m copies, R_m(C) >= (1-t) min_{site s, unit w, w'} R_{m-1}(<w|_s C|w'>_s),
       R_k = q_k / ||.||^2. Contractions keep rank <= 2, so SCI for all m gives R_m >= (1-2t)(1-t)^{m-1} by induction,
       hence the endpoint for every number of copies.
       - Tight at the product zero P (x) c^{(x)(m-1)} for every t (contract a c-site with w = w' = c), and at the GHZ
         operator at t = 1/2 (contract with w perpendicular to w', Hadamard-type).
       - The min over sites is essential: at the product zero, contracting the P-site gives (1-t)^{m-1}, too big.
       - Not a general tensorisation principle: nu_2(B1 (x) B2) >= min(nu_2(B1) nu_1(B2), nu_1(B1) nu_2(B2)) would
         contradict Watrous's states (n-copy undistillable, (n+1)-copy distillable). Any proof must use Werner structure.
     - m = 2 reformulation (exact algebra): SCI(t) <=> M >= (a + b - 1 - t c)/(1 - t), where a, b = ||Tr_1 C||^2,
       ||Tr_2 C||^2 over ||C||^2, c = |Tr C|^2/||C||^2, M = max over contractions of |Tr X|^2/||X||^2 (<= 2).
       For all t in (0, 1/2] at once: M >= max(a + b - 1, 2(a + b - 1) - c). M >= max(a, b) is easy (mediant), not enough
       (GHZ: a = b = 1, c = 0 needs M = 2, reached only by w perpendicular to w').
     - Numerics (sci_fast.py: exact alternating inner minimisation, Danskin-gradient L-BFGS outer):
       - m = 2, t in {0.5, 0.45, 0.4, 0.3}: adversarial minimum of the gap = 0 (to 1e-15), attained at the product zero.
       - m = 3, t in {0.5, 0.45, 0.4}, 6 starts each: no violation; gap 0 only at product zeros; GHZ-type starts stop at
         gap ~ 0.02-0.03 (t < 1/2). Random starts stall at local minima with gap ~ 0.17-0.23 (weak search).
       - At the zeros (t = 1/2), SCI forces every zero of q_m to have a contraction that is a zero of q_{m-1}.
         sci_zeros.py: 60 random zeros at m = 3 and 12 at m = 4 (all with singular values (1/sqrt2, 1/sqrt2)): every
         one has a zero contraction (min contraction value <= 1e-14).
     - Thin sites (NOT new): if C is qubit-supported at a site s, the identity
       q_m(C) = q(X_12) + q(X_21) + (1/2) q(X_11 - X_22)   (t = 1/2, any basis u_1, u_2 of the qubit space)
       plus induction gives q_m(C) >= 0 by an eigenvalue argument on the 3x3 Pauli form S (sum of the two smallest
       eigenvalues >= 0 forces Tr S >= 0). This is a special case of the known thin-site copy removal (Gurvits-Barnum;
       Wu-Zou Thm 7.2 for three copies, Tomar Lemma 6.1 for every number of copies). So the open case is C THICK AT
       EVERY SITE.
     - Useful identities (any C, any site s, any unit w, w'):
       B_{m-1}(<w|_s C|w'>_s) = <w|_s B_m(C)|w'>_s + t <w|w'> B_{m-1}(Tr_s C),
       and for w perpendicular to w': q_m(Pi_w C Pi_w', C - Pi_w C Pi_w') = 0 (off-diagonal local compressions are
       q-orthogonal to the rest).  At a rank-2 critical point: B_m(C) = lambda C + G, G = (1-P_Y) B_m(C) (1-P_Z).
       At a hypothetical negative minimiser (lambda < 0), induction forces q_{m-1}(Tr_s C) >= 6|lambda| ||C||^2 at every
       site (Haar average of the off-diagonal stationarity relations).
     - DEAD: the dephasing condition (E): "some site s and basis {u_i} with sum_i q_{m-1}(<u_i|C|u_i>) >= t q_{m-1}(Tr_s C)".
       (E) for all rank-2 C would close the induction (q_m = sum_{i!=j} q(X_ij) + [sum_i q(X_ii) - t q(Tr_s C)]), but it
       FAILS at m = 2, t = 1/2: dephase_E_adv2.py seed 7 start 0 (saved dephE2_cand_m2_t0.5_s7_0.npy) has
       max over bases = -0.04935 ||C||^2 at both sites (20000 sampled bases + ascent from the best 40 agree to 6 digits),
       while R_2(C) = 0.177 > 0 and the SCI gap there is 0.167. Positivity is carried by the off-diagonal contractions.
       (The Ky Fan bound max_U <= K(I)/3 + lambda_1 + lambda_2 of K on vec(I)^perp is valid but not tight there: +0.066.)
     - Equivalent forms recorded for later: q(C) = <Psi_Y (x) Psi_Z| F_0 (x) (I - tF)^{(x)m} |Psi_Y (x) Psi_Z>, with
       Psi_Y = |0>y_1 + |1>y_2 on qubit (x) m qutrits (C = sum_k |y_k><z_k|); F_0 swaps the two qubit registers.
       Equivalently q = sum_J (-t)^{|J|} Tr(rho^Y_{0J} rho^Z_{0J}) (cross purities, the qubit register always kept).
     - (23:37) DEAD: SCI with the sharp constant (1-t). Counterexample at m = 3 (sci_fast.py seed 22 start 24, saved
       allcopy/bosonic/scifast_cand_m3_t0.45_s22_24.npy; rank 2, singular values 0.980, 0.199):
       R_3 = 0.1417522 at t = 0.45 while every contraction has R_2 >= 0.2581041 (303 alternating starts per site, 400
       iterations; values re-checked against the partial-trace formula). Gap -2.05e-4. The same C violates SCI for
       t in [0.3, 0.45]; re-optimising at t = 1/2 gives R_3 = 0.101905 against min contraction 0.207236 (200 starts),
       gap -1.71e-3 (saved sci_violation_search_t0.5.npy). So SCI fails AT THE ENDPOINT too. This does not touch
       positivity (R_3 > 0 there); only the contraction-induction with constant 1/2 is dead. Open: does some smaller
       constant c_m > 0 work (R_m >= c_m min contraction R_{m-1} at t = 1/2)? Any c_m > 0 would still close the induction.
150. (31 Oct, 00:00) Contraction variants after the SCI counterexample. Code: allcopy/bosonic/.
     - Block contractions (all sites but one, entangled w, w'): VACUOUS. For m >= 3 the map w -> (<w|y_1>, <w|y_2>) is onto
       C^6, so some 3x3 contraction is a multiple of a rank-2 projector (M = 2) for generic C (checked: M = 2.000000 at
       both SCI counterexamples). The statement collapses to (Q'+) itself.
     - Rank one: sharp SCI holds (inline test: 8 adversarial rank-1 starts at m = 3, t = 1/2, min gap 5e-8 at
       |c><c|^{(x)3}). The SCI failure is genuinely rank two (counterexample singular values 0.98 / 0.20).
     - Cross-term bound "Re q(|y1><z1|, |y2><z2|) >= -t(1-t)^{n-1} for orthonormal frames": FALSE (min is -t, e.g. -0.5
       at n = 2, 3, t = 1/2). Decoupling the diagonal terms loses too much.
     - Sharp singular-value bound, numerics: D_m(C) := q_m(C) - (1-t)^{m-1}[(1-2t)||C||^2 + t(s1-s2)^2] >= 0 holds with
       min 0 (local search, 12/6 starts) at m = 2, 3, t in {0.3, 0.45, 0.5}. D_1 = t[(s1+s2)^2 - |Tr X|^2] >= 0 trivially.
     - NEW CONJECTURE D-SCI: D_m(C)/||C||^2 >= (1-t) min_{s,w,w'} D_{m-1}(X)/||X||^2. With D_1 >= 0 it gives D_m >= 0 for all
       m by induction, hence the sharp (Q'+) bound and the endpoint. Evidence (d_sci*.py):
       - holds at both SCI counterexamples (gaps +0.020, +0.022);
       - adversarial m = 3 (Danskin L-BFGS, t in {0.5, 0.48, 0.45, 0.4, 0.3}, ~80 starts): all gaps >= 0, gap -> 0 only
         at zeros (product, GHZ, rank-one products);
       - worst RATIO D_3/min-contraction found: 0.7792 at t = 1/2 (needs >= 0.5), re-verified with 60 inner starts per
         site (dsci_ratio_cand_m3_t0.5_s61_4.npy, near the product zero); t = 0.45: 0.907 (needs >= 0.55);
       - m = 4 near 5 random zeros of q_4 (eps = 0.02, 0.1): ratios 2.0-3.1.
       - At m = 2 the minimal contraction value is often exactly 0 (D_1 vanishes on every multiple of a PSD matrix), so
         D-SCI at m = 2 is just D_2 >= 0, which needs its own proof (BGH's sharp two-copy inequality does not include the
         (s1-s2)^2 term; check the literature before claiming it).
     - DEAD: the basis condition (**) "Br_s >= 0", from the identity (any site s, ONBs u, v)
         D_m(C) = sum_ij D_{m-1}(<u_i|C|v_j>) + t Br_s,
         Br_s = c_{m-1}[(1-2t)||C||^2 + ||C||^2 - 2 s1 s2 A B - (1-t)(s1-s2)^2] - q_{m-1}(Tr_s C),
       with A = min_U sum_i sqrt(Gram det(<u_i|y1, <u_i|y2>)) (Pluecker-type quantity of the range plane at site s), B the
       same for the co-range. Identity verified numerically; tight at the product zero at both sites. But (**) FAILS at
       the (E)-counterexample (best site Br = -0.0995 ||C||^2, while D_2 = +0.177): again the off-diagonal contractions
       carry the positivity, and the min-contraction slack cannot be dropped.
151. (31 Oct, 00:10) Trace-norm form of the sharp bound, and its two-copy case from FHPV's proof.
     - Identity: (1-2t)||C||^2 + t(s1-s2)^2 = ||C||_2^2 - t ||C||_1^2 for rank two. So the sharp conjecture (Q'+) reads
           q_n(t, C) >= (1-t)^{n-1} (||C||_2^2 - t ||C||_1^2)      (rank C <= 2),
       i.e. the worst case puts all the rank-two structure on one site as a PSD operator, with pure states elsewhere.
       n = 1 is |Tr C| <= ||C||_1.  At t = 1/2: q_n >= 2^{-n} (s1 - s2)^2.
     - For two copies the bound is linear in t after dividing by t, so it holds on [0, 1/r] iff it holds at t = 1/r:
       (R_r)  ||Tr_1 C||^2 + ||Tr_2 C||^2 <= ||C||_2^2 + (1 - 1/r)||C||_1^2 + (1/r)|Tr C|^2   for rank C <= r.
       (R_r) refines FHPV's Theorem A (r||C||^2 + |Tr C|^2/r), since ||C||_1^2 <= r ||C||_2^2. It is equivalent to the sharp
       two-copy curve q_2(t, C) >= (1-t)(||C||^2 - t||C||_1^2) for t <= 1/r.
     - PROOF (entirely FHPV's argument, arXiv 2607.24309, Sec. 8): with their balanced decomposition C = sum_i x_i y_i^*,
       X^*X = Y^*Y = G = Q^* Sigma Q, y_i^* x_i = Tr C / r, their bound (65) reads
           a_1 + a_2 <= (sum_i delta_i)^2 + |Tr C|^2/r + 2 sum_{i<j} |g_ij|^2,   delta_i = g_ii.
       Now sum_i delta_i = Tr G = Tr Sigma = ||C||_1 and 2 sum_{i<j}|g_ij|^2 = ||C||_2^2 - sum_i delta_i^2 <= ||C||_2^2 - ||C||_1^2/r.
       This gives (R_r). So the base case D_2 >= 0 of the D-SCI induction holds in every dimension. Numerics agree:
       (R_r) is tight, with min 0 for r = 1..4 at d = 3.
     - Priority: this is a one-line corollary of FHPV's proof. If used, credit it to them as such.
     - The n-copy step does not follow: for n >= 3 the alternating signs need lower bounds on the double partial traces
       too.
     - Comparison (checked 00:12): Wu-Zou 2608.02647 Thm 1.1 proves a1 + a2 <= ||X||_1^2 + |Tr X|^2 for EVERY X (no rank
       condition). It is incomparable with (R_r): stronger when Tr C = 0 and s1 != s2, weaker for projectors (rank-2
       projector: 8 against 6). WZ does not give the sharp two-copy curve; (R_2) does. A web search found no explicit
       statement of (R_r). It remains a remark on FHPV's proof.
152. (31 Oct, 00:18) D-SCI stress test, continued.
     - Worst three-copy ratio found: 0.541 (continuation from a near-product start; saved
       allcopy/bosonic/dsci_worst_0p541.npy). Along the segment to the nearby zero C0 (a qubit zero, singular values
       1/sqrt2, 1/sqrt2) the ratio stays at 0.537-0.541 from lambda = 1 down to lambda = 0.05. So the infimum is a
       SECOND-ORDER (Hessian) quantity at the qubit zeros, with about a 7% margin above 1-t = 0.5.
     - Near 12 random zeros of q_3 (eps 0.05-0.2): ratios 0.96-2.7. Near the GHZ zero: >= 1.16.
     - Four copies near the product zero: 0.687-0.725 after limited optimisation (not converged).
     - First-order (small-t) consequence of the sharp trace-norm bound,
       sum_k ||Tr_k C||^2 <= (n-1)||C||^2 + ||C||_1^2 (rank 2): holds numerically with min ~0 at n = 2, 3, 4.
     - Open question for this route: does the Hessian ratio at the product zero stay above 1/2 for all m? If it dips
       below 1/2 for some m, D-SCI (with constant 1-t) is dead. Any positive constant would still serve the endpoint.
     - (00:22) MONOTONICITY: appending a pure site (C -> C (x) |c><c|) gives D_m -> (1-t) D_{m-1} and the contraction at
       the new site returns C. Hence ratio(C (x) |c><c|) = max(ratio(C), 1-t), so inf_m ratio is NON-INCREASING in m.
       Check: the m = 3 worst point (x) |c><c| has m = 4 ratio 0.5409; further optimisation at m = 4 lowers it to 0.5392.
       Generic four-copy searches near the product zero stall at 0.76.
       So D-SCI for all m needs lim_m inf ratio >= 1/2; the margin shrinks slowly (about 0.002 per site here).
       It is fragile: the worst configurations sit near P (x) |a><b| (a qubit projector at one site, rank one with
       slightly entangled a, b on the rest).
     - (00:25) Small facts.
       (i) Rank-one SCI is a one-line consequence of I - tF_s >= (1-t) I: for C = |a><b|,
           q_m(C) = <a(x)b|(I - tF_s)(x)W_rest|a(x)b> >= (1-t) sum_ij q_{m-1}(<i|_s a><b|j>_s) >= (1-t) min contraction * ||C||^2.
       (ii) D-SCI holds for every product C = A (x) |a><b| (A rank 2 on one site, rank one elsewhere). Write x = R_1(A),
            Q = (||A||^2 - t||A||_1^2)/||A||^2, eta = x - Q >= 0, r = R_{m-1}(|a><b|) = u(1+delta), u = (1-t)^{m-1}, and
            r'_min = min contraction of |a><b| = (1-t)^{m-2}(1+delta').
            Then ratio = (eta + x delta)/min(delta, 2(eta + x delta')) at t = 1/2, and rank-one SCI gives delta >= delta'.
            So ratio >= 1/2 in both branches.
       (iii) The worst D-SCI configurations at m = 3 are NOT products. They are near (P/sqrt2) (x) |a><b|, with a, b almost
            product (Schmidt 0.998/0.045, |<a|b>| = 0.997), but the perturbation has operator-Schmidt values
            0.100 / 0.021 / 0.012 across site 1 | rest. So the slack is lost in non-product directions.
       (iv) For general rank two, the operator bounds (1-t) <= I - tF_s <= (1+t) applied to Omega_+ and to its negative part
            give q_m >= (1-t) sum_ij q_{m-1}(X_ij) - 2t s1 s2 <chi|I (x) W_rest|chi>. That loses too much: the resulting
            sufficient condition for D-SCI is <= 0 term by term.
153. (31 Oct, 00:31) Local stability of the zero family P (x) |a><b| (t = 1/2, any n, any unit a, b on n-1 sites).
     - Numerics (allcopy/bosonic/hess_family.py): the Hessian of f(Y, Z) = q_n(Y Z^dagger) at C0 = P (x) |a><b| has
       lambda_min = 0 (to finite-difference noise, |.| < 5e-10) for random and Powell-adversarial (a, b), at n = 3 and 4.
       So there is no n-copy counterexample in a neighbourhood of this family.
     - PROOF that the Hessian is PSD for every n, given (n-1)-copy positivity on rank <= 2.
       - Set Y0 = [|0>a, |1>a], Z0 = [|0>b, |1>b], and split the site-1 parts of dY, dZ into V = span{|0>, |1>} and |2>:
         dy_k = sum_i |i> alpha_k^i, dz_k = sum_i |i> beta_k^i.
       - Then H = q_n(T_VV) + sum_k [ q_{n-1}(|alpha_k^2><b|) + q_{n-1}(|a><beta_k^2|) - 2 Re <alpha_k^2 (x) b|W|a (x) beta_k^2> ].
         The last term is the curvature term 2 Re<B_n(C0), dY dZ^dagger>, with B_n(C0) = -|2><2| (x) B_{n-1}(|a><b|).
       - The crossed pairing q(|x><y|, |u><v|) = <x (x) v|W|u (x) y> makes each bracket ||W^{1/2}(alpha (x) b - a (x) beta)||^2 >= 0.
       - T_VV is qubit-supported at site 1, so q_n(T_VV) = (1/2) sum_{Pauli s} q_{n-1}(Tr_1[s T_VV]). Each
         Tr_1[s T_VV] = |alpha_s><b| + |a><beta_s| has rank <= 2, so each term is >= 0 by induction.
     - Modest: only local, and only along this family. But it explains why the worst D-SCI points sit here (flat
       directions) and why any counterexample must stay away from it.
154. (31 Oct, 00:33) Exact identity for the "aligned" class (globalises item 153).
     - Class: C = sum_{k in {0,1}} |y_k><z_k| with y_k = |k> (x) a + |2> (x) alpha_k and z_k = |k> (x) b + |2> (x) beta_k (site 1
       first; a, b, alpha_k, beta_k arbitrary vectors on the other n-1 sites; up to local unitaries).
     - Identity (t = 1/2):
           q_n(C) = (1/2) q_{n-1}(sum_k |alpha_k><beta_k|) + sum_k ||W_{n-1}^{1/2} (alpha_k (x) b - a (x) beta_k)||^2,
       with W_{n-1} = (I - F/2)^{(x)(n-1)} the crossed-pairing operator.
       Verified to 1e-16 at n = 2, 3, 4 (20 random members each); min q_n/||C||^2 on the class is 0.30-0.39.
     - So q_n >= 0 on the class whenever q_{n-1} >= 0 on rank <= 2. At d = 3 the three-copy theorem (anonymous Zenodo
       certificate / MB) gives a four-copy class (apparently new; NOT yet checked against the Tomar, MB and WZ classes),
       thick at site 1 and arbitrary elsewhere. It is one step only: five
       copies would need the full four-copy statement.
     - General site-1 split (any C, any qubit V at site 1, X_ij = <i|_1 C|j>_1):
           q_n(C) = q_n(C_VV) + (1/2) q_{n-1}(X_22) - Re q_{n-1}(X_00 + X_11, X_22) + sum_{k in V} [q_{n-1}(X_2k) + q_{n-1}(X_k2)],
           q_n(C_VV) = (1/2) sum_{Pauli s} q_{n-1}(sum_{ij} s_ji X_ij),
       where the X_2k, X_k2 terms are >= 0 by induction. The aligned class is exactly where q_n(C_VV) = 0 and the cross term
       completes the squares. For C_VV = M (x) |a><b| with general M, the square closes only if
       sigma_min(M)^2 >= |Tr M|^2/4. Not pursued further.
     - (00:35) Extension attempt: "diagonal V-block" class y_k = |k>a_k + |2>alpha_k, z_k = |k>b_k + |2>beta_k (a_0 != a_1
       allowed). Exact identity (checked to 2e-16):
           q_n = (1/2) q(D_a) + (1/2) q(X_22) + Re q(D_a, D_alpha) + sum_k ||W^{1/2}(alpha_k (x) b_k - a_k (x) beta_k)||^2,
       with D_a = a_0 b_0^* - a_1 b_1^*, D_alpha = alpha_0 beta_0^* - alpha_1 beta_1^*, X_22 = alpha_0 beta_0^* + alpha_1 beta_1^*.
       But the non-square part reaches -1.00 ||C||^2 (adversarial, n = 2, 3), while q_n itself stays >= 0 (min ~1e-9). So
       this grouping proves only the aligned case; a general proof needs other pairings (an SOS search in crossed-vector
       space, which is close to the dead decomposable-certificate routes).
     - (00:38) Priority check of the aligned class:
       - Tomar T2 Thm 4.1/4.2 (every k) covers range in span{0^k, 1^k, 2_j 0^{k-1}, 2_j 1^{k-1}} with co-range conditions:
         a GHZ backbone with single-2 tails. That is different from ours, a product backbone |k> (x) a with common arbitrary
         a, b and arbitrary tails alpha_k, beta_k on the other copies.
       - WZ Thm 7.3 (product ray) does not apply to generic members (no fully product vector in the range when a is
         entangled or alpha_0, alpha_1, a are independent).
       - WZ/Tomar thin-site removal does not apply (site 1 is thick generically).
       - So the class appears new, but it is modest. Tomar T2 also proves local positivity near generic qubit equality
         cases, which overlaps item 153 when a, b are product.
155. (31 Oct, 00:40) CORRECTION / self-priority. Items 151-152 re-derived results that are ALREADY in our own pushed
     first-order paper (publish/werner-npt-research/first-order-bound/paper/main.tex, Remarks):
     - "Sharp forms with a flatness term": q_2(C) >= (1/4)(sigma_1 - sigma_2)^2 and the rank-r form
       ||C||^2 + (1 - 1/r)||C||_1^2 + (1/r)|Tr C|^2, both from FHPV's proof, with an explicit SOS identity.
     - The n-factor analogues q_n >= 2^{-n}(sigma_1 - sigma_2)^2 (conjectured; numerics 3 <= n <= 10 at d = 3).
     - The first-order bound sum_i ||Tr_i Z||^2 <= (n-1)||Z||^2 + ||Z||_1^2 is the paper's MAIN THEOREM (every Z).
     - "Below the PPT point": q_n(t, Z) >= (1-t)^{n-1}(||Z||^2 - t||Z||_1^2) for t <= 1/d, every Z (conjectured).
     - The graded form A_k(C) >= C(n-1, k) 2^{-k} ||C||^2 and the identity that yields the curve (1-2t)(1-t)^{n-1}.
     So the trace-norm form and (R_r) are NOT new. What is new tonight: SCI and (E) are false; D-SCI; the Hessian lemma;
     the aligned-class identity.
     Lesson: re-read our own papers before "discovering" reformulations.
156. (31 Oct, 00:43) PUSHED contraction-notes/ to anshM123/werner-npt-research (2feca73..44b0c5f): aligned-class
     Theorem 1 (all t <= 1/2), Proposition 2 (second variation at P (x) |a><b|), SCI counterexample (data + script), README
     row, Zenodo metadata version 2026-10-31. Self-reviewed; no independent audit yet.
157. (31 Oct, 00:45) Nested class K_n (aligned at one copy, tail operator in K_{n-1}, K_1 = rank two): q_n >= 0 for EVERY n
     and t <= 1/2 with no unproven input (Theorem 1 + induction). Random members are thick at every copy (tau_s = 3).
     PUSHED as Corollary 3 of contraction-notes (29eef2d, numbering fix after). Measure-zero family; contains
     P (x) |c><c|^{(x)(n-1)}. Compare Tomar T2 Thm 4.7 (GHZ backbone, also thick): a different structure.
158. (31 Oct, 00:50) Single-direction (2+1 split) route. For any site s and ONB {|0>,|1>,w}, V = span{|0>,|1>}:
       q_n(C) = q_n(C_VV) + (1-t) q(X_w) + sum_{k in V} [q(X_wk) + q(X_kw)] - 2t Re q(Tr_s C - X_w, X_w),   X_w = <w|C|w>.
     All terms except the last are >= 0 by (n-1)-copy positivity: X_w, X_wk, X_kw are contractions, and C_VV is
     qubit-supported at s, so thin-site removal applies. This is strictly better than the 1+1+1 split, (E): the qubit
     block absorbs the 0-1 cross term.
     Sufficient condition: g_s(w) = Re q(Tr_s C, X_w) - q(X_w) <= 0 for some (s, w). Equivalently
     q_{n-1}(X_w - T_s/2) >= q_{n-1}(T_s)/4.
     - Numerics (cross_w.py): min g < 0 for all random C (n = 2, 3); also < 0 at both SCI counterexamples and at the
       D-SCI worst point (-1e-3).
     - DEAD as a universal criterion: at the (E) counterexample (n = 2) min_{s,w} g = +0.0749 ||C||^2 (30 starts per
       site), while q_2 = 0.177 ||C||^2. Positivity there needs the slack of the qubit and off-diagonal terms.
     - Haar average: E_w g = ((3-t) q(T) - q_n)/12, so averaging alone needs q_n >= (3-t) q(T).
     - General lesson: any one-site argument that uses only "q_{n-1} >= 0 on rank two" as a black box cannot work.
       Activation (items 19 ff.) gives a PSD Q = Tiles^Gamma (the Tiles state is PPT) with q_1 (x) Q NOT 2-block-positive
       at d = 3, t = 1/2. So the induction hypothesis must carry Werner-specific structure (U(x)Ubar symmetry per copy,
       the tensor-power form, sharp margins, ...).
159. (31 Oct, 00:55) Is the cone of invariant 2-block-positive forms closed under (x) q_1? (allcopy/bosonic/invcone.py)
     - Invariant forms on k copies: Q_c(X) = sum_J c_J ||Tr_J X||^2. C_k = {c : Q_c >= 0 on rank <= 2}.
     - k = 2 -> 3, t = 1/2: NO. Example: c = (1, -0.5, 0.918, 0.172) for J = (empty, {1}, {2}, {1,2}) lies in C_2 (min ratio +1.9e-4),
       but q_1 (x) Q_c reaches -0.21 ||C||^2 on rank two. Another boundary point gives -0.063. Mechanism: Q_c is a product
       Werner form plus c' |Tr X|^2. Adding |Tr X|^2 does no harm on two copies, but after (x) q_1 it becomes q_1(Tr_23 C),
       which is negative on high-rank partial traces.
     - These Q are unphysical: the sector eigenvalues lambda_sigma = sum_J c_J sigma^J are not all >= 0, so B_Q^Gamma is not
       PSD and Q is not (rho^Gamma) for a state. Next test: physical multi-Werner states only (invcone_phys.py).
     - PHYSICAL multi-Werner states, k = 2 -> 3 (invcone_phys.py, re-verified): also NOT closed.
       - Setup: rho_p ∝ sum_sigma p_sigma (x)_s P^{sigma_s} (P^+- the symmetric and antisymmetric projectors of each pair), with
         p = (p_{++}, p_{+-}, p_{-+}, p_{--}) = (0.737068, 0.140223, 1.632836, 0.999).
       - rho_p is NPT (lambda_min(rho_p^Gamma) = -0.439) and 1-undistillable: min over rank-2 X of Q/||X||^2 = +9.5e-6
         (60 starts; on the boundary).
       - But rho_p (x) rho_W(1/2) is 1-distillable: min (q_1 (x) Q)/||C||^2 = -0.048 (20 starts).
       - So 1-undistillability of U(x)U-invariant two-pair states is not stable under the Werner endpoint. rho_p is
         probably 2-copy distillable, so this is not evidence against NPT.
       - CONCLUSION: every cone-closure induction (black-box 2-positivity, invariant cone, physical invariant cone) fails.
         An all-n proof must use the exact product structure of B^{(x)n}.
160. (31 Oct, 01:03) Bad set of the single-direction route, and QC with an exact difference formula.
     - Bad set (min_{s,w} g > 0) at n = 2: adversarial maximisation reaches min g = +0.065...0.068 with q_2 = 0.31 (large).
       At the best w the cross term (-0.07) is much smaller than the off-diagonal contraction terms (0.13-0.20).
     - QC (compression conjecture): for every rank-2 C some site s and unit w have q_n(C) >= q_n(C_{w perp}), where
       C_{w perp} is the compression to the plane w^perp at s. C_{w perp} is thin, so QC for every n gives the endpoint for
       every n.
     - Exact formula (qc_exact.py, verified to 1e-8 relative):
           Delta_s(w) := q_n(C) - q_n(C_{w perp}) = row(w) + col(w) - (1-t) q(X_w) - 2t Re q(Tr_s C, X_w),
       with row(w) = sum_l q(<w|C|l>) and col(w) = sum_l q(<l|C|w>), both >= 0 by induction.
       - ONB sum: sum_i Delta(w_i) = 2 q_n - (1-t) sum_i q(X_ii).
       - Haar mean: E Delta = [(7+t) q_n - (1-t^2) q(Tr_s C)]/12.
     - Values: random C (n = 2): max Delta ~ 0.53 ||C||^2; (E) counterexample 0.13; bad-set point 0.24. At every qubit zero
       Delta(|2>) = 0, so QC is tight on the whole known zero set.
     - QC is EQUIVALENT in strength to the induction step: at a negative global minimiser q_n(C_{w perp}) >= lambda||C_{w perp}||^2
       > q_n(C), so QC fails there.
     - Critical-point identities (any critical point of R_n on rank two, value lambda, F = q_n - lambda||.||^2):
       - F(C_{w perp}) = F(C_w), where C_w = |w><w| (x) X_w;
       - t Re q(Tr_s C, X_w) = row(w) - lambda rn(w);
       - col(w) - row(w) = lambda (cn(w) - rn(w));
       - F(P_w C) = F(P_{w perp} C) = t Re q(Tr_s C - X_w, X_w).
       Here rn, cn are the squared norms of the w-row and w-column. At a negative minimiser, (n-1)-copy positivity forces
       (1-t) q(X_w) >= |lambda| (||C_{w perp}||^2 - ||X_w||^2) for all s, w, hence sum_i q(X_ii) >= |lambda| ||C||^2/(1-t) in
       every basis.
       The second variation along the compression and row paths is automatically >= 0, so no contradiction from these.
161. (31 Oct, 01:06) Two-geometric-mean (X-shaped) reformulation at any site and direction, and pinching.
     - For a site s, unit w, P = |w><w|, Q = 1 - P, write A = QCQ (= C_{w perp}), D = PCP (= |w><w| (x) X_w),
       B_1 = QCP and B_2 = PCQ. The four blocks are pairwise q-orthogonal except A-D, and q_n(A, D) = -t q_{n-1}(Tr_s A, X_w).
     - The filtered operators C_{a,b} = (Q + aP) C (Q + bP) = A + b B_1 + a B_2 + ab D all have rank <= 2, and
           q_n(C_{a,b}) = q_n(A) + |b|^2 q_n(B_1) + |a|^2 q_n(B_2) + |ab|^2 q_n(D) + 2 Re[ab q_n(A, D)].
     - So positivity on the whole family is EQUIVALENT to
           |q_n(A, D)| <= sqrt(q_n(A) q_n(D)) + sqrt(q_n(B_1) q_n(B_2))      (two geometric means),
       where q_n(A) >= 0 (thin), q_n(D) = (1-t) q(X_w), q_n(B_1) = sum_k q(X_kw) and q_n(B_2) = sum_k q(X_wk) are >= 0 by
       induction.
     - Two-GM at ONE (s, w) gives q_n(C) >= (sqrt q(A) - sqrt q(D))^2 + (sqrt q(B_1) - sqrt q(B_2))^2 >= 0. NPT at n gives
       two-GM at EVERY (s, w). So the induction step is equivalent to two-GM at some (s, w). This is the general form of
       the bosonic 4-block equivalence (item 148).
     - Pinching: q_n(C) = q_n(A + D) + q_n(B_1) + q_n(B_2), so q_n(A + D) >= 0 for some (s, w) also suffices. Numerically it
       holds at all bad-set points (best pinch value 0.08-0.20) and at random C (>= 0.41).
     - Obstacle, as always: q_{n-1} on rank two is a CROSSED sum <u_mu (x) v_nu|W|u_nu (x) v_mu>. Cauchy-Schwarz on the cross
       term produces uncrossed norms, which q-values of rank-two operators do not control.
162. (31 Oct, 01:10) Multi-parameter form; QC adversarial status.
     - f_C(t_1..t_n) = sum_J prod_{j in J}(-t_j) ||Tr_J C||^2 is multi-affine in t. Corners t_s = -1 are separable sites
       (removable as in thin-site removal), so 2-positivity on [-1, 1/2]^n is EQUIVALENT to the equal-parameter endpoint.
     - Numerics, n = 3, all corner/grid parameter triples from {0.5, 0.45, 0.3, 0, -0.5, -1}: min over rank two equals
           (1 - 2 t_max) prod_{s != argmax} (1 - max(t_s, 0))
       in every case; for example (0.45, 0.45, 0.45) gives 0.03025 and (-1, 0.45, 0.45) gives 0.055. This is the multi-parameter
       sharp curve, attained by putting the rank-two factor at the site with the largest t_s.
     - The product-Werner cone conv{(x)_s q_{t_s}} is closed under (x) q_t, but proving it is the same as NPT. The two-pair
       activator of item 159 lies OUTSIDE it (its sector-weight matrix is not in K (x) K, K = cone{(1,0), (1,3)}), so there is
       no contradiction with NPT.
     - QC adversarial (qc_exact.py, Powell over C, 3-20 inner starts):
       - n = 2: verified max Delta = +0.077, +0.0062, +0.018 (q_2 = 0.16, 0.021, 0.044), driven towards zeros where QC is
         tight;
       - n = 3: +0.228. No violation.
163. (31 Oct, 01:11) Canonical compression rule (CQC). At each site s take w_s = the eigenvector of
     M_s = Tr_rest(C C^dag + C^dag C) with the smallest eigenvalue (least combined row + column weight), and ask for
     max_s Delta_s(w_s) >= 0.
     - CQC would give QC, hence the endpoint for every n by induction with thin-site removal. A canonical w makes a proof
       far more plausible than an optimum over w.
     - Values (cqc.py):
       - random n = 2 (200): min +0.083; random n = 3 (40): min +0.239;
       - (E) counterexample: +0.132 (equal to the optimum); bad-set point: +0.102;
       - adversarial QC points near zeros: +0.005, +0.014.
     - At every qubit zero M_s has the zero eigenvector |2>, and Delta = 0. Tight.
     - (The dead "range-marginal z" route used Tr_rest(C C^dag) only, and a different difference form.)
     - Adversarial runs launched: cqc_adv_n2.log (12 starts), cqc_adv_n3.log (6 starts).
     - (01:12) CQC is DEAD: adversarial n = 2 points with CQC value -0.104 (q_2 = 0.289; the optimal-w QC value there is
       +0.283), -0.050, -0.040, -0.026, -0.023, -0.0017. At the first one the combined marginal has two nearly degenerate
       small eigenvalues (0.203, 0.212 ||C||^2), so the canonical w is not the right direction. QC with the OPTIMAL w
       still holds everywhere tested.

164. (31 Oct, 01:15-01:55) QC status and two failed refinements. Code: allcopy/bosonic/qc_grad.py, allcopy/qc2/.
     - **QC survives gradient (Danskin) adversaries at n = 3 (9 starts) and n = 4 (4 starts).** Max Delta/||C||^2 is
       always > 0. The adversary is driven to near-zeros, where Delta ~ q_n -> 0+ (e.g. n = 4: Delta 4.0e-10 at
       q 4.0e-10). The ratio Delta/q_n can be small (0.007 at n = 3, 0.03 at n = 4), so the margin is relative, not
       uniform. Exact-formula runs (qc_exact): n = 2 six adversarial C, Delta >= +6e-3; n = 3 three, Delta >= 0.19.
     - **Trace identity.** Delta_s(w) = w^H M_s w - (1-t) q_{n-1}(X_w) on unit w, and Tr M_s = 2 q_n(C) at every site.
     - **Top-eigenvector rule FAILS** (qc_rules.py): w = top eigenvector of M_s gives Delta = -0.097 ||C||^2 on an
       adversarial n = 2 operator where max Delta = +0.006. The quartic term decides the optimal w; no simple
       canonical rule found (CQC dead earlier).
     - **Pinched Cauchy-Schwarz FAILS badly** (pinched_cs.py): |q(A,D)|^2 <= q(A) q(D) (A = C_{w perp}, D = w-block)
       is violated by factors ~1e9 (q(A) or q(X_w) -> 0 with the cross term alive). The off-diagonal term
       sqrt(q(B1) q(B2)) in the two-GM inequality is essential. The two-GM ratio itself saturates at 1.00000 on
       adversarial n = 2 operators with q_2 ~ 0.3-0.7 (some filter (Q + aP) C (Q + bP) reaches a zero), as it must.
     - **Why black-box contraction arguments stop at t = 1/3.** Any U(3)-invariant average of rank-one contractions at
       a site gives E q_{n-1}(<u|C|v>) = a S + b q(Tr_s C) with b/a in [-1/3, 1] (u = v: 1; u perp v: -1/3), where
       q_n = S - t q(Tr_s C). So invariant averages certify exactly t <= 1/3 (the PPT range). Reaching t = 1/2 needs
       C-dependent contractions or compressions. Haar-averaged compression identity:
       E_w q_n(C_{w perp}) = [(5 - t) q_n + (1 - t^2) q_{n-1}(Tr_s C)] / 12.

165. (31 Oct, 01:55-02:20) LARGE-n search with translation-invariant MPS (allcopy/mps/).
     - Ansatz: y_a = l_a^T A^{x_1}...A^{x_n} r_a, z_a likewise (B, m_a, rp_a), C = sum_a |y_a><z_a| (rank <= 2).
       q_n = sum_{ab} <y_a z_b|W^{(x)n}|y_b z_a> = L^T T^n R with a D^4 x D^4 transfer matrix (mps_q.py; checked
       against dense q_n for D <= 3, n <= 4 to 1e-6 relative). Objective 2^n q_n/||C||^2 (gauge invariant; a first
       version normalised by sum_{ab} <y_a z_b|W|y_a z_b>, which is NOT gauge invariant, and the optimiser gamed it;
       discarded).
     - Runs: D = 2 (24 starts), D = 3 (16), D = 4 (8); soft-min over n in {3..9, 12, 13, 16, 17, 24, 25, 32, 33}.
       No negative value. Apparent negatives (-1.9e-9 at n = 32, D = 2; -2.5e-7 at n = 33, D = 3) are float noise
       amplified by 2^n: at 60 digits (verify_mp.py) they are +1.6e-11 and +3.3e-9.
     - **Transfer-channel structure.** T(X) = (A^ (x) B^)(X (x) W)(A^ (x) B^)^* is a CP map on bond operators: a local
       filtering of X (x) rho_W. So q_n ~ mu^n <w_L|X*^G|w_L> <w_R|Y*^G|w_R> with X*, Y* the right/left Perron
       eigen-operators (PSD) and w_L, w_R Schmidt-rank-<=2 boundary vectors. CORRECTION (02:40): in general
       q_n = sum_{ab} <L_ab|T^n|R_ab> couples the left and right boundary labels. The product formula holds when
       the right boundary does not depend on a (r_a = r, r'_a = r'). Then q_n ~ mu^n <w_L|X*^G|w_L> <Y*, |r r'><r r'|>,
       and the second factor is >= 0. The criterion below is for that sub-case. Consequence: EP for all n forces every
       Perron eigen-operator X* = lim LF(X (x) rho_W) to be 2-undistillable (for D = 2: PPT). Conversely an NPT
       Perron operator at D = 2 would give counterexamples for every large n.
     - perron_search.py (D = 2, 6 starts, maximise NPT-ness of X*, Y*): min PT eigenvalue -> +1e-12 (driven to the
       PPT boundary, never below). Consistent with EP; no counterexample in this class.
     - Equivalent formulation recorded: EP for all n <=> the smallest set containing product states and closed under
       sigma -> LF(sigma (x) rho_W) (LF = any local filtering) consists of 2-undistillable states. The PPT activator
       (Tiles) and the activating two-pair multi-Werner state are outside that set; the latter has a conditional
       Werner parameter beyond 1/2 (anti/sym ratio 7.1 > 3 given pair 2 antisymmetric).

166. (31 Oct, 02:00-02:35) Two-pair multi-Werner activation map (allcopy/bosonic/actmap*.py, actwit.py,
     inspect_wit.py). States sigma_c = sum_S c_S Pi_S (Pi_S = products of unnormalised sym/anti projectors on two qutrit
     pairs), symmetric slice c = (1, x, x, y). Product cone K (x) K on the slice: y <= 3x and y >= 6x - 9.
     - 1-copy 2-undistillable region: x <= 3 and y_lo(x) <= y <= 3 + 2x. The upper edge comes from the zeros
       P (x) |a><b| with a perp b. (1,3,3,0) is distillable (m2 = -0.42) although every conditional ratio is <= 3.
     - **Exact activation witness** (saved actwit_2.0_7.0.npy). It is a rank-2 C on (pair 1, pair 2, Werner pair).
       - Singular values: 1/sqrt2, 1/sqrt2.
       - Thin at pair 2: local spectrum (0, 1/2, 1/2).
       - Maximally operator-entangled across (pair 1)|(pair 2, W) and (pair 1, pair 2)|(W): flat operator-Schmidt
         values 1/3.
       - Sector values r_S = (Q_{Pi_S} (x) q_1)(C)/||C||^2 = (ss, sa, as, aa) = (1/2, -1/6, 3/4, -1/4).
       - So R(c) = c_ss/2 - c_sa/6 + 3c_as/4 - c_aa/4. On the slice, R = 1/2 + 7x/12 - y/4.
       - R(1,3,3,9) = 0, so it is an exact three-copy endpoint zero, thick at two sites and thin at one.
     - Consequences on the slice:
       - Activation holds whenever y > 2 + 7x/3, for example (1, 4.5), (2, 6.7), (2.25, 7.5), (2.75, 8.5). Several of
         these were missed by random-start searches; the witness confirms them. On x = 2 the threshold is y = 20/3,
         as the other AI predicted.
       - Along the upper edge y = 3 + 2x the activation value is exactly -(3 - x)/12.
       - The witness line y = 2 + 7x/3 passes through the Werner point (3,9) with slope 7/3. The product-cone edge
         y = 3x has slope 3 there, so a wedge outside K (x) K remains unactivated by this witness.
       - Whether more Werner copies shrink the wedge to K (x) K is open. Two-copy tests at (1,4), (3,3), (2,0) found
         nothing (6 starts, unreliable).

167. (31 Oct, 02:35-02:53) Canonical compression direction "min-block" (MB), and a push.
     - MB rule: at each copy s, w_s = argmin_{|w|=1} ||<w|_s C|w>_s||_2^2 (smallest diagonal block, HS norm).
       Conjecture QC-MB: max_s Delta_s(w_s) >= 0.
       - Holds on all stored adversarial QC operators (n = 2, 3) and on random C.
       - Adversarial (Powell) runs on F = max_s Delta_s(w_s)/||C||^2 drive F -> 0+ only by collapsing C to thin
         (local spectra ~ (0, 2e-4, 1)), where Delta = 0 legitimately. Thickness-constrained runs (mb_thick.py,
         tau0 = 0.05, 0.15) launched 02:50.
     - **Empirical lemma L1** (mb_parts.py, n = 2). At the MB direction, cross := Re q(T'_w, X_w) <= off(w), where
       T'_w = Tr_s C - X_w and off(w) = sum_{l perp w} [q(X_wl) + q(X_lw)]. This gives Delta >= q(X_w)/2 >= 0.
       - cross/off is 0.01-0.13 on random C and rises to 0.99-1.000 near zeros.
       - Per-direction form: L1_l <=> <u - v| F_Q (x) W' |u - v> >= 0 for the Schmidt-rank-2 vector
         u - v = Y_l (x) Z_w - Y_w (x) Z_l (block columns of C = YZ^*).
       - Near the zero family P (x) |a><b| the qubit index collapses and L1 is exactly Cauchy-Schwarz for W' >= 0 (the
         Proposition 4 mechanism).
       - Compared with thin compression to span{l, w}, L1 drops the diagonal terms (q(X_ll) + q(X_ww))/2. It is
         stronger, and NOT implied by EP_{n-1}.
     - PUSHED compression-notes/ to werner-npt-research (d04354a, 02:55). Contents:
       - Prop 1: exact QC formula and trace identity;
       - Conjecture QC with evidence (n = 4: 22 gradient runs);
       - two failed canonical rules;
       - Prop 2: invariant averages certify only t <= 1/d;
       - Prop 3: projector monogamy identity, every n;
       - Prop 4: TI-MPS transfer channel, plus the Perron corollary and the n <= 33 search;
       - Prop 5: activation witness |Phi><Phi| (x) P.
       All checks are exact or numerical as labelled.

168. (31 Oct, 02:53-02:57) The flow derivative and an exact local reformulation of EP_n.
     - For the shrink family C_u = (Q + sqrt(u) P) C (Q + sqrt(u) P) (P = |w><w| at copy s),
       d/du q_n(C_u) at u = 1 equals w^* M_s w. This is exactly the quadratic part of Delta, i.e.
       Delta_s(w) + (1-t) q_{n-1}(X_w). Recall Tr M_s = 2 q_n(C).
     - **Proposition (FC equivalence).** Assume EP_{n-1}. Then EP_n FAILS iff some rank-2 C has M_s(C) negative
       definite at EVERY copy s.
       - (<=) is trivial: Tr M_s = 2 q_n < 0.
       - (=>) Take C* minimising q_n/||.||^2 with value lambda < 0. For each (s, w), u -> F(C*_u) = q - lambda ||.||^2
         is >= 0 with an interior zero at u = 1. So w^* M_s w = lambda (||B1||^2 + ||B2||^2 + 2||X_w||^2) <= 0, with
         equality only when C* is thin at s along w.
       - Thin at any copy is impossible (thin-copy removal + EP_{n-1} would give q >= 0). Hence M_s(C*) < 0 at
         every copy.
     - So a counterexample needs t(L_s + L_s^*) > R_s + K_s (strict, 3x3) at every copy. Here R_s, K_s >= 0 are the
       q_{n-1}-Gram matrices of the rows and columns of the block matrix [X_ij], and L_s[i,j] = q_{n-1}(Tr_s C, X_ij).
     - Equivalent proof target: find PSD weights G_s(C), not all zero, with sum_s Tr(M_s G_s) >= 0 provable for every
       rank-2 C. G_s = I gives 2 n q_n (circular). Tr(M_s G) = sum_k g_k [row(w_k) + col(w_k)]
       - 2t Re q(Tr_s C, Tr_s[(G (x) I) C]).
     - **Decomposability is dead at n = 1.** If F_Q (x) W were PSD + PSD^Gamma, no PPT state could activate rho_W. But
       the Tiles state does (item 159). So the endpoint witness is non-decomposable already at one copy, and any
       proof must cope with PPT-type obstructions.
     - (03:05) The per-direction form of L1 is FALSE (mb_perl.py): at the MB direction, min over unit l perp w of
       q(X_lw) + q(X_wl) - Re q(X_ll, X_ww) reaches -0.047 ||C||^2. Only the trace over w^perp (L1 proper) holds in the
       tests. So L1 is an averaged statement over the plane w^perp.
     - (03:10) n = 3 check of L1 at the MB direction (mb_parts_n3.log). L1 fails at SOME copies: qcg_n3_s11_6
       copy 2 has cross/off = 2.80 and Delta_MB = -7.6e-7, with q_3 = 1.0e-6. The other copies there give +2.4e-7 and
       +3.5e-7, so QC-MB as a maximum over copies survives. Near-zero operators show cross/off = 1.000 with
       Delta ~ -2e-9 at one copy (argmin accuracy?).
       => "MB at every copy" is false. QC-MB (best copy) is still alive, and L1 is not a per-copy lemma.

169. (31 Oct, 03:00-03:09) A Schur-product class, and overnight runs.
     - **GHZ-of-blocks class (small, proved).** Partition the copies into blocks S_1, ..., S_m and let
       C = sum_{a=1,2} (x)_j |alpha_a^(j)><beta_a^(j)| (rank-one factors on each block).
       - Then q_n(C) = 1^T (Hadamard product over j of N^(j)) 1, where N^(j) is the 2x2 Gram matrix of q_{|S_j|} on
         the two rank-one factors.
       - Each N^(j) is PSD by EP_{|S_j|}, since every element of their span has rank <= 2. By the Schur product
         theorem, q_n(C) >= 0.
       - Unconditional for blocks of size <= 2 (EP_2 known), for every n; with blocks <= 3 given EP_3.
       - The operators are thick at every copy when the alpha's and beta's are entangled within blocks.
       - Different from Tomar T2's GHZ-backbone classes and from BGH Thm 8.3 (products). PRIORITY NOT CHECKED.
     - QC under a thickness constraint (qc_thick_grad.py, n = 2, tau0 = 0.05): max Delta/||C||^2 ~ +0.024 at
       q ~ 0.05, so Delta/q ~ 0.5 for thick operators. A healthy margin so far.
     - Large-n MPS: site-dependent tensors at n = 12, 16, 24 and TI-MPS at local dimension d = 4, 5 (D = 2). No
       negative values.

170. (31 Oct, 03:09-03:17) Pushed generalised Prop 6, and a separability question.
     - PUSHED 39e4f8a (Schur block-product class) and c575c2b (generalisation). If the range (or co-range) of C lies in
       (x)_j V_j, with V_j a plane in a block of <= 2 copies (entangled allowed), then q_n >= 0 for EVERY rank.
       Proof: EP_2 <=> one-sided plane compressions of rho^{(x)2} are PPT; PPT is closed under tensor products.
     - **Block-thin removal question.** Is sigma_V = (V^* (x) I) rho^{(x)2} (V (x) I) (2 x 9, PPT) SEPARABLE for every
       plane V in two copies?
       - If yes, operators whose range at some two-copy block lies in a plane reduce from n to n - 2 copies, as thin
         single copies do from n to n - 1.
       - Evidence (blocksep.py, blocksep_adv.py):
         - random planes: rank 18, PT margin ~ 0.01, PPT symmetric extensions on the qubit side up to k = 4;
         - planes minimising the PT eigenvalue converge INTO products of qubit planes (third local singular value
           -> 0 on both copies, matching Tomar T2's two-copy equality cases), where separability is automatic;
         - a near-boundary entangled plane (ratios 1e-3, PT eigenvalue 1e-7) still extends to k = 4.
       - Conjecture: all one-sided plane compressions of rho_W(1/2)^{(x)2} are separable. Not proved; a 2 x 9 PPT
         state of rank 18 need not be separable in general.

171. (31 Oct, 03:18-03:56) Overnight runs closed; one-sided and oblique compressions; a signature lemma; dead ends.
     - **Overnight runs: all positive, none negative.**
       - Non-TI MPS: D3 n12 (+3.4e-8), D3 n16 (+1.0e-12), D4 n12 (+2.0e-8).
       - Local dimension 4/5 TI-MPS (L4/L5, D3): smallest r_n +7.4e-10 and +3.1e-13 (n = 3).
       - QC-thick at n = 3 (tau0 = 0.05 and 0.12): max Delta/||C||^2 = +0.016 to +0.058 with Delta/q ~ 0.4-0.5.
       - Bosonic sector n = 20: smallest 2^n q/||C||^2 = +0.753.
       - 5-copy QC run (qc_grad n = 5): first start max Delta = +3.7e-5 at q = +5.1e-4, second +1.3e-10 at
         q = +1.3e-10 (driven to a zero).
     - **One-sided removal is not new.** Tomar T2 Lemma 6.1 removes copy i whenever nu_i = Tr(P_i Q_i) <= 2 (P_i, Q_i
       the local supports of range and co-range), which includes "range thin at copy i" with arbitrary co-range.
     - **One-sided / oblique QC (qc2/oqc.py, oqc_rules.py).** Q_s(G) = q_n(G_s C) = vec(G)^H K_s vec(G) with
       K_s = I (x) R_s - t Gr^sw (formula checked to 1e-8). One-sided orthogonal steps I - ww^* and oblique steps
       I - u v^* (v^* u = 1) are positive on every stored adversarial operator. On qc_adversarial_n3 (q = 1.7e-3) the
       orthogonal one-sided gain is only 3.8e-6 and the two-sided QC gain 1.7e-5 (0.010 q), but the oblique gain is
       6.4e-4 (0.39 q). Canonical choices (eigen-
       idempotent of the gradient matrix M_s, top eigenvector of Herm M_s) FAIL (-0.105 at n = 2, -0.072 at n = 3).
       No canonical mechanism, as for two-sided QC.
     - **Signature lemma (proved, short).** Assume EP_{n-1}. For every rank-2 C and copy s the Hermitian form
       G -> q_n(G_s C) on M_3 has AT MOST ONE negative eigenvalue.
       Proof: for singular G, G_s C has range at copy s in a plane, so q_n(G_s C) >= 0 (Tomar Lemma 6.1). A 2-dim
       negative subspace would contain a nonzero singular matrix (det restricted to a 2-dim complex subspace is a binary
       cubic, which has a nontrivial zero).
       - Consequence at a first zero (t* < 1/2, Tomar Sec. 6): K_s(C*) >= 0 with kernel EXACTLY C I at every copy (a
         2-dim kernel would contain a singular G with G_s C* a zero, impossible by the strict margin of EP_{n-1}(t*) and
         thickness). For a counterexample C, I lies in a complex-hyperbolic ball inside PGL(3) at every copy.
       - It does NOT close the problem: abstract forms with these properties exist with Q(I) < 0 (e.g.
         h(X) = ||X||^2 - t|Tr X|^2 on M_9 restricted to products G1 (x) G2, t in (1/9, 1/6]).
     - **Purity LP (monog/purity_lp.py).** PSD rank-2 case written in purities of the purification on R + n copies;
       constraints: complement symmetry, rank bounds, all Rains shadow inequalities. LP minimum 0 for n = 1, 2 but
       -0.75 at n = 3, -0.375 at n = 4, ... (same with P(R) = 1/2). Shadow-type constraints are far too weak.
     - **D = 2 MPS filters are just nested thin removal.** With a common right boundary, a bond-2 range MPS is thin at
       the last copy, and contraction keeps the form, so iterated one-sided removal covers it (any co-range bond
       dimension). This explains why D = 2 searches only reach 0+. Not new.

172. (31 Oct, 04:10-04:43) Pushed the signature lemma; three-copy separability; small reformulations.
     - **PUSHED f249b24**: compression-notes Sec. 7 (at most one negative filter direction; first-zero kernel = C I;
       bound attained on the activation example, check_signature.py).
     - **Pencil form of the signature lemma.** At copy s, q_n(G_s C) = A(G) - t_s B(G) with A = I (x) R_rows >= 0 and
       B(G) = q_{n-1}(Tr_s(G_s C)). Given EP_{n-1}, the SECOND generalised eigenvalue of (B, A) is <= 2 for every C;
       EP_n is exactly "the TOP one is <= 2". A counterexample has a simple top eigenvalue with invertible eigenvector,
       and after filtering by it, I itself is the top eigenvector: q_{n-1}(T, X_qp) = mu Sum_j q_{n-1}(X_pj, X_qj) with
       mu > 2. In the one-copy toy model (q_{n-1} = |.|^2) this forces C to be a multiple of a projector, so mu = rank
       <= 2. With n copies, expanding in a q-orthonormal basis gives only mu <= 3 (the PPT-type bound), so it does not close.
     - **Minimiser form.** At a negative minimiser (value lambda < 0), at every copy:
       R_s - (1/2) L_s^T = lambda rho_s, i.e. L_s = [q_{n-1}(Tr_s C, X_qp)] is Hermitian positive definite.
     - **Bosonic sector, coherent form (hadamard/coherent_check.py, exact).** For C = sum_k c_k (alpha_k beta_k^*)^{(x)n},
       q_n(C) = c^* G^{o n} c with G_kl = q_1(X_k, X_l) (Hadamard power of a Lorentzian Gram matrix). Two coherent terms
       are always fine (Cauchy-Schwarz on a rank-<=2 span); general rank-two bosonic C needs more terms and G is
       indefinite. No proof.
     - **Three-copy block separability (allcopy/blocksep/blocksep3.py).** sigma_V = one-sided plane compression of
       rho^{(x)3} (2 x 27). Random planes: PPT symmetric extensions exist at k = 2, 3. Planes minimising the PT eigenvalue
       drift towards qubit-supported planes (three starts: local ratios 0.005-0.02 at every copy, PT eigenvalue
       1e-6 to 5e-6), where separability is automatic. Two of them extend at k = 2 and k = 3 (one k = 3 solve is
       "optimal_inaccurate"); the third (finished ~05:30) extends at k = 2 ("optimal_inaccurate") and k = 3. Same picture
       as two copies.
       - Conjecture SEP_k: every one-sided plane compression of rho_W(1/2)^{(x)k} is separable. SEP is stronger than
         EP and has block removal built in: if V is thin on a block S, SEP_|S| and SEP_{n-|S|} give sigma_V separable.
         No inductive mechanism for thick V found.
       - A coherent-POVM measure-and-prepare proof of SEP_2 fails (a negative eigenvalue -1/4 already at V = span{|00>, |11>},
         where SEP holds), so any proof needs plane-dependent measurements.
     - (04:53-04:56) **Explicit decompositions and a false lead.**
       - sepdecomp.py: a random two-copy sigma_V decomposes EXACTLY (residual 3e-15) as sum_m |f_m><f_m| (x) R_m over a
         60-point grid of qubit directions with all R_m of full rank, so it sits deep inside the separable set; the
         product-type plane span{|00>, |11>} also decomposes (residual 1e-9).
       - normalB.py / normalB2.py: KCKL route (2 x N state is separable if, in some basis of the qubit, the filtered
         off-diagonal block A^{-1/2} B A^{-1/2} is normal). An apparent success (non-normality 1e-15 at k = 1, 2) was an
         ARTIFACT: the optimiser drives the basis to degeneracy (w1 ~ w0, B ~ A). With cond(G) <= 3 the best
         non-normality is 0.02-0.03 (k = 2) and 0.12 (k = 1, where separability is known), always at the cap. Dead end.

173. (31 Oct, 05:00-05:08) Adjugate-averaged QC: a canonical candidate, refuted.
     - Candidate (qc2/qc_adjavg.py): A_s(C) = sum_k a_k Delta_s(e_k) / sum_k a_k, with e_k the eigenvectors of the local
       marginal rho_s = Tr_{s^c}(CC^* + C^*C) and a_k = prod_{j != k} lambda_j (adjugate weights; at a thin copy all
       weight sits on the kernel, where Delta = 0). Positive at every copy on random operators and on all stored
       adversaries, including the operators where the top-eigenvector rule (-0.0077) and the least-weight rule (-0.104)
       fail.
     - Adversaries (qc_adjavg_adv.py, qc_adjavg_max.py): the per-copy form fails (A_0 = -0.074 at q = 0.35, with copy 1
       thin), and so does the best-copy form: max_s A_s = -0.0207 at q/||C||^2 = 0.250, thickness 0.008 at both copies
       (adjmax_adv_n2_s21_*.npy). Independent check: Delta at the eigenvectors (bottom, middle, top) = (-0.039, +0.064,
       +0.246); the best Delta over all w is +0.246, at the TOP eigenvector. So the good direction moves between the
       kernel (thin operators) and the top eigenvector; no fixed eigen-weighting works. Dead end.

174. (31 Oct, 05:09-05:14) Error-correcting codes are far from the boundary (exact).
     - For a perfect qutrit code [[n, 1, d]]_3 with n = 2d - 1 and C = V x V^* (x in End(code)):
       ||Tr_L C||^2 = 3^{-|L|} ||x||^2 when |L| < d (erasable), and 3^{-(n-|L|)} |Tr x|^2 when n - |L| < d.
       So q_n(1/2, C) = A_n ||x||^2 + B_n |Tr x|^2 with A_n = sum_{l<d} C(n,l)(-1/6)^l and
       B_n = sum_{l>=d} C(n,l)(-1/2)^l 3^{l-n} (codes/perfect_code_form.py, exact rationals).
     - A_n + 2 B_n > 0 for every odd n <= 39, and the effective parameter t_eff = -B_n/A_n alternates in sign and tends
       to 0 (0.148, 0.103, 0.080, ..., 0.030 at n = 5, 9, 13, ..., 37): code spaces behave like a one-copy Werner form
       far inside the PPT region.
     - Checked on the actual cyclic five-qutrit code (generators shifts of X Z Z^dag X^dag I; codes/five_qutrit_code.py):
       code dimension 3, 1- and 2-site marginals maximally mixed (2e-16), dense q_5 = (4/9)||x||^2 - (19/288)|Tr x|^2 to
       10 digits, so q_5 >= (5/16)||C||^2 on rank-2 code operators (thick at every copy).
     - Perfect qutrit codes exist only for small n, so this is a structured family, not a theorem for all n. It supports
       the picture that the only zeros are thin.

175. (31 Oct, 05:18-05:27) One-sided code compression is PPT (pushed); purity LP dead; random planes concentrate.
     - **PUSHED 224aa13**: the one-sided compression of rho^{(x)5} to the five-qutrit code space has PT spectrum in
       [71/288, 4/9] (10 digits), so q_5 >= (71/288)||C||^2 for every C with range in the code (any co-range, any rank).
       With Section 6 this gives every-rank block classes whose factors are 3-dimensional (code spaces on 5-copy blocks).
       A random 3-dim subspace of five copies also gave a positive minimum (0.243).
     - Purity LP + local-dimension ratio bounds (monog/purity_lp2.py): optimum unchanged (-0.75 at n = 3 ...). Dead.
     - **Random planes concentrate (codes/random_plane_margin.py).** Smallest PT eigenvalue of the one-sided compression
       of rho^{(x)n} to a Haar-random plane, divided by its mean (5/6)^n: 0.17 (n=2), 0.40, 0.57, 0.67, 0.76, 0.83 (n=7),
       3 samples each. Typical planes become relatively SAFER with n; the danger is only in structured (near-thin)
       planes. Heuristic: the error terms scale like (2/3)^{n/2} = 0.816^n against the mean 0.833^n.
       Next: a quantitative ("approximately perfect") version of Proposition 8 for the plane class.

176. (31 Oct, 05:27-05:45) Approximate codes (too loose), good-u planes (dead), and an invariant-cone lead.
     - Approximately perfect planes (allcopy/codes/approx_perfect.py): rigorous bound
       q_n(V x V^*) >= [A_n + 2 min(B_n,0) - E(V)] ||x||^2 with E(V) = sum_S w_S eta_S^2 (linear defect terms cancel
       exactly since Tr Delta = 0). Valid in dense checks, but E(V) > A_n + 2B_n for random planes at every n = 3..9.
       Too loose to be useful.
     - Good-u mechanism (Wu-Zou switched Schur sandwich, tensor-stable sufficient condition; allcopy/goodu/bad_planes.py):
       the plane span{W01, W02} (W states with the excitation in level 1 or 2) has EVERY vector bad
       (lambda = 1.11772 > 1 throughout; all its vectors are local-unitary images of W01). So "every plane contains a
       good vector" is false at n = 3, although EP_3 holds there. Dead as a proof route.
     - **Invariant-cone lead (bond-dimension-3 MPS filters).** Key lemma (KL1): every 3 x 3 local filtering of
       rho^{(x)2} lies in K = cone{separable, (a(x)b) rho (a(x)b)^*}. Since LF(Sep (x) rho) is in K, KL1 makes K invariant
       under one more Werner copy, so EP holds for EVERY n on all filters of bond dimension 3 (site-dependent tensors).
       - Test (allcopy/cone3/negativity_ratio.py): elements of K have lambda_min(Y^G)/Tr Y >= r1 = -1/15 (attained by rho).
         Two-copy filterings reach r2 = -1/15 exactly, never below. No contradiction; not a proof.
       - Scale-k version (KLk): every 3^k x 3^k filtering of rho^{(x)(k+1)} lies in cone{Sep, LF(rho^{(x)k})}. KLk for all
         k implies EP for all n by induction, but KL_{n-1} is as hard as EP_n.
     - (05:47-05:51) KL1 decomposition tests (allcopy/cone3/decompose_kl1.py, decompose_structured.py, adv_kl1.py):
       least-squares fits Y = sum_j LF_j(rho) + sum_k products reach residual ~1-4e-4 for random two-copy filterings,
       structured filters (Lambda^2 (x) Lambda^2, diag, sym, mixed: all PPT) and PT-adversarial filters; in-K control
       5.8e-4, out-of-K control (antisymmetric state) 0.246. So KL1 is consistent with all tests.
       - Pushing the 2nd/3rd PT eigenvalue negative fails (optimum 0), but this is forced: a 3 x 3 operator that is
         nonnegative on Schmidt-rank-2 vectors has at most (3-2)^2 = 1 negative eigenvalue, so it follows from EP_2.
       - K is a proper subcone of the 2-undistillable cone: the Tiles UPB state is 2-undistillable but not in K (else
         Tiles (x) rho would be undistillable, contradicting activation).
       - Two-copy filterings = one-copy filterings of rho by Schmidt-rank-<=3 Kraus operators (the second copy acts as an
         entangled resource), which is why KL1 is not immediate. Open.
     - (05:52-05:55) KL1 termwise reduction fails (allcopy/cone3/kl1_pair.py). Writing rho = I/2 + P_a on the second copy,
       Y = (1/2) sum_{k,l} LF_{alpha_k, beta_l}(rho) + sum_{i<j} G_ij rho G_ij^*, G_ij Schmidt-rank-2 filters. The "pair
       blocks" Z (coefficient matrix [[1,-1/2],[-1/2,1]] on the two cross terms) are NOT 2-undistillable on their own
       (min over SR-2 of <psi|Z^G|psi> = -0.022, -0.003, -0.008) and not in K (residuals of the same size). Only the
       full sum with the diagonal terms lands in K, so KL1 needs a global argument of two-copy-theorem strength.

177. (31 Oct, 05:58-06:28) KL1 dual test passes; a doubling reduction EP_{2m} <= KL_m + EP_m (proved); KL2 under test.
     - **Decomposable dual of KL1** (allcopy/cone3/kl1_dual.py, kl1_dual_alt.py): min over the cone
       {Q >= 0 : Tr[Q LF(rho^G)] >= 0 for all one-copy filters} of Tr[Q Y^G] is +0.010..+0.021 for random two-copy
       filterings Y (cutting planes converged, final violation <= 1e-6); alternating minimisation over Q AND the filters
       converges to ~+1e-6 (= 0 up to SDP tolerance), never negative. No refutation.
     - **Doubling proposition (proof written out; uses the site-dependent version of Prop 4).** For m >= 1 let
       KL_m: every 3^m x 3^m local filtering of rho^{(x)(m+1)} lies in K_m = cone{separable, (a(x)b) rho^{(x)m} (a(x)b)^*}.
       Then KL_m and EP_m imply q_n >= 0 for EVERY n on all rank-2 C whose range and co-range purifications (qubit R at
       one end) have bond dimension <= 3^m in a common copy order. Every rank-2 C on 2m copies qualifies
       (bond k <= min(2*3^k, 3^{n-k}) <= 3^m), so KL_m + EP_m => EP_{2m}.
       - Proof: transfer channels T_s(X) = LF(X (x) rho) map the cones K(D, D') = cone{Sep, LF_{->D x D'}(rho^{(x)m})}
         (D, D' <= 3^m) into themselves: separable inputs give one-copy filterings (rho is a filtering of rho^{(x)m});
         LF(rho^{(x)m}) inputs give filterings of rho^{(x)(m+1)} into dimension <= 3^m, which factor through 3^m and
         lie in K by KL_m. Start from the scalar 1; every element of K is 2-undistillable by EP_m, so the final
         <omega|X_0^G|omega> >= 0 for the Schmidt-rank-2 omega.
       - Consequences: KL_1 => EP for every n on bond-dimension-3 filters; KL_2 => EP_4 (EP_2 is known), i.e. the open
         four-copy endpoint would follow from a THREE-copy statement.
     - KL2 kill test (cone3/kl2_ratio.py): min lambda_min(Y^G)/Tr Y over 9x9 filterings: two copies -1/15, three copies
       -0.055 found (never below -1/15). No refutation.
     - KL2 decomposition fits (cone3/decompose_kl2*.py, torch L-BFGS): with 6 LF + 10 product terms the three-copy
       filterings leave residual ~1.35e-2 (in-cone single-term control 8e-5, out-of-cone control 0.14) -- unfair, too
       few terms. Calibrated control with 24 LF + 60 products fits to 1.9e-5; three-copy fits with that budget running.

178. (31 Oct, 06:28-07:21) KL2 fits converge with budget; controls discriminate; Tiles and uncompressed rho(x)rho are
     outside; Schmidt-number tests pass.
     - First relaunch of the KL2 fits died with the shell (nohup inside a tool call). Vectorised the fitter
       (allcopy/cone3/decompose_kl2v.py; batched torch, about 30x faster) and reran with run_in_background.
     - Budget scaling (relative residuals; kl2v_scale.log): 24 LF + 60 products: control 1.6e-4, three-copy 1.4-1.7e-3;
       48 + 120: control 1.6e-6, three-copy 1.8e-4 / 1.4e-5; 96 + 240: control 9e-7, three-copy 1.5e-6 / 1.5e-6.
       So the earlier gap was a term-budget artefact.
     - Discrimination at 96 + 240 (kl2adv.log): P_a (x) P (2-distillable) 0.43; Tiles (x) |00><00| (PPT entangled, range
       has no product vectors, so not in K_2 by the range criterion) 0.066. Adversarial three-copy filterings minimising
       lambda_min(Y^G)/Tr Y: PT ratio +0.00001 -> 4.1e-4, PT ratio -0.06595 (at the -1/15 floor) -> 3.7e-4. The floor
       forces any decomposition to use only extreme (single-copy-like) generators with a common negative direction, so
       slow fits there are expected; not evidence against KL2.
     - Uncompressed (allcopy/cone3/uncompressed_test.py): rho (x) rho as a 9 x 9 operator vs K_1(9,9) =
       cone{(a(x)b) rho (a(x)b)^*, a,b in M_{9x3}}: 0.124 on two restarts, in-cone control 9.5e-7. So the dimension
       bound in KL_m is essential (if rho(x)rho were in K_1(9,9), EP_1 would give every n).
     - Schmidt-number tests (sn_test.py, sn_reduction_test.py). K_m has SN <= SN(rho)^m. Fidelity with Phi_D is blind
       here (max ratio 1/3 = separable value, even for one copy: Werner entanglement is not isotropic). The 2-reduction
       criterion Y <= 2 Y_A (x) I (necessary for SN <= 2, so it holds on all of K_1): two-copy filterings into 3 x 3 give
       min lambda_min(2 Y_A (x) I - Y)/Tr Y = 0, never negative; into 9 x 9 also 0 for k = 2 and k = 3.
     - Repo script publish/werner-npt-research/compression-notes/code/check_cones.py written and run (log in logs/):
       (a) site-dependent transfer identity exact for n <= 5 (bond dims 3, 6, 9, 18); (b) KL1 fits 7e-8..1.1e-7 vs
       in-cone 8e-8, antisymmetric control 0.43; (c) KL2 fits 1.6e-6, 1.8e-6, P_a (x) P control 0.43.

179. (31 Oct, 07:22-07:50) Evidence audit: random targets are separable; NPT targets are the real test.
     - Random 3 x 3 filterings of rho^(x)2 are PPT (lambda_min(Y^G) ~ +0.01) and fit by products alone to 1e-8
       (allcopy/cone3/kl1_sepfit.py), so the earlier random-target KL1 fits tested nothing. Random 9 x 9 filterings of
       rho^(x)3 are PPT near the boundary (+5.5e-4) and fit by 700 products to 1.2e-7 (separable control 6.2e-8;
       kl2_sepfit_700.log): also uninformative for KL2. (Random two-copy 9 x 9 filterings are NPT, ~ -0.01.)
     - KL1 on NPT two-copy filterings (kl1_npt_family.py; Adam path on lambda_min(Y^G), seed 100): PT -0.0022, -0.0101,
       -0.0306, -0.0511: products only 4.5e-3, 2.3e-2, 7.5e-2, 1.3e-1; one filtering of rho 0.12, 0.14, 0.10, 0.054;
       KL1 model (6 + 12) 3.7e-6, 1.2e-8, 1.8e-8, 1.9e-8. The shallow target is ill-conditioned (lambda_min(Y) 3e-3).
       Other seeds stall at the PPT boundary: Adam makes the filter rank-deficient (output on 2 x 3, separable).
     - KL1 primal adversary (kl1_primal_adv.py; maximise the fit residual over filters, envelope gradient): spikes
       <= 1.1e-4; the worst points refit to 4.2e-8 (one NPT, -8e-4) and 1.6e-8 (separable). (A first run had the
       ascent direction conjugated; orphaned python processes from stopped tasks were killed by PID.)
     - One-filtering structure: a generic two-copy 3 x 3 filtering fits as ONE filtering of rho + 9 products (1e-7).
     - Full dual LP adversary (kl1_dual_full.py): the cutting-plane oracle (alternating eigenproblems) misses violations,
       so its witnesses were not in K^*; abandoned in favour of the primal adversary.
     - Negativity concentration (ratio_d3_embed.py): 3 x 3 filterings of 2 and 3 copies started near the one-copy
       embedding: min lambda_min(Y^G)/Tr Y = -1/15 exactly (7 digits). No concentration.
     - KL2 on NPT three-copy 9 x 9 filterings (kl2_npt_family.py, seed 200): PT -0.0031: one filtering of rho^2 0.43,
       products (400) 0.021, KL2 model (96 + 240) 4.8e-5; PT -0.0159: 0.35, 0.099, 7.1e-5. About 50x above in-cone
       controls (~1e-6). Open: slow convergence or a small violation. Budget scaling (kl2_npt_scale.py) and column
       generation (kl2_colgen.py) running.
     - check_cones.py part (b) rewritten to use NPT targets; NOTES Section 9 KL1 evidence rewritten accordingly.

180. (31 Oct, 07:50-08:37) Sharper reduction; fitting calibration; Section 9 PUSHED (5c9db2d).
     - EP_{2m} needs only L_m(2*3^{m-1}) (bond dims of a 2m-copy operator after the middle are <= 2*3^{m-1}); so
       EP_4 <= L_2(6) [every 6 x 6 filtering of rho^(x)3 in K_2]. L_2(6) is implied by KL_2 = L_2(9).
     - KL2 column generation (kl2_colgen.py with keep-best safeguard): NPT target PT -0.0159 went 1.03e-4 -> 3.39e-5
       -> 7.16e-6 -> 6.6, 6.0, 5.6, 5.2, 4.8e-6 (oracle still negative). Refits after adding atoms often diverge;
       reverting + refitting keeps decreasing.
     - Calibration: a single generator of K_2 (6 x 6) fits the 48 + 96 random-start model only to 4.7-7.7e-4 (even
       warm-started), one-term model 6.5e-9..3.6e-7. Superfluous PSD terms cannot shrink (Burer-Monteiro artefact).
       So 1e-5..1e-4 residuals on near-extreme targets mean nothing.
     - 6 x 6 interpolation targets (two-copy generator -> random three-copy filter): NPT only for t < ~0.2;
       t >= 0.25 already PPT and separable. Convex column generation (ccg.py: NNLS on a dictionary + oracle atoms)
       is correct on controls (1-distillable stays ~0.47) but converges too slowly on near-extreme targets
       (1.5e-2 -> 6.9e-3 in 25 rounds); dropped.
     - Canonical aligned subtraction for KL1 (kl1_canonical.py): Y - c (g(x)h) rho (g(x)h)^*, (g(x)conj h) Phi ~ v,
       never becomes PPT for any c: the numerical decompositions use non-aligned filterings. Dead as stated.
     - Pushed 5c9db2d: compression-notes Sec. 9 (Prop. 9 (a) KL_m + EP_m -> every n at bond <= 3^m; (b)
       L_m(2*3^{m-1}) + EP_m -> EP_{2m}), check_cones.py parts (a)-(f) + log, README row and open-problem line.

181. (31 Oct, 08:38-08:41) Indecomposable witnesses vs KL1 (allcopy/cone3/choi_witness_kl1.py).
     - Generalized Choi maps Phi[a,b,c](X) = diag(a x11 + b x22 + c x33, c x11 + a x22 + b x33, b x11 + c x22 + a x33) - X
       (positive iff a >= 1, a+b+c >= 3, 1 <= a <= 2 => bc >= (2-a)^2; indecomposable iff in addition
       bc < ((3-a)/2)^2). (A first run used invalid parameters: block-positivity min -1/3 flagged it.)
     - For Choi's map Phi[2,0,1], Phi[2,1,0], Phi[1.5,1.2,0.3], Phi[1.5,0.3,1.2] and their partial transposes, and the
       reduction map Phi[1,1,1]: m1 = min over a,b of <W, (a(x)b) rho (a(x)b)^*>/Tr = 0 to 1e-15, so all are in K^*
       (on its boundary). Choi's map is not 2-positive (2-positive maps on M_3 are decomposable), so this is not the
       easy inclusion "2-positive => in K^*" (which holds because Psi has a Schmidt-number-2 Choi matrix).
     - Two-copy values m2 = min over alpha, beta of <W, LF(rho^2)>/Tr: also 0 to 1e-15 (or positive for the
       non-tight Phi[1.2, ...]). KL1 survives every indecomposable witness tested.
     - Stabilised dual adversary (kl1_dual_v2.py: many cuts per round, 60-start verification) running.

182. (31 Oct, 08:42-08:54) PPT one-sided compressions to small block subspaces (allcopy/cone3/ppt_subspaces.py).
     sigma_S = (P_S (x) I) rho^{(x)b} (P_S (x) I), S a k-dim subspace of (C^3)^{(x)b}; PT-min normalised by Tr.
     - b = 2, k = 3: 10% of random S PPT (range -1.05e-2 .. +3.0e-3); best found +1.33e-2.
     - b = 2, k = 4: none of 200 random S PPT (<= -5.4e-3); best found -9.4e-5 (boundary ~0).
     - b = 3, k = 3: ALL 200 random S PPT (min +3.6e-4); best +1.06e-2.  b = 3, k = 4: 95% PPT; best +5.0e-3.
     - Not all S: S = C^3 (x) |00> gives rho (x) (positive) -> NPT, an open condition, so NPT subspaces have positive
       measure (small).
     - By Prop. 6 (tensor products of PPT are PPT): ranges inside products of certified 3- or 4-dim subspaces of
       three-copy blocks give q_n >= 0 for every n and every rank. Candidate for a rigorous every-n class with explicit
       certified blocks (needs exact/interval certificates of the PPT margins). Not written up.
     - KL1 dual adversary v2, outer 0: verified-ish W (K^* violation -8.7e-8) has two-copy minimum -2.3e-8: no
       violation beyond tolerance.

183. (31 Oct, 08:54-08:59) Antisymmetric and code blocks: exact, every n; PUSHED fdcad29 (compression-notes Sec. 10).
     - Exact (SymPy) PT spectra of one-sided compressions: Lambda^2(C^3) on two copies {1/4 x8, 3/4 x9, 1 x10};
       qutrit [[3,1,2]] code on three copies {1/2 x56, 3/4 x24, 7/8 x1}. So q_2 >= ||C||^2/4 (range in Lambda),
       q_3 >= ||C||^2/2 (range in Q), any rank, any co-range; with Prop. 6, products over blocks (local-unitary images,
       mixed with planes and the five-qutrit code) give every-n, every-rank classes; margin 4^{-n/2} for all-Lambda.
     - Larger blocks: Lambda + any tested vector, Sym^2: NPT; Q + epsilon (4-dim) PPT, margin 0.041; random 3-dim
       subspaces of three copies all PPT; Sym^3, mixed-symmetry subspaces NPT; C^3 (x) |00> NPT.
     - KL1 dual adversary v2: second round's witness failed the K^* check (-2.4e-2; cutting planes did not converge
       for the moved target), so its two-copy value is meaningless. Stopped. Inconclusive, no violation found.

184. (31 Oct, 09:00-09:16) Pair removal: sigma_Lambda is SEPARABLE (explicit); PUSHED a0ecda0 (Prop. 11).
     - Walled-Brauer expansion: sigma_Lambda^G = 1/2 I + 1/4 (F_{L B1} + F_{L B2}) + 1/8 |eps><eps| (explains the
       spectrum {1, 3/4, 1/4} on Sym^3, Lambda^3 + one mixed, the other mixed), and
       sigma_Lambda = 1/8 [5 I - S + D1 + D2 + D1 S + S D1] = 3/4 I (x) P_anti + 1/2 (I (x) P_sym)(I + D1)(I (x) P_sym).
     - I + D1 is isotropic at fidelity exactly 1/3: I + |Phi'><Phi'| = sum_{k=1}^{12} |u_k><u_k| (x) |conj u_k><conj u_k|
       over four MUBs of C^3 (2-design; partial transpose of sum |u><u|^2 = I + F). So sigma_Lambda is separable,
       explicitly (checked to 4e-16).
     - Removal lemma (like thin-copy removal): range at a pair in (U(x)U')Lambda => EP_{n-2} implies q_n >= 0.
       Unconditional consequences: EP_4 and EP_5 for all such C (thick at every copy possible).
     - Planes inside some (U(x)U')Lambda: separable compressions (answers the Sec. 6 open question for them).
     - sigma_Q: products fit 6.7e-3 (120), 6.1e-4 (200), larger fits running (sigmaQ_sep.py). If separable: triple
       removal EP_n <= EP_{n-3}.

185. (31 Oct, 09:16-09:23) Triple removal and iteration; PUSHED 3513583 (compression-notes Prop. 12).
     - sigma_Q (one-sided compression of rho^3 to the [[3,1,2]]_3 code; 3 x 27) is block diagonal over the 9 syndrome
       sectors (X^a Z^b (x) I (x) I)Q of the second side. Single swaps compress to I/3 (maximally mixed marginals).
       Code sector: I/2 + F/8 = 3/8 I + 1/8 sum_{12 MUB} |uu><uu|. Other sectors: I/2 + Pi/4, Pi a rank-3 projector
       diagonal in MUB_i (x) MUB_j (conjugates of MUBs are MUBs). Explicit separable decomposition, 1.9e-16.
     - Removal: range at a triple in (U(x)U'(x)U'')Q => EP_{n-3} gives q_n >= 0. Unconditional EP_4, EP_5, EP_6 there.
     - Iteration over disjoint blocks (planes / Lambda pairs / Q triples, range or co-range): range in
       S_1 (x) ... (x) S_m (x) (C^3)^{(x)r} => EP_r suffices; r <= 3 unconditional, every n. Free copies may be entangled
       with the blocks.
     - Generic rank-2 C has no removable block (reduced supports are full), so this stays a special class.

186. (31 Oct, 09:24-09:40) Removal by compression (graded); a convention bug found and fixed.
     - General principle: for a block T of b copies, let S_T (S'_T) be the range (co-range) of C at T, i.e. the span of
       (I_T (x) <r|) y_a (resp. z_a); dims <= 2*3^{n-b}. q_n(C) = <psi_C|((P_S (x) P_S') rho^{(x)b} (P_S (x) P_S') (x)
       rho^{(x)(n-b)})^G|psi_C> EXACTLY (checked against dense q_4). If tau_T = (P_S (x) P_S') rho^b (P_S (x) P_S') lies in
       K_k (k = 0: separable), then EP_{n-b+k} implies q_n(C) >= 0. For n = 4, b = 3: dims <= 6, tau_T on 6 x 6.
     - BUG: the first runs (triple_compress.py, triple_sep.py, pair_compress3.py, phi_pair_example.py,
       block_compress5.py) compressed the second side to conj(S'_T) instead of S'_T; the correct operator is P_S (x) P_S'
       (the transpose of P_{conj S'} enters after pulling the projector through the partial transpose). Random-C statistics
       are unaffected in distribution; near-minimiser and Phi-pair results must be redone. Rerunning with the fix.
       Pushed results (Props. 11, 12) are unaffected: one-sided, and Lambda, Q are real subspaces.
     - Earlier (conjugated) numbers, for the record only: n = 4 random best-triple PT-min >= +0.47, near-minimisers best
       triple separable (fit 1e-8); n = 3 pair compressions NPT; n = 5 random >= +0.80.

187. (31 Oct, 09:40-09:59) Corrected compression results; PUSHED 5cc101b (removal by compression, Sec. 9).
     - Corrected (P_S (x) P_S') results: random C at n = 4: all triples PPT, margin 0.45-0.54, separable (fit 3e-9);
       n = 3 pair compressions NPT (random median -0.29; near-minimisers -0.2 .. -0.8); n = 5 random >= 0.8 (from the
       earlier run; random statistics unaffected by the bug).
     - Near-minimisers of q_4 (l26_nearmin.py): #0 (q_4 = 3e-6): triple (0,1,3) PT-min +0.195, separable (8e-9); other
       triples on the PPT boundary (fits 3-5e-4 for K_0, K_1, K_2 alike). #1 (q_4 = 1.2e-4): all triples slightly NPT
       (-0.001 .. -0.025); fits K_0 4e-4 .. 3.4e-3, K_1 ~5-6e-4, K_2 3-5e-4 (K_2 best each time; all at the floor).
     - Phi-pair (y1 = Phi_12 (x) Phi_34, z = y): all triples NPT (-0.75); K_0 0.11, K_1 1.3e-3, K_2 7.3e-4.
     - The earlier "near-minimisers have separable best triples" was an artefact of the conjugation bug (not written up).

188. (31 Oct, 10:00-10:09) Plane compressions; five-qutrit code removal; PUSHED 0551b0c, c4baa9f.
     - Planes V in C^3 (x) C^3 (plane_pair_sep.py): random planes give separable sigma_V (fit 5-7e-9; Horodecki 2x4 PPT
       entangled control 1.2e-2). Planes minimising the PT margin reach 0 and are ALL thin at both copies (local supports
       2-dim), where sigma_V is a local compression of sigma_{V1} (x) sigma_{V2} (2x3 PPT => separable). Added to Sec. 6.
     - Five-qutrit code (five_code_sep.py): one-sided compression (3 x 243) is block diagonal over the 81 syndrome sectors
       (coupling 1e-13); code-sector block = (4/9) I - (19/288) F exactly (= A_5, B_5 of Prop. 8); all blocks PPT with
       margin >= 0.58 and purity Tr M^2/(Tr M)^2 <= 0.1135 < 1/8 => separable (Gurvits-Barnum). So five-copy block
       removal (Prop. 13). GB also gives the [[3,1,2]] blocks (purity 0.116).
     - Note: naive "upper spectral projector" decompositions of the non-code blocks fail (some projectors are NPT,
       antisymmetric-like); the GB ball avoids this.

189. (31 Oct, 10:09-10:12) Self-audit and the [[4,2,2]] block; PUSHED 7e92fe8.
     - Prop. 10 bounds attained exactly: q_2/||C||^2 = 1/4 (range in Lambda) and q_3/||C||^2 = 1/2 (range in Q), both by
       rank-3 operators built from the bottom PT eigenvectors. Normalisations consistent.
     - Plane compressions sigma_V: Gurvits-Barnum after filter normal form fails narrowly (purity 0.061-0.065 > 1/17).
     - Qutrit [[4,2,2]] code (X^4, Z Z^2 Z Z^2; pure, dimension 9): compression PT spectrum [1/3, 43/48] -> product block
       with margin 1/3; 9 syndrome sectors with 9 x 9 blocks of purity 0.0145 > 1/80 (GB undecided). Possible refinement:
       logical-Pauli symmetry makes each block Bell-diagonal in 9 x 9 (not pursued).

190. (31 Oct, 10:15-10:57) [[4,2,2]] block SEPARABLE (exact); general weight formula for stabiliser-code blocks.
     Code: allcopy/code422/ (bell422.py, bell422_exact.py, bell422_lp.py, stabcode_sep.py, check_code_blocks.py).
     - Priority re-check (~10:27, arXiv API, quant-ph, undistillable / bound entangled / Werner): nothing new after
       2610.12454 (Lami). No four-copy or all-copy claims.
     - Symmetry: sigma_Q commutes with L_A(P) (x) L_s(P) for logical Paulis P; so each sector block's PT commutes with
       G(P) = L_A(P) (x) conj(L_s(P)), a commuting family with 81 distinct joint characters -> PT is diagonal in a
       maximally entangled ("Bell") basis (checked: off-diagonal 1e-14, max-ent deviation 1e-13). A first run used too
       few generators for the joint eigenbasis (degenerate) and gave garbage; fixed by using all 729 normaliser elements.
     - Weight formula (proved, Poisson summation): PT eigenvalue at error class E.S is |S|^{-1} sum_{s in S}
       (-1/2)^{b - wt(Es)} (from rho^b = sum_P (5/6)^b (-1/5)^{wt P} P (x) P^dagger). Matches dense spectra of [[3,1,2]]
       (81 eigenvalues) and [[4,2,2]] (729) to 5e-15. [[4,2,2]] weights {1/3, 7/12, 17/24, 5/6, 43/48}.
     - Separable vertices: twirled stabiliser product states = uniform weight 3^{-k} on the 3^k classes of a coset E0 L
       (L maximal isotropic containing S). LP over these (40 L, 360 cosets per sector) feasible in all 9 sectors;
       exact rational solutions (sympy on the LP support) re-checked with Fractions: VALID in every sector.
     - [[b, b-2, 2]] family (X^b, Z^c, c_i != 0): weights depend only on the distribution of the b copies over 9 cells,
       p = (1/9) sum (-1/2)^{N_cell}; min = 1 - b/6 (b <= 9) via (-1/2)^m >= 1 - 3m/2; NPT for every b >= 7.
     - Not tested: [[5,3,2]] (PPT, min 1/6), [[6,4,2]] (min 0), [[5,1,3]] by this LP (already GB-separable). A first
       pure-Python attempt at k = 3 was too slow (Lagrangian enumeration) and was stopped; its orphaned python process
       (PID 48180) was killed by PID.
     - Written up as compression-notes Proposition 14 (a)-(d) + check_code_blocks.py and log; README updated.

191. (31 Oct, 10:58-11:16) [[5,3,2]] block SEPARABLE (exact, margin method); PUSHED d6f2354 (Prop. 14) and 7f08826.
     - Fast tool (allcopy/code422/stab_fast.py): adapted symplectic basis (stabilisers, destabilisers, logical pairs),
       weights by vectorised coset sums, Lagrangians of F_3^{2k} level by level (1120 for k = 3).
     - [[5,1,3]] (81 sectors, k = 1) and [[5,3,2]] (9 sectors, k = 3; weights 1/6, 5/12, 13/24, 2/3, 35/48, 19/24,
       85/96) LP-feasible over stabiliser cosets in every sector.
     - Exact certificates without exact LP (stab_cert.py): LP for p - 10^{-3} 1, round coefficients, exact remainder r,
       isotropic lemma (cosets through one class averaged over all Lagrangians = (1 + d e_i)/(d(d+1)); a nonzero logical
       vector lies in 1/(d+1) of the Lagrangians) => r in the cone iff (d^2 + d) min r >= sum r. VALID in all sectors of
       [[4,2,2]], [[5,3,2]], [[5,1,3]] (99 sectors). Repo: check_code_blocks_margin.py + log (5 minutes).
     - So removable blocks now: plane (1), Lambda (2), [[3,1,2]] (3), [[4,2,2]] (4, dim 9), [[5,3,2]] (5, dim 27),
       five-qutrit (5, dim 3). [[6,4,2]] (min weight 0) untested; [[b,b-2,2]] NPT for b >= 7.

192. (31 Oct, 11:16-11:29) Structured search inside an NPT code block (allcopy/code422/npt_code_search.py): no
     counterexample, positive margin.
     - For b >= 7 the [[b, b-2, 2]] compressions are NPT, so operators with range in the code space are a nontrivial
       slice of EP_b. In logical coordinates q(M) = sum_{u,v} p(E0 + u.X~ + v.Z~) |Tr((X^u Z^v)^dag M)|^2 (Prop. 14(a)),
       M rank two on C^{3^k}. Validated: weights reproduce the coset formula for [[4,2,2]], [[5,3,2]] (multisets);
       FFT Pauli transform matches direct traces (2e-13); Parseval holds.
     - b = 7 ([[7,5,2]], c = (1,1,1,1,1,2,2), d = 243; negative weight -1/6 on 3.7-4.9% of classes per sector):
       Adam, 8 restarts x 1500 iterations per sector, all 9 sectors: minimum of q / sum|Tr|^2 = +0.1137 (several
       sectors converge to the same value; others +0.115, +0.121). So EP_7 holds with margin ~0.11 ||C||^2 on this
       slice (numerical, local search). Codes stay far from the zeros, as at b <= 6.
     - Side observation: for c = (1,...,1) (b = 0 mod 3), the stabiliser group is {Q^{(x)b}} and the coset weight is
       (1/9) sum_Q (-1/2)^{N_Q(E)}: the endpoint weight (-1/2)^{N_I} symmetrised over which Pauli plays the identity.
     - Next: is K_1(3,3) equal to the cone U_1 of one-copy-undistillable 3x3 states? If so, KL_1 follows from EP_2,
       and Prop. 9(a) gives EP for every n at bond dimension <= 3. Test family X_s = I - F_s/(s1^2+s2^2) running
       (cone3/u1_vs_k1.py).

193. (31 Oct, 11:30-11:33) Is K_1(3,3) the cone U_1 of one-copy-undistillable 3x3 states? NO.
     - Theory: U_1^* = PSD + Gamma(SN<=2 states) consists of decomposable witnesses, but the generalised Choi witnesses
       (indecomposable) lie in K_1^* (item 181). So PPT entangled states detected by them are in U_1 but not in K_1.
       Hence K_1 is strictly smaller than U_1; the shortcut "KL_1 from EP_2" fails.
     - Numerics (cone3/u1_vs_k1.py): X_s = I - F_s/(s1^2+s2^2) (psi = sum s_i|ii>, boundary of U_1, NPT for s3 > 0).
       K_1 model (8 filterings + 30 products) residuals: s = (1,1,1) [Werner, one filtering 2.6e-9] 2.0e-4 (extreme-ray
       artefact level), (1,.9,.8) 1.0e-4, (1,.8,.5) 6.4e-5, (1,.6,.3) 1.5e-4, (1,1,.3) 1.5e-4, (1,.3,.1) 1.4e-4, but
       (1,.5,.5) 8.7e-3 (40x worse; degenerate s2 = s3 gives a whole circle of SR-2 boundary directions). Random
       K_1 control 7e-9.
     - Running (cone3/u1_k2_test.py): larger K_1 budgets for (1,.5,.5), and fits by K_2(3) (filterings of rho^2). If
       K_2 fits and K_1 does not, KL_1 would fail.
     - (11:37) Result for s = (1, 1/2, 1/2): K_1 (8+30) 8.70e-3, K_1 (16+60) 8.70e-3 (budget-independent: a genuine
       distance), one filtering of rho^2 3.3e-2, K_2(3) model (4 filterings of rho^2 + 30 products) 8.70e-3. So X_s is
       equally far from K_2(3): no evidence against KL_1 (K_2 inside K_1 is consistent).
     - Why X_s is outside K_1 (zero-circle argument, sketch): X_s^Gamma vanishes on the circle
       phi_u = s0|00> + s1|u u*>, u in span(e1, e2), so every generator in a decomposition must too. Product generators
       must then live on e0 (x) span(e1,e2) or span(e1,e2) (x) e0 (no |ij><ji| entries); filterings need
       a^dag M_u b proportional to a rank-two projector for all u (M_u = s0 E00 + s1 |u><u|), which forces (invertible
       case) a = b ~ diag(s^{-1/2}) up to phases/unitaries, i.e. one operator Y0 = (D (x) D) rho (D (x) D). The |ij><ji|
       entries of X_s and Y0 are not proportional unless s0 = s1. Not written out fully (the Hermiticity/projector
       algebra in the invertible case is only sketched); the numerics agree.

194. (31 Oct, 11:41-11:46) The FGP key estimate does not extend naively to n copies (allcopy/antisym/).
     - FGP (2607.21367) Thm 2.4: ||Pa(A1B1) (x) Pa(A2B2)||_{S(2)} = 1/2 in every d (S(2) = sup over Schmidt rank <= 2).
       Their endpoint proof then uses zeroth/first/second variations of the restricted projection (n = 2 only).
     - n-copy analogue numerically (gradient ascent over SR-2 psi; asym_overlap.py, asym_overlap2.py):
       d = 2: 1/2, 1/4, 1/8, 1/16 for n = 2..5 (= 2^{1-n}, attained by singlet (x) orthogonal products);
       d = 3: n = 2: 1/2, n = 3: 1/3 (exactly, to 8 digits), n = 4: 1/6; d = 4: n = 3: 3/8.
       So for n = 3 the norm looks like (d - 1)/(2d): dimension dependent, tending to 1/2. The d = 3, n = 3 maximiser
       has Schmidt values (1/sqrt2, 1/sqrt2), maximally mixed A1, A2 marginals and a qubit-supported A3 marginal.
     - d = 4 reformulation (side note): at t = 1/2, L = id - 2 D (D = complete depolarisation) is a reflection, so
       EP_n(d = 4) <=> for rank-2 C on (C^4)^{(x)n}, the part of C with an odd number of identity factors carries at most
       half of ||C||^2 (FGP's P_- at n = 2). For d = 3 the weights (-1/2)^k are not +-1.
     - K_1 test closed: s = (1, .7, .7) also 8.38e-3 from both K_1 and K_2(3) (degenerate s2 = s3 again).

195. (31 Oct, 11:47-11:51) Qubit-supported zeros are locally stable in the full qutrit space (allcopy/antisym/).
     - zero_hessian.py: at C0 = |0^n><0^n| - (-1)^n |1^n><1^n| and at random qubit-supported rank-2 zeros (minimisers of
       the qubit form ||P^{(x)n} C||^2), the Hessian of q_n along rank-2 directions in the qutrit space (gauge removed)
       has minimum 0 to 6 digits, n = 2, 3, 4 (null directions only; no negative curvature).
     - zero_local.py: L-BFGS from C0 + e (random qutrit rank-2 perturbation), e = 0.03, 0.1: every run returns to
       q/||C||^2 = O(1e-16), n = 2..6 (three zeros per n). No counterexample near these zeros.

196. (31 Oct, 11:52-12:04) Fast QC adversary (allcopy/bosonic/qc_fast.py) and n = 5 run.
     - For a site s: Q[(a,b),(c,d)] = q_{n-1}(X_ab, X_cd) (9 x 9) gives q_n(C) and every compression q_n(P_s C P_s) by
       9 x 9 algebra (X' = (P (x) P^T) X, T' = sum_{ab} P_ba X_ab). Checked against dense q_n at n = 3, 4 (8 digits).
     - Danskin adversary (minimise max_{s,w} Delta / ||C||^2; inner: 64 batched Adam starts per site), n = 4, 120 outer
       steps, 4 starts: no violation; near-zero starts are driven to (Delta, q) ~ (1.7e-6, 1.1e-5), Delta/q ~ 0.17;
       random starts stay at +0.14. Matches item 164. n = 5 running (qc_fast_n5.log).

197. (31 Oct, 12:04-12:11) QC at n = 5 (partial), L_1(D) tests, filtered fidelity.
     - QC adversary n = 5 (qc_fast.py, 120 outer steps): random start: max Delta/||C||^2 stays +0.175; near-zero start
       driven to +4.1e-5 (q -> 0+). No violation so far; two more starts running.
     - Filtered fidelity is blind (cone3/sn_rho2.py): max over local filters of <Phi_D|X|Phi_D>/Tr X equals 1/D (the
       separable value) for one copy (D = 3) and for two copies at D = 3, 4, 6, 9. So it cannot certify Schmidt number
       >= 3 for rho (x) rho (this is the reduction criterion, which rho^{(x)n} satisfies).
     - L_1(4) (cone3/l1_dim.py): Adam-driven NPT targets go to PT-min -1/15 (the one-copy extreme) and fit as ONE
       filtering of rho + products (2.4-3.1e-4, the extreme-ray artefact level; calibration 2.5e-8). Uninformative.
       Redesigned for D = 6 (l1_dim6.py: random filterings, threshold-stopped NPT targets, Schmidt-rank-4 outside
       control); running.
     - (12:16) QC n = 5 finished: four Danskin runs, 120 steps: random starts +0.1752, +0.1756 (q ~ 0.30); near-zero
       starts +4.1e-5 (q 9.9e-5) and +2.3e-5 (q 6.4e-5), i.e. Delta/q ~ 0.4. No violation at five copies.
     - FGP-witness Schmidt-number test (cone3/sn_witness6.py): max <Pa(2) (x) Pa(3)> over 6 x 6 filterings of rho^2 is
       0.3000 (product filters, = 1/2 * 0.6) < 1/2, so no Schmidt number 3 detected.
     - L_1(6) (l1_dim6.py, model 16 filterings + 80 products, calibration 3.7e-4, Schmidt-rank-4 control 0.61):
       random 6 x 6 filterings of rho^2 (PT-min -0.0023, -0.0012): 1.7e-3, 1.2e-3; NPT targets PT-min -0.010: 5.2e-3,
       7.2e-3; PT-min -0.030: 9.3e-3. Residual grows with negativity, 5-25x calibration. Budget scaling running
       (l1_dim6_scale.py) to separate a model-size artefact from a genuine failure of L_1(6).
     - (12:17) L_1(6) seed 1 at PT-min -0.030: 1.58e-2 (43x calibration). Note the logic: L_1(6) failing would not
       contradict KL_1 (D = 3) or KL_2, and does not imply that L_2(6) (the EP_4 hypothesis) fails, since L_2 compares
       three copies with two. But it would show the "(n-1)-block compression into K_{n-2}(6)" scheme is lossy already
       at n = 3, where EP_3 is true. Also: a rigorous refutation witness W must lie in K_1(6)^* but outside
       U_1^* = PSD + Gamma(SN<=2) (since X is one-copy undistillable), i.e. indecomposable-type, so certifying it
       is hard; any failure claim would stay numerical.
     - (12:17) Interpretation: KL_m is L_m(3^m). If L_1(6) fails, that matches the dimension bound (6 > 3^1), like the
       uncompressed L_1(9). L_2(6) is implied by KL_2 = L_2(9) (6 <= 9), so the EP_4 reduction is untouched. The
       (n-1)-block scheme EP_n <= EP_{n-1} + L_{n-2}(6) needs 6 <= 3^{n-2}, i.e. n >= 4, and then follows from KL_{n-2}.
       So: every n would follow from KL_m for all m >= 2 (with EP_3 known). KL_1 is not needed for that scheme.

198. (31 Oct, 12:16-12:20) A reduction of every n to KL_m (m >= 2); L_1(6) looks false.
     - **Proved reduction (written into compression-notes Sec. 9, not yet pushed):** with T = all copies but one,
       tau_T is a 6 x 6 filtering of rho^{(x)(n-1)}, so EP_{n-1} + L_{n-2}(6) => EP_n (n >= 3); for m >= 2, 6 <= 3^m and
       L_m(6) follows from KL_m (embed C^6 in C^{3^m}, compress the decomposition back). With EP_3 known:
       EP for every n <= KL_m for all m >= 2 (one cone statement per copy number; KL_1 not needed).
     - n = 3 pair compressions tau_T of random C (cone3/l1_compress3.py): PT-min -0.008..-0.011, K_1(6) fits
       6.6e-3, 7.4e-3, 8.9e-3, 1.2e-2 (calibration 3.6e-4). So removal by compression fails at n = 3 even for random C
       (where q_3 > 0 with margin): the chain cannot start at n = 3, as expected if L_1(6) is false.
     - Budget scaling for L_1(6) running (16+80 reproduced: calibration 3.6e-4, random 1.5e-3, NPT 5.1e-3).
     - (12:20) Scaling: 32 + 160 terms: calibration 4.5e-4 (no better than 16 + 80: the random-start floor), random
       filtering 1.3e-3 (was 1.5e-3), NPT target 4.2e-3 (was 5.1e-3). Doubling the model leaves the targets 3-10x
       above the floor. Read as: L_1(6) probably false (numerical). 64 + 320 running.
     - (12:23) Column generation for K_1(6) on the NPT target (cone3/cg_k1six.py): residual 5.009e-3 -> 4.996e-3 over six
       rounds (40 filterings + 104 products); the oracle keeps finding directions with <G, g>/Tr g ~ -1.3e-2 ||G||,
       but refits gain almost nothing. Slow-convergence regime: suggestive of a true distance, not a certificate
       (the duality gap is too large for G + c I to separate). Calibration run next.
     - L_2(6) (cone3/l2_six_npt.py): K_2(6) model fits its own random element to 6.5e-8 (much better floor than K_1(6));
       a random 6 x 6 filtering of rho^{(x)3} is PPT (+0.0045) and fits both K_1(6) (1.4e-7) and K_2(6) (6.3e-8).
       NPT targets running.
     - (12:25) Scaling done: 64 + 320 terms: calibration 4.47e-4, random 1.26e-3, NPT 4.15e-3 (quadrupling the model
       moves the targets by < 20%; the in-cone floor stays at ~4.4e-4). Calibration column generation: 4.35e-4 ->
       3.88e-4 (same slow regime). So L_1(6): targets 3-9x above an optimisation-limited floor. Suggestive only.
     - L_2(6): gradient path on 6 x 6 filterings of rho^{(x)3} stalls at the PPT boundary (PT-min 0.0000 after 5000
       steps); that boundary target fits K_1(6) to 4.5e-4 and K_2(6) to 3.6e-4 (the boundary floor; K_2(6)'s own
       random element fits to 6.5e-8). Need genuinely three-copy NPT targets: start from a two-copy NPT filtering
       (x) a product on copy 3 and perturb.
     - (12:27) Genuine three-copy L_2(6) test (cone3/l2_six_genuine.py): two-copy NPT filters (PT-min -0.0301) (x) product
       on copy 3, plus delta * random three-copy part. delta = 0 (a single generator of K_2(6)): K_1(6) 9.3e-3,
       K_2(6) 3.5e-4 (the extreme-ray floor of the K_2 model). delta = 0.1, 0.3 running.
     - (12:29) delta = 0.1: PT-min -0.0290; K_1(6) 6.7e-3; K_2(6) 2.9e-4 (at the K_2 floor). delta = 0.3 running.
     - (12:30) delta = 0.3: PT-min -0.0216; K_1(6) 5.8e-5, K_2(6) 5.8e-5. So a genuinely three-copy NPT filtering fits
       even K_1(6) well; only the strongly NPT two-copy filterings resist K_1(6) (floors depend on the target, so the
       L_1(6) verdict stays "suggestive"). L_2(6): delta = 0, 0.1, 0.3 fit K_2(6) at 3.5e-4, 2.9e-4, 5.8e-5 (floor or
       better) -> no evidence against L_2(6). Written into Sec. 9 (push after the repo log check_l1_six.log completes).

199. (31 Oct, 12:33-12:34) PUSHED b12bfa6 (Sec. 9 every-n reduction + L_1(6)/L_2(6) evidence); primal adversary for L_m(6).
     - cone3/adv_lm6.py: maximise over filters (A, B) the warm-started K_m(6) fit residual of the 6 x 6 filtering of
       rho^{(x)(m+1)} (envelope gradient), then re-fit the worst target from fresh starts with 1x and 2x terms.
       m = 1 is the control (L_1(6) looks false), m = 2 is L_2(6) (the EP_4 hypothesis). Heuristic worry for m = 2: a
       6 x 6 output can carry ~log2(6) = 2.6 "singlet units", two Werner copies only two.
     - (12:35) Adversary results so far: m = 1 (control) residual 3.7e-3 -> 6.2e-2 in 60 steps (PT-min -0.015): L_1(6)
       is very likely false (150x the floor). m = 2 from a random start: residual stays 1-4e-5 (targets PPT +0.003-0.004).
       Started a second m = 2 adversary from the genuine NPT three-copy target (delta = 0.3, PT-min -0.022).
     - Note: "L_m(6) for all m >= 2" is equivalent to K_m(6) = K_2(6) for all m >= 2 (stabilisation of the 6 x 6
       shadow cone at two copies). With EP_3 that would give every n. Elements of K_2(6) have Schmidt number <= 4, so a
       6 x 6 filtering of some rho^{(x)m} with Schmidt number >= 5 would refute stabilisation (not the per-m chain for
       m >= 3, where K_m(6) allows Schmidt number 6). Earlier 2-reduction tests (item 178) found no Schmidt number > 2.
     - (12:36) m = 1 control: worst adversarial target re-fitted from fresh starts: 16 + 80 -> 6.13e-2, 32 + 160 -> 5.92e-2 (150x the in-cone floor, stable under doubling): L_1(6) is false numerically, decisively.
     - (12:37) m = 2, random start: worst target (spike 2.4e-4 during the run) re-fitted from fresh starts: 6.5e-8 (16+80), 4.3e-8 (32+160) -> in K_2(6). NPT-start run (delta = 0.3): residual rose 1.6e-4 -> 1.1e-3 by step 30, ~1.0e-3 at step 40; fresh re-fit pending.
     - (12:39) NPT-start L_2(6) adversary: worst target (1.41e-3 while tracking) re-fitted from fresh starts: 3.0e-4
       (16+80), 2.9e-4 (32+160) = the floor for near-extreme NPT targets (delta = 0.1 gave 2.9e-4). So the climb was
       warm-start lag. VERDICT: L_1(6) fails decisively (6e-2, stable), L_2(6) shows no gap beyond the method floor.
       Consistent with the 3^m dimension rule; the every-n reduction (L_m(6), m >= 2) survives this test.

200. (31 Oct, 12:40-12:42) Decomposable certificates are dead already at one copy (allcopy/antisym/decomp_test.py).
     - EP_n <=> W_n = F_2 (x) rho^{(x)n} block-positive (cut: qubit a + Alice | qubit b + Bob). Decomposable witnesses
       (P + Q^Gamma, P, Q >= 0) are block-positive, so decomposability would certify EP_n. SDP (Clarabel):
       max t with W_1 - t I = P + Q^Gamma: t* = -0.143. So W_1 is block-positive but NOT decomposable; the same holds
       for every n (a decomposition of W_n compressed by a product vector on the extra copies would decompose W_1) -- the
       DPS level-1 relaxation cannot prove even EP_1.
       Any certificate must use higher DPS levels or the rank-2 structure directly (cf. Tomar's quartic relaxation).

201. (31 Oct, 12:42-12:43) Dimension threshold of L_m(D): adversaries (cone3/adv_lmD.py) for (m, D) = (1, 4), (1, 5),
     (2, 9) running. Known: L_1(3) = KL_1 holds numerically; L_1(6) fails (6e-2); L_2(6) no gap. The "dimension rule"
     L_m(D) for D <= 3^m (i.e. KL_m for all m) would give every n (Prop. 9(a)); (2, 9) = KL_2 is its first new instance.
     - (12:43) Partial: (1, 4): residual stays ~1e-4 (best spike 4.3e-4) at step 40 -> L_1(4) looks TRUE; (1, 5): 2.8e-3 and
       rising at step 40 (PT-min -0.0075) -> L_1(5) looks false. So for one copy the threshold is between 4 and 5, not
       at 3 = 3^1: the "dimension rule" D <= 3^m is not the exact threshold. (2, 9): the 16 + 80 model is too small for
       81 x 81 targets (random PPT start fits only to 6e-3; item 179 needed ~700 products), so that run is not
       informative without a larger budget and a calibration.
     - (12:45) Fresh re-fits: (1, 4) worst target 2.5e-4 / 2.8e-4 (the near-extreme floor) -> L_1(4) holds numerically;
       (1, 5) worst target 1.33e-2 / 1.32e-2 -> L_1(5) FALSE numerically. One-copy threshold: L_1(D) true for D <= 4,
       false for D >= 5. (So the 3^m rule is not the threshold at m = 1; candidates: 3^m + 1, 2^{m+1}. They differ at
       m = 2: 10 vs 8, so KL_2 = L_2(9) decides between them.)
     - (12:48) (2, 9) = KL_2 adversary: 2.8e-2 at step 59 with the 16 + 80 model; worst target re-fitted from fresh starts: 2.2e-2 (16 + 80) but 1.0e-3 (32 + 160) -> strongly budget-limited, not a gap so far. Calibrated re-fits up to 48 + 400 running (cone3/kl2_refit.py).
     - (12:53) KL_2 calibrated re-fit: 16 + 80: calibration 1.1e-3 vs target 1.6e-2; 32 + 200: calibration 5.0e-4 vs target 4.7e-4 -> the adversarial 9 x 9 target fits as well as an element of K_2(9): NO evidence against KL_2. Threshold picture: f(1) = 4 (L_1(4) yes, L_1(5) no), f(2) >= 9 (KL_2 yes). The 3^m rule is a sufficient condition consistent with the data; 2^{m+1} is ruled out.

202. (31 Oct, 12:57-12:58) PUSHED 21028dd (threshold + KL_2 adversary). Searching for a KL_1 proof mechanism.
     - cone3/kl1_struct2.py: fit NPT 3 x 3 targets by ONE filtering of rho + 12 products (earlier: generic targets fit
       this way to 1e-7) and test whether the filtering is a contraction of the target's own filters (a a^* vs
       A_u A_u^*, copy-2 or copy-1 contraction). Running.
     - Proof-idea notes: pairwise (2-dim copy-2 support) pieces are in K_1 by EP_1 (OSR-2 lemma), but rho itself is
       not a sum of such PPT pieces, so any proof must use the 3-dim output (the 6-dim kernel of A).
     - (13:03) kl1_struct2.py results: NPT targets (PT-min -0.0108, -0.0101) fit as ONE filtering of rho + 12 products to
       4.0e-8 and 3.3e-8, but the filtering is NOT a contraction of the target's filters (a a^* vs A_u A_u^*: gaps
       0.16-0.33 for copy-2 and copy-1 contractions; b similar). Two other paths stalled at the PPT boundary (fits
       1.7e-5, 5.6e-5, a nearly rank 2). So "every NPT 3 x 3 filtering of rho^2 = one filtering of rho + separable"
       looks true, but the filtering is a new object, not read off from (A, B). No closed form found.
     - (13:13) kl1_remainder.py (rerun, log saved): remainder after the single filtering is full rank (smallest eigenvalue
       0.002-0.006 of its trace), PPT with PT minimum 1e-4 to 1e-3 of its trace; filtering carries 0.44-0.57 of the trace;
       fits 1.4-4.8e-8.
203. (31 Oct, 13:14) PUSHED b30be29 (KL_1 structure remark in Sec. 9) and e51a755 (check_kl1_structure.py,
     check_kl1_remainder.py + logs). Next: proof route search (four copies all-thick is the frontier at d = 3).
204. (31 Oct, 13:20-14:03) New all-n probes (allcopy/onesided/).
     - One-sided separability OS_n: every qubit compression (P_V (x) I) rho^{(x)n} (P_V (x) I) separable (stronger
       than EP_n). Equivalent forms: Omega(x) = sum_J (-1/2)^{|J|} rho_{0J} (x) I_{J^c} separable for all pure x on
       qubit (x) n qutrits; Lambda^{(x)n} o Ad_V entanglement breaking for all V : C^2 -> C^{3^n} (EP_n: CP).
       n = 2: random/structured V separable with margin 0.13-0.21 (SDP, 120-point qubit net; bosonic 4-ext + PPT
       feasible); qubit-supported V on the boundary (eps -9e-7). n = 3: random planes fit separable to 1e-8
       (calibration 7e-8). Adversaries running (onesided_adv.py).
     - Congruence domination CD: W_2 = F_2 (x) rho^2 in cone{(X (x) Y)^* W_1 (X (x) Y)} + PSD would give every n by
       tensoring with rho. The analogous W_1 from F_2 is impossible (congruences of F_2 decomposable, W_1 not). Every
       term must vanish on all product zeros of W_2 (P_V (x) |u><w| and |u><w| (x) P_V); qubit-non-mixing terms with
       generic contractions are forced to U (x) <m| and then fail the other family. Fit (T = 40 real): negative part^2
       68 -> 4.7, lambda_min stalls at -0.49. T = 120 complex running.
     - Schmidt number: k-reduction tests on D x D filterings of rho^m (m <= 4, D <= 6): 2-reduction never violated
       (min exactly 0). Reason (PROVED): SN(rho (x) rho) = 2 by twirling: rho (x) rho ~ 0.24 W(-1)(x)W(0) +
       0.24 W(0)(x)W(-1) + 0.04 W(1)(x)W(1) + 0.48 W(0)(x)W(0) (W(s): Werner with <F> = s); also n = 3 (weights
       0.288 x3, 0.024 x3 on (-1,1,1), 0.064 on (1,1,1)). So SN cannot separate K_1 and K_2. Product decompositions
       of this kind stop at n ~ 5 (E|K| = 0.6n vs (n+1)/2).
     - Multivariate stability of G_psi(z) = <psi| (x)(Pi^perp + z_i Pi) |psi> on Re z_i > -1/2: FALSE already for a
       product psi at n = 2 (G = 8/9 + z1 z2/9). Dead.
205. (31 Oct, 14:00-14:26) Congruence domination settled at k = 1; F3 and CD_2 running.
     - Twirl: W_2, the congruence cone and PSD are invariant under g (x) g, g = U_0 (x) U_1 (x) U_2, so CD_1 reduces to
       an 8-dim cone problem in the sector basis Q_e (e in {s,a}^3: qubit pair, copy 1, copy 2). Cutting-plane LP
       (cd_lp.py; general k: cd_lp_k.py / cd_lp_kd.py, validated against dense to 1e-16).
     - A first candidate (Q_sss + 3 Q_aaa) was WRONG: a 60-restart check found a congruence with value -1/16.
     - Final dual certificate sigma ~ 7 Q_sss + 12 Q_sas + 12 Q_asa + 42 Q_aaa (supported where qubit pair and copy-2
       pair have the same symmetry): <W_2, sigma> = -0.169 (normalised), and min over congruences of W_1 of the
       pairing is -2e-19 over 120 restarts (Adam + L-BFGS; cd_verify2.py). So CD_1 is FALSE (numerically certified):
       no one-step induction by local congruences of F_2 (x) rho plus PSD. Not rigorous (oracle is a local search).
     - F3 conjecture (every 3 x 3 filtering of rho^m lies in K_1(3); implies EP for all n): tests at m = 3, 4 running.
206. (31 Oct, 14:25-14:54) F3 = "every 3 x 3 filtering of rho^m lies in K_1(3)" (implies EP for all n by compressing
     to 2 x 2; KL_1 is m = 2).
     - Gradient paths on lambda_min(PT) from random 27->3 / 81->3 filters stall exactly at the PPT boundary (m = 3, 4;
       four seeds each), unlike m = 2. Generic 3 x 3 filterings of 3+ copies are PPT.
     - Targets near a single-copy filtering (contract all copies but one -> rho, PT-min -1/15) perturbed by delta
       toward random m-copy filters (allcopy/onesided/f3_test3.py): m = 3: delta 0.1/0.2/0.3 (PT-min -0.058/-0.036/
       -0.011) fit K_1(3) to 2.2e-8/8.6e-9/7.1e-9; m = 4: delta 0.1/0.2 (-0.051/-0.017) fit 1.5e-8/6.1e-9; in-cone
       control 1.2-1.3e-8; delta = 0 (rho itself, single extreme generator) at the random-start floor 1.6-2.0e-4.
     - Primal adversaries for F3 (cone3/adv_f3.py, M = 3, 4) running.
     - CD_2 (W_3 from congruences of W_2, twirled 16-dim LP, dense oracle) running slowly: round 1 LP value -1.125.
207. (31 Oct, 15:00-16:18) PUSHED 7e23468 (Sec. 11). Follow-ups:
     - F3 at m = 5, 6 (perturbation targets): fits 1.0e-8, 7.1e-9 (NPT, PT-min -0.043, -0.031).
     - Strict F3 adversary (PT-min <= -0.05): drifts to near-rho targets (PT-min -0.063), fits 1-5e-4 = floor of rho
       itself (rho fits only 2e-4 from random starts even with J = 1 + 12 products) -> inconclusive, no gap.
     - D = 4 analogue (K_inf(4) = K_1(4)?): fits at the D = 4 floor (control 3e-4) -> inconclusive.
     - CD_2 (twirled 16-dim LP, dense oracle): candidate dual certificate at round 8, LP value -0.544 (unverified).
     - KL_1 single filtering is not given by a simple rule: a a^* vs A A^* 0.08-0.25, vs one-copy reductions of
       A^* A 0.22-0.83 (kl1_rule.py).
     - No witness W with W (x) rho DECOMPOSABLE detects Tiles (SDP optimum exactly 0, W = UPB projector/5): every
       Tiles-detecting element of K_1(3)^* has W (x) rho non-decomposable (kl1_dec_witness.py).
     - Antisymmetric-fraction (Werner-type) witnesses give no independent KL_1 test: max antisym fraction of 3 x 3
       filterings of rho^m must equal 0.6 for all m by twirling + 1-distillability of Werner states above 0.6 (EP).
     - Dual-side KL_1 test with a Tiles-detecting witness from a cutting-plane LP (kl1_dual_tiles.py) running:
       <W, Tiles> -> -0.028 at round 113 (slow convergence).
208. (31 Oct, 16:15-16:35) PUSHED 4b09adf (Sec. 11 dual side). Findings:
     - Dual-side KL_1: projection witnesses W = X* - T for T = Tiles (distance 0.033 from K_1(3)) and Tiles + 5%
       noise: min over unit one-copy filterings = min over two-copy filterings (-1.5e-8; -4e-9). Cutting-plane witness
       (infeasible by 0.015): one-copy and two-copy minima both -0.01505. The worst two-copy filtering is a one-copy
       filtering. No decomposable-type witness separates Tiles from K_1(3) (SDP optimum 0).
     - SR-3 localization (onesided/sr3_negativity.py): min of <w|(rho^Gamma)^m|w> over Schmidt-rank-3 w is -1/2 for
       m = 1, 2, 3 (the global minimum eigenvalue), every local minimum found (12 restarts each) is Phi on ONE copy
       (x) product orthogonal to Phi elsewhere (Phi-content (1, 0, ..)); 2000 random SR-3 vectors all positive
       (min +0.07, +0.44, +0.51). Negativity of 3 x 3 filterings comes from single-copy structure (heuristic support
       for F3).
     - CD_2 LP finished: candidate dual certificate at round 8 (value -0.544), not verified with many restarts.
     - L_1(5) decomposable-separator SDP running (cone3/l15_dec_witness.py).
209. (31 Oct, 16:40-17:45) PUSHED ba283c9, 0c4a2c0, 30c36b3. User back: "lock in, need NPT done".
     - Nine more F3 adversaries (m = 3: six seeds, m = 4: three): seven refit to 1-3e-8; two to 1e-5..4e-5. Probing
       those: m = 3 seed 12 refits to 8e-8 (small model); m = 4 seed 12 stuck at ~1e-5 for 6/12/24 filterings, also
       K_2(3) fit 1.4e-5 (optimiser trap). Small model J = 3, P = 20, 20 restarts: 5.3e-9.
     - NEW METHOD (dictionary NNLS, cone3/colgen_hybrid.py -> repo check_f3_nnls.py): seed dictionary with terms of
       parametric fits + random columns, NNLS, add residual-aligned columns. Gives EXACT decompositions (4-7e-16) of all
       saved F3 adversary targets incl. m = 4 seed 12 and the near-rho strict targets (PT-min -0.0636, -0.0627):
       81-83 positive columns (= real dimension 81) -> interior points of K_1(3). rho itself (extreme ray) stays at the
       8e-5 floor (needs the exact generator).
     - CD_2 certificate VERIFIED (24 restarts, oracle min -6e-21; <W_3, sigma> = -0.544): no one-step congruence
       induction W_2 -> W_3 either.
     - L_1(5): no decomposable-type separator (SDP min +1.8e-3) -> cannot make L_1(5) false rigorous this way.
     - Re-checking L_1(4), L_1(5), L_1(6) adversary targets with dictionary NNLS (colgen_hybrid_D.py) - running.
210. (31 Oct, 17:45-18:02) PUSHED 780d61c. Dictionary NNLS confirms: L_1(5) target plateau 1.299e-2, L_1(6) target
     5.99e-2 (no improving columns) -> real gaps; L_1(4) target converging (1.4e-4 -> 2.5e-5 by round 29, still
     falling) -> consistent with L_1(4). F3 adversaries m = 5 (2 seeds), m = 6 (1 seed): 2-5e-9.
     - Reformulation: KL_1 <=> no element of K_1(9)^* with local supports of dimension <= 3 detects rho (x) rho
       (pullbacks (A(x)B)^* W (A(x)B) of W in K_1(3)^* are exactly these). L_1(D) <=> same with local rank <= D. So
       "detecting rho (x) rho needs local rank >= 5" is the content of L_1(4) (numerical).
     - Twirling cannot prove KL_1 (local-unitary twirls preserve K_1(9), and rho (x) rho is not in K_1(9)); any
       decomposition must depend nonlinearly on the filters (a fixed linear rule would put rho (x) rho in K_1(9)).
     - The P_s : P_a coefficient ratio 1 : 3 of rho is exactly the K_1 boundary for filtered Werner pieces, so
       piecewise twirl decompositions (one W(-1) factor) always overshoot; the copies must be mixed by the filter.
211. (31 Oct, 18:05-18:18) Is F3 stronger than EP? Property D: W (x) rho in cone{PSD, congruences of F_2 (x) rho} for
     all W in K_1(3)^* would give F3 from EP. It holds for the decomposable part of K_1(3)^* (Q^Gamma (x) rho with Q
     Schmidt-rank-2 is itself a congruence of F_2 (x) rho). For the Tiles projection witness it FAILS numerically
     (onesided/dprop_test.py): negative part stays 0.0897-0.0917 (start 0.0895) with 30 or 90 congruences; control
     F_2 embedded drops 0.5 -> 4e-3. So F3 carries content beyond EP (Tiles-type witnesses must survive extra
     copies) - still numerically true (v_1 = v_2 for these W).
     - L_1(4) worst target: dictionary NNLS to 6.0e-8 (D48 run), confirming L_1(4); D = 5, 6 plateaus confirmed.
     - Running: 6 x 6 chain next link (cone3/chain_l3six.py): 6 x 6 filterings of rho^3, rho^4 vs K_2(6).
212. (31 Oct, 18:28-18:41) Averaged QC rule: w ~ angular central Gaussian with shape rho_s^p (rho_s = local support
     operator of C at copy s), rule "max_s E[Delta_s(w)] >= 0" (onesided/qc_avg_adv.py, common random numbers,
     fresh-sample rechecks). p = -0.5 FAILS (n = 2: -0.0097 at q = 0.011); p = -2 FAILS (n = 2: -0.035; n = 3:
     -0.014); p = -1 survived the first 4 runs (minima 0 at thin C) but FAILS in a larger batch (n = 2 seeds 3, 5:
     -0.0074 +- 0.0002 at q = 0.29, -0.0171 +- 0.00006 at q = 0.19); n = 3 runs all >= 0. DEAD as a universal rule.
     Heuristic for why p = -1 was special: near a thin zero with small local eigenvalue eps, the spread sqrt(eps)
     matches the natural scale; but it is not enough globally.
     - Gaussian-weighted (|w|^4) averages give closed forms by Wick (quadratic in the covariance), but they evaluate
       q_{n-1} on rank-6 operators, outside EP_{n-1}; no regrouping found.
     - User (18:38): frustrated, wants the full proof; told honestly: no proof exists yet, every all-n route reduces
       to unproven statements (6 x 6 chain, F3, QC); offered a write-up instead.
213. (31 Oct, 18:45-18:52) PUSHED 4146efe, 6d54d25. User pasted another AI's suggestion (best-copy, best-basis trace
     identity: QC if sum_k q_{n-1}(X_{e_k e_k}) <= 4 q_n(C) for some copy and basis). Tested (onesided/
     block_domination.py): FALSE. Explicit family (PROVED, every n >= 2): C = |0^n><0^n| - (-1)^n |1^n><1^n| (a zero);
     q_{n-1}(C_kk) = 2^{-(n-1)} (|a_k|^2 + |b_k|^2)^2 so sum_k Delta_s(e_k) <= -(1/3) 2^{-(n-2)} for every copy and
     basis; QC holds (w = |2>, Delta = 0). Adversary converges to this family (-1/12 per unit norm at n = 2). Added to
     compression-notes Sec. 1 with check_block_average.py; averaged-rule adversary as check_qc_averaged_rule.py.
214. (31 Oct, 18:52-20:35) PUSHED 28aa92b, 7d983b1, 151e77e. Rigorous cone certificates (method: fit weights to
   X/TrX - (eps/N) I, recompute X and atoms in float64 with entrywise rounding bounds, check remainder Z in the
   Gurvits-Barnum ball ||Z||^2/(TrZ)^2 <= 1/(N-1); inverse-based check of the square 1296 system FAILS, ||M^-1|| ~ 5e8).
   CERTIFIED: 6x6 chain links M = 3 (instance of L_2(6); 477 filt + 819 prod; purity 0.02778 < 1/35) and M = 4
   (358 + 938; 0.02782); F3 at adversary worst NPT targets M = 3, 4, 5 (seed 31) and M = 6 (seeds 34, 35, delta 0.1
   starts; eps 1e-4 needed at M = 6), each 1-5 one-copy filterings + products. General verifier
   compression-notes/code/check_cone_certificate_verify.py. Working files: allcopy/cone3/cert2*.py, f3_cert*.py,
   cone_cert_verify.py. NNLS weighting lesson: use Frobenius-isometric vecr (sqrt 2 on off-diagonals), else the
   column generation converges ~2x slower.
   DEAD (quick kills): (i) Werner-filtering cone W = cone{sep, filterings of I - F_E/2, any E}: rho (x) rho NOT in W
   (twirled LP, separating functional r ~ (-0.044, -0.015, -0.015, 0.054) on (ss, sa, as, aa) sector weights, E = 9,
   18, 27) -> no tensor-closed single-Werner cone. (ii) PSD rank-2 case via linear purity inequalities (shadow +
   sector lengths + dimension bounds, qubit purifier): LP proves n <= 2 only; n = 3 min -0.217 at an unrealisable
   purity vector. (iii) T_2 (x) Lambda' is not decomposable already at n = 1 (twirled LP, beta = (8, -1/2)).
   Bond dimension 2: T maps Sep(2x2) to Sep (2x2 filterings of rho are PPT) -> every n; Section 4 remark corrected.
   Priority check 20:00: no every-n result posted (BGH 2607.24479 two copies via sharp rank-2 partial-trace
   inequality, explicitly no copy induction; Tabia-Chen-Hsieh 2608.08836 refute DiVincenzo-family conjecture, not
   Werner). Endpoint for every n still OPEN.
215. (31 Oct, 20:35-20:59) PUSHED 7eb79b6. ONE FILTERING SUFFICES: all tested NPT elements of K_1(3) (sums of 2-3 random
   filterings of rho) and all F3 targets (certified five; J=1-adversaries m=2,3) fit as ONE filtering of rho + products
   to 1e-7..1e-8; five F3 targets CERTIFIED in this form (check_f3_certificate.py ... one). Lemma (proved, in notes):
   2-undistillable 3x3 X has <= 1 negative PT eigenvalue (pencil det = binary cubic has a root -> SR-2 vector).
   Conjecture: K_1(3) = {lambda (a(x)b) rho (a(x)b)^* + Sep}. Canonical rule v = (a(x)conj b)|Phi> = negative
   eigenvector of X^Gamma (balanced or identity gauge) FAILS except on one target (margin -0.01..-0.02); the true v
   overlaps 0.95-0.998. DEAD: Lee-Yang/half-plane stability of G(z) = E[z^|K|] (n = 3 random roots Re -0.35,
   adversary +2.96 with G(-1/2) > 0) -- leeyang/roots_test.py. Bosonic sector notes reread: open obstruction =
   same-diagonal block interference; alternating-series test fails at product zeros (b_1 > b_0).
216. (31 Oct, 21:00-21:21) DEAD: (i) KL_1 split X = X_s/2 + 3X_a/2 (copy-2 sym/antisym): X_s in K_1(3) trivially, but single
   operator-Schmidt-rank-2 terms M rho M^* of X_a are far outside (fit 0.016-0.16), so no term-wise route
   (kl1split/split_test.py; its gradient targets stalled at the PPT boundary). (ii) Dual cutting-plane witness search
   for KL_1 (kl1split/dual_kl1.py): atom oracle never certifies the LP witness (60 open violations/round) -> primal
   column generation is the effective tool. (iii) "Schur product" every-n class (C = sum of tensor products with
   q_1-PSD per-copy pencils) = Tomar's product-of-planes lemma [T2 L2.6]; nothing new.
217. (31 Oct, 21:21-21:35) Canonical one-filtering rule DEAD even with optimised gauge: fixing the filtering's PT-negative
   vector to the exact negative eigenvector of X^Gamma, the best PPT margin over gauges P > 0 and weights is negative for
   3/5 F3 targets and all 3 sums of two filterings (-4e-3..-2e-2); positive only for the two 6-copy delta=0.1 targets.
   So the single filtering is a genuine perturbation of that direction (overlap 0.95-0.998). (cone3/canon_gauge.py)
   Running: l26adv (exact-oracle L_2(6) adversary, seeds 11, 12), cert2_delta.py M=3 delta 0.25 (second L_2(6) instance).
   Status written to DAY_REPORT (21:32 section).
218. (31 Oct, 21:36-21:44) PUSHED 81ac443 + e369541: second three-copy chain certificate (delta 0.25, PT-min -0.018;
   377 filt + 819 prod; purity 0.02778) -> two certified L_2(6) instances; 13 certificates in
   logs/check_cone_certificate_verify.log. First-zero route re-examined: at a first zero (t* < 1/2) the filter forms are
   PSD with kernel C*I (Prop. 7 corollary); d/dt q = -sum_s q_{n-1}(t*, Tr_s C*) = -sum_s Tr(M_s)/t* <= 0 holds
   automatically (Q_s(I) = 0 gives Tr M_s = t* q_{n-1}(Tr_s C*), M_s = sum_j Gram of column blocks >= 0), so no
   contradiction from first/second-order data; a global ingredient is missing. Global left-filter form = one-sided
   2-positivity operator (id (x) Lambda_t^n)(yy^*), PSD and singular at a first zero; consistent.
219. (31 Oct, 21:44-21:46) Superadditive one-sided split (allcopy/superadd/superadd.py): exact identity
   q(C) = q(P_s C) + q(Q_w C) - Re<c_ww, Tr_s C - c_ww>_{q_{n-1}} (checked 3e-14); sufficient condition f(s,w) <= 0 for
   some (s,w) would give EP_n from EP_{n-1}. Random C satisfy it, but an adversary at n = 2 finds C with
   min_{s,w} f = +0.02..+0.07 (q_2/|C|^2 = 0.13..0.25 > 0), so it is strictly stronger than EP and fails. DEAD.
   (At a hypothetical counterexample f > 0 for all (s,w) automatically, so the condition carries no extra force.)
220. (31 Oct, 21:47-22:00) Structured EP_4 hunt (allcopy/hunt4/hunt4.py): local minimisation of q_4/|C|^2 from
   antisymmetric-pair (Levi-Civita), three-level GHZ, epsilon-contraction and random starts: all minima 0 to machine
   precision (|.| <= 2.3e-16), no negative value. Exact-oracle L_2(6) adversary seed 11 at step 59: dictionary distance
   1.5e-2 and slowing, target PT-min -0.043 but nearly singular (min eigenvalue/Tr 1.2e-5: output filter nearly rank 5);
   full certificate pipeline on it running (cone3/certf.py on adv11_step59.npz; start 2.4e-4 with only ~220 active
   atoms, i.e. a boundary face).
221. (31 Oct, 22:03-22:16) PUSHED d825457: two KL_1 instances (J=1-adversary worst targets, m = 2, PT-min -0.030, -0.049)
   certified as ONE filtering + separable (15 certificates). User relayed another AI's suggestion: Perron-operator test
   eta_D(X_*) = min_{U,V isometries C^2 -> C^D} lambda_min((U(x)V)^* X_*^Gamma (U(x)V)) for transfer channels of bond
   dimension D = 5..9 (D <= 4 protected only numerically via L_1(3), L_1(4); D = 2 exactly). Implemented
   allcopy/mpsD/perron_search.py (joint minimisation through power iteration) + perron_verify.py (finite-n ratio
   q_n(1/2,C)/q_n(0,C) in 50 digits + dense cross-check). Early: eta stays positive (1e-7..1e-6, decreasing toward 0)
   while X_* becomes NPT (PT-min to -8e-3): Perron operators NPT but not 2-distillable. q_n-based MPS search
   (mps_search.py) and l26adv adversaries stopped. certf on the adversary's near-singular L_2(6) target: 9.3e-5 at
   round 50 (boundary face, ~520 active), still decreasing.
222. (31 Oct, 22:16-22:59) PUSHED e473a48, 70f6292: Perron-operator test (Sec. 4) at D = 5..9, one 1500-step run each:
   eta_D(X_*) stays positive (best 7.0e-8, 2.8e-8, 6.7e-9, 4.4e-8, 5.7e-8 from above); X_* NPT at D = 8, 9
   (PT-min -7.3e-3, -3.6e-3) but not 2-distillable. Finite-n check of the D = 8 optimum (seeded verifier):
   q_n/|C|^2 = 0.88, 0.60, 0.45, 0.37 (n = 1..4; transfer = dense to 11 digits), 0.077 at n = 48, positive.
   No counterexample in this class (search, not proof). certf on the adversary's near-singular L_2(6) target:
   4.0e-5 at round 119, decreasing ~10%/10 rounds (boundary face, ~750 active), continuing to round 200.
   User asked "if these checks are good = npt done?" -> answered NO (evidence only; needs every-n proof).
223. (31 Oct, 22:59-23:02) KL_1 on symmetric compressions (A = B isometry onto a 3-dim V in C^3 (x) C^3;
   allcopy/kl1sym/sym_explore.py): NPT ones (PT-min -0.030, gradient path) fit ONE filtering + 60 products to
   8e-8..1e-7; the filtering is nearly a local-unitary image of rho (aa^*, bb^* spectra ~[0.28, 0.34, 0.38], ab^*
   singular values ~[0.65, 0.54, 0.53]) and 0.075-0.11 away from every contraction A(I (x) w), A(w (x) I). No formula.
   Extra Perron seeds (D = 5, 7, 9, seed 2) running in background; certf adversary target 3.9e-5 at round 121.
224. (31 Oct, 23:02-23:48) User: "keep going till u solve npt, prove whatever ur missing". (a) Dissected the certified
   one-filtering decompositions (allcopy/kl1rule/dissect.py): a = A L with L = A^+ a nearly an isometry and ~85-95%
   a contraction I (x) u of the extra copies (targets were built near contractions, so no canonical rule yet).
   (b) r-FAMILY: Lambda_{1/r} = Tr(.)I - (1/r) id (r-positive at one copy, boundary) is numerically r-positive at TWO
   copies for (d, r) = (3,2), (4,2), (4,3), (5,3), (5,4) (min lambda_min = 0 to 1e-16; allcopy/rfamily/rpos.py).
   Natural generalisation R(k): the Schmidt-number witness I - Phi/k is tensor-stably k-block-positive (equivalently
   Werner at alpha = 1/k is n-copy k-undistillable); endpoints k = 1 (co-CP) and k = d (CP) trivial; ours = (3, 2).
   Three copies: (3,2), (4,3), (4,2) also min lambda_min = 0 to 7e-16 (rfamily/rpos_n3.log).
225. (31 Oct 23:48 - 1 Nov 00:00) CORRECTION: rpos.py (minimises lambda_min via eigvalsh) FAILED its control at
   d = 4, k = 3, t = 0.353 (reported 0 where negatives exist) -> its d >= 4 'evidence' was unreliable. Replaced by
   rk_validated.py (joint smooth form <phi|Omega(psi)|phi>, structured starts, control t = 1/k + 0.02 must be < 0):
   controls all -0.020; claims at t = 1/k all 0 (|.| <= 2e-16, one run +6e-9) for n = 2: (3,2),(4,3),(4,2),(5,4),(5,3)
   and n = 3: (3,2),(4,3),(4,2). k-family remark added to compression-notes Sec. 11 (check_k_family.py; log
   regenerating). Dimension-free form: sum_J (-1/k)^|J| ||Tr_J C||^2 >= 0 for rank C <= k; n = 2 case = rank-k BGH
   inequality ||Tr_1 X||^2 + ||Tr_2 X||^2 <= k||X||^2 + |Tr X|^2/k (tight at P_k (x) |a><a|). QC = k = 2 member of a
   'compress local dims to k' principle. certf adversary target 3.08e-5 at round 167 (slow decrease, face).
226. (1 Nov, 00:00-00:10) PUSHED 01401e4 (k-family remark, validated). Two-copy rank-k zeros (twocopyk/zeros_k.py):
   k = 2 has entangled zeros (operator-Schmidt rank 2, GHZ type); k = 3 only products P_3 (x) |a><b| -> k = 2 is the
   most degenerate member. Read [WZ] 2608.02647 core: Thm 1.1 rank-free ||Tr_K X||^2 + ||Tr_L X||^2 <= ||X||_1^2 +
   |Tr X|^2 (every X); exterior-square inequality 3p_3 - p_2 <= sqrt(a(u)a(v)) via cutwise Thm 1.1 on transition
   operators Tr_k|u><v| and ||wedge^2 X_k||_1; three-copy specific; the rank-r two-copy bound r||M||^2 + |Tr M|^2/r is
   cited as known. DEAD: rank-free strengthening "q_n(X) >= 0 whenever ||X||_1^2 <= 2||X||_2^2" -- false at n = 2
   (rank-3 X, singular values (0.94, 0.24, 0.24), q_2 = -0.056; nuclear/nuc_test.py). PSD case of EP restated:
   (-1)^{n+1} q_n(t=2, |u><v|) <= sqrt(((-1)^n q_n(2, uu^*))((-1)^n q_n(2, vv^*))) for orthonormal u, v.
227. (1 Nov, 00:10-00:14) PUSHED 3f9e077 (Perron second seeds D = 5, 7, 9: eta best 5.4e-8, 3.3e-8, 3.7e-8 > 0).
   STOPPED certf on the adversary's near-singular L_2(6) target at round 176: residual 2.4e-4 -> 9.3e-5 (50) -> 4.0e-5
   (119) -> 2.98e-5 (176), still decreasing ~0.3%/round, ~800 active (boundary face): inconclusive, no plateau, not a gap.
   Hermitian rank-2 EP_n restated: the signed kernel M_n(x,y) = sum_K (-1/2)^{n-|K|} Tr[rho^x_K rho^y_K] must be
   2-PSD (every 2x2 Gram PSD); true at n = 1 (CS), tensorizes on product points (Schur), 3x3 Grams fail (rank 3
   distillable); open on entangled points (where [WZ] use cut inequalities at n = 3). No background jobs running.
228. (1 Nov, 00:20-01:15) Priority check (web, 00:50): no new every-n or four-copy endpoint result; Tomar's Zenodo
   paper (lit/tomar_2026) is still the frontier (three copies exact via four-replica moment SDP; four-copy relaxation
   value -1.31e-3 at the endpoint, six replicas out of reach; k-copy windows 11/(5k); Prop 9.3(b) barrier: profile
   LPs cannot pass t = 9/(4k)).
   - DEAD: purity LP for the PSD case even with Tsallis-2 subadditivity, Tsallis-2 Araki-Lieb (numerically valid,
     al_test.py) and qubit bounds P(M+j) <= d_j P(M): n = 3 value unchanged (-1.737 in 2^n q units = -0.217 q),
     n = 4: -2.37 (allcopy/psdlp/psd_lp3.py). Projector case (P(R) = 1/2 fixed) also not LP-provable: n = 3 -1.41,
     n = 4 -2.0 (proj_lp.py). Linear purity relaxations are closed.
   - Projector-case identity (checked n = 2, 3, 4; allcopy/projcase/proj_identity.py): with S_i = W sigma_i W^dag the
     embedded traceless Paulis of the plane, q_n(P_V) = (2/3) sum_i [ q_n(S_i)/2 + qt_n(S_i) ], qt_n(X) =
     sum_K (-1/2)^(n-|K|) ||Tr_K X||^2 = <X, Lambda^(x)n X>. (Section-3 monogamy form rewritten.)
   - Swap-test polynomial F_w(x) = sum_K x^|K| Tr w_K^2 for rank-2 states (PSD-EP_n <=> (-1)^n F_w(-2) >= 0):
     NOT real-rooted (200/200 random n = 3), smallest real root -1.21; adversarial min of (-1)^n F_w(x) at
     x = -2.2, -2.5 equals the product value (|x|/2 - 1)(|x| - 1)^(n-1) (0.144, 0.5625 at n = 3): a PSD analogue of
     (Q'), multiplicative below -2 (allcopy/swaproots/roots.py).
   - Bosonic sector at large n (allcopy/boslarge/boslarge.py, sparse annihilators, formula re-checked against direct
     partial traces at n = 5 to 3e-15): min q/||C||^2 over rank-2 bosonic C = +8e-15 (n = 12, 18 starts), +6e-14
     (n = 16); random/near-qubit-zero/GHZ starts. No counterexample. n = 20, 24, 30 running.
   - One subagent (user-approved) on the binary-merger lemma (K_1(3) = one Werner filtering + Sep, adversarial test,
     proof attempts) in allcopy/binmerge/. Note: BM is a one-copy statement; it does not imply F3 or EP, and K_1(3) is
     strictly smaller than the cone of 2-undistillable 3x3 states, so F3 is strictly stronger than EP.
229. (1 Nov, 01:15-01:30) Hermitian rank-2 EP_n restated as an EXCHANGE CAUCHY-SCHWARZ inequality for one PSD
   operator: with W_n = (x)_i (2I - F_i) = 2^n rho^(x)n on H (x) H,
       |<y (x) x| W_n |x (x) y>|^2 <= <x (x) x| W_n |x (x) x> <y (x) y| W_n |y (x) y>   for all x, y in H.
   (PSD case: only the lower bound on Re <yx|W|xy>.) The set of operators with this property is a convex cone
   (sum of exchange-CS operators is exchange-CS, by Cauchy-Schwarz on the square roots); it contains symmetric
   separable operators and I - tF for t <= 1/2 (entangled for t > 1/d). Hermitian EP for all n <=> the cone contains
   all W_n; tensor closure is again the open point (Schur works only at product points).
   - Multi-isotropic functionals over Schmidt-rank-2 vectors (twirled click distributions): the minimum is NOT always
     attained in the Schur class (C = X + Y with X, Y fully product): n = 2, random direction c = (0.35, 0.82, 0.33,
     -1.30) gives min -0.0225 (general) vs +0.0254 (Schur); minimiser is a rank-2 projector with w_12 = 2/9 = max
     (allcopy/schurext/schur_ext.py, dir0.py). 5/6 random directions agree. So no universal Schur-extremality.
   - (01:37) DEAD: bosonic certificate "R_n = global Werner (b <= 3a) + SU(3)-invariant separable" (R_n = compression
     of rho^(x)n to Sym^n (x) Sym^n = sum_k w_k P_k over irreps (2n-2k,k); n = 2: w = 1.75 on (0,2), 0.75 on (2,1),
     0.25 on (4,0)): LP infeasible at n = 2 and 3 (allcopy/boswerner/bw_lp.py), although bosonic EP_2 holds.
230. (1 Nov, 01:35-01:46) Binary-merger subagent finished (report allcopy/binmerge/REPORT.md; written by me from its
   returned text since its file write was blocked). No gap: all interior two-atom targets fit one atom + products to
   1e-16; residuals only at the K_1(3) boundary, where X + delta I/9 fits exactly for delta >= 1e-3. Four NPT two-atom
   sums CERTIFIED in the one-filtering form (I re-ran verify_bm_cert.py on all four and checked PT-min -0.022..-0.052,
   remainder PSD with purity 1/9). New normal-form rule (marginals -> I, polar part of the PT-negative eigenvector)
   works on 24/24 random targets and 9/9 saved F3 targets, fails next to the boundary under its own adversary. Exact
   small facts: rank <= 2 filters give separable atoms (2x3 compression of rho is PPT); constant negativity
   <v|P^-1|v> = 3. PUSHED cc3ee0a (Sec. 11 'Binary merger', code/binary_merger, logs/binary_merger; local paths
   stripped from logs; no AI mention).
   - DEAD: coarse-grained purity LP (adds BGH m = 2 and Tomar/Wu-Zou m = 3 endpoint inequalities for every coarse
     partition, which are theorems): PSD n = 4 still -1.62, projector n = 4 -1.5 (allcopy/psdlp/cg_lp.py).
   - All-partition qubit monogamy (sum over blocks of c_B <= 3/4) would make the projector LP exact at n = 4 (min 0) but
     not at n = 5 (-6.62), and its 4-block case is FALSE: max over planes of c_1 + ... + c_4 = 1.000 at n = 4 (six
     starts; n = 2, 3 give exactly 3/4 as they must) (allcopy/monog/single_mono.py). Dead.
231. (1 Nov, 01:46-01:52) Three-replica SDP relaxation for the PROJECTOR case (allcopy/rep3/): variable Z for
   P (x) P (x) P twirled by local U(3)^n, so Z lies in C[S_3]^(x)n (blocks over S_3 irreps, sizes <= 2^n); constraints
   Z >= 0, replica/site symmetry, Hermiticity, global moments Tr[Z tau] = 2^cycles(tau), Z <= Tr_3 Z (x) I/2;
   objective Tr[Z (G (x) I)] = 2 q_n(P).  Exact at n = 1 (0) and n = 2 (2e-10); rank-3 controls reproduce the true
   minima (-1.5, -0.75).  NOT exact at n = 3: -1.82; with partial-transpose blocks (irreps of the walled algebra
   span{sigma^{T_2}}: dims V = 15, 6 (mult 1), 3 (mult 2); wb_irreps.py) -0.58; adding Z^{T_2} <= Tr_2 Z (x) I/2:
   -0.568. So three replicas cannot certify even the known three-copy projector case; four replicas (Tomar's level)
   would be the next step (C[S_4]^(x)n with blocks up to 3^n; n = 4 needs block-variable parametrisation).
232. (1 Nov, 01:53-02:14 EDT = 01:14 EST; clocks fell back to EST at 02:00 EDT) PAIR-TRACELESS SLICE and the first-order sector inequality FO1 (allcopy/excl/).
   - If Tr_ij C = 0 for all i < j (rank-2 C, d = 3), all sectors with >= 2 identity sites vanish, so
     q_n(C) = W_[n] - (1/2) sum_i W_{[n]-i} = ||C||^2 (1 - (n/2) a_1): EP on this slice <=> sum_i ||Tr_i C||^2 <= 2||C||^2
     <=> (clicks) an SR-2 state with exclusive clicks clicks with probability <= 2/3.  This is exactly the regime of
     Tomar's barrier profile a = (1, 4/9, 0, ...): realisable-looking at n = 4 (adversary reaches a_1 = 0.498 with
     a_2 ~ 5e-8, excl.py) but bounded by a_1 <= 2/n on the slice if EP holds.
   - Searches on the slice (excl2.py, excl3.py with product and random starts, ramped penalty): max of
     sum_i ||Tr_i C||^2/||C||^2 = 1.99 (n = 4), 1.999999 (n = 5): never above 2; equality from products
     P_2 (x) |u><v| with u_j perp v_j.
   - FO1 (rank-2 R, d = 3): sum_i W_{[n]-i}(R) <= (2/3)||R||^2, i.e. P(exactly one click) <= 2/3 for every SR-2 state;
     equivalently q_n'(t = 1/3) >= -2||R||^2 (slope at the PPT point); equivalently (duality, rank-2 trick) every Z in
     the single-identity sectors has s_1^2 + s_2^2 <= (2/3)||Z||_F^2 (KF2, kf2.py).  FO1 => EP on the pair-traceless
     slice for every n; EP_n => FO1 at d = 3.  Numerics: max exactly 2/3 at n = 2, 3, 4 (d = 3), 1/2 at (n,d) = (2,4)
     (tight), but FO1 FAILS at d = 5: 0.44 > 0.40 (product P_2 (x) |u><u|: 6 - 8/d > 4), so it is qutrit-specific
     (fo1.py).  Rank-free trace-norm versions fail (rank-1 product at n = 2 gives 4/3 > ||Z||_1^2).  Induction by
     conditioning on one pair (separable P_perp, separable P_{=0}) leaves an uncontrolled term (fails on the product
     equality case).  Status: conjecture, n <= 3 follows from Tomar/Wu-Zou EP_3.
233. (1 Nov, 01:22-02:10 EST) FOUR-REPLICA RELAXATION FOR RANK-2 PROJECTORS (subagent, allcopy/rep4/; I re-ran the key cases).
   - Variable Z = twirl(P^(x)4) in C[S_4]^(x)n (d = 3), blocks over isotypic components of S_4 x site stabiliser.
   - With the brief's constraints (Z >= 0, moments, Z <= Tr_4 Z (x) I/2, PT on replica 4 and on replicas 3,4): NOT
     exact (n = 3: -0.387, n = 4: -0.305; with PT versions of the bound and P^2 = P identity: -0.059, -0.043).
   - Adding ONE more valid constraint, the covariance of a replica pair C = twirl(P (x) P (x) |vec P><vec P|) >= 0
     (realign replica 3 ket/bra, walled Brauer B_{3,1}(3) per site; 'QTR1'), makes it exact to solver precision:
     n = 1: 2e-15, n = 2: 8e-10 (3e-9 re-run), n = 3: -3e-9 (C alone with Z >= 0 + moments: -1.7e-8, re-run),
     n = 4: -3e-8 (C alone: -5.1e-8, re-run, 10 s; facially reduced dual: primal -8.5e-12, dual -1.2e-12).
   - Rank-3 controls reproduce the TRUE negative minima (C alone): -1.5, -0.75, -1.375 (attained by I (x) |Phi><Phi|),
     -0.9375 (I (x) |GHZ_3><GHZ_3|) -> the relaxation is not trivially >= 0.
   - Below the endpoint (weight w < 1/2) the relaxation equals the product value (2 - 4w)(1 - w)^(n-1) (n = 3, 4); above
     1/2 it is not exact (w = 0.55, n = 3: -0.187 vs true -0.1505), as it must be.
   - So, numerically: q_n(P) >= 0 for all rank-2 projectors at n = 3, 4 follows from Z >= 0, C >= 0 and the moments
     (a degree-4 SOS-type certificate). n = 5 running. Not yet a proof: a rigorous certificate needs exact arithmetic
     (degenerate optimum, zeros P_1 (x) |psi><psi| force exact kernels; reduced dual not yet strictly feasible).
234. (1 Nov, 02:10-02:25 EST) Checks that finished overnight.
   - Four-replica projector relaxation with ONLY the covariance constraint (Z >= 0, moments, QTR1) at n = 5:
     -7.47e-3 (Clarabel AlmostSolved, 40 its, build 683 s + solve 598 s, 11 GB; residuals 6e-9). So 'C alone' is
     exact for n <= 4 but NOT at n = 5. The full constraint set (LE, PT1, PT2, QTR1) at n = 5 is untested (memory).
   - FO1 at n = 6 (d = 3): max sum_i W_{[n]-i}/||R||^2 = 0.666667 (two starts), still exactly 2/3 (excl/fo1_n6.log).
   - Bosonic sector n = 24 (D = 325): min over 18 starts q/||C||^2 = +9.1e-12 (boslarge_runs.log); n = 30 running.
   - Sent the rep4 subagent the next task: PSD rank-2 (spectrum grid) and general rank-2 C with two letters + covariance
     constraints at n = 3, 4 (Tomar's four-replica relaxation is -1.31e-3 at n = 4 and has no realignment block).
235. (1 Nov, 02:35-02:55 EST) Can Wu-Zou's three-copy PSD proof (arXiv:2608.02647, Thm 1.2 'Pluecker': 3p_3 - p_2 <=
   sqrt(a(u)a(v)) for orthonormal tripartite u, v; local SWAP-parity probabilities of u (x) v) extend to n copies?
   (allcopy/plucker/).  Priority check 02:40: no four-copy or every-n endpoint result posted (BGH 2607.24479 two copies;
   Wu-Zou three copies, PSD and normal C analytically, nonnormal partly; Tomar four copies alpha <= 0.4979).
   - Exact rewriting for orthonormal u, v (any n):  -g(u,v) - 1 = sum_j (9^j - 1)(3 p_{2j+1}(u,v) - p_{2j}(u,v)),
     g(w,w) - 1 = sum_j (9^j - 1) A_{2j}(w), with g = 2^n x (q-form), p_k = P(exactly k local antisymmetric outcomes on
     u (x) v), A_k(w) the same for w (x) w.  PSD endpoint <=> -g(u,v) <= sqrt(g(u,u) g(v,v)).
   - Level-wise extension (3p_{2j+1} - p_{2j} <= sqrt(A_{2j} A'_{2j}) for each j): FALSE at n = 4, exactly:
     u = |0000>, v = |1111> gives 3/8 > 0 (the endpoint holds there: -g = -1).
   - Self terms at n = 4 are exact: g(w,w) - 1 - a sum_k e_k - (2 - a) sum_c e_c = 8(10 - a) p_[4](w (x) w) >= 0
     (k: one-site cuts, c: 2|2 cuts, e = linear entropy).  But the matching cross-term inequality
     -g(u,v) <= 1 + a sum_k sqrt(e_k e'_k) + (2-a) sum_c sqrt(e_c e'_c) is FALSE for a = 0, 0.5, 1, 1.5, 2 (violations
     2 to 3), and the mixed-level version (per-level Cauchy-Schwarz) is FALSE too (+0.92 where the endpoint margin is
     +1.05).  So the Wu-Zou mechanism does not extend in either simple form; the n >= 4 PSD case needs the full
     sqrt(g(u,u) g(v,v)) coupling. DEAD route (as stated).
   - The three-copy sanity check reproduces Thm 1.2 (max violation 6e-17).
   - NOTE: partly a repeat. On 30 Oct (07:07, entry near line 1502, allcopy/plucker/plucker_n.py) the per-pattern
     (+0.95) and per-size (+0.99) splits were already found to fail at n = 4, and summing Wu-Zou over coarse-grainings
     was dead. New tonight: only the exact level-wise counterexample |0000>,|1111>, the self-term shadow identity and
     the per-cut (I1) failure. Check WORKING_NOTES before re-opening a route.
236. (1 Nov, 02:15-02:57 EST) Subagent report on the four-replica relaxation beyond projectors (allcopy/rep4/).
   - GENERAL C: the covariance constraint is ALREADY in Tomar's four-replica relaxation. In his lifting C = Tr_Q|a><b|,
     vec C = (a (x) conj b) contracted with Omega on Q (x) Q, so twirl(Y (x) |vec C><vec C|) is a compression of a whole-
     replica partial transpose of his moments (letters (a,a): X31 with T on {4}; (a,b): X22 with T on {3}; (b,b): X13 with
     T on {1}); lift_identity.py checks this to 1.4e-17. Realigning a replica pair = partial transpose for vector
     letters. His -1.31e-3 at n = 4 stands; our projector relaxation needed the block only because tracing out Q loses it.
     Also his classes cover all letter strings up to replica permutation (his Lemma 3.2), so no further Gram class of
     that kind exists at four replicas.
   - PSD rank 2, unlifted (omega = diag(lam, 1-lam) on its range): exact at lam = 1/2 (n = 3, 4: ~ -1e-8), positive
     and 98-100% of the true minimum elsewhere: n = 4, lam = 0.6/0.75/0.9: 2.29e-3/1.534e-2/3.991e-2 (product values
     2.5e-3/1.5625e-2/4.0e-2). So for each of these spectra q_4 > 0 is certified numerically (lower bound).
   - HERMITIAN rank 2, letter-resolved (herm2.py): letters u, v orthonormal pure; five twirled moment families with
     replica-swap invariance on equal letters, <u|v> = 0 as an operator identity, shared three-replica marginals,
     PT blocks, coupled covariance, |u><u| + |v><v| <= I. Validated at n = 1, 2 (random exact points, q_n to 1e-12).
     EXACT at n = 2 and at n = 3 on all five tested coefficient pairs, including both zeros (0.5,+-0.5) and
     (0.6,0.4) where the unlifted PSD version had a 1.4% gap. Ablation at n = 3: exact without covariance, without
     <= I, or with covariance but no PT (the identities do the work). Genuinely different from Tomar (his lifted
     letters have rank 2 in H, so no replica-swap/orthogonality identities). n = 4 not run (~6k parameters, > 1 h).
   - Sent: n = 4 Hermitian grid (lam, mu) = (1, t), t in {-1, -0.5, -0.25, 0, 0.25, 0.5, 1} after symmetry-reducing
     the identities; then, if it works, four letters (alpha1 perp alpha2, beta1 perp beta2) for general C at n = 3, 4.
237. (1 Nov, 02:57-03:06 EST) FO1 facts re-checked independently (allcopy/excl/fo1_facts.py) and written up as
   allcopy/excl/FO1_NOTE.md: identity (2/3)I - M_1 = (2/3)(rho^G)^(x)n + D, D = sum_{|S|>=2} (2/3)(1-(-1/2)^|S|) M_S
   (max error 6e-17 at n = 1, 2); tight families P_2 (x) |0..0><1..1| and the W-type R = (|W><1..1| + |0..0><W'|)/sqrt n
   give exclusive-click fraction exactly 2/3 at n = 3, 4; the W-type R is on the pair-traceless slice and is a zero of
   q_n, but it is qubit-supported (known zero family). Hand LP: at n = 2, (2/3)I - M_1 is not a nonnegative combination
   of single-copy witness (x) (I - Phi), (2/9)I - Phi_1 Phi_2 and the M_S -> FO1 needs genuinely two-copy input.
   Draft of a 'four-replica notes' folder: allcopy/four_replica_notes_DRAFT.md (not pushed; waits for Hermitian n = 4).
   Subagent running grid_herm4.py (n = 4 Hermitian, t in {-1,1,-0.5,0.5,-0.25,0.25,0}); n = 5 projector QTR1+PROJ solving.
238. (1 Nov, 03:06-03:11 EST) Opposite-sign Hermitian case, every n?  q_n(mu P_u - nu P_v) = 2^-n [mu^2 g(u,u) +
   nu^2 g(v,v) - 2 mu nu g(u,v)] with g(w,w) = sum_{K even} 3^|K| p_K(w (x) w) >= 1 always.  So the uniform bound
   OS_n: g(u,v) <= 1 for orthonormal u, v (equivalently lambda_max of P_{u perp} Q_u P_{u perp} <= 2^-n,
   Q_u = sum_J (-1/2)^|J| I_J (x) Tr_J |u><u|; Costa Rico's 'state inversion' bound) would give the opposite-sign case
   for every n.  It holds at n = 2 (g = 1 - 2(t_1 + t_2)) and n = 3 (numerics: max 0.99999999, = Costa Rico Prop. 3),
   but FAILS at n = 4 (max g = 5.0000000, 8/8 starts) and n = 5 (>= 7) (allcopy/oppsign/os_torch.py).  Also: OS_n is
   equivalent to sum_k [(-1)^{n-k} 5^k - 1] W_k(Y) <= 0 for traceless rank-one Y = |a><x| (W_k = weight with k identity
   sites).  DEAD for n >= 4: the opposite-sign case also needs the full sqrt(g(u,u) g(v,v)) coupling.
239. (1 Nov, 03:12 EST) Projector relaxation at n = 5 with QTR1 + PROJ (P^2 = P identity rows, rank 108):
   -7.4675e-3 (AlmostSolved, 33 its, build 1979 s at low priority, solve 717 s, ~11 GB; residuals 1e-8) vs -7.4711e-3
   with QTR1 alone -> the projector identity adds nothing at five copies. The unlifted projector relaxation with
   {Z >= 0, moments, covariance, P^2 = P} is exact for n <= 4 and not at n = 5. Untested at n = 5: LE, PT1, PT2, QTR2
   (memory), and the letter-resolved (pure, orthogonal letters) form, which is what makes the Hermitian case exact at n = 3.
240. (1 Nov, 03:15 EST) PARTIAL: letter-resolved Hermitian relaxation at n = 4 (subagent, allcopy/rep4/herm4.py, symmetry-
   reduced: 1331 parameters, identity rank 146, 1902 PSD blocks max 72, build 259 s, ~115 s per solve):
   t = -1 (P_u - P_v): -7.5e-8; t = +1 (P_u + P_v): -4.2e-7; t = -0.5: 1.56256e-2 vs local-search min 1.5625e-2 = 1/64.
   Residuals 1e-12..1e-9 (AlmostSolved).  Local-search minima: (1 - |t|)^2/16 for t = -0.5, -0.25 (attained by
   C = e0e0* (x) xx* - |t| e1e1* (x) yy* with x, y products orthogonal at an odd number of the other copies, so u, v
   are orthogonal on an even number of copies and g(u,v) = +1 [corrected 03:24; first written as g = -1]), and
   (1 - t)^2/16 by products for t > 0.  So far the relaxation is exact at n = 4.  Remaining grid points running.
241. (1 Nov, 03:16-03:18 EST) My own re-run of the subagent's true-point validation for the symmetry-reduced Hermitian
   relaxation (validate_herm4.py; logs allcopy/rep4n5/audit_validate_herm4_n{2,3}.log): random orthonormal u, v (complex
   and real), C = (1,-1), (1,0.25), (1,-0.5): parametrisation reproduces the exact twirled moments (1e-16), moments and
   identities exact (1e-15), every PSD block PSD (min eig >= -1e-17; PT/COV blocks sit on the boundary), objective =
   direct q_n(C) to 12 digits, at n = 2 and n = 3.  Grid at n = 4 so far: t = -0.25 gives 3.51575e-2 vs 9/256 =
   3.515625e-2.  Not yet done: true-point validation of the n = 4 build itself.
242. (1 Nov, 03:21 EST) HERMITIAN FOUR-COPY GRID COMPLETE (allcopy/rep4/herm4_n4_grid.log): letter-resolved relaxation,
   C = P_u + t P_v, n = 4, all constraints (ORTH, MARG, PT1, PT2, COV, LE2), primal values c.x:
     t = -1: -7.5e-8 | -0.5: 1.562563e-2 | -0.25: 3.515750e-2 | 0: 6.250001e-2 | 0.25: 3.515890e-2 | 0.5: 1.562519e-2
     | +1: -4.2e-7.   Local-search minima (12 restarts each): 0, 1/64, 9/256, 1/16, 9/256, 1/64, 0 = (1 - |t|)^2/16.
   So the relaxation equals the true minimum to within 3e-6 at every grid point (AlmostSolved, residuals <= 3e-11,
   PSD min eig >= -2e-8). Numerical evidence that the four-copy endpoint holds for EVERY Hermitian rank-2 C (and so
   every normal C); first such four-copy statement (Wu-Zou: normal at n = 3). Caveats: primal values, dual bounds
   requested; n = 4 build not yet validated on true points; grid of ratios, not a single certificate for all t;
   not rigorous (no rounding).
243. (1 Nov, 03:23 EST) Context for 242: the grid values are exactly the conjectured sharp margin
   q_n(C) >= 2^-n (sigma_1 - sigma_2)^2 (first-order-bound paper, main.tex line ~392; local-search evidence 3 <= n <= 10),
   with sigma = |eigenvalues| for Hermitian C: (1 - |t|)^2/16 at n = 4.  Known: n = 2 (FHPV sharp two-factor bound);
   n = 3 Hermitian = Wu-Zou Thm 1.3 (PSD) + Costa Rico Prop. 3 (eq. (56), opposite sign).  So 242 is SDP evidence (a
   lower bound at solver precision, matching the upper bound from explicit operators) for the Hermitian n = 4 case of
   that conjecture, not a new conjecture.  Write-up must say this.
244. (1 Nov, 03:28 EST) Subagent's facial reduction at n = 4 (fr_herm4.py; logs fr_herm4_n4_tp1/tm1.log): three exact
   zero configurations each (t = +1: u = alpha (x) psi, v = alpha' (x) psi; t = -1: u = a (x) b (x) psi,
   v = a' (x) b' (x) psi with a perp a', b perp b') reconstruct in the n = 4 build with residual 1e-17, q = -1e-15,
   moment/identity residuals <= 1e-13, min eig >= -5e-16 -> also a true-point validation of the n = 4 build at zeros.
   Compressing every block to the kernel at these zeros: t = +1 keeps 1513 of 2169 blocks (dimension 10749 -> 6431),
   t = -1 keeps 1826 (-> 7967); reduced solves running.  Per-pattern / per-size Pluecker splits re-run for the write-up:
   +0.947 / +0.942 at n = 4 (four-replica-notes/logs/plucker_n4_*.log), consistent with 30 Oct (+0.95 / +0.99).
245. (1 Nov, 03:38 EST) Hermitian n = 4: checks requested from the subagent (allcopy/rep4/check_n4.py, check_n4.log).
   (b) TRUE-POINT VALIDATION OF THE n = 4 BUILD: two random orthonormal pairs (complex, real), C = (1,-1), (1,1),
       (1,-0.25): reconstruction 1e-17, moments/identities 3e-15, objective = direct q_4(C) to 12 digits, every PSD block
       PSD (min eig >= -4e-18). Passes.
   (a) DUAL BOUNDS (Clarabel AlmostSolved; residual-corrected bound = -b.z - ||A^T z + c||_inf ||x||_1):
       t:      0          0.25       0.5        1           -0.25      -0.5       -1
       -b.z:   6.250001e-2 3.515886e-2 1.562519e-2 -4.36e-7   3.515748e-2 1.562562e-2 -7.7e-8
       resid:  1.3e-6     6.1e-5     5.4e-6     2.2e-5      2.9e-5     1.7e-5     4.8e-6
       corr.:  6.25e-2    3.50e-2    1.56e-2    -3.99e-5    3.51e-2    1.56e-2    -1.09e-5
       True minima (1-|t|)^2/16. So, given exact problem data, the relaxation certifies q_4 >= (1-|t|)^2/16 - O(1e-4) at
       the grid points and q_4 >= -4e-5 ||C||-scale at the two zeros. Solid numerical evidence; NOT an exact certificate
       (residuals 1e-6..6e-5; exactness at t = +-1 needs facial reduction + exact rounding; all t needs one 2x2 certificate).
246. (1 Nov, 03:40-03:48 EST) ONE CERTIFICATE FOR ALL RATIOS (allcopy/rep4n5/lift2.py, mine).  2x2 lifting of the
   herm4 relaxation: variables X = (X11, X12, X22) and E >= 0 with Tr E = 1, every scalar cone row b_r - A_r x lifted
   to the 2x2 / 2m x 2m block [[S(X11), S(X12)], [S(X12), S(X22)]], objective m_uu.X11 + 2 m_uv.X12 + m_vv.X22.
   (x (x) vv^T, vv^T) is feasible for every scalar-feasible x and unit v, so lifted value >= 0 <=> a matrix-valued
   certificate that M(x) = [[m_uu.x, m_uv.x], [m_uv.x, m_vv.x]] >= 0 on the whole relaxation, i.e. q_n(C) >= 0 for
   EVERY Hermitian rank-2 C (all ratios and signs) at once.
   - n = 2: lifted value +4.4e-8 (dual +4.4e-8, residual 3e-7), optimal E mixes the two zero directions.
   - n = 3: lifted value +4.8e-7 (dual +4.7e-7, residual 1.1e-5), 171 s.
   - scalar sanity inside the same build: (1, 0.5) gives 6.25e-2 (n = 2) and 3.125e-2 (n = 3) = (1-|t|)^2/2^n.
   - n = 4: size check running.
247. (1 Nov, 03:57-04:03 EST) FACIAL REDUCTION AT n = 4 (subagent, fr_herm4.py; logs fr_herm4_n4_tp1/tm1.log):
   - t = +1 (RANK-2 PROJECTORS): kernel of all PSD blocks at 3 exact zeros + 2 local-search zeros (all reconstruct to
     1e-17, q ~ 1e-16): blocks kept 1280 of 2169, dimension 10749 -> 5116; 40 null directions of the reduced A removed
     (objective on null(A) 1e-8).  Reduced problem at tol 1e-11: status SOLVED, primal 1.1e-13, dual -9.4e-15,
     ||A^T z + c|| 9.3e-10, MIN EIGENVALUE OF THE REDUCED DUAL BLOCKS 3.2e-4.  => the reduced dual is STRICTLY feasible
     with margin 3e-4 >> residual 1e-9: an exactly roundable certificate that q_4(P) >= 0 for every rank-2 projector
     exists (numerically).  Rigorous version still needs exact problem data (A, c, face) and exact projection.
   - t = -1: 3 exact zeros (a perp a', b perp b' family): kept 1826 blocks (-> 7967), reduced problem AlmostSolved,
     dual -2.1e-14, residual 3.5e-6, min eig reduced dual 2.4e-11: NOT yet strictly feasible (face not small enough;
     more zero families / local-search zeros needed).
   - My controls: above the endpoint (w = 0.55) the n = 4 relaxation gives -0.117 (t = +1) and -0.200 (t = -1), below
     the explicit negatives -0.0182, -0.0405 (rep4n5/audit_above_endpoint.log): not trivially >= 0.
   - Lifted all-ratio certificate at n = 4 (lift2.py): 316k rows, nnz 141M, dense PSD scaling blocks sum k^2 = 801M
     (scalar 51M) -> ~6-20 GB; deferred until the machine is free.
248. (1 Nov, 04:05 EST) Subagent final report (round 3).  Hermitian n = 4: swap identities built into the
   parametrisation (params 205/1217/~6k -> 55/255/1331 at n = 2/3/4; ORTH + MARG rows rank 146, clean SVD cut 0.28 vs
   2.5e-12); n = 4 build 260 s, solve ~2 min, peak 8.4 GB.  Grid and dual table as in 245.  Facial reduction:
   t = +1 strictly feasible (3.2e-4, residual 9.3e-10); t = -1 still degenerate with only the structured zeros (2.4e-11);
   n = 3 BOTH signs strictly feasible after reduction (min eig 2.0e-3 and 5.6e-3, residuals <= 8e-9).
   NOT FEASIBLE HERE: (i) general four-letter version (cross terms twirl(|a1><a2| (x) |b2><b1|) need coupled blocks
   beyond 35 letter-product families: ~5-10k params at n = 3, ~50k at n = 4); (ii) Hermitian n = 5 (6051 params,
   ~0.5M rows, ~1G stored entries, > 20 GB, ~2 h build).  So the GENERAL four-copy endpoint is out of reach with this
   machine and formulation tonight.  Realistic next theorem: rigorous four-copy endpoint for all rank-2 PROJECTORS
   (t = +1 certificate is strictly feasible after facial reduction) via an exact-arithmetic pipeline (rational
   seminormal S_4 irreps + Gram, exact fixed subspaces, exact constraint maps, exact zero kernels, rounding).
249. (1 Nov, 04:09 EST) PUSHED 0529e92 + ecc801a to anshM123/werner-npt-research: new folder four-replica-notes/
   (NOTES.md, CITATION.cff, code/relaxations (subagent's rep4/herm2/herm4/fr/check code + my lift2, audit, ablation),
   code/clicks (FO1), code/three_copy_mechanisms (Pluecker splits, opposite-sign bound), 36 logs) + README row and a
   sentence under 'What is open' (four copies).  Claims stated as numerical SDP bounds; no AI mention; paths clean.
   Not pushed yet: bosonic large-n (n = 30 running), t = -1 facial reduction with local zeros (subagent), exact pipeline.
250. (1 Nov, 04:05-04:10 EST) My constraint ablations of herm4 at n = 4 (allcopy/rep4n5/ablate_n4_*.log); all include
   X >= 0, moments and the built-in swap identities:
     ORTH+MARG only: Clarabel NumericalError (no PSD constraint blocks at all).
     ORTH+MARG+PT:   t = +1: -2.25e-4 (not exact);  t = -1: -1.4e-8 (Solved) EXACT.
     ORTH+MARG+LE2:  t = +1: -0.60;  t = -1: -1.55;  t = 0.5: -0.259 (far off).
   So at four copies the OPPOSITE-SIGN case needs only the whole-replica partial transposes beyond the identities; the
   projector case also needs COV and/or LE2.  For an exact certificate: t = -1 needs S_4 irreps + walled Brauer PT
   blocks only.  Sent to the subagent (it runs its own n = 3 ablations with facial reduction, fr2_herm4.py).
251. (1 Nov, 04:11-04:25 EST) Lifted all-ratio certificate at n = 4 (lift2.py 4): build 264 s, lifted problem 315884 x
   3996, nnz 141M, dense PSD scaling blocks sum k^2 = 801M (max block 144).  The Clarabel solve passed 18 GB and my
   watchdog killed it (PID 102740) as designed.  So at n = 4 the Hermitian evidence stays the seven-ratio grid; the
   single certificate exists numerically only at n = 2, 3.  Possible reductions for later: impose the u <-> v symmetry
   (X22 = swap(X11), e11 = e22) to split each lifted block into +/- sectors (~4x smaller sum k^2), or facially reduce at
   both zero families first.
252. (1 Nov, 04:27-04:45 EST) Denser Hermitian grid at n = 4 (allcopy/rep4n5/herm4_n4_dense_grid.log, all constraints):
   t = -0.9: 6.25108e-4 | -0.75: 3.90637e-3 | -0.1: 5.06256e-2 | 0.1: 5.06253e-2 | 0.75: 3.90750e-3 | 0.9: 6.25126e-4,
   vs (1-|t|)^2/16 = 6.25e-4, 3.90625e-3, 5.0625e-2 (all within 1.3e-6, AlmostSolved).  Together with 242: 13 ratios in
   [-1, 1], every one matching the sharp margin to solver precision.
253. (1 Nov, 04:45 EST) PUSHED adc55d6..2c3e804 (four-replica-notes fixes: section reference, t_i definition, n = 4
   lifted problem out of memory, six more ratios -> 13; README '13 ratios').
254. (1 Nov, 05:03-05:04 EST) Bosonic n = 30 finished: min over 18 starts +2.9e-10 (qubit start).  Large-n table:
   n = 12: 8.0e-15, 16: 5.8e-14, 20: 2.7e-13, 24: 9.1e-12, 30: 2.9e-10 (all from starts near the qubit zeros).
   PUSHED 30cda4e: bosonic-sector-notes Section 3 'Large n' bullet + code/check_large_n.py, check_large_n_formula.py,
   logs/check_large_n.log, logs/check_large_n_formula.log (formula = direct partial traces at n = 5 to 3e-15); README
   row updated.
255. (1 Nov, 05:05 EST) Subagent facial-reduction results at n = 4 (allcopy/rep4/fr2_n4_*.log):
   - t = -1 (opposite sign), structured + 3 local-search zeros (12 zeros incl. new 'inner-interp'/'inner-orth' zero
     families), ALL constraints: SOLVED, primal 3.7e-12, dual -9.8e-15, residual 1.0e-7, MIN EIG REDUCED DUAL 1.9e-3
     -> strictly feasible.  With PT only: Solved but min eig 2.6e-9 (degenerate).
   - t = +1 (projectors), structured zeros, constraint set {identities + COV} ONLY: SOLVED, residual 1.3e-7, MIN EIG
     2.7e-3 -> strictly feasible (better margin than with all constraints, 3.3e-4).  A first run with 12 zeros loaded
     a bad 'zero' file (q = 0.33) and gave NumericalError; fixed in the rerun.
   => At four copies both zero directions of the Hermitian problem have strictly feasible reduced certificates.  An
      exact projector certificate needs only: S_4 Fourier blocks (rational seminormal + Gram), the built-in swap
      identities, ORTH/MARG rows, moments, and the COV (realignment) blocks.
256. (1 Nov, 05:06-05:07 EST) Subagent round 4 report + PUSHED 0b0439d, 35c695b.
   - Zero-generating identity (checked by hand: split J by whether the copy is traced, bilinearity):
     u = a (x) phi, v = a' (x) chi, a perp a' on one copy  =>  q_n(P_u + t P_v) = (1/2) q_{n-1}(P_phi - t P_chi).
     Iterating gives all zero families (t = +1: orthogonal product pairs on 1 or 3 sites, interpolating family; t = -1:
     orthogonal pairs on 2 or 4 sites, a (x) rotated t = +1 zero), all with rational points.
   - Constraint needs for the reduced certificate (min eig reduced dual): t = +1: COV only 2.8e-2 / 5.0e-2 / 2.7e-3 at
     n = 2/3/4; PT only degenerate at n = 3; all 3.3e-4 at n = 4.  t = -1 at n = 4: strictly feasible (1.9e-3) only
     with 3 local-search zeros added -> one zero family still unidentified, not ready for exact work.
   - Exact per-site irreps DONE (python-flint, exact_site.py / exact_maps.py): S_4 algebra (dims, mult) (1,15), (3,15),
     (2,6), (3,3); B_{3,1}(3) highest weights (3,0,-1), (2,1,-1), (2,0,0), (1,1,0); S_3 (1,10), (2,8), (1,1); exactly
     invariant modules, representation checks pass.  Plan: exact variable space, maps modulo primes, rational zero
     kernels, rounding with exact least-norm correction, exact LDL^T.  Estimates: n = 2 pilot 3-5 h, n = 4 2-3 days.
   - Bug found by subagent: parameter vectors saved by one process are invalid in another (degenerate eigh bases depend
     on BLAS threading) -> exact pipeline must use canonical exact bases.
   - MY MISTAKE: lift2 n = 4 (PID 102740) reached ~58 GB PRIVATE memory before my watchdog (which watched the working
     set, 18 GB) killed it; it slowed the subagent.  Watch PrivatePageCount/commit, not the working set.
   - Pushed: notes updated (both zero directions strictly feasible, zero identity, exact-pipeline status), code
     fr2_herm4.py, zero_rot.py, zero_interp.py, exact_site.py, exact_maps.py, logs fr2_n4_*.log (not the discarded run).
257. (1 Nov, 05:09 EST) The zero identity of 256 is the case X_01 = X_10 = 0 of our own one-copy contraction formula
   q_n(t, C) = sum_ij q_{n-1}(t, X_ij) - t q_{n-1}(t, sum_i X_ii) (contraction-notes line 20); notes now say so.
   PUSHED 081e224.  Subagent round 5 (exact n = 2 pilot, PILOT_NOTES.md) running until ~08:30; no heavy jobs from me.
258. (1 Nov, 05:10 EST) PUSHED cd79687 (four-replica-notes: commands for the main runs; ablation logs ablate_n4_*.log).
259. (1 Nov, 05:12-05:26 EST) Lean lifted all-ratio certificate with SCS (allcopy/rep4n5/lift2s.py): same lifted problem
   as lift2.py but assembled with sparse row selections (no Python entry lists; the old version is what blew up to 58 GB
   private) and solved by SCS (first-order, no dense interior-point scaling blocks; direct QDLDL KKT, only 3N + 3
   columns).  Checks: n = 2: primal -6.7e-10, dual -9.3e-10, residual 7e-9 (Clarabel: 4.4e-8); n = 3: solved in 825
   iterations / 32 s, primal 1.3e-8, dual 2.1e-8, residual 4e-7 (Clarabel: 4.8e-7).  n = 4 launched 05:26 (PID 11940,
   BelowNormal) under a private-bytes watchdog (kill above 20 GB).
260. (1 Nov, 05:40 EST) EXACT PILOT CERTIFIED (subagent; allcopy/rep4/exact_pilot_n2.py, exact_core.py,
   PILOT_NOTES.md): exact rational certificate that q_2(P) >= 0 for every rank-2 projector on (C^3)^(x)2, from the
   two-letter relaxation with only X >= 0, moments, identities and covariance blocks.  Exact variable space (55 params),
   identity rows rank 32, 63 PSD blocks (max 18); rational zeros u = a (x) psi, v = a' (x) psi (Cayley-transform rational
   orthogonal matrices), exact kernels, face 355 -> 315 (saturated for K = 3, 4, 6); float reduced dual strictly feasible
   (9.3e-2); rounding to 2^-40 + exact least-norm correction (4.6e-8); identity c = E^T y + sum_k M_k^*(N_k S_k N_k^T)
   EXACT, e.y = 0 EXACT; exact LDL^T of all 51 reduced blocks PSD (smallest pivot 0.121); certificate rationals up to
   ~1200 bits.  Independent exact true-point check (entangled u, v in Z^9): q_2(P) = 2840221/1988018 reproduced term by
   term.  Bug caught: int64 overflow in exact moments (fixed with Python integers).  n = 2 is known; this validates the
   pipeline.  Asked the subagent to continue to n = 3, then n = 4 (report before > 16 GB / 3 h steps).
261. (1 Nov, 06:01-06:04 EST) n = 3 exact pilot CERTIFIED too (subagent; I re-ran BOTH pilots myself: n = 2 4.4 s,
   n = 3 117 s, both end 'CERTIFIED'; logs allcopy/rep4n5/audit_exact_pilot_n{2,3}.log): exact identity, e.y = 0,
   70 blocks exact LDL^T (smallest pivot 1.22e-2), 315/317-bit rationals, independent exact entangled true point
   (q_3 = 1.1192799822...) reproduced term by term.  PUSHED e919d63 (exact_core.py, exact_coreN.py, exact_pilot_n2.py,
   exact_pilot_n3.py, logs, NOTES subsection 'Exact certificates at two and three copies (pipeline validation)').
   Old subagent's context nearly full (964k tokens) -> launched a FRESH subagent for the n = 4 exact certificate,
   briefed from PILOT_NOTES.md (plan M5: data mod primes + rational reconstruction, rounded rational compressions of the
   covariance blocks, exact rotated zeros by CRT, face-reduced float solve ~12 GB, exact 1332 x 1332 correction, exact
   LDL^T, independent entangled check).  Allowed to stop my SCS PID 11940 if it needs the memory.  Notes: EXACT4_NOTES.md.
262. (1 Nov, 05:26-06:25 EST) LIFTED ALL-RATIO CERTIFICATE AT n = 4 (allcopy/rep4n5/lift2s.py, SCS direct, 3311 s,
   2325 iterations, ~13.7 GB private): status solved, primal -6.57e-8, dual +1.82e-9, ||A2^T y + c||_inf 2.5e-6, optimal
   E = [[0.5, 0.113], [0.113, 0.5]].  So one (numerical) matrix-valued certificate shows
   [[m_uu.x, m_uv.x], [m_uv.x, m_vv.x]] >= 0 on the whole n = 4 relaxation: the four-copy endpoint for EVERY Hermitian
   rank-2 operator (all ratios, both signs) at once, to solver accuracy (~1e-5 after residual correction).  SCS lean
   build checked against Clarabel at n = 2 (-9e-10 vs 4e-8) and n = 3 (2e-8 vs 5e-7).  Not exact.
263. (1 Nov, 06:25 EST) PUSHED 45a0be6 (lifted n = 4 all-ratio certificate via SCS in notes + README; lift2s.py + log).
264. (1 Nov, 06:26 EST) Priority check: web searches (four copies / every n, 2026) find nothing new beyond BGH 2607.24479, Wu-Zou 2608.02647, FGP 2607.21367 and old claims (Simon quant-ph/0608250, not accepted).
265. (1 Nov, 07:17-07:29 EST) EXACT FOUR-COPY PROJECTOR CERTIFICATE (fresh subagent, allcopy/exact4/, EXACT4_NOTES.md):
   'n = 4, t = +1: CERTIFIED' -- exact rational certificate that q_4(P) >= 0 for EVERY rank-2 projector P on
   (C^3)^(x)4 (complex P by realification: Re of the twirled moments = average of the true points of P and conj P).
   Data: 1331 params (150 groups), 147 independent equalities (120 moments + identity rows of rank 146... as built),
   face reduction with 11 exact real rational zeros (k1 x2, k3 x2, rotated k1 x2, rotated k3 x2, rotated interpolating
   x3; saturated at 9), exact removal of data-free directions -> 256 blocks (158 COV, 98 X), total dim 1556, max 33;
   float Clarabel 16 its, min reduced-dual eig 0.248; exact correction 1291 x 1291 (6e-5); certificate rationals up to
   1061 bits; exact LDL^T smallest pivot 9.4e-5.  Cross-checks: engine vs exact_coreN at random rational points (objective,
   120 moments, 210 ORTH/MARG images, 10 covariance blocks incl. the largest), 5.17M face numerators recomputed with
   Python ints vs CRT, full rerun reproduces, negative controls rejected.  Bug flagged: exact_coreN.moments_modp can
   overflow int64 at n = 4 (subagent used 27-bit primes with asserted bounds in points4.py; rep4 unchanged).
   MY CHECKS: re-ran verify4.py p_ent p_ent2 -> VERIFIED (identity exact, e.y = 0, 256 blocks PSD, both entangled
   true points: q_4 recomputed from P = c.x(P), E x = e, all face blocks PSD) [rep4n5/audit_verify4.log].  Running 8
   more independent true points (4 generic 'ent', 4 'near' = exact zeros x40 + small integer perturbation, Gram-Schmidt)
   via points4_audit.py, to be checked with verify4.py.  Not externally refereed; computer-assisted.

266. (2026-11-01 07:38) n = 4 PROJECTOR CERTIFICATE PUSHED (e7d8086, four-replica-notes/code/exact4, logs/exact4,
   NOTES Sec. 3 "Exact certificate at four copies", README row + What is open, CITATION keyword; .gitattributes
   *.pkl/*.gz binary).  Theorem (computer-assisted, exact, not refereed): q_4(P) >= 0 for every rank-two projector P on
   (C^3)^(x)4.  My audit: verify4.py VERIFIED at 8 exact true points (p_ent, p_ent2, a_ent1-4, a_near1 q=2.4e-7,
   a_near4 q=6.4e-5); a_near2/a_near3 stopped in points4_audit ("not enough primes", fixed prime list too short for
   x40 integers) = capacity, never checked.  Repo copy of verify4.py reads facedata4r.pkl.gz (13 MB) and gives the same
   VERIFIED output (paths repointed ../rep4 -> ../relaxations).  Priority check 07:37: BGH 2607.24479 abstract has no
   n = 3/4 claims (gamma_k windows + conditional block result); Clarisse QIC 6, 539 (2006) = numerical 4-copy evidence
   only (cited as [Cl]); nothing else found.
   NEXT: opposite-sign (t = -1) exact certificate at n = 4 -> needs a rational parametrisation of the local-search
   zero family; then the exact lifted all-ratio certificate (every Hermitian rank-two C at four copies).

267. (2026-11-01 07:48) THE "UNIDENTIFIED" t = -1 ZERO FAMILY AT n = 4 IS THE QUBIT SPIN-FLIP FAMILY.
   8/8 fresh local-search zeros of q_4(P_u - P_v) (allcopy/rep4n5/tm1_zeros.py seeds 200-207, 5 s each) satisfy:
   rho^u_i + rho^v_i = projector of rank 2 at every site (so u, v lie in Q_1 (x) .. (x) Q_4, Q_i 2-dim; leak <= 2e-7),
   the full-weight Pauli part of P_u - P_v vanishes (<= 8e-18), and |<v, Y conj(u)>| = 1.000000 with Y = sigma_y^(x)4
   in the Q_i bases, <u, Y conj u> = 0 (tm1_qubit.py, tm1_analyze.py).
   LEMMA (qubit sector, proof): for C supported on (x)Q_i (dim Q_i = 2), C = sum_mu c_mu sigma_mu,
     ||Tr_J C||^2 = 2^n sum_{mu: mu_J = 0} 2^{|J|} |c_mu|^2, so q_n(C) = 2^n sum_{mu in {x,y,z}^n} |c_mu|^2 >= 0,
   zero iff C has no full-weight Pauli component.  The spin flip v = J^(x)n conj(u) (J = sigma_y K) has full-weight
   correlations (-1)^n times those of u.  Hence: n even: P_u - P_{Jbar u} is a zero whenever <u, J^(x)n conj u> = 0;
   n odd: P_u + P_{Jbar u} is a zero for EVERY u in the qubit sector (u perp J^(x)n conj u automatically).
   The twirled relaxation point x(P) is invariant under local unitaries, so Q_i = span(e0, e1) WLOG.  Real integer
   points: Y|x> = (-1)^{w(x)} |xbar> (real); u^T Y u = 2 sum_{pairs {x, xbar}} (-1)^{w(x)} u_x u_xbar = 0 is solvable
   over Z by fixing one pair; v = Y u.  Contains k4, inner-orth (and k2 with psi maximally entangled); k2 with general
   psi is a different component (T_u = T_v but not a spin-flip pair).
   Float FR test at t = -1 with structured + real/complex spin-flip zeros running (rep4n5/fr_tm1_qubit.py).

268. (2026-11-01 08:17) t = -1 FACE AT n = 4 WITH SPIN-FLIP ZEROS (rep4n5/fr_tm1_qubit.py, log fr_tm1_qubit_n4.log):
   zeros k2 x2, k4 x2, inner x4 (structured, real) + 6 REAL spin-flip zeros (+4 complex for a check), all q ~ 1e-16.
     structured only, all constraints:  AlmostSolved, min eig reduced dual 2.1e-10 (degenerate, as before)
     + 6 real spin-flip, all:           Solved, min eig 2.2e-3, rows 81541 -> 38272 (same face as the local-search run)
     structured only, COV only:         Solved, min eig 5.4e-10 (degenerate)
     + 6 real spin-flip, COV only:      Solved, min eig 3.9e-2 (STRICTLY FEASIBLE, X + identities + COV only)
     + 6 real spin-flip, PT only:       Solved, min eig 2.3e-9 (degenerate)
   Complex spin-flip zeros lie on the face of the real ones (max |N^T W(x) N| = 4.9e-16) -> real integer zeros suffice.
   => the exact t = +1 pipeline (exact4: X + identities + COV) carries over to t = -1 with objective
      (fu + fv - 2 fuv)/16 and zero kinds k2, k4, inner, spin-flip.  SUBAGENT (the one allowed) launched 08:15 to build
      it in allcopy/exact4m (log EXACT4M_NOTES.md).  Me: lifted all-ratio FR test (rep4n5/lift_fr.py COV), lifted face
      = (w+ (x) K+) + (w- (x) K-) per block.

269. (2026-11-01 09:03) t = -1 EXACT CERTIFICATE (subagent, allcopy/exact4m, EXACT4M_NOTES.md) + my audit -> PUSHED
   e2855b5 (four-replica-notes/code/exact4m, logs/exact4m, NOTES Sec. 3 "Zeros on qubit subspaces" + "Exact certificate
   at four copies: opposite signs", README).  THEOREM (computer-assisted, not refereed): q_4(P_u - P_v) >= 0 for all
   orthonormal u, v.  With e7d8086: q_4(P_u +- P_v) >= 0 (equal-modulus Hermitian rank-2 at four copies).
   Data: 16 zeros (k2 x2, k4 x2, inner x4, sf x8), face X 709->493, COV 5028->4119 (saturated with 4 sf), 272 blocks
   (largest 32), float min eig 0.09999, exact 1298 x 1298 correction, entries <= 605 bits, min pivot 3.96e-4.
   My audit: verify4m.py VERIFIED at p_ent, p_ent2 + 5 fresh points (b_ent1-3, b_nsf1-2); b_nin1, b_nk21 still running.
   Also pushed: qubit-sector lemma, check_spinflip_zeros.py (n = 2..5), tm1_* scripts + logs, fr_tm1_qubit log.
   NEXT: all-ratio lifted certificate (every Hermitian rank-2 C at four copies): lift_fr3.py ((+-) coordinates,
   data spans, faer) running.

270. (2026-11-01 09:12) ALL-RATIO LIFTED CERTIFICATE, FACIALLY REDUCED: STRICTLY FEASIBLE (rep4n5/lift_fr3.py, log
   lift_fr3_n4_cov.log; PUSHED 6c2fefc).  (+-) coordinates Y+- = X11 +- 2 X12 + X22, Z = X11 - X22; block k reduced to
   [[N+^T W(Y+) N+, N+^T W(Z) N-], [N-^T W(Z) N+, N-^T W(Y-) N-]] and cut to data spans V+ (+) V-; faces from 11 t=+1 and
   14 t=-1 zeros; COV only.  2941 total dim, 394 blocks (largest 65), 29495 rows, nnz 25.5M (76M in X coordinates).
   Clarabel faer (qdldl blew 18.8 GB): Solved 10 iters, primal 4.5e-11, residual 3.8e-10, MIN EIG LIFTED DUAL 9.24e-4,
   0/394 blocks below 1e-6, ++ parts 1.0e-3, -- parts 4.7e-3, E-dual 0.  -> exact rounding should work.
   SUBAGENT (the one allowed) launched 09:09 to build it exactly in allcopy/exact4L (EXACT4L_NOTES.md): data F+ (exact4),
   F- (exact4m), new cross data G_k = N+^T W_k N-, d = (fu - fv)/16, identities c+/4, c-/4, d/2 with e.y = 0.
   t = -1 audit complete: verify4m VERIFIED at 9 points (b_nk21 q 5.1e-6, b_nin1 q 1.8e-8 added; PUSHED 65ba9b0).
   Priority re-check 09:10: Costa Rico 2310.05726 (2-distillability bound, no n >= 4 claim), Wu-Zou 2608.02647 (three
   copies: PSD and normal rank-2) -> four-copy results new to our knowledge.

271. (2026-11-01 09:31) Idea log (not pursued yet).  (a) Compression conjecture (compression-notes) + qubit-sector lemma:
   compressing every copy to a plane keeps rank <= 2 and lands in the qubit sector, where q_n = 2^n x (full-weight Pauli
   weight) >= 0.  So "compression for Hermitian C" alone would give the Hermitian endpoint for every n.  Per-copy
   condition (basis {w, e2, e3} at copy 1, C = sum |x><y| (x) C_xy, q = q_{n-1}):
     q_n(C) - q_n(Pi C Pi) = (1/2) q(C_11) + 2 sum_{y=2,3} q(C_1y) - q(C_11, C_22 + C_33)   (Re of the bilinear form).
   (b) General C via the swapped form: q_n(C) = sum_ij s_i s_j <b_i (x) a_j| W~ |b_j (x) a_i>, W~ = (x)(I - F/2) > 0
   (positive definite); the Hermitian EP is |<.,.>_W~| <= product of W~-norms of DIFFERENT vectors, so plain
   Cauchy-Schwarz does not apply (fails by 2^n on orthogonal products).
   n = 5 two-letter relaxation: 6051 parameters, 616 X blocks (max 20); COV build probe running (rep4n5/size_n5.py).

272. (2026-11-01 09:52) THEOREM 3 PUSHED (6cb4510): q_4(C) >= 0 for EVERY HERMITIAN C of rank <= 2 on (C^3)^(x)4
   (computer-assisted, exact, not refereed).  Subagent allcopy/exact4L (EXACT4L_NOTES.md): exact cross data G_k =
   N+^T W_k N- (vanish at all 27 zeros; ranges inside the two scalar spans -> lifted blocks live on V+ (+) V-, 1556 +
   1564 = 3120 dims, 286 blocks, largest 65); float solve needed per-group whitening (plain/colscaled: NumericalError);
   min normalised lifted dual eig 9.6e-4; three exact corrections 1291/1298/1301; all 286 blocks PSD by exact LDL^T
   (min pivot 1.1e-5); entries <= 1056 bits.  verifyL.py 77/77; MY AUDIT (rep4n5/verifyL_audit.py, 8 fresh points incl.
   6 near-zeros x 11 ratios incl. (1000, +-999)): 88/88 VERIFIED; crosscheck 15.2M cross numerators; negctl rejected.
   Docs: FOUR_COPY_THEOREMS.md (Theorem 3 section), NOTES, README intro/row/What is open.
   Still open: non-Hermitian C at four copies (full four-copy endpoint), every n.  n = 5 probe still building COV.

273. (2026-11-01 09:54) DEAD: reducing general rank-2 C to Hermitian parts.  q_n(C) = q_n(H1) + q_n(H2) exactly
   (H1 = (C + C^+)/2, H2 = (C - C^+)/2i; the cross terms cancel because B^(x)n is Hermitian-preserving and self-adjoint),
   and H1, H2 have inertia <= (2, 2).  But q_2 is NOT >= 0 on inertia-(2,2) Hermitian operators: local search
   (rep4n5/inertia22.py) finds q_2 = -2 at H = P_u1 + P_u2 - P_v1 - P_v2 (4 of 6 restarts).  So the coupling H1 + i H2
   of rank 2 is essential; non-Hermitian four copies stays out of reach (four-letter relaxation, ~50-100k parameters).

274. (2026-11-01 10:13) Final sync of the all-ratio certificate pushed (63a0bed: final verifyL.py, rerun byte-identical,
   near-zero 42/42, three negative controls FAIL, affineL.py = 43 lifted diagonal functionals vanish on E x = e).
   Monogamy corollary of Theorem 1 added (1f5c1e7): for psi on qubit R + four qutrits with psi_R = I/2,
   (9/16) sum_{|J|=1} c_J + (3/8) sum_{|J|=3} c_J <= 27/64 + (3/8) sum_{|J|=2} c_J  (c_J = HS correlation of R with J).
   n = 5 float probe (herm4 dense maps) killed by my watchdog at 9.0 GB while building COV maps -> float herm4 cannot
   reach n = 5 here.  Estimate via GL(3) multiplicities: n = 5 COV class blocks ~60-150, so the lean exact engine
   (engine4.VarSpace(A, n) is n-generic) may fit.  SUBAGENT (the one allowed; exact4L subagent completed) launched
   10:12 on FIVE COPIES, projectors: stage A sizes (kill > 20 GB or block > 250), stage B float FR with all zero
   families incl. odd-n spin flips (kill if value < -1e-6 or degenerate after 2 rounds), stage C exact certificate.

275. (2026-11-01 10:19) Paper draft (NOT pushed; for the user to review): distillability/four_copy_tex/main.tex/.pdf,
   8 pp, tectonic (tools/tectonic/tectonic.exe), one 2.9 pt overfull box.  "Four-copy undistillability of the qutrit
   Werner state against Hermitian test operators of rank two": Theorem (q_4(C) >= 0, Hermitian rank <= 2), relaxation
   + validity lemma, realification, contraction lemma, qubit-sector lemma + spin-flip corollary, one-sign and lifted
   certificates (table of sizes), checks, monogamy remark, what is open.  No AI mentions (user owns any AI note).
   Sent to the user via SendUserFile.

276. (2026-11-01 10:20) PLAN (after the five-copy stage results): SHARP MARGIN at four copies for Hermitian C,
   q_4(aP_u + bP_v) >= (|a| - |b|)^2/16 (open margin conjecture of first-order-bound/, Hermitian case, n = 4).
   Same-sign quadrant (ab >= 0): lifted objective - eps-/16 >= 0 subject to the lifted constraints + eps+ >= eps-.
   Minimisers: one fixed pair u = e0 (x) x(x)x(x)x, v = e1 (x) x(x)x(x)x (product x): q_4 = (1/2)(1-t)^2 q_3(P_psi) =
   (1-t)^2/16 for EVERY t, so the optimal lifted points are x_kp (x) ww^T, w in the quadrant, plus the t = +1 zeros at
   w+.  x_kp is a t = +1 zero, so W(x_kp) N+ = 0 and the lifted block there is [[0, 0], [0, (a-b)^2 N'-^T W(x_kp) N'-]]:
   the -- part must use N'- = kernel of W_k at x_kp only (NOT the t = -1 face, whose zeros are outside the quadrant).
   Opposite quadrant (ab <= 0): margin (a+b)^2/16 = eps+/16, minimisers e0 (x) x vs e1 (x) y, x, y products orthogonal
   on an odd number of the other copies.  Two lifted certificates, float test first (lift_fr3-style, faer).

277. (2026-11-01 10:25) PIVOT TO UNIVERSAL (user asked why not pursue an every-n proof).  Five-copy subagent stopped
   before running anything (exact5/EXACT5_NOTES.md; sizes5.py written, not run).  Correction to my own claim: the
   notes do NOT reduce every n to one finite statement (F3 is "for all m"; binary merger is one-copy only and does not
   imply F3; one-step congruence induction fails, Sec. 11).
   DEAD (10 min): GLOBAL COMPRESSION GC (planes at every copy at once, then the qubit-sector lemma).  n = 2
   (rep4n5/global_compress.py): never violated, but VACUOUS: for random C the best planes give q(Pi C Pi) ~ 0.001-0.005
   vs q(C) ~ 0.6, and ~0 near zeros, so GC is as hard as EP itself (no leverage).
   NEXT: compression conjecture QC (with EP_3 known, QC_n for all n gives every n by induction): look for a provable
   variant; literature scan for every-n techniques (tensor-stable positivity etc.).

278. (2026-11-01 10:30) DEAD (20 min): ALIGNMENT route.  Exact reformulation (checked): EP_n <=> B(psi, phi) =
   <psi (x) phi| F_q (x) Wt |psi (x) phi> >= 0 for all psi, phi in C^2 (x) (C^3)^(x)n, Wt = (x)(I - F_i/2) > 0 (positive
   definite!), i.e. B = |xi00|^2 + |xi11|^2 + 2 Re <xi01, xi10>_Wt, xi_ab = psi_a (x) phi_b.  Cauchy-Schwarz sufficient
   condition max_U (|xi00|^2 + |xi11|^2 - 2|xi01||xi10|) >= 0 FAILS at n = 1 (B = 0.10, value -0.095; rep4n5/
   alignment_cs.py); padding with product states transports the failure to every n.  Lesson: the inequality is tight
   on large zero sets, so lossy steps (CS, AM-GM, compressions) cannot work; a universal proof must be exact on them.
   Also noted: projector form q_n(P_V) = (8/3) sum_mu [ (1/2) q_n(T_mu) + 2^{-n} Tr((T_mu (x) T_mu) (x)(2I - F_i)) ],
   T_mu = Pauli components of span(v0, v1) (each an opposite-sign equal-modulus operator); sum_mu T_mu (x) T_mu =
   (P_V (x) P_V)(2F - I)/4, so the extra term is again the Plucker split.
   DECISION: the five-copy EXACTNESS test is the gate for any universal proof from our certificate framework (if the
   two-letter relaxation fails at n = 5 the framework is finite-n only).  Relaunch subagent for stages A-B only (9 GB).

279. (2026-11-01 10:33) Certificate structure (rep4n5/term_breakdown.py on exact4/cert4.pkl): at p_ent, a_ent1, a_near1
   the terms Tr(S_k F_k(x)) are spread over all 256 blocks (245 at the near-zero): COV ~71% (uv 31-34%, uu/vv ~20%
   each), X ~29%; top block 9-14%.  No concentration -> no hidden few-term inequality in this certificate (the analytic
   centre spreads weight; a sparse-certificate search would be a separate, larger project, worth it only if n = 5 is
   exact).  Universal attempts today: GC (vacuous), alignment (fails at n = 1), certificate structure (diffuse).
   Gate: five-copy exactness test (subagent, stages A-B, 9 GB cap) running.

280. (2026-11-01 10:35) DEAD (10 min): SHADOW-INEQUALITY LP (rep4n5/shadow_lp.py).  Positive rank-2 C = Tr_q psi psi^*:
   q_n is linear in the purity profile of psi; LP over Rains shadow inequalities + complement symmetry + purity bounds
   (S_n-symmetric, O(n) variables): min q_n = 0 at n = 1, 2 (so the two-copy endpoint for POSITIVE C follows from shadow
   inequalities alone), but -0.75 at n = 3, -0.375 (4), -1.875 (5), ...; adding the qubit Bloch constraint
   P(J u q) >= P(J)/2 and the projector condition P(q) = 1/2 changes nothing.  Purity profiles cannot see the endpoint
   from three copies on.

281. (2026-11-01 10:39) Five-copy gate, stage A (subagent, exact5/EXACT5_NOTES.md A1): 6051 parameters, 251 groups; float64
   tree exact at n = 5 (2^51.2 < 2^53); COV 816 class blocks, largest 144, total dim 16164, svec rows 331574
   (n = 4: 385 / 72); feasible only with streaming (tree 14 GB / face data 23 GB if not streamed).  No kill; stage B
   (float FR exactness test, t = +1) next, checkpoint after the face.

282. (2026-11-01 10:40) Literature: Muller-Hermes-Reeb-Wolf (arXiv:1502.05630) reduce nontrivial tensor-stable positive maps to a
   one-parameter family (implies NPT bound entanglement if affirmative); no nontrivial ones from/to M_2 (cf. our
   qubit-sector lemma).  No technique for proving tensor-stable 2-positivity of a specific map -> nothing to borrow.
   Idea noted (not pursued): matrix-valued induction on Q_n(C) = [q_{n-1}(C_ab, C_cd)] (9 x 9) needs a cone stable under
   n -> n+1, but the recursion couples all 81 sub-blocks, the same growth as the bond-operator cones of Sec. 9.

283. (2026-11-01 10:54) Five-copy gate, stage B progress (exact5 B1-B2): new hat engine (per-site matrix units, modular +
   CRT, checked against the n = 4 moment route), cached exact variable space, depth-first tree into sorted targets
   (checked), exact linear data (253 equalities, identity rank 252 = float).  25 exact zeros of q_5(P_u + P_v) (k1,
   k3, k5, rotations, interpolating from n = 4 t = -1 zeros incl. spin-flip, and odd-n spin flips sf5), each with
   q_5 = 0 from the 243 x 243 matrix and objective exactly 0; entangled test points c.x = q_5 exactly.  Next: face,
   streamed face data, float solve (verdict).

284. (2026-11-01 11:02) Five-copy gate B3: exact face from the 25 zeros (face5.py, 370 s, 3.9 GB): X 2743 -> 1647, COV 16164 ->
   11786 (largest kernel 97), exact integer kernels, W N = 0 checked.  Waiting for face data / spans / float solve.

285. (2026-11-01 11:14) Five-copy gate: 32-zero face = 25-zero face (saturated; k2sf3/k3i2 families add nothing).  Face data
   (804 COV blocks, max r 97, 13.2 GB memmaps on disk) + u<->v symmetry reduction (sym5/solve5s) in progress.  Memory
   incident: two workers reached 6.2 + 5.1 GB with 1.1 GB free; told the subagent to keep one worker, < 8 GB total;
   now ~7 GB python, 6.3 GB free.  Stopped three stale waiters on the killed size_n5 probe.

286. (2026-11-01 11:22) Five-copy B5: memory leak found (closure cycle in tree5.images_sorted kept ~220 MB per chunk alive);
   fixed (rec = None + gc), one worker, flat ~1.3 GB, own watchdog 3.5 GB, vv maps skipped thanks to the u<->v
   reduction.  sym5: swap S exact (S^2 = I, S^T c = c, E x = e invariant, x(v,u) = S x(u,v) at test points).  Face
   data recomputing; waiting for spans + reduced solve (verdict).

287. (2026-11-01 11:53) Five-copy B6: face data done (one worker, 1.5 GB); face is S-invariant (25 zeros + 25 swapped zeros give
   the same face); span reduction 8773 -> 2504 (276 blocks, largest 60, 27414 svec rows); symmetric problem 3287
   coordinates, 147 equalities, nnz 32.9M -> direct Clarabel solve fits.  Waiting for the solve = VERDICT.

288. (2026-11-01 11:54) Five-copy: first symmetric solve (solve5s.py --fixnull, Clarabel faer) died after 7 iterations (exit -1,
   peak private 8.63 GB; pcost/dcost drifting to 1e9-1e13: bad scaling).  Subagent iterating (whitening as in certL).

289. (2026-11-01 12:04) Five-copy B7: Clarabel KKT fill exceeds the 8 GB cap (full problem > 7.3 GB at the first factorisation;
   X + COV uu alone 3.9-4.4 GB) -> SCS (solve5scs.py).  Null directions: 101 below 1e-14 (gap to 3.2e-13), objective
   component 2.6e-9 relative (c orthogonal to them).  Waiting for the SCS solve = verdict.

290. (2026-11-01 12:16) Five-copy B8: custom dense-Schur IPM (ipm5.py: HKM + Mehrotra, N x N Schur, memory = data + 2 N^2);
   affine_reduce removes block directions that vanish on E x = e (lossless).  Validated on the certified n = 4 t = +1
   problem: 21 iterations, value ~1e-12, smallest dual eigenvalue 0.323 (Clarabel 0.248).  Next: n = 5 = verdict.

291. (2026-11-01 12:18) Five-copy IPM (run5ipm.log) after 14 iterations: pobj -1.9e4, -6.2e4, -1.9e5, -5.3e5 (x3 per iteration),
   mu rising 0.7 -> 16, dres stuck at 27, pres ~1e-2, gap 1.0: signature of an INFEASIBLE REDUCED DUAL (reduced primal
   unbounded).  If confirmed: no value-0 certificate supported on the face => either the two-letter relaxation is NOT
   exact at n = 5 (like the one-letter one, -7.47e-3) or a numerical/face problem.  Not a verdict yet.

292. (2026-11-01 12:19) Five-copy IPM diverged completely: iteration 20 pobj -1.8e11, mu 4.8e6, dres stuck at ~27 from the first
   iteration.  Two readings: (a) no certificate on this face (relaxation not exact at n = 5) or (b) setup issue (e.g. c
   has a component no remaining constraint sees after the affine reduction -> trivially unbounded).  dres frozen from
   iteration 0 fits (b) at least as well.  Subagent diagnosing; no verdict.

293. (2026-11-01 12:29) User: subagent on the 2nd likeliest outcome, me on the 1st; finish today.  Unblocked the subagent (its
   waiter on the killed run was stuck; stopped bwkkqfl8o).  SPLIT: subagent = genuine non-exactness (add LE2 / PT1 /
   PT2 at n = 5 with the lean engine; extract a recession direction d of the reduced problem and see which full blocks
   it violates; exact5/obstruction/).  Me = setup bug: dual linear infeasibility is impossible by construction (null
   directions are added as equalities, affine reduction is lossless), so I test (A) validity of the FINAL IPM input at
   true points (p_qent, p_bent, zeros) and (B) ipm5 on the trivially certifiable objective sum_k F_k^*(I)
   (rep4n5/check5_setup.py, running).

294. (2026-11-01 12:39) Setup branch CLOSED: no bug.  check5_setup.py + scale-aware recheck: the final IPM input is valid at true
   points (p_qent worst lambda_min/scale -2.1e-13, p_bent -1.2e-16; zeros: all blocks ~1e-19 = 0; my first metric
   lambda_min/max|F_k| was noise/noise on vanishing blocks -> a false alarm, corrected); ipm5 converges on the trivially
   certifiable objective (14 it, gap 2.4e-9).  => the n = 5 divergence is GENUINE: on the 25-zero face the reduced
   X + identities + COV problem has no nonnegative certificate; no attained value-0 certificate for that relaxation at
   n = 5 (either value < 0 or non-attainment).  Subagent: recession direction + LE2/PT to see if exactness returns.

295. (2026-11-01 12:49) Subagent C1: improving RAY of the reduced n = 5 problem, min c.d = -0.0465 (|c| = 1, trace-normalised
   blocks; primal/dual agreement 2.5e-7, residuals 1e-9 / 1e-6): the reduced X + identities + COV problem on the
   25-zero face is unbounded below => no certificate there.  Next: save d, find which full blocks it violates, add
   LE2 / COV2 (double covariance) / PT.

296. (13:05) Subagent C2: the n=5 improving ray d is cut by PT1uuuv3 (partial transpose of the v replica of X_uuuv, -0.516); LE2, other PT1 blocks, COV do not cut it. d is a ray of the FACE-REDUCED problem only: xbar + t d violates the full X and COV blocks at first order (t = 1e-4), so the n=5 obstruction is not yet an obstruction of the original relaxation. Next (subagent): add PT1uuuv3, rerun ray problem + IPM.

297. (13:16) QC attack (rep4n5/qc_attack.py, qc_zeros.py, qc_adv.py). Block-Gram identities verified (q_n = Tr Q rhoG, Delta = Tr Q(rhoG - sigma_w), sigma_w = Pbar(x)P - (1/2)|vec Pbar><vec Pbar|). Exact form: Delta_s(w) = sum_{l perp w}[q(X_wl) + q(X_lw)] + (3/2) q(X_ww - T_s/3) - (1/6) q(T_s), T_s = Tr_s C; also q_n(C) = Tr Q(I - P_Phi) - (1/6) q(T_s) with the first term >= 0 by EP_{n-1}. Zeros (random-start minimisation): n=2 24/24 local ranks [2,2]; n=3 27 x [2,2,2] + 3 x [3,3,2]; none full rank at every copy; R1 gives Delta = 0 at all. DEAD rules (adversarial (1+1)-ES, n=2): R1 (w minimising ||<w|C|w>||, best copy) -0.050 q_2; R1g (global smallest diagonal block) -0.016 q_2; ORD (diagonal part alone, max over s,w) -0.034 q_2. Structural (proved): at a hypothetical first zero (t* < 1/2) every rank-2 filter K C L at any copy has q^{t*} > 0 (qubit-site formula with margin (1-2t*)), so QC fails at every (s,w) there. QC_n implies EP_n (given EP_{n-1}) but a proof of QC_n must itself exclude first zeros: no shortcut. (Not claimed: EP_n implies QC_n.)

298. (13:20) QC: rule TH (w = bottom eigenvector of Herm part of Theta_s[b,a] = q(X_ab, T_s); Tr Theta_s = q(T_s); any w with Re q(X_ww,T_s) <= 0 gives Delta >= (3/2) q(X_ww) >= 0) DEAD: -0.070 q_2 at q_2 = 0.40. Long R1 run confirms -0.050 q_2. All explicit QC rules now dead (R0, top-eig M_s, basis averages, angular Gaussian, R1, R1g, ORD, TH); failures are at generic points (q_2 ~ 0.4), not near zeros. QC branch closed as a proof route; keep the structural facts (items 297-298).

299. (13:25) Hermitian worst-case reduction (rep4n5/herm_worst.py): beyond the endpoint, min over rank-2 of q^t_n/||C||^2 vs the Hermitian-restricted min. n=2: equal (1-2t) at t = .52,.55,.6,.7 (Hermitian |00><00|-|11><11| attains it). n=3: global min 1-2t (P (x) |00><11|, non-Hermitian, full-weight factor) but best Hermitian found = (1-2t)(1-2t/3+t^2) (P (x) |y><y|, y maximally entangled): gap 3.1e-3 at t=.52. So the worst case is NOT Hermitian at n=3 just past the endpoint; no reduction of the full four-copy problem to Theorem 3 along these lines. (At t=.7 the 8-start general search missed a lower Hermitian point: searches there unreliable.) Side pattern: min_n(t) = 1-2t near t=1/2+ for n = 1,2,3.

300. (13:32) Subagent C3: face-reduced PT1uuuv3 data built exactly via the S_3 symmetry of replicas 0-2 (143 classes, face dim 153, 56 blocks, valid at p_qent/p_bent, |F| <= 6.5e-12 at zeros). Next: rerun the ray problem with this block.

301. (14:00) Subagent C4: with all five PT1 blocks the n=5 ray shrinks (min c.d -0.0465 -> -0.0183) but survives; screening: PT2 (two-replica partial transposes uuuv01/03, uuvv01/23/02) cut it, LE2 never does. Note (subagent): a ray means NO attained certificate at all, more zeros cannot help. Next: exact PT2 data, ray problem with PT1 + PT2.

302. (14:00) Certificate families via full twirl (rep4n5/decomp_lp.py, dps2_twirl.py). W_n = |Omega_2><Omega_2| (x) R^(x)n is invariant under V (x) conj V and U_s (x) conj U_s, so P, Q of a decomposition W = P + Q^Gamma twirl into span{I, P_Omega} per site: decomposability is an LP on {Omega, perp}^{n+1}. Result: W_n is NOT decomposable for any n = 1..10 (min shift 1/7 at n=1, matches a direct 36x36 SDP; 0.2354 at n=10). One-sided DPS level 2 (bosonic extension B -> B B + PPT_B + PPT_BB), twirled into the walled Brauer algebra B_{1,2} per site (validated against a direct 216-dim SDP: -0.5 and -0.06313 reproduced): certifies n=1 only with BOTH PPT conditions (-2.4e-13); n=2: -0.0288, FAILS. Dead as a uniform family.

303. (14:02) Priority re-check (web, extended): no claim of the four-copy endpoint (general rank two) or of all n. Found: 2607.24479 (two copies, all d; k-copy windows gamma_k below the endpoint), 2607.21367 (two copies), 2608.02647 (three copies first open layer), our repo indexed with Theorem 3 described correctly; quant-ph/0608250 (old all-n claim, disputed). openai/math code search needs sign-in: not re-scanned today.

304. (14:09) Subagent C5: compressed exact PT2 data: uuuv01 face 8, uuuv03 face 8, uuvv02 face 94 (27 blocks), all valid at zeros (<= 2e-9) and test points; uuvv01/23 building; then ray problem with PT1 + PT2.

305. (14:14) Five-copy OPPOSITE-SIGN zero catalogue (rep4n5/tm1_zeros5.py; data tm1_zeros5_s11_real.npz, tm1_zeros5_s12.npz): 70/70 local searches (40 real, 30 complex) end at zeros of q_5(P_u - P_v) (<= 2e-15), in exactly two classes: (a) factor-out, local ranks (1,2,2,2,2): u = e (x) u2, v = e (x) v2 with (u2, v2) a four-copy spin-flip opposite-sign zero (q_5 = q_4/2), 40 hits; (b) nested contraction, local ranks (2,2,3,3,3), split with orthogonal factors at two copies (q_5 = q_4(P+P)/2 = q_3(P-P)/4), 30 hits. No new family at five copies: a t=-1 face at n=5 can be generated from n<=4 data.

306. (14:16) PUSHED d81d4db: plane-class corollary of Theorem 3. q_4(C) >= 0 for every rank-two C with range and co-range in one plane (every normal C, also e.g. |u><v| with u perp v in V), via q_n(C) = q_n(Re C) + q_n(Im C) [WZ Cor. 6.2] and Re/Im = Y((M +- M*)/2...)Y* Hermitian rank <= 2. check_plane_class.py PASS (3.6e-16). README + FOUR_COPY_THEOREMS updated. Open at four copies: range and co-range different planes (Re/Im then rank 4, inertia (2,2): no reduction).

307. (14:19) Subagent C6: + PT1 + PT2{uuuv01, uuuv03, uuvv02}: ray min c.d = -0.01143 (sequence -0.046, -0.036, -0.018, -0.011). Remaining PT2 uuvv01/23 cut the new ray only mildly (-2e-4); LE2, PT2uuuu01, PT1uuuv3 do not cut; COV2 screening started. Five-copy t=-1 structured starts (tm1_zeros5_struct.py: symmetric, GHZ-like, bond-2 MPS): only the two lifted families; symmetric starts stop at positive local minima (local ranks 2 everywhere).

308. (14:19) Validity of the n=5 face (my check, python -I on exact5/pts): all 57 zero point files (z_* and swapped w_*) have q5 == 0 EXACTLY (rational). So forcing the dual onto the common kernel is valid and the improving ray is a genuine obstruction for the families used (not a spurious-face artifact). Size note: six replicas would need per-site C[S_6] on (C^3)^6 (dim 513 vs 23), i.e. ~1e11 copy-symmetric parameters at n=5: out of reach. If COV2 + remaining PT2 do not remove the ray, the four-replica level is not exact at five copies.

309. (14:26) Subagent C7 (status): ray problem with all PT1 + all five PT2 running (aug_ray_pt12all.log); COV2 face data building (cov2sym.py); my inputs (PT1/PT12-of-COV candidates, t=-1 prep note, exact-zero check) acknowledged.

310. (14:37) Subagent C8: + all PT1 + all 5 PT2 (466 extra blocks): ray REMAINS, min c.d = -0.0074 (gap 5.1e-5). Sequence -0.0465, -0.0364, -0.0183, -0.0114, -0.0074: every family shrinks it, none removes it. COV2 data build stopped (5.2 GB, unclean face 7014/18460): needs letter/pair symmetry compression first; COV2 screening of the current ray running.

311. (14:47) Subagent final report (first run): NOT exact in the certifiable sense at n=5, t=+1, with X + identities + COV + LE2 + PT1 + PT2 (min c.d -0.0074); COV2 cuts the last ray in screening (-9.7e-3) but was not built (needs letter/pair symmetry compression); PT1/PT12-of-COV untested. IPM validated on certified n=4 (margin 0.32). Whether the relaxation value is negative: not settled. RESUMED 14:47 with a 3 h cap: compressed COV2 -> ray problem -> PT-of-COV screening -> if no ray, face-reduced dual margin; kill if a ray with min c.d < -1e-3 survives all of them.

312. (14:54) Subagent D1: COV2 symmetry compression built (pair swap sigma1, u<->v sigma2, uu/vv swap-identity support, Young classes): 18460 -> 6750 dims, 800 classes; symmetry checks <= 4.7e-15, PSD at p_qent, lossless at a random point. PT1ofCOV / PT12ofCOV coded (validity at true points pending).

313. (15:20) Subagent D2: first COV2 face cut (1e-10) not clean (kernel eigenvalues 1e-25..1e-18, genuine 1e-11..1e-3): restarted 15:20 with a clean 1e-15 cut (too large a face would make a no-ray result unsafe). No vacuous face directions.

314. (15:35) Subagent D3: COV2 face clean: dimension 2982 for any threshold in [1e-14, 1e-12] (noise <= 2e-15, nothing in (2e-15, 1e-12), genuine >= 1e-12); non-vacuous. Pass B (per-parameter data on the face) running from saved blocks.

315. (15:46) Subagent D4: COV2 pass B on the 2982-dim face (426 blocks, largest 48), ~50 min; chained: ray problem (PT1 + 5 PT2 + COV2), then screening vs PT1ofCOV{uu0,uv0,uv1}, PT12ofCOV{uu,uv} with validity at xbar.

316. (16:07) User: "if this all works is npt done?" -> NO (five copies, Hermitian only; every n needs a new idea). User: "then find a new idea for all n". Checked (all reduce to known forms or die): crossed Cauchy-Schwarz for rho^(x)n (= 2x2-filtering PPT), det/Pluecker form det[(A(x)Bbar)^* R^n (A(x)Bbar)] >= 0, reflection positivity (fails: beyond-endpoint minimisers are not symmetric), EB-channel form Lambda = (8/3)(N - id/16) with N = measure-and-prepare onto qubit complements (= known separable decomposition). Key reframing: existence of NPT bound entanglement needs ANY alpha in (1/3, 1/2], not the endpoint. Test (rep4n5/decomp_threshold.py): largest t with W_n(t) decomposable is EXACTLY 1/3 for n = 1..30: decomposable (PPT-type) certificates never go beyond the PPT point, even at one copy. Dead.

317. (16:50) Subagent D5: COV2 pass B data FAILED its own end checks (|F(z)| 3.8e-7, true-point lambda_min -3.0 relative): many face blocks vacuous (rounding noise inflated by Jacobi normalisation) = spurious constraints that could REMOVE rays. Ray solve with COV2c stopped before a value. PT2uuvv02/01/23 faces slightly larger than ker W(xbar) (valid, but a no-ray answer would need recut). All "ray remains" results of C1-C9 stand. Fix running: cov2fix.py keeps only non-vacuous, consistent COV2 blocks (COV2g.pkl). Bosonic (mine): SCI_bos ratio tight (= 1/2) at coherent rank-one operators; worst found 0.538 (n=2, near rank one, sigma2/sigma1 = 0.011, re-verified with an accurate inner minimum), 0.575 (n=3); near-coherent scan n=2..4 running.

318. (16:51) Subagent D6: COV2 face cleaned (cov2fix.py): 44 non-vacuous blocks (288 dims) kept, 382 vacuous (rounding) dropped, 6-decade gap, stored blocks agree with direct values to 3.5e-12; ray solve with all PT1 + 5 PT2 + COV2g started 16:46. Bosonic: exact Haar identity n^2 q_n(C) = 9 E_{w perp w2} q_{n-1}(a_w C a_w2^dag) - (3/2) E_w q_{n-1}(a_w C a_w^dag) (checked on coherent C); near-coherent SCI_bos scan: worst ratio 0.599 (n=2), 0.5046 (n=3) vs 1/2 needed.

319. (17:04) Subagent D7: ray problem with all PT1 + 5 PT2 + COV2g reached pobj -1.4e-3, dobj -2.5e-3 (normalised) at it 15-17, then IPM breakdown (near-null directions in the Schur system: null tail 5e-15..1e-11 straddling NULLTOL 1e-14). Rerun with NULLTOL 1e-12 + guarded IPM + ray check. So COV2 shrinks the ray (-0.0074 -> about -0.002) but has not (yet) removed it.
     Bosonic SCI_bos(1/2), local slope of rho at the coherent point (sci_bos_local.py): n = 3: +23, 4: +4.5, 5: +1.14, 6: +0.40, 7: +0.33 (decrease slowing). Near-coherent scan minima: 0.599 (n=2), 0.5046 (n=3), 0.5007 (n=4). No value below 1/2 found anywhere for n <= 7.

320. (17:10) Subagent D8: ray REMAINS with all PT1 + 5 PT2 + COV2g: min c.d about -1.7e-3 .. -1.95e-3 (normalised over all blocks), below the -1e-3 kill line. Common normalisation (base blocks only): base -4.65e-2, +PT1uuuv3 -4.03e-2, +all PT1 -2.73e-2, +3 PT2 -1.97e-2, +5 PT2 -1.44e-2, +COV2 -2.35e-3. Step 3 (screen vs PT1ofCOV, PT12ofCOV) running. Bosonic global scan (sci_bos_scan.py): n = 4 worst 0.531 (near coherent; zeros 0.73-0.87, random 0.94-0.95); n = 5 so far 0.509 (near coherent).

321. (17:11) Bosonic all-n attack, status.
     - PROVED (zero descent): if C is supported on Sym^n(K), K a plane of C^3, and q_n(C) = 0, then for every orthonormal
       pair w perp w2 in K the contraction X = a_w C a_w2^dag has q_{n-1}(X) = 0 (qubit lemma: q = 2^m x full-weight Pauli
       mass; full-weight part of <w|C|w2> = sum_mu1 <w|sigma_mu1|w2> c_(mu1,rest); mu1 in {x,y,z} terms vanish since C has
       no full-weight part, mu1 = 0 term carries <w|w2> = 0).
     - So the bosonic induction SCI_bos(1/2), R_n >= (1/2) min_contractions R_{n-1}, is exact at zeros IF every bosonic
       rank-two zero is qubit-supported (numerically true, n <= 24). That classification is the real gap, together with
       quantitative stability (tight at coherent rank one, ratio -> 1/2 from above).
     - Numerics so far: no ratio below 1/2 for n <= 4 (global) / n <= 7 (local at coherent points); n = 5 scan running.

322. (17:17) Subagent D9: screen of the COV2g ray vs PT-of-COV families (all five valid at true points): PT1ofCOVuv0 and uv1 CUT the ray decisively (-0.17 .. -0.20 of the family scale, even on the smallest kernel); PT1ofCOVuu0, PT12ofCOVuu/uv do not (<= 2.5e-10). Building exact PT1ofCOVuv0 data, then the ray problem with it.

323. (17:19) Bosonic two-block class (bosall/two_block.py): C = |x><y| + |x2><y2|, x,y in E_l1, x2,y2 in E_l2 (E_l = z^l Sym^{n-l}(K)); two blocks on the same diagonal (the interference case). min q/||C||^2 over the class, n = 2..5, all pairs l1 < l2: ZERO exactly when l1 + l2 = n (qubit zeros in planes span(u, z), u in K: mirror weights m, -m), strictly positive otherwise (0.02 .. 0.15). No thick zero in this class. Supports the zero-classification conjecture (all bosonic rank-two zeros qubit-supported).

324. (17:36) Subagent D10: PT1ofCOVuv0 built (face 2904, clean kernel cut; non-vacuous 235 dims in 27 blocks, amplitude cut not clean -> stored constraint is a valid, possibly weaker compression); checks: vanishes at xbar/zeros (<= 1.4e-16), PSD at true points. Ray problem with all PT1 + 5 PT2 + COV2g + PT1ofCOVuv0 started 17:35, then raw screen of its ray. Bosonic scan: n = 5 worst 0.50059, n = 6 so far 0.50057 (both near coherent).

325. (17:48) Subagent D11: with all PT1 + 5 PT2 + COV2g + PT1ofCOVuv0 a ray still remains; min c.d between -8.9e-4 (near-feasible primal) and -1.30e-3 (dual): AT the -1e-3 kill line. Full sequence (solver normalisation): -0.0465, -0.0364, -0.0183, -0.0114, -0.0074, -0.0017..-0.0020, -0.0009..-0.0013 (45x reduction). Subagent at its 3 h cap; final raw screen vs PT1ofCOVuv0/uv1 running. User (17:40): "work on full NPT universality" -> measuring the general (non-bosonic) site-contraction constant c_n* (any c > 0 uniform in n gives EP for all n); Hessian ratio at the product zero P (x) |e0><e0|^(n-1) running (sci_hess.py).

326. (17:59) Zero descent at all 32 exact five-copy zeros of q_5(P_u + P_v) (bosall/zero_descent5.py, log zero_descent5.log): at every zero some copy s and pair (w, w2) give a contraction with R_4 <= 3e-16 (net 20000 + 12 BFGS refinements). So zero descent, proved for bosonic qubit-supported zeros (item 321), also holds at every known non-bosonic five-copy zero.
327. (18:05-18:15) Quick checks, all DEAD (do not retry):
     - Weight-enumerator LP for rank-two projectors (univ/lp_proj.py). Constraints: per-Pauli rank-two bound |Tr EP|^2 <= 2 Tr(EPE^*P), MacWilliams, Rains shadow, purity box. Minimum of q_n(P): 0 at n = 1, 2, but -0.706 at n = 3, so it fails for n >= 3.
     - Real-rootedness of f_C (univ/wroots.py) was already ruled out in the roadmap; this run duplicated it. New detail: at the exact five-copy zeros, roots have real parts up to +1.6. At four of them (iin, iinr, ik4, ik4r) all five roots lie on Re x = -1/2. Not universal.
     - Sign of the antisymmetric remainder (univ/tsplit.py). In the basis-free split q_n(C) = (1/2) sum_xy q_{n-1}(C_xy) + T_s(C), with T_s = Tr[(P_-^{(s)} (x) rho^{(x)(n-1)}) M_C], T_s can be negative. Minimum T_s/||C||^2 is -1/4 (bosonic, n = 2), -1/6 (bosonic, n = 3), -1/2 (general).
328. (18:25) Simon quant-ph/0608250 read in full. The gap: it claims the extremal Schmidt-rank-2 states of the diagonal-torus twirled set have the form a|kk> + b|ll>. In fact a twirled rank-two state keeps a rank-one block on span{|11>, |22>, |33>} with three nonzero entries, coming from the diagonal of a rank-two C. Both the two-copy and the n-copy steps rely on this. Not repairable.
329. (18:29) General SCI at n = 4 (bosall/sci_gen4.py: 8 starts, 150 iterations, seeds cex3 (x) pure + noise and thin rank-one starts): best ratio 0.50022, the rank-one limit. The search is too weak to estimate c_4*; the n = 3 value 0.492 stands.
330. (18:50) Factorisation (exact): Lambda = Tr(.)I - X/2 = (5/2) T_{-1/5}, where T_p = Pi_I + p Pi_0. Also T_{-1/5} = (-R) o D_{1/5}, where D_{1/5} is the depolarising channel (entanglement breaking, since 1/5 <= 1/(d+1)) and -R(X) = (2/3) Tr(X) I - X is the trace reflection, an involution that is not positive.
     - A decomposition of D_{1/5} with "flat" prepared states (lambda_max <= 2/3) cannot exist, since it would make T EB.
     - At n = 1, the qubit-resolved regrouping gives the factor (3/5) phi_u phi_u^* + (1/15) I_V + (4/15)|2><2| with lambda_max exactly 2/3: the one-copy theorem with equality.
     - The n-copy analogue is the canonical P-function, which is dead at n = 2 (item 10). Any all-n version needs u-dependent l >= 2 corrections, which is the SEP-conjecture route (item 16).
331. (18:36) Subagent D16: five-copy projector ray GONE with the clean PT1ofCOVuv0 (min c.d +3.1e-10 primal, -3.6e-8 dual). This is floating point only and not yet safe: the PT2uuvv faces do not vanish at xbar (9e-3 and 4e-6 of the scale), and 11 kept directions sit just above the cut gap. RESUMED with a 60-minute cap: re-cut faces at genuine gaps, rerun the ray problem, then the face-reduced dual margin with an independent float64 check; a margin >= 1e-6 with residual <= 1e-9 counts as a pass.
332. (18:40) All 32 exact five-copy zeros are thin at >= 1 copy (univ/zero_thick.py, exact rational data): local ranks of span{u, v} are (2,2,2,2,2) for 23 zeros, (2,2,2,3,3) for 6 (ik2, ik2r, k3, rk3) and (2,3,3,3,3) for 3 (k1 family). None is thick everywhere, consistent with Tomar Conj. 7.1. Zero descent at a thin copy is automatic: there q_n(C) = 3 E_phi q_{n-1}(<phi|C|phi_perp>) at t = 1/2 (qubit-site formula), so q_n(C) = 0 forces every such contraction to be a zero.
333. (18:50-18:56) NLM ("no interior local minimum"): the reduction EP_{n-1} + NLM_n => EP_n, where NLM_n says R_n has no local minimum on the rank-2 locus at C whose range and co-range have full local support at every copy. Proof: the global minimum is either thin somewhere (>= 0 by Tomar Lemma 6.1) or an all-thick local minimum. It is equivalent in strength to the first-zero form, but numerically testable.
     - Critical points were found by minimising ||grad R||^2 (univ/nlm_test.py).
       - n = 2: 48 critical points (values 0.5, 0.6, 2/3, 0.75, 0.811, 1), all thick, all saddles with 19-50 negative Hessian directions.
       - n = 3: 16 critical points (values 0.556-0.635), all thick saddles with 99-119 negative directions.
       - No interior local minimum found.
     - One-copy local filters (univ/nlm_local.py): at all 10 n = 2 critical points, the Hessian of R((I+K)_s C (I+K')_s^*) has a negative eigenvalue at EVERY copy (min -0.06 to -1.18).
     - Caveat: this cannot hold at thick copies of global minima. For example, k1 zeros are thick at 4 of 5 copies but are global minima. So a 9 x 9 one-copy lemma would have to use more than EP_{n-1}, which is the usual obstruction: Tiles activation shows 2-undistillability of the 6 x 6 filtering is not enough.
     - Identity (exact): at a critical point, the Laplacian of the one-copy filter function at copy s is proportional to 3<1|Q|1> - Tr Q, where Q is the 9 x 9 block Gram of contractions. This is positive whenever R <= 0 (since <1|Q|1> >= 2 Tr Q there) and usually positive (avg R_{n-1} of contractions > (6/5) R_n), so average curvature gives nothing; descent directions are specific.
334. (18:55) Subagent: the D16 "no ray" came from spurious PT1ofCOVuv0 directions (cancellation noise; 218 accurate columns kept, xbar 4.4e-14). Ray problem rerun with the accurate family plus re-cut PT2uuvv faces started 18:48.
335. (19:10) NLM at n = 4 (univ/nlm_n4.log): 6 critical points, values 0.476-0.481 (near the bulk value (5/6)^4 = 0.48), all thick saddles with 311-317 negative directions; no interior local minimum. Caveat: the ||grad R||^2 search finds bulk saddles, so the evidence about low-R thick critical points comes only from the old observation that descent on R always ends at thin zeros.
336. (19:20) DEAD: symmetric (Bose) extensions with internal PPT (univ/bose_ext.py).
     - Werner states with antisymmetric weight p have a Bose-symmetric k-extension iff p <= (k+1)/(2k), for every d (the S_(k,1) component of A (x) Sym^k(B) has AB_1 antisymmetric weight (k+1)/(2k)). So rho (p = 0.6) is Bose 5-extendible, and so is every filtering of every rho^(x)n.
     - That alone allows 2-qubit singlet weight up to 0.6. Adding PPT on all internal cuts AB_1..B_j | B_{j+1}..B_k caps the antisymmetric weight at exactly 1/2 for both d = 2 and d = 3 (k = 2..5), so rho is excluded.
     - This is the usual dichotomy: extension properties strong enough to force 2-qubit separability also force separability of the Werner state.
337. (19:19) Subagent D19: with accurate (re-cut, renormalised) data a ray REMAINS at five copies.
     - min c.d is about -9.5e-4 (primal) to -1.04e-3 (dual).
     - The saved ray passes the raw screen against the true PT1ofCOVuv0 and uv1 faces (PSD to 1.5e-10), so it is a genuine ray of these families.
     - Kill rule met. The four-replica level with X + identities + COV + LE2 + PT1 + PT2 + COV2 + PT1ofCOV is not exact for q_5(P_u + P_v).
     - Final screen against the remaining families is running. The D16 "no ray" was an artefact of noisy columns.
338. (19:30-20:05) NEW EVERY-n MECHANISM CANDIDATE: no interior minimum on squeeze orbits (ORB).
     - Setup: for a rank-two C and positive definite G_s at each copy, R^t((x)G_s C (x)G_s) = <C| (x)S_t(P_s) |C> / <C| (x)T(P_s) |C>, where P_s = G_s^2, S_t(P) = P (x) P^T - t |vec P><vec P| and T(P) = P (x) P^T.
     - Conjecture ORB_n: if range and co-range of C have full local support at every copy, then G -> R^t(G C G) has no local minimum on (PD_3)^n.
     - Reduction (proved): EP_{n-1} + ORB_n (t = 1/2) => EP_n. The orbit closure is compact in projective space and its boundary points are thin at some copy or of rank <= 1, where q_n >= 0 (Tomar Lemma 6.1 / rank-one floor). Hence R(C) >= inf over the orbit >= 0.
     - Numerics (univ/orbit_min.py, orbit_adv.py, orbit_t.py; L-BFGS on log-coordinates H_s, G_s = expm(H_s)). Squeeze descent from thick starts always runs to the boundary (thickness -> 0 or s2/s1 -> 0):
       - t = 1/2, random starts: n = 2 (12/12 symmetric squeezes, 6/6 general filters), n = 3 (16 + 6), n = 4 (6). Final value 0, or the rank-one value 2^-n (both boundary values).
       - t = 1/2, adversarial starts, no interior stop: n = 2 Hermitian, bosonic, near-zero thick, saddle points; n = 3 bosonic 8, Hermitian 10, near-zero thick 15 (start R down to 3e-4), the 0.492 SCI counterexample. Flagged "interior" runs were rank-one degenerations with final value exactly 2^-n.
       - Direct counterexample search for zero squeeze gradient plus PSD squeeze Hessian at thick C (orb_adv2.py, n = 2, thickness >= 0.05) never reaches both: |g|^2 >= 0.03 while lambda_min ~ -0.015..-0.14.
     - UNIVERSALITY: for every t tested the descent ends at exactly the product value (1-2t)(1-t)^{n-1}, i.e. the (Q') minimiser, or at the rank-one value (1-t)^n:
       - n = 2: t = 0.4 -> 0.12, t = 0.7 -> -0.12;
       - n = 3: t = 0.6 -> -0.032;
       - n = 4: t = 0.45 -> 0.01664.
       So ORB seems to be a geometric property of these forms on congruence orbits, true even past the endpoint (t > 1/2) where EP fails. A proof should not need EP_{n-1}.
     - At bulk squeeze-critical points (n = 2, R ~ 0.7) the per-copy squeeze form Phi_s (9 x 9 on Herm_3; I is a copy-s local min iff Phi_s >= 0) has 6-8 negative directions. The worst is a traceless rebalance Delta ~ diag(-0.7, 0, 0.7).
339. (20:05-20:25) ORB refinements.
     - Holds for every t tested: t = 0.1, 0.25, 0.34 at n = 2 and t = 0.2 at n = 3. Endpoints are always the product value (1-2t)(1-t)^{n-1} or the rank-one value (1-t)^n.
     - Random-weight invariant forms q_w = sum_J w_J ||Pi_J C||^2 showed no interior stops at n = 2..6 from random starts. BUT the general version is FALSE: for q = ||X||^2 - c|Tr X|^2 (c = 0.1), every PSD thick C has interior orbit minima where GCG is proportional to a projector (|Tr X|^2 = 2||X||^2; orbw_psd.py, thickness 0.08-0.22). Random starts were not adversarial.
     - Werner ORB survives exactly this trap: n = 3, 10 starts at thick projectors / PSD operators all descend to 0 at the boundary (orbw_proj.py). n = 6 Werner random starts: 3/3 to the boundary (values 0, 0, 2^-6).
     - Exact second variation at a squeeze-critical point for a rebalance at copy s, plane span(e_a, e_b):
       V(a,b) = q_r(D_-) - q_r(O), where q_r = q - R(C)||.||^2, D_- = |a><a| (x) X_aa - |b><b| (x) X_bb (signed diagonal) and O = |a><b| (x) X_ab + |b><a| (x) X_ba (off-diagonal).
       An orbit minimum needs q_r(D_-) >= q_r(O) for every plane at every copy. Summing over a basis only reproduces EP_{n-1}, so a proof must pick the plane (C-dependent).
     - The squeeze gradient at copy s is a traceless Hermitian 3 x 3 matrix Gamma_s, with <v|Gamma_s|v> = (1/2)[sum_b q_r(X_vb) + sum_a q_r(X_av)] - t Re B(Tr_s C, X_vv). Squeeze-critical <=> Gamma_s = 0 for all s.
     - The naive Lyapunov direction (squeeze along +traceless local support operator) descends at some copy in 197/200 (n = 2) and 80/80 (n = 3) random samples, but not always (worst +0.044).
340. (20:40) PUSHED 5b63902 orbit-notes/: the reduction EP_{n-1} + ORB_n => EP_n. Proof: the global minimiser of R over the rank <= 2 sphere is rank one, thin (Tomar Lemma 6.1), or thick, and a thick one would be a squeeze-orbit minimum. Also pushed: numerical table (48 scripted runs, 0 interior stops), the trace-form control (interior minima for ||X||^2 - 0.1|Tr X|^2), and the second-variation formula.
     - Correction to item 338: past the endpoint (t = 0.7, n = 2), descents also reach the one-copy value 1 - 2t = -0.4, not only the product value. Every run still ends on the boundary.
     - Near-zero ensembles start almost thin (thickness 5e-8 to 3e-4), so they are weak tests.
     - Priority search (web, standard): nothing on orbit / local-filter landscape arguments for this problem.
341. (20:30-20:50) Anatomy of ORB at critical points (univ/lowcrit.py, mu_test.py, neg_lab*.py, ncp_test.py).
     - Low-R thick squeeze-critical points EXIST (n = 2, t = 1/2): a family at R ~ 0.129 (thickness 0.1-0.17) and points down to R ~ 7e-4 near the thin boundary (thickness ~5e-4). All are saddles: 3-4 negative squeeze-Hessian directions of 16, min -0.34..-0.88 in the bulk, -0.002..-0.005 near the boundary.
     - Local-support-diagonal family (traceless squeezes diagonal in the eigenbasis of mu_s = Tr_other(CC^* + C^*C), 2 params per copy):
       - negative restricted Hessian at all 7 low saddles and all 14 bulk critical points; also per copy (one copy alone suffices);
       - in RANDOM bases, diagonal squeezes descend in only 35-47% of bases, so the mu-basis is special;
       - BUT it fails near the boundary: at 2 of 3 near-thin critical points (R ~ 7e-4) the per-copy blocks are +0.001..+0.003 and the joint block is positive. There the descent uses non-mu-diagonal directions. ORB-mu is NOT the universal mechanism.
     - First-order version NCP_t ("thick squeeze-critical points have R_t > 0"):
       - holds in tests at t = 1/2 and 0.6 (min R among thick critical points ~ +0.10);
       - FAILS at t = 0.7: thick (0.1), nearly critical (|g|^2 ~ 1e-7) points with R = -0.035, -0.030, still saddles with 3 negative directions.
       So no first-order argument works uniformly in t. ORB (second order) is the robust statement: every thick critical point found at t = 0.5, 0.6, 0.7 is a saddle.
342. (20:50) ORB at n = 7 (univ/orbit_big.py, rank-two factored, t = 1/2): 2/2 random starts descend to the boundary at R -> 0 (19-23 L-BFGS iterations; end thickness ~1e-14). Combined with the earlier runs, ORB now has numerical support for n = 2..7.
343. (20:55-21:15) Path versions of ORB (univ/geo_mono.py, geo_random.py, orb_bos.py).
     - Bosonic symmetric squeezes G^{(x)n} (8-dim orbit; boundary = range in Sym^n(V), dim V <= 2, q >= 0 by Tomar Lemma 2.6 with NO induction): 0 interior stops in 50 runs (n = 2..6, t = 0.5, 0.65). End values sometimes > 0 (0.01-0.05). So bosonic EP for all n would follow from "bosonic ORB" alone (8-dim orbits).
     - Monotone geodesic (MG): along the straight geodesic exp(tau H*) from I to the descent end point, R is strictly decreasing for tau in [0, 1] in 16/16 cases (n = 2, 3), down to ~0. Beyond the end point it overshoots (not monotone on [0, 3]).
     - About half of RANDOM squeeze directions are monotone all the way to the boundary (95/200 at n = 2), but they end at the rank-one value 2^-n. Low-R operators need aimed paths.
     - "Every thick C has a monotone path to the boundary" implies EP, but at a hypothetical negative point no such path exists. So, like ORB, it is a strengthening of EP whose proof must construct descent. No circularity shortcut.
344. (21:15-21:35) More ORB evidence and the first-order version.
     - Adversarial starts at n = 4 (projector 4, Hermitian 4, PSD 4) and n = 5 (Hermitian 3), all via univ/orbit_big.py: every descent ends at the boundary, at 0 or the rank-one value 2^-n. Total now > 200 runs, n = 2..7, no interior stop.
     - First-order (t -> 0) version: R_t ~ 1 - t S_1, with S_1(X) = sum_s ||Tr_s X||^2 / ||X||^2, so ORB_{t->0} says S_1 has no interior local maximum on squeeze orbits (univ/s1_orbit.py).
       - Rank two: 24/24 ascents (n = 2, 3; random and PSD) reach the boundary at the sharp maximum n + 1.
       - Rank matters: for C = I (full rank) S_1 = (TrP_1)^2/||P_1||^2 + (TrP_2)^2/||P_2||^2 has an INTERIOR maximum at G = I. Random rank 3, 4, 9 operators at n = 2 ascend to rank-degenerate boundary points (S_1 = 2 or 3, not n - 1 + rank). So ORB uses rank <= 2 in an essential way, as EP itself does.
345. (20:50-21:10) ORB THRESHOLD IN t (univ/orbw_proj.py, orbit_big.py with projector / PSD starts).
     - ORB must fail for large t at odd n, because R_t is then dominated by (-t)^n |Tr X|^2, the trace-form trap (interior minima at thick near-projectors). Measured thresholds t_c(n) (fraction of projector / PSD starts that stop inside):
       - n = 3: 0/6 at t <= 1.45; 2/6 at 1.5; 4/6 at 1.55; 6/6 at 1.6 and 2.5. So t_c(3) ~ 1.5.
       - n = 2: 0/6 up to t = 2.0. For even n the trace term has the good sign.
       - n = 5: 0/4 at 1.0; 3/4 at 1.1; 4/4 at 1.2 and 1.3. At 1.3 the trapped points have R ~ -1.69, thick (0.61), near-projector (s2/s1 0.98), far below the product value -0.013, so (Q') fails there too. t_c(5) ~ 1.05.
       - n = 7: 0/2 at t = 0.7, 0.85; 2/2 at t = 1.0 (R ~ -0.058, thickness ~0.6, near-projector). t_c(7) in (0.85, 1.0).
     - t_c(n) DECREASES with odd n: ~1.5, ~1.05, ~0.9. If it crossed 1/2 for some odd n, ORB at the endpoint would fail there and the orbit route would break at that n. EP itself could survive: the trapped points might have R > 0 at t = 1/2, where the full-trace term has weight only 2^{1-n}. Earlier searches found no negative q_n up to n = 11.
     - Trapped points are thick 2-dim subspaces with nearly maximally mixed local supports (k-uniform-like), on which the alternating partial-trace sum is most negative.
     - Next: the limit of t_c(n) (n = 9 needs a projector-specific evaluator), and the value at t = 1/2 of the trapped family continued down from t > t_c.
346. (21:10) Thresholds refined, plus a heuristic.
     - t_c(5) in (1.03, 1.06): 0/4 trapped at 1.03, 3/4 at 1.06. t_c(7) in (0.95, 1.0): 0/2 at 0.9 and 0.95, 2/2 at 1.0. So t_c ~ 1.48 (n = 3), 1.045 (n = 5), 0.97 (n = 7); the drops shrink (0.43, 0.075).
     - New matrix-free PSD evaluator (univ/orbit_psd_big.py): ||Tr_J(AA^*)||^2 = sum_ij ||Tr_{J^c}(a_i a_j^*)||^2 when J is the smaller side, and ||sum_i Tr_J(a_i a_i^*)||^2 otherwise. A first version wrongly used cross terms on the J^c side and gave R = -0.125 at n = 3, t = 1/2. Fixed version validated against the dense code at n = 3, 4 (diff <= 6e-15). n = 9 runs at t = 0.85, 0.95 in progress.
     - Heuristic: for a random thick 2-dim subspace W (Page-type purities), R_t(P_W) ~ (1 - t/3)^n + 2((1 - 3t)/3)^n. For odd n this is negative iff t > t*(n), with t*(n) -> 1 as n -> infinity (t*(7) ~ 0.952, t*(9) ~ 0.962). So the projector trap belongs to t near 1, the positivity boundary of X -> Tr(X) I - tX, not to the endpoint 1/2, where the estimate gives (5/6)^n - 2(1/6)^n > 0. The heuristic is poor at small n (t*(3) ~ 0.89 vs measured 1.48) but matches n = 7.
347. (21:20) t_c(9) in (0.95, 1.0) (univ/orbit_psd_big.py).
     - At t = 0.95 one start reaches the boundary (R -> 0). At t = 1.0, 1.05, 1.15 random projector starts are already trapped: thickness ~0.64 (max 2/3), s2/s1 ~ 1, R = -0.0263, -0.079, -0.31; the descent moves only by |H| ~ 0.01.
     - The trapped value at t = 1, n = 9 is R = -0.0263, against the heuristic -(2/3)^9 = -0.0260. So the trap is the generic random-thick-projector family, with R_t ~ (1 - t/3)^n + 2((1 - 3t)/3)^n.
     - Sequence t_c ~ 1.48, 1.045, 0.97, 0.97 for n = 3, 5, 7, 9: it levels off near 1, where X -> Tr(X) I - tX stops being positive. At t = 1/2 this family has R ~ (5/6)^n > 0, so this trap does not threaten ORB at the endpoint for any n.
348. (21:15-21:25) Note on a shared external assessment of orbit-notes.
     - Correct points: the reduction is proved and ORB is conjectural; higher-order descent suffices (no need for strict negative curvature).
     - Caveat sent to the user: "no thick NEGATIVE-valued orbit minimum" is exactly what the induction uses, but given EP_{n-1} it is EQUIVALENT to EP_n. So ORB's value is that it is sign-free.
     - DEAD: radial monotonicity of R from the Kempf-Ness (balanced) point of the orbit (univ/kn_radial.py). Only 72/150 rays are monotone at n = 2, and R at the balanced point is not the orbit maximum.
     - Correction to my own claim: averaging the rebalance curvature over a basis gives sum = 3 sum_a k_a >= 0 at r <= 0. That bounds only the AVERAGE; individual planes can still descend. Lab check: at a t = 0.7 thick saddle with R = -0.030, both single-copy 8 x 8 blocks are negative (-0.56, -0.44).
     - Two-sided filter conditions at a negative minimum. One-sided unitaries change only the trace term: R((U (x) I)C) = R(C) - (1/2)[q(Tr_s(UC)) - q(Tr_s C)]/||C||^2. So I locally maximises U -> q_{n-1}(Tr_s(UC)) over U(3). Second order: q(Tr_s(HC)) <= Re B(Tr_s(H^2 C), Tr_s C) for all Hermitian H. Also q(Tr_s C) > 2 Tr Q = 6 E_U q(Tr_s(UC)). A bound max_U q(Tr_s(UC)) <= 2 sum_ab q(X_ab) would be EP itself.
349. (21:30-21:50) Near-boundary "critical points" were artifacts; genuine thick critical points (univ/polish.py, fsform.py,
     coupling.py, mu_lap.py, trivdesc.py, suk_check.py).
     - The lowcrit points with R ~ 7e-4 (thickness ~5e-4) are NOT critical: |squeeze grad| ~ 1e-3, the same size as their
       Hessian eigenvalues. An unbiased polish (minimise |grad|^2 only) slides all three to the thin boundary (thickness
       5e-4 -> 3e-7 and still falling, |grad| 5e-6..2e-5 and still falling). They were held by the thickness penalty. So
       item 341's "mu-diagonal fails near the boundary" was measured at non-critical points. Withdrawn.
     - The R ~ 0.129 family IS genuine: polish gives |grad| 3.4e-10, thickness 0.019, Hessian min -0.87.
     - Bulk critical points (R 0.58-0.90, |grad| ~ 1e-9) are TRIVIAL saddles: there r > (1-t) max R'(X_uu), so every
       rank-one squeeze uu* - I/3 descends.
     - The R ~ 0.129 family is NON-trivial: min over copies and u of R'(<u|C|u>) is 0.29-0.40 > r/(1-t) ~ 0.26, so no
       rank-one squeeze descends. All of its negative curvature sits in su(K), where K is the plane of the two smaller
       local-support eigenvectors (the 3 x 3 block is negative definite; its minimum equals the full per-copy minimum).
350. (21:40-21:54) Exact structure of the single-copy squeeze form (all verified numerically to <= 1e-6).
     - F_s(P) = N(P) - r D(P), with P at copy s and the other copies at I, is a quadratic form on ALL of Herm(3). An orbit
       minimum at I needs F_s >= 0 on Herm(3), indefinite P included, and F_s(I, .) = 0. Kernel form: F_s >= 0 iff
       K(u,v) = (1/2)[q'_r(X_uv) + q'_r(X_vu)] - t Re B'(X_uu, X_vv) is a positive semidefinite kernel on CP^2. Its row
       means vanish (= Gamma_s = 0).
     - At any squeeze-critical point: F(I - E) = F(E) for E = ee*, i.e. q_r(C_{e-perp}) = (1-t) q'(X_ee) - r||X_ee||^2.
       Along the rank-one squeeze path G_p = Pi_{e-perp} + sqrt(p) E one has q_r(G_p C G_p) = F(E)(1-p)^2 exactly, so the
       path is monotone. It descends iff R'(X_ee) < r/(1-t) ("trivial descent").
     - su(K) trace: Sum_{mu=x,y,z} S_t(sigma_mu^K) = -(1+2t) S_{t'}(1_K) on the qubit K, t' = 1/2 + 3/(2(1+2t)) (5/4 at t =
       1/2). Hence Tr_{su(K)} F_s = -(1+2t) q_{(t' at s)}(C_K) - r(2||Tr_K C||^2 - ||C_K||^2). At t = 1/2, r = 0 this reads
       Tr = (3/2) q'(Tr_K C) - 2 q(C_K). Its Haar average over K is positive ((23/48) q'(Tr_s C) at a zero), so the plane
       must be chosen.
     - At t = 1/2, r = 0, F restricted to su(K) is g + (g_00 - Tr g) 1_3, where g = [Re B'(Y_mu, Y_nu)] is the Gram matrix of
       the traceless Pauli components of C_K and g_00 = q'(Tr_K C)/2. So F|su(K) >= 0 iff q'(Tr_K C)/2 >= lambda_1(g) +
       lambda_2(g). EP_{n-1} gives lambda_2 + lambda_3 >= 0, via the rank-two contractions <phi|C|phi-perp>.
351. (21:45) DEAD: exact copy-merging identity q_n(C) = E_V q_{n-1}((V (x) 1) C (V (x) 1)*) with V: C^9 -> C^3 (which
     would give EP_{n-1} => EP_n). Twirl obstruction: on the (1 (x) Omega + Omega (x) 1) functional every pull-back S(P) has
     value (||Tr_1 P||^2 + ||Tr_2 P||^2)/6 > 0, but M (x) M has -7.5.
352. (21:58-22:08) Low critical points: the descent is mostly CROSS-COPY. Public script orbit-notes/code/squeeze_hessian.py
     (self-contained: targeted critical-point search + polish, Hessian split, rank-one test, plane test, top-two rebalance,
     identity checks; logs in orbit-notes/logs/squeeze_hessian_*.log).
     - Targeted searches (bias to a target R with thickness floor 0.02, then unbiased polish). Genuine (|grad| <= 3e-9):
       n=2: R = 0.15 (4/4), 0.2 (6/6), 0.4 (4/4); n=3: R = 0.08, 0.106, 0.15 (3/3), 0.3 (3/3); n=4: R = 0.1 (2/2).
       Slid to the thin boundary: n=2 targets 0.05, 0.1 and pure low-R bias; n=3 target 0.03 and pure low-R bias; n=2 at
       t = 0.4, target 0.2 (4/4).
     - EVERY genuine thick critical point is a saddle (Hessian min -0.2..-2.5). At the low ones the most negative direction is
       driven by the cross-copy terms: single-copy part / cross part along it, e.g. n=2 R=0.15: +0.50/-1.32, +0.34/-1.02,
       +0.31/-1.30, +0.31/-1.06; n=3 R=0.08: +0.25/-0.47; n=4 R=0.1: -0.03/-0.32, +0.05/-0.24. The single-copy blocks are
       still negative but weak (n=3 R=0.08: -0.006..-0.009; n=4: -0.006..-0.08).
     - Explicit directions, none universal: (a) rank-one squeeze (trivial descent) and (b) the qubit-plane trace fail at the
       low points; (c) the joint TOP-TWO REBALANCE (H_s = |mu2><mu2| - |mu3><mu3| in the local-support eigenbasis at each
       copy, weights optimised jointly, n-dim) is negative at all n=2 points with R <= 0.2, at n=4 (2/2), at n=3 R=0.08
       (where every single-copy mu-direction is ~0), but positive at n=2 R=0.4 (2/4), n=3 R=0.15 (1/3), and at 5/7 of the
       t = 0.7 negative saddles. Every point found so far is caught by (a), (b) or (c). The 2n-dim joint mu-diagonal family
       is negative at all 8 points tested so far (incl. t = 0.7).
353. (22:14) PUSHED d26ddac (orbit-notes): second-variation formulas, critical-point table n <= 5 (all saddles, lowest thick
     critical values ~ 2^-n, descent mostly cross-copy), near-boundary points withdrawn. DEAD (univ/twisted.py): trace-type
     certificates with cross-copy pairing. Best twisted trace Tr A + Tr B - 2||X||_* (optimal over all orthogonal pairings
     of directions between two copies) is POSITIVE at 5/5 n=2 points and at 5 of 6 copy pairs at n=3 (one pair -0.78). The
     swap and transpose pairings are all positive. So even cross-copy averages miss the descent; it needs aimed directions.
354. (22:30-22:51) SINGLE-COPY ORBIT version (SC-ORB) tested, and REFUTED at n = 3 (univ/sc_orb.py, sc_adv.py, sc_adv2.py,
     scadv_check.py).
     - Statement tried: for C thick at copy s, inf over P >= 0 (copy s only) of R(sqrt(P) C sqrt(P)) is attained only at
       singular P. (SC-ORB => ORB => EP_n given EP_{n-1}; and F_s quadratic means a copy-s LOCAL min is a GLOBAL min of the
       copy-s orbit closure.)
     - Random/Hermitian/PSD descents: n=2 26/26, n=3 33/33, n=4 8/8, t = 1/3, 0.4, 0.45 at n=2 24/24 all reach the thin
       boundary; from perturbed full-orbit critical points too (n=3, 6/6).
     - BUT the adversarial search (minimise |g_0|^2 + kappa relu(-lambda_min(H_0))^2, thickness floor 0.05) finds thick
       copy-0 minima at n = 3, and sc_adv2 pushes one to |g_0| 8.5e-14, lambda_min(H_0) = +0.0101 (capped), thickness
       0.177..0.44 at every copy, R = 0.2968. Exact 9x9 form F_0 (block formula): eigenvalues 0 (I) and 5.6e-4 .. 0.022,
       i.e. F_0 > 0 on traceless directions: C is the STRICT GLOBAL minimum of R over its copy-0 orbit closure, interior.
       File univ/scadv_n3_s12_1_deep.npy. At n = 2 the same search only reached |g| ~ 1e-4 with thickness pinned at the floor.
     - So single-copy descent is NOT universal; any proof of ORB must use several copies (consistent with item 352).
     - Note on a shared external suggestion ("thick + R < 0 => some single-copy descent"): restricted to R < 0 this is
       equivalent to EP_n given EP_{n-1} (a negative thick global min has no descent at all; non-minima descend trivially)
       and untestable for n <= 4. Same for "all F_s >= 0 impossible at a negative critical point". The sign-free
       copywise version (CW-ORB: no thick C critical at EVERY copy with EVERY F_s >= 0) is being tested (univ/cw_adv.py).
355. (22:52-22:56) COPYWISE version also FALSE at n = 3, ORB survives via PAIRS (univ/cw_adv.py, cw_adv2.py, pairs.py).
     - cw_adv: thick C critical at EVERY copy with EVERY single-copy squeeze Hessian >= 0 found easily (3/3 starts,
       R 0.25-0.26). cw_adv2 pushes one to |g_s| <= 1.1e-13, lambda_min(H_s) >= +5.0e-3 (capped), thickness 0.215, R = 0.2623;
       exact 9x9 forms F_s: eigenvalues 0 (I) and >= 2.9e-4 at all three copies.
     - Joint squeeze Hessian there: index 8 of 24, min -0.568; every PAIR block (16 x 16) negative: -0.33, -0.41, -0.31.
       mu-diagonal joint family also negative (-0.10..-0.30) while per-copy mu-diag blocks are positive.
     - PUSHED 9692110: orbit-notes "One copy at a time is not enough" (data/single_copy_min_n3.npy, data/copywise_min_n3.npy,
       code/one_copy_counterexamples.py, log). Restricted-to-negative versions noted as equivalent to EP_n.
     - Structural reason the coupling must exist: thick at copy s and rank 2 force C to be entangled across the cut
       (s | rest) (a product C_s (x) C_rest of rank 2 has rank C_s <= 2, i.e. thin at s). Cross-copy Hessian terms vanish
       for products at critical points, so they measure exactly this entanglement.
     - Running: pw_adv.py (thick C, critical at all copies, ALL PAIR blocks >= 0) at n = 3 -> if found, 3-copy coupling needed.
356. (22:57-23:01) Joint second-variation formula (univ/hformula.py; verified to 1e-10 at n = 2, 3 against autograd):
     at a squeeze-critical C (r = R(C)), for 1-local H = sum_s H_s and C(eps) = e^{eps H} C e^{eps H}, the eps^2 coefficient is
       Hq(H) = 2 q_r({H,C}) - 2 sum_s [q_r(H_s C) + q_r(C H_s)]
               + 8 t^2 sum_{s<s'} Re[ B''(Tr_ss' C, Tr_ss'((H_s (x) H_s') C)) - B''(Tr_ss'(H_s C), Tr_ss'(H_s' C)) ],
     B'' = form on the other n-2 copies (scalar product of traces at n = 2). Single copy: 4 F_s(H) = 4 Re B_r(H C, C H).
     At a global minimum (q_r >= 0 on rank 2) the middle sum is <= 0, i.e. it HELPS descent; the first term is q_r of the
     rank-4 tangent vector. If {H,C} = 0 exactly, C(eps) = C and all terms cancel. Global-min conditions along the
     2-parameter family (1 + eps H) C (1 + delta H) (rank 2 for ANY Hermitian H, not only 1-local):
     q_r(HC), q_r(CH) >= 0 and q_r(HC) q_r(CH) >= (|B_r(HC, CH)| + |B_r(C, HCH)|)^2.
     Four copies (univ/cw_adv.py n=4): copywise minima exist (2/2; all single-copy blocks >= 0, R 0.20-0.23, thick
     0.09-0.16) and again joint index 12 of 32 (min -0.39..-0.42), all 6 pair blocks negative (-0.10..-0.26).
357. (23:01-23:13) Pair mechanism anatomy (univ/pairmech.py) at the n=3 copywise minimum, best direction of each pair:
     per-copy terms 4F_s(H_s) only +0.005..+0.013 because q_r({H_s,C}) ~ 0.09-0.12 and Q_r([H_s,C]) ~ 0.08-0.11 nearly cancel
     (anticommutator vs commutator energy); cross term 4 Re B_r(Y_s, Y_s') = -0.15..-0.23 with Y = {H, C}, correlation
     Re B_r(Y_s,Y_s')/sqrt(q_r q_r) = -0.41..-0.55; trace correction tau only +-0.02. Equivalent form of the formula:
     Hq(H) = 4 sum_{k<l} Re B_r(V_k, V_l) + tau, over the 2n rank-two pieces V in {H_s C, C H_s}: the self terms cancel, so
     the second variation is the total pairwise correlation of the left/right multiplications. Copywise adversarial at
     n = 2 (cw_adv.py): never reaches exact criticality while thick (|g| 2e-5..2e-4, thickness pinned at the floor in
     3/4 starts), unlike n = 3, 4.
358. (23:14-23:20) PUSHED 1112d19 (orbit-notes): joint second-variation formula + check script; four-copy copywise minimum
     data/copywise_min_n4.npy (R 0.2277, F_s >= 1.1e-4 on traceless at all 4 copies, |g_s| <= 1e-13, thickness 0.16-0.36;
     joint index 12/32, min -0.39; all six pair blocks -0.11..-0.22). Pairwise adversarial at n = 3 (pw_adv.py, 2 starts):
     pair blocks pushed to -1e-5 only away from criticality (|g| >= 3.4e-3) at the thickness floor 0.05, full Hessian
     still -0.018 there; no thick critical point with all pairs flat found.
359. (23:25-23:50) Two-sided / complex viewpoint (univ/levi.py, simform.py, sim_adv.py, twosided_hess.py, vc_identities.py).
     - The local-filter group G = GL(3)^n x GL(3)^n acting by C -> g C h^T is holomorphic; its orbit closure boundary is
       still thin/rank-one, so "no thick local min on these orbits" (ORB2, weaker than ORB) + EP_{n-1} => EP_n.
       Levi form of f = q - r||.||^2 at C is q_r on T_C = {XC + CY}; a thick global min needs it PSD.
     - Exact at a VARIETY-critical C (L = Phi_r(C), supported on ran C^perp x ran C*^perp), K 1-local Hermitian, verified by
       finite differences (n = 2, 3):
         squeeze    e^{eK} C e^{eK}  : eps^2 coeff of q_r = 2 q_r(KC) + 2 q_r(CK) + 4 b(K)
         similarity e^{eK} C e^{-eK} : eps^2 coeff of q_r = -4 b(K),   b(K) = Re <L, K C K>
         single copy (squeeze-criticality at s suffices): b(K_s) = -(1/2) sum_ab (k_a - k_b)^2 q'_r(X_ab)
       So at a negative thick global min: q_r(KC), q_r(CK) >= 0 and each single-copy b(K_s) <= 0; all freedom is in the
       cross terms Re<L, K_s C K_s'> = sum_i <Pi_A^perp K_s A_i, L Pi_B^perp K_s' B_i> (L-pairing of range leakage at s with
       co-range leakage at s'). Similarity-trace over gl(3) at copy s brings in the partial transpose: sum_ab E_ab Y E_ab
       = Y^{T_s}, giving the condition sum_{a!=c} Re B'_r(X_aa, X_cc) >= sum_{a!=b} Re B'_r(X_ab, X_ba) at a global min.
     - Adversarial (n=2): similarity alone is NOT universal (thick variety-critical points with max b ~ +5e-7, R 3/4, 5/6,
       thickness 1/2, 2/3) but there the squeeze Hessian is -2.9..-4.0 and the two-sided Hessian -0.78..-1.03.
       Levi form at n=2 two-sided critical points: -0.58..-0.89. Local-support family (RC) refuted adversarially at n=2
       (critical, thick 0.138, RC block +1.7e-4, full -2.44).
360. (23:53-00:07) Two-sided SINGLE-COPY filters (univ/ts_first.py, sc2.py, sc2_adv.py). PUSHED a03350c (two-sided section).
     - The squeeze copywise minima (n = 3, 4) and the n = 2 squeeze-critical points are NOT critical for two-sided filters:
       at every copy the two-sided gradient (marginals of Phi_r(C) C* and C* Phi_r(C)) is ~1e-2 while its squeeze
       (Hermitian) part vanishes. So the "one copy is not enough" phenomenon is specific to SQUEEZES.
     - SC-ORB2 (candidate): for C thick at copy s, inf of R over {(g (x) 1) C (h (x) 1)^T : g, h in GL(3) at copy s} is
       attained only on the boundary (thin at s). If true at ONE copy, EP_{n-1} => EP_n immediately (R(C) >= inf over thin).
       Descents: 16/16 reach the thin boundary (n=2 random 10; n=3 from both squeeze one-copy minima, which now descend
       0.297 -> 0.159 and 0.262 -> 0.128), and reach much lower values than squeeze-only descents (e.g. 0.069 vs 0.31).
     - Block form: the copy-s orbit is {g X k* : g, k in GL(3)} acting on the 3 x 3 block matrix X = [X_ab]; R depends on
       P1 = g*g, P2 = k*k and a relative unitary W through the trace term only: Tr-contraction with M = sqrt(P2) W sqrt(P1).
       Adversarial search (sc2_adv.py, Hessian with R-invariant directions projected out) running.
361. (00:08-00:12) CAUGHT AN ARTIFACT. sc2_adv.py at n = 3 seemed to find thick STRICT local minima of the two-sided single-copy
     orbit (|grad| 1.4e-13, reduced Hessian min +0.010). But the R-invariant directions (4 scalings + 9 unitary
     conjugations) have rank 12, not 13, and QR of the rank-deficient matrix removed one genuine direction. With a
     rank-revealing projection (SVD) the reduced Hessian at that point has eigenvalue -0.0155: a SADDLE. SC-ORB2 is NOT
     refuted. Fixed sc2_adv.py / sc2_adv2.py; the bogus example was never committed (files removed). Adversarial reruns
     at n = 2, 3 started 00:11 (sc2adv_n*_fixed.log). Lesson: always use rank-revealing projections for gauge removal.
362. (00:12-00:15) SC-ORB2 IS FALSE at n = 3 (verified properly). sc2_adv (fixed, rank-revealing projection) + sc2_adv2:
     thick C (0.26-0.33 at every copy), R = 0.3111, copy-0 two-sided gradient 1.5e-13, Hessian on the 24-dim complement
     of the rank-12 invariant span (unitary conjugations + scalings; R constant along them to 1.7e-16) has min 0.0102;
     300 random complement directions all increase R; 12 perturbed descents return to 0.31107496. Gradient at copies 1, 2:
     0.10, 0.12. PUSHED e86705c (data/two_sided_single_copy_min_n3.npy, code/two_sided_single_copy_min.py). So EVERY
     one-copy version (squeeze SC-ORB, copywise CW-ORB, two-sided SC-ORB2) fails at n = 3; ORB/ORB2 are multi-copy.
     Activation remark: with a PSD environment (Tiles PPT state as the "other copy"), the negative global min must be
     thick at the Werner copy, so one-copy statements cannot hold for general environments; the Werner environment's
     NEGATIVITY on higher-rank operators (q'(sum_a alpha_a beta_a*) can be < 0) is what EP uses: EP_n <=> for all 3-tuples
     of frames, q_{n-1}(sum_a alpha_a beta_a*) <= 2 sum_ab q_{n-1}(alpha_a beta_b*)  (the "(T_3)" form; (T_2) is the
     qubit-site formula).
363. (00:30-00:58, 2 Nov) LEVI-STRONG IS FALSE at n = 2; descent there is pure curvature (univ/levi2.py, ts_polish.py,
     ts_anatomy.py, vc_swap.py, vc_adv.py, clickpoly.py, clickroot_adv.py).
     - LS ("for thick C, min of R over the 1-local two-sided tangent space V_C = {XC + CY} is < R(C)", i.e. the Levi form
       is never PSD at a thick two-sided-critical point) would give ORB2 by a pure eigenvalue argument. Adversarial
       search (crit^2 + kappa sum relu(-eig(Q - m G))^2, inertia-equivalent so gradients are stable) + Newton polish:
       univ/levi2_n2_s8_0_pol.npy, two-sided residual 1.3e-15, R = 0.143505, thickness 0.174, s2/s1 0.443, Levi form on
       the 28-dim complement of C has eigenvalues 0.0037, 0.0063, 0.0125, ... (all > 0). So q_r >= 0 on V_C: no
       holomorphic descent. NOT a counterexample to ORB2: the real two-sided Hessian there has 8 negative eigenvalues
       (min -3.64 in the tangent metric). Real Hessian along (X, Y) = Levi + Re<L, X^2 C + 2XCY + C Y^2>, and
       H(xi) + H(i xi) = 2 Levi(xi), so a Levi-PSD point descends only through the curvature (L-pairing) term:
       best direction Levi +0.85, curvature -4.49 (per unit tangent norm). Any proof of ORB2 must control that term.
     - Variety-critical points (Phi(C) = rC + L, L on ran(A)^perp x ran(B)^perp), Hessian Hv(A',B') = q_r(A'B* + AB'*)
       + 2 Re<L, A'B'*>. The SWAP family (A' = x alpha^T, B' = y beta^T with (x, y) the top singular pair of L, i.e.
       rotate the weaker singular pair of C towards L's top pair) is negative at every thick variety-critical point
       tested: n = 2: 5 data points + 12 random Newton starts (-0.29 .. -5.98), n = 3: 6 random (-0.41 .. -0.57); the
       'normal-only' family (A' perp A, B' perp B) reproduces the full minimum to within 1e-2 everywhere. All these are
       bulk points (R 0.58-0.83). Adversarial search for a thick LOCAL MIN on the variety (vc_adv.py, full Hessian
       penalised, 7 starts at n = 2 incl. from the Levi-PSD point): every run stalls at the thickness floor (R ~ 0.04-0.05)
       and the unconstrained polish slides to THIN global minima (R = 0, Hessian PSD with flat directions; there swap1 > 0
       and swap3 = 0 = the plane-rotation flat direction). No thick local minimum of R on the rank-two variety found.
     - Exact swap-family formula at a variety-critical point (SVD gauge A = [s1 u1, s2 u2], B = [v1, v2], x perp ran A,
       y perp ran B unit, a = sum conj(beta_i) s_i u_i, b = sum conj(alpha_i) v_i):
         Hv = [q(x b*) - r|b|^2] + [q(a y*) - r|a|^2] + 2 Re B(x b*, a y*) + 2 Re(<beta,alpha> <L, x y*>),
       q(x b*) = <x|Lambda^{(x)n}(|b><b|)|x>, Lambda(Y) = Tr(Y) I - Y/2.  Descent iff for some alpha, beta:
         |<L, x y*>| |<beta,alpha>| + |B(x b*, a y*)| > sqrt((q(x b*) - r|b|^2)(q(a y*) - r|a|^2)).
       No usable lower bound on sigma_1(L) found (||L||_F^2 = Var((-1/2)^K), K = number of clicks, but L is spread out).
     - DEAD (quick): the click polynomial G(z) = E[z^K] (G(-1/2) = R) is NOT real-rooted, NOT strongly Rayleigh, and NOT
       stable on Re z > -1/2 (adversarially: roots at +-3.5i at n = 2), so no Lee-Yang / stability route to EP.
     - Reformulation noted: diagonal (PSD C) EP_n <=> Tr[(rho (x) rho)(2F - 1)^{(x)n}] >= 0 for rank-two states rho; the only
       negative part is the global-antisymmetric vector v1 ^ v2 (sectors with an odd number of antisymmetric copies).
     - Priority check 2 Nov 00:40: web search (no all-n result; 2026 work is two-copy) and openai/math tree (no Werner /
       NPT / distillability / tensor-stable files).
364. (01:00-01:14, 2 Nov) Low thick VARIETY-critical points (univ/vc_low.py, vc_dir.py, csym.py).
     - n = 2: three of four biased starts converge to the same thick variety-critical point (univ/vclow_n2_s21_0.npy),
       EXACT: R = (9 - sqrt 41)/20 = 0.129844 (root of 10x^2 - 9x + 1), s2/s1 = (sqrt41 - 4)/5, s2^2 = 1/2 - 2/sqrt41;
       equal local spectra (0.3262, 0.4, 1.2738) at both copies for range AND co-range. Normal form (one local unitary
       per copy, the range eigenbasis): C commutes with Z (x) Z, Z = diag(1,-1,1); range and co-range lie in
       V_even = (K (x) K) + C|11>, K = span{|0>,|2>}, and differ by a rotation by ~29.9 degrees inside K at each copy.
       So the lowest thick critical point at two copies is a Z2-symmetric, non-normal operator whose |1>-excitation
       only occurs as |11>. Full variety Hessian min -0.58 (6 negative), swap1 -0.44 (equal to swap2, swap3).
       Other n = 2 thick variety-critical values found: 1/4 (balanced, L of rank 2), 1/3, 0.588, 0.598, 0.616, 2/3,
       0.7, 0.717, 3/4, 5/6.
     - n = 3: thick variety-critical point R = 0.092641 (thick 0.142, s2/s1 0.268; copies 0 and 2 equivalent; range and
       co-range spectra equal), full min -0.61, swap1 -0.18; no clean Z2 structure in the local eigenbasis. A THIN
       critical point (R 0.099) has swap1 = +0.18 (swap2 negative), so the top-pair swap is not a universal direction
       at non-minimal thin critical points.
     - Shape of the best variety direction at bulk points: A', B' nearly rank one, inside the top-3 singular subspace of
       L, acting on the WEAKER singular pair of C (column weight ~1 on sigma_2) -- the PCA-swap picture; at balanced C
       it spreads over both columns and the Levi part dominates. Crude sufficient condition sigma_1(L) > (1-r) sigma_2(C)
       (uses R <= 1 on rank one) holds at most bulk points but fails at n = 3 (ratio 0.91), so it is not the mechanism.
365. (01:14-01:22, 2 Nov) ONE-EXCITATION CLASS, every n (PUSHED 4101fd7, one-excitation/; allcopy/eclass/eclass.py).
     V = K_1(x)...(x)K_n + C e (planes K_s, e = (x)e_s, e_s perp K_s). If rank C <= 2 and ran C, ran C* in V then q_n >= 0
     (n >= 2). Proof: exact identity q(C) = q(C_K) + |kappa|^2 + |kappa'|^2 + 2^-n|g|^2 + 2(-1/2)^n Re(conj(g) Tr C_K)
     (all off-diagonal partial traces pair e_s with K_s -> 0); rank C_K <= 1: minimise over g + rank-one bound;
     rank C_K = 2: Schur complement g = kappa'* C_K^+ kappa, |g| <= |kappa||kappa'|/s2, so q >= q(C_K) - 2^-n(|t| - 2^n s2)_+^2;
     qubit lemma 2^n q(X) >= (|Tr X| - 2^n s2)_+^2 via l2 triangle inequality on full-weight Pauli coefficients
     (|a| >= s1 by the rank-one bound, |b| <= 2^{n/2} s2 by completeness, |Tr X| <= s1 + s2, 2^n - 1 >= 2^{n/2}).
     Checks n = 2..4 (identity 2e-16, lemma and class minimum >= -4e-16 adversarially). Contains the lowest two-copy thick
     critical point (9 - sqrt41)/20 (Z2-even normal form). Not covered by WZ product ray (no product vector in generic
     ranges) nor Tomar T2 Thms 4.1-4.7 (GHZ backbones + single-copy tails). Modest; general C still open.
     Also pushed 7d3de5b (orbit-notes: Levi form alone does not give ORB2). One proof subagent running on the PSD rank-2
     case for all n (scratchpad/psd_alln).
366. (01:22-01:29, 2 Nov) TWO-SECTOR CLASS, every n (PUSHED 8dd7d83, folder renamed one-excitation/ -> two-sector-class/).
     A_s perp B_s nonzero at every copy, A = (x)A_s, B = (x)B_s; rank C <= 2, ran C, ran C* in A + B => q_n(C) >= 0.
     Identity 2^n q = 2^a Q_a(X) + 2^b Q_b(Y) + 2^n(|P|^2+|Q|^2) + 2(-1)^n Re(TrX conj TrY) (X, Y = diagonal blocks as qubit
     operators on the a resp. b copies of dimension two; 1-dim copies give factor 1/2). Qubit lemma for k = 1 directly
     (2Q_1 - (t-2s2)^2 = 2[s1^2 - (t-s2)^2]) and k >= 2 (Pauli triangle). Cases: both rank <= 1 (rank-one bounds, AM-GM);
     rank X = 2 (Schur: |TrY| <= |P||Q|/s2(X)); both rank 2 (average both Schur bounds, needs a, b >= 1, n-a, n-b >= 1).
     Random orthogonal subspaces (dims (1,1),(2,1),(1,2), random bases) n = 2,3,4: identity 4.4e-15, class min >= -3.3e-16.
     Three or more sectors interfere at partial traces (GHZ-type 1-dim sectors computed by hand: fine for 3 sectors with
     rank 2; Tomar's backbone classes overlap there). General C still OPEN.
367. (01:29-01:35, 2 Nov) Follow-ups to the two-sector class.
     - 3cd3199: wording fix (rank three local reductions are generic, not automatic).
     - Three sectors (pairwise locally orthogonal => all 1-dim, a GHZ-type 3-dim space): q = sum_{i!=j}|c_ij|^2 +
       2^-n sum|c_ii|^2 + (-1/2)^n(|Tr c|^2 - sum|c_ii|^2); nonnegative on rank two since |Tr c|^2 <= 2||c||^2. Trivial; not posted.
     - ONE-SIDED version (ran C in A + B, co-range arbitrary): identity q = q(P_A C) + q(P_B C) + 2(-1/2)^n Re(Tr P_A C conj
       Tr P_B C) verified; class minimum >= -3.6e-16 at n = 2, 3 (allcopy/eclass/onesided.py). No proof yet: q(P_A C) does
       not see the trace component (P_K (x) x y* has q = 0 and trace 2<y|x>), so the rank-two coupling must kill the cross term.
     - The n = 3 low critical point (R 0.0926) is 97.9% in the thin sector KKK (planes = top-2 local supports); its
       excitations sit in pair sectors eeK, Kee (0.8% each) and single sectors; not a two-sector member.
     - Compression-type arguments (q(C) >= q(compression to any class with a strict margin)) are dead at a first zero
       (q(C) = 0 < margin), as for QC.
368. (01:35-01:37, 2 Nov) ONE-SIDED TWO-SECTOR PROVED (PUSHED f80bddb). For ran C in V = A + B (A_s perp B_s), co-range
     arbitrary: q(C) >= q(P_V C P_V) for EVERY rank (split X_A = P_A C by co-range type A_s vs A_s^perp per copy: pieces
     have orthogonal partial traces, each piece >= 0 since the one-copy form is PSD on A_s (x) A_s with dim A_s <= 2 and
     identity where the co-range is in A_s^perp; the T = all piece is >= |P_A C P_B|^2 because B in (x)A_s^perp; cross terms
     between X_A and X_B only at the full trace, where only P_A C P_A and P_B C P_B contribute), then the two-sided theorem.
     Checks n = 2,3,4: difference >= 0.17 on random members, adversarial min -8.9e-16 (attained with co-range in V).
     Symmetric statement with ran C* in V. Still a special class; general C OPEN.
369. (01:37-01:40, 2 Nov) Two-sector class in other dimensions (PUSHED 3fd6cf3): proof needs only dim A_s + dim B_s <= 3,
     so holds for every d >= 3 under that condition. For d >= 4 with two orthogonal planes at every copy (a = b = n), the
     both-rank-2 case of the case split fails as written (crude Schur bound |TrY| <= |P||Q|/s2(X); counter-check of the
     scalar inequality at a' = b' = 1, x = y = 10), although adversarial numerics stay >= -5e-17 (d = 4, 5, n <= 3). Left
     as a stated gap. DAY_REPORT_2026-11-02.md written for the user.
370. (01:40-01:41, 2 Nov) Exact MISMATCH DECOMPOSITION (general C, any planes K_s, e_s = K_s^perp): with blocks C_{T,T'}
     (T, T' = copies where range resp. co-range factor is e), Tr_J kills a block unless (T delta T') cap J = empty and maps
     it to block (T\J, T'\J) with the SAME mismatch set. Hence q(C) = sum_{Delta} q(C^{(Delta)}), C^{(Delta)} = sum_{T delta T' =
     Delta} C_{T,T'}, no cross terms between different Delta; copies in Delta carry identity weight, the others the 5-dim
     D-block form (KK + ee, contains the -1/2 eigenvector sqrt(2/3) w_K + sqrt(1/3)|ee>). The two-sector theorem is the
     case where only two complementary sectors occur, so pinching keeps rank two; in general the pinched pieces have rank
     up to 2 x (number of sectors) and rank two no longer controls them (same wall as before). Not pushed (identity only).
371. (02:05-02:20, 2 Nov) PSD all-n SUBAGENT REPORT (75 min; scratchpad/psd_alln: adv_general.py, prodV_BV.py,
     sector_profile.py, merge_lp.py, thick2.py). NO all-n proof. Proved: (i) PSD_{n+1} => Herm_n => PSD_n (thin
     rho = l1 P_{e1 (x) x'} + l2 P_{e2 (x) z'} gives Q_{n+1}(rho) = Q_n(l1 P_x' - l2 P_z') since K_1(e1,e2) = -1; same as our
     zero identity), so PSD for all n <=> Hermitian rank 2 for all n <=> two-point Cauchy-Schwarz K(x,z)^2 <= K(x,x)K(z,z),
     K = <x(x)z|(2F-1)^{(x)n}|x(x)z>; (ii) product ray in the support => q >= 0 (known); (iii) n = 2: y(x)y = (2F12 - 1) +
     8 P_A (x) P_A. Evidence: max |K|/sqrt(KK) = 1 exactly for n = 2..6 and mixed local dims, extremisers thin; thick-forced
     minimum ratios -0.50, -0.89, -0.85, -0.93 (n = 2..5) -> no uniform thick gap. Stuck: thin case Q_n(X) = Q_{n-1}(A-B) +
     4 Q_{n-1}(C, C*) lands in general non-normal C. Refuted (witnesses): |K| <= 1 (n=3, -3.59), minimiser domination
     (1.39), per-sector CS (n=2), partial-trace LP (n=3), first-level certificate Y3 in PSD + cone{(B(x)B)(2F-1)} (ratio
     1/4 < 9/8), block-merging LP (n=3..6), log-convexity of the N-norm (n=2), linearised 4-replica (n=1), strong goodness
     (two-copy Bell). Also: the mismatch decomposition of item 370 is Parseval for the local reflections Z_S = P_K - P_e
     (C^{(Delta)} = 2^-n sum_S (-1)^{|S cap Delta|} Z_S C Z_S, q invariant), nothing deeper.
372. (02:20-02:22, 2 Nov) Which critical points are two-sector (univ/sector_fit.py; best e-choice per copy in the local
     support eigenbasis, best complementary pair {T, T^c}): n = 2: EXACTLY two-sector (fraction 1.000000) for the lowest
     thick variety-critical point (9 - sqrt41)/20, the repo point variety_critical_n2 (R 0.717) and the Levi-positive
     orbit-critical point (R 0.1435); 0.99 for R = 1/4, 0.45-0.91 for the others. At n = 2 this is symmetric criticality:
     range and co-range in the +1 eigenspace of Z (x) Z (Z = P_K - P_e) is exactly K(x)K + ee. n = 3: low point 0.963, bulk
     point 0.18 -> no such structure; the +1 eigenspace of Z^{(x)3} has four sectors (empty, pairs), which interfere.
     Audit subagent launched 02:21 on the two-sector theorem (scratchpad/audit_two_sector).
373. (02:22-02:44, 2 Nov) AUDIT of the two-sector theorem (subagent, 21 min, scratchpad/audit_two_sector): PASS WITH FIXES,
     no mathematical error (identity to 2e-14 for n = 1..4 and all ranks; qubit lemma k = 1..5 adversarial gap >= +8e-17;
     class minimum >= -3.5e-17 for n = 2..5 incl. edge cases; corollary exact smallest eigenvalue >= -7e-15). Fixes applied
     and PUSHED 66ae072: WZ Thm 7.3 is a three-copy statement (proof extends); 'no product vector' needs a + b >= 2; two-sided
     class with a, b <= 1 lies inside Tomar T2 Thm 4.1 up to local unitaries, and n <= 3 follows from known results, so the
     NEW content is a >= 2 or b >= 2 at n >= 4 plus the one-sided corollary; corollary splitting = T2 Lemma 4.8 argument
     (credited); rank-one bound = Song-Chen Prop 8; with a = b = 1 the corollary covers range in span{0^k, 2_i 0^{k-1}, 1^k,
     2_j 1^{k-1}} (i != j) with arbitrary co-range, part of an open case of T2 Sec. 8.
374. (02:44-02:48, 2 Nov) PUSHED 5e1b827, f58f296 (two-sector README: the corollary covers range in span{0^k, 2_i 0^{k-1}
     (i in T0), 1^k, 2_j 1^{k-1} (j in T1)}, T0 cap T1 = empty, any co-range = Tomar's V0 + V1 with backbone tails on
     disjoint copies; what stays open of T2 Sec. 8 is shared tail copies outside Tomar's conditions). Remark: GHZ copies
     (no tails) are thin, so with <= 3 tail copies everything follows from EP_3 by thin removal; ours is new for >= 4 tail
     copies. Reduction checked by hand: for C = sum_{c,c'} C_cc' (x) |c^G><c'^G| on g GHZ copies,
     2^g q = 2^g[q_A(C01) + q_A(C10)] + q_A(C00) + q_A(C11) + 2(-1)^g Re B_A(C00, C11) (monotone in g within a parity).
     DEAD: 'every mismatch piece q(C^(Delta)) >= 0' with planes = top-2 local supports (univ/mismatch_adv.py): -0.094 at
     n = 2 (pieces have rank up to 2 x #sectors; at the n = 3 critical points all pieces happened to be >= 0).
375. (02:48-02:50, 2 Nov) Co-range compression monotonicity q(C) >= q(C P_V) for ran C in a SUM OF SECTORS V (fixed planes;
     allcopy/eclass/compress_sectors.py, adversarial): FAILS for families containing adjacent sectors (distance 1: -0.31),
     FAILS for {empty, 01, 23} at n = 4 (-0.15) although distance 2, HOLDS (to 1e-16) at rank 2 for {empty, 01, 12} (n = 4),
     the even-size family at n = 3 and n = 4 (V_even = +1 eigenspace of Z^{(x)n}); but the even family FAILS at rank 6
     (-0.5, n = 3), so unlike the two-sector case it is not a rank-free sector argument. V_even (n = 3) contains the pair
     sectors seen at the n = 3 low critical point; EP on V_even two-sided is a natural next class (not attempted).
376. (02:50-02:53, 2 Nov) PUSHED 19a5b0e (orbit-notes: lowest two-copy thick variety-critical point (9 - sqrt41)/20 lies in
     the two-sector class; the three-copy one 0.0926 does not). Three-copy adversarial thick-local-min search on the variety
     (vc_adv.py n = 3, seed 31, start 0): stalled at the thickness floor (R 0.013, 27 negative Hessian directions) and the
     unconstrained polish slid to a thin global minimum (R = 0) -- same behaviour as n = 2. Run from the n = 3 low critical
     point (seed 32) in background (task bm5dfxpwb).
     Remark: M_{1/2} = (1/4) M_1 + (3/4) M_{1/3} per copy (M_t = I - 3t|w><w|; M_1 block-positive, M_{1/3} = projector onto
     w-perp) -- the endpoint is the 1:3 mixture of the rank-one-positive and the CP points; expanding the tensor power gives
     terms M_1^{(x)S} (x) M_{1/3}^{(x)S^c} that are only 1-block-positive, so no direct consequence.
377. (02:53-03:05, 2 Nov) EXACT three-copy thick variety-critical points (vc_adv.py seed 32 from the 0.0926 point, then
     Newton polish; univ/vcadv_n3_s32_{0,1}_pol.npy). Both saddles; adversarial Hessian-PSD search could not flatten them.
     (a) R = (3 - sqrt5)/8 = 1/(4 phi^2) = 0.0954915 (root 16x^2 - 12x + 1), s2/s1 = sqrt5 - 2, local spectra (1/3, 1/3, 4/3)
         at every copy for range and co-range; range in |f f f> + strings with exactly one f (f = top local eigenvector):
         an odd-parity sector family. Full Hessian min -1/3 (30 negative), swap1 -0.232.
     (b) R = (67 - sqrt2329)/216 = 0.0867606 (root 108x^2 - 67x + 5), s2/s1 = root of 27x^2 + 80x - 27; local spectra
         (0.2716, 0.3457, 1.3827) at every copy; |C| in the local eigenbases is EXACTLY invariant under copy permutations
         (7e-15) but the range is not bosonic (weight 0.77 in Sym^3 after optimal local phases). Full min -0.278 (15 neg),
         swap1 -0.278. LOWEST thick critical value found at n = 3 (n = 2: (9 - sqrt41)/20 = 0.12984; ratio 0.668).
     Seed 31 (3 random starts): all slid to thin global minima (R = 0). No thick local minimum of R on the variety found at
     n = 3 either. Low thick critical points are exact and symmetric (two-sector at n = 2; parity / permutation-symmetric
     at n = 3) -- symmetric criticality, but symmetry of a global minimiser is not forced, so no proof route.
378. (03:05-03:06, 2 Nov) PUSHED 295f7f4 (orbit-notes: table of exact low thick critical points on the variety, n = 2: (9 -
     sqrt41)/20; n = 3: (3 - sqrt5)/8 and (67 - sqrt2329)/216; all saddles; code/exact_critical_points.py verifies R to 1e-16,
     criticality residual <= 7e-15, Hessian negative directions 6 / 30 / 15).
379. (03:06-03:11, 2 Nov) n = 4 biased search for low thick variety-critical points (vc_low.py 4, target 0.06, 2 starts):
     Newton polish did not converge (residual 1e-3..4e-3) and both ends are THIN (thickness 0), R 0.065-0.069; full Hessian
     still negative (32 negative directions, min -0.16..-0.21) but swap1/2/3 POSITIVE (+0.08..+0.15) there. So the swap
     family fails at near-critical thin points also at n = 4 (irrelevant for EP, thin points are covered by induction).
     Slice identity at one copy with a plane K_s and e_s (recorded for completeness): q_n(C) = [Ke/eK contractions >= 0] +
     [thin part of the KK block >= 0, given EP_{n-1}] + (1/2)[q'(Tr_s(R_e C)) - q'(Tr_s(P_K C))], R_e = 1 - 2|e><e| --
     the last bracket involves q' on rank <= 6 operators, the usual obstruction.
380. (03:11-03:17, 2 Nov) DEAD: complementary pairing of mismatch pieces q(C^(Delta)) + q(C^(Delta^c)) >= 0 (planes = top-2
     local supports; univ/mismatch_pairs.py): -0.076 at n = 2, -0.093 at n = 3. So the compensation in the two-sector proof
     (Delta = empty piece vs Delta = all piece, linked by the Schur complement) does not generalise piecewise.
     Bosonic sector (notes re-read): our two-sector class is the bosonic pair E_0 + E_n; for general E_l + E_m the
     interference sits at j >= |l - m| annihilations and the off-diagonal blocks have weight d(a,b) = C(b,a) 2^-b (can
     vanish), so the Schur control is weaker; not pursued.
381. (03:17-03:24, 2 Nov) Fresh-eyes proof subagent launched (scratchpad/fresh_mechanism; new mechanisms only, dead list
     supplied). Meanwhile:
     - Bosonic two-occupation classes (allcopy/bos2/two_occupation.py): rank-two C with range and co-range in E_l + E_m
       (Sym^n, z-occupation sectors) are nonnegative in all tested cases n <= 4 (E0+E1, E0+E2, E1+E2, E1+E3, E0+E1, E1+E3,
       E2+E4): minima 0 (zeros inside) or positive (E1+E2 n=2: 0.146; E1+E3 n=3: 0.083; E2+E4 n=4: 0.054). The two-sector
       Schur argument does not transfer: off-diagonal blocks E_l C E_m have pair weights d(a,b) = C(b,a)2^-b that can
       vanish. Not pursued (user: bosonic-only is not the goal).
     - wedge^4 / determinant reformulation: EP_n <=> det of every 2x2 (V_A (x) V_B) compression of M^{(x)n} is >= 0 (2-qubit
       PT criterion; compressions of W are PSD so at most one negative eigenvalue) <=> <v|wedge^4(M^{(x)n})|v> >= 0 on
       squared-Plucker vectors v in S_(2,2)(A) (x) S_(2,2)(B). No convex certificate: at n = 1 these v span all 36 dims and
       wedge^4 M is indefinite there (eigenvalues -1/2..+1/2) (allcopy/bos2/wedge4.py).
382. (03:24-04:54, 2 Nov) FRESH-EYES SUBAGENT REPORT (92 min, scratchpad/fresh_mechanism: core.py, tep.py, purity.py,
     coins.py, ep_d.py, identities.py): no working mechanism. Refuted at n = 2 (witnesses): (1) trace-norm strengthening
     q_n(X) >= 0 when ||X||_1^2 <= 2||X||_2^2 (would induct since partial traces don't raise the trace norm): rank-3 X with
     s = (1, 0.2767, 0.2245), ratio 1.9998, R = -0.0539; (2) separable-ball criterion (purity of normalised 2-qubit
     projections of W^{(x)n} <= 1/3): max 9/25 at n = 2 on U = V = span{|00>,|11>} (doubly thin plane); (3) covariant-
     environment closure (Lambda (x) Xi positive for covariant positive Xi): false trivially (Xi = id on M_6), co-CP cap
     2-positive fails by PPT activation; (4) independent-coin click simulation (click pattern of rank-2 psi = mixture of
     product coins with bias in {0, 2/3}): weight -1/6 at n = 2 (C = projector onto two orthogonal max-entangled
     copy1/copy2 vectors, p10 = p01 = 0, p11 = 2/9). Exact identities (checked): (a) product-2-design form q(C) = 4^-n sum over
     product MUB bases sum_ij |C_ji|^2 prod_s w(i_s, j_s), w = -1/2 if equal, 3/2 else; (b) inverse-map form via the
     reduction map; (c) n = 2 PSD case <=> one-body purity inequality P1 + P2 <= 2 P_R + 1/2 for pure states on C2 (x) C3 (x)
     C3 (a one-body quantum-marginal problem; does not extend to n >= 3); (d) average-compression form of EP_2 (gap = q_2/6).
     EP_2 numerically also for d = 4, 5. Nothing on 'no thick local minimum'.
383. (04:54-04:58, 2 Nov) Two-sector class with FREE copies (allcopy/eclass/free_copy.py): range (and co-range) in
     C^3^{FREE} (x) (A' + B'); numerically q >= 0 (n = 3, 4; 1 and 2 free copies; one- and two-sided; minima ~ -2e-16).
     Exact identity with one free copy (m = n-1 sector copies): 2^m q_n(C) = 2^a Q_a(X^) + 2^b Q_b(Y^) + 2^m [q_1(P^) + q_1(Q^)]
     + 2(-1)^m Re B_1(T_X, T_Y), Q_a = <vecX^|M_1 (x) Pi^{(x)a}|vecX^> (>= 0 for rank 2), q_1 = one-copy form at the free copy
     with identity weight elsewhere (>= 0 for rank 2), T_X = Tr_{A'} X^, T_Y = Tr_{B'} Y^ (3x3), B_1 = one-copy bilinear form.
     Obstruction: q_1(P^), q_1(Q^) can vanish (P_K-type copy-1 factor), so the Schur bound |T_Y| <= 2^{b/2}|P^||Q^|/s2(X^)
     is no longer paid for by the off-diagonal channel -- same failure mode as the bosonic E_l + E_m case. Not pursued.
384. (05:05-05:12, 2 Nov) Free-copy class thickness margins (allcopy/eclass/free_copy_thick.py, n = 3, copy 0 free): min R at
     thickness >= 0.05 is 0.041-0.047 (R/thickness 0.83-0.95); at >= 0.15 it is 0.046-0.105 (R/thickness 0.31-0.70). No thick
     zeros in the class; margin roughly linear in thickness (like the two-copy theorem).
385. (05:13-05:43, 2 Nov) Priority check (web, 05:35): nothing new; frontier = July 2026 two-copy papers + Wu-Zou three copies;
     our repo is the only all-n source found. NEW conjecture QQ1 (global compression, no induction needed): every rank-2 C
     has planes K_s with q(C) >= q(P_K C), P_K = (x)_s P_{K_s}; since range in a product of planes makes the form PSD (Tomar
     separable decomposition at every copy), QQ1 => EP_n directly. Tests (allcopy/qq1/): holds at all orbit-notes critical
     points (n = 2 ratio min_P q(PC)/q(C) 0.03-0.37) and random C (~0.05); adversarial max of the ratio: n = 2 -> 0.68,
     n = 3 -> 0.66 (900 Adam steps, inner min with 40 restarts), creeping, no violation. Exact averaging identity: for
     independent Haar w_s, E q_t(P_w C) = ((8-t)/12)^n q_{t'}(C), t' = 5t/(8-t) (t = 1/2: (5/8)^n q_{1/3}), checked by MC.
     Useless for a proof (fails at thin zeros, where only the adapted plane works); QQ1 is a strengthening of EP, not a route.
     Subagent launched 05:42 on the ONE-FREE-COPY class (scratchpad/free_copy_proof): prove/refute; it would also cover
     Tomar Sec. 8 with |T_0 cap T_1| = 1.
386. (05:44-05:52, 2 Nov) Re-derivations this hour, all equivalent to EP (logged so they are not retried):
     - Channel form: EP_n <=> (id_2 (x) Psi^{(x)n}) maps every state on C^2 (x) (C^3)^n to a PPT state, Psi(Y) = Tr(Y) I - Y^T/2
       (Werner-Holevo-type CP map, Choi W_1); <=> Z(rho) = sum_J (-1/2)^|J| rho_{eJ} (x) I_{J^c} >= 0 for every state rho on
       e (x) [n] (qubit e) <=> F_e (x) W_n block-positive across replicas (= LP / symmetry-type distributions, dead).
     - Fock/Bargmann: F_C(Z_1..Z_n) = Tr[C (x) Z_s^T] (rank 2: trace of a 2x2 compression), q = <F, Gamma(phi) F>; splitting
       phi = |phi|^{1/2} U |phi|^{1/2} gives q = ||H_even||^2 - ||H_odd||^2 for the global trace-mode flip (U = (-1)^{N_I}).
       Same click expansion; no new handle.
     - Multi-isotropic 2-bp cone K_n is NOT tensor-stable: M (x) Pi_omega fails even block-positivity (psi = alpha (x) beta,
       alpha = beta = sum_i |ii> across copies). Any induction must avoid generating F (x) W-type pieces.
     - "Positive cross-term gauge" (choose GL(2) gauge with Re W'_{12,21} >= 0) fails at every zero (cross term = -1/2 there).
     - Filtered-Werner RG (W (x) W in cone of filtered D-dim Werner + SEP) was already dead (item 34: aa-weight 0.36 > 1/3).
387. (05:53-05:56, 2 Nov) QQ1 with EXPLICIT planes is dead: K_s = top-2 eigenspace of the range marginal gives
     q(P_K C)/q(C) = 1.62 at the lowest two-copy critical point and 2.3 adversarially (allcopy/qq1/qq1_top2.py). QQ1 needs
     optimised planes (no closed form), so it stays a strengthening of EP, not a route.
388. (05:56-06:00, 2 Nov) ORB-mu re-tested (allcopy/qq1/mu_torus.py, mu_dir.py): the squeeze Hessian restricted to the 2n-dim
     abelian torus of traceless squeezes diagonal in the eigenbasis of mu_s = Tr_other(CC^* + C^*C) is NEGATIVE at every
     stored critical point, incl. the COPYWISE minima (where every single-copy squeeze ascends): copywise_min_n3 torus min
     -0.019 (2/6 neg; full -0.068), single_copy_min_n3 -0.041, golden n=3 -0.009 (5/6 neg), lowest n=3 -0.007 (5/6),
     n=2 low -0.071 (equal to the full squeeze min), levi n=2 -0.085 (= full). Shape of the most negative direction: a
     rebalance inside the WEAK local plane (two smallest mu-eigenvectors), h_s ~ (+1,-1,0), same sign at every copy at the
     copy-symmetric low points; at copywise_min signs differ across copies; at levi_positive it is middle-vs-top with
     opposite signs at the two copies. So the descent lives in the 2n-dim torus (= memory's 'mu torus always had descent',
     now also at the copywise minima). On the torus, R = N/D with N, D multi-quadratic in the diagonal entries p_s of the
     squeeze, and R'' is the second-moment matrix [M_ss'] of the signed weight measure w = n - r d on (Z^3)^n, determined
     by its one- and two-copy marginals. ORB-mu <=> [M_ss'] (traceless part) is never PSD at a thick critical point.
     Adversarial runs (mu_adv.py, mu_adv2.py) launched 05:54/06:00: push torus lam_min -> 0 only away from criticality so far
     (|grad|^2 ~ 1e-2 at lam_min ~ -0.005, n = 2).
389. (06:01-06:08, 2 Nov) ORB-mu REFUTED at n = 3 (allcopy/qq1/mu_adv5.py -> polish_crit.py; data allcopy/qq1/torus_pd_n3.npy):
     a genuine thick squeeze-critical point (|grad|^2 = 8.6e-20, R = 0.257316, local spectra (0.169,0.260,0.571),
     (0.139,0.316,0.545), (0.107,0.299,0.594)) whose Hessian on the 6 traceless local-support-torus directions is POSITIVE
     DEFINITE (min +0.0029). ORB still holds there: full squeeze Hessian min -0.0835 (10 negative); weak-plane su(K)
     directions also descend (-0.048). At the companion point torus_flat_n3.npy (R 0.2671, torus min -7.6e-5) the most
     negative full direction (-0.088) is 80% weak<->top off-diagonal squeezes. So the memory line 'the 2n-dim mu torus
     always had descent' is FALSE; the adversary needed only ~1500 Adam steps from copywise_min_n3. At n = 2 the same
     adversaries stall away from criticality (|grad|^2 ~ 0.025), so the torus works at two copies only.
     Coherent weak-plane su(2) average with best signs was negative at all stored points (su2_avg.py) but it depends on
     eigenvector phase conventions; ORB-K (Hessian on (+)_s su(K_s), 3n dims) adversaries at n = 3 are approaching
     criticality with su(K) Hessian ~ 0 (|grad|^2 ~ 2.6e-4 at 06:08) -> likely also false. Conclusion: no abelian or
     weak-plane subfamily carries the descent; the full non-abelian squeeze algebra is needed (consistent with item 349ff).
390. (06:09-06:18, 2 Nov) Checks at the ORB-mu counterexample and the bosonic sector (allcopy/qq1/abc_tests.py,
     allcopy/bostrace/bos_trace.py, bos_trace2.py, bos_ray.py).
     - torus_pd_n3 is a TRIVIAL saddle for the orbit-notes families: rank-one squeezes along non-eigen e descend at every
       copy (min_e R'(<e|C|e>) = 0.405-0.444 < 2r = 0.515) and qubit-plane traces descend (-0.012..-0.037); only the
       top-two rebalance (a torus direction) fails. The public orbit-notes statement "every point is caught by (a), (b)
       or (c)" still holds.
     - Bosonic thick squeeze-critical points (G^{(x)n} orbits; bosonic-critical = fully squeeze-critical by symmetry):
       n = 2 R = 1/3 (thick 0.63); n = 3 R = 0.07442 (thick 0.12) and 0.07765 (thick 0.18) -- BELOW the lowest general
       variety-critical value 0.0868 known at n = 3; n = 4 R = 0.039-0.047 (thick 0.03-0.10). All saddles: 2 negative
       directions of 8 (a degenerate pair), lying ENTIRELY in the weak-plane su(K) (overlap 1.0).
     - The full su(3) trace of the bosonic Hessian (coherent average, Casimir terms cancel exactly at critical points) is
       POSITIVE everywhere (+0.22 at n = 2, +1.3..1.95 at n = 3): averaging over su(3) cannot work. The su(K) trace is
       negative at n = 3 (-0.04, -0.14) but positive at n = 4 (+0.002, +0.035): the rebalance sigma_z^K ascends, the
       pair sigma_x^K, sigma_y^K descends.
     - Straight weak-plane rays exp(tau sigma_n^K) are NOT monotone: R dips to 0.013-0.047 then rises to the rank-one value
       2^{-n} = 1/8 at tau -> infinity. Bosonic ORB would need aimed (curved) paths, as in the general case.
391. (06:16-06:31, 2 Nov) PUSHED bd38518 (werner-npt-research):
     - two-sector-class: ONE FREE COPY section (subagent result, re-derived step by step by me, separate check code
       code/check_free_copy.py, logs n = 3, 4): identity; Lemma L |B_1(Z,W)|^2 <= psi(Z)psi(W), psi = ||Z||_1^2 - |TrZ|^2/2,
       any square matrices (rank-one CS + Jensen); Lemma R (rank-one X with a free copy: sum_mu q1(X_mu) >= psi(X_0));
       Theorem A (rank X, Y <= 1, rank P, Q <= 2 => q_n >= 0, C up to rank 6); Corollary B (rank-2 C, range spanned by one
       vector of C^3(x)A and one of C^3(x)B, ANY co-range); block-triangular members. Scope: n = 2 class = everything, so
       the general case contains EP_2; new only n >= 4; Tomar Sec. 8 with one shared tail copy NOT newly covered (Tomar
       already excepts ranges spanned by one vector per backbone). Open: a diagonal block of rank 2 (q~ terms vanish on
       projector-like P, Q; Lemma L overshoots by 2 s1 s2 there).
     - orbit-notes: 'Natural families of directions are not enough' (torus_pd_n3, suk_pd_n3, code/restricted_families.py,
       finite differences). ORB-K (weak-plane su(2)) refuted at n = 3 too (suk_pd_n3: su(K) Hessian PD +0.0025, torus
       -0.063, full -0.151). Both points are caught by families (a)/(b) (and (c) for suk_pd). ORB-pair adversaries stall
       (|grad|^2 >= 8.5e-4): pairs of copies still always enough at n = 3.
392. (06:33-06:46, 2 Nov) "Pairs suffice" (ORB-pair) adversaries (allcopy/qq1/pair_adv.py; objective |grad|^2 + penalty on
     min over pairs of the pair-block Hessian):
     - n = 4 from copywise_min_n4: 400 steps, |grad|^2 1.1e-3, pair lam_min ~ -2e-4 (no criticality).
     - n = 3 long continuation (3000 steps, lr 3e-3): |grad|^2 8.5e-4 -> 2.5e-5 with every pair block ~ 0, but the
       thickness sits AT the floor 0.100 (penalty active): the pair-flat set is approached only by pressing toward the thin
       boundary (cf. the withdrawn near-boundary artifacts of item 349). Floor lowered to 0.03 at 06:46 to see whether it
       converges inside or slides to the boundary.
     Audit subagent on the pushed free-copy section launched 06:37 (scratchpad/audit_free_copy).
393. (06:46-06:55, 2 Nov) AUDIT of the pushed free-copy section (subagent, scratchpad/audit_free_copy, own code n = 2-5):
     PASS WITH FIXES, no mathematical error. Fixes applied and PUSHED 35a16f8: (1) Corollary B proof made explicit (piece
     T = {1..m} keeps the copy-0 trace -> its q_n is q~ of it >= q~(P); cross terms J = {1..m} and {0..m}); the compression
     step NEEDS rank C <= 2 (at rank 3, q_n(C) - q_n(P_V C P_V) reaches -0.5|C|^2); (2) scope: Theorem A at ranks 3-6 is
     NOT covered by the known rank-two n <= 3 results; (3) wording/hypotheses (n >= 2; ran C, ran C* in V; Lemma L attained
     at W = Z rank one, ratio never > 1). Audit also: rank conditions matter (rank X = 2, rank Y = 1, P = Q = 0 goes
     negative, -0.5 at n = 2); general rank-two members on V: no negative value found.
     Pair-flat candidate (n = 3, floor 0.03): L-BFGS polish stuck at |grad|^2 = 6.04e-6 > 0 (thick 0.071, pair lam ~ -1e-6):
     a constrained local min of |grad|^2 with positive value, so no pair-flat thick critical point there. "Pairs suffice"
     survives at n = 3 (and n = 4 adversary stalls at |grad|^2 1.1e-3).
394. (06:57-06:59, 2 Nov) Bosonic canonical off-diagonal weak-plane trace T_off = Hess(dGamma sigma_x^K) + Hess(dGamma sigma_y^K)
     at bosonic thick critical points (allcopy/bostrace/bos_off.py): n = 2: -0.386, -0.471 (R 0.1298, 0.1293); n = 3: -0.32,
     -0.41 (R 0.0744, 0.0777); n = 4 (R 0.0510-0.0511): -0.0008, -0.0029, +0.0118 (2x2 block still has eig -0.00095).
     So T_off is NOT a universal certificate at n = 4. Every canonical average tried tonight (su(3) trace, su(K) trace,
     T_off, torus, weak planes) fails somewhere; only "some pair of copies" survives.
395. (06:59-07:05, 2 Nov) Two more certificates dead:
     - Merged two-copy domination (allcopy/eclass/merged_test.py): treating all sector copies of the free-copy class as one
       Werner copy, q_n >= c q2^merged FAILS for every c > 0 (members with q_n = 0, q2^merged = 1).
     - Coherent su(3) pair average with optimised relative frame U (allcopy/qq1/pair_swap.py): negative at copywise_min,
       torus_pd, suk_pd, but POSITIVE (+0.033) at the lowest exact n = 3 point (R 0.0868) where the pair block is -0.007:
       full su(3) averaging dilutes the single descent direction (the coherent weak-plane rebalance).
     Pattern: at the LOWEST critical points the descent is the coherent weak-plane rebalance (a torus direction); the torus
     counterexamples sit at R 0.26-0.32. Since the EP reduction only needs r <= 0, test "low-R ORB-mu" next.
396. (07:01-07:05, 2 Nov) LOW-R ORB-mu survives at n = 3 (allcopy/qq1/mu_low.py, mu_low_polish.py): adversary = |grad|^2 +
     penalty on torus Hessian (margin 0.001 or 0) + cap R <= 0.1 (lowest thick critical values at n = 3 are 0.074-0.087),
     started at the exact low points (golden, lowest) and at torus_pd_n3. Every run pushes R UP to the cap, and the
     L-BFGS polish of the constrained objective sticks at |grad|^2 = 6.3e-6 (margin 0.001) and 4.5e-6 (margin 0), with
     both constraints active. So no torus-flat thick critical point with R <= 0.1 was found; the torus counterexamples
     need R ~ 0.26-0.32. Refined conjecture ORB-mu_low: at thick squeeze-critical points with small R (in particular
     R <= 0, the only case the EP reduction needs) the 2n-dim local-support torus has descent; at the lowest points the
     descent is the coherent weak-plane rebalance h_s ~ (+1, -1, 0). On the torus R is a ratio of multi-quadratic forms
     (p^(x))^T N p^(x) / (p^(x))^T D p^(x), D = |C|^{o2} in the mu-eigenbasis -> a finite-dimensional algebraic target.
397. (07:05-07:08, 2 Nov) PUSHED 8587a05 (orbit-notes): pairs of copies still carry the descent (n = 3 stuck at
     |grad|^2 6e-6, n = 4 at 1.1e-3); torus descent at low values (R <= 0.1 cap at n = 3, stuck at ~5e-6). Stated
     explicitly that at R <= 0 the torus statement is equivalent to EP_n given EP_{n-1} (locates, does not prove).
398. (07:07-07:15, 2 Nov) Bosonic lowest thick squeeze-critical values (allcopy/bostrace/bos_fast.py, Sym^n(C^3) directly via
     the annihilation formula): n = 2: 0.129300; n = 3: 0.074423 (also 0.077653); n = 4: 0.039146 (also 0.0440, thick
     0.02); n = 5: 0.020090. Ratios 0.58, 0.53, 0.51 -> R_min,thick ~ 0.65 * 2^-n (NOT 1/n), slightly below the rank-one
     value 2^-n. All saddles (Hessian min -0.12, -0.08, -0.05, -0.03). Many starts slide to thin zeros.
399. (07:15-07:21, 2 Nov) Bosonic low points are SQUEEZE-critical only (allcopy/bostrace/bos_vcheck.py): squeeze gradient
     ~1e-9 but full rank-two-variety gradient 1e-4..8e-4 (n = 2: R 1/3; n = 3: R 0.074423, 0.077654). Their values lie
     in the squeeze-critical ranges already stated in orbit-notes (n = 2: 0.10-0.13; n = 3: 0.05-0.08; n = 4: 0.03-0.05),
     so the public 'lowest variety-critical' statements ((9-sqrt41)/20, (67-sqrt2329)/216) need no correction.
     n = 6 bosonic search: all starts slide to thin zeros (no thick critical point found in 6 starts).
400. (07:21-07:29, 2 Nov) NEW: TWO FREE COPIES (PUSHED 5ce711e, two-sector-class 'Two free copies'). With F = f free copies,
     the identity holds with q_F; Lemma R generalises (W_F >= 0): sum_mu q_F(X_mu) >= 2 sum_ab q_F(x_a y_b^*) - q_F(X_0).
     For rank X, Y <= 1: 2^m q_n(C) >= 2 q_{F+K}(xy^* (+) e^{i phi} x'y'^*) + 2^m (q~_F P + q~_F Q), K = A (+) B as ONE extra
     copy of arbitrary dimension. So rank-one free-copy classes with f free copies reduce to EP_{f+1} with one factor of
     arbitrary dimension. f = 1: two-copy theorem (FHPV/BGH, arbitrary dims) -> second proof of Theorem A. f = 2: Tomar
     Thm 1.2 (three copies, arbitrary H_1, H_2, H_3, computer-assisted) -> Theorem A2 + Corollary B2 for every n.
     Checks (allcopy/eclass/two_free.py = repo code/check_free_copies.py): identity <= 3.9e-15, Lemma R_F gap >= 0,
     reduction slack >= -1.5e-15, Thm A2 / Cor B2 adversarial minima >= -2e-16 at n = 4, 5 (incl. planar sectors).
     Referee subagent launched 07:29 (scratchpad/audit_two_free).
401. (07:29-07:33, 2 Nov) THEOREM C (exact reduction, verified, not yet pushed): if at most one sector copy has a planar
     A_s and at most one a planar B_s (others type (1,1)), then for EVERY C on H_F (x) (A + B):
       2^m q_n(C) = 2 q_{F+K}(U C) + (2^m - 2)(q~_F(P) + q~_F(Q)),  U = P_A + (-1)^{m+1} P_B,  K = A (+) B (dim <= 4),
     because for a <= 1 the Lemma-R inequality is an equality for every X (the single planar copy IS the extra copy:
     sum_{mu=0..3} q_F of Pauli components = 2 sum_ab q_F(X_ab)). Hence for f <= 2 every rank-2 C in the class has
     q_n >= 0 for every n (two-copy theorem f = 1; Tomar Thm 1.2 f = 2), NO rank condition on blocks. Core new case:
     n = 4, two free copies + types (2,1), (1,2): range/co-range in C^9 (x) (K_3 (x) e_4 + e_3 (x) K_4), thick everywhere.
     Checks (allcopy/eclass/theorem_c.py): identity <= 2.5e-15 (random C any rank); adversarial min q_n over rank-2
     members >= -2.6e-16 at n = 3, 4, 5. Sector domination for a >= 2 is FALSE for rank-2 X (gap -2 ||X||^2, the vec-picture
     operator is 2 R_1 (x) R_2 with R = 1 - 2 Phi on the planar qubits), so this route stops at one plane per side.
402. (07:34-07:40, 2 Nov) GROUPED REDUCTION (verified; section drafted, push after the two-free referee): split the
     sector copies into g groups each with <= 1 planar A_s and <= 1 planar B_s; collapse each group to one copy
     K_i = A_i (+) B_i (dim <= 4). EXACT for every C: q_n(C) = 2^{g-m} q_{F+K_1..K_g}(UC) + (1 - 2^{g-m})(q~_F P + q~_F Q),
     U = P_A + (-1)^{m-g} P_B. Theorem C: f + max(a, b, 1) <= 3 => q_n >= 0 for every rank-2 C in the class (Tomar Thm 1.2
     for f + g = 3; two-copy theorem for f + g = 2). f = 1: up to two planes per side; f = 2: one per side. Tomar Sec. 8
     shared tails covered when |T0 cap T1| + max(|T0\T1|, |T1\T0|, 1) <= 3, any co-range (one-sided corollary).
     Checks: check_grouped_sectors.py (n = 4 a=2 b=1; n = 5 a=b=2, f = 1): identity <= 5.1e-16, minima >= 0.
403. (07:41-07:52, 2 Nov) Two-free-copies REFEREE: PASS WITH FIXES, no math error (own code n = 4, 5; input theorems
     sanity-checked in mixed dims; controls go negative when rank hypotheses dropped). Key: the reduction needs the
     phase e^{i phi} = (-1)^{m+1} (wrong phase fails by up to -0.076); Corollary B2 must invoke Theorem A2. Fixes +
     Theorem C ('Grouping the sector copies') PUSHED c5beac2. Grouping referee launched 07:52 (scratchpad/audit_grouping).
404. (07:52-08:25, 2 Nov) GROUPING REFEREE: PASS WITH FIXES, no math error (652 identity tests n = 1..5, every valid g, ranks
     1..full; controls: wrong sign of U and two planes in a group both break the identity; Theorem C adversarial minima
     >= -5.6e-16 two-sided and -1.3e-15 one-sided; example thick, lambda_min/lambda_max >= 0.142 at all four copies; gap
     minimum exactly -2). Fixes applied and PUSHED 0eb7992: explicit derivation of the identity, embedding of A+B in
     K_1..K_g, one-sided statement, example renamed (planes L_3, L_4), Sec. 8 subspaces listed, gap remark made exact
     (2^m q_n(X) - 2 q_{F+{A}}(X) = 2 x form with coefficient -1 at the two planar copies; min -2 at
     X = |0..0><1..1|_F (x) 1/sqrt2 1_{A_s} (x) |a><a'|), novelty: new at n >= 4, Tomar merges copies differently (LP over
     grouped norms in T1, merging step in the proof of T2 Thm 4.6). New logs: check_group_gap.log, more restarts (up to
     12), Sec. 8 shapes {0,1,2}/{0,3} (g = 2) and {0,1,2}/{0,1,3}.
405. (08:10-08:25, 2 Nov) THREE GHZ SECTORS (new, pushed in 0eb7992, NOT refereed): r sectors S_i = (x)_s V_{i,s}, mutually
     orthogonal at each sector copy, groups with <= 1 planar factor per sector per group: the collapse identity holds iff
     phases eps_i with eps_i conj(eps_j) = (-1)^{m-g} exist for all i != j. r = 2: always (U). r = 3 (all lines, GHZ_3):
     iff m - g even. Then q_n(C) = 2^{g-m} q_{F+K}(C) + (1 - 2^{g-m}) sum_{i!=j} q_F(X_ij), K_k = qutrits. Consequence:
     every rank-two C on C^3 (x) span{1^m, 2^m, 3^m} (any local bases) has q_{m+1} >= 0 for EVERY m (two-copy theorem for
     odd m, T1 for even m); C^9 (x) GHZ_3(m) for odd m. Thick at every copy; Theorem C covers it only for f + m <= 3.
     Checks: allcopy/eclass/three_sector.py, repo code/check_three_sectors.py (identity 8e-16, adversarial >= -1.3e-16 at
     n = 4, 5, 6; m - g odd controls fail at 3e-2).
406. (08:30-08:47, 2 Nov) THEOREM D (block collapse, verified numerically, drafted in scratchpad/products_section.md, NOT
     pushed, waiting for the three-sector referee): the two- and three-sector identities hold for ANY free part, so collapse
     blocks one at a time. Blocks: free copy (weight 1), two-sector group (g = max(a,b,1)), GHZ_3 block (1 odd size, 2 even).
     Range/co-range in S_1 (x) ... (x) S_k with sum of weights <= 3 => q_n >= 0 (induction on blocks; remainders are q of
     rank-2 operators on the other blocks; base = EP for <= 3 copies of dim <= 4). Weight <= 2 uses ONLY the two-copy theorem:
     every n has a class thick at every copy (even n: C^3 (x) GHZ_3(n-1); odd n: (L1 e2 + e1 L2) (x) GHZ_3(n-2); four copies:
     (L1 e2 + e1 L2) (x) (L3 e4 + e3 L4)). Checks: allcopy/eclass/ghz_blocks.py (two-stage identity 1e-15, n <= 6) and
     product_blocks.py (mixed products to n = 6, adversarial >= 0, rank-3 controls -0.125..-0.5).
     HONESTY NOTE: Theorem C's (1,1) copies are thin and removable inside the class, so Theorem C's content beyond the
     original two-sector theorem sits on <= 6 - f <= 5 thick copies; GHZ_3 blocks are thick at every copy (unbounded).
     Limits: sectors must be pairwise orthogonal at every copy (<= 3 for qutrits) and product-like (<= 1 plane per sector
     per group); entangled sectors fail the within-sector collapse (checked: q_2(|psi><psi|) = 3/4 vs 1/4 for psi Bell).
407. (08:48-08:52, 2 Nov) PRIORITY CHECK (arXiv API, 4 queries): nothing new. Newest relevant: Lami 2610.12454 (PPT
     distillation), 2608.08836, Wu-Zou 2608.02647, BGH/FHPV/Song-Chen (July). Older related: van der Eyden-Netzer-De las
     Cuevas 2110.02113 (essential tsp maps exist on hypercomplex numbers = NPT bound entanglement "in the halo"; tsp
     undecidable on the matrix multiplication tensor) -- not applicable to the qutrit Werner endpoint.
408. (08:52-09:00, 2 Nov) THREE-SECTOR REFEREE: PASS WITH FIXES, no math error (414 identity tests r = 3, f = 0..2, m <= 6;
     parity rule exact: phases exist iff m - g even; adversarial min >= -1.1e-17 at n = 4, 5, 6 with rank-3 / t = 0.55 /
     block-diagonal rank-3 controls going negative; generic members thick; NOT covered by Tomar T2 Thms 4.1-4.7 for m >= 3
     (no locally rotated V_0 + V_1 contains three product vectors orthogonal at every copy; distance^2 0.41-0.61), Wu-Zou
     only three copies (Remark C.3 = our f = 0, m = 3 case, credited). Needs SAME basis for range and co-range (other
     case numerically fine, unproved). Fixes applied + THEOREM D merged: PUSHED 1e950ac (Theorem D unrefereed; same
     referee resumed on it ~09:01). Top README now says Theorem C's own new cases sit on <= 5 thick copies.
409. (09:00-09:11, 2 Nov) ONE-SIDED THEOREM D (verified numerically, drafted scratchpad/one_sided_D.md, NOT pushed): for a
     three-sector block (m copies, rest R) with range in H_R (x) GHZ_3(m) and ARBITRARY co-range, exact identity
     q_n(C) = q_n(CQ) + sum_j sum_{w non-constant} 2^{-|A(j,w)|} q_R(<j..j|C|w>)  (A = copies where w_s = j; checked to 6e-16,
     allcopy/eclass/one_sided_three.py); two-sector groups: Corollary B argument. Induction => range in a product of
     collapsible blocks with weights <= 3, co-range arbitrary => q_n >= 0 (product_blocks_one_sided.py: minima >= 0, rank-3
     controls -0.125..-0.5). E.g. every even n: range in C^3 (x) span{1^{n-1},2^{n-1},3^{n-1}}, ANY co-range, two-copy thm only.
     Remark: Hermitian / plane-class C on products of free copies + three-sector blocks: budget 4 via four-replica-notes.
     DEAD (5 min): q(C) = q(Re C) + q(Im C) exactly, but signature-(2,2) Hermitian operators (= Re of rank-2 C, all of
     them) reach q_2/||H||^2 = -0.5 (allcopy/eclass/sig22.py). No termwise route.
410. (09:11-09:13, 2 Nov) DEAD: self-compression SC, q_n(C) >= q_n(C P_{ran C}) (would reduce EP to plane class -> Hermitian
     -> PSD, and give EP_4 general from the four-copy plane-class theorem). True at n = 1 (trace preserved), FALSE at n = 2:
     adversarial gap -0.309 ||C||^2 (allcopy/eclass/self_compress.py). Compressing both sides to an optimal plane is
     equivalent to EP itself (plane orthogonal to the range gives 0), so no reduction to the PSD case this way.
411. (09:13-09:15, 2 Nov) DEAD: PSD lift. For C = AB^*, D = sum_k w_k w_k^* with w_k = (A S^{1/2})_k e1 + (B S^{-1/2})_k e2 (one
     extra copy) gives the exact identity q_{n+1}(D) = 2 q_n(C) + (1/2) q_n(A S A^* - B S^{-1} B^*) (checked 1e-15), but
     inf over S > 0 of the extra term is POSITIVE for every random (A, B) at n = 1, 2 (scale-free median +0.37, +0.95;
     allcopy/eclass/psd_lift.py), so PSD_{n+1} does not give general_n this way.
412. (09:15-09:17, 2 Nov) THEOREM D REFEREE: PASS WITH FIXES, no math error (induction run to its leaves for 17 block
     configurations, n = 3..6, random block order, non-contiguous copies, free copies of dim 2, 4, 5: exact to 1.6e-15, all
     coefficients >= 1/16, leaves rank <= 2 on <= W copies of dim <= 4; weight-2 runs never leave more than 2 copies;
     adversarial minima >= -3e-18 with rank-3 and t = 0.55 controls negative; examples thick (min eigenvalue >= 0.039);
     thin-copy reduction exact (6 Pauli eigenstates); "at most five" true only for f >= 1 (fixed); priority: not in T2
     (distance^2 to rotated V_0+V_1 is 0.75-1.06) nor Wu-Zou). PUSHED f89dd2a at 09:16 with the fixes + "One side is
     enough" (one-sided identity, Theorem D one-sided, Hermitian/one-plane budget 4 remark). Same referee resumed on the
     one-sided part at 09:17.
413. (09:17-09:18, 2 Nov) DEAD: weight-1 inequality for EVEN three-sector blocks, q_n(C) >= 2^{1-m} q_{F+K}(C) (K one qutrit):
     adversarial gap -0.5 ||C||^2 at m = 2 (f = 0, 1, 2) and -0.125 at m = 4 (allcopy/eclass/even_block.py). Even blocks
     keep weight 2 in the collapse method (consistent with the phase obstruction).
414. (09:19-09:30, 2 Nov) NEXT OPEN STRUCTURED CASE (where every collapse stops): one free copy (x) one-excitation block with
     three planes, C^3 (x) (K^{(x)3} + C e^{(x)3}) at n = 4 (support dim 27, thick at all four copies; Theorem C needs
     f + max(a,b,1) = 4; regrouping is the identity; Theorem A needs rank X <= 1). Numerics: adversarial min q_4/|C|^2 =
     -1.5e-16, rank-3 control -0.5 (allcopy/eclass/excitation_free.py). Candidate for a small exact SDP certificate.
415. (09:17-09:39, 2 Nov) ONE-SIDED REFEREE (7th): PASS WITH FIXES, no math error (one-sided identities exact incl. R with
     other blocks and free copies of dim 3, 4; two-sector compression is an identity with nonneg multiples of q_R(Y) via the
     separable 6-Pauli-state form; full one-sided induction exact to 1.6e-15 with up to 32,449 leaves; adversarial one-sided
     minima >= -7e-18, exchanged runs fine, controls negative; budget-4 logic right, restricted to free copies + three-sector
     blocks, new only from n >= 5; priority: not in T2/Wu-Zou; credit T2 Lemma 4.8). Fixes PUSHED 0503da6 at 09:39 (n = 5
     identity rerun: 6.3e-16; the earlier 0.0e+00 was two exact-zero roundings). All of today's two-sector-class content
     is now refereed. NPT every-n still OPEN.
416. (09:40-09:47, 2 Nov) LOCC READING (pushed 8fc8f48): projecting m (odd) endpoint Werner copies onto the repetition code
     gives the full-rank NPT two-qutrit state rho_m with rho_m^Gamma = 2^{1-m} Z_1 + (1 - 2^{1-m}) D (D = off-diagonal basis
     projector; exact, max diff 0.0), PT min eigenvalue -2^{-m}, Werner twirl a = -(1+2^{1-m})/(3+2^{1-m}) (-5/13 at m = 3,
     -17/49 at m = 5). Endpoint on products of k blocks = k-copy undistillability of rho_m. Chain: endpoint EP => rho_m
     undistillable => Werner(a(m)) undistillable. Not easier (rho_m^Gamma = mixture of Z_1 and separable D => needs EP_{<=k}),
     but rho_m undistillable for all k (one m) would give NPT BE. Proof-search subagent (free copy + one excitation, any a)
     launched 09:40.
417. (09:48-09:50, 2 Nov) rho_m PROGRAM (idea, nothing proved beyond the lemma below). rho_alpha with
     rho_alpha^Gamma = alpha Z_1 + (1-alpha) D (alpha = 2^{1-m} from repetition codes; any alpha in (0,1] is NPT, full rank).
     Per copy phi_alpha = id on off-diagonal (6 dims), alpha*phi on diagonal (eigenvalues alpha, alpha, -alpha/2).
     k-copy form: q'(C) = sum_{P subset [k]} alpha^{|P|} T_P(C_P), C_P = component diagonal exactly on P (product basis),
     T_P(C_P) = sum_{off labels on P^c} q_P(diag_P of contractions); different P do not interact.
     LEMMA (proved): if p = min{|P| : C_P != 0}, every T_P with |P| = p is >= 0 (contractions are diagonal on P with <= 2
     nonzero strings, q_P = 2^{-p}(|x1|^2+|x2|^2+2(-1)^{|d|}Re x1 conj x2) >= 2^{-p}(|x1|-|x2|)^2).
     Logic: endpoint EP => rho_m undistillable (LOCC image) => Werner(a(m)) undistillable (twirl). rho_m's k-copy problem is
     WEAKER than Werner EP_k (the all-diagonal term is suppressed by alpha^k relative to off-diagonal ones; EP_k failure
     need not make rho_m distillable). rho_m undistillable for all k (one m) => NPT BE. Open difficulty: subleading orders
     near zeros (L_p = 0, e.g. contractions x(|a><a|+|b><b|)). Possible future proof target (smaller alpha = weaker claim).
418. (10:00-10:02, 2 Nov) rho_alpha k-copy adversarial search (allcopy/eclass/biased_search.py, computational-basis D):
     min q'/|C|^2 over rank 2 >= 0 at k = 2 (alpha .25), k = 3 (.25, .05), k = 4 (.25: 3.6e-14; .05: 1.0e-7, flat landscape).
     No structured counterexample (would have refuted the endpoint via the LOCC reading). Sanity: alpha = 1, k = 1 gives 0.
419. (09:40-10:30, 2 Nov) ONE FREE COPY + ONE EXCITATION (proof-search subagent + my independent verification; PUSHED 71d48fc
     at 10:28, referee launched 10:29). Proposition M: for rho, tau > 0, Z = (1 (x) D1) C (1 (x) D2) with D1 = 1_A +
     (-1)^{m+1} sqrt(rho/tau) 1_B, D2 = 1_A + sqrt(rho tau) 1_B: 2^m q_n(C) - (2/rho) q_{0,K}(Z) = Sigma_full - Gamma_X/rho +
     (1-rho) q1(Y) + (2^m - 2 tau) qt(P) + (2^m - 2/tau) qt(Q) (exact; my check 4e-15). Lemma R': ran X in C^3 (x) c =>
     Sigma_full >= Gamma_X (Delta_c = sum w_mu sigma_mu cc* sigma_mu >= 0 via (x)(2-F_s) >= 2 - F_A; adversarial min ~0, generic
     -2). THEOREM E: range in C^3 (x) span{c, e} (c in A = K^{(x)m}, entangled), any co-range, every m: q_n >= 0 (new for m >= 3).
     Rest of the class <= (*) sqrt(q1(Y))(sqrt(Gamma_X) - sqrt(Sigma_full)) <= (2^m - 2) sqrt(qt(P) qt(Q)) [I re-derived the
     reduction: optimize rho, tau (separable), AM-GM on P, Q, drop (y - s)^2]. Numerics: sup ratio 4.0000 at m = 2, 3, 4
     (needed 6, 14 at m = 3, 4; m = 2 fails the route). Next: prove (*) (constant 4 or 2^m - 2) -> whole class every m.
420. (10:45-10:53, 2 Nov) TOWARD (*): (**) sqrt(Gamma_X) - sqrt(Sigma_full) <= 2 sigma_2(X) for every rank-2 X on C^3 (x) K^{(x)m}:
     adversarial max ratio exactly 2.0000 at m = 2, 3 (0 at m = 1) (allcopy/eclass/star2.py); tight at the extremal X
     (sigma_2 = 1, gap 2). Rank-1 Y case: (*) with K = 4 follows from (**) via Eckart-Young (|x1||y1| >= sigma_2(X)) and
     q1(ab*) >= |a|^2|b|^2/2, q1(Y) <= |Y|^2. Heuristic for (**): Gamma - Sigma <= 2 s1 s2 |G12| (rank-1 gaps >= 0), divided by
     sqrt(Gamma) + sqrt(Sigma) ~ s1. Rank-2 Y case: (**) alone is too lossy (q~P = 0 forces P = c (x) Pi_V and Lemma R'
     takes over); use P = c (x) Pi_V + F_P (q~P = |F_P|^2 at the optimal c = Tr_0 P / 2), Q = Pi_U (x) d* + F_Q, X = P Y^+ Q =
     Y^+ (x) c d* + [range in C^3 (x) c] + [co-range in C^3 (x) d] + F_P Y^+ F_Q; the mixed F_P-F_Q term is the crux.
421. (11:03-11:15, 2 Nov) (**) structure at m = 2: gap operator G_A = (2-F1)(2-F2) - 2 + F1F2 = 2(1-F1)(1-F2) = 8 P1^- P2^-
     (rank one: double singlet s_hat = s (x) s on the two replicas of A). So Sigma - Gamma = 8 Tr[L* W_0 L SWAP_2] with
     L_kl = <s_hat|(u_k (x) v_l)> in C^3 (x) C^3; Gamma - Sigma <= 16 <s|L*W_0L|s> = 8 |W_0^{1/2}(L_12 - L_21)|^2. Extremal: L =
     (1/2)|10>(e12 - e21), gap -4 exactly. In the SVD gauge L_12 - L_21 = sqrt(s1 s2) <s_hat|(x1 y2 - x2 y1)>, so the gap is
     O(s1 s2) and sqrt(Gamma) - sqrt(Sigma) = O(s2) once sqrt(Gamma) + sqrt(Sigma) >~ s1; sharp constant 2 needs the interplay.
422. (10:29-11:23, 2 Nov) ONE-EXCITATION REFEREE: PASS WITH FIXES, no math error (Prop M exact, sign of D1 needed; Lemma R'
     every step, rank-3 controls -1/-3/-7; compression piece by piece; reduction exact; EDGE CASES PROVED: (*) holds when
     q~P q~Q = 0 (q~Q = 0, Q != 0 forces co-range into C^3 (x) span{w, e} -> Lemma R' on C*); explicit maximiser C* with
     ratio exactly 4 at every m; sup non-decreasing in m; maximiser shape: Y rank 1 trace 0, X equal singular values,
     Sigma_full = 0, Xhat_0 = 0, Gamma = 2|X|^2; squared form false (>1e9, 50-digit check); my sentence "generic X fails"
     was WRONG (fails on a small set only) -> fixed; scope: new iff c has 2-dim local support at >= 3 copies; priority:
     not in T2/T1/Wu-Zou at n >= 4). Fixes PUSHED eb3f8ee at 11:22. Proof agent on (*) launched 11:23 (with (**) hint).
423. (11:23-11:34, 2 Nov) THEOREM E2 (PUSHED b3c5899 at 11:34, not separately refereed): two free copies + one excitation,
     range in C^9 (x) span{c, e}, any co-range, every m: Prop M with q_F / q_{F+K} (exact, 2e-15), Lemma R' with q_F (w ->
     q_F(L(w)) PSD by the two-copy thm), main term [T1] on C^3 C^3 K, q~ terms two-copy thm, compression of Corollary B2.
     Checks allcopy/eclass/theorem_E2.py (m = 2, 3; n = 4, 5): adversarial min >= 4e-17, rank-3 control -0.5. New when c has
     2-dim local support at >= 2 sector copies.
424. (11:45-11:56, 2 Nov) THEOREM E' (PUSHED 609a471 at 11:56, not separately refereed): generalised Proposition M for any
     two-sector structure, 2^m q_n(C) - (2/rho) q_{0,K}(Z) = (Sigma_X - Gamma_X/rho) + (Sigma_Y - rho Gamma_Y) + (2^m - 2 tau)
     q~P + (2^m - 2/tau) q~Q (exact <= 6e-15 on (a,b) = (2,1), (2,2), (1,3), (3,0)); Lemma R' on each side => range in
     C^3 (x) span{c, c'} (c in A, c' in B), any co-range: q_n >= 0 (adversarial >= 2e-16, rank-3 controls -0.5;
     allcopy/eclass/theorem_E_general.py). Complements Corollary B (rank-one blocks).
425. (11:56-11:58, 2 Nov) (*_gen): for one free copy and ANY two-sector structure, optimizing rho, tau in the generalised
     Prop M reduces q_n >= 0 to  sqrt(Gamma_X Gamma_Y) - sqrt(Sigma_X Sigma_Y) <= (2^m - 2) sqrt(q~P q~Q)  (= (*) for b = 0).
     Numerical sharp constant (allcopy/eclass/star_gen.py): 4.0000 for b = 0 (a = 3), 5.6569 = 4 sqrt2 for (a,b) = (2,1),
     (2,2), (3,1). Since 4 sqrt2 < 6 = 2^3 - 2, (*_gen) with its sharp constant would CLOSE the whole open case of
     "One free copy" (max(a,b) >= 3 needs m >= 3; max(a,b) <= 2 is Theorem C) for every n. Follow-up target after (*).
426. (11:23-12:08, 2 Nov) (*) PROOF AGENT: (*) NOT proved. CORRECTION to item 420: the rank-1-Y reduction to (**) holds only in
     case (1a) = rank[Q Y] = rank[P;Y] = 1 (range and co-range each contain a nonzero vector of C^3 (x) A); case (1b) (one of
     U_B, V_B rank 2 with rank Y = 1) breaks the bound q~Q >= |u|^2|y1|^2/2 (explicit counterexample, q~Q = 0), though (*)
     still holds there numerically (4.0000). PROVED: (B-Sigma) Sigma_full <= 2^m |Z|^2; (B-Gamma) Gamma <= 2|Z|^2 for rank <= 2;
     LEMMA T: X = X0 + E, span{X0, E} in rank <= 2, Gamma(X0) <= Sigma(X0) => sqrt(Gamma_X) - sqrt(Sigma_X) <= sqrt(Gamma(E)) +
     sqrt(Sigma(E)) <= (sqrt2 + 2^{m/2})|E| (both forms PSD on the span -> seminorms, triangle inequality);
     THEOREM 1a: in case (1a), (*) with K = 2 sqrt2 + 2^{1+m/2} <= 2^m - 2 iff m >= 4 -> q_n >= 0 there for m >= 4;
     PROP LQ: rank[Q Y] = 2, T = U_A U_B^+: sqrt(Gamma) - sqrt(Sigma) <= (sqrt2 + 2^{m/2}) |T|_op sqrt(q~Q) (and mirror).
     (**) tight along X_r = |1><0| (x) (|00><00| - r|11><11|) at m = 2 (Sigma = (1-r)^2, Gamma = (1+r)^2). Remaining: rank-2 Y
     and case (1b), where P and Q are both nearly projector-like; need a bound bilinear in (F_P, F_Q).
     Files: scratchpad/proof_star/ (t09, t10 logs). Not pushed yet.
427. (12:09-12:12, 2 Nov) PUSHED 04e74d2 at 12:11: README "Partial results on (*)": norm bounds, Lemma T, Theorem 1a (one free
     copy + one excitation, m >= 4, range and co-range each meet C^3 (x) A) -- my own checks code/check_case_1a.py (case-1a
     ratio 4.0 vs proved 8.49 / 10.83, needed 6 / 14; q_n min >= 0). Referee launched 12:12. Crux for the rest: bilinear
     bound in (F_P, F_Q); polarization G(a+b+c) = G(a+b) + G(a+c) - G(a) + 2Re G(b,c) with a = Y^+ (x) cd*, b, c the one-sided
     pieces (G(a+b), G(a+c) >= 0 by Lemma R'); the -G(a) term and the square-root form are the obstacles.
428. (12:12-12:13, 2 Nov) Mixed-difference attempt at the bilinear bound: X(l, mu) = (c (x) Pi_V + l F_P) Y^+ (Pi_U (x) d* + mu F_Q)
     has rank <= 2 for all (l, mu); f = sqrt(Gamma) - sqrt(Sigma) <= 0 on both axes (Lemma R'); f(1,1) = [mixed difference,
     bilinear in F_P, F_Q] + f(1,0) + f(0,1) - f(0,0), and f(0,0) = gap of the product Y^+ (x) cd* is generally < 0 (Sigma - Gamma
     = q1(Y^+) <c (x) dbar|G_A|...> >= 0), so -f(0,0) enters with the wrong sign. Would need monotonicity of f along the axes.
429. (12:20-12:24, 2 Nov) DEAD: axis monotonicity of f = sqrt(Gamma) - sqrt(Sigma) along X(l, 0), X(0, mu) (would have killed the
     -f(0,0) term in the mixed-difference route): f(1,0) - f(0,0) > 0 in 4/120 random samples at m = 3
     (allcopy/eclass/axis_monotone.py; first run had an einsum bug, fixed, X(1,1) = U_A V_A^* to 7e-15).
430. (12:12-12:43, 2 Nov) CASE-1a REFEREE: PASS WITH FIXES, no math error (norm bounds exact/attained, Gamma bound fails at
     rank 3; Lemma T adversarially fine, rank-4 controls break it; gauge needs Y != 0 sub-case (Y = 0 with nonzero e-parts:
     (*) trivial); constant 2sqrt2 + 2t <= t^2 - 2 iff t >= 2 + sqrt2 iff m >= 4; class new at n >= 5 (rank X = 2, no
     vector of C^3 (x) e, thick, two-copy reductions rank 5); my q_n minima only probed the trivial corner -- interior min
     ~0.18 at m = 4). Renamed Theorem 1a -> Theorem F. PUSHED 660157e at 12:43. (**) would extend F to m = 3.
431. (12:44-12:46, 2 Nov) Proof agent on (**) (sqrt Gamma - sqrt Sigma <= 2 sigma_2, would extend Theorem F to m = 3) and, if time,
     the bilinear rank-2-Y case of (*); launched 12:46 with all hints and dead ends (axis monotonicity, mixed difference,
     squared form, small-Gram relaxations). Scratch: scratchpad/proof_starstar/.
432. (12:46-13:36, 2 Nov) (**) PROOF AGENT: NOT proved (not even m = 2; no constant < 3 at m = 3). PROVED Proposition N2 (m = 2):
     with v, w linear "Pauli-support" maps (Sigma - Gamma = |v(X)|^2 - |w(X)|^2 exactly), Gamma - Sigma <= 4d|v(X)| + 4d^2 for
     every X and rank-one R (d = |X - R|); corollary: (**) at m = 2 whenever |v(X)|^2 <= Sigma(X) (contains X_r, sharp).
     DEAD: (a) better rank-one splits in Lemma T (min over R reaches exactly Lemma T's constants 2 + sqrt2, sqrt2 + 2^{3/2});
     (b) Gamma - Sigma <= 4 s1 s2 fails at m = 3 (4.897); (c) coefficientwise t-conditions fail at m = 3, 4. Exact frame
     reformulation: (**) iff (1+t)S - G + 4(1 + 1/t)E22 >= 0 for all frames, t > 0; certificate via beta (Markov-Lukacs).
     Files scratchpad/proof_starstar/. DECISION: pause the (*)/(**) line (two agents, diminishing returns); m = 2 is in
     Theorem C anyway, so N2 is logged, not pushed.
433. (13:36-13:37, 2 Nov) PRIORITY RE-CHECK (arXiv API, 4 queries): nothing new since 08:48 (newest relevant still 2608.08836,
     Wu-Zou 2608.02647, the July two-copy papers, Lami 2610.12454). Referee for Theorems E' / E2 running from 13:36.
434. (13:36-14:17, 2 Nov) E'/E2 REFEREE: PASS WITH FIXES, no math error (identities on 15 structures n <= 6 with sign controls;
     Lemma R' with q_F; E2 at m = 2..4, E' at n = 6 genuinely new part; [T1] Thm 1.2 confirmed for arbitrary factor dims).
     Fixes: q~_F(xv*) can be as small as |x|^2|v|^2/4 (so (*) constants not claimed for two free copies); scope: GHZ-form c
     covered by one-sided Theorem D (also for Theorem E); E' contains E, new only for both c, c' entangled with one supported
     at >= 3 copies (n >= 6); my E' test structures were inside E/C. Optional: E2 for every two-sector structure (checked
     n = 5, 6 by referee) -> mentioned. PUSHED 23ef292 at 14:17.
435. (14:17-14:24, 2 Nov) PUSHED 5d2bc73 (overview table of every-n results in two-sector-class/README.md, all refereed). Collapse /
     one-free-copy line at a natural end. Launched a referee for the FOUR-COPY THEOREMS (four-replica-notes/FOUR_COPY_THEOREMS.md:
     Hermitian rank-2 at n = 4 + plane-class corollary; exact certificates, never refereed): focus on validity of every
     relaxation constraint for ALL true points (derivation level), the objective identity, facial reduction, verifier
     coverage, re-running verify4/verify4m/verifyL, fresh spot checks. Scratch: scratchpad/audit_four_copy/.
436. (14:20-15:21, 2 Nov) FOUR-COPY THEOREMS REFEREE: PASS, no gap (derived every constraint family (X),(M),(S),(O),(G),(C) for all
     true points; realignment convention confirmed (the other ordering would make (C) false); equalities re-derived via
     generalized moments, exact RREF identical to saved [E|e]; covariance blocks re-derived a second way, exact adjoint
     pass reproduces all five certificate identities in 1331 coordinates; objective vectors re-derived; fresh x(u,v) at 8
     points incl. complex and near-zeros all feasible exactly; verifiers re-run VERIFIED). Hardening applied: own q_4 in
     verify4.py, symmetry + block-key checks in verify4/verify4m (both VERIFIED); realignment index map; complex pairs via
     operators; lifted normalisation note; BUILD_LOG 175 -> 150 non-empty groups. PUSHED f90c240 at 15:21. Theorem 3
     (q_4 >= 0 for every Hermitian rank-2 C) + plane-class corollary are now REFEREED computer-assisted theorems.
437. (15:22-15:25, 2 Nov) PUSHED 1fb95f3 (README status wording: independent referee, not journal peer-reviewed). Launched a
     referee for contraction-notes (Theorem 1 aligned-class identity, nested every-n class, second variation, three-copy
     counterexample; novelty vs two-sector-class and Tomar). Next candidate for refereeing: bosonic-sector-notes.
438. (15:23-16:13, 2 Nov) CONTRACTION-NOTES REFEREE: PASS WITH FIXES, no math error (Theorem 1 identity to 2.4e-15 at d = 3, 4,
     n <= 5; W >= (1-t)^{n-1} exact; K_n positivity/thickness/adversarial n <= 6 with negative controls; K_n new from n = 4
     -- generic two-copy reductions rank 9, outside two-sector-class (<= 5 on some pair), Tomar V0+V1 / bosonic (<= 6),
     compression blocks (<= 3)). CORRECTIONS: Proposition 4 is a special case of Tomar T2 Thm 5.2 (credited); the
     "dephasing condition fails at two copies" remark was NOT reproduced (searches n = 2..4 stay >= 0) -> now stated as
     open (with EP_3 it would give EP_4!); K_n definition fixes the same unitary on both sides; SCI minimum verified by an
     SDP decomposition (double precision). PUSHED 40b3447 at 16:13.
     NOTE: the dephasing condition (some copy/basis with sum_i q_{n-1}(X_ii) >= t q_{n-1}(sum_i X_ii)) is a candidate
     reduction EP_{n-1} + DC_n => EP_n -- worth a targeted search at n = 4.
439. (3 Nov, 16:10-16:45) GPT HANDOFF AUDIT (user ran another model for a day; handoff in Downloads/astra npt/...).
     Verified with my own exact scripts: dephasing condition false at n = 2 (contraction-notes fixed; my 2 Nov min-max
     searches at n = 2, 3 had drifted to zeros, so item 149's numerical counterexample was right); (star) constant 4 false
     (m = 3 case 1a, ratio 4.0180) and (star-star) false; check_qc.py polarisation sign bug. PUSHED d42b4f1, e1b5cb5.
     map60 = WZ Thm 7.3 for every n (known to us, item 1). induction45 projector reduction read and correct.
440. (3 Nov, 16:45-17:05) PUSHED 5b9bd62 (support-and-projector-notes: WZ product ray every n + strictness, max-entangled
     pair anchors with exact 81x81 flint certificate, projector reduction) and 4147082 (README: one-plane case = full
     problem). Priority check 16:46 clean. Referee on orb37 ((star) m >= 16) running since 16:45 (only subagent).
     Bosonic-sector Section 2 (occupation-sector theorem) re-derived line by line by me: no error (pair form, diagonal
     compression on fixed range-z sector, d(a,b) >= (1-2t)^{a+b}, phase symmetry for statement 3; gamma closed forms
     re-derived). check_sector_theorem.py and check_formulas.py reproduce their logs byte for byte. Not an independent
     referee (I wrote the notes originally).
441. (3 Nov, 17:00-17:20) NEW ROUTE: UNIVERSAL ANCHORS (allcopy/anchors/). Goal set by user: finish NPT completely.
     - Schur mechanism (WZ/map60) for range plane L = span{p, u}: EP on L (any co-range) <=> S_{p,u} = <u|(M - R_p)|u> >= 0,
       M = (I - |Omega><Omega|/2)^{(x)n} on rows (x) cols, R_p = M V D^{-1} V* M, V = p (x) I, D = V* M V > 0.
       p is a UNIVERSAL ANCHOR if Y_p := (M - R_p)^Gamma >= 0 (Gamma = transpose on rows); then EP holds on EVERY plane
       through p. Y_p always has the structural kernel pbar (x) cols (dim 3^n). Equivalent: s_p(X) = inf_v q(X + p v*)
       is crossed-positive (s_p^Gamma >= 0), and q^Gamma = W = prod(I - F_s/2) > 0.
     - NUMERICS: n = 3: Haar-random p universal (kernel exactly 27, gap 0.027); products, GHZ2, GHZ3, Omega(x)|0>
       universal (products have bigger kernel 6^n). n = 4: random universal (kernel 81, gap 0.045).
       BAD: W-type = pure single excitation over a product, sum_s b..x_s..b (lambda = -0.02389 at n = 3 for every b, x;
       -0.01493 at n = 4); also combinations of excitations over the same b. b + eps W_x is GOOD for eps <= 1
       (bad for eps >= 2); b + eps*random good. 0/10 Haar bad, 0/10 product+0.3 random bad.
     - The plane V_W = span{|100>+|010>+|001>, |200>+|020>+|002>} is ENTIRELY bad (all vectors LU-equivalent to W), so
       anchors alone cannot give EP; exceptional planes lie in one-excitation spaces E_b.
     - STRATEGY (doubling contradiction): if C is negative at n, its range plane must be entirely bad; the doubled witness
       D = E1(x)E2 - E2(x)E1 (negative at 2n) has range span{u1u2, u2u1} ~ TWO-excitation states, which look good ->
       contradiction, IF one proves: (I) bad set B_N lies near single-excitation states for every N. Also the flag
       projector's range (u (x) 0^k + v (x) 1^k)/sqrt2 -- if GHZ-flagged vectors are universal, any negative witness gives
       a contradiction. Tests running: adversarial min of lambda at n = 3 (adv1.log), flag vectors at n = 4 (flag_n4.log).
     - Also proved (simple): EP for every n <=> 2^N max(0, -m_N) grows at most subexponentially (m_N = min rank-2 R);
       doubling a negative witness gives 2^N m_N <= -[(4^n B)^{N/2n} - (4^n A)^{N/2n}] along N = 2^k n, B = |g12|^2 > A =
       g11 g22 >= 4^{-n}.
442. (3 Nov, 17:20-17:40) Anchor-route verdicts and new equivalences.
     - LEMMA (tensor badness): T_{u (x) g} = T_u (x) T_g, and T_g always has eigenvalue 1 (structural kernel), so u bad =>
       u (x) g bad for EVERY g. Hence (a) doubling contradiction DEAD (u1(x)u2 bad if u1 bad; bad set at 2n is not near
       single excitations); (b) flag contradiction DEAD (decoupled limit k -> infinity inherits badness; circular).
     - Window lemma: spec T_p in [-3, 1] is preserved by appending product copies (spec T_e = {1, -1/3}); spec in [-1, 1]
       is tensor-closed (= map60 block condition).
     - GHZ anchors universal n = 2, 3, 4 but gaps 0.124, 0.046, 0.0014 -> likely bad at n >= 5. Random anchors' gaps grow
       (0.027 n=3, 0.045 n=4). W at n = 3 has spec T = [-1.342, 1.118] (matches October item 2).
     - EXCITATION PLANES: range span{W_1, W_2} (W_k = sum_s |0..k_s..0>), any co-range: min q/||X||^2 = 2^{1-n} for
       n = 3..7 exactly (lambda_min(G) = n 2^{1-n}); random planes in the single-excitation space E: positive
       (0.042, 0.031, 0.033, 0.020 at n = 3..6); all-rank on E fails (-1/2). Candidate new every-n class (planes in E),
       exactly where anchors fail; proof not yet attempted (charge twirl reduces co-range to fixed charge).
     - PUSHED 2157c42 (Prop 5: amplification, 2^N m_N -> -inf exponentially if any witness negative) and f3869c8
       (Cor 6: EP all N <=> sup_N rho_N < infinity, rho = orthogonal crossed Cauchy-Schwarz ratio; rho_{2N} >= rho_N^2).
443. (3 Nov, 17:40-18:07) orb37 REFEREE PASS (no error, no unproved step; one cited input: two-qubit concurrence dual,
     Eisert-Brandao-Audenaert NJP 9, 46 (2007) Eq. 66; adversarial margins huge: bridge sup 4.0 vs 125). PUSHED d910498:
     one-excitation-large-m/ (Theorem G: (star) for m >= 16, m >= 11 if rank Y <= 1 -> endpoint on the class n >= 17;
     16 working notes scrubbed of agent mentions, referee code + logs). Largest (star) ratios: 4.055 (m=3), 4.242, 4.390,
     4.495 (m=6), all case 1a. Also pushed 622a098 (Section 5 anchors numerics).
     DEAD this hour: code-concatenation counterexample search (K_inner is PSD by EP on the inner plane, so q >= 0 for all
     rotations: it is the known products-of-planes class); PSD four-slot frame certificate (lambda_min -sqrt3 at N = 1,
     entangled four-slot direction); global Grassmannian Morse averaging (average Hessian ~ -4 q(P) > 0 at negative
     planes: negative planes look locally minimal under random global rotations; descent must be structured).
     Proof-search subagent launched 18:00 on R2/R3 (bounded crossed-CS constant).
444. (3 Nov, 18:00-18:45) Proof-search subagent (R2/R3) report: NO proof. Useful: (i) rho_{N+M} >= rho_N rho_M by
     tensoring frames -> Fekete: EP all N <=> rho_N = e^{o(N)}; sufficient: sqrt(rho_{N+1}) <= sqrt(rho_N) + c.
     (ii) Orthogonality NOT needed in R2 (a x1y1* + b x2y2* is rank <= 2): my brief's "fails without orthogonality" was
     WRONG. (iii) its "new" class (range or corange local support <= 2 at every copy, any rank) = Tomar L2.6 / our S_z
     remark (known). (iv) Lemma E: |<x1 y2|W_N (x) P^A|x2 y1>|^2 <= c^2 A B (P^A = antisym projector on the last copy,
     W_1 = I/2 + P^A); any c => EP (via sqrt-recursion + Fekete); EP => c = 2; numerically c = 1 at N+1 <= 4. My check:
     Lemma E (any c) <=> EP, and the sharp refinement (crossed CS for W_N (x) P^A) is FALSE at N+1 = 1 (x1 = y1), so the
     I/2 slack must be used -> same coupling problem. Ruled out by agent: slack below endpoint (GHZ-X ratio -> 1 for every
     beta in (0,1/2]), separable recombination after peeling (fails at N+1 = 2), decomposable certificates for
     F_qubit (x) W_1 (SDP -1/7). Cor 6 sharpened and PUSHED (Fekete + no orthogonality).
445. (3 Nov, 18:50-19:10) More dead routes (keep):
     - BGH two-copy proof mechanism: H_2 = (Lambda (x) Lambda)(rho^T) + (I - rho)/2, Lambda(X) = Tr(X)I - X^T (CP, skew
       Kraus); negative part of rho^T is rank one; double-skew Ky Fan s1^2 + s2^2 <= ||K||^2/2. For k copies,
       H_k - Lambda^{(x)k}(rho^T) = sum_S [2(-1/2)^{|S|} - (-1)^{|S|}] rho_SQ (x) I has nonzero |S| >= 2 terms; no
       cancellation like k = 2. Pair-coarse-graining H_3 = (1/2) sum H_2(rho_ijQ) + R leaves R = -I/2 + ... not PSD.
     - Dimension-free one-copy filtering cone K (filterings of rho_W^(d), any d, + Sep): Sep (x) K in K, but rho^{(x)6}
       NOT in K (handoff star38: SN <= 2 => ||sigma^Gamma||_1 <= 2 Tr sigma, while ||(rho^{(x)n})^Gamma||_1/Tr =
       (17/15)^n > 2 at n = 6). COROLLARY: SN(rho^{(x)n}) > 2 for n >= 6; every bounded-Schmidt-number certificate fails.
     - Coarse-graining to <= 3-block forms (2-copy BGH / 3-copy Tomar in larger dimension): LP INFEASIBLE at N = 4
       (singleton coefficients -1/2 each cannot be supplied with total weight <= 1).
     - Concatenated codes: automatically positive (inner K PSD). Four-slot PSD certificate: -sqrt3 at N = 1.
446. (3 Nov, 19:10-19:30) EXCITATION CLASS, c = 1 SECTOR PROVED (sketch; allcopy/eclass1/).
     Range span{w_1, w_2}, w_k = sum_s e_s(x_{k,s}) (single excitations over |0^n>), co-range in E (charge 1).
     Exact (checked vs brute force n = 2, 3): 2^n W = sum_u |u><u| (x) M_u + |Xi><Xi|, M_u = (2A_u + 4B_u) (x) I_2
     - 2|xi_u><xi_u|, A_u = Gram block of site u (G^T), B_u = sum_{s != u} A_s, xi_u = sum_l |l> (x) x_{l,u},
     Xi = sum_u |u> (x) xi_u. Let p_u = Tr((2A_u + 4B_u)^{-1} A_u); M_u >= 0 iff p_u <= 1/2.
     (a) TWO-SITE LEMMA (proved): Tr((2A+4B)^{-1}A) + Tr((2B+4A)^{-1}B) <= 1 for PSD 2x2 (X = 2A+4B, Y = 4A+2B,
         eigenvalues of X^{-1/2} Y X^{-1/2} in [1/2, 2], lambda + 1/lambda <= 5/2). Hence at most one bad site u0.
     (b) Rank-one update: need sum_{u != u0} f(p_u) <= f(1 - p0), f(p) = p/(1-2p). Normalise sum A = I: p_u = Tr h(A_u),
         h(a) = a/(4-2a) operator convex, h(0) = 0 -> superadditive trace (Bourin-Uchiyama / reverse Rotfel'd):
         sum p_u <= p(R), R = I - A_0; f convex increasing => sum f(p_u) <= f(p(R)) <= f(1 - p0) by (a). QED c = 1.
     General c: 2^{n-c+1} W|_{H_c} = D + sum_rho (|Xi_rho><Xi_rho| - 2 sum_{u notin R} ...); diagonal at sigma is
     (4 G_out(S) + 2 G_in(S)) (x) I; uniform split among the c markings gives F_c (fails); need adaptive split.
447. (3 Nov, 19:35-19:58) ONE-EXCITATION RANGE, CO-RANGE WITH <= 2 EXCITATIONS: PROVED FOR EVERY n (clean proof; replaces the
     c = 1 sketch of item 446). Class: range in E_1 = span{|0..z_s..0>: z in {1,2}} (single excitations over a product,
     no vacuum), co-range in H_0 + H_1 + H_2 (strings with <= 2 nonzero sites), rank <= 2.
     - Charge twirl U_phi = (x)(|0><0| + e^{i phi}(|1><1| + |2><2|)): q(X) = sum_c q(X P_c), each X P_c rank <= 2.
       c = 0: rank one. Sector formula (re-derived by hand from the partial traces, matches formula_check.py):
       2^{n-c+1} q(X P_c) = sum_rho F_c(X^rho), rho over (c-1)-excitation strings, X^rho = rows (s,z), s free in rho,
       columns rho + z'@t; F_c(Y) = (4/c) Off + 2 Diag + |Tr Y|^2 - 2 sum_s |Tr Y_ss|^2.
     - At c = 2: F_2(Y) = 2||Y||^2 + |Tr Y|^2 - 2 sum_s |Tr Y_ss|^2, and F_1 = F_2 + 2 Off.
     - LEMMA (rank-two diagonal traces): for Y of rank <= 2 with square blocks Y_st (any block size),
       sum_s |Tr Y_ss|^2 <= ||Y||^2 + |Tr Y|^2 / 2.
       Proof: Y = U V^*, gauge U^*U = I_2; for fixed U the defect is a quadratic form in V whose negative part lives on
       the span of the block-wise Riesz vectors of phi_s(V) = <U_s, V_s> (mutually orthogonal, norms u_s, sum u_s^2 = 2).
       There it is I - diag(u_s^2) + (1/2) u u^T. If all u_s^2 <= 1 it is PSD. Otherwise exactly one u_0^2 = 1 + delta > 1,
       and PSD <=> sum_{s != 0} g(u_s^2) <= g(1 - delta), g(x) = x/(1-x); true by superadditivity of the convex g with
       g(0) = 0. Rank two enters only through sum u_s^2 = 2 (at most one "bad" block).
     - Hence F_2 >= 0 and F_1 >= 0 on rank <= 2, so q >= 0 on the class, every n. Sector c = n is trivial (no off
       entries; 2||Y_ss||^2 - |Tr Y_ss|^2 >= 0 for any 2x2 block). Open: sectors 3 <= c <= n-1 (first case n = 4, c = 3).
       The uniform split fails there (min F_3/||Y||^2 = -1/3: Y_ss = aI, Y_tt = -aI, Y_ts Y_st = -a^2 I needs off-weight
       >= 2 per string, total 2c > 4 available), but the full sector form is >= 0 numerically (n = 3, 4, 5; minimisers
       are the thin zeros, range on one or two sites).
     - Checks: allcopy/eclass1/check_c12.py (log check_c12.log): lemma adversarial min slack 0+ for m = 1..7; brute-force
       q_n on the class n = 2..5 random and adversarial >= 0 (min +2.4e-6 at n = 5). fc_min.py (F_1, F_2 >= 0; F_3 -1/3),
       sector_min.py / inspect_min.py (c = 3, 4 sector forms >= 0).
     - The same "rank two => sum of block weights = 2 => at most one bad block" mechanism is the first-order (spade) bound
       sum_s (||Tr_s C||^2/||C||^2 - 1) <= 1 in the general problem. Next: look for a higher-order version of it.
448. (3 Nov, 19:58-20:22) Single-excitation class, write-up + structure of the open sectors.
     - Staged publish/werner-npt-research/single-excitation-range/ (README with full proof, CITATION.cff, code/common.py,
       check_sector_formula.py [max rel. error 1.5e-15, n = 2..5, all c; charge splitting exact], check_lemma.py [lemma
       adversarial min +9e-14, block sizes 1-3, m <= 8; equality cases |1><1| (x) I_2 and [[I,I],[-I,-I]]; matrix step],
       check_class.py [theorem class n = 2..5 min +1.6e-9; open sector c = 3 at n = 4, 5 min +5e-8, +4e-6]) + README row.
       NOT pushed: waiting for the referee (subagent, scratchpad/audit_eclass2).
     - Sector forms on ALL ranks (allcopy/eclass1/sector_allrank.py): min eigenvalue -2 for every 1 <= c <= n-1 (n <= 6),
       0 only for c = n. So rank two is needed in every open sector; negative directions are delta-patterns
       (tau_{rho,s} alternating within rho, T_rho = 0).
     - Reductions to c <= 2 sub-problems (cores kappa of weight c-2, or the per-rho lemma) all over-count off entries:
       they give 2c Off + 2 Diag + tau-terms >= 0, versus the needed 4 Off. Deficit (2c - 4) Off, exactly the uniform-split
       loss. A proof for c >= 3 must use rank-two coupling between different strings.
     - c = n-1 reformulation ("central qubit"): with the gauge sum_s U_s^* U_s = I, write V_sigma = F_u(mu) for the column
       with hole u and labels mu. Then the sector inequality is
           sum_{s<t} || <U_s|_{s,V} F_t - <U_t|_{t,V} F_s ||^2 <= sum_u <F_u| (2 I + 2 A_u)_V |F_u>,
       F_u in (C^2)^{(x)([n] minus u)} (x) C^2_V, A_u = U_u^* U_u, <U_s| the bra on (label s, V) with matrix U_s.
       n = 2 is c = 1, n = 3 is c = 2 (both proved); n >= 4 open. Isotropic case U_s = lambda_s * unitary reduces to a
       central-qubit spin problem; weighted monogamy (sum lambda_s^2 P_{sV} <= 1) alone loses a factor 2 from the
       difference terms.
     - Crude CS: if every Tr A_s <= 1/c, the sector form is >= 0 without the T-terms; concentrated U (support on two
       copies) also closes by CS (p_1 + p_2 <= 1 since A_1 + A_2 = I). The hard regime is in between.
449. (3 Nov, 20:22-20:37) After the push (59e75a5, refereed PASS) + tools.
     - Referee (scratchpad/audit_eclass2): PASS, no error; q computed 3 independent ways; adversarial n <= 6; H_3 sectors
       numerically >= 0 (n = 3..6), also H_0..H_3 and H_4 at n = 4, 5. Wording fixes applied before the push.
     - GENERALISED RANK-TWO LEMMA (same proof): Y rank <= 2, mutually orthogonal row projections P_s, mutually orthogonal
       column projections Q_s, contractions M_s:  sum_s |<M_s, P_s Y Q_s>|^2 <= ||Y||^2 + (1/2)|sum_s <M_s, P_s Y Q_s>|^2.
       (Riesz vectors Q_s M_s^* P_s U live in orthogonal blocks; norms^2 sum to <= ||U||^2 = 2.) Corollary: with SVD bases
       of M = Tr_B C: ||Tr_B C||_2^2 <= ||C||_2^2 + (1/2)||Tr_B C||_1^2 for rank-two C (weak; not EP_2).
     - c = n-1 sector in "marker" form: L = sum_{s<t} |xi_st><xi_st| (x) I_other, xi_st = chi_{s->t} (x)|t>_mk - chi_{t->s} (x)|s>_mk,
       chi_{s->t} = U_s placed on (label s, label t); need L <= sum_t (2I + 2A_t)_{(label t)} (x) |t><t|_mk.
       Dual: Xi^* R^{-1} Xi = diag(pi_{s|t} + pi_{t|s}) + transfer couplings U_t (2+2A_s)^{-1} U_t'^* between pairs sharing s.
       Isotropic U_s = n^{-1/2} I: unsigned Schur test with unit weights gives exactly n/(n+1) < 1 (closes). General U open.
     - Reduction h -> 1 via 2I - J <= 2 P_{1perp} + pair averaging needs A_H >= I/3: fails when U's weight avoids the holes.
     - One subagent (resumed referee) on a capped proof attempt of c >= 3 since ~20:25.
450. (3 Nov, 20:37-20:55) Open sectors, weighted Cauchy-Schwarz route (allcopy/eclass1/weighted_cs*.py, wcs_sdp.py).
     - Route: ||K_s F_t - K_t F_s||^2 <= (1+l)||K_s F_t||^2 + (1+1/l)||K_t F_s||^2, then per site t the star bound
       O_t = sum_{s!=t} c_{s->t}|chi_{s->t}><chi_{s->t}| <= 2I + 2A_t, (c_{s->t}-1)(c_{t->s}-1) >= 1. Inner problem is a
       convex SDP (Clarabel). tau*(U) = min tau with O_t <= tau(2+2A_t): n = 3 random [0.83, 0.985], adversarial -> 0.9997;
       n = 4 random [0.893, 0.971], adversarial 0.9885, 0.9964 (run continuing). So the route looks VALID at n = 4 (the
       first open case) but tight. LESSON: Nelder-Mead inner solves gave fake violations (1.35 vs true 0.918); always
       solve the convex inner problem exactly.
     - Optimal l is GLOBAL: for U concentrated on one copy with (n-1) light copies aligned along one V-direction,
       l_{1->t} ~ (n-1) eps/2 is needed (sqrt or linear functions of Tr A_s alone fail).
     - Star monogamy: sum_s|chi_s><chi_s| <= I (x) (sum A_s + max sqrt(det A_s) I) is FALSE (4% violation, m >= 2).
       Numerically beta* <= sqrt(sum_s det A_s) (tight) and beta* <= max Tr A_s / 2 (ratio 0.994) hold for random chi.
     - Subagent has the hint; waiting for its report.
451. (3 Nov, 20:55-21:00) Subagent report on sectors c >= 3 (stopped at cap): NO proof, NO counterexample.
     - F-formulation re-derived (matches literal partial traces to 1e-15, n <= 5, all h); adversarial best constant
       exactly 1 at (n,h) = (3,1), (4,1), (4,2), (5,1).
     - Proved (all n, all c) when at most one block U_s has rank 2. Not new as a class: rank-one blocks make those copies
       thin in the range (range marginal span{|0>, w_s}), so Tomar's thin-copy removal + EP_1 (or products of qubits)
       cover it. Useful reduction: WLOG every U_s has rank 2 (range thick at every copy).
     - Weighted CS: exact SDP tau* <= 1 for random U at n = 3, 4, 5 (0.81-0.99), -> 1 from below near rank-one U. My n = 4
       adversarial runs: 0.9885, 0.9964, 0.9928. Block-norm Schur test genuinely fails (1.018 at n = 4, 1.028 at n = 5).
     - The diagonal-only CS (no cross-fiber monogamy: sum_{s != t} c_{s->t} pi_{s|t} <= 1) FAILS already for isotropic U at
       n >= 4 (2(n-1)/(n+1) > 1), so star monogamy across fibers is essential; explicit weights not found.
     - Skeleton decomposition (general C, any rank): q(X) = sum over off-diagonal skeletons kappa of
       <f_kappa| (I - J/2)^{(x) m_kappa} |f_kappa>, f_kappa = sum_i (x_i slice) o (conj y_i slice) (two Hadamard products,
       diagonal labels on the m_kappa agreeing copies). Single terms can be negative (f proportional to (1,1,1)); not a route.
452. (3 Nov, 20:58-21:05) Weighted-CS route for c = n-1, final numerics + weight rules (allcopy/eclass1/wcs_weights.py,
     wcs_trial7.py). n = 4 adversarial (Clarabel): 0.9885, 0.9964, 0.9928, 0.9984 -> worst 0.99839 < 1. One random instance
     reported 1.0008: an extremely concentrated U (Tr A = 1e-5, 1.988, 0.009, 0.003); Clarabel fails there, SCS is
     "optimal_inaccurate" (0.9973), repaired weights 1.0019: numerical artefact of the near-thin limit, not evidence.
     Local weight rules all FAIL: lambda = sqrt(pi_{t|s}/pi_{s|t}) up to 1.21, Tr A_t/Tr A_s up to 1.70,
     sqrt(Tr A_t/Tr A_s) up to 1.20. So the c >= 3 sectors need a global weighting or a different (exact) argument.
     PAUSED this sub-thread (class result c <= 2 is pushed; c >= 3 stated as open with the evidence).
     Side remark: (Q') at t = 1/3 is the clean statement "every Schmidt-rank-2 unit vector has no-click probability
     ||Q^{(x)n} chi||^2 >= (1/2)(2/3)^n" (Q = I - P_Omega per pair; tight on P_V (x) rank one); at t = 1/3 the map
     Tr(.)I - X/3 is the traceless twirl (CP, Choi = Q). Unproved (it follows from the PPT-side conjecture).
453. (3 Nov, 21:05-21:08) Two quick general-n kills.
     - Skeleton groupings (allcopy/skeleton/skeleton_groups.py): q_n = sum_kappa q_m(diag f_kappa); minima over random
       rank-2 C of single terms / sums over (alpha_N, beta_N) / over beta_N / over |N|: n = 2: -0.064 (eigenbases -0.021);
       n = 3: -0.0067 .. -0.0027. Every grouping can be negative, also in per-copy eigenbases (= dephasing condition, dead).
     - Hermitian form: G_12 = q~(x z^*) with q~ = <., Phi^{(x)n} .> (Phi = Tr(.)I - id/2), G_11 = q~(xx^*). Dropping the
       positive-coefficient cross terms and bounding the negative ones by Cauchy-Schwarz on marginals would need, for every
       pure x, 2 N(x) <= P(x) (N, P = sums of (1/2)^{n-|J|} Tr rho_J^2 over n-|J| odd / even). FALSE at n = 2 for products
       (5/4 - 2p, p = 1). Cross terms of orthogonal states must be kept (they vanish for orthogonal products).
454. (3 Nov, 21:10-21:28) NEW: W-PLANE THEOREM (all co-ranges, every n), drafted in single-excitation-range/README.md as
     Theorem 2 + code/check_wplanes.py (PASS; log). Referee (fresh subagent, scratchpad/audit_wplane) running.
     - Statement: range in span{w_1, w_2}, w_k = sum_s lambda_s |0..(W_s e_k)_s..0>, W_s in U(2) on span{1,2},
       max lambda^2 <= 2 min lambda^2; ANY co-range => q_n >= 0 for every n. Includes the W-plane span{W_1, W_2} (the
       standard "bad anchor" plane). Not in Tomar's classes (his are two backbones 0^k, 1^k with 2-tails), not two-sector
       (span{0,1} and span{0,2} share |0>), no product vector.
     - Proof: charge twirl -> sectors; hole form (sector formula in the gauge U^*U = I: positive part
       sum_sigma f^*(2I + 2A_H) f, subtracted part sum_rho (2 sum|tau|^2 - |T|^2), tau_{rho,s} = lambda_s <Phi|_{s,V} F_H);
       drop -|T|^2; WEIGHTED CENTRAL SPIN LEMMA lambda_max(sum_s w_s P^singlet_{sV}) <= (sum w + max w)/2 (equal weights:
       total spin gives (|S|+1)/2; layer-cake + subadditivity) => sector ratio <= (1 - lambda_H^2 + max lambda^2)/(1 + lambda_H^2)
       <= 1 when H != {} and the weight condition holds; h = 0 by the same lemma (1 + max lambda^2 <= 2).
     - Numbers: isotropic sector constants exact (allcopy/eclass1/iso_sectors.py, n <= 8) all <= 0.625, h = 1 value
       (n+2)/(2n+2); proof bound (n-h+1)/(n+h). Brute force over ALL co-ranges: W-plane min q/||C||^2 = 1/4, 1/4, 1/8, 1/16
       for n = 2..5 (= 2^{1-n}, n >= 3); weighted (inside): >= 0.21, 0.125, 0.0625; outside the weight condition also >= 0
       (0.115, 0.012, 0.017) -> condition is a proof artefact.
     - Extension attempt via "SM''" (sum|chi_s><chi_s| <= I (x)(sum A_s + (1/2)max Tr A_s I)) FAILS adversarially (1.4%),
       so general (non-unitary) blocks need another monogamy bound.
455. (3 Nov, 21:28-21:33) Weighted W-planes beyond the weight condition (allcopy/eclass1/weighted_iso_sectors.py,
     reweight_rule.py, reweight_lp.py).
     - Exact sector constants for extreme weights (one heavy, one light, geometric, two heavy; n = 4, 5, 6): all <= 0.84.
     - Simple explicit rule (lower the heaviest free copy of each string by delta, 1 - delta = kappa a_rest/a*, equal
       split on the others) FAILS when two copies are heavy (worst +1.38 at kappa = 4).
     - OPTIMAL per-string reweighting (LMI diag(c - 2) + J >= 0 per string, then weighted central spin per hole set) is
       feasible for all tested weights: (0.198, .002, 0, 0, 0, 0.8): 0.90; (0.45, 0.45, 0.05, 0.05): 0.82; (0.9, .05, .05,
       0, 0): 0.95; (1/3, 1/3, 1/3, 0, 0, 0): 0.75; worst over 60 random 1.0004 only at the degenerate a = e_s (thin product
       plane, solver tolerance). So an "all weights" Theorem 2 needs only an explicit coefficient rule. Not pursued yet.
456. (3 Nov, 21:33-21:36) Beyond W-planes (allcopy/eclass1/rule_search.py, commuting_sectors.py).
     - Explicit pair rules for the weighted isotropic h = 1 sector: mu = a_t/a_s (2.75), sqrt (1.15), shifted ratios
       ((a_t + xS_t)/(a_s + xS_s))^p best 1.10 -> no simple rule; optimal coefficients are global (LP, item 455).
     - Commuting anisotropic blocks U_s = diag(sqrt alpha_s, sqrt beta_s): exact sector constants < 1 (0.967 n = 4,
       0.861 n = 5), but dropping -|T|^2 FAILS even with the exact star operator (1.69, 1.25). So isotropy is what lets the
       T-terms be dropped; anything beyond W-planes must keep them (full SDP / weighted CS of item 450).
     - README of single-excitation-range: Theorem 2 section + top-level row updated (uncommitted), waiting for referee.
457. (3 Nov, 21:36-21:38) W-plane compressions as states. Theorem 2 <=> sigma_n := (P_W (x) I) rho^{(x)n} (P_W (x) I)
     (Alice restricted to the W-plane, 2 x 3^n) is PPT for every n (every vector in C^2 (x) C^N has Schmidt rank <= 2).
     Numerically strictly PPT: min eig sigma^Gamma = 0 (n = 1), 0.02, 0.008, 0.0016 (n = 2, 3, 4); DPS level 2 feasible at
     n = 2; Gurvits-Barnum inconclusive (purity 0.0624 vs 0.0588, 0.0213 vs 0.0189, 0.00747 vs 0.00621). If sigma_n were
     separable, W-plane blocks would be removable (compression-notes style), giving products of W-plane blocks with
     <= 3 free copies. Separability open (allcopy/eclass1/wplane_sep.py, wplane_gb.py).
458. (3 Nov, 21:38-21:42) Theorem 2 referee: PASS WITH FIXES (wording of step "h >= 1" and "h = 0", lemma stated for
     arbitrary maximally entangled projectors; satellite-unitary reduction (I (x) Y)|psi-> = det(Y)(Y^{-1} (x) I)|psi->).
     Referee data: W-plane minima 0, 1/4, 1/4, 1/8, 1/16, 1/32 (n = 1..6), attained in sector c = 0; W_s irrelevant;
     weighted n = 2 minimum (3 - sqrt 3)/6. Fixes applied; PUSHED af4a062 (single-excitation-range Theorem 2 + top-level row).
459. (3 Nov, 21:45-22:36) General range planes in H_1: Fock form (allcopy/eclass2/fock_check.py, fock_ops.py).
     - EXACT IDENTITY (checked n = 2, 3 against partial traces, error 0): for X = sum_r u_r v_r^*, u_r = sum_s U_s e_r @ s,
       F = sum_r |r>_R (x) D^{1/2} v_r (D = (x) diag(1/2, 1, 1)), ANY U (no normalisation):
         q_n(X) = <F| sum_u Abar_u (x) (2|0><0|_u + Pi_{E_u}) |F> - sum_s ||Z_s F||^2 + 1/2 ||sum_s Z_s F||^2,
       Z_s F = sum_{r,z} conj(U_s[z,r]) <z|_s f_r (vacuum placed at s), Abar_s = (U_s^* U_s)^T.
       With collective annihilators c_r = sum_s sum_z conj(U_s[z,r]) |0><z|_s: [c_r^*, c_r'] = N_rr' - A0_r'r, giving the
       anti-normal-ordered form q = ||F||^2 + X(F) - 1/2||Z F||^2 (normalised U), X(F) = sum_{rr'} <c_r'^* f_r, c_r^* f_r'>
       = ||Pi_sym G F||^2 - ||Pi_anti G F||^2 (G F = sum |r r'> c_r'^* f_r). So 2q = <F|(2I + A0 - N)|F> + X(F).
       Commuting blocks U_s = diag(sqrt a_s, sqrt b_s): S = a^* b - b a^* gives
         q = <f1|(2N0_a + N2_a)|f1> + <f2|(2N0_b + N1_b)|f2> + 1/2||a f1 - b f2||^2 + 2Re<b^* f1, a^* f2>.
     - Commuting case: Q > 0 for random (a, b) (min eig 0.08-0.32 at n = 4); zeros only at degenerate (product) configs.
     - DEAD for general blocks (all numerical, n = 4, 5):
       * decomposability of the biquadratic form Q(U, F) (M = P + Q^Gamma_U): FAILS already at n = 2, c = 1 (t* = -0.2);
       * block-norm Perron (optimal Schur weights) for the c = n-1 operator: 1.032 (n = 4), 1.065 (n = 5);
       * dual star bound max_{s<t}(lam_s + lam_t): up to ~2;
       * scalar anisotropic central spin lam_max(sum psi psi^*) <= lam_max(sum A) + max sqrt det A: 1.037 (m = 4).
     - c = n-1 sector sup over U is exactly 1, attained at rank-one blocks (all U_s rank one = thin copies), with the explicit
       extremal family g_t = kappa sqrt(alpha_t) b_t^perp; random U give 0.86-0.95.
     - Easy h = 0 for general U: sum_s |psi_s><psi_s| <= 2 I (x) sum Abar_s (reduction criterion), so sector c = n closes.
460. (3 Nov, 22:36-22:45) TANGENT CLASS T: range plane inside T_e = span(e) + H_1(e) (tangent space of the Segre variety at a
     product e). Contains H_1 planes and Wu-Zou planes through e. CLOSED under thin-copy removal: if C in T_n is thin at
     copy s, the 2x3 PPT compression of W is separable, q_n(C) = sum_k q_{n-1}(<x_k|_s C |y_k>_s) and every contraction has
     range in T_{e_{-s}}. So EP on T for every n follows by induction from a COMPRESSION STEP inside T for thick C:
     exists (s, w) with q(C) >= q(P_w C P_w). Testing numerically (compress_test.py: n = 3 worst co-range, gains > 0 for
     best and for the canonical 'weakest excitation direction' rule; compress_adv.py adversarial run in progress).
     Fock computation of the gain for w in E_s: Gamma = Q_{-s}(F^(2)) + <F2|(Abar_s - B_s/2)|F2> + <F^{not 2}|B_s (x)
     (2|0><0| + |1><1|)_s|F^{not 2}> + Re<h, g>, g = <beta|_R <2|_s F, h = sum_{t != s} Z_t(F^{not2}|_{0_s}) - Z_s^(1) F^{not2};
     the cross term is linear in F^(2) -> a fixed canonical w can fail; the choice of (s, w) must depend on F.
461. (3 Nov, 22:45-23:04) Tangent class T: descent tests (allcopy/eclass2/compress_adv2.py, vacsqueeze.py, scorb_*.py, tilt*.py).
     - Canonical compression (kill the weakest excitation direction of U_s): FALSE adversarially, max_s gain -0.10 (n = 3,
       H1 and T). Vacuum squeeze path diag(t,1,1) at copy s (endpoints both thin): R(1) >= min(R(0+), R(inf)) FALSE,
       margin -1/4 at every copy (near thin zeros of q the descent must aim at the zero).
     - SC-ORB inside T (no interior local min of the single-copy squeeze ratio R_s(M), M in PD_3, at SOME copy):
       random T operators with worst co-range, n = 3 (12 trials) and n = 4: inf always at singular M (sv ratio ~1e-8) at
       EVERY copy; graded hill-climb (max min_s nu_full) reached -0.026 (< 0, no interior minima).
     - Exact single-copy squeeze forms on the tilt block H_w = |0><w| + |w><0| (any C):
         Q(H_w) = 2Re q'(C00, Cww) + 2Re q'(C0w, Cw0) - 1/2 q'(C0w + Cw0),   N(H_w) = 2Re<C00,Cww> + 2Re<C0w,Cw0>;
       for H1 range N == 0 on tilts. TILT LEMMA (tilts alone give descent) is FALSE adversarially (H1 point with Q|tilts
       ~ 0.123 I, thick; T point PSD at lam = -1). Caveat (notes 353-355): restricting to negative values is EP itself;
       a proof must be sign-free.  Full-pencil L-BFGS adversarial run in progress (scorb_adv3.py).
462. (3 Nov, 23:04-23:12) SC-T conjecture (allcopy/eclass2/forms_fast.py vectorised forms, scorb_adv4/5.py, scorb_dual.py).
     - (SC-T): for C of rank <= 2 with range in a tangent space T_e, thick at copy s, the single-copy squeeze pencil
       Q_s - lam N_s on Herm_3 (9-dim) is PSD for NO real lam. Then R_s has no interior local min on PD_3 at ANY copy, and
       (compactness of T, thin-copy removal inside T) EP_{n-1} on T => EP_n on T. So SC-T for all n => EP on every plane
       in a tangent space of the Segre variety (contains ALL single-excitation planes) for every n, any co-range.
     - Evidence n = 3: L-BFGS adversarial (arbitrary co-range) max min_s nu_full: -0.055 / -0.107 at thickness >= 0.3,
       -8.6e-5 at thickness >= 0.1 (margin closes fast toward thin configurations; thin C need no condition).
       Random: no interior minima at any copy (n = 3, 4).
     - Optimal dual certificates are RANK ONE: a single H with N_s(H) = 0, Q_s(H) < 0 (Finsler form), H00 > 0, HEE
       mostly negative, plus a tilt part.
     - Qubit formulas: for orthonormal x, y at copy s, V = span{x,y}, Pauli parts A_I, A_X, A_Y, A_Z of C_V:
         Q(|x><x| - |y><y|) = 1/2[q'(A_I) - q'(A_X) - q'(A_Y)],  N(...) = 1/2[|A_I|^2 + |A_Z|^2 - |A_X|^2 - |A_Y|^2],
         Q(Pi_V) = q_n(C_V) = 1/2[q'(A_X) + q'(A_Y) + q'(A_Z)].
463. (3 Nov, 23:12-23:19) Bookkeeping + hierarchy (allcopy/eclass2/fock_tangent_check.py, hier_test*.py, hier_rand.py).
     - TANGENT FOCK IDENTITY verified exactly (n = 2, 3, random non-normalised U and vacuum amplitudes a):
         q_n(X) = <F|sum_u Abar_u (x)(2|0><0|_u + Pi_{E_u})|F> - sum_s ||Z_s F||^2 + 1/2||sum_s Z_s F - sqrt2 (<a|(x)I) F||^2,
       i.e. the vacuum amplitude only displaces the collective annihilator: c_r -> c_r - sqrt2 conj(a_r).
     - Excitation hierarchy T^(k)_e (<= k non-vacuum letters over a product): closed under thin-copy removal and
       compact, so EP on T^(k) for every n <= [EP_m for all rank-2 C, m <= k] + [single-copy squeeze statement on
       T^(k)_n, n > k, at SOME copy]. k = 3 would use Tomar's three-copy theorem as the base.
       Numerics: T^(2)_3 adversarial (5 starts): min_s nu in [-0.024, -0.0036] (some-copy version holds; one earlier run
       had a single copy at +5e-4, so 'every copy' can fail); random T^(2)_4, T^(3)_4 with worst co-range: nu < 0 at every
       copy. (General C at n = 3 = T^(3)_3 has thick single-copy minima, note 354, so the base level k = n fails.)
     - SC-T thickness scan (n = 3, arbitrary co-range): thickness >= 0.3: -0.055; >= 0.1: -8.6e-5; >= 0.02: -4.0e-5;
       n = 4 (>= 0.1): -9.8e-3. Near-thin random paths: nu ~ -c eps^2 with c > 0.
     - Proof-search subagent (capped 75 min, from 23:15) on SC-T.
464. (3 Nov, 23:20-23:21) Reduction written cleanly (no boundary analysis needed). Class K closed under local squeezes
     and thin-copy contraction, compact (T = T^(1) and every T^(k) qualify):
       EP on K_{n-1}  +  [for thick C in K_n at some copy s: Q_s - R(C) N_s is not PSD on Herm_3]  =>  EP on K_n.
     Proof: R = q/||.||^2 attains its minimum m on the compact unit sphere of K_n at C*. Thin C* -> separable 2x3
     compression (Horodecki) gives q(C*) = sum_k p_k q_{n-1}(C_k), C_k in K_{n-1} -> m >= 0. Thick C* -> GC*G in K_n for
     G = M^{1/2} at copy s, so I minimises R(C*_M) over PD_3; f(eps) = Q(I+eps H) - m N(I+eps H) >= 0, f(0) = 0 gives
     Q - mN >= 0 on Herm_3, contradiction. (At non-critical C the condition is automatic; the content is: no thick C in K
     is a second-order single-copy squeeze minimum.) SC-T ('no lam at all') is the stronger, numerically tested form.
465. (3 Nov, 23:21-23:26) Known general single-copy counterexamples are FAR from the tangent class
     (allcopy/eclass2/dist_to_T.py): univ/scadv_n3_s12_1_deep.npy (copy-0 strict minimum): nu = (+0.0015, -0.058, -0.076),
     max_e Tr(P_range Pi_{T_e})/2 = 0.682; orbit-notes/data/copywise_min_n3.npy (critical at every copy, PSD single-copy
     Hessians): nu = (+0.0012, +0.0008, +0.0008), max fraction 0.693. Inside T (fraction 1) all tests give nu < 0.
     Co-range-optimal adversarial SC-T, n = 3 (sct_worst_adv.py, thickness >= 0.05): min_s nu = -3.5e-4 .. -5.5e-3,
     reached near thin near-zeros (R = 0.0015-0.018).
466. (3 Nov, 23:27-23:38) Targeted tests (allcopy/eclass2/dist_to_Tk.py, proj_to_Tk.py).
     - The known general counterexamples sit close to T^(k) with k = n-1: copywise_min_n3 has 97.6% of its range in some
       T^(2)_e, copywise_min_n4 98.9% in some T^(3)_e (but only 67-69% in a tangent space).
     - HIERARCHY k >= 2 DEAD for single-copy squeezes: projecting copywise_min_n3 into T^(2) and re-optimising inside
       T^(2) gives a THICK point (local-support ratios 0.49, 0.36, 0.35) with nu = +0.037, +0.038, +0.035 at every copy
       (saved proj_k2_n3.npy). Random-start adversarial runs had never left nu < -0.002: they are unreliable here.
     - SAME TEST FOR T (k = 1) SUPPORTS SC-T: re-optimisation from both projected counterexamples runs to THIN points
       (ratios 3e-4, 0, 0) with nu -> 0 from below (-3e-5 .. -1e-5); no thick point with nu >= 0.
467. (3 Nov, 23:38-23:53) Proof-search subagent report on SC-T (capped; files allcopy/eclass2/agent_sct/): NO proof, NO
     counterexample with intrinsic thickness.
     - PROVED: the reduction is correct as written (needs only lam = R(C*) and n >= 4). Thickness must be intrinsic:
       thick at s <=> rank U_s = 2 AND some U_t != 0 (t != s); with sigma(U_s)-thickness SC-T fails trivially
       (C = P_E (x) e'e'^*: Q_s(H) = 2^{-n}(h1 - h2)^2 >= 0), harmless. Orbit invariance Q_{ACA*}(H) = Q_C(A* H A) (A in GL_3
       at copy s): only the SIGN of nu is invariant, so the eps^2 closing of the margin near thin points is a coordinate
       artefact. Thin-point tilt lemma: C thin at s, support V, missing f, h in V, H = |h><f| + |f><h|: N(H) = 0,
       Q(H) = -1/2 q'(<h|C|f>) exactly. Phase-averaged tilts: E Q = 2Re q'(C_ff, C_ww) - 1/2[q'(C_fw) + q'(C_wf)],
       E N = 2Re <C_ff, C_ww>. Reduction of SC-T to the compact BALANCED slice (Tr_{-s}(CC* + C*C) prop. to I), caveats:
       strictness at thin limits, N indefinite at limit points. Isotropic certificate Z = P_traceless + beta I I^T works
       only because q_n(C) > 0 (not sign-free).
     - NUMERICAL: balanced margins converge (no closing): nu_bal limits -0.28 (n = 2), -0.20 (n = 3), -0.18/-0.21 (n = 4);
       largest nu_bal found -0.23 (n = 2), -0.19 (n = 3) adversarial; sampling -0.14 (n = 3), -0.12 (n = 4), -0.06 (n = 5,
       PSD class; halves per copy ~ 2^{-(n-1)}). TWIRLED VACUUM-FRAME CERTIFICATE (U(1)^3-twirl: diagonal part + phase-
       averaged tilts) works at every balanced test point, n = 2-4. Thick zeros: min R over thick C is positive (0.055 at
       thickness >= 0.2, 0.017 at >= 0.05, n = 2; 0.075 at >= 0.2, n = 3).
     - Mine (23:38-23:50): bond-two triangular class T_(a,b) (contains GHZ planes; closed under squeezes and contraction):
       the counterexamples are only 68-70% inside it; projected starts give nu < 0 (tab_class.py), inconclusive.
468. (3-4 Nov, 23:53-00:11) SC-T certificate structure + PUSH.
     - Sign-free certificate subspaces (allcopy/eclass2/signfree_cert.py, twirl_EB*.py, inspect_tw.py): certificates
       supported on tilts + traceless E-block (no identity, no vacuum squeeze) reach ~97% of the full optimum on random
       balanced points; E-block alone and tilts alone each work at random points. Explicit E-block pencil:
       Q(n.sigma) = 1/2|n|^2 kQ + 1/2 q'(n.A), N = 1/2|n|^2 kN + ||n.A||^2 (A_P = e' alpha_P^*, explicit D'-forms).
       U(1)-twirled (E-block + phase-averaged tilts) certificate FAILS adversarially for lam in [-1/2, 0] (point with
       both twirled pencils PSD, margins +0.29, while the full pencil has lambda_min -0.011..-0.019); the negative
       direction there is mostly a vacuum squeeze (-|0><0| + E-diagonal) plus imaginary tilts. Note the relevant lam
       range is [-1/2, 0): m <= 0 (explicit zero P_E (x) e'e'^*) and m >= -1/2 (spectrum of Lambda^{(x)n}).
     - PUSHED 1c27c2d: tangent-class/ (Fock identity, thin-copy removal identity with the qubit 3-design, reduction
       Theorem 3 to Conjecture SC on lam in [-1/2, 0), exact facts: scale invariance, thin-point tilt, phase-averaged
       tilts; evidence: random/balanced/targeted n = 3, 4, 5; two-excitation contrast data file). Balanced sampling:
       largest nu -0.27 (n = 2), -0.16 (n = 3), -0.13 (n = 4).
469. (4 Nov, 00:11-00:22) Certificate hierarchy for SC on T (allcopy/eclass2/invisible_*.py, hv_*.py, inv_anatomy.py).
     - CONCAVE-LINE ARGUMENT: if H in Herm_3 has N_s(H) = 0 and Q_s(H) <= 0, then along M = I + eps H the norm
       ||GCG||^2 is affine and q(GCG) concave, so R is quasi-concave on the PSD interval and R(C) >= min over the two
       endpoint operators, which are thin at s (H cannot be semidefinite since R >= -1/2). Iterating copy by copy ends at
       products of planes (q >= 0 by separability): EP on T for every n WITHOUT induction or Tomar, given such an H at
       every thick copy (degenerate endpoints GCG = 0 need a limit argument). By Finsler, such H exists iff no lam makes
       Q_s - lam N_s positive definite: this is the strong SC ('all lam'), which is what the numerics test (nu < 0).
     - Range-invisible squeezes I_s(C) = {H : <u_r|H_s|u_r'> = 0} (5-dim): N vanishes identically there. Explicit for
       a = 0 in the normalised gauge: span{H_v} + tilts, H_v = |0><0| + (I - (U_s U_s^*)^{-1}) (preserves sum A = I
       EXACTLY along the line: A_t -> (1+eps)A_t, A_s -> (1+eps)A_s - eps I). Six-term Fock formula for Q_s(H_v)
       verified exactly (hv_formula.py; needed spectator relabelling). Known general counterexamples and the T^(2)
       point are PSD on I_s (consistent).
     - DEAD: (HV) Q_s(H_v) <= 0 alone: FALSE (adversarial +0.16, +0.10 at nearly isotropic U_0, sv ratio 0.87-0.89);
       (SC-inv) Q_s not PSD on I_s: FALSE for an H_1 point (+0.029, local-support ratio 0.32; inv_pt_H1_n3_2.npy), where
       the full pencil is still non-PSD for every lam (-0.010 at copy 0). So any proof needs N-nonzero directions.
470. (4 Nov, 00:22-00:27) Enlargements of T fail for the single-copy method (allcopy/eclass2/meet_T.py, inv_two_sided.py).
     - Class W (range PLANE MEETS some T_e; contains Wu-Zou planes and T; closed under squeezes and contraction):
       from copywise_min_n3 (90% of one range vector inside a tangent space) re-optimisation inside W gives thickness
       >= 0.2 and nu = +0.023, +0.021, +0.023 at every copy (meetT_best_n3.npy). So T is the natural limit: T^(2), W and
       general rank-two all fail; T passes every test.
     - At the H_1 point where the range-invisible certificate fails, the co-range-invisible space is also PSD for Q
       (+0.0035), but the Finsler direction (value -0.0102) is a mixture (67% co-range-invisible, 20% range-invisible)
       with N = 0 by cancellation Tr(u(H) v(H)) = 0.
     - Second capped proof-search subagent launched 00:23 on SC-infinity (agent_sc2/).
471. (4 Nov, 00:27-00:44) PUSHED 4fdfbaf (tangent-class Theorem 3': concave-line route, no induction; failed
     enlargements). Checks: SC at copy 0 when all other copies are thin: nu <= -0.12 (n = 3, 4), so the copy-by-copy
     iteration does not stall. Theorem 3' needs only a SQUEEZE-INVARIANT class (no thin-copy closure) on which SC-inf
     holds at thick copies, plus 'thin everywhere => products of planes'.
     - CANDIDATE ENLARGEMENT: bond-two triangular class T_(a,b) (range inside span{a_<s (x) C^3 (x) b_>s}; a = b is T;
       a = |0..0>, b = |1..1> contains GHZ planes; squeeze-invariant; excited rows product-anchored at a_<s (x) b_>s).
       Balanced margins (tab_bal.py, n = 3): random -0.20 (median -0.23), hill-climb plateau -0.18; raw adversarial
       (tab_adv.py) -0.18..-0.22; near the GHZ plane (tab_ghz.py) balanced nu < 0 at every copy (middle copy smallest,
       -0.04 at eps = 0.03 while R -> 0). Targeted tests unavailable (known positive points only 61-70% inside). More
       hill-climbs (n = 3 seeds 11-13, n = 4) running. Heuristic principle: SC holds when the excited rows at each copy
       are anchored at a product vector (T, T_(a,b)); fails when they are not (T^(2), W, general).
472. (4 Nov, 00:44-00:49) Scope of the single-copy method (allcopy/eclass2/tab_bal.py, anch_class.py, anch_targeted.py).
     - Bond-two class T_(a,b): balanced hill-climbs plateau at -0.16, -0.17, -0.18 (n = 3, three seeds) and -0.137
       (n = 4; random -0.14). Excited rows confirmed rank one with range exactly a_<s (x) b_>s. No failure found.
     - Anchored class A1 = (x)_t B_t + sum_s C phi_s (x) f^(s) (planes + single excitations anchored at products in the
       planes; contains T_(a,b)): FAILS. The T^(2) positive point is 87-89% inside an A1 space; re-optimising inside A1
       gives thickness (0.40, 0.32, 0.22) with balanced nu = +0.011, +0.013, +0.0065 (anch_targeted_best.npy).
       So 'product-anchored excited rows' is NOT sufficient; what T and T_(a,b) share is the bond-two (one-defect)
       structure of the range span (dimension 2n+1, not 2^n + n).
473. (4 Nov, 00:53) PUSHED f101fdf (bond-two passes, anchored fails). Line-iteration sanity check of Theorem 3'
     (tangent-class/code/check_line_iteration.py, n = 3, three random tangent operators): 21 lines followed by Finsler
     SDP directions; R(start) - min R(ends) >= +0.059 on every line (quasi-concavity), 24 leaves all thin, smallest leaf
     value +0.138. Not pushed yet.
474. (4 Nov, 00:55-01:03) COMMON-LAMBDA RELAXATION IS FALSE (allcopy/eclass2/scgen/). The minimiser argument for
     GENERAL rank two only needs, at a thick negative minimiser, every single-copy pencil PSD at the SAME lam = m.
     Sign-free version SC_common: "no thick rank-two C and lam in [-1/2, 0) with Q_s - lam N_s >= 0 at every s".
     - Stored points first (psd_interval.py): per-copy intervals do reach negative lam (copywise_min_n3 copy 0:
       [-0.026, 0.262]; single_copy_min_n3 copy 0: [-0.56, 0.30]) but no stored point had a common lam in [-1/2, 0)
       (copywise mins: common [0.21, 0.26]; T^(2) point: common [-2.10, -0.96]; anchored point: empty).
     - Adversarial (sc_common_adv.py, n = 3, L-BFGS 60 steps from the anchored point): thick operator with every
       single-copy pencil POSITIVE DEFINITE at lam = -1/2 (lambda_min(K + Kn/2) = +0.0125, +0.0128, +0.0137), common
       PSD interval [-2.39, -0.038], range/co-range local-support ratios >= 0.30, R = 0.265, forms checked against
       direct q(GXG) to 1e-14 (verify_scc.py; scc_n3_anchored_pencil_psd_n3_1.npy). Same from the T^(2) point.
     - So for general rank two the coupling lam = R(C) of the minimiser is essential; without it (sign-free, one copy
       at a time, shared lam) the statement is false. Dead route. (For T the per-copy SC is still unrefuted.)
475. (4 Nov, 01:08) PUSHED f23f52e (line-iteration check n = 3, 4: 36 lines, quasi-concave, 40 thin leaves >= +0.088;
     five-copy balanced margins -0.12/-0.12/-0.064; range = co-range regime nu*2^n ~ -2.05 constant; shared-shift
     counterexample for general rank two).
476. (4 Nov, 01:10-01:20) CONJECTURE SC AND SC-INFINITY ARE FALSE (second proof subagent, agent_sc2/; verified
     independently in allcopy/eclass2/sc_refute/).
     - W-type range u_z = sum_t |z at t> (U_t = I, a = 0) with adversarial co-range: copy-0 pencil POSITIVE DEFINITE at
       lam = -1/2. n = 3 explicit integer co-range (g_1, g_2 in tangent-class README): PD on (-2.31, -0.36), exact
       Sylvester minors positive at lam = -1, -9/10, -1/2 (my own sympy implementation, verify_w3.py); R = 0.32;
       thick (range ratio 0.22, co-range >= 0.30). n = 4, 5, 6 (Gaussian-integer co-ranges): margins +4.2e-3, +5.6e-4,
       +4.9e-4 (float, forms vs direct 1e-14). My co-range-only search: 5/8 starts at n = 3 reach nu_0 > 0, 0/6 at n = 2.
     - Other copies of these operators: nu_s <= -0.09, so the WEAKER conditions survive:
       SC'(n): no C in T thick at every copy with all pencils PSD at one common lam in [-1/2, 0) (enough for Theorem 3);
       SC'-inf: every C in T thick somewhere has a thick copy with a Finsler direction (enough for Theorem 3').
       Short L-BFGS searches inside T (sc_T_adv.py, 12 runs n = 3, 2 runs n = 4): no violation, all runs end at the
       thickness floor, best values scale with the floor (-0.004 at 0.02, -0.01..-0.06 at 0.05, -0.05..-0.10 at 0.1).
     - PUSHED 60942ce: correction in tangent-class README (retraction, exact counterexample, SC'/SC'-inf, searches) +
       top-level README row. Agent's other claims (normal form U_s = I, a = 0 via filters [[alpha, beta^T],[0, B]];
       H_z formula for rank-one omega; H_z certificate fails for W-type omega at n >= 6) NOT independently checked except
       the normal form (re-derived by me).
     - Next: permutation-symmetric tangent operators (sym_search.py): there all copies share one pencil, so a single
       PD pencil refutes SC'-inf.
477. (4 Nov, 01:20-01:27) Surviving conditions under a STRONG adversary (sc_refute/strong_adv.py: analytic gradients
     through the eigenvectors, checked vs finite differences to 2e-6; Adam 2000-3000 its; soft-min over copies;
     thickness penalty on range AND co-range ratios at every copy).
     - SC' (common lam in [-1/2, -0.01]): n = 3: best f (lambda_min/||C||^2) -2.5e-3 (tau 0.05, 5 seeds), -3.9e-3
       (tau 0.1, 4 seeds); n = 4: -3.2e-3..-3.5e-3 (3 seeds); n = 5: -5.1e-3. lam driven to -0.01 mostly.
     - SC'-inf (each copy its own lam): n = 3: -2.2e-3 (0.05), -3.9e-3..-4.8e-3 (0.1); n = 4: -2.9e-3..-3.2e-3.
     - Permutation-symmetric tangent operators (sym_search.py; all copies share one pencil): nu -0.005..-0.03, n = 3, 4.
     - NO violation anywhere; every run ends at the thickness floor; margin roughly proportional to tau.
     - Anatomy of extremals (anatomy.py): in 'exists' mode two copies FAIL (pencil PD at lam ~ +0.1) and the third copy
       sits at the floor on BOTH sides (range and co-range ratio ~0.05) with small negative nu (~ -1.7e-3). So the good
       copy is the THINNEST one; near a doubly-thin copy the Finsler direction is plausibly the thin-point tilt
       H = |h><f| + h.c. with Q ~ -1/2 q'(<h|C|f>) = O(tau) (EP_{n-1} on the contraction gives the sign).
     - New sharper candidate SC_thin: 'the thinnest copy always has a Finsler direction' (testing: strong_adv2.py
       mode thin0, copy 0 forced thinnest).
478. (4 Nov, 01:28) SC_thin ('the thinnest copy is good') is FALSE (strong_adv2.py mode thin0, verified): W-like ranges
     with equal range ratios at all copies (~0.23); copy 0 has the smallest co-range ratio (0.305 vs 0.45) and the
     smallest product of ratios, and its pencil is PD (nu_0 = +0.037 at lam -1.1); copies 1, 2 good (nu ~ -0.155).
     n = 4 similar (copy 0 nu +0.018, others -0.010..-0.016). So which copy is good is not decided by thickness;
     SC'-inf itself still unrefuted. Dead: SC_thin with thickness = min ratio, co-range ratio, or product.
479. (4 Nov, 01:30-01:36) GENERAL RANK TWO, EVERY t: the single-copy minimiser method fails at every Werner parameter
     tested (allcopy/eclass2/tsweep/: forms_t.py checked vs direct q_t(GXG) to 2e-15; common_t_adv.py).
     SC'_t(n) (no thick C with all single-copy pencils PSD at one lam in [1-3t, 0); with Lemma 2 at t <= 1/2 this
     would give EP_t for all n, i.e. NPT bound entanglement at t) is FALSE at n = 3 for t = 0.45, 0.40, 0.38, 0.36,
     0.35, 0.345, 0.34, 0.337, 0.335 (continuation from common_shift_pd_n3: pencils PD at lam = 1 - 3t, margins
     +0.027 .. +0.008, thickness 0.27-0.30). Random starts (80 L-BFGS steps) MISSED these (-0.0007..-0.005).
     As t -> 1/3+ there are thick C with all Q_s^(t) positive definite at lam ~ 0. So for general rank two the
     single-copy method is dead at every t; any every-n proof must use cross-copy terms (ORB-type) or a subclass.
480. (4 Nov, 01:38-01:57) REFINED DESCENT and the end of the one-copy route on T.
     - Refined concave-line step (correct, kept as Theorem 3' implication): along M = I + eps H only g = q - R(C)||.||^2
       needs to be concave: g(eps) = 2 eps F(I,H) + eps^2 F(H) <= 2 eps F(I,H) for F(H) <= 0, so one END has
       R <= R(C). Works at copy 0 of the exact SC-inf counterexample (check_refined_descent.py: R 0.323 -> 0.286).
     - REPORTING ERROR (mine): strong_adv*.py maximised a SOFT-min over copies (T = 0.003), which is up to T log n
       below the true min. Reported 'margins' -3.3e-3 (n=3), -4.16e-3 (n=4 = T log 4 EXACTLY) were that offset.
       PUSHED 538c8ab claimed SC-cw/SC-desc open on that basis -> wrong. LESSON: always report the hard min at the
       final point; anneal T (strong_adv4.py, --anneal in repo search_strong.py).
     - TRUE RESULTS: copywise squeeze minima EXIST in T (n = 3: R 0.244, n = 4: R 0.220; every copy critical
       |F(I,.)| ~1e-11, F_s PSD with only null direction I; direct sampling R(GCG) >= R(C)) => SC-cw, SC-desc,
       SC'-inf FALSE. Shared PD shift in T (annealed adversary): n = 3, 4 tangent operators with ALL pencils PD at
       lam = -0.01 (n = 4 margins +1.2e-3, common PD interval [-0.036, +0.119]) => SC' FALSE.
     - So EVERY sign-free one-copy condition on T is false; what the minimiser uses (lam = R(C) < 0 at all copies)
       is equivalent to EP on T. One-copy route CLOSED on T, as on general rank two.
     - PUSHED a16d8c1: tangent-class README rewritten (status block, all conditions marked false with data/check
       scripts: check_copywise_minimum.py, check_shared_shift_T.py, check_percopy_minimum.py, refined descent),
       top-level README row, OBSTRUCTIONS line.
481. (4 Nov, 01:58-02:09) After the one-copy route closed: multi-copy picture on T, and a POVM reformulation
     (allcopy/eclass2/orbT/).
     - Joint squeeze Hessian at the T copywise minima (joint_hessian.py): single-copy blocks PSD (+1e-4), EVERY pair
       block negative (-0.04..-0.11), full -0.18 (n=3), -0.16 (n=4). Descent direction (descent_shape.py) lives
       92-99% in the EXCITATION blocks E_s at every copy (vacuum and tilts ~0): joint vacuum-preserving squeezes.
     - E-ORB descents (vacuum-preserving squeezes, co-range following; eorb_descent.py, random starts n=3,4,
       a=0 and general a): 0 interior stops, ends thin at R = 2^-n.
     - POVM REFORMULATION (single-excitation class S, a = 0): up to local unitaries the range is determined by
       A_s = U_s^*U_s; gauge sum A_s = I makes (A_s) an n-outcome QUBIT POVM; co-range norm is <F|D^-1|F>, independent
       of A; m(A) := min over co-ranges of R = lambda_min of [Psi^(x)n(u_r u_r'^*)] (mfast.py, checked vs slow to 1e-16).
       Extreme POVMs (all elements rank <= 1, or (I,0,..,0)) give products of planes => q >= 0 there.
       So EP on S for every n <= m attains its minimum at an extreme point.
       * Concavity of m on POVMs: random segments n = 2, 3 fine, but FALSE (n = 3 adversary +2.2e-4 near the
         boundary; n = 2 grid: phi(a,b) has positive Hessian near the corner). Fixed co-range: not concave (-0.027).
       * Quasi-concavity: FALSE at n = 2 (genuine shallow valley, +6.8e-4: phi 0.0909 -> 0.0902 -> 0.0917).
       * n = 2: NO interior local minimum of phi (40 Nelder-Mead starts all end at corners, value 0).
       * Remaining target: MINIMUM PRINCIPLE (no local minimum of m in the relative interior of any face of positive
         dimension of the POVM set) => min at an extreme point => EP on S, all n, no induction. Equivalent to the
         co-range-optimised orbit property ORB_m restricted to S (ORB => ORB_m).
     - Dual form: EP on T <=> O_n = (id (x) Psi^(x)n)(|T><T|) (T = tangent basis, dim (2n+1)3^n) is 2-block-positive;
       O_n itself has eigenvalue -1/2 (not PSD), so rank two is essential.
482. (4 Nov, 02:10-02:29) PUSHED e134bab: povm-minimum-principle/ (new folder; top-level README row; tangent-class
     CITATION title updated). Content:
     - Prop 1: single-excitation / tangent planes <-> qubit POVM (A_0 = |abar><abar| rank <= 1, A_s = U_s^*U_s), m = lambda_min K.
     - Prop 2: extreme POVMs (all elements rank <= 1, or (I,0..)) are products of planes, m >= 0 (also for P_psi).
     - Prop 3: sectors: Kt_0 = 2I (constant 2^{1-n}, caps m); Kt_n >= 0 (triangle); Kt_c >= 2I - 3 sum_exc Abar
       (weight bound Sum_{t in sigma} A_t <= (2/3)I). Explicit sector formula checked vs direct (3e-15).
     - Conjecture MP (per sector c): no local min of mu_c in relint of a face below its relative-boundary inf.
       => EP on all single-excitation planes (open sectors c >= 3) for all n; analogue on P_psi => tangent class.
     - Fails: concavity, quasi-concavity (n=2 valley), geodesic quasi-concavity (n=2), fixed-co-range versions.
     - m itself has PLATEAUS at its max 2^{1-n} (constant sector 0; rank-one co-range) -> MP must be per sector.
     - Evidence: descents n=3 30/30, n=4 16/16, n=5 3/5 (2 on plateau); tangent n=3 16/16, n=4 8/8; sector c=3 n=4
       12/12, c=2 n=4 6/6, n=5 c=3 6/6, c=4 3/3; phi_h adversary n=2 -3.9e-3 (W max), n=3 -0.13..-0.18 (12),
       n=4: 0 (plateau) and -0.139 (mu_3).  Still running: tangent n=5 descents, more n=4 mu_3 adversary starts.
483. (4 Nov, 02:32) Priority check (web): still only two-copy results public (Fu-Gao-Park 2607.21367; ququart 2607.24309, 2607.24479); every-n endpoint open; nothing on single-excitation/tangent planes for all n. Proof subagent launched 02:30 on the c = n-1 sector inequality (agent_cn1/, cap 60 min).
484. (4 Nov, 02:33-02:44) PUSHED 028309f, 45c3031, 691481e.
     - POVM MP: faces (A_1 = w|psi><psi|): 14/14 descents end at face extreme points; all sectors incl. top c = n and
       c = 1, 2: 24/24 to boundary; n = 6 open sectors c = 3,4,5 (fast sector evaluator from the explicit formula,
       checked vs dense 1e-16): 6/6 to extreme POVMs. Per-sector geodesic quasi-concavity: top sector mu_n dips on
       every curve (up to 0.36), mu_2 once in 10 at n = 4 -> no curve-convexity, yet no interior minima.
       Sector-3 adversary n = 4 (3 starts): max phi_h -0.127..-0.157.
     - NEW GENERAL CONJECTURE ORB_m (orbit-notes addendum): co-range optimised value m(U) = lambda_min of
       [Psi^n(w_r w_r'^*)] has no local minimum on the filter orbit of a THICK plane at value < 2^{-n}; with Tomar's
       thin lemma: EP_{n-1} + ORB_m => EP_n (proved). Weaker than ORB (at points with thick optimal co-range).
       Threshold 2^{-n} because rank-one-co-range plateaus exist (single excitations: 2^{1-n} on open sets).
       Descents: random planes n=2 10/10, n=3 12/12, n=4 3/3 -> m -> 0 at thin planes; ALL 17 stored hard operators
       (copywise/single-copy squeeze minima, two-sided, Levi-positive, tangent copywise, shared-shift) descend to 0;
       the 3 exact variety critical points are saddles for m (perturbation 0.02 -> descend).
485. (4 Nov, 02:47-03:05) THEOREM 3 PROVED (proof subagent, agent_cn1/, ~17 min; verified by hand and with my own
     code): the co-range sector c = n-1 of q_n for single-excitation range planes, every n, in the strong form
     ||D F||^2 <= 2||F||^2 (no A_u term needed), sharp (real tight frame example). Proof: split reference index;
     per index the Lagrange-type identity ||D_w G||^2 + ||Gamma||^2 = sum_t[sum_{s!=t}||kappa_s G_t||^2 + ||w_t||^2||G_t||^2]
     (cross terms cancel since <w_s(x)_s G_s, w_t(x)_t G_t> = <kappa_t G_s, kappa_s G_t>), so ||D_r|| <= 1; triangle.
     COROLLARY 4: EP at n = 4 for EVERY single-excitation range plane with ANY co-range (sectors c<=2 Theorem 1, c=3
     Theorem 3, c=4 free). PUSHED 4266ee7 (single-excitation-range README Theorem 3 + Corollary 4, check_theorem3.py
     (a)-(e) incl. dense end-to-end n=4 min +3e-10; povm/tangent/top READMEs: open sectors now 3 <= c <= n-2, first
     n=5, c=3). Remark (proved + checked): per reference index the bound L_r(G) = T + V - ||Gamma||^2 <= ||G||^2 holds in
     EVERY sector; obstruction for c <= n-2 is recombining the two reference indices (per-string form 2I - J indefinite;
     the r-exchange cross terms do not cancel).
     - ORB_m adversary n=2 (phi_h, thickness >= 0.05, m < 1/4): max -2.0e-3 (pushed toward thin low-m planes).
486. (4 Nov, 03:10-04:05) Middle sectors 3 <= c <= n-2 of single-excitation planes (scratchpad sectors/):
     - EXACT hard-core boson form (gauge sum A = I): Kt_c[F] = ||F||^2 + <Theta, S Theta> - 1/2 ||alpha F||^2, where
       Theta_{rr'} = a_r^dag G^{r'} (a_r^dag = creation of range vector u_r), S = swap; equivalently
       Kt_c = I + sum_{rr'} |r><r'| (x) [a_{r'}, a_r^dag] + 1/2 alpha^* alpha (commutators are local).
     - TWISTED identity (exact, no gauge): L = (sum_t TrA_t)||F||^2 - slack_beta - sum_t||gamma_t Ft||^2 - ||Theta_+||^2
       + 1/2 ||sum_t gamma_t Ft||^2, Ft = (G^2, -G^1). For c = 1 each created pair has 2 terms, Cauchy-Schwarz gives
       L <= 2||F||^2: a 3-line proof of the Lemma's sector (c=1). Checked to 1e-15 (twist_identity.py).
     - NEGATIVE (numerics, heavy_bath.py): the vacuum-free bound L <= 2||F||^2 FAILS in every sector 2 <= c <= n-2
       (one heavy copy A_0 = diag(1-d,1) + light bath), e.g. n=5 c=3 -1.2e-2, n=7 c=4 -2.3e-2; with vacuum terms the
       family stays positive (min ~0.25d..0.74d). Earlier "novac holds for c>=3" was an adversary artefact (it only
       found extreme points). Dropping Theta_+ (C2) fails in open sectors; creation-only relaxations SI2-4 fail.
     - DECOMPOSABILITY (degree-2 SOS modulo the gauge; Choi + torus-block AP, decomp_blk.py): YES for c = 1, c = n-1,
       c = n (n = 3, 4; residual -> 1e-13); NO for n=4 c=2 (residual stuck 3.2e-2 at eps=1e-3) and n=5 c=3 (stuck
       2.86e-2 at eps=1e-2). So the middle sectors have no degree-2 SOS certificate: a proof needs a Lemma-type
       (interlacing/convexity) step, as Theorem 1 does.
     - SPLITTING route (split_sdp.py): split each column budget 2I + 2A_H by 2x2 matrices p(H,t) among the c strings
       rho = sigma - t; per (h+1)-set K a 4(h+1) LMI (Lemma-type, global gauge). Feasible with margin at random POVMs
       (n=4 c=2, n=5 c=3) and on the heavy+bath family (n=5,6); near-zero at near-dead-copy POVMs (re-check running).
       PROVABLE OBSTRUCTION: for the uniform W-plane the even split is optimal by symmetry and gives x = 2(n-h)/(n+h),
       so the splitting route fails whenever c > 2n/3 (e.g. (5,4), (7,5)); those need a global (Theorem 3 / monogamy)
       argument. Theorem 2 (W-planes) is such a global argument: drop hopping, bound T_beta by monogamy.
487. (4 Nov, 04:05-04:25) PROPOSITION 5 PROVED + PUSHED afff25c: K_c >= (2h I - (3h-1) Ex)/(h+1) + (h-1)/(2(h+1)) alpha^*alpha
     for every sector 1 <= c <= n-1 (h = n-c); proof: exact pair decomposition 2I - J = 2/(h+1) sum_{s<t}(e_s-e_t)(e_s-e_t)^T
     - (h-1)/(h+1) J, pair terms regroup into Theorem 3 on every (c+1)-set Q, rescaled Theorem 3 on Q gives
     ||D_Q F||^2 <= 2 sum_u <F_{Q-u}|Abar_Q|F_{Q-u}>. Corollary: sector c >= 0 if lam_max(A_S) <= 2h/(3h-1) for all c-sets S
     (h=1 Theorem 3, h=2 4/5, h=3 3/4, -> 2/3; Prop 3 item 3 had 2/3). check_subsystem_bound.py PASS (complex-buffer bug in
     (b) fixed before the logged run), check_hardcore_form.py PASS. README remarks: hard-core form, twisted identity (c=1
     short proof), vacuum terms necessary (heavy copy), no degree-2 SOS (n=4 c=2, n=5 c=3), diagonal per-string splits fail
     (W-plane c > 2n/3 provably; near-dead n=6 c=4 numerically), letter-mixing per-parent metrics feasible at W (5,4).
     - mix SDP (theta*Prop5 + (1-theta)*diagonal split): W-planes fine at theta=1, heavy fine at theta<=0.5, near-dead
       (n=6 c=4 sample 3) fails at all theta (uniform subsystem weights waste budget on dead holes).
     - NEW ANSATZ running (local_sdp.py): metrics m_{S,t} on letter(t) (x) V; pattern constraint sum_t m^{(t)} <= budget is
       a monogamy inequality (Theorem 2's mechanism), parent constraint is the Lemma LMI.
     - naive general-coupling monogamy lam_max(sum |W_t><W_t|) <= lam_max(Abar_S) + max lam_min(A_t) is FALSE (k=2: +0.125).
488. (4 Nov, 04:25-04:45) CERTIFICATE HIERARCHY for the open sectors (scratchpad sectors/: local_sdp.py, comb_sdp.py):
     - LOCAL certificate (rigorous sufficient condition, re-derived): metrics m_{S,t} on letter(t) (x) V with
       (P) sum_{t in S} m_{S,t}^{(t)} <= I (x) (2I + 2A_H) per pattern (a monogamy inequality = Theorem 2's mechanism) and
       (L) (+)_{t} m_{R+t,t} >= Y(2I - J) per parent (Lemma LMI). Feasible with margin at every tested middle-sector POVM
       (5,3), (6,3), (6,4) incl. near-dead n=6 c=4 (+1.4e-4; diagonal split -2.6e-4), heavy, W, (7,5)/(6,5)/(5,4) W.
       BUT fails for c = n-1 heavy+bath (a=1) at n = 6: lam* -1.0e-3 (d=.05), -3.9e-3 (d=.2); ~0 at n=5, + at n=3,4.
       Hand model (symmetric r=1/2 light-light, product light pieces add without monogamy relief) predicts exactly
       feasibility iff N = n-1 <= 4. Via dead copies this would break middle sectors (n+2, n), so LOCAL ALONE IS NOT ENOUGH.
     - general central-spin conjecture sum|psi_t><psi_t| <= I (x) sum rho_t + max sqrt(det rho_t) I: true k=1 (sharp,
       derived), FALSE k>=2 (+0.04).
     - COMBINED certificate (rigorous): Theorem 3 on (c+1)-sets Q with free weights th_Q >= 0 (pair Laplacian per parent,
       remainder N_R = 2I - J - L_th handled by local metrics; pattern budget gets 2 sum_u th_{S+u} A_{S+u}). Contains
       Theorem 3 (th=1, c=n-1), Prop 5 (uniform th), the local certificate (th=0). Results: (6,5) heavy +2.1e-3,
       (5,4) heavy +3.3e-3, (5,3) near-extreme +9.4e-2/+1.3e-2/+1.7e-3/+2.0e-4, heavy +5.5e-3, (6,4) near-extreme 0 +7.9e-4.
       Hard-sample sweep at (5,3) running (comb_hard.py).
489. (4 Nov, 04:47) PUSHED 7f5a4db: Proposition 6 (combined certificate => sector >= 0, proof written in README) and
     Conjecture 6 (always exists). Repo code: combined_certificate.py (module), check_combined_certificate.py (n=5,6,
     3<=c<=n-1, 6 POVM types each, slack 2.9e-5..0.42, independent eigenvalue re-check, local-only infeasible at (6,5)
     heavy d=0.2 slack -3.2e-3; PASS), sweep_combined_certificate.py (60 POVMs (5,3), worst +5.5e-5; PASS).
490. (4 Nov, ~05:00) CONJECTURE 6 (all n) REFUTED: heavy family (A_0 = diag(1-d,1), N light U_t = sqrt(d/N)|1><e1|),
     c = n-2: symmetric reduction (exact by S_N + convexity; matches full SDP at n=5,6 to 1e-8): slack d=0.05:
     +4.1e-3 (n=5), +1.4e-3 (n=6), +1.8e-4 (n=7), -4.5e-4 (n=8); d=0.2: +1.4e-2, +4.4e-3, -6.69e-5 (n=7).
     Full non-symmetric SDP at n=7 d=0.2: -6.688e-5 (re-checked). True sector lambda_min there +0.140 (sector fine).
     So the certificate family (theta on (c+1)-sets + letter-local metrics) is NOT enough for all n; open for n <= 6
     (n=5 c=3: theta = 0 local certificates feasible at all tested POVMs). Missing: a collective ingredient for many
     identical light copies (product pieces add without monogamy gain). Subagent told (h=2 all-n route impossible).
     README corrected (Conjecture 6 withdrawn for n >= 7, counterexample + check_certificate_counterexample.py).
491. (4 Nov, ~05:10) PUSHED 46a0057 (Conjecture 6 withdrawn for n >= 7; counterexample script PASS; first-order
     analysis in README). Proof-search subagent finished: no proof. Useful: (i) Lemma 1 = central-spin bound re-proved;
     (ii) hybrid metrics m = I(x)M + gamma*Omega Omega^*/2 reduce (P) to a 2x2 condition per pattern (n-independent
     sizes), feasible at n=5,6 (phi=0 at n=5, margin >= 1.3e-5), infeasible from n=8; (iii) heavy family exact first
     order: min Q_c = d(1/2 + 2/N), K = 2N_up - S+S-, W = S-S+, K + W = N via [S+,S-] = 2S_z; separate bounds certify
     at most d(6-N)/(2N) -> exactly the observed threshold. Missing ingredient: collective (child-level creation)
     identity; next: three-level certificate (parents / patterns / children) using T - ||alpha||^2 = vac - <Theta,S Theta>.
     Agent files: scratchpad/agent_h2/ (NOTES.md, h2lib.py, t*.py).
492. (4 Nov, 05:10-05:40) THREE-LEVEL CERTIFICATE (scratchpad threelevel/: spin_model.py, cert3b.py, general.py).
     Exact family 2Kt = sum_S [2I + (2-2mu) Abar_H] - sum_R <(2-2mu)I - (1-2mu)J> + 2 mu sum_{S'} Pi_{S'} for every mu,
     Pi_{S'} = child (c+1)-set part of <Theta, S Theta> (creation pairing).  Certificate: letter-local m (parents),
     child metrics k_{S,u} (u hole of S) with (C) 2 mu Pi_{S'} + (+)k >= 0, pattern budgets, optional theta.
     - heavy family restricted to 'excited lights carry letter 1' (invariant, contains the minimiser; reproduces full
       minima exactly): three-level FIXES the counterexample: n=7 d=.2 -6.7e-5 -> +1.63e-2; n=8 d=.05 -4.5e-4 -> +4.1e-3;
       n=8 d=.2 -2.25e-3 -> +1.35e-2; n=9 d=.2 -3.4e-3 -> +1.15e-2; n=10 d=.05 +3.1e-3, d=.2 +9.95e-3. Optimum mu = 1/2,
       theta = 0 always (no Theorem 3 pieces!). Re-checked eigenvalues match.
     - BALANCED FORM (mu = 1/2): 2Kt = sum_S F_S^*(2I + Abar_H - sum_{t in S} beta_t^* beta_t)F_S + sum_{S'} Pi_{S'};
       pattern part is PSD (||sum |W_t><W_t||| <= Tr A_S <= 2); all difficulty in the child terms (Theta_- part).
     - BUG caught by the guard lambda_min(2Kt) >= (n+1) slack: Riesz vector in the F-convention is vec(U_t), not
       conj(vec U_t) (only matters for complex U). Fixed; heavy (real) results unaffected.
     - full model, general POVMs, fixed code: (4,3) all six POVM types EXACTLY tight: slack = lambda_min(2Kt)/(n+1)
       (W .2, heavy 8.1e-3, random 5.69e-2, near rank-one 1.025e-4, nearly unused 7.36e-4, two heavy .110);
       (5,3) W .207 (90% of bound), heavy 7.94e-3 (99%), random 8.19e-2 (80%); rest running.
493. (4 Nov, 06:30-07:30) PROPOSITION 7 PUSHED 7e7c065 (three-level certificate; exact mu-family; balanced form
     mu = 1/2: 2Kt = sum_S F*R_S F + sum_{S'} Pi_{S'}, R_S = 2I + Abar_H - T_S PSD). check_threelevel_certificate.py PASS:
     (a) identity 2.4e-16; (b) heavy family n=5..10 (mu=1/2 optimal); (c) n=5 c=3 general real POVMs free mu;
     (d) balanced (mu=1/2, theta=0) feasible at all six n=5 c=3 POVM types (slack 1.3e-3..0.17); (e) scalar splits
     k = w R_S fail at a near rank-one frame (-7.9e-2) while matrix splits work (+2.2e-2).
     - Reformulations (all exact, none gives a proof): (i) 2Kt = D + O', D_S = 2I + 2Abar_H - T_S = 4Abar_H + E_S,
       E_S = sum_t (2Abar_t (x) I - P_t) PSD, O' = alpha^*alpha - T = sum over children of the pair interference O^Q;
       balanced certificate <=> split D_S among the h children so that O^Q + (+) G >= 0 per child.
       (ii) 2Kt = 4Vac + alpha^*alpha - 2 sum_t Delta_t^{exc}, Delta_t = P_t - Abar_t (x) I has ONE positive eigenvalue
       delta_t = sqrt(det A_t) on phi_t^+ (max. entangled in U_t's Schmidt bases); rank-one copies have Delta_t = 0, so
       ALL-RANK-ONE POVMs ARE TRIVIAL (2Kt >= 4Vac + alpha^*alpha). (iii) per child string Pi = Tr(N Nbar),
       N = sum_v F(s'-v) y_v^T, negative part rank one (twisted creation). (iv) Kt = block partial transpose of the
       PSD compression (W^* (x) I)(I - F/2)^{(x)n}(W (x) I) on V (x) B (K >= 0 <=> that 2 x N operator is PPT).
     - Child-bound family: rescaled strong Theorem 3 on a child Q gives -O^Q <= (+)_v [2Abar_v + sum_{t in Q-v}
       (lambda_t/lambda_v)^2 E_t]; trivial bound -O^Q <= T^Q; average gives -O^Q <= Abar_Q. COUNTING ARGUMENT: rescaled
       Theorem 3 on children can never close h >= 2 (each E_t would be needed ~h times). So child bounds must be
       genuinely better than Theorem 3 (heavy children need only ~1/3 of E_S in the SDP solutions).
     - Structured split (b): k_{S,u} = x Abar_u + w E_S + y I (3 scalars per (S,u)) feasible at all six n=5 c=3 cases
       (slack ~ full SDP); (a) k = 3Abar_u + w E_S and (c) per-copy E_t weights fail. Fitted coefficients messy
       (non-unique). k_{S,u} ~ |x| Atilde_u + w E_S (Atilde = TrA I - A^T, twisted POVM element) in near rank-one fits.
     - n=6 general SCS run (g6_scs.py 6 4) still running at 07:30 (CLARABEL needed 52 GB -> killed).
494. (4 Nov, 07:30-07:55) Explicit split rules for the balanced certificate (scratchpad threelevel/rule_*.py):
     - Decompositions of the pattern part (real POVMs): R_S = E_S + 3 Abar_H = N_S + sum_{u in H}(Atilde_u + 2 Abar_u),
       N_S = Tr(A_S) I - T_S >= 0, Atilde_u = Tr(A_u) I - A_u (twisted element). In G-form (G = Abar_u + k):
       child condition O^Q + (+)_v G_{Q-v,v} >= 0, pattern condition sum_{u in H} G_{S,u} <= D_S = 2I + 2Abar_H - T_S.
     - Rule D (k = Atilde_u + 2Abar_u + N_S/h): works at n=5 random/heavy/W and heavy family n=5,7 (where Prop 6
       fails) but fails at near rank-one frames (-0.19) and several n=6 cases. Trace-weighted D-split
       G = (a_u/a_H) D_S + kappa (Abar_u - (a_u/a_H) Abar_H): best kappa = -0.75, worst -2.9e-2 (fails near rank-one,
       n=6 c=4 random). Matrix-weighted splits D^{1/2}(B_H^{-1/2} B_u B_H^{-1/2})D^{1/2}: worse (best = scalar).
       => no one-parameter rule; the split coefficients must depend on more than (a_u, a_H).
     - Structured family (b) k = x Abar_u/a_u + w E_S + y I with free scalars per (S,u): feasible at n=5 (6 types),
       n=6 c=3 random/near rank-one (+0.107, +0.024), heavy family n=5..10 (+0.045..+0.065, re-checked: (P) min eig
       ~ +1e-10, (C) min eig = slack). n=6 remaining cases running.
     - DUAL VIEW: balanced certificate exists <=> the child-local relaxation is >= 0: PSD child moment matrices Y_Q
       with consistent pattern marginals X_S; for rank-one marginals the relaxation lets EACH CHILD choose its own
       relative phases (a correlation matrix) for its c+1 parents. So the certificate is the sector inequality with
       phases decoupled across children; per-child worst interference nu_Q = min{sum d : diag(d) + o^Q(F) >= 0}
       (scales like #parents x |o|, not #pairs x |o|, which is why the heavy family survives).
     - Exact identity 2Kt = 4Vac + alpha^*alpha - 2 sum_t Delta_t^{exc} with Delta_t = delta_t(Phi^+ - Phi^-) - s1^2 E_02
       - s2^2 E_11 (Schmidt basis of U_t). Corollary (weighted central spin): sector >= 0 if 4 lambda_min(A_{H(S)}) >=
       sum_{t in S} sqrt(det A_t) + max_{t in S} sqrt(det A_t) for all c-sets S (covers near rank-one POVMs with round
       hole sets; modest, not pushed).
     - Heavy-child symmetric-sector computation: Pi_Q(sym) = (d/N)(N-1)^2 sum_z |h_z(0)|^2 + l^* Abar_0 l
       + 2(N-1) sqrt(d/N) Re[conj(<omega_0,h>) l(0)]: the dangerous (0,v) cross term couples the light parent only to
       the symmetric combination of the heavy parents; the light parent's hole-0 vacuum (~3 Abar_0 of budget) absorbs
       it; light-light pairs give +(N-1)(N-2)(d/N)|h|^2 in that sector.
     - Proof subagent launched 07:40 on the case "exactly one rank-two copy, all others rank one" (agent_k1/, cap 75 min).
495. (4 Nov, 08:00-08:20) PUSHED b86291e (Prop 8: 2Kt = 4Vac + alpha^*alpha - 2 sum Delta_t, single positive eigenvalue
     sqrt det A_t; central spin => sector >= 0 if 4 lam_min(A_H) >= sum sqrt det + max sqrt det) and 41db3ff (Prop 9 from
     proof subagent agent_k1, verified: one rank-two copy <=> (L) Tr_V(2+M)^{-1} <= 1/2 + (2+4K)^{-1}; proved when A_0 has
     eigenvalue 1 (heavy family included) by the hard-core commutator; near-parallel extension). Missing: (L) for
     non-parallel y (rank-two light Gram). Structured split (b) feasible at all n=6 c=3 POVMs (+7.6e-4 .. +0.33) and
     n=6 c=4 random (+3.9e-2); repo check check_structured_split.py running. Tangent class n=4 (adv.py): 16 descents all
     end at m = 0 with every U_s rank one (thin planes).
496. (4 Nov, 08:10-08:20) PUSHED 79c9d85 (three-number split evidence + check_structured_split.py: n=5 six types,
     n=6 c=3 six types, heavy n=5..10, all re-checked; closed-form trace split fails -8.0e-2 at n=6 c=4) and 53971f8
     (wording: at n=6 c=4 the (b) family returned slack -2.6e-2 at a near rank-one frame with SCS -> "under test").
     Settling run c4_nearr1.py (full balanced with SCS; (b) with CLARABEL needs ~18 GB, run alone).
     Tangent class (range in e + H_1) chain form, derived: q = sum_c [K_c^U(F_c) + ||<a|F_c||^2]
     - sqrt2 Re sum_c <alpha F_{c+1}, <a|F_c>, K^U = single-excitation sector form with total Abar_U = I - abar abar^*;
     AM-GM on the cross terms cancels the alpha term exactly (so the coupling needs structure). n=4 descents: min 0
     only at all-rank-one (thin) planes. Subagent resumed 08:12 on (L) for non-parallel light directions (60 min cap).
497. (4 Nov, ~08:25) GENERALISED ELIMINATION of one rank-two copy (scratchpad elim/check_gr.py; algebra = Theorem A
     of agent_k1 with the rest's Delta terms kept). Copy 0 rank two, WLOG U_0 = diag(s1,s2); rescale the frame by
     Abar_0^{-1/2}: rest blocks U_t' = U_t A_0^{-1/2} (NOT normalised; total Abar'_tot = Abar_0^{-1} - I). With
     2Kt'_k = 2 Abar'_tot + 2Vac' - 2T' + a'^*a' the rest's sector forms (careful: GeneralModel's K assumes the gauge;
     add 2(Abar'_tot - I) (x) I), and alpha' the rest's annihilation:
         sector c of n copies >= 0  <=>  Tr_V (2 + 2Kt'_{c-1})^{-1} <= (I + alpha'(4 + 2Kt'_c)^{-1} alpha'^*)^{-1}
     on scalar functions of the rest's (c-1)-strings (needs 2Kt'_c > -4, e.g. by induction). For a rank-one rest this is
     exactly (L). Numerics: 12/12 random POVMs (n = 4, 5, all rank-two copies) give positive margins on both sides;
     a direct congruence check (string bookkeeping) is still to be written before any publication. Possible use: an
     induction / continued-fraction structure over copies.
498. (4 Nov, 08:40-09:05) Two proof subagents allowed at all times (user, 08:40). Results verified and pushed:
     - 1349d12/5096103/96c9e1a?/e43a90d: Prop 9 (d) (agent_k1 round 2): one rank-two copy, every N, all light directions,
       sector h >= 0 if 1/s1^2 + 1/s2^2 <= 2 + 8/h^2 (g(x) = x/(2+x), N = Lam(x)I + C^Gamma, chord bound, C^Gamma <= I(x)W,
       ||W|| <= h TrLam); reduction to qubit lemma (Q_h) [CORRECTED 09:10: (Q_s) false for s >= 2.82 (certified); h = 2 open].
     - 68486f0 tangent-class (agent_tangent4): Prop 4 chain form, Prop 5 vacuum elimination, THEOREM 6 (range and
       co-range in T_e: q_n >= 2^{1-n} sum_{s!=t}||Y_st||^2, every n, sharp; own direct-partial-trace check), Cor 7
       (n = 4 without coupled adjacent sectors). 9a9dcf6: top pair = Lagrange sector on n+1 copies with extra copy
       -sqrt2 a|1>; Theorem 3 misses by ||<a|P||^2; leftover condition false.
     - n=6 c=4 three-number split: random +3.9e-2, two nearly unused +1.1e-3, two heavy +0.24 (re-checked); near
       rank-one -2.6e-2 (SCS, unconfirmed; full balanced SCS run still going).
     Running: agent_k1 round 3 on (Q_2); new agent_pair on "A_0 + A_1 has eigenvalue 1" (heavy pair + parallel bath).
499. (4 Nov, ~09:10) CORRECTION pushed 4a9028c: the abstract qubit lemma (Q_s) of Prop 9 (d)'s remark is FALSE for every
     s >= 2.82 (agent_k1 round 3; certified 60-digit instances at s = 3 [||C|| = 2.82 TrLam], 3.6, 4, 6, 8, 9, 10, dim
     H = 3; re-run by me: all CERTIFIED). The earlier "no violation for s <= 8" came from adversarial searches that
     drifted to the trivial point. (Q_2): no violation in ~3000 searches (dim H <= 12), smallest margin ~3e-4. Physical
     data satisfy extra structure (P1) N >= 2Xi, C <= c Xi^Gamma, Xi <= Lam (x) I (Xi = X'^d) violated by all
     counterexamples. Coverage of h = 2 physical samples by Theorem C + Prop 9 (d) + well-conditioned regime ~79%.

500. (2026-11-04 09:50) Pushed 07610cc. Proposition 10: A_0 + A_1 with eigenvalue 1 => q_n >= 0, any co-range, every n
     (two-copy Schmidt-rank-2 anchors, exact sympy check of -3 <= T_{phi_u} <= I; verified by me). Lemma 11 + Conjecture 12
     (relative anchor, one vector sum_t w_t|1_t>; proved for two nonzero weights). Next: verify agent_pair's Lemma D
     (bath reduction) and Theorem B (balanced triple) before pushing; agent_relR attacks Conjecture 12.

501. (2026-11-04 10:20) Pushed 069ca01: Lemma 13 (bath reduction), Proposition 14 (balanced triple, exact), Lemma 11'
     (tangent planes). Observation: (R_inf) on a group = tangent compression for that group, so Conjecture 12 for all n
     implies the tangent conditions for full-support vectors. agent_h2hole (h = 2, one rank-two copy): not proved;
     reduced to Conjecture H (bottom eigenvalue of the (L') defect >= its free-boson value mu(Lambda)); free-boson model
     proved; swap identity N = Lam (x) I + (I (x) b)(SWAP (x) I)(I (x) b)^*; files scratchpad/agent_h2hole.

502. (2026-11-04 10:10) Relative anchors beyond single excitations (numerics, scratchpad/relR/relRk.py, relU1.py,
     cross.py). SAME-SECTOR compressions of (M - R_p)^Gamma are PSD in every test: p in H_k (k = 2, 3; n = 3, 4; random
     complex p, Powell-adversarial at n = 3, k = 2), and p in the sectors of the letter-2 charge (n = 2, 3). If true in
     general ("Conjecture S": any local U(1) charge, any sector K, p in K, rows K, any column sector), EP holds for every
     plane inside one charge sector of a local U(1). CROSS-SECTOR compressions FAIL: p in H_1, rows H_2, columns H_1:
     -9.7e-3 (random p), -1.0e-2 (W); p = Dicke-2 in H_2, rows H_1, columns H_2: -1.0e-2. So planes spanned by charge
     eigenvectors of DIFFERENT charges (fixed points of filter flows, e.g. span{x_2, y_1}) are not covered by relative
     anchors; they and an ORB-type descent principle would be the remaining pieces of a full proof along this route.

503. (2026-11-04 10:20) CORRECTION to 502: "Conjecture S" (same-sector relative anchors for every local U(1)) is FALSE
     as stated. Failures (scratchpad/relR/relU1diag.py, random complex p): rows AND columns both in a full qubit
     subspace -- diagonal charge, n = 4, rows H_4, columns H_4: -5.1e-3; letter-2 charge, rows K_0 = {0,1}^n, columns K_0:
     -2.9e-3 (n = 3), -9.7e-3 (n = 4). There EP holds anyway (d = 2 is PPT at a = -1/2), but the anchor-type sufficient
     condition fails (the d = 2 analogue of W-states not being anchors). Every other (row sector, column sector) pair
     tested passes, including all of H_1 (Conjecture 12), H_2, H_3 at n = 4 except (H_4, H_4). So the relative-anchor
     route is not a universal principle; keep the claims to H_1 (Conjecture 12) and tangent planes.

504. (2026-11-04 17:05) After the 11:00 RAM crash (see memory feedback-memory-safety; now 1 subagent, watchdog at 6 GB):
     PUSHED f59d5a8 Theorem 16 (Conjecture 12 for supports <= 3 copies, exact over Q(a,b,c)) + Cor 17. agent_ldl (2 rounds,
     scratchpad/agent_ldl/NOTES.md): for EVERY k, (R_inf)_{k-1} letter-1 block PSD (Theorem T: eliminate vacuum-row Q,
     two radicals, AM-GM on crossed pairs), type II blocks PD (T2), type I block with T = all copies PD (U0), and
     vac (x) J^- |1..1> in ker (R_inf)_{k-2} (K2); open: type I blocks with 1 <= |T| <= k-1 (k >= 5) and all
     2 <= j <= k-2 (soft directions, gaps down to 1.5e-3). Re-checked numerically by me (k = 3, 4, 5: T, T2, U0, K2).
     My part (R_inf)_0 every k: closed form (scratchpad/relR/RINF0_NOTES.md, rinf0.py), letter-2 blocks PROVED,
     letter-1 block <=> (C0) with worst ratio exactly 4/9 at x -> (1/2, 1/2, 0, ...) (proof open). Running: agent_eq
     (equal weights, every k, S_k symmetry), pdet_k3 (pseudo-determinant factorisations), four-copy blocks (guarded).

505. (2026-11-04 17:20) PUSHED 672aef3: Proposition 10 (a) for every two-copy vector (any Schmidt rank) via my exact
     flint certificate on |00> + b|11> + c|22> (-3 <= T <= I on the open quadrant, kernel exactly phi-bar (x) C^9,
     sanity variant fails). Float: lambda_min(T) between -1.05 and -0.44 for diagonal/random two-copy vectors, -11/9 for
     |10> + |01>. Open question (big): are generic vectors universal anchors for every n? Notes: yes at n = 3, 4 (gap
     ~0.045), W fails; matrix-free test scratchpad/anchor5/anchor_mf.py reproduces n = 3, 4 values; n = 5 running. Even if
     yes, the bad set is OPEN (a neighbourhood of W-type vectors), so planes inside it form an open set around the
     single-excitation planes; a full proof would need quantitative control there.

506. (2026-11-04 17:40) Universal-anchor survey at n = 4 (scratchpad/anchor5/survey4.py; min eig of Y_p off its kernel):
     ANCHORS: Haar random +0.045, random in H_2 (letters 1,2) +0.035, GHZ3 +0.047, random permutation-symmetric
     +0.035, product + 0.2 noise +0.006, W + 0.3 noise +0.004.  BAD: W -0.0149 (any local rotation), random single
     excitation -0.014, W + 0.1 noise -0.012, Dicke-2 -0.091, Dicke-3 -0.0149 (= W after 0<->1), random vector on the
     qubit subspace {0,1}^4 -0.0136.  Tangent e + 0.5 W: 0 (borderline).
     PICTURE: the bad set is an open neighbourhood of LOCALLY-QUBIT vectors (local reduced rank <= 2 at every copy);
     vectors with full local rank far from them are anchors.  Anchor-free planes are planes all of whose vectors are
     (near) locally qubit.  At a thick copy t (plane's local support 3-dim) this means the pencil of 3 x N
     matricisations has rank <= 2 everywhere: by Kronecker theory a left minimal index of degree 1 or 2 -- degree 1 is
     the single-excitation structure.  POSSIBLE ARCHITECTURE for the full problem: (i) quantitative anchors away from
     the locally-qubit set; (ii) classify exactly-anchor-free thick planes via Kronecker/compression spaces and treat
     each type with relative anchors (single-excitation/tangent = Conjecture 12); (iii) perturbation control in the
     open neighbourhood. All three open; (ii) is the most concrete next step.

507. (2026-11-04 18:35) PUSHED 3a9a5a2 (relative-anchors/: Lemmas 1,B,N,G; T, T2, U0, K2 all k; equal weights E1 all k,
     E2 all k, all conditions k <= 14) and f6d6cd2 (Theorem B0: (R_inf)_0 for every k and all weights; (C0) by regime
     analysis + interval arithmetic). DEAD ROUTE: splitting a copy (weight w -> two copies w/sqrt2, isometry
     |1> -> (|10>+|01>)/sqrt2) does not compress: Y_G - W^* Y_G' W is indefinite (lambda_min -0.14 .. -0.60 at k = 2, 3;
     PSD only at k = 3, j = 0), so equal weights do not transfer to general weights this way (scratchpad/relR/split_test.py).
     General weights, middle conditions 1 <= j <= k-2 remain the core of Layer 1.

508. (2026-11-04 18:57) PUSHED 4ce075b. Source: a pasted external review of the repo (user paste, no comment); every
     claim re-verified by me before use (exact Fractions n = 3..7, numerics, hand re-derivation of the counts).
     - relative-anchors: Theorem K ((R_inf)_k, every k, all weights, kernel exactly p (x) H_k, gap min{11/48,
       (1 - max s/|s|)/2}; P = diag(N) - vv^T/a, C = PL, F = B - L^T P L diagonally dominant >= 11/16); Proposition M
       ((R_inf)_{-1} = 2^{-k}/(1 + gamma/2)); Theorem T constant 5/36 -> 5/24 (sharp for that form); exact reduction of
       the type I blocks of (R_inf)_{k-1}: K = 1/2 I - 1/2 w_T w_T^T (x) E^{-1}, K^{-1} = 2I + 2 w_T w_T^T (x) E_0^{-1}
       -> remaining matrix of size u(k-1)+m+1 (positivity open).
     - support notes Section 5: Prop 7 (no anchor on/near the W-plane, every n >= 3: Gram on (a_n, b_n) =
       c_n (n-1)(n-2)[[0,-1],[-1,2(n+1)]]; anchor-free planes = nonempty OPEN set), Prop 8 (single excitation is an
       anchor iff support <= 2 copies; witness a(w), lambda_min <= -4c_n pi/(4(n-1)+pi)), planes in H_1 contain an anchor
       iff max lambda_max(A_i + A_j) = 1 (= exactly the Prop 10 planes), Cor 9 (q_n >= (mu_n - 2 eta)|C|^2 near the
       W-plane, mu_n = min{2^{1-n}, 1/(2n)}).
     agent_eq finished: equal weights, all of (R_inf) exact for k <= 38; every k except ONE piece (sym case I forms,
     (u-i,i) part, corner q0 >= 2, t >= 6, i >= 2, tau >= 2; first 4 of 7 pivots positive). My re-run (verifyEq2) going.

509. (2026-11-04 19:15) General-weight middle conditions, structure of the soft modes (scratchpad/induct/soft.py,
     jsplit.py, concav.py). As one weight eps = w_kappa -> 0, the eigenvalues ~ c eps^2 (c ~ 0.15-0.26) of (R_inf)_j sit
     EXACTLY on the extra kernel vectors of the subgroup G' = G \ kappa: the K2 vector vac (x) J'^- |1_{G'}> (level
     j = |G'| - 2, also with copy kappa excited at level |G'| - 1) and the Theorem T vectors u' (x) J'^- |1_{G'}>, u' perp p'
     (level |G'| - 1). In general the soft directions are vac (x) J^- chi (chi in H_{j+2}) and their G1 analogues: on
     phi = J^- chi the G0 form is exactly 4 <chi, (C - C E_{j+2}^{-1} C) chi> = 4 <J^- chi, (2 + J^- C^{-1} J^+)^{-1} J^- chi>,
     small when the holes of chi are light copies (C|y> = 2 s(holes)). DEAD: (i) S (J^- image) / ker J^+ split does
     not decouple (cross terms ~0.2); (ii) midpoint concavity of the rescaled Ytil(s) (fixed kernel basis) fails in s,
     w, log s, 1/s; (iii) naive Schur complement onto "copy kappa empty" vs the (k-1)-copy block (kernels misaligned).
     Constant-kernel homotopy idea (PSD at equal weights + no extra kernel on the open orthant => PSD everywhere) is
     valid but needs a nonvanishing proof of the pseudo-determinant (large irreducible factors at k = 3).

510. (2026-11-04 ~19:50) Second (longer) review paste from the user; every new claim re-verified by me:
     - Theorem B0 ALGEBRAIC: L <= (2 + 2 gamma) S <= (12/25)(2+gamma)^2 S via E - D = G (weighted variance), T <= G
       (Cauchy-Schwarz + |a+b|^2 <= 2|a|^2+2|b|^2), exact SOS identity (exact Fractions at 40 points; complex follows since
       the forms have real coefficients; double-precision "failures" were cancellation, 50-digit residual 1e-35);
       letter-2: a gamma_r <= 2G' + 1/2 (termwise identity -y(e-y)(1+e-y)/(e(1-y)(1+e-2y))). B0 now for k >= 3 with kernel
       exactly p (x) H_0 (k = 2 degenerate: delta_12 = 0; covered by Theorem 16). Prop M needs k >= 2.
     - PROPOSITION T2' (new for us): EVERY type II block of EVERY (R_inf)_j, all weights, PD: the row u = |2@t> is a product
       anchor => compression of M to span{u,p} (x) cols PSD (Theorem 1) => Schur complement = Y restricted to row u >= 0;
       strict bound (4/9)4^{-k} min{x_t, 1-x_t} (numerically >= 9x the bound, k = 2..5).
     - Anchors: tensor criterion (a_(1) a_(2) <= 1); two-pair anchor-free planes b (x) E (x) 0^{n-4} (beta_n = (5/98)2^{4-n},
       margin 2^{1-n}); STRICT anchors p_n from g_2, g_3 with gap 2^{-n}/216 (my own flint certificates m = 2, 3: nullity 9,
       27, full rank of B + 215/216 A, component sizes match), open anchor balls, margin g 2^{-n-1} through a strict anchor.
     Equal weights E3 + k <= 38 re-run from repo copies: all PASS. agent_typeI: u = 1 type I blocks of (R_inf)_{k-1}
     reduced to Conjecture D (block dominance 1/4, numerically 0.24997); u >= 2 open. agent_corner launched (E3 corner).

511. (2026-11-04 ~20:10) Third review paste (user). Re-derived/verified and PUSHED d2f5309: support notes Prop 13
     (n >= 51: planes all of whose vectors have one-copy marginals I/3 yet NO universal anchor, lambda_min <=
     -1087/198144; Pauli-twirl flag encoding, y-block invariance, resolvent bound 512 eps, trace duality 961) and
     Theorem 14 (EP_k <=> endpoint on rank-two operators with range in the balanced encoded space E_{k,r} on k + 4r
     copies, all even r; forward: even-repetition flag compression separable (sigma_r = 2^-r Omega + sum_{a!=b}|ab><ab|,
     cube-root phase twirl); converse: exact identity q_N(C') = (1/9)[q_k(C) + 2^{-3r/2} sum q_k(U_ab C)], checked by
     direct partial traces at N = 9, 10). CONSEQUENCE: anchors alone cannot give every n; our 506 "anchor architecture"
     (bad set = nbhd of locally-qubit vectors) is FALSE for large n -- dead route. Not integrated: the paste's
     positive-margin result for balanced planes (conditional on Tomar's 3-copy theorem + an unchecked coverage argument).
     agent_corner: claims PROOF of the last equal-weight piece (det Q7 = 8 tau^3 i^2 (i+q0+t+1)^2 q0 t^3 P/A, P with
     all 212820 coefficients positive after the box shift; Q7 > 0 at one point; inertia constant on the connected box)
     => Conjecture 12 at equal weights for EVERY |G|. My from-scratch re-run in scratchpad/verifyCorner (running).
     Conjecture D (u = 1 type I blocks of (R_inf)_{k-1}): sqrt(s)-weighted block dominance ratio <= 0.29 numerically,
     ||G_tt'|| S/sqrt(s_t s_t') <= 0.278; closed forms (scratchpad/condD/gstruct.py); agent_condD launched to prove it.

512. (2026-11-04 20:10) VERIFIED (from-scratch re-run in scratchpad/verifyCorner: 15 node determinants recomputed,
     interpolation, both shift checks, structure lemma, det at 69 + 6 points, split, k <= 24 corner forms; all PASS)
     agent_corner's Proposition C: the (u-i,i) part of the generic sym case I forms is PD on the whole family
     F = {q0>=2, t>=4, i>=2, tau>=1} (det Q7 = 8 tau^3 i^2 (i+q0+t+1)^2 q0 t^3 P/A, P 80573 terms, all 212820 shifted
     coefficients positive; Q7 > 0 at (2,4,2,1); inertia constant on the connected real box). => THEOREM E3 complete,
     ALL group conditions at equal weights for EVERY k, CONJECTURE 12 AT EQUAL WEIGHTS FOR EVERY |G|. Repo: README
     edited (Prop C, E3, corollary for every finite G), code/corner/ (scripts + run_all.sh; nodes/core.pkl gitignored);
     repo-copy run_all.sh running for logs, then push. Lesson: one determinant + coefficient signs + connectedness +
     one PD point beat pivot elimination (fifth pivot never finished). Candidate reuse: k = 4 general-weight blocks.

513. (2026-11-04 20:30) PUSHED 2d499fd (Proposition C; Conjecture 12 at equal weights for every |G|). k = 4 general
     weights by determinants: reduced-block determinants (rescaled basis) have degree ~68 (j = 1, 18 x 18) and ~80
     (j = 2, 21 x 21) in EACH squared weight (numerator ~ denominator), so a full 3-variable interpolation needs
     ~3e5-6e5 exact evaluations per block: shelved (pivot runners still going). DEAD: dropping the antisymmetric part of
     the crossed B-term (to lift E^{-1} into a local matrix) -- that part is > 0 on the known kernel p (x) H_j.

514. (2026-11-04 20:45) Type I blocks of (R_inf)_{k-1} with u >= 2 (scratchpad/typeIu2/explore.py): after eliminating
     P_{t,h} (t in T) and the forced kernel, the smallest eigenvalue (down to 1.5e-6 at k = 5, m = 1) always sits in the
     U-block (P_{r,h}, r, h in U, and Q): the lifts of Theorem T's second radical a (x) J_U^- |1_U> (a perp w_U), exact
     kernel at s_T = 0. Weighted block dominance (T-blocks weight sqrt(s_t), U-block weight optimised) fails by a factor
     >= 9. So u >= 2 needs the soft modes split off exactly (approximate-kernel / deflation argument), as for the middle
     conditions; u = 1 has no U-block soft modes (agent_condD). n = 5 anchors pushed (ced400d).

515. (2026-11-04 20:50) STOPPED the two k = 4 general-weight pivot runners (exact_group_sq.py j = 2 shards 0, 1):
     no output after 4+ hours (symbolic LDL blow-up); k = 4 general weights stays open by that route (determinants
     too: degrees ~68-84 per variable). agent_condD done: PROPOSITION U1 (type I blocks of (R_inf)_{k-1} with u = 1,
     every k, all weights) -- rescale zeta by sqrt(1 + sigma/S_T), weighted block Gershgorin (d_t = sqrt s_t, H = 2/5),
     (A) ||G_tt'||_F <= (2/5) sqrt(s_t s_t')/S_T, (B) lambda_min(G_tt) > (2/5)(1 - s_t/S_T) by exact Bernstein
     certificates; my fresh re-run (scratchpad/verifyU1) in progress. agent_u2 launched on u >= 2.

516. (2026-11-04 21:15) VERIFIED Proposition U1 (my from-scratch re-run, scratchpad/verifyU1: all 10 checks PASS, polys
     regenerated): type I blocks of (R_inf)_{k-1} with |U| = 1 are >= 0 with kernel exactly p (x) f_0, every k, all
     weights. Repo folder relative-anchors/code/typeI_u1 (run_all.sh regenerates gstruct.pkl/polys; repo run in
     progress, then push). PUSHED fbeff7a: support notes Section 6 (fourth review paste, verified at small n): wedge
     zeros Prop 15, Theorem 16 (GHZ/generic local-qubit neighbourhoods, m(L) <= 2 sigma(L) for EVERY plane), Prop 17
     (projector-core zeros: Hessian <=> EP_k), Prop 18 (Kronecker data blind to anchors); n = 5 'rand' samples were REAL
     Gaussian (wording fixed). User asked "this finishes layer 1?" -> NO: general-weight middle conditions (core) and
     type I u >= 2 (agent_u2 running) remain; Layer 2 untouched.

517. (2026-11-04 21:20) agent_u2 (type I blocks of (R_inf)_{k-1}, u >= 2), NOT proved, exact reduction + numerics
     (scratchpad/agent_u2/NOTES.md): closed form of every type I block (exact vs lemmab k = 3, 4, 5); (S1) the
     P_{t,h} block is I - w_T w_T^T (x) E_T^{-1}; (S2) X_U, Q couple to X_T only through xi = X_T^T w_T; (S3) after
     eliminating X_T the U-block is EXACTLY that of a system with ONE virtual T-copy of weight sqrt(s_T) ("T-copies
     merge"); remaining Schur complement G on (R_t, Z_{t,h}) pairwise (checked exactly u = 2, 3, m = 4). Block ok <=>
     (C_u) [virtual one-copy U-block PD; numerically >= (1/2) s_T/|s|] and G > 0 [weighted Gershgorin with the u = 1
     rescaling; numerically the SAME constants as u = 1: sup 5/18, inf 3/4, ratio 0.293, u = 2..5, m = 1..4].
     Open: (C_u) all u; (A_u), (B_u) for u >= 2 (no closed form uniform in u). Not published (no theorem yet).

518. (2026-11-04 21:30) agent_mid (letter-1 block of (R_inf)_{k-2}, general weights), NOT proved; verified re-run
     (scratchpad/verifyMid, PASS): Lemma R1 (vacuum row eliminated exactly: 4<Psi,Y Psi> = F(X) + 2|phi_perp - c/2|^2),
     Lemma J (commutation), Lemma W (E^{-1} via one k x k Cauchy-type M), Lemma BJ, Proposition S (exact Rayleigh form of
     the soft modes Psi(a,h) = sum_r a_r e_r (x) J^-|h>, a_h = 0, a perp w), COROLLARY S (proved): gap <=
     min_h s_h/(2(|s| - s_h)), so every proof must be exact to first order in the smallest weight. Numerics k = 4..7:
     gap/bound in [0.37, 1], F >= 0.45 on R; face s_h -> 0: kappa_i in [0.90, 0.97]; the (k-2)x(k-2) face matrix K_h > 0
     is a NECESSARY open condition.

519. (2026-11-04 22:40) Fifth review paste (no user words): verified everything new myself (scratchpad/paste5, all
     PASS): (i) dilation without flattening q_{k+r}(P) = 2q_k(C) + 2^{-r} q_k(D0 +- D1), P = lambda*Pi, rate
     q_k >= -8*2^{-(N-k)} from projector positivity at N (sharper than our Prop 4: k + r copies, not 2k + r);
     (ii) doubly balanced encoding E_r C F_r^* (column code shifted by 1): q = (1/9)[q_k(C) + 2^{-3r} sum q_k(C U_nu)];
     (iii) anchor obstructions persist under encoding; (iv) 27-branch code H_r: EP_all <=> q_N(Pi) >= 0 on BALANCED
     rank-two projectors; (v) weight-enumerator LP (MacWilliams + shadow + B >= A, A1 = B1 = 0): balanced projectors
     q_n > 0 for n <= 8 (exact dual certificates), LP optimum NEGATIVE at n = 9 (relaxation only). Also own remark: EP_all
     <=> q_n(aa*, bb*) >= -sqrt(q_n(aa*) q_n(bb*)) for all vectors a, b (PSD rank two). PUSHED 75f4b17 (support notes
     Prop 4', Thm 14', Remark, Thm 14'', Section 7 Prop 19, code/global_reductions; relative-anchors Section 3e with
     agent_mid's results + code/middle_k2). User left: "keep working to try and actually solve this NPT problem".
     agent_u3 launched (type I u >= 2: (C_u) + (A_u)/(B_u), cap 2.5 h).

520. (2026-11-04 22:30) Layer-2 exploration after "keep going for proving the whole NPT thing" (scratchpad/uniform):
     (a) t-UNIFORM codes + two-replica enumerator LP (exact rational simplex, exact_lp.py): least t with positive LP
         optimum t*(n) = 1 (n<=8), 2 (9), 3 (10-16), 4 (17-18), 5 (19-23), 6 (24-27), 7 (28-32), 8 (33): t* ~ n/4.3,
         LINEAR. Flag encodings with Pauli twirls give only t = O(N/10) (core counts double; error suppression needs
         L ~ 4.8 r flags). => enumerator LP + uniformity cannot close the problem. DEAD.
     (b) Three-replica SDP (U(3)^{x3} twirl, copy-symmetrised Schur-Weyl blocks X_j, Lambda^3 L = 0, global moments,
         A_j >= 0 needed explicitly (PPT-type, not implied by the U(x)U twirl)): equals the LP for n <= 8 except n=7
         (0.252 vs 0.232); clarabel fails at n=9 (scaling). Little gain. Not pursued.
     (c) Wu-Zou arXiv:2608.02647 (31 Jul 2026): three-copy endpoint for every PSD rank-two C and every normal C, ALL
         local dims, via Thm 1.1 (||Tr_K X||^2 + ||Tr_L X||^2 <= ||X||_1^2 + |Tr X|^2) + Lemma 5.1 (||X_A||_1^2 -
         ||X_A||_2^2 <= sqrt(e_A(u) e_A(v))). With the dilation Prop 4' (k -> k+r, any parity): EP_all <=> PSD
         rank-two positivity at all ODD n. Their proof = positive combination of cut inequalities
         z_{AuK} + z_{AuL} - z_A <= sqrt(e_A e'_A). For n = 5, 7 NO such certificate (LP infeasible, cut_lp.py), even
         adding grouped three-copy theorems for all 25 tripartitions of [5] (group_lp.py). Reason (proof): the
         target Z >= -sqrt(Qh Qh') is tight at every product pair with u_i perp v_i exactly on an odd set D; a cut
         with |K| >= 2 or |L| >= 2, or a grouped r-block inequality with a block of size >= 2, is slack at some odd
         D; the remaining cuts (|K| = |L| = 1) only touch levels n-1, n-2. => fewer-block certificates are DEAD for
         odd n >= 5; a proof must resolve every copy at once.

521. (2026-11-04 23:25) agent_u3 done, VERIFIED (fresh copy scratchpad/verifyU3 + repo run, ALL PASS): THEOREM C --
     for every k, T != empty, u = |U| >= 1 and all weights, the principal block of the type I block of (R_inf)_{k-1} on
     P_{r,h} (r,h in U) and Q is PD (depends on T only via sigma = s_T). Proof: Lemma R (S1/S2), splitting
     X = X' + a w^T + w c^T (every coupling a multiple of sigma), Theorem T crossed-pair bound on X' (5/12, 3/2 - rho),
     entrywise minimisation -> sigma Phi1(a,c), Phi1 > 0 via a-block >= (1-t)I, signed Gershgorin on c-block
     (pi_hk <= 0 by (III)), Schur test tau = 4/5, moment identities -> three parameters, Bernstein certificates of
     (I),(II),(III). => type I blocks u >= 2 <=> G > 0 (letter-2 Schur complement), OPEN for u >= 2.
     PUSHED 90533f7 (relative-anchors README Theorem C; code/typeI_u2 with combined notes Part A (agent_u2) + Part B).
     agent_u4 launched on G > 0 (brief scratchpad/topk/G_BRIEF.md; route: relax trace-free X' in the whole block).
     Next queued: agent_face (scratchpad/topk/FACE_BRIEF.md) on the middle-condition face matrix K_h.

522. (2026-11-04 23:10) agent_u4 done, VERIFIED (fresh copy verifyU4 + repo run, ALL PASS): THEOREM U2 -- for every
     k >= 3, every type I block of (R_inf)_{k-1} with |U| = 2 is PSD with kernel exactly span{p (x) f_h}, all
     weights. Proof: (S4') pairwise structure of G by hand for every u, m (gauge w_T^T X_T = 0; X'_T elimination gives
     -1/4 sum|l_t|^2 + |sum w_t l_t|^2/(4 sigma)); closed forms for u = 2 from symbolic elimination at m = 3 (valid
     for all m; exact match m = 1..5, 115 blocks); weighted block Gershgorin (U1 frame, H = 2/5): (B_2) via det > 0
     (two blow-up charts) + one point + constant inertia, (A_2) Frobenius polynomial on [0,1]^4; controls H = 1/4,
     4/5 fail. PUSHED 17574e7 (README Theorem U2, code/typeI_G_u2). Open in (R_inf)_{k-1}: |U| >= 3.
     agent_u5 launched: G > 0 for u >= 3 uniformly (merged-copy comparison; brief topk/G3_BRIEF.md).

523. (2026-11-05 00:30) agent_u5 done, VERIFIED (fresh copy scratchpad/verifyU5, 31 steps ALL PASS; repo files
     byte-identical): THEOREM U3_1 -- k = 4, |T| = 1, |U| = 3, all weights: G > 0, so (R_inf)_3 at k = 4 is complete
     and (R_inf)_{k-1} holds for every k <= 4. Proof: z-coordinates (x_rh = X/(w_r w_h), z_h = zeta/(w_t w_h)) make
     every entry rational in s = w^2; exact elimination over Q(s0..s3) (Theorem C block PD => valid at every point);
     den = 8 f7 f17 (s0+S)^2 e4^2 all-positive; leading minors = den-factor powers x cores of degree 34..56 (<= 23 374
     terms) with ONLY POSITIVE coefficients => Sylvester. Second proof: G_z symmetric Z-matrix + G_z v > 0 for
     v = (4 s_t (s_t+S), 3(2 s_t+S) x3) (M-matrix). Same minor certificate for (u,m) = (1,1),(2,1),(1,2),(2,2),(1,3).
     Conjecture P (all (u,m): leading minors subtraction-free) would give all of (R_inf)_{k-1}; Conjecture M (m = 1,
     Z-pattern + same v, numerically u <= 8) would give every type I block with |T| = 1. Merged-copy comparison is NOT
     one-sided (indefinite difference, even at equal U-weights). (4,1), (3,2) eliminations did not finish.
     PUSHED 401d96b (relative-anchors README Theorem U3_1 + remarks; code/typeI_G_u3; top README row).
     agent_k4 launched: (R_inf)_1 and (R_inf)_2 at k = 4, all weights (brief scratchpad/topk/K4_BRIEF.md) -> would
     give Conjecture 12 for supports of <= 4 copies (extends Theorem 16).

524. (2026-11-05 01:45) agent_k4 done, VERIFIED (fresh copy scratchpad/verifyK4, LONG=1, 13 steps ALL PASS incl. both
     10-min certificates): THEOREM A4 -- (R_inf)_1 at k = 4 for all weights (kernel exactly p (x) H_1); THEOREM B4 --
     (R_inf)_2 at k = 4 on every block except the orbit j = 2, |T| = 1 (incl. the letter-1 block of Sec 3e = goal
     K2+ at k = 4). Certificate: rescaled ylib basis (entries in Q(s), homogeneous -> s0 = 1), gauge deletion (one
     coordinate per known kernel vector), Bareiss leading minors over Z[s1,s2,s3] with den-factor stripping: EVERY
     core has only positive coefficients (natural order). Controls: (1+1/1000)B fails every block (exact witnesses).
     OBSERVATION (me, ordK4): j=1,T={0} all leading minors subtraction-free in 8 orders (rev, vacfirst, col, 5 random);
     j=2,T={0,1} in 2 random orders -> probably ALL principal minors subtraction-free (hidden positive structure).
     PUSHED ae8b908 (relative-anchors README Sec 3f + code/middle_k4 + logs/other_orders). Open at k = 4: only the
     orbit j = 2, T = {t} (size 21 -> 18): my run scratchpad/openK4 `bareiss_cert.py 2 0 nat` in progress (step 12/17
     at 1123 s, all cores positive so far, ~1 GB). agent_pos launched (POS_BRIEF.md): structural reason for the
     subtraction-free minors, uniform in k (Cauchy-Binet / positive Gram decomposition, LP search).
     Literature (00:50): anonymous 3-copy all-rank-2 qutrit candidate (Zenodo 23134454, 4 Oct) + Liu-Qiao d=4;
     4 copies at the endpoint unclaimed except our Hermitian theorem.

525. (2026-11-05 02:20) OPEN ORBIT CERTIFIED (my run scratchpad/openK4, `bareiss_cert.py 2 0 nat`, 3865 s, < 1.1 GB):
     j = 2, T = {t} gauge-fixed 18x18, all 18 leading-minor cores positive coefficients (up to deg 119, 112 777 terms);
     certified formula = direct minors at 4 rational points (7-cert check_minors_points PASS); control (1+1/1000)B fails.
     => THEOREM B4 complete, THEOREM 4: all of (R_inf) at k = 4, all weights => COROLLARY 4: Conjecture 12 for every
     single excitation supported on <= 4 copies (every sector when the A_t of some 4 copies sum to eigenvalue 1;
     every tangent plane with <= 4-copy single excitation, any co-range, every n). Computer-assisted, unrefereed.
     PUSHED 1f16c26 (relative-anchors Sec 3f Theorem 4 + Corollary 4; middle_k4 NOTES/run_all/logs; single-excitation
     README Theorem 16 remark; top README; FOUR_COPY_THEOREMS cites the Oct three-copy candidates [A3], [LQ]).
     Watchdog killed agent_pos's inv_test.py at 6.1 GB (01:57). Next: Conjecture 12 for k = 5 needs 4-parameter blocks
     (too big for Bareiss) -> structure (agent_pos) or Conjecture M/P.

526. (2026-11-05 03:20) agent_pos done, VERIFIED (fresh copy scratchpad/verifyPos, LONG=1, 40 steps ALL PASS, no guard
     kills): EXACT: every principal minor of every (R_inf)_j torus block (all j, type II incl.) is subtraction-free at
     k = 2 (46) and k = 3 (916); k = 4: small blocks all, j=1 T={0} all 1023, every row group (447), 504 random.
     PROVED: Lemma 1 (SF-P closed under principal submatrices, Schur complements, inversion, SF diagonal scaling;
     Cauchy-Binet for fixed-vector sums); Proposition R (every k, j: vacuum and letter-1 row groups = Schur complements
     of explicit 0/1-vector matrices with monomial/linear weights); Lemmas 2-3 (no fixed-vector representation of whole
     blocks, any monomial rescaling: 1/12 k=2, 6/20 k=3, 5/7 k=4; obstructed pairs inside row groups or crossed,
     never same column). CONJECTURE SF (all principal minors SF, every k) => (R_inf) every k => Conjecture 12 for every
     single excitation; Conjecture S (Schur complement of fixed-vector matrix) open; natural whole-block lift obstructed.
     PUSHED 5948b95 (relative-anchors Sec 3g + code/positivity with prep step rebuilding blocks_sym_k4.pkl).
     LIT 02:35: Tomar v4 (28 Oct): 3 copies all d >= 3; 4 copies only alpha >= -4979/10000 (qutrits) -> 4-replica
     relaxations not exact at 4-copy endpoint; our general 4-copy attempt not feasible (14 128-dim source space).
     agent_m running: Conjecture M (m = 1, all u).

527. (2026-11-05 04:55) agent_m done, VERIFIED (fresh copy scratchpad/verifyM, 22 steps ALL PASS, no guard kills,
     about 15 min): THEOREM EU (equal U-weights) and THEOREM TL (U-weights with at most two values): Conjecture M,
     i.e. (Z) G_z symmetric Z-matrix and (D) G_z v > 0, for m = 1, EVERY u, all such weights, every sigma. Hence every
     type I block of (R_inf)_{k-1} with |T| = 1 and at most two distinct U-weights is PSD with kernel exactly
     span{p (x) f_h}, every k. Method: gauge x_t = 0 makes the eliminated block the (C_u) block of Theorem C, so
     G = diag(2, I) - B^T C^{-1} B; S_{u1} x S_{u2} reduction (invariant: 3/7 unknowns; standard: 5); sums split by
     levels and r = r' / r != r', symbolic in u1, u2; one-signed coefficients after u_i = u_i0 + x_i (up to 248 724
     terms); validated vs direct elimination at 36 + 51 points; second implementation agrees. Also: limit u -> inf at
     equal weights PD (0.4221 at sigma = 0.004); exact checks 280 points u <= 10 (min margin 3e-12, smallest-weight
     row, sigma << S); three levels uniformly in u3 at 12 points; controls. NO closed form in moments for general
     weights (pair functions 1/((2+g)^2 - 4 rho_r^2 rho_h^2)). Open: general weights u >= 4 ((4,1) at k = 5).
     PUSHED 4f85c77 (relative-anchors/code/typeI_G_m1 + README Theorems EU, TL; top README).
     Tested and killed: Perron-Frobenius route (A_S^{-1} B_S not sign-consistent even at k = 2).
     Next agent: agent_r1, (R_inf)_1 for every k (two-particle problem; generalise Theorem B0): |T| = 2 blocks 3x3,
     |T| = 1 blocks 3k - 1 (kernel 1), letter-1 block (3k^2 - k)/2 (kernel k). Observed: E_c in hole language is the
     hyperbolic Richardson-Gaudin (p + ip) Hamiltonian 1/2|s| + sum s_t n_t + 1/2 (sum w_t h_t^+)(sum w_t h_t).

528. (2026-11-05 08:15) agent_r1 done, VERIFIED: fresh copy scratchpad/verifyR1 (original scripts: every step PASS,
     cert_t3j2 stopped by me for the rename) and scratchpad/verifyR1b (renamed scripts: 13 steps ALL PASS,
     cert_t3j2 3013 s, no guard kills); my own closed-form check against ylib (myverify_r1/indep_t2t3.py: 11 blocks
     |T| = 2 at k = 3..6 and 8 blocks |T| = 3 at k = 4..6, invariant under positive rescaling; perturbed formulas fail).
     THEOREM D1: every type I block of (R_inf)_1 with |T| = 2 is PD, every k >= 3, all weights. THEOREM D2: every type I
     block of (R_inf)_2 with |T| = 3 is PD, every k >= 4. (Called T2/T3 in the agent run; renamed, clash with Prop T2.)
     Method: Sherman-Morrison closed forms; the other copies enter only via F_i = sum_u x_u/(c_i - 2 x_u), values of one
     Stieltjes function; keep F_3 (resp. F_T) exact, Z = F/e in (Z0, Z1]; Jensen gives the upper bound and the chord
     the lower bound for the others; f concave in each entry (D1) or jointly concave via the matrix-fractional function
     (D2), so vertices (8, resp. 8 + 64) suffice; exact Bernstein-in-lambda certificates with nonnegative polynomial
     coefficients in homogeneous (alpha, beta, e) resp. (a1, a2, a3, e). With T2-prime and U0: every letter-1-free
     block of (R_inf)_1 and (R_inf)_2 is PD for every k.
     Reductions (agent): |T| = 1 block: inverse-free 2k x 2k form (Lemma T1.3), Prop T1.2 (R-Q block PD + S_P
     Laplacian => PSD, exact kernel); CONJECTURE L proved k = 3, 4 (symbolic), exact at 120 vectors k <= 10, k = 5
     symbolic did not finish. Letter-1 block: vacuum elimination + inverse-free form (Lemma L1.1); CONJECTURE L1
     (sequential column-group Laplacians) exact at 32 vectors k <= 7. So (R_inf)_1 every k <=> L + L1.
     PUSHED 2e709b7 (relative-anchors/code/middle_j1, README Sec 3h, top README).
     Heuristic for |T| = j + 1 blocks at large j (small a_i): Gamma_T A^2/c -> 2, so f = O(1/j): an all-j version of
     D1/D2 must be exact at leading order; vertex count 2^((j+1)(j+2)/2) makes the certificate route infeasible for j >= 3.
     Next agent: agent_L (launched 07:25): Conjecture L / the |T| = 1 blocks of (R_inf)_1 for every k; partial targets:
     equal U-weights every k, two levels, k = 5 certificate. Brief scratchpad/topk/L_BRIEF.md.

529. (2026-11-05 08:50) MY SIDE LINE (scratchpad/myverify_dj), all letter-1-free blocks of every (R_inf)_j (|T| = j + 1):
     - CLOSED FORM for every j, k (derived by hand from Lemma B, units 2^{k-j}): states X_i = (2@t_i, 2 on T - t_i),
       X_0 = (vac, 2 on T); M_ii = 2; M_ij = c_ij = (1 + G_i)(1 + G_j)/(2 + G_i + G_j + Phi(a_i + a_j)) with
       G_i = a_i/(2 - 2a_i - x_S), x_S = x_T - a_i - a_j; M_i0 = -A_i = -2(1 + g_i)/(2 + g_i + Phi(a_i)),
       g_i = a_i/(2 - a_i - x_T); M_00 = 2/(1 + Phi(0)/2); Phi(d) = sum_{u in U} x_u/(t_u + d), t_u = 2 - 2x_u - x_T
       in [x_T, 2 - x_T). Exact match with ylib for j = 1..5, k <= 6 (16 blocks; dj_closed.py).
     - M-MATRIX ROUTE: eliminate the vacuum: F = C - (Gamma_T/2) a a^T. Numerically (20000 configs, |T| <= 11):
       F_ij < 0 and F 1 > 0 always (strictly diagonally dominant Z-matrix => PD). Would give EVERY letter-1-free
       block of EVERY (R_inf)_j PD for every k (with T2-prime), containing U0, D1, D2.
     - Reduction: (i) pair sign F_ij < 0 (4 values Phi(0), Phi(a), Phi(b), Phi(a+b)); (ii) row sums via the termwise
       bound sum_j phi(a_j) <= (x_T - a_i) sup_a phi(a)/a (phi/a not monotone; sup bound holds numerically, margin
       3e-4 at the corner a_i -> 1).
     - Independent-interval single-vertex relaxation FAILS for both (decorrelation, cert_dj.py, vertex_scan.py).
       Joint Stieltjes relaxation for (i) (Phi decreasing, convex, log-convex: PQ <= T0 R; support: R >= T0 x_T/(x_T+a+b);
       worst (P, Q) at the two ends of the arc PQ = T0 R inside the chord box) holds on grids: D/(ab) >= 0.93
       (relax_grid.py). Linear part alone negative; not monotone in U-weights. (ii) needs finer joint control (the
       relaxation lets P, Q small with R large; Caratheodory gives <= 5 atoms). Candidate target for a later agent.

530. (2026-11-05 09:00) agent_L done, VERIFIED (fresh copy scratchpad/verifyL, 19 steps ALL PASS, no guard kills;
     my own end-to-end check myverify_L/indep_2L.py with ylib at 18 fresh two-level blocks, k = 4..7, extreme weights:
     kernel + gauge-fixed PD all True). LEMMA P (by hand, every k, all weights): the P-states of the |T| = 1 block of
     (R_inf)_1 form the Laplacian Pi, Pi diag(1/N) B = B, so block ~ diag(Pi, Phi), Phi = C - B^T diag(1/N) B (size
     2k - 1); block PSD with exact kernel iff Phi > 0. THEOREM EQ (equal U-weights) and THEOREM 2L (U-weights with at
     most two values, any sizes, any sigma): the |T| = 1 blocks of (R_inf)_1 are PSD with kernel exactly p (x) |2@t>,
     every k. Method: S_u / S_u1 x S_u2 reductions (invariant 3x3 / 5x5, standard 2x2), symbolic in u_i = 2 + x_i (u_1 = 1
     separately), leading minors with one-signed irreducible factors (largest 96 946 terms). k = 5 all weights and
     three levels: NOT completed (memory, segfaults). Numerics: equal U-weights are NOT the worst case (gap 0.07 vs 0.6
     at concentrated U-weights; 1e-6 in limits sigma -> 0 or |s|). PUSHED 039128e (relative-anchors/code/middle_j1_t1,
     README Sec 3h, top README).
     Next agent: agent_dj (launched 08:52): every letter-1-free block of every (R_inf)_j (M-matrix route, brief
     scratchpad/topk/DJ_BRIEF.md). Candidate after that: the letter-1 block of (R_inf)_1 at two weight levels (would give
     (R_inf)_1 for every k at <= 2 weight levels, with EQ/2L, D1, T2-prime).

531. (2026-11-05 09:45) agent_dj done (40 min), VERIFIED: fresh copy scratchpad/verifyDJ (7 steps ALL PASS), my own
     reimplementation of both certificates from the notes (myverify_dj2/my_cert.py: SAME polynomials, 357 055 terms all
     >= 0; 7 092 terms, one negative coefficient at p q e^10 s1^2 s2^2, AM-GM repair), the U-empty numerators (6, 20
     terms) and an exact end-to-end check with my own closed form at 60 configurations (|T| <= 12, |U| <= 15); final
     rerun of the published folder (9 steps incl. my two scripts) ALL PASS. THEOREM DJ: for every j >= 1, k >= j + 1,
     all weights, every type I block of (R_inf)_j with |T| = j + 1 (no letter 1) is PD; with T2-prime: EVERY
     LETTER-1-FREE BLOCK OF EVERY (R_inf)_j IS PD, every k (contains U0, D1, D2). Method: vacuum elimination; (i)
     F_il < 0 and (ii) a_l F_ii + (x_T - a_i) F_il > 0 (sums to strict diagonal dominance); constants written as
     integrals against mu = sum_u x_u delta_{t_u} (mass e), so (i) is a quadratic and (ii) a quartic form in mu with
     explicit symmetric kernels; kernels positive pointwise (t = x_T + 2es/(1+s) resp. t = x_T + s) => holds for EVERY
     positive measure. PUSHED 2d8497f (relative-anchors/code/no_letter1, README Sec 3h, top README).
     KEY IDEA for later: "measure-kernel" method = write U-dependence as multilinear forms in a positive measure and
     certify kernels pointwise; works when the other copies enter through ONE measure (single sums). For blocks with a
     letter 1 they enter through pair/triple functions (two-point measures?) - could try a measure on PAIRS of copies.

532. (2026-11-05 10:50) agent_sos done, VERIFIED (fresh copy scratchpad/verifySOS, 7 steps ALL PASS; my own exact check of
     the Prop Q identity at 12 random points |U| <= 10 and of the RP polynomial, myverify_sos/indep_q.py). PARTIAL:
     PROPOSITION Q (every k, all weights): P-Q sub-block of the |T| = 1 block of (R_inf)_1 PSD with exact kernel,
     X22 >= c Pi, c = (2 + 2g' + g'^2)/(2 + g')^2 >= 1/2; = (C0) of Theorem B0 with the copy t as a PHANTOM copy (in the
     constraint and the norm, not in the pair terms), B0 identity + two more term families. PROPOSITION RP: R-P sub-block
     PSD exact kernel (bounds + one-variable polynomial). LEMMA K: P-states couple to (R, Q) only through rho + K q.
     CONJECTURE TC (renamed from the agent's "Conjecture P", clash): with P_t deleted the block is a sum of PD terms on
     at most two copies; exact rational certificates at 25 points k <= 10, controls. Open: R-Q sub-block (tight as
     sigma -> 1), the block itself, explicit TC terms (entries contain inverses over all copies; the inverse-free
     congruence mixes copies and leaves the cone). PUSHED 7e15257 (relative-anchors/code/middle_j1_t1_sub, README 3h).
     Next agent: agent_l1 = letter-1 block of (R_inf)_1 at two weight levels, every k (would complete (R_inf)_1 at <= 2
     weight values with EQ/2L, DJ, T2-prime). Brief scratchpad/topk/L1_BRIEF.md.

533. (2026-11-05 11:40) agent_l1 done (43 min), VERIFIED (fresh copy scratchpad/verifyL1, 49 steps ALL PASS; my own
     end-to-end check with ylib at 24 fresh two-level blocks k = 4..7, myverify_sos/indep_2v.py; coverage of all (u1, u2)
     with k >= 4 checked by hand from the regime table). THEOREM 2V: the letter-1 block of (R_inf)_1 is PSD with kernel
     exactly span{p (x) |1@c>} for every k >= 4 when the weights take <= 2 values. Method: closed forms (Lemmas B, G,
     Woodbury), S_u1 x S_u2 isotypic parts (inv 6+3, std 5+2, two 1+1, anti 1, mix 2+1) via pattern sums symbolic in
     sizes (offsets 3, 4) and weight ratio, vacuum elimination, gauge on diagonal states P_cc, 22 leading-minor regimes
     (largest 7 100 terms, all positive). COROLLARY: (R_inf)_1 COMPLETE for every k >= 4 at <= 2 weight values (with EQ,
     2L, D1, T2-prime): FIRST MIDDLE CONDITION FOR EVERY k BEYOND EQUAL WEIGHTS. PUSHED cd3f386 (code/middle_j1_l1).
     Next: agent_r2 = (R_inf)_2 at two weight values (|T| = 2, |T| = 1, letter-1 blocks; |T| = 3 is DJ).

534. (2026-11-05 14:20) agent_r2 done, PARTIAL, VERIFIED (cleaned runner merging run_all + run_extra, the two unfinished
     regimes moved to attempts.sh; fresh copy scratchpad/verifyR2: 84 steps ALL PASS, 1538 s; my own second check
     crosscheck.py: (A) family 1, my own P_t-gauge Schur complement from the ylib block projected = certified symbolic
     Phi forms EXACTLY at 7 configs k = 7, 8, q from 1/900 to 40; (B) family 2, union of certified part spectra (irrep
     dims as multiplicities, level-1 parts via S1 with factor q^2) = spectrum of the ylib block at 5 configs k = 7, 8;
     (C) exact kernels + gauge-fixed PD at the same 12 blocks). PROVED: LEMMA P2 (|T| = 2 block of (R_inf)_2 congruent
     to diag(Pi, Phi), size 3k - 4); THEOREM F1a (|T| = 2, U-weights equal, t/tau free, every k >= 4); THEOREM F2a
     (|T| = 1, U-weights equal, t free, every k >= 4); THEOREMS F1b/F2b (two weight values, every k >= 5 except: F1 t,tau
     different weights AND both U-levels > 12 (k >= 28); F2 both U-levels > 12 (k >= 27): those two regimes passed 7/8
     and 7/9 minors and were stopped). So at two values every block of (R_inf)_2 except the letter-1 block holds for
     k <= 26. Letter-1 block of (R_inf)_2 OPEN (not attempted symbolically). Largest minor 63 948 terms. PUSHED 905617c
     (relative-anchors/code/middle_j2). Copy-elimination recursion idea (S - lam M_{k-1} >= 0) tested numerically:
     difference full rank, fails when the eliminated copy is heavy -> dropped. Next agent: agent_r3 = letter-1 block of
     (R_inf)_2 at two values, fixed k first (univariate q certificates), then symbolic sizes (brief topk/R3_BRIEF.md).

535. (2026-11-05 16:25) agent_r3 done, VERIFIED, PUSHED eacacf6 (relative-anchors/code/middle_j2_l1). THEOREM L: for
     5 <= k <= 10 and weights with <= 2 distinct values the letter-1 block of (R_inf)_2 (states (1@r, 1@X), X a pair;
     (vac, 1@T), T a triple) is PSD with kernel exactly span{p (x) |1@X>}. Proof: Lemma A (closed forms in the rescaled
     frame via Ehat_m = D_w^-1 E_m D_w^-1), Lemma V (vacuum block = 2 What3^{-1} by Lemma G + Woodbury, so the Schur
     complement needs no inverse), Lemma Y (Young symmetrizers of S_u0 x S_u1 at FIXED sizes; gauge = invariant
     complement W spanned by P_{r,X} (r not in X) and P_{a,X} - P_{b,X}), certificates: 27 size pairs, 808 leading
     minors, every numerator/denominator in q with nonnegative coefficients (Sturm never needed). COROLLARY L: with F1b,
     F2b, D2, T2' all of (R_inf)_2 at two values for 5 <= k <= 10 (k = 4 is B4, kernel has the extra vac (x) J^-|1111>;
     the helper wrongly wrote "same for 4 <= k <= 10", corrected). Verification: fresh rerun 44 steps ALL PASS (2219 s),
     27 saved forms byte-identical; my crosscheck.py (only j1lib/ylib/r2lib): exact PD certificates by congruence
     Z A_int Z^T + strict diagonal dominance in integers (negative controls refuse singular / perturbed / B-scaled
     blocks), end to end at fresh points for all 27 pairs up to k = 10 (n = 570), ylib at 5 non-square q, saved forms
     PD at 31 q in [1e-8, 1e8]: ALL PASS (1160 s). Every k (symbolic sizes) OPEN; for 11 <= k <= 26 only the letter-1
     block of (R_inf)_2 is missing at two values. Next: agent_k5 (running since 15:43): all of (R_inf) at k = 5, two
     values (open there: (R_inf)_3 letter-1 + |T| = 1, 2, 3; (R_inf)_4 |T| = 2). Queued: marked copy (topk/E1S_BRIEF.md;
     numerics k <= 6 all j clean).

536. (2026-11-05 18:30) agent_k5 done, VERIFIED. THEOREMS 5_2 and 6_2: all of (R_inf) at k = 5 and k = 6 for weights
     with <= 2 distinct values; COROLLARIES 5_2/6_2: Conjecture 12 for every single excitation supported on <= 6 copies
     whose nonzero weights take <= 2 values (Lemma 13 + (R2) remark + Corollary 4 for smaller supports), and the
     endpoint on the corresponding tangent planes (Lemmas 13', 11'), every n. NOT the sector consequence "A_t sum has
     eigenvalue 1" (that needs uncontrolled weights). Method: per configuration (copies of T, U per level) certificates
     in q: k = 5 52 configs (L3, T31, T32, T33, T42) direct leading minors; k = 6 76 configs (11 families; four largest
     j4m1, j4m0, j3m1, j3m0 via Young symmetrizers on invariant complement W = annihilator of column-group indicators
     and vacuum indicator); all minors nonneg coefficients. Verification: fresh rerun 247 steps ALL PASS (1840 s),
     128 pickles byte-identical; my crosscheck.py (only j1lib; own torus grouping by letter-2 counts per copy; own
     known kernels incl. K2 and Theorem T vectors; gauge = RREF pivots; exact PD by congruence+diag dominance): every
     torus block of EVERY (R_inf)_j at 12 random two-value points k = 5 (84/84) and 24 at k = 6 (192/192), kernel dims
     = |H_j| (+1 at k-2, +k-1 at k-1); saved blocks 128/128 PSD w/ exact kernel at 31 q in [1e-8, 1e8]. ALL PASS.
     Commit ee1fab3 (code/middle_k56 + READMEs incl. single-excitation-range open cases) LOCAL: GitHub push rejected
     "fatal error in commit_refs_rules" (status page all operational; also with 36 files) -> background retries; the
     per-step logs (~560 files) still to commit after it goes through. Next: agent_e1s (marked copy, every j; launched
     18:27). Queued: CS_BRIEF (Conjecture S at k = 3, non-monomial rescalings); k = 7 two values (probe: feasible).
     -> 18:26 PUSHED: ee1fab3 (results + READMEs) went through on the first background retry (GitHub-side transient
     "fatal error in commit_refs_rules"); 2e7f158 = the ~557 per-step logs of middle_k56.

537. (2026-11-05 20:40) agent_e1s (marked copy, weights (sigma,1,...,1)) done, VERIFIED, PUSHED d2877b2
     (relative-anchors/code/marked_copy, README Section 4b). THEOREM MK: letter-1 block of every (R_inf)_j >= 0 with
     kernel exactly K_j for 2 <= k <= 32, all sigma > 0 (3 909 reduced forms, S_{k-1} twisted invariants, <= 16 orbit
     sums per irrep index, Lemma E 2x2 energy, Newton window <= 5 Johnson nodes; pivots nonneg coeffs in sigma).
     THEOREM MB: same for every k when j <= 8 or j >= k - 8 (110 band families symbolic in one size + sigma).
     THEOREM MI: i = 0 part every k, j. COROLLARY M2: all of (R_inf)_2 for every k >= 5 when all weights but one are
     equal (MK/MB + F1a/F2a (odd copy in T) or F1b/F2b (excluded configs need >12 copies of each weight) + D_2 + T2').
     Careful: k = 4 kernel of (R_inf)_2 has the K2 vector (B4) -> M2 stated for k >= 5. Verification: fresh rerun
     ALL PASS (1628 s), all 5 pickles byte-identical; MY checks (myverify_e1s/run_check.sh, ALL PASS 286 s): own fast
     Lemma B builder (Gram of E^-1, flint) = J1.matrix entry by entry k = 4,5,6; end to end exact (pd_cert) k = 7, 8, 9
     every j (128 blocks), kernel count exact; mlib reduced forms = projections of my block onto explicit twisted
     vectors k = 7, 8, 9 every j, i (20 392 entries; perturbed B detected); famlib family forms = mlib numeric at
     sizes up to 40 (k ~ 66) for all 155 nonempty families (1 192 points). Open: k >= 33, 9 <= j <= k-9, i >= 1; type I
     blocks with a letter 1 at marked weights (k >= 7/8). No new Conjecture 12 case from this alone.
     k = 7 two values: 148 certificates ALL PASS (cert_sym, all nonneg coeffs, 4 955 minors); coverage, sym, 130 neg
     certs, neg_points PASS; builders_k7 FAILED = script bug (part (c) weight lists of length 6 -> KeyError at k = 7),
     fixed (7th weight) -> rerun pending; end2end running; then my crosscheck A 7 24 + C 16. k = 8 probe: j4m0 (0,4)
     616 states passes in 174 s (nonneg coeffs) -> k = 8 two values feasible (26 families, 266 configs).
     agent_mb launched 20:06 (marked copy middle band k >= 33; stage 2 type I at marked copy).

538. (2026-11-05 21:00) k = 8 two-value run: first attempt FAILED at every j3m0 certificate = MY BUG (patched
     k5lib.matvec assumed rational entries; cert_sym passes Q(q) entries) -> stopped by PID, type guard added
     (_rational), smoke test PASS, restarted 20:53 (bzjox8h1x). FastJ1 (scratchpad/fastj1: grouped-E^{-1} Lemma B
     builder, = J1.matrix on every torus group k <= 6 incl. bscale, ~50x faster) and fastpd (recursive flint Schur
     complements = sequential LDL incl. first bad pivot) used by all k = 8 checks. k = 7: certificates/coverage/sym/
     neg PASS; builders rerun (fixed lists) + my crosscheck A 7 24 running; end2end (J1, pure-Python LDL) slow ->
     parallel fast end2end in work_k7fast. Pushed faf33cf: OBSTRUCTIONS.md "generic vectors are anchors at N <= 4"
     corrected (open non-anchor sets for every N >= 3), flagged by the user's pasted external review (which also
     lists many full-problem reductions/obstructions: real balanced odd projectors suffice; Gamma_n subexponential
     would suffice; quartic/sextic SOS fail; enumerator LP and three-replica relaxations fail; P_a map route open).
     User: finish k = 8, then pivot to generalization (uniform in k). Next helper after agent_mb: topk/R2V_BRIEF.md
     ((R_inf)_2 at two values every k via symbolic-size reduction + determinant/inertia certificates).

539. (2026-11-05 22:40) GENERALIZATION PIVOT (user: "work on the next step to make this generalized"). State:
     - agent_mb (marked copy middle band) DONE: Lemma S (irrep split U=A+B0, W=B0+B1, S=iA-(n+1)B0+(m-n)B1; S spans
       the (u-i-1,i,1) part), better gauge (delete U_{1,y0}), Theorems N1-N4 = families [q0>=4,t>=4,i=b] b=1..4,
       Corollary P4 = every k, j on parts i<=4 (README name: Theorem MS), Theorem M' = every j for 33<=k<=40 (MK -> k<=40).
       Open: k>=41, 9<=j<=k-9, i>=5. Frozen frozen_mb; fresh rerun verifyMB: run_all ALL PASS, pickles identical;
       extras running. MY checks: famcheck mid (two-size families vs mlib at far members, PASS), mbcheck (40 members
       41<=k<=60, exact rank n-2 + PD complement, PASS); run_check.sh (17 steps) ALL PASS. Integration ready:
       topk/integrate_MB.sh + edit_mb_readmes.py (marked_copy/middle/, README 4b MS/MK<=40, top README).
     - k = 7: ALL checks pass (certs, coverage, sym, builders rerun 444/148/72/36, 130 neg certs, neg_points, fast end2end
       740 points, crosscheck A 24 points/216 conditions); slow end2end + slow saved-block step stopped (documented);
       saved-block step rerun fast (work_k7fast/run_saved_fast.sh, 16 q) RUNNING. Then topk/integrate_K7.sh +
       edit_k7_readmes.py + msg_K7.txt (NOTES topk/k7_NOTES.md final).
     - k = 8: run_k8 (bzjox8h1x) 50 certs PASS; j4m0 (0,0) killed by 2.5 GB guard (S_8 symmetrizers; one-level =
       equal weights, covered by E1) -> rerun with work_k8/guard_big.sh (5.2 GB) BEFORE coverage_k8 runs, when memory
       allows; j5m0 (0,0) may need the same.
     - F1b/F2b excluded regimes (both U-levels > 12): work_r2b/qfirst_f2.py = vacuum-first Schur complement
       (R_QQ = 2 G_Q R_W^-1 G_Q identically, R_W PD certified) on (Pg, R) 11x11, leading minors 1-7 PASS (minor 7 deg 145,
       73k terms); minors 8-11 running (6 h guard). Family 1 (cert_t2.py 2+ 2+ part=inv tw=0,1) queued after it.
     - agent_r2v RUNNING (topk/R2V_BRIEF.md: letter-1 block of (R_inf)_2 at two values, level sizes symbolic).
     - Next helper: topk/TOPG_BRIEF.md (G > 0 of Theorem C for every u, all weights -> all of (R_inf)_{k-1}).
     - Dead idea: q-coefficient matrices of den*Y_gf are NOT all PSD (deletion gauge), explore_coeffpsd.py.

540. (2026-11-05 23:45) PUSHED four results (werner-npt-research):
     - 3f0debc marked copy middle band: Theorem MS (letter-1 blocks on S_{k-1} parts with irrep index i <= 4, every
       k, j, sigma) and MK -> k <= 40 (verifyMB run_all + extra/extra3/extra4 ALL PASS; run_check ALL PASS).
     - 3d18c7b Theorem L13 (letter-1 block of (R_inf)_2 at two values, smaller level b <= 13, every k; Corollary L13:
       all of (R_inf)_2 at two values for 5 <= k <= 26 and for every k when the smaller level <= 12). verifyR2V ALL
       PASS (31 steps); my r2check k = 11..14 PASS (seeds 78, 85, 92, 99).
     - 9e60ff1 Theorem 7_2 / Corollary 7_2 (k = 7 two values). Saved-block check redone: crosscheck.py C now uses
       flint polynomial evaluation + pd_cert (exact LDL fallback in 5 of 4588 cases), all 31 q values, 673 s; the old
       fastpd-only run was ~20 min/block (huge rationals in Schur complements) and was stopped.
     - 19bead3 Theorem EM (agent_topg, VERIFIED: verifyTOPG ALL PASS; proof read: Lemma W weighted Gershgorin, Schur
       split invariant/standard, 5 sign certificates in (a,b,r,s,x)); my emcheck.py (every torus group of
       (R_inf)_{k-1} from Lemma B at 24 weight vectors equal on U, k = 5..8) PASS. Corollary EM: type I blocks of
       (R_inf)_{k-1} with equal U-weights, every k, every T-weights. Open: general U-weights (Frobenius constant grows
       with u; spectral ~5/18).
     Running: agent_mi (topk/MI_BRIEF.md: marked copy, parts i >= 5 -> letter-1 blocks for every k); work_l2sym
     (letter-1 block of (R_inf)_2 with BOTH level sizes symbolic, regime (14+,14+), cert.py in (q, x0, x1): 12 of 16
     families PASS in seconds; mix (7 pivots), inv (7), std0, std1 (9) running); qfirst_f2 minor 8 of 11, then f1;
     k = 8 run (~70 of 266 configs). Next for me: EM at two U-weight levels (would complete (R_inf)_{k-1} at two
     weight values for every k, and the marked-copy (R_inf)_{k-1}).

541. (2026-11-06 00:30) PUSHED aa3aaef: Theorem L40 (regimes (b+x, b), 14 <= b <= 40, all 16 parts pass, ~1 min each;
     forms/coverage k <= 81/neg_ext PASS) + F1b/F2b fixed-size regimes 13 <= m <= 40 (84 certs, coverage k <= 100) =>
     Corollary L40: all of (R_inf)_2 at two values for 5 <= k <= 81 and every k with smaller level <= 40.
     Uniform (both levels symbolic) in progress, scratchpad work_l2sym: regime (14+,14+): 14/16 parts PASS (incl.
     mix 7 pivots 1198 s, inv 7 pivots 702 s); std0, std1 (9 pivots, ~25k-term pivots, 0.5 GB) running unguarded by
     time (pidguard.sh 2.5 GB). F2 uniform (work_r2b/qfirst_f2.py, (3+,3+), 11x11): minors 1-8 PASS (minor 8 134 642
     terms) then killed by 2.5 GB guard in minor 9 -> needs ~5 GB rerun (stage=pivots added; same cost). F1 uniform
     (cert_t2.py 2+ 2+ part=inv tw=0,1) running. Dead: Jacobi diagonal dominance of the std0 tail (row sums 1.003-1.09).
     Agent queue: agent_mi (running) -> topk/EM2_BRIEF.md (G > 0 at two U-levels) / topk/ST2_BRIEF.md (marked copy
     type I blocks with a letter 1, fixed k first).

542. (2026-11-06 01:30) PUSHED 2a28e68: Theorem F1b for every k (family 1 open regime tw=(0,1), (2+,2+): inv 8 minors,
     minor 8 108 720 terms, 37-55 min; std0/std1 3x3; rerun via middle_j2/run_open.sh ALL PASS; coverage F1OPEN=1: no
     configuration outside). agent_mi DONE (frozen_mi; rerun verifyMI running): Theorems G3 (three-row generic, i >= 5),
     E (11 edge families, i symbolic), N5, N6, M'' (41 <= k <= 55 fixed k, cheap: ~0.25 s/form) => MF': marked-copy
     letter-1 blocks for k <= 55 and every k except two-row parts i >= 7, q0, t >= 4 (generic two-row in 4 variables
     blew up: pivot 5 73k terms at 256 s). agent_st2 launched (topk/ST2_BRIEF.md). Both-symbolic L: std0 PASS (9
     pivots, 6383 s, max 47 775 terms); 15/16 parts; std1 at pivot 8. integrate_linf.sh + edit_linf.py + msg_LINF.txt
     ready (dry-run OK). F2 uniform still needs > 2.5 GB (machine: ~6 GB available, 49 GB committed; other apps).

543. (2026-11-06 01:55) PUSHED ba29e64: THEOREM L-INFINITY: letter-1 block of (R_inf)_2 at two weight values for EVERY k
     (regime (14+,14+) both sizes symbolic: all 16 families PASS; std0 9 pivots 6383 s, std1 9 pivots 7819 s, max 47 775
     terms; inv 7 pivots (run twice: 701.7 s and 533.3 s); mix 1198 s; forms check 432 comparisons; coverage k <= 120).
     NOTE: TaskStop on the lane wrappers did NOT stop the inner run_both.sh loops; the lanes completed normally under
     guard.sh (2.5 GB). Corollary L-infinity: all of (R_inf)_2 at two values for every k except the F2b configuration
     (T = {t}, both U-levels > 40, k >= 83). Uniform F2 (qfirst_f2 stage=pivots, 5.2 GB cap, 30 h) RUNNING (bj3y5zu10).

544. (2026-11-06 02:40) PUSHED 2f1a4d7: marked copy Theorem MP (every isotypic part except two-row i >= 7, q0, t >= 4,
     every k) + MK to k <= 55 (agent_mi; verifyMI rerun ALL PASS, outcomes identical up to timings; my mfcheck.py: 240
     members 56 <= k <= 100 incl. open family as check, PASS). Files: marked_copy/middle/NOTES_MI.md, run_all_mi.sh,
     run_extra_mi.sh; marked_copy/run_check_mi.sh. Open marked copy: generic two-row family (4 vars) for k >= 56;
     type I blocks with a letter 1 (agent_st2 running); (R_inf)_{k-1} with odd copy in U, m >= 2, u >= 3 (EM2 brief).

545. (2026-11-06 05:00) PUSHED 2fbb8a3: THEOREM I1 + COROLLARY I2: Conjecture 12 for every single excitation on at most
     29 copies whose nonzero weights are all equal but one (marked copy: type I blocks with a letter 1 of (R_inf)_j,
     3 <= j <= k-1, 4 <= k <= 29, reduced by S_T' x S_U' to <= 13+3 / 22+6 twisted vectors, 76 736 forms certified
     in sigma). Fresh rerun verifyST2 (run_all, run_extra, run_check2, run_extra2) ALL PASS; second check markall.py
     (every torus group of every (R_inf)_j from Lemma B at k = 8, 9 two sigmas each, k = 10 j = 3,8,9) 5/5 PASS.
     Files: relative-anchors/code/marked_copy/typeI/, marked_copy/markall.py, run_markall.sh, fastj1.py.
     NEW ROUTE for the generic two-row letter-1 family (4 vars): DETERMINANT + INERTIA (Proposition C). At fixed (t, i)
     the det of the gauge-fixed 10x10 form over Q(q0, s) takes ~6 s and its numerator after q0 = 4 + x has ALL
     coefficients positive (slices (4,7), (5,7), (4,20), (30,7), (30,40)); det numerator = (q0-1) q0^4 (q0+13)^4 s^7
     F(q0, s), F 1078 terms deg (43, 45). Plan: D* (multiple of det denominator, assignment rule over factored entry
     denominators), rigorous degree bounds (assignment), grid of (t, i) slices, exact interpolation, coefficient
     signs, PD at one point. Work in scratchpad work_g2 (g2lib.py; segfault in dstar() to debug).

546. (2026-11-06 05:55) agent_em2 DONE (frozen_em2; fresh rerun verifyEM2 running; my check run_markall2.sh: whole
     (R_inf)_{k-1} at two values k = 10..13 running): Theorem M1 (odd copy in U, G > 0, exact S_m split, Sylvester) =>
     Corollary M1: (R_inf)_{k-1} completely at weights all equal but one, EVERY k. Theorem TV (two values, Lemma W with
     H = 1/2, 129 certificates) for min(u1, u2) <= 16 => Corollary TV: (R_inf)_{k-1} at two values for k <= 35 and every k
     with one value on <= 16 copies. Open there: third pivot of (B_inv) for u1, u2 >= 17 (elimination > 2.5 GB; at fixed u1
     11 910 terms) -> next agent: topk/EM3_BRIEF.md (interpolation in u1, determinant route).
     Determinant route running: G2 (two-row generic letter-1 family, 10 197 slices, 8 workers, ~1 100 done, columns pass)
     and F2 (inv (3+,3+), 230 slices, 3 workers). qfirst_f2 elimination KILLED (superseded, at pivot 9 of 11 after 4 h).
     k8: neg certs running; fix_k8.sh ready (coverage rerun: race with the 5.2 GB rerun; builders: killed 04:55 by the
     agent's cleanup-by-name). coverage.py (work_fext) fixed: F2OPEN=1 now really checks the both-large cases
     (110 896 cases k <= 120 covered; without it 1 482 outside).

547. (2026-11-06 07:55) PUSHED 07cd647: Theorems M1 + TV (relative-anchors/code/typeI_G_tv): Corollary M1 = (R_inf)_{k-1}
     completely at weights all equal but one, EVERY k; Corollary TV = (R_inf)_{k-1} at two values for k <= 35 and every k
     with one value on <= 16 copies. Verified: fresh rerun verifyEM2 (86 steps, identical outcomes) + my markall2.py
     (every torus group of (R_inf)_{k-1} at two values: k = 10 (n = 3, 5), 11 (4, 1), 12 (5, 1), 13 (6; 1 392 640 states,
     61 427 groups, 4 122 s) all PASS). Agent EM3 running (TV for both levels >= 17 by interpolation).

548. (2026-11-06 09:00) PUSHED 8673876: THEOREM F2b FOR EVERY k (determinant + inertia for family 2, inv, (3+, 3+)):
     S' (11 x 11, vacuum first) continuous on the regime; D* (assignment rule over 17 factored denominators) bounds
     deg_x1 T <= 229; 230 exact slices x1 = 0..229 over Q(q, x0) (3 workers, 3.2 h), each det S' * D_c a polynomial with
     4 410/4 420 positive terms; interpolation in x1: nothing above x1^93, N~ 178 660 coefficients all positive; S' PD at
     (1, 0, 0). Checks: N~ = det S' * D_c at 4 points off the grid (x1 up to 10 000); B scaled -> 4 204 negative
     coefficients. coverage.py: F2OPEN=1 now checks both-large cases: 110 896 cases k <= 120, 0 outside. So ALL OF
     (R_inf)_2 AT TWO WEIGHT VALUES FOR EVERY k (Corollary L-infinity). qfirst_f2 elimination killed (superseded).
     Agent EM3 DONE: Proposition B3 (third pivot of (B_inv), both sizes symbolic, interpolation in u1: B = 76, L = 36,
     77 slices per type, N~ 139 005 coefficients >= 0) => Theorem TV all sizes => Corollary TV EVERY k: (R_inf)_{k-1} at
     every two-valued weight vector. Verifying: fresh rerun verifyEM3 (all 95 steps) running; my independent check by the
     other method (fixed-u1 elimination certificate prove_gersh fN) PASSES at N = 17, 18, 20, 24, 30, 40, 50, 77, 100,
     200, 500 (myverify_em3).

549. (2026-11-06 09:45) PUSHED cad7213: THEOREM TV FOR ALL LEVEL SIZES (Proposition B3 by determinant + interpolation in
     u1: B = 76, 77 slices, N~ 139 005 coefficients >= 0, both T-weight types) => Corollary TV EVERY k: (R_inf)_{k-1} at
     every two-valued weight vector. Verified: fresh rerun verifyEM3 (95 steps ALL PASS, identical outcomes) + fixed-u1
     elimination certificate at u1 = 17..500 (myverify_em3). STATE AT TWO WEIGHT VALUES: (R_inf)_j for j = -1, 0, 1, 2,
     k-1, k hold for EVERY k; open only the middle conditions 3 <= j <= k-2 (proved for k <= 7; k = 8 run in progress).
     Marked copy: open only the type I blocks with a letter 1 for 3 <= j <= k-2, k >= 30 (agent ST3 running) and the
     letter-1 two-row family (G2 grid at ~70%).

550. (2026-11-06 10:20) PUSHED 016cdd2: THEOREM G2 + THEOREM MF: every letter-1 block of every (R_inf)_j for EVERY k at
     weights all equal but one. Determinant route on the generic two-row family [q0 >= 4, t >= 4, i >= 7]: 12 factors,
     D* exps (8,4,8,8,4,3,2,4,4,2,6,1), D_c (6,4,4,4,4,2,1,2,2,1,1,1); bounds t 98, i 102; 99 x 103 = 10 197 exact
     slices (8 workers, 5.5 h; worker 4 died on a Windows file-lock race at (64,87), covered by the others); stage A no
     coeff above z^60 in all 99 columns; stage B none above y^56; N~ 1 117 575 coefficients ALL POSITIVE; PD at
     (4,4,7,1); 4 off-grid points exact; B-scaled control and one-slice perturbation control both fail as they should.
     MARKED COPY NOW OPEN ONLY: type I blocks with a letter 1 of (R_inf)_j, 3 <= j <= k-2, k >= 30 (agent ST3 on it).

551. (2026-11-06 12:15) PUSHED 99df43e: THEOREMS AT, S1, SD, S2 (type I blocks with a letter 1 at one marked copy,
     families symbolic in the four sizes q0, t, i, tau', every k). AT: every anti-mode form PD (150 families, generic
     included). S1: sym forms with >= 3 small sizes (156 families, elimination). SD: MT with q0, t <= 3 (22 families,
     det + interpolation in i, Lemma N). S2: MT with two large sizes, not both i and tau', i = 0 or tau' = 0 (19
     families, det with full D*). Coverage k <= 120 (3 <= j <= k-2): I1 73 467, families 9 138 903, OPEN 9 510 466 (all
     sym mode, k >= 30; MT open by #symbolic sizes {2: 83 310, 3: 1 768 790, 4: 2 831 664}; MU {2: 214 327, 3: 1 780 711,
     4: 2 831 664}). Verified: fresh rerun verifyST3 (run_all 10 steps + run_extra 12 steps, ALL PASS) + my st3check
     (2 082 sampled members, 30 <= k <= 90, two seeds, numeric form >= 0 with exact kernel). Agent ST4 running on the rest
     (MU cheaper certificate; MT brute force). k = 8 run: negative controls in progress; fix_k8 coverage rerun PASS.

552. (2026-11-06 12:40) Two values, middle j, every k: assessment. (a) Remark: the letter-1 block of every (R_inf)_j
     involves only the letters 0, 1 (Lemma B), so it is the same condition for qubits (d = 2); there M = I - P_Phi+ is
     a projector and A = M^Gamma is separable, but that does not give Y >= 0 (the certificate is stronger than the
     PPT endpoint; OBSTRUCTIONS "qubit corners"). (b) Obstruction to the family method: under S_{n1} x S_{n2} the
     multiplicity of an irrep pair grows like min(n1, n2, j, k - j) (a chain in the number of ones in one level), so
     the reduced forms have unbounded size; bounded only when j, k - j or a level size is bounded (that is why
     (R_inf)_{1,2,k-1,k} and the marked copy worked). The Woodbury lift of positivity/NOTES Section 6 is exact and
     makes the reduced form block tridiagonal along the chain, but with ~50 variables per site: symbolic interface
     certificates look out of reach. (c) Float exploration (scratchpad explore_tv/, builder validated against j1lib
     exactly at k = 4, 5, 6): letter-1 block gap * 2^Z at q = 1/4: 0.17-0.25 for k = 5..9 in the bulk, no decrease
     with k; as q -> 0 the gap is ~ c q once the light level has >= 2 copies (q = 1/100: 0.01-0.04), ~constant when it
     has one copy (marked copy). So a uniform proof must be exact to first order in q. Not pursued further now.

553. (2026-11-06 12:48) PUSHED 53173c6: remark that the letter-1 blocks are the qubit (d = 2) conditions, with an exact
     check from the definition (check_qubit_letter1.py, k = 3, 4: every entry equal). Reformulation: for qubits all
     (R_inf)_j together say that the compression of the projector P - Pi (onto {X : Tr_t X = 0 for all t, p* X = 0})
     to rows in span(vac, single excitations) is PPT. IDEA (not pursued): on letters 0/1,
     E_c = 2|s| - (3/2) sum_t s_t n_t + (1/2) sum_{t != t'} sqrt(s_t s_t') sigma_t^+ sigma_t'^-, a hyperbolic
     (p + ip type) Richardson-Gaudin pairing Hamiltonian, integrable for every weight vector (eps_t ~ s_t, couplings
     sqrt(eps_t eps_t')). Bethe states might give E^{-1} on the vectors T_a psi in closed form. Float searches
     (explore_tv/randsearch.py): letter-1 blocks at random and extreme weights, k = 9 (40 samples per j): no negative
     eigenvalue above the kernel; k = 10, 11 running.

554. (2026-11-06 13:00) PUSHED 39fa3e1: LEMMA BA (Bethe ansatz for E_c on letters 0, 1, every weight vector):
     B(x) = sum_t w_t sigma_t^+/(s_t - x), E_c B(x_1)..B(x_c)|vac> = (2|s| - 2 sum x)|x> + sum_a (Lambda_a/2 - 2) J^+|x^(a)>,
     Lambda_a = sum_t s_t/(s_t - x_a) + 2 sum_{b != a} x_b/(x_a - x_b); Bethe equations Lambda_a = 4. Proof: [C, B(x)] =
     -2J^+ - 2xB(x), [J^-, B(x)] = K(x), [K(x), B(y)] = -2(xB(x) - yB(y))/(x - y). Exact off-shell check (sympy,
     symbolic roots and weights, k <= 4; rational weights k = 5, c <= 3). Floating point: all eigenvectors are Bethe
     states at k = 6 (c = 2) and k = 7 (c = 3); perturbed E has none (control). The G0 block J^- E^{-1} J^+ does NOT
     commute with E_{j+1} (so the blocks are not diagonal in the Bethe basis). Next idea: use Bethe states / Slavnov-type
     formulas for the E^{-1} terms of Lemma B at general weights.

555. (2026-11-06 13:05) Is the letter-1 block Y itself integrable? Level-spacing ratio <r> (Poisson 0.386, GOE 0.531)
     at k = 8, 9 (j = 3, 4), generic weights: Y above the kernel 0.38-0.43, E_j 0.33-0.44; with E -> E + eps*diag noise
     both cross over together (eps = 0.3: Y 0.52, E 0.54). Eigenvectors at j = 1 have no low-rank (Cauchy/Bethe-like)
     G1 part; the spectrum is banded (remnants of the equal-weight irreps). Control with levels s'_t != w_t^2 (30%
     mismatch) stays at 0.38-0.47: INCONCLUSIVE (small spectra, collective bands give Poisson-like statistics). Do not
     claim integrability of Y. Lemma BA (E_c) stands.

556. (2026-11-06 14:05) Agent ST4 DONE (report in hand; folder frozen as frozen_st4 without the 2.7 GB of slices).
     New for every k at weights (sigma, 1, ..., 1): Lemma S' (irrep split of S_U', checked identically per family),
     Theorem Q3 (every three-row part PD; 59 Q3 certificates), Theorem S3 (19 MT two-size families, i or tau' = 1),
     Theorem SD2 (10 MT three-size families, Prop D2), Prop D3 (2 MT families q0, t large, i = 0 or tau' = 0), Theorem MD
     (24 MU families q0, t <= 3), Prop D1 split (11 of 29 MU two-size families). Coverage k <= 120: families 10 798 344
     (57.9 % of k >= 30), open 7 851 025 (two-row parts only). Open: MT [4+,4+,2+,1], [4+,4+,1,2+] (6.5 h each), MT generic
     (74 h, N~ 5e7 terms), MU 18 two-size (3 need tdet1 memory fix), 14 three-size (50 h each), MU generic (4e4 h).
     Verification: my st3check on the 66 new families: 396 members (30 <= k <= 90, two seeds) + 660 (k <= 126): ALL
     PASS. Fresh rerun verifyST4 (run_verify_st4.sh, NW=2, only the families the claims rest on) started 14:00 (~7 h).
     integrate_ST4.sh + edit_st4_readmes.py dry-run OK; needs topk/st4_rerun_paragraph.md after the rerun.
     Next agent launched: CM (Conjecture M, (R_inf)_{k-1} |T| = 1, all weights), brief topk/CM_BRIEF.md, 1 process 1.0 GB.

557. (2026-11-06 15:50) PUSHED a510121: Lemma R1 (agent CM, two sessions; all exact checks rerun by me with other seeds):
     for |T| = 1, u >= 2, all weights: G >= G_rel = min_{a perp w, c} Psi(a, c, rho, zeta), Psi explicit without the
     (C_u) inverse or pair functions; reduced system Psi = sum_h v_h^T D(s_h) v_h + y^T C y (C 31 x 31, ten moment sums);
     Lemma F (30 x 30 condition under D_h > 0 and B_F > 0); Theorem R_EU (equal U-weights, every real u >= 3; not new for
     G); Psi > 0 exactly at 284 weight vectors (u <= 20). OPEN: Conjecture R (Psi > 0 for all weights) -- blocked by the
     ill-conditioned partial-fraction basis of C (try rho_h, eta_h^2 basis); two/three U-values symbolic too big.
     k = 8: run_k8.sh STOPPED during neg_points (18 h needed vs 6 h limit; end2end ~30 h); finish_k8.sh runs crosscheck
     in full (12 points as 3 x 4, saved blocks) + neg_points/end2end on first two-level config per family (first=1,
     option added, default unchanged); integrate_K8.sh updated (510 PASS, 4 known FAILs, run_k8_finish.out ALL PASS).

558. (2026-11-06 16:22) PUSHED a67aba0: THEOREM D (agent CM session 3; verified from scratch): D(s_h) > 0 for every u, all
     weights, every h (four bounded sums g, N, g0, N0; monotone in N, N0; Bernstein on the normalised box). Conjecture R
     now = condition (ii) of Lemma F. Measured plan: degeneracy in a 3 x 3 block (merged gamma, xi, rho); perpendicular
     part: global <= 31 % of local (u = 3), 15 % (u = 4), < 12 % (u >= 6). Agent CM continued on A (perpendicular
     per-copy bound) + B (exact 3 x 3) + C (assemble).

559. (2026-11-06 16:38) PUSHED 0062073: Lemmas P1 (assembly: Conj R <= (A_kappa) perpendicular bound + (B_kappa) 3 x 3)
     and P2 (Lagrange identity), checked at 56 rational weight vectors; neither proved for all weights (A needs the pair
     kernel of the relaxation term; B involves sums of D_h^{-1}-type matrices). CM route paused (diminishing returns).
     Next: agent ST4 resumed as ST5 (folder agent_st5): dominance-type (weighted block Gershgorin / Schur + dominance /
     Lemma-R1-type relaxation) certificates for the GENERIC marked-copy families (MT then MU), which block the
     every-k marked-copy theorem (their determinants are out of reach in memory).

560. (2026-11-06 16:55) USER DOSSIER: C:/Users/anshm/Downloads/NPT research beyond GitHub — complete proof dossier.md
     (8132 lines, ChatGPT-session work pinned to our 0062073; code NOT in the file, only on two chatgpt.com space pages,
     JS/BigInt verifiers, runners sfQ...; node v24 available here). Headline claims: Result 1 universal one-letter-2
     energy E = A - B - 8R > 0 (all weights, all u; 9 vertex families x 5 leading minors = 45 certificates, 20 406
     positive coefficients; reduction: coherent square, rank bound keeping means, pointwise 5x5 P(s; alpha, gamma, F, B),
     joint matrix concavity + triangle enclosure of the resolvent curves -> 9 vertices) => every |T| = 1 top type-I
     block for every k and ALL weights (Conjecture M's target, beyond TL). Result 31: Conjecture R via
     Psi >= A/30 + (29/30)E_1 (elementary given Result 1; constants check: lam >= 5/12, R = 2R_h, Cauchy with 9/20,
     N_D <= (5/18)B by a rational variance identity b = 13/72, d = 11/2592). Also: diagonal 2/3 theorem (any m),
     elementary Thm C margin sigma/(12(sigma+S_U)), shells 1/2 and 4/9, dominant-weight region for (R_inf)_{k-1}
     (unevaluated D), 12x12 and 11x11 remaining criteria; Part II full-problem reductions (real balanced odd projectors,
     harmonic/Casimir degree <= 26, tensor-stable map route, cyclic code planes N = 4..13, 18..26, >= 30); Part III
     obstructions. MY CHECK so far (dossier_check/test_A30.py, exact, our own psi_exact): Psi - A/30 > 0 (and with all
     lam = 5/12) at 72 weight vectors u = 2..8 incl. extreme regimes: PASS; control Psi >= A/2 FAILS at some -> test
     discriminating. P(s) not fully displayed in the dossier (A^pt - B^pt only in their code) -> cannot regenerate the
     45 certificates from the text; need the verifier code exported.

561. (2026-11-06 17:26) PUSHED 2a879ea: THEOREM W (from the user's dossier, verified here): every type I block of
     (R_inf)_{k-1} with |T| = 1 holds for EVERY k and EVERY weight vector; Conjecture R proved (Corollary R:
     Psi >= A/30 + (29/30)E). Verification: their JS certificate (exported archives W/M, block W_L01406) rerun with node:
     45 minors, 20 406 positive, 0 negative, wrong-center 280 neg (control); their comparison (W_L08488) 12/12 entrywise;
     MY independent checks from psi_exact: energy model == our base and source norm exactly (16 cases), decomposition
     R/2 = Pi diag(xV) Pi - K exact, variance identity exact, E_1 PD at 30 weight vectors, Psi - A/30 PD at 72 (control
     A/2 fails), reduction guards at 40 extra random measures (physical + formal) PASS. Folder
     relative-anchors/code/typeI_G_m1_all (run_all.sh ALL PASS). (R_inf)_{k-1} at general weights now open only for
     |T| >= 2, |U| >= 3. Dossier Parts II-IV (full-problem reductions, code families, obstructions) NOT yet reviewed.

562. (2026-11-06 17:33) PUSHED 464bced: cyclic-code-planes/ (dossier Result 14, II.12, verified): n-cycle qutrit graph-state
     code Q_n (3-dim, balanced marginals): q_n > 0 two-sided every n >= 4; arbitrary co-range n = 4..13, 18..26, >= 30;
     neighbourhoods. Their JS certificates (M_L03450, M_L03619) rerun PASS (18 s, 9 s); my cyclic_check.py from the
     definition: least eigenvalue n = 4: 1/3, n = 5: 639/2592 (= transfer values), one- and two-sided. Next in the
     dossier: Part II reductions (II.1-II.5 real balanced odd reduction; II.9 harmonic formulation; II.10-11 map route),
     Result 2 (diagonal 2/3, block 61 W), Results 21/24/27/28.

563. (2026-11-06 17:37) PUSHED 9fe47c8 real-balanced-reduction/ (dossier II.4, II.5; Result 10): realification identity
     q_{n+2r}(C_r) = 1/2[(11/12)^r q_n(C) + (-1/12)^r Re b_n(C,conj C) + (2/3)^r q_n(T)] (checked from the definition, n=1,2,
     r=1,2, 1e-15) + exact verifiers M_L05622, M_L06149 PASS; real balancing with uniform error; equivalent target:
     q_N(P) >= 0, odd N, real rank-two projectors with balanced range. Diagonal 2/3 theorem (Result 2): verifier W_L03395
     sfP6Verify PASS (54 minors, 551 849 positive); NOT yet pushed (needs a bridge check of Ghat_jj on our numG).
