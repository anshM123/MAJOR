# Single-run prompt for an advanced agent

You are attacking an open problem in quantum information: NPT bound entanglement of qutrit Werner states. Work as long as you need to. The deliverable is either (A) a complete, rigorous proof of the target for every n, or (B) an exact counterexample. If neither, give (C): the strongest new rigorous theorem you can prove, plus a precise statement of the single remaining gap.

## 1. The problem

On (ℂ³)^{⊗n}, for an operator C of rank ≤ 2, define

  q_{n,s}(C) = Σ_{J⊆[n]} (−s)^{|J|} ‖Tr_J C‖²_F,   R_n(C) = q_{n,s}(C)/‖C‖²_F.

Here Tr_J is the partial trace over the sites in J (row and column copies of site j contracted together). Equivalently,

  q = ⟨vec C, W^{⊗n} vec C⟩,  with W = I − s|Ω⟩⟨Ω| on (row_j ⊗ col_j) and Ω = Σ_a |aa⟩.

On a single site, W has eigenvalue 1 on Ω^⊥ (8-dimensional) and 1 − 3s on Ω.

**TARGET.** At s = 2/5, prove R_n(C) ≥ μ_n := (1/5)(3/5)^{n−1} = (1/3)(3/5)^n, for every n and every C of rank ≤ 2.
- Even R_n ≥ 0 for all n would suffice for the physics: the s = 2/5 Werner state is NPT and undistillable, so it gives NPT bound entanglement in d = 3.
- **Equality:** exactly on c·P ⊗ (rank-one product), where P is a rank-2 projector on one site and the rest is ⊗_j |a_j⟩⟨a_j|.
- **Tilted spectator:** P ⊗ |a⟩⟨b_θ| ⊗ … has slack exactly (2/3)μ_n sin²θ.
- **Numerics:** n ≤ 6 minimisers are always of product type. Adaptive searches at n ≤ 16 always slide into the equality set.
- **Rank 2 is essential:** at rank 3 the inequality is false (n = 2, R = −1367/12500 for an explicit rank-3 C).
- **Base cases are proved:**
  - n = 1;
  - n = 2 via the two-copy endpoint q_{2,1/2}(C) ≥ 0 for rank ≤ 2 (Bharti–Gajjala–Haug arXiv:2607.24479; Song–Chen arXiv:2607.23416). This gives q_{2,2/5} ≥ (3/25)‖C‖².

## 2. Proved for all n (use freely)

**Symmetric and structured ranges**
1. Range or co-range in Sym^n(ℂ³) (any rank for n ≠ 1, 3).
2. Block-symmetric ranges ⊗ Sym^{m_j} (m_j ∉ {1, 3}), and all Young-symmetrizer ranges.
3. Q_m = (P_sym ⊗ I)W^{⊗m}(P_sym ⊗ I) is SEPARABLE for m ∉ {1, 3}; so are antisymmetric pairs. Such blocks are removed exactly, keeping rank ≤ 2: q_n(C) = Σ_α w_α q_{n−|B|}(C_α).
4. Qubit-supported planes. On qubits W_{1/2} = (1 − T)/2, with T X = σ_y Xᵀ σ_y.
5. Theorem G (Haar-typical planes, n ≳ 20): q ≥ 0 if 2Σ_J (2/5)^{|J|} ε_J ≤ (13/15)^n, where ε_J = max_{ab} ‖Tr_{J^c}|b_a⟩⟨b_b| − δ_{ab}I/3^{|J|}‖.

**Anchors (sharp margin)**
6. Any plane whose range or co-range contains a product vector, a tensor product of singletons and maximally entangled dimers, or a tensor product of GHZ trimers.
   - Method: the shifted pinned Schur invariant. Fix anchor p; let V_p = |p⟩ ⊗ I, A_p = V_p†W^{⊗n}V_p, B_p = W^{⊗n}V_p, and Γ the partial transpose of the co-range lab. Then
       S_μ(p) = P_p^⊥[R − μ_n I − (B_p(A_p − μ_n)^{−1}B_p†)^Γ]P_p^⊥ ⪰ 0,  R = (W^{⊗n})^Γ.
   - Block tensorization criterion (BT): β + Σ_{ℓ≥1} 3^{−ℓ}Π_j(ν_j η_{j,ℓ}) ≤ 2/3.
   - For a fixed anchor, positivity of S_μ(p) on product tests z ⊗ y (z ⊥ p) is EXACTLY equivalent to the sharp margin for all planes containing p.

**One excitation (H₁)**
7. All H₁ ranges (one excitation over a product vacuum), arbitrary co-range, sharp margin, all n. Method:
   - shifted two-site core: L_H(z) = rA_H + s·Vac − sT + s²(α + z)†(α + z) ⪰ (3/25)A_H for every row z;
   - phase-POVM absorption of all other sites: E_{pq} = (1/9)|0 + ω^p 1 + ω^q 2⟩⟨·|, with E[z] = α_M and E[z†z] = α_M†α_M + Σ N_i;
   - shared-logical-qubit bound: ‖Σ w_i P_i^+‖ ≤ (Σw + max w)/2;
   - a rational site-selection certificate.

**Product spans and stability**
8. Product spans with K components.
   - Hadamard form: q = d†(⊙H_i)d and ‖C‖² = d†(⊙G_i)d, where G_i = A_i ⊗ B̄_i, H_i = G_i − (2/5)t_i t_i†, d = vec D, rank D ≤ 2.
   - Separation theorem (any K, any co-range, any rank): λ_max(𝓡 + 𝓔/3) ≤ 2/3 suffices, with 𝓡_jl = Π_i f(c_{i,jl}), 𝓔_jl = Π_i c_{i,jl} and f(c) = (√(c⁴ + 7c² + 1) + 1 − c²)/3. Sufficient form: T_n = min_{j≠l} Σ_i(1 − c_{i,jl}) ≥ 3 log(2(K − 1)).
   - Common orthogonal marker site: the exact rank-2 minimum is R/μ = 3 − 2r_* ≥ 1.
9. Stability on product spans: R ≥ μ_n(1 + (2/3)Σ_i ℓ_i), where ℓ_i is the fraction of ‖C‖² leaking outside the local range span at site i.

**Two excitations**
10. H_{≤2} ranges with separated co-range excitation patterns (|B_α Δ B_β| > 4) satisfy the sharp margin. H_{≤k} with separation > 2k satisfies R ≥ 5^{−k}r^{n−k} > 0.

**Exact identities**
11. Exact excitation expansion over a product vacuum (whitening D = diag(r,1,1), r = 3/5):
      Q̃ = Σ_{|J|≤k} F_J†(N^{⊗J} ⊗ I)F_J,  N = I₂ ⊗ D^{−1} − (2/3)|Ω₂⟩⟨Ω₂|,  spec N = {−1/3, 1, 1, 1, 5/3, 5/3}.
12. Exact one-site averaging identity, for any fixed orthonormal x ⊥ y on ℂ³:
      q_n(C) = 8·E_{U∈U(3)}[q_{n−1}(⟨Ux|_i C |Uy⟩_i)] − (1/15)·q_{n−1}(Tr_i C),
      ‖C‖²(1 − p_i/3) = 8·E_U ‖⟨Ux|_i C|Uy⟩_i‖²,  p_i = ‖Tr_i C‖²/‖C‖².
    The orthogonal-pair contractions have rank ≤ 2.

## 3. Dead routes (proved false or circular; do not retry)
- **Sharp one-site or bounded-block descent** R_n ≥ (3/5)^j R_{n−j}(C′), over ANY generalized contractions, for any bounded block size. There are counterexamples on open sets, from tensor powers of e, p, q with ⟨e,p⟩ = ⟨e,q⟩ = √t. GSCI dies at |a³⟩⟨a³| + |b³⟩⟨b³| with |⟨a,b⟩| = ½ (ratio 63/65).
- **Any fixed (C-independent) single-site cone/SOS identity** for s > 1/3, and every fixed-level convex relaxation (Gram, swap-sign, DPS, PPT). Explicit pseudomoments defeat them, so the argument MUST be non-convex and use rank 2.
- **Twirled-cone proofs of descent with slack (SCI_κ):** the spectral + PPT + two-block-positive constraints admit κ = 0.
- **The slice-dimension dichotomy:** D1 has 3-dimensional slices at every site and defeats every replacement C′.
- **The pinned Schur invariant B3 in general:** it fails at n = 21. Its Schmidt-rank-2 restriction B3₂ fails at n = 30 (exact). At n = 31 there are planes where EVERY in-plane anchor fails, while the sharp margin holds there.
- **Naive phase-POVM absorption beyond H₁:** the residual has λ_min = −1/3. There is an exact H₂ frame with residual −1165/3042, and an n = 10 frame where no vacuum choice works.
- **Perturbation tubes around proved classes** shrink like (13/15)^n.
- **"Far from product ⇒ slack":** false. Product-free families converge to equality, and near-equality persists at distance 0.1 (R → 1.066μ).
- **Universal Schur anchors:** these fail from n = 9.
- **The pair-parity interference bound:** equivalent to the conjecture itself.
- **Certificate D3:** R_n ≥ max_i[λ°_i(1 − p_i/3) − b_i/15], where λ°_i = min over x ⊥ y of R_{n−1}(⟨x|C|y⟩) and b_i = q_{n−1}(Tr_i C)/‖C‖². It is valid. Used as an induction step with slack ("D3-F"), it fails at κ = 4/5 (GHZ₃ gives κ ≤ 5/9).
  [STATUS OF THE n = 3 COUNTEREXAMPLE TO D3 AT ALL κ: SEE BELOW]

## 4. Counterexample evidence
None found anywhere. The searches covered:
- tensor-power families to n = 512;
- Dicke planes to n = 20, with exact certificates;
- H₁ and H₂ to n = 20;
- GHZ-block planes;
- three-component product spans (minimum 1 + 2·10⁻¹⁶, exact positive);
- mixed GHZ/H₁ planes.

Every adaptive search converges to the equality set.

## 5. Where the difficulty is
Every proved class has one of three kinds of structure: symmetry, an anchor vector, or one excitation. The open case is a generic rank-2 plane at moderate n with none of these.

The three local mechanisms that work are:
- (a) exact separable block removal;
- (b) Schur complement against an anchor;
- (c) phase-POVM absorption into a two-site core.

Each one breaks at a specific, documented obstruction. A proof needs a mechanism that either:
- (i) handles the sign-indefinite pair term of the H₂ expansion (−(1/3)P ⊗ N₊ cross terms, where P is the Bell direction); or
- (ii) is a genuinely non-convex induction that remembers more than one scalar per step, e.g. a matrix- or function-valued invariant on the 2×2 logical register; or
- (iii) is a covering argument combining the stability theorems (separation, leakage, Theorem G) with a compactness or structure step for the remaining near-equality region.

## 6. Suggested plan (deviate if you see something better)
1. Read §2 and §3 carefully. Reproduce the key identities numerically at n ≤ 4 (items 11 and 12, and the equality cases).
2. Pick ONE of (i), (ii), (iii) and commit. Before investing in a proof, stress-test the new invariant or inequality adversarially at n = 3, 4, 5 on these families:
   - GHZ₃ = |000⟩⟨000| + |111⟩⟨111|;
   - the GSCI pair a³, b³ with |⟨a,b⟩| = ½;
   - D1;
   - H₂ frames;
   - near-equality planes;
   - the C_k family x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩.
   Every previous certificate looked fine on random samples and died on a targeted family.
3. Only once it survives, prove it. Use exact rational certificates wherever a finite-dimensional inequality appears.
4. If you find a negative value, verify it in exact arithmetic and check that rank C ≤ 2 exactly.

## 7. Rules
- Label every claim: PROVED / NUMERICAL / CONJECTURE.
- Never minimise over a relaxation that is larger than what the proof uses (e.g. high-rank contractions when the proof only uses rank-1 ones). Two rounds were wasted on this.
- Report exact statements, exact constants, and exact counterexamples.
- End with: what is now proved for all n, what is the single remaining gap, and the most promising next step.
