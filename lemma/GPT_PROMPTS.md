# Five prompts for parallel chats

Each chat gets the COMMON PREAMBLE plus ONE task (A–E).

---

## COMMON PREAMBLE (paste into every chat)

**Problem.** On (ℂ³)^{⊗n}, for an operator C of rank ≤ 2, define

  q_{n,s}(C) = Σ_{J⊆[n]} (−s)^{|J|} ‖Tr_J C‖²_F,   R_n(C) = q_{n,s}(C)/‖C‖²_F.

Equivalently, q = ⟨vec C, W^{⊗n} vec C⟩ with W = I − s|Ω⟩⟨Ω| and Ω = Σ_j |jj⟩.

**Target.** At s = 2/5, show R_n(C) ≥ μ_n := 0.2·0.6^{n−1} for every n and every rank-2 C. Even R_n ≥ 0 would suffice: it proves NPT bound entanglement at d = 3.
- Equality holds exactly on c·P ⊗ (product rank-one), where P is a rank-2 projector on one site.
- At the tilted spectator P ⊗ |a⟩⟨b_θ| ⊗ … the slack is exactly (2/3)μ_n sin²θ.
- Numerically, the minimiser at s = 2/5 is always of this product type (n ≤ 6).

**Proved for all n (use freely):**
1. Range or co-range in Sym^n(ℂ³). This holds at any rank for n ≠ 1, 3.
2. Block-symmetric ranges ⊗_j Sym^{m_j} with every m_j ∉ {1, 3}, and every Young-symmetrizer range.
3. The one-sided compression Q_m = (P_sym ⊗ I)W^{⊗m}(P_sym ⊗ I) is SEPARABLE for m ∉ {1, 3}. Antisymmetric pairs likewise. So such blocks can be removed EXACTLY, keeping rank ≤ 2:

     q_n(C) = Σ_α w_α q_{n−|B|}(C_α),  rank C_α ≤ 2.

4. Planes whose range or co-range contains a product vector.
5. Qubit-supported planes. On qubits W_{1/2} = (1 − T)/2 with T X = σ_y Xᵀ σ_y.
6. Theorem G: q ≥ 0 if 2Σ_J (2/5)^{|J|} ε_J ≤ (13/15)^n, where ε_J = max_{ab} ‖Tr_{J^c}|b_a⟩⟨b_b| − δ_{ab}I/3^{|J|}‖. Haar-random planes satisfy this for n ≳ 20.
7. Range in H₁ (one excitation over a product vacuum), on the slice Tr_{ij}C = 0: Σ_i‖Tr_i C‖² ≤ 2‖C‖² for every n. The sharp margin holds for n ≤ 13.

**Dead routes (proved false or circular). Do NOT retry these:**
- Sharp one-site or bounded-block descent R_n ≥ (3/5)^j·R_{n−j}(C′) over ANY generalized contractions C′ of any j ≤ k sites. Counterexamples exist for every k, on an open set, built from tensor powers of e, p, q with ⟨e,p⟩ = ⟨e,q⟩ = √t. GSCI (contract a site jointly with the logical qubit) dies at |a³⟩⟨a³| + |b³⟩⟨b³| with |⟨a,b⟩| = ½: ratio 63/65.
- Any fixed (C-independent) single-site cone/SOS identity for s > 1/3.
- The pair-parity interference bound: it is equivalent to the conjecture itself.
- Universal Schur "anchors": these fail from n = 9 (balanced Dicke vectors).
- Every fixed-level convex relaxation (Gram, swap-sign ⊗(I ± F), DPS, PPT). Explicit pseudomoments defeat them, so the needed structure must be non-convex.
- Perturbation around proved classes: the certified tubes shrink like (13/15)^n.
- "Far from product ⇒ big absolute slack": false. A product-free C can have R = (19/9)μ_n.

**The rules:**
- Check every claim numerically at small n before trying to prove it.
- Report numbers, the exact statement, and the exact counterexample if one exists.
- Label each result: proved / numerical / conjecture.

---

## TASK A: excess-spending descent (SCI_κ)

Sharp descent is dead, but a descent that spends part of the excess may survive:

  (SCI_κ) R_n(C) − μ_n ≥ κ(1−s)·(m(C) − μ_{n−1}),  m(C) = min over sites i and unit x, y of R_{n−1}(⟨x|_i C |y⟩_i).

This implies the conjecture by induction for any fixed κ > 0. Numerically κ ≈ 0.8 has worked so far (n ≤ 4), and the GSCI counterexample needs κ ≤ 62/65.

1. Compute the κ that SCI_κ needs on the bounded-block counterexample family, as the number of copies M grows. Use vectors e, p, q with ⟨e,p⟩ = ⟨e,q⟩ = √t, t − s⟨q,p⟩ = (3/5)tζ, ζ = e^{2πi/L}, and C in the span of dyads between {e^{⊗m}, p^{⊗m}} and {e^{⊗m}, q^{⊗m}}.
   - Is the required κ bounded away from 0, or does κ → 0?
2. If κ stays bounded, also allow C-dependent pieces, i.e. generalised contractions, and look for a proof.
3. If κ → 0, show exactly why. That kills every scalar descent with slack.

## TASK B: matrix-valued (signed cross-term) induction

Scalar descent loses the cross terms. Fix the range frame b₁, b₂. The range-compressed Werner operator is a 2×2 block operator G_n on (co-range) ⊗ ℂ², and q ≥ 0 for every co-range ⟺ G_n ⪰ 0.

1. Write the exact one-site recursion G_n = Σ (site-i local operators) ⊗ G_{n−1}^{(pieces)} as a MATRIX identity that keeps the off-diagonal blocks.
2. Find an invariant stronger than G ⪰ 0 that propagates. For example:
   - G_n ⪰ μ_n·D_n for some explicit positive D_n built from the frame;
   - a Schur-complement condition;
   - a 2×2 "operator Cauchy–Schwarz" with slack.
3. Test the candidate on the counterexample families listed in the preamble.

The invariant must be non-convex in C, or use rank 2 essentially.

## TASK C: extend the H₁ sharp margin to all n

Setting: range ⊆ H₁ (one excitation over a product vacuum), arbitrary co-range. Sectors (c, h): c = column excitations, h = n − c.
- The scalar sector bounds prove R_n ≥ μ_n for n ≤ 13.
- They fail first at (c, h) = (7,7), (8,6) and (9,5) at n = 14, where scalar data scores −1/162. That data is not realisable by a rank-2 operator.

1. Add the shared-range-plane constraint. Write the range isometry in 2×2 site blocks V_i with Σ V_i†V_i = I₂. Every sector mass is a quadratic form in this one frame.
2. Check whether the −1/162 data becomes infeasible, and find the strongest valid inequality that makes it so.
3. Prove the sharp margin for all n on H₁ ranges. A known all-n sufficient condition is max_i √det(V_i†V_i) ≤ 8/25. Try to remove it.

## TASK D: the slice-dimension dichotomy for generic C

Observation: the hard points (GSCI counterexample, bounded-block family) lie on a measure-zero set where, at every site, the "slice spaces" are only 2-dimensional. Precisely: V_Y = span over a of ⟨a|_i y_k is 2-dimensional, and likewise V_Z. For generic C these spaces are bigger.

1. Prove or refute a dichotomy:
   - (i) if some site has slice space of dimension ≥ 3 on both sides, a C-DEPENDENT removal step R_n ≥ (1−s)R_{n−1}(C′) works there, since there are more contraction directions;
   - (ii) if every site has 2-dimensional slice spaces, C lies in the family Σ M_{kl} |u_k^{(1)}⊗…⊗u_k^{(n)}⟩⟨v_l^{(1)}⊗…⊗v_l^{(n)}| (or a close relative). That family has a closed-form R, so prove R ≥ μ_n on it directly.
2. Check numerically, first, whether (i) holds at random points with 3-dimensional slice spaces at n = 3, 4, 5.

## TASK E: counterexample hunt (equally valuable)

A rank-2 C with q_{n,2/5}(C) < 0, or q_{n,1/2}(C) < 0, would settle the problem the other way.

Search hard where every proof method breaks:
- the bounded-block family above (tensor powers of e, p, q), for large m;
- the 2-dimensional slice-space family Σ M_{kl}|u_k^{⊗n}⟩⟨v_l^{⊗n}|, with different u, v per site allowed;
- balanced Dicke planes at n = 9–20;
- H₁ ranges in the sectors (7,7), (8,6), (9,5) at n = 14.

Use closed forms or symmetry reductions so that n can be large.
- Report the minimum of R_n/μ_n found in each family.
- Verify any negative value in exact arithmetic.
- If nothing is negative, report how close R_n/μ_n gets to 1 away from the known equality set. That shows how much room a proof has.
