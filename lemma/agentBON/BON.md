# agentBON: rank-one BON and BON

Labels: **[proved]** (complete argument below), **[numerical]** (float computation; "max" means best found), **[conjecture]**.
Only this directory was touched. Nothing was committed.

Notation. x, y are unit vectors in ⊗_i C^{d_i}. Write μ̂(J) = Tr ρ^x_J ρ^y_J = ‖Tr_J(xy†)‖² = ⟨x⊗y, F_J x⊗y⟩, S_k = Σ_{|J|=k} μ̂(J), and μ(B) for the antisymmetric-pattern law of w = x⊗y. For general X: S_k(X) = Σ_{|J|=k}‖Tr_J X‖².

## 0. Verdict

1. **Rank-one BON is FALSE for d ≥ 5** [numerical, verified three independent ways, margin 2–5·10⁻² ≫ round-off]. At n = 4:
   - d = 5 gives S₁ − S₂ = 1.02380;
   - d = 6 gives 1.03645;
   - d = 8 gives 1.0513 (found so far);
   - n = 5, d = 5 gives 1.0217.

   Rank-one BON is a special case of BON, so **BON is false for d ≥ 5**. The claim "BON is dimension-free" (BON_BRIEF, SC.md §4) is wrong: earlier rank-one numerics only went up to d = 3.
2. **BON (all X, all n) is TRUE for qubits** [proved, §3].
3. **Rank-one BON is true** [proved, §2] for:
   - d = 2, all n;
   - d = 3, n ≤ 7;
   - d = 4, n ≤ 5;
   - mixed local dimensions under the explicit condition (R) in §2.
   The case x = y (Milestone A) is included in these ranges.
4. **Obstruction** [proved]. At (d, n) = (5, 4) the BON kernel is not decomposable: there is an exact PPT witness (§5). The decomposable range is exactly the range of Theorem A (LP, [numerical] for the "exactly" part). The counterexamples begin at d = 5, which is the first local dimension where decomposability fails at n = 4.
5. **Consequence for single-click EP (SC).** BON can no longer be the route to SC for d ≥ 5. SC itself is not refuted; its numerics at d = 5, 6 are fine. At d = 3, BON is still open beyond rank one with n ≤ 7. For the slice (2,2) question, see §6.

## 1. The Φ⁺-pattern measure (key tool) [proved]

- Let v = x⊗ȳ ∈ (⊗H_i)⊗(⊗H̄_i), and let Φ⁺_i be the maximally entangled projector on H_i⊗H̄_i. The Φ⁺_i commute.
- Define λ(C) = ⟨v, ∏_{i∈C}Φ⁺_i ∏_{i∉C}(1−Φ⁺_i) v⟩. This is a probability law on subsets C ⊆ [n].
- **Lemma 1.** P_λ(C ⊇ J) = ⟨v, Φ⁺_J v⟩ = d_J^{-1} μ̂(J), where d_J = ∏_{i∈J} d_i.
  *Proof.* (⟨Φ⁺|_J ⊗ 1)v = d_J^{-1/2} vec(Tr_J(xy†)). ∎
- The same holds for any X, with vec X in place of v and ‖Tr_J X‖² in place of μ̂(J).
- **Identities.** Let e_k(C) be the elementary symmetric polynomial of {d_i : i ∈ C}. Then
  - 1 − S₁ + S₂ = E_λ[e₀ − e₁ + e₂](C);
  - Σ_J (−1)^{|J|} μ̂(J) = 2^n μ([n]) = E_λ[∏_{i∈C}(1 − d_i)].

  Both follow by expanding (1 − d_iΦ⁺_i) and using Lemma 1. The second quantity is also ⟨v, ⊗_i(1 − d_iΦ⁺_i) v⟩ = ⟨w, ⊗_i(1 − F_i) w⟩, since (1 − dΦ⁺)^Γ = 1 − F.

## 2. Theorem A (rank one) [proved]

**Statement.** Put R(C) = (e₀ − e₁ + e₂)(C) − ∏_{i∈C}(1 − d_i) = −Σ_{k≥3}(−1)^k e_k(C). Then

  1 − S₁ + S₂ = 2^n μ([n]) + E_λ[R(C)].

Both μ([n]) and λ are ≥ 0. So rank-one BON holds whenever

  **(R)** R(C) ≥ 0 for all C ⊆ [n].

**Uniform d.** Here R depends only on c = |C|: r_d(c) = 1 − dc + d²·C(c,2) − (1−d)^c.
- r_d(c) = 0 for c ≤ 2.
- d = 2: r₂(c) = 2c² − 4c + 1 − (−1)^c, which is ≥ 0 for every c and > 0 for c ≥ 3. So the theorem holds **for all n**.
- d = 3: r₃(c) ≥ 0 exactly for c ≤ 7 (r₃(8) = −27), so **n ≤ 7**.
- d = 4: r₄(4) = 0 and r₄(6) < 0, so **n ≤ 5**.
- d ≥ 5: r_d(4) < 0, so only n ≤ 3, which was already known.

**Equality for d = 2.** Equality holds iff μ([n]) = 0 and S₃ = 0, since λ(|C| ≥ 3) = 0 ⟺ μ̂(J) = 0 for all |J| = 3. This matches every numerical optimiser: S_k = 0 for k ≥ 3 at the optimum (`insp.py`).

**Mixed states.** The statement extends to mixed states by bilinearity. Milestone A (x = y, pure or mixed) is the special case x = y.

**Check.** The identity is verified numerically in `qubit_identity.py`, at machine precision.

## 3. Theorem B: BON for qubits, all X, all n [proved]

**Statement.** For d_i = 2: S₁(X) − S₂(X) ≤ ‖X‖₁².

*Proof.* Take the SVD X = Σ σ_k x_k y_k†.
1. By §1 applied to vec X:
   ‖X‖² − S₁ + S₂ = ⟨vecX, ⊗(1 − 2Φ⁺)vecX⟩ + Σ_C r₂(|C|)⟨vecX, R_C vecX⟩,
   where R_C is the Φ⁺-pattern projector. The second term is ≥ 0, because r₂ ≥ 0 and R_C ⪰ 0.
2. For qubits 1 − 2Φ⁺ = (2ψ⁻ψ⁻†)^Γ. With Ψ = ⊗_iψ⁻_i, this gives
   ⟨vecX, ⊗(1−2Φ⁺)vecX⟩ = Σ_{kl} σ_kσ_l conj(c_kl)c_lk, where c_ab = 2^{n/2}⟨Ψ, x_a⊗y_b⟩.
   Here we use ⟨a⊗b̄, M^Γ c⊗d̄⟩ = ⟨a⊗d, M c⊗b⟩.
3. Ψ is maximally entangled across copy 1 | copy 2, with Schmidt coefficients 2^{-n/2}. Hence |c_ab| ≤ 1.
4. The diagonal terms σ_k²|c_kk|² are ≥ 0. Therefore ‖X‖² − S₁ + S₂ ≥ −Σ_{k≠l}σ_kσ_l = ‖X‖² − ‖X‖₁². ∎

**Remarks.**
- The proof avoids the failed templates of SC.md §5:
  - it never bounds the full bilinear form on pairs;
  - the r-part is a PSD quadratic form in X;
  - only the rank-one Ψ-part is split.
- It is specific to d = 2. For d ≥ 3, P⁻ has rank > 1, and the cross terms become 2^n⟨x_k⊗y_l, Π⁻ x_l⊗y_k⟩. These can exceed 1 in modulus: 4/3 already at d = 3 for orthonormal pairs (`orthmu.py`).
- Check: `qubit_general.py` (both pieces computed independently).
- For qubits the single-click corollary (SC-tn) holds for all ranks, but SC at d = 2 is trivial.

## 4. Counterexample to rank-one BON (d ≥ 5) [numerical]

**Files.**
- `ce_4_5.npy`, `ce_4_6.npy`: the vectors x ⊕ y (first d^n entries are x).
- Checks:
  - `verify_ce.py` (marginal overlaps);
  - the same script also computes it via ‖Tr_J xy†‖²;
  - `verify_swap.py` computes ‖(ΣF_i − 1)w‖² directly. It gives 2.9271 < 3 = n − 1 at d = 6, and 2.9524 at d = 5.
- Found by `altsearch.py` (alternating top eigenvector of M_y = Σρ^y_i − Σρ^y_ij) and polished by `polish.py`. Both are local maxima, with gradient ≈ 1e-8.

**d = 6, n = 4.**
- Overlaps: S₁ = 1.5823, S₂ = 0.5459, S₃ = 0.1134, S₄ = |⟨x,y⟩|² = 0.1628, 2⁴μ([4]) = 0.0129.
- The structure is site-symmetric. The local spectrum is one spike (0.60) plus a flat remainder.
- In the spike basis |0⟩:
  - x has weight 0.252 on |0000⟩;
  - 0.702 on "exactly two zeros" components (an entangled pair on the other two sites);
  - 0.046 on "no zeros".
- y has the same moduli, with the |0000⟩ component essentially sign-flipped relative to the pair components.

**Simplified ansatz** (`ansatz.py`). Take x = a|0000⟩ + bΣ_P|0⟩_{P^c}|φ⁺_m⟩_P and y with a → −a.
- This reaches 1 only as m → ∞; at finite m it gives 0.78–0.89.
- So the true optimiser uses finer structure (a non-maximally entangled φ, and the no-zero part). An analytic closed form is still open.

**Growth with d.** 1.0238 (d = 5), 1.0364 (d = 6), ≥ 1.0513 (d = 8). The PPT (LP) bound at n = 4 tends to 4/3 as d → ∞ (`pptlp.py`).

**Below d = 5.** No violation was found at d ≤ 4 (consistent with Theorem A where it applies):
- (4,2), (5,2): 200 starts each;
- (4,3)–(4,4), (5,3), (6,2) from earlier agents;
- d = 4, n = 6 (outside Theorem A): the run did not finish (D = 4096), so it is untested.

## 5. Decomposability obstruction [proved; LP range numerical]

- Twirling reduces "K = P + Q^Γ, with P, Q ⪰ 0" exactly to an LP. In λ-language: find p_k ≥ 0 with h_d(c) ≥ Σ_k p_k φ_k(c) for all c (`declp*.py`).
- The LP is feasible exactly in the range of Theorem A (d = 2 all n; d = 3, n ≤ 7; d = 4, n ≤ 5). There the certificate p = 2^n·[k=n] is Theorem A itself.
- **Exact PPT witness at d = 5, n = 4** (`farkas.py`). Take the symmetric state with μ̂ by level (1, 13/41, 1/41, 5/41, 25/41). Then:
  - μ by level is (9, 2, 4, 0, 0)/41 ≥ 0;
  - λ by level is (768, 64, 0, 0, 1)/1025 ≥ 0;
  - S₁ − S₂ = 46/41 > 1.

  So no decomposable certificate exists there. Section 4 shows that separable violations exist too.
- **Milestone A (x = y).** Numerical maxima are well below 1 [numerical]:
  - n = 4: 2/3 at d = 3–6 (AME(4,3)-type);
  - n = 5: 0.556 at d = 3, 0.625 at d = 4;
  - n = 6, d = 3: 0.33;
  - n = 5, d = 5: 0.749.

  The sup approaches 1 only as d → ∞ (x = |0⟩⊗φ). For x = y at all d this is a [conjecture]; it is proved in the Theorem A range.

## 6. Slice and the (2,2) question (coordinator)

- **Rank one on the slice** is trivial for every d: 1 − S₁ = 2^nμ([n]) ≥ 0. Theorem A adds nothing there.
- **Slice identity** [proved]. On the slice (S_{≥2} = 0), the r-part of §3 vanishes, since λ_X is supported on |C| ≤ 1. For X = Σσ_k x_k y_k† we get
  ‖X‖² − S₁ = 2^n Σ_{kl} σ_kσ_l G_kl, with G_kl = ⟨x_k⊗y_l, Π⁻_{[n]} x_l⊗y_k⟩.
  - The diagonal terms are ≥ 0.
  - SC-tn ⟺ the right-hand side is ≥ −Σ_{k≠l}σ_kσ_l.
  - For rank 2, everything reduces to the single cross term G₁₂.
- **Hermitian H = Σλ_k u_k u_k† on the slice.** Here ‖H‖² − S₁ = (−1)^n 2^n Σ_{kl} λ_kλ_l m_kl, with m_kl = ‖Π⁻(u_k⊗u_l)‖² ≥ 0, and m_kk = 0 for n odd.
  - Take signature (2,2), H = Σp_k u_k u_k† − Σq_a v_a v_a†, and n odd. SC for H then reads
    2^{n+1}[p₁p₂m(u₁,u₂) + q₁q₂m(v₁,v₂) − Σ_{k,a} p_k q_a m(u_k,v_a)] ≤ ‖H‖².
  - A sufficient condition would be 2^n m(u,u′) ≤ 1 for orthonormal same-sign pairs. This is true for d = 2 but false off the slice for d = 3 (sup 4/3, `orthmu.py`).
  - So any (2,2) proof must use the slice, and specifically the vanishing of pair traces, on the same-sign cross terms.
- **Cauchy–Schwarz relaxation.** Replace 2Re G₁₂ by −2|G₁₂|, i.e. require Rel = 2^n(σ₁²G₁₁ + σ₂²G₂₂ − 2σ₁σ₂|G₁₂|) + 2σ₁σ₂ ≥ 0.
  - Rel still appears ≥ 0 on the d = 3 slice: min ≈ 0 at n = 3 and n = 4, and min ≥ −1e-4 at near-feasible points for n = 5 (`slice_cs.py`, `slice_rel_*.log`) [numerical].
  - This is a concrete target: |2^nG₁₂| ≤ 1 + (σ₁²T₁ + σ₂²T₂)/(2σ₁σ₂), with T_k = 2^nG_kk.
- I did **not** get the user's purification / odd-cycle argument to close (2,2).
  - The obstruction is the one the note names: with two positive eigenvalues there is no pure state on one side, so no Kraus operators K_{B,a} map a single u to the v_a.
  - The identity above shows the needed input exactly: same-sign cross weights m(u₁,u₂), m(v₁,v₂) must be controlled by the opposite-sign ones.

## 7. Open

- Rank-one BON at d = 3, n ≥ 8, and at d = 4, n ≥ 6. The decomposable route fails there, and searching is costly (D ≥ 4096).
- General-X BON at d = 3 and d = 4 for n ≥ 3.
- SC at d = 3 (signature (2,2) on the slice).

Scripts: `bonlib.py`, `altsearch.py`, `polish.py`, `verify_ce.py`, `verify_swap.py`, `cestruct.py`, `ansatz.py`, `qubit_identity.py`, `qubit_general.py`, `declp*.py`, `pptlp.py`, `farkas.py`, `lp_even.py`, `opt_same.py`, `slice_cs.py`, `orthmu.py`. Logs: `*.log`.
