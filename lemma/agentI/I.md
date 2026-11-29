# Agent I: does surplus degree restore a PPT (transfer-compatible) certificate across the new cut?

Target: Q_n(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0 on isotropic z ∈ (ℂ³)^{⊗n}; Q^± = ½(S_A ± S_B), Q = Q⁻.
G (agentG/G.md §3–4c) showed: at the minimal ladder degree (three replicas, n = 4) no certificate of Q_4 is PPT across
123|4 (−1.84e−4), the defect sitting in the appended site's j = 1 channel. Question here: one replica more (four
replicas at n = 4) — is there a certificate that is PPT across the single-site cuts?

Everything is in this folder; nothing was committed; G's files were only read/imported (with
`sys.dont_write_bytecode`). "Exact" would mean rational arithmetic — nothing here is exact; all numbers are floating
point with the solver named.

(filled in as results come in; summary in §5)

## 1. Formulation

**Certificate family.** Four replicas, the charge-2 block ψ = z⊗z⊗z⊗z̄ (G's minimal structure), per-site sectors
j ∈ {1, 2} only (multiplicity 6 each), all sorted λ ∈ {1,2}⁴ (2222, 2221, 2211, 2111, 1111). G showed (§4b) this family
certifies Q⁺_4|x|⁴ on all x (no ideal). I checked it also certifies **Q⁻_4|z|⁴ modulo the isotropy ideal** (= Q_4):
`nopt.py`, G's primal-dual algorithm, primal +1.2e−9 / dual +5.4e−9, so 0.

**Full multiplicity spaces.** The partial transpose on a site needs the whole per-site multiplicity space, so the
certificate Ỹ_λ lives on ⊗_s ℂ^{m_{λ_s}} (dimension 6⁴ = 1296), not on G's replica-symmetric compression. WLOG (by
averaging, which preserves PSD, the identity, and PT-positivity on every single site) Ỹ_λ is invariant under
H = Stab(λ) × S₃(replica), the replica group acting diagonally on all sites by its (real orthogonal) action on each
multiplicity space. Then Ỹ_λ = ⊕_κ Y_κ ⊗ I_{d_κ} over all H-irreps κ = (σ, ρ) — not just the replica-trivial ρ.
- Only the replica-trivial components enter the identity (the zzzb Gram is supported on the replica-symmetric
  subspace; checked on a random z at n = 3: non-trivial compressions of the true Gram ≤ 2e−18).
- The replica non-trivial components Y_{(σ,ρ≠triv)} are free; they matter only through the PT constraint.
- PT on site s: Ỹ^{Γ_s} is invariant under H' = (Stab(λ) ∩ Fix(s)) × S₃, and is block-diagonalised in H'-isotypic
  bases. Replica matrices are real orthogonal, so PT commutes with them.
- With S₄ site symmetry imposed, "PT on one site of each Stab-orbit of sites" is exactly "PPT across every single-site
  cut". The S₄-symmetric moment space is G's (3416 free parameters).

Per-site multiplicity spaces as S₃(replica) modules: j = 1 is the regular representation (T + 2S + A), j = 2 is 2T + 2S
(from V^{⊗4} = ⊕ S_μ(ℂ³) ⊗ Specht_μ restricted to S₃).

Sizes at n = 4 (svec dimensions): certificate D1 = 7124 + 25600 + 37512 + 25600 + 7084 = 102920 (of which 17704
replica-trivial); PT blocks D2 ≈ 392k; largest blocks 147 (certificate) and 252 (PT).

**Code.**
- `sym.py`: Young orthogonal irreps of S_k, the replica representation (from G's `rep4.REPS`), and the complete
  isotypic bases U_κ^{(a)} (all components), checked: orthonormal, commutant property.
- `rows.py`: identity rows ⟨·, G1_κ(x)⟩ for my replica-trivial bases, reusing G's coset-sum builder `fastblocks4` by
  monkeypatching its basis hooks (n = 4: 1067 s). Validated at n = 3 against the full Gram computed directly from a
  random z: error 2e−16.
- `ppt.py`: problem set-up, embeddings/compressions, the PT maps Γ_s (isometries, checked Γ̂ᵀΓ̂ = I), plain ADMM.
- `ppt_aa.py`: Anderson-accelerated ADMM. `ppt_clar.py`: explicit Clarabel / SCS model (n = 3 only).
- `pd2.py`: G's HKM primal-dual LMI algorithm (from `barrier.pdsolve`), generalised to blocks that depend on a subset of
  the variables and robust to a final Cholesky failure.
- `nopt.py`: certificate without PT (analytic centre) and its PT spectrum.
- `cpppt.py`: the cutting-plane interior-point method of §3.

## 2. Solvers that did not work at n = 4

- **ADMM** (`ppt.py`, `ppt_aa.py`, adaptive ρ, over-relaxation, Anderson acceleration). Even at n = 3 without any PT
  it converges like 1/k: t = −1.3e−4 after 2000 iterations (ρ = 0.05) where Clarabel gives −3.7e−7 in 5 s. With PT
  on all sites, t = −1.9e−3 after 1500 iterations. At n = 4 one iteration costs 3–6 s, so I dropped it.
- **Clarabel / SCS on the explicit model** (`ppt_clar.py`, n = 3 only). Clarabel with PT on all sites stalls
  ("AlmostSolved") at −1.8e−4, still decreasing. SCS: 14k iterations for the no-PT problem (−2.3e−7). Neither scales to
  n = 4 (D2 ≈ 392k, dense PT maps).
- **Iterated rank-one cuts** (`cpppt.py`: impose qᵀ Γ_s(Ŷ) q ≥ 0 for the negative eigenvectors q of the current
  certificate's PT blocks, re-solve with the primal-dual method, repeat). At n = 3 the moment value stays 0 and the
  violations shrink over 8 rounds. At n = 4 the moment value stays 0 (1.9e−8, 1.2e−8 after rounds 0 and 1:
  1990 + 406 cuts) but each round costs about 25 min and the violations do not shrink yet. Superseded by §3.

## 3. The twist reduction (proved; elementary)

Let P be the orthogonal projector onto the replica-trivial subspace of ⊗_s ℂ^{m_{λ_s}} (S₃ acting diagonally). Then:
- (i) Adding c(I − P), c ≥ 0, to a certificate keeps it PSD and H-invariant, and does not change the identity, since
  only replica-trivial components enter it.
- (ii) P^{Γ_s} = (1/6) Σ_σ R(σ)^{⊗(n−1)} ⊗ R_s(σ)ᵀ is an average of orthogonal operators. So (I − P)^{Γ_s} = I − P^{Γ_s} ⪰ 0,
  and its kernel is the common fixed space W_tw(s) of the operators R(σ)^{⊗rest} ⊗ R_s(σ)ᵀ.
- (iii) Writing v ∈ W_tw as V: M_s → M_rest, the fixed-point condition is R_rest(σ) V = V R_s(σ⁻¹). Comparing στ with τσ
  shows V kills the complement of the A₃-invariants of M_s. Hence
      W_tw(s) = (M_rest^{T} ⊗ M_s^{T}) ⊕ (M_rest^{A} ⊗ M_s^{A}),
  the trivial⊗trivial and sign⊗sign parts across the cut. The standard representation S never enters.
- (iv) Hence, by a Schur complement as c → ∞: if Π_tw Γ_s(Ỹ) Π_tw ≻ 0 for every PT site s, then Ỹ + c(I − P) is PPT
  across every such s for c large. Conversely, PPT implies Π_tw Γ_s(Ỹ) Π_tw ⪰ 0. Only the replica-trivial and
  replica-sign components of Ỹ enter Π_tw Γ_s(Ỹ) Π_tw. The replica-standard components drop out: their coefficients are
  checked numerically to be ≤ 1e−15.

So **the PPT question is equivalent, up to strictness, to a small PSD condition on W_tw**:
- dim W_tw = 72 or 80 of 1296 at n = 4, and 12 or 16 of 216 at n = 3;
- split by Stab(λ) ∩ Fix(s) into blocks of size ≤ 48.
`twist.py` computes W_tw as the eigenvalue-1 space of P^Γ; the eigenvalues of P^Γ lie in [−1/2, 1], as predicted.
`twistsolve.py` imposes V_twᵀ Γ_s(Ŷ) V_tw ⪰ 0 exactly: these are PSD "cuts" in `cpppt`, solved once with `pd2`. It
then checks the full PT spectrum of Ŷ + c(I − P).

Why surplus degree can help: at the minimal degree (three replicas, block z⊗z⊗z̄), the replica group is S₂. It is
abelian, so W_tw is the whole replica-symmetric subspace and the twist gives nothing. That is G's setting. With four
replicas the replica group S₃ is non-abelian, and its 2-dimensional representation S supplies PT slack for free
through I − P. Only the T⊗T ⊕ A⊗A corner across the cut is constrained. The same holds for every block
z^{⊗(k−1)} ⊗ z̄ with k ≥ 4 (replica group S_{k−1}, with W_tw = T⊗T ⊕ A⊗A).

**Check at n = 3** (four replicas, Q⁺_3|x|⁴ on all x, λ ∈ {1,2}³, PT on every site): twisted problem 0 (moment
+6.2e−9, certificate −8.5e−9; `pd2`). Ŷ + c(I − P) with c = 100 is PSD and has PT spectra ≥ 0 on all six (λ, s)
(minimum +7e−9 … +1.1). So an explicit four-replica Q⁺_3 certificate that is **PPT across every single-site cut** exists,
built exactly as the twist predicts. Two consistency checks: Clarabel on the full model stalled at −1.8e−4 while still
moving towards 0, and the iterated-cut method stayed at 0.

## 4. n = 4, four replicas: results (`twistsolve.py`, `pd2`; floating point)

| statement (zzzb block, λ ∈ {1,2}⁴, PT on every single site) | moment (upper bound) | certificate | verdict |
|---|---|---|---|
| no PT (G's minimal family, my bases) | +3.9e−12 | −3.8e−8 | 0 |
| **Q⁺_4\|x\|⁴, all x: PPT across every single-site cut** | **−1.908902e−3** (pinf 2e−16) | −1.9063e−3 (dinf 6e−8) | **< 0: no PPT certificate** |

The moment side is the rigorous direction: it is a moment functional x with E x = e and G_λ(x) = A + Γ*(B)-type
decomposition on W_tw (A, B ⪰ 0, primal infeasibility 2e−16), with c·x = −1.9089e−3. By weak duality no certificate
in this family that is PPT across every single-site cut has t > −1.909e−3. By the twist equivalence the value of the
full PPT problem is the same number (the twisted problem is a relaxation, and adding c(I − P) recovers it up to
strictness).
| **Q⁻_4\|z\|⁴ mod (zᵀz) (= Q_4): PPT across every single-site cut** | **+5.8e−8** (pinf 1e−12) | **+6.2e−9** (dinf 5.9e−8) | **0: a PPT certificate exists** |

**The explicit PPT certificate of Q_4 (four replicas).** Take the twisted-problem certificate Ŷ (all replica-trivial
and replica-sign blocks PD, from the interior-point dual) and add 100·(I − P). It is PSD, satisfies the identity to
dinf 5.9e−8, and the minimum eigenvalues of its partial transposes are:

| λ | PT site (j) | min eig of Γ_s(Ŷ) | min eig of Γ_s(Ŷ + 100(I − P)) |
|---|---|---|---|
| 2222 | 0 (j=2) | −12.9 | +2.7e−9 |
| 2221 | 0 (j=2) | −17.9 | +6.4e−8 |
| 2221 | 3 (j=1) | −17.9 | +0.315 |
| 2211 | 0 (j=2) | −25.1 | +2.3e−8 |
| 2211 | 2 (j=1) | −25.8 | +1.03 |
| 2111 | 0 (j=2) | −19.9 | +0.080 |
| 2111 | 1 (j=1) | −16.9 | +1.08 |
| 1111 | 0 (j=1) | −11.0 | +0.727 |

(c = 10 is not enough; c ≥ 100 saturates, as the Schur-complement argument predicts.) So **Q_4 has a four-replica
certificate that is PPT across every single-site cut**, in particular across 123|4. The j = 1 cuts, where G's
three-replica defect sat, now have slack of order 1. The binding cuts are the j = 2 ones, which touch 0. Since
S₄-averaging preserves "PPT across every single site", this is a statement about honest certificates, not about
the symmetrised relaxation.
