# User's results, 1 Dec 2026: separability, Young ranges, parity interference, typical planes (taken as given)

## 1. Separability (agrees with agentSYM2, independent certificates)
- **Q₂ sym–sym:** Q/TrQ = (35/38)𝒯(|00⟩⟨00| ⊗ |11⟩⟨11|) + (3/38)𝒯(|ψ⟩⟨ψ| ⊗ |ψ̄⟩⟨ψ̄|), where ψ = Σ|jj⟩/√3.
- **Q₂ sym–antisym:** Q = (3/5)I + (1/5)(F₁₃ + F₂₃). It equals (4/11)T₀ + (7/11)T₁.
- **Q₅ bosonic: exact six-term certificates.** Two different weight tables were supplied: one over 11901, one over 31240125.
  - Both are verified through the contraction moments (1, 703/11901, 2507/119010, 271/39670, 59/11901, 1/11901).
  - The moment basis is triangular, so the moments determine the operator.
- **Spare slot:** L_{2/5} = (1/13)𝒯(|00⟩|0⟩) + (12/13)𝒯(|00⟩|1⟩), normalised.
- **Every Young-column factor is separable, so Q_m ∈ SEP for every m ≥ 2 with m ≠ 3.** The non-symmetric sectors at m = 3 are also separable.
  - Alternative route: Q_m P_nonsym = D^{−1/2}(Σ P⁻_ij Q P⁻_ij)D^{−1/2}, using a local filter on the co-range lab.
- **Antisymmetric pairs:** q₂(EXE†) = (4/5)‖X‖² − (1/25)|Tr X|². This is isotropic with entangled weight 17/177 < 1/3, hence separable.
  - So both exchange-parity compressions (P±^A ⊗ I)W^{⊗2}(P±^A ⊗ I) are separable (PAR).
- **Exact removal identity:** if Q_B = Σ w_α |a_α⟩⟨a_α| ⊗ |b̄_α⟩⟨b̄_α|, then q_n(C) = Σ w_α q_{n−|B|}(C_α), and every C_α has rank ≤ 2.

## 2. Theorem Y: Young-symmetrizer ranges
- **Statement:** if ran C lies in the image of a fixed Young symmetrizer (any shape, at most 3 rows) and rank C ≤ 2, then q_{n,2/5} ≥ 0 for every n.
- **Proof:** remove the double columns using PAR, the triple columns (one-dimensional), and the symmetric singletons (Q_p separable for p ∉ {1,3}). At most one site is left, and there q₁ ≥ S/5.

## 3. Generic obstruction: parity interference
- **Flattening ranks rule out a reduction.** A generic plane has rank Tr_{B^c}P_X = 9 on every pair. A symmetric pair would need rank ≤ 6 and an antisymmetric pair ≤ 3. So no local basis change puts it into a removable sector.
- **Interference is real:** for C = |01⟩⟨01|, q = 9/25 but q(C₊) + q(C₋) = 17/25.
  - With no rank bound, A + εB gives −4ε + (8/5)ε². So the rank-2 constraint is essential.
- **Target (PI):** in every rank-2 witness, some pair satisfies 2|⟨C₊, W C₋⟩| ≤ q(C₊) + q(C₋).

## 4. Typical nonsymmetric planes
- **Theorem G (deterministic criterion).**
  - Definitions: R_J^{ab} = Tr_{J^c}|b_a⟩⟨b_b|, and ε_J = max_{ab} ‖R_J^{ab} − δ_{ab}I/3^{|J|}‖.
  - Statement: if 2Σ_J (2/5)^{|J|} ε_J ≤ (13/15)^n, then q ≥ 0 for every co-range.
- **Haar-random planes**, valid for every co-range at once. Two versions were supplied:
  - (a) by matrix Gaussian series: Pr[a negative C exists] ≤ (10D² + 20D)·exp[−(1/32)(13/√67)^n]. This is about 1e−6 at n = 16 and 1e−122 at n = 20.
  - (b) by Wishart concentration: for n ≥ 110, with probability ≥ 1 − 12(2^n + 1)e^{−4n}, q ≥ ½(13/15)^n ‖C‖².
- **Open:** deterministic exclusion of the exceptional, non-typical planes.
