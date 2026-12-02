# SV / CE conjecture (found independently by two chats, 2 Dec)

## Statement
- **(SV)** q_n(C) ≥ (3/5)^{n−1}(‖C‖_F² − (2/5)‖C‖_*²) = ρ(σ₀² + σ₁² − (4/3)σ₀σ₁), with ρ = (3/5)ⁿ.
- **Equivalent (CE):** |z| ≤ (2/3)ρ + √((a − ρ)(b − ρ)), for the SVD dyads A = u₀v₀†, B = u₁v₁†, with a = q(A), b = q(B) and z the cross term.
- **Normalised form:** with Ẽ = ⊗(I + (4/3)P_A) − I ⪰ 0,
  |⟨u₀v₁|Ẽ|u₁v₀⟩| ≤ 2/3 + √(⟨u₀v₀|Ẽ|u₀v₀⟩⟨u₁v₁|Ẽ|u₁v₁⟩).
- **SV ⇒ the sharp target**, because 2σ₀σ₁ ≤ σ₀² + σ₁². At σ₀ = σ₁ it is exactly the target; at rank 1 it is the proved bound q ≥ ρ‖C‖².
- **At n = 1, SV is exactly** |Tr C| ≤ ‖C‖_*, tight for every C ⪰ 0.
- **SV_2 is NOT implied by the two-copy theorem** (FHPV gives 0.2N − 0.04|TrC|², which is weaker unless σ₀ = σ₁). So SV_2 would itself be a new two-copy theorem.

## Proved by the chats
- One-site CE0 (von Neumann singular-value argument).
- Product dyads, for all n.
- One dyad at minimal energy (a = ρ), for all n.
- Block-product range theorem (BP).
- Tree graph-code ranges with arbitrary co-range, sharp at s = 2/5 and positive at s = 1/2 (separate result).

## Checks here
- **PT counterexamples** (agentPT n = 4; n = 5 projector; n = 7 symmetric family): SV slack 0.74 / 1.02 / ≥ 1.86.
- **Weighted GHZ, n = 3, 5, 7:** all positive.
- **Adversarial, unconstrained:** n = 1, 2 (qutrit) and n = 3 (qutrit), n = 4, 5 (qubit) give min slack 0. All collapse to rank-one products, where SV is an identity, so these runs are uninformative.
- **Rerunning** with σ₁/σ₀ ≥ 0.3 (advsv2.py).

## Why the descent no-go does not directly kill SV
- SV is exact on every rank-one operator (q ≥ ρ‖C‖² is a theorem). So there is no shortfall at the product chain, which is what killed finite-parameter descent.
- The remaining obstruction to descent is still the trace term q_{n−1}(Tr_i C), which has rank up to 6.
