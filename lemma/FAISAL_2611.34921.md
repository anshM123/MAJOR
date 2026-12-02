# arXiv:2611.34921v2 (I. Faisal, 1 Dec 2026): "Bound Entanglement with NPT Exists in Every Local Dimension at Least Three"

- CLAIM: NPT bound entangled Werner states exist for every d ≥ 3. For d = 3: every Werner state ∝ I − t·SWAP with
  0 < p ≤ p₀(3) = 25/2097 ≈ 0.01192 (t ≤ 543/1579 ≈ 0.3439; certified state t ≈ 0.3438887). PPT boundary t = 1/3.
  d ≥ 128 without computer; d = 8 (t = 6/47) by hand; d = 3,5,7,8 by exact-arithmetic SDP certificates (verify.py in source).
  Credits: Tabia–Hsieh (first d = 3 example), Brandão (d = 3 further out, e.g. (32I − 11SWAP)/255, t = 0.34375).
  Also: Blakaj–K. Horodecki–Poszwa–Theurer–Winczewski arXiv:2611.37775 (zero secret key).
- METHOD: write ρ = (L⊗M)(|u⟩⟨u|) with CP maps from a larger input space; find Hermitian Q with
  J − Q ⪰ 0, J + Q ⪰ 0, Q^{Γ_in} ⪰ 0, (J − Q)V = 0 (J = Choi of L⊗M, V = |u⟩⊗I) — an SDP for ONE copy.
  Lemma 2: then the "reversed block matrix" [[R_n, C_n(|z⟩⟨u_n|)],[C_n(|u_n⟩⟨z|), C_n(|z⟩⟨z|)]] ⪰ 0 for all n, z
  (J^{⊗n} − Q^{⊗n} = 2Σ_{odd} J_±-products ⪰ 0; K_n copositive). Lemma 3: ⇒ every 2-qubit output of separable ops
  on ρ^{⊗n} has Bell fidelity ≤ 3/4 ⇒ separable ⇒ E_D = 0 (also K_D = 0). Lemma 5: strict solutions are stable.
  Symmetry: U(d)-covariant maps on symmetric/antisymmetric/Young-diagram input spaces; highest-weight block checks.
- OUR TARGET (qutrit Werner, α = −2/5 ⇔ t = 2/5, p = (td−1)/(d−t) = 1/13 ≈ 0.0769) is NOT covered: their d = 3 reach
  is t ≈ 0.344 (p ≈ 0.0119), 6.5× smaller p. Conjecture (DiVincenzo et al., Dür et al.): t*(3) = 1/2. Our q_n ≥ μ_n‖C‖²
  for all n would prove t = 2/5 ⇒ extends the certified qutrit region from t ≤ 0.344 to t ≤ 0.4.
- Claude did NOT run their verify.py (blocked by the session's permission classifier for downloaded code); code inspected:
  stdlib only, reads JSON, no network/system calls.
