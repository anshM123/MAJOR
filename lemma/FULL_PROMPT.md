Goal: prove (or refute with an exact counterexample) the following, for EVERY n.

PROBLEM
For C of rank ≤ 2 on (C^3)^{⊗n}, define q(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖²_F.
Prove q(C) > 0 for all n. The sharp form is q(C) ≥ μ_n‖C‖²_F with μ_n = (1/3)(3/5)^n, with equality exactly on P ⊗ (rank-one product), P a rank-2 projector on one site.
This is n-copy undistillability of the qutrit Werner state at α = −2/5. Proving it for all n gives NPT bound entanglement in d = 3.

USEFUL EXACT FORMS (verify numerically first)
1. Two-copy form. Write C = UW†, with U: C² → (C^3)^{⊗n} an isometry and N = ‖C‖² = Tr W†W. Let 𝒲 = ⊗_j (I − (2/5)·Swap_j) on two copies of (C^3)^{⊗n}; then 𝒲 ⪰ (3/5)^n. Set K = (U⊗W)†𝒲(U⊗W), a 4×4 PSD matrix on C²⊗C². Then
     q = Tr(K P_sym) − ⟨ψ⁻|K|ψ⁻⟩.
   The whole sign problem is the singlet energy ⟨ψ⁻|K|ψ⁻⟩ = ‖(u₀⊗w₁ − u₁⊗w₀)/√2‖²_𝒲.
2. Polynomial form. With x = s/(1−s) and m_J = ‖Tr_J C‖²:
     Q(x) := q_s/((1−s)^n N) = Σ_J (−x)^{|J|}(1+x)^{n−|J|} m_J/N.
   The target is Q(2/3) ≥ 1/3.
3. Swap identity. For a logical reflection J (J = J†, J² = I, Tr J = 0), C_J = UJW† satisfies
     q(C) + q(C_J) = 2[q(C₊) + q(C₋)] ≥ 2(3/5)^n N,
   where C_± = (C ± C_J)/2 have rank ≤ 1.
4. Averaging identity. For x ⊥ y on one site i,
     q_n(C) = 8·E_U[q_{n−1}(⟨Ux|_i C|Uy⟩_i)] − (1/15)·q_{n−1}(Tr_i C).

PROVED (use freely)
- Base cases: n = 1; n = 2 (two-copy endpoint q_{2,1/2} ≥ 0 for rank 2); n = 3 (computer-assisted); n ≤ 10 for all rank-2 C (computer-assisted, Tomar Prop. 8.1).
- Sharp margin for all n on these classes:
  - symmetric ranges;
  - planes with a product, dimer or GHZ-trimer anchor;
  - qubit-supported planes;
  - one-excitation ranges;
  - C = X ⊗ |p⟩⟨q| with X on ≤ 2 sites and p, q arbitrary;
  - separated product spans;
  - planes with ≥ 0.56n marked orthogonal sites.
- Positivity for all n if at most 3 sites are "doubly full" (range and co-range both locally 3-dimensional). At the other sites the 2×3 compression of W is PPT, hence separable.
- FAR: if ⟨ψ⁻|K|ψ⁻⟩ ≤ (5/12) Tr K, the sharp margin holds (since 𝒲 ⪰ (3/5)^n).
- Near equality: R/μ_n ≥ 1 + (4/3)d² + O(d³), uniformly in n (exact Hessian).

DEAD — each refuted exactly; do not retry
- Any single-site descent carrying finitely many parameters. The product chain |0^n⟩⟨0^n| amplifies any loss by 10/9 per level.
- Fixed convex relaxations (SDP/SOS/PPT/DPS). Any linear inequality on the m_J (click law) that implies the target already contains it.
- Positive combinations of fixed-size block certificates: they need first-order budget ≥ n/5, so they are capped at n = 10.
- Perturbation from the equality set: the cubic term grows like e^{0.008n}.
- Product-test domination: for GHZ_n the sym and singlet masses are each about (5/3)^n, while the margin is O(1).
- Choosing a logical frame or swap: "diag + c⟨τ|K|τ⟩ ≥ singlet" with fixed c fails for every c < 1 (exact counterexamples at n = 4..9). "Some swap has q(C_J) ≤ 5q(C)" fails at n = 7.
- Entropy tangent bounds, spectral-gap conditions on K, and polar alignment q(C) ≥ min q(|C|): all fail (GHZ₅; C = |00⟩⟨00| − |11⟩⟨11|).

LESSONS
- Counterexamples to every candidate lemma are FAR from the equality set, where q is large. Lemmas that throw away that slack die.
- GHZ_n has the singlet and symmetric energies both about (5/3)^n·μ, cancelling to O(μ). Any argument must handle that cancellation exactly.
- The proof must be non-linear in the data and use rank 2 essentially. At rank 3 the statement is false: n = 2, R = −1367/12500.

TEST FAMILIES — every candidate step must pass these at n = 2..6:
- P ⊗ |0⟩⟨0|^{⊗(n−1)};
- the tilted spectator P ⊗ |a⟩⟨b_θ| ⊗ …;
- GHZ±: |0^n⟩⟨0^n| ± |1^n⟩⟨1^n|;
- GSCI: |a^n⟩⟨a^n| + |b^n⟩⟨b^n| with |⟨a,b⟩| = 1/2;
- C_k = xx† + yy† with x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩;
- the n = 5 projector |v⟩⟨v| + |X^{⊗5}v⟩⟨X^{⊗5}v| with v = 3|10011⟩−|00111⟩+|01011⟩+|01101⟩−|01110⟩+|10101⟩−|10110⟩−|11001⟩+|11010⟩+|11100⟩;
- random rank-2 operators.

WHAT TO DO
Work on the full problem. Choose an approach that is not on the dead list. Then:
(1) state each lemma precisely;
(2) test it on the families above before trying to prove it;
(3) prove what survives.
If you get stuck, report the strongest new rigorous all-n statement and the exact remaining gap.
Label everything PROVED / NUMERICAL / CONJECTURE. Give exact constants and exact counterexamples.
