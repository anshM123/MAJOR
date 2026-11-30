# TRANSFERS50: non-convex tensorisation sources for all-n 2-positivity of W^{⊗n}

Target: q_n(C) ≥ 0 for rank(C) ≤ 2 on (ℂ³)^{⊗n}, s = 2/5 (or ½); equivalently W^{⊗n} is 2-positive on Schmidt-rank-2 vectors, W = I − s|Ω⟩⟨Ω|.

Verification: ar5iv HTML unless noted. Scratch copies in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit50/`.

## 1. Tensorisation

**1a. Montanaro–Osborne, "Quantum boolean functions", arXiv:0810.2435 (fetched).**
Thm 46: for Hermitian f on n qubits, 1 ≤ p ≤ 2 ≤ q ≤ ∞ and ε ≤ √((p−1)/(q−1)), ‖T_ε f‖_q ≤ ‖f‖_p. Cor 51: for degree-d f, ‖f‖_q ≤ (q−1)^{d/2}‖f‖_2 (q ≥ 2).
Transfer: these are norm inequalities that tensorise through the qubit depolarising semigroup. They carry no rank constraint, act on qubits, and use no operator of W's form. Fails: no rank-2 hypothesis, and qutrit W is not a noise operator. Gives no all-n 2-positivity.

**1b. King, "Hypercontractivity for semigroups of unital qubit channels", arXiv:1210.8412 (fetched).**
Thm 1: necessary and sufficient conditions for ⊗_j e^{−t_j H_j} to be an L^p→L^q contraction (normalised Schatten norms) when each H_j is a self-adjoint PSD generator on M_2. Transfer: an all-n statement, but for qubit semigroups only. The hypothesis fails: qubits, not qutrits, and the object is a semigroup, not a rank-2 cone condition.

**1c. Hayden–Winter, "Counterexamples to the maximal p-norm multiplicativity conjecture for all p>1", arXiv:0807.4753 (fetched).**
Abstract: for all p > 1 there exist channels with non-multiplicative maximal output p-norms. Transfer: a warning, not a mechanism. Multiplicativity of the relevant norm cannot be assumed to tensorise for any p > 1.

**1d. Watrous, "Many copies may be required for entanglement distillation", quant-ph/0312123 v2 (fetched, PDF + pdftotext).**
Abstract: for every n there is a distillable ρ such that n or fewer copies yield only separable outputs. Transfer: fixed-n certificates need not extend to all n. This supports the no-go on finite levels; it is not a positivity result.

**1e. Bennett–Carbery–Christ–Tao, "The Brascamp–Lieb inequalities", math/0505065 (fetched).**
Thm 1.9 (Lieb): BL(B,p) = BL_g(B,p), so Gaussian data are extremal. Thm 1.15: finiteness is equivalent to the stated conditions.
Carlen–Cordero-Erausquin, arXiv:0710.0870 (fetched, abstract): a Brascamp–Lieb inequality is equivalent to subadditivity of entropy, with matching constants.
Transfer: these are for positive multilinear data, not rank-constrained operators on ℂ³. Gaussian reduction does not apply. Fails: no BL datum encodes "rank ≤ 2".

## 2. Monotone flow

**2a. Carlen–Maas, arXiv:1609.01254 (fetched, abstract).**
Ergodic quantum Markov semigroups with detailed balance are gradient flows of relative entropy, with new decay inequalities.
Transfer: a flow proof would need a monotone quantity that is ≥ 0 at one end and equals q_n at the other. q_n is not a relative entropy, and no such functional was found. Fails: no stationary-state structure.

Not checked (BLOCKED, not fetched): Lieb concavity via interpolation; quantum Ornstein–Uhlenbeck.

## 3. All-n k-positivity

**3a. Müller-Hermes, Reeb, Wolf, "Positivity of linear maps under tensor powers", arXiv:1502.05630 (fetched).**
Def 1: P is tensor-stable positive if P^{⊗n} is positive for all n.
Thm 1: for every n and d_1, d_2 ≥ 2 there is an n-tensor-stable positive non-trivial map (the construction does not reach all n).
Thm 2: for d = 2 every tensor-stable positive map is trivial.
Thm 3: a non-trivial tensor-stable positive map, if one exists, lies in a one-parameter family with p ∈ [−1, 0).
Thm 4: a non-trivial one implies NPPT bound entanglement.
Transfer: the closest all-n analogue. Two hypotheses fail for us: positivity is on all vectors, not Schmidt-rank-2 vectors (k = 2 is not all-vector positivity), and our d = 3 is outside Thm 2.

## 4. Induction with a stronger non-convex hypothesis

No fetched source gives a Schmidt- or rank-dependent margin induction. Nothing was verified for this item.

## BLOCKED / not verified

- Gross (1975) log-Sobolev tensorisation: no arXiv ID; not fetched.
- Lieb concavity via interpolation; quantum Ornstein–Uhlenbeck: not searched.
- Carlen–Lieb–Loss heat-flow proof: named only in a search summary, not fetched.
- "Tensor powers of 2-positive maps" (search snippet only; source not identified): not fetched, not used.
- Discarded: an earlier candidate ID 0808.0241 was fetched and turned out to be an anyon-gas paper, not Bennett–Carbery–Christ–Tao. It is not cited.
