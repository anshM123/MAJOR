# Mechanisms A (temperature flow) and E (pair excess), from the cheap-agent round. Checks by Claude, 2 Dec.

## Definitions
- With x = s/(1−s): Q(x) = q/((1−s)ⁿN) = Σ_J (−x)^{|J|}(1+x)^{n−|J|} m_J/N, where m_J = ‖Tr_J C‖².
- The target is Q(2/3) ≥ 1/3.
- **A:** (1−x)Q′(x) + Q(x) ≥ 0 on [0, 2/3]. This implies the target by integration, since d/dx[Q/(1−x)] ≥ 0.
- **E:** Q − 1/3 ≥ ½·min_{i<j}(Q_ij − 1/3), where Q_ij = (N − s m_i − s m_j + s² m_ij)/(r²N) ≥ 1/3 by the two-copy theorem. The best possible coefficient is ≤ 5/9 (GHZ₃).

## Checks here
- **Random [[n,1]] stabilizer-code projectors, n = 3..9** (exact weight-enumerator formulas, greedy Clifford walks): E holds with min coefficient κ = 5/9 (GHZ₃ core); A is ≥ 0.26 off equality.
- **Gradient-adversarial, general qutrit rank 2, n = 3:** E min slack 0.037 (GHZ₃); A min 0.0026 (near equality). No violation.

## Caveat (important)
- Both A and E are STRENGTHENINGS of the target, not reductions.
- E: if some pair has Q_ij = 1/3, its right-hand side is 0 and E is exactly the target. Any proof of E contains a proof of the target on that class.
- A: it is linear in the m_J for each x, so barrier R1 (OBSTRUCTIONS.md) applies. A linear inequality on the click law that implies the target must already contain it. That is consistent with A being stronger; it does not make A false.
- So "proving E finishes the problem" is true but trivially so. A proof still needs a mechanism.
