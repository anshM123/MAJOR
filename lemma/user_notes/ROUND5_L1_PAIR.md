# L1 pair-term investigation (round 5, second report). Taken as given.

## Setup
- Exact budget split: Q̃ = A + B + L − D − E + G.
  - Positive: A (vacuum), B (single-site), L (pair), G (double-Bell).
  - Negative: D (single-site Bell), E (pair cross terms).
- Sector target: Q̃_c ⪰ (1/5)r^{c−1}.
- Numerics:
  - every sector at n = 3…8 is covered;
  - the minimum is exactly 1, at the equality frame span{|110…⟩, |210…⟩} in sector c = 2;
  - adversarial minima by c: 1.667, 1, 1.667, 2.778, 4.630, 7.716, 12.86.
- At the equality witness: L = 0 and E = 1/6, so compensation must come from A and B.

## Pair budget E ≤ αA + βB + γL
- **CONJECTURE (PB):** (α, β, γ) = (0, 5/8, 16/39). Adversarially: no violation for n ≤ 6 in all sectors, and for n = 7, 8 in c = 1, 2.
- **Necessity, both sharp [proved]:**
  - β ≥ 5/8, from (P_E/√2) ⊗ |1⟩⟨0| ⊗ P₀^{⊗(n−2)};
  - γ ≥ 16/39, from U ⊗ V with U = ab†, a,b = (∓|10⟩ + |01⟩)/√2, V = (|10⟩⟨10| − |01⟩⟨01|)/√2. There L = 13/24, E = 2/9, and R₄/μ = 25/9.
- **PROVED, all n (CB+):** E ≤ B + (2 − (2/5)r^c)L. Method: N₊ is separable, then apply the H₁ theorem conditionally.
- **PROVED, n ≤ 5:** E ≤ (5/8)B + (4/5)L. Uses the s = 1/2 H₁ endpoint on ≤ 4 sites (werner-npt-research single-excitation-range).
- **PROVED, factorised H₁ ⊗ H₁ subclass:** the optimal 16/39, via rank-1 (R1) and rank-2 (R2) H₁ budget inequalities.

## Sharp margin by sector [proved, all n]
- c = 0: R/μ = 25/3.
- c = 1: R ≥ (5/3)μ.
- c = n: proved.

## Reductions
- n = 3, c = 2 reduces to (PB-half): E ≤ (5/8)B + (1/2)L.
  - Uses the triangle identity D = (5/8)A + (8/5)G, the norm bound L + 3E + 9G ≥ 1, and the diagonal-block trace lemma.
- n = 4, c = 3 likewise reduces to PB-half.
- n = 4, c = 2 is open.
- **Next target:** PB-half for non-factorised shared frames.
