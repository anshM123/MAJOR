# Super-agent run 1 (taken as given; full record is in the user's ChatGPT library, not in the repo)

## PROVED: positivity with a small "doubly full" core
- r_i(V) is the dimension of the local support of plane V at site i.
- **Main theorem.** If at most 3 sites have r_i(ran C) = 3 AND r_i(ran C†) = 3, then q_{n,2/5}(C) ≥ (μ_n/9)‖C‖².
  - If either plane is locally full at ≤ 3 sites, the factor improves to 1/3.
  - Example: n = 8 with local dimensions (2,3,2,3,…) on the range and (3,2,3,2,…) on the co-range gives μ_n/3. Generic planes of this type contain no product vector.
- **Mechanism.**
  - At a site where one side has local dimension ≤ 2, the compression of W is a 2×3 PPT operator, hence separable. Its product outcomes leave rank ≤ 2.
  - Group the sites and apply the sharp rank-2 bound on each group.
  - With g groups: q_n ≥ 3^{1−g}μ_n‖C‖².
- **Extension:** a core of ARBITRARY size is allowed if its range or co-range support lies in H₁ over a product vacuum. Outside the core, either side may have local dimension ≤ 2. The bound is again μ_n/9.
- **Inputs:**
  - the qubit-supported sharp theorem;
  - the computer-assisted THREE-COPY endpoint theorem, cited as arXiv 2611.00464. This is an external input; the Tomar vs Wu–Zou three-copy dispute is still unresolved, so check it.

## PROVED: one-site logical potential
- Definitions: N = ‖X‖², D = (σ₁ − σ₂)², F = N + 2D.
- For a 12-outcome separable instrument at a qubit-supported site: Σ_α w_α F(C_α) ≥ (3/5)N(C) + (2/5)D(C).
- **The multiplicative version fails for every λ.**
  - The equality family forces λ ≥ 2.
  - C = |u⟩⟨u| + |v⟩⟨w| with u = 3|00⟩ − 2|10⟩, v = |01⟩ + |11⟩, w = |01⟩ − |11⟩ gives (8 − 6λ)/5 < 0.

## CONJECTURE
- Σ w_α F(C_α) ≥ (3/5)^m‖C‖² for m measured sites. This would give the sharp margin when ≤ 2 sites are unrestricted on one side.

## Remaining gap for q ≥ 0 (the physics target)
- Planes with ≥ 4 sites where BOTH sides are locally full, and no H₁ core.
- Theorem G covers Haar-typical planes for n ≳ 20. So the genuinely open region is the structured or moderate-n planes with ≥ 4 doubly-full sites.
- A k-copy computer-assisted endpoint would raise the allowed core size to k.
