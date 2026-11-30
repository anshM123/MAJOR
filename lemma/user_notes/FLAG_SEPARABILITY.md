# User's results, 30 Nov 2026 (4): flag-kernel separability — counterexamples and extensions (taken as given)

W_s = I − s|Ω⟩⟨Ω|, with Ω = Σ_j |jj⟩. G_ab = ⟨a|W_s^{⊗m}|b⟩ is the flag kernel.

## 1. Global orthogonality is not enough
- Take a = (|0^m⟩ + |1^m⟩)/√2 and c = (|0^m⟩ − |1^m⟩)/√2, with t = (1−s)^m and u = (−s)^m.
- Then ⟨aa|W|aa⟩ = (1+t+u)/2 and ⟨aa|W|cc⟩ = (t+u−1)/2, so the corner ratio is R_m = (1−t−u)/(1+t+u) → 1.
- So no block-size-independent c(s) < 1 exists.

## 2. Site-wise orthogonality is not enough either (internal dimension)
- Take U = span{0,1}^{⊗m} and V = span{|2⟩^{⊗m}}, with x = ((|00⟩+|11⟩)/√2)^{⊗m} and y = |22⟩^{⊗m}.
- The compressed kernel is H_m = [[(1−2s)^m, (−√2 s)^m], [(−√2 s)^m, (1−s)^m]].
- Its corner ratio is [√2 s/√((1−2s)(1−s))]^m, which exceeds 1 for s > 1/3 (it is (√(8/3))^m at s = 2/5), and det H_m < 0.
- So the compressed kernel is not even PSD. This is not a rank-2 counterexample: the negative vector has Schmidt rank 2^m + 1.

## 3. Theorem: entangled rank-one flags
- Set κ_{ab,i} = ‖P_{ai}P_{bi}‖, where P_{ai} is the local support projector of flag a at site i.
- If Σ_{b≠a} ∏_i (s + κ_{ab,i})/(1−s) ≤ 1 for every a, the compressed kernel is separable, and the collapse is exact.
- Proof ingredients:
  - G_aa ⪰ (1−s)^m I, from W^Γ = I − sF ⪰ (1−s)I;
  - ‖G_ab‖ ≤ ∏_i (s + κ_{ab,i});
  - each pair kernel [[dI, G], [G†, dI]] is separable, since a contraction is an average of two unitaries.
- At s = 2/5, exact orthogonality on D of m sites gives the bound (2/3)^D (7/3)^{m−D}.

## 4. Typical-subspace version
- Allow αm support violations, and κ-orthogonality on (1−β)m sites. Then
  ‖G_ab‖/(1−s)^m ≤ e^{m h(α)} ((s+κ)/(1−s))^{(1−β−2α)m} ((1+s)/(1−s))^{(β+2α)m}.
- The per-site exponent tends to log(s/(1−s)) < 0 for s < ½.
- So the extracted typical subspaces contract exponentially for individual normalized flag vectors.

## 5. Multidimensional product flags with a dimension budget
- Take U = ⊗U_i and V = ⊗V_i with U_i ⊥ V_i and local dimensions r_i, t_i ∈ {1,2}.
- The kernel is separable if s^m ∏t_i ≤ ∏(1 − s r_i) and s^m ∏r_i ≤ ∏(1 − s t_i).
- At s = 2/5 it is enough that the fraction of two-dimensional local sectors satisfies f ≤ log(3/2)/log 3 ≈ 0.369.

## Status
- Proved: computational flags; entangled rank-one flags; approximately orthogonal flags; typical-subspace scalar contraction; multidimensional product flags under a dimension budget.
- Disproved: separability for arbitrary orthogonal subspaces.
- Open: a flag-dimension control theorem. Every negative witness should extract into branches within the dimension budget, or the over-dimension parts should have vanishing Werner norm.
- All contraction results here hold strictly below s = ½.

## Coordinator's note (scope)
- In the repo's convention (copy-amplification/README.md), ρ_α ∝ I − αF is NPT for α > 1/3 and one-copy distillable for α > ½.
- So s = 2/5 lies in the NPT, one-copy-undistillable window.
- Proving q_{n,2/5} ≥ 0 on rank-2 operators for ALL n would already give d = 3 NPT bound entanglement.
- The sharp endpoint s = ½ follows if the result holds at every s < ½ (for fixed N and C, q_{N,s} is polynomial in s, so the limit s → ½ passes through).
