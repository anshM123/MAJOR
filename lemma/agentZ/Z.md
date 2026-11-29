# Agent Z: the spectral form of §4 at large harmonic degree

Task: close the open part (m ≥ 27, N ≥ 5) of the spherical-harmonic reformulation, Proposition H of
`werner-npt-research/whole-problem-routes/README.md` §4 (lines 108–134), by large-m asymptotics.

**Verdict.** It cannot be closed this way, and no explicit m₀ exists unless the endpoint itself is proved. The
large-m behaviour can be computed exactly. At each N, the least eigenvalue on the degree-m block is
κ_N m² + O(m), where κ_N is the minimum of the skew endpoint form q_N(J)/‖J‖²; this is Theorem 1 below, with explicit
two-sided bounds valid at every m. Unconditionally κ_N ≤ 0 for N ≥ 2. So the leading coefficient is never positive.
Whether it is exactly 0 or negative is exactly the endpoint at N copies. The open part is therefore not a remainder
of the problem: it is equivalent to the whole every-copy endpoint (Corollary 3). There is no gap 27 ≤ m < m₀ to close
by computation, because no finite range of m bears on it. No counterexample was found.

Labels: **proved** (complete argument here), **exact** (exact rational computer check), **numerical** (floating
point), **cited** (taken from the repository or the notes, not re-derived).

---

## 0. What the notes already rule out, and what is used

- **Equivalent forms of the endpoint.** `OBSTRUCTIONS.md` lines 9–46 list them. Most relevant here is Proposition S
  (`whole-problem-routes/README.md` §3, lines 91–106): the endpoint for every n is equivalent to q_N(J) ≥ 0 for real
  skew rank-two J. Its mechanism is that a negative real C on n copies gives a negative skew A_r on n + r copies, and
  realification is handled by `real-balanced-reduction/`. **cited**
- **Proposition H** (README §4): (i) the symbol identity; (ii) the equivalence "skew endpoint at N ⇔ 𝒜_N ⪰ 0 on every
  ℋ_m", whose converse is only a sketch ("oscillating test function ... approximating it by polynomials"); (iii) the
  replica formula; (iv) the pair bound 𝒜_N ⪰ (m/2^N)[(26 − m)5^{N−2} + m − 2]. The README says (lines 132–134) that
  (iv) settles m ≤ 26 for all N, that the four-copy theorem settles N ≤ 4, and that "bounding each replica pair
  separately loses a factor m², and nothing here removes that loss." The checks in `code/route_checks.py` lines
  177–200 (log `logs/route_checks.log` lines 50–54) cover only H(i) at N = 2, 3 and the algebra of (iv). **cited**
  The §4 code consists only of those checks. In particular, the "m ≤ 26" result is an algebraic pair bound, not a
  computer-assisted computation, so there is no finite computation to extend.
- **Two-replica sector formula.** `OBSTRUCTIONS.md` lines 415–427 ("Sums of squares in x = u + iv modulo xᵀx = 0")
  gives q_n(u∧v) = ½⟨x⊗x|A^{⊗n} − B^{⊗n}|x⊗x⟩ with A = I − F/2 and B = Ω − I/2. It gives the eigenvalues of
  M_n = A^{⊗n} − B^{⊗n} on the sectors (k₀, k_s, k_a) and records that M_n is not PSD on the symmetric space
  orthogonal to Ω̂^{⊗n} from n = 3 on (−½ at n = 3, −3/2 at n = 4). On harmonic tensors, the pair operator of
  H(iii) is M_N on two replicas. So the two-replica (bidegree (2,2)) certificate fails from three copies on. That is
  the m = 2 case of the "pair" loss. **cited**
- **Other barriers that apply to anything done here** (`OBSTRUCTIONS.md` lines 48–64 and 228–251):
  - fixed-degree sums of squares fail for the skew form from two copies on (lines 245–251);
  - fixed finite certificates fail (lines 52–60);
  - "a vanishing additive error is not a weaker target" (lines 435–439).
- **Working notes.** `/home/user/MAJOR/lemma/WORKING_NOTES.md` mentions §4 only as a record of where it came from:
  - item 566 (line 684): "harmonic/Casimir (pair bound m <= 26 all N; N <= 4 from FOUR_COPY)", pushed in a844cc4;
  - items 560 and 562 (lines 7755 and 7775): it comes from Part II.9 of the user's dossier, "harmonic/Casimir degree
    <= 26".

  The notes contain no asymptotic, semiclassical or coherent-state analysis of 𝒜_N. Nothing in them on
  Legendre/Gegenbauer forms concerns §4: line 509 is about the symmetric sector, line 1824 about Legendre transforms
  of purities. Item 10 (line 92) and line 141 concern spin-coherent P-functions for compressions, which is a
  different object. Numerical minima of q over rank-two C are 0, attained at qubit-embedded trivial zeros (items 4
  and 8, lines 54–83). That is consistent with κ_N = 0 below.

## 1. The open inequality, and why (iv) stops at 26

V = (R³)^{⊗N}, n = 3^N, ℋ_m = harmonic polynomials of degree m on V. 𝒜_N commutes with the rotations it is built
from, preserves ℋ_m, and is self-adjoint for the L²(sphere) product. On ℋ_m that product is a constant multiple of
the Fischer product ⟨f, g⟩ = Σ_α α! f̄_α g_α, because ℋ_m is O(n)-irreducible.

**Open statement (README §4, line 133):** λ_min(𝒜_N|ℋ_m) ≥ 0 for every N ≥ 5 and m ≥ 27.

**Why (iv) stops (proved; elementary).**
- Restricted to two replicas, a harmonic tensor is a vector in Sym²(V) orthogonal to the global contraction Ω^{⊗N}.
- On that space, the pair operator of H(iii) is ⊗_s(F_s − I/2) − ⊗_s(Ω_s − I/2) = A^{⊗N} − B^{⊗N}. The two
  expressions agree on symmetric vectors because F_S F_{Sᶜ} = F_global = 1 there.
- Its least eigenvalue there is 2^{−N} − ¼(5/2)^{N−2}, attained in the sector k₀ = N − 2, k_s = 2, k_a = 0. Use the
  sector formula of `OBSTRUCTIONS.md` line 421 with k_a even (global swap +1) and k₀ < N.
- So (iv) is the linear term plus C(m, 2) copies of the sharp per-pair minimum. It is the best bound that treats
  pairs separately.
- For N ≥ 5 it is negative exactly when (m − 26)5^{N−2} > m − 2, which holds for every m ≥ 27. At N = 4 it is still
  ≥ 0 at m = 27, where it equals 0.

The true m² coefficient is κ_N (Theorem 1); the pair bound replaces it by 2^{−N} − ¼(5/2)^{N−2}. That is the "factor
m²" loss of README line 134, made quantitative.

## 2. Exact large-m analysis

Let κ_N = min{ q_N(J)/‖J‖_F² : J real skew of rank two on V }. The minimum exists by compactness.

**Lemma 1 (coherent states; proved, and exact check).** Let w = u + iv ∈ Cⁿ with w·w = 0 (u ⊥ v, |u| = |v|) and
J = uvᵀ − vuᵀ. Then f_w = (w·x)^m lies in ℋ_m and

    ⟨f_w, 𝒜_N f_w⟩ / ⟨f_w, f_w⟩ = m[(5/2)^N − 2^{−N}] + 2m(m − 1) q_N(J)/‖w‖⁴.

*Proof.*
- Harmonicity: Δ(w·x)^m = m(m − 1)(w·w)(w·x)^{m−2} = 0.
- Put ℓ = w·x. For homogeneous g of degree m, (w̄·∂)^m g = m! g(w̄). Hence ⟨ℓ^m, g⟩ = m! g(w̄), and the Rayleigh
  quotient is (𝒜_N ℓ^m)(w̄)/ℓ(w̄)^m, with ℓ(w̄) = ‖w‖².
- Each L = L_{ij,S} is a derivation, so L²ℓ^m = m(m − 1)ℓ^{m−2}(Lℓ)² + mℓ^{m−1}L²ℓ.
- On linear functions, Σ_{i<j}L_{ij,S}² acts as −(r_S − 1), with r_S = 3^{N−|S|} (the so(r) Casimir on the vector
  representation, tensored with the identity on V_S). Hence

      (𝖢_{Sᶜ}ℓ^m)(w̄) = m(r_S − 1)‖w‖^{2m} − m(m − 1)‖w‖^{2m−4} Σ_{i<j}(L_{ij,S}ℓ(w̄))².

- Next, L_{ij,S}ℓ(w̄) = Σ_a(w̄_{ai}w_{aj} − w̄_{aj}w_{ai}) = [Tr_S(w̄wᵀ − ww̄ᵀ)]_{ij} = 2i[Tr_S J]_{ij}. So
  Σ_{i<j}(·)² = −2‖Tr_S J‖².
- Sum over S with weights (−1/2)^{|S|}. This uses Σ_S(−1/2)^{|S|}(3^{N−|S|} − 1) = (5/2)^N − 2^{−N} and Tr J = 0. ∎

Exact check: `coherent_exact.py` (log `logs/coherent_exact.log`). It builds 𝒜_N from its definition as a differential
operator, expands f_w over Gaussian rationals and computes the full Fischer product. The formula holds exactly at
N = 1 (m ≤ 5), N = 2 (m ≤ 4) and N = 3 (m ≤ 3), for random integer null w. A control with the coefficient 2 changed
to 2 + 1/7 fails. The lemma does not use H(iii); it agrees with H(iii) combined with `OBSTRUCTIONS.md` line 417.

**Theorem 1 (two-sided bound at every degree; proved).** For every N ≥ 1 and m ≥ 1,

    κ_N · m(m + 3^N − 2)  ≤  λ_min(𝒜_N | ℋ_m)  ≤  m[(5/2)^N − 2^{−N}] + m(m − 1) κ_N.

Hence λ_min(𝒜_N|ℋ_m)/m² → κ_N as m → ∞.

*Proof.*
- Upper bound: write a minimising J as σ(u₀v₀ᵀ − v₀u₀ᵀ) with u₀, v₀ orthonormal. Take w = (u₀ + iv₀)/√2, so that
  ‖w‖ = 1 and 2q_N(u∧v) = q_N(J)/‖J‖² = κ_N. Apply Lemma 1.
- Lower bound: for real f, ⟨f, 𝒜_N f⟩ = ∫ Σ_S(−1/2)^{|S|} Σ_{i<j}(L_{ij,S}f)², and the integrand at x is
  ½q_N(K(x)) with K(x) = x∇f(x)ᵀ − ∇f(x)xᵀ (H(i)). This is real skew of rank at most two, so
  ½q_N(K) ≥ ½κ_N‖K‖² = κ_N Σ_{i<j}(L_{ij,∅}f)².
- Integrating gives κ_N⟨f, 𝖢_{[N]}f⟩ = κ_N m(m + n − 2)‖f‖². Here 𝖢_{[N]} is the Laplace–Beltrami operator of
  S^{n−1}. Complex f split into real and imaginary parts, since 𝒜_N is real. ∎

At N = 1 both sides equal m(m + 1), since κ_1 = 1.

**Proposition 2 (κ_N ≤ 0 for N ≥ 2; proved, and exact).** Take u = |00⟩ + |11⟩ and v = |01⟩ − |10⟩ on two copies,
so that u + iv = 2a ⊗ ā with the null qubit vector a = (|0⟩ − i|1⟩)/√2.
- Then ‖J‖² = 8, ‖Tr₁J‖² = ‖Tr₂J‖² = 8 and Tr J = 0, so q₂(J) = 8 − 4 − 4 = 0.
- Padding gives q_{N}(J ⊗ |0⟩⟨0|^{⊗(N−2)}) = 2^{2−N}q₂(J) = 0 (`whole-problem-routes/README.md` §2, padding).
- So for N ≥ 2: κ_N ≤ 0, and λ_min(𝒜_N|ℋ_m) ≤ m[(5/2)^N − 2^{−N}] unconditionally, which is linear in m.
- κ_N ≥ 0, equivalently κ_N = 0, is exactly the skew endpoint at N copies.

Numerical: `kappa_numeric.py` (log `logs/kappa_numeric.log`). L-BFGS from 6–12 starts gives min q_N(J)/‖J‖² = 0 to
within 10⁻¹⁵ for N = 2, …, 6. No negative value was found; that is evidence for the endpoint, not a proof.

**Corollary 3 (proved).**
1. *Fixed N ≥ 2.* The following are equivalent:
   - (a) the skew endpoint at N, i.e. κ_N = 0;
   - (b) 𝒜_N ⪰ 0 on every ℋ_m;
   - (c) 𝒜_N ⪰ 0 on ℋ_m for infinitely many m;
   - (d) λ_min(𝒜_N|ℋ_m) ≥ −o(m²) along some unbounded set of m.

   Under (a), 0 ≤ λ_min(𝒜_N|ℋ_m) ≤ m[(5/2)^N − 2^{−N}]. If instead q_N(J)/‖J‖² = −δ < 0 for some J, then every block
   with m > 1 + ((5/2)^N − 2^{−N})/δ is negative, with the explicit test function f_w. This makes the "sketch" in the
   converse of H(ii) rigorous and quantitative. The quantity in (d) is the defect of the m² coefficient.
2. *All N.* The open part of §4 (𝒜_N ⪰ 0 on ℋ_m for all N ≥ 5, m ≥ 27) is equivalent to the endpoint for every number
   of copies:
   - (⇐) by H(ii), forward direction;
   - (⇒) by 1., κ_N ≥ 0 for N ≥ 5. Padding (q_{N+1}(J ⊗ |0⟩⟨0|) = ½q_N(J)) carries a negative J at N ≤ 4 to N = 5, so
     κ_N ≥ 0 for all N without the four-copy theorem. Then Proposition S (README §3) gives the endpoint for all n.

**Consequences for the task.**
- No m₀ can be proved by asymptotics without proving the endpoint. Every uniform expansion of the bottom of the
  spectrum has leading term κ_N m², with κ_N ≤ 0. Its sign, zero or negative, is the original problem.
- The O(m) error terms cannot decide the sign of a leading coefficient that is exactly 0 at the conjectured answer.
- Legendre/Gegenbauer, Mehler–Heine and Hilb asymptotics do not apply. They describe zonal functions of an operator
  invariant under SO(n). 𝒜_N is invariant only under O(3)^N ⋊ S_N, and it is a signed sum of the Casimirs 𝖢_{Sᶜ} of
  the non-commuting subgroups SO(3^{N−|S|}) ⊂ SO(3^N). Each Casimir alone is explicitly diagonal by (O(3^{|S|}),
  O(3^{N−|S|})) Howe duality, but the sum is not. Its large-m limit is governed by the principal symbol, which by
  H(i) is the endpoint form itself.
- A finite extension 27 ≤ m < m₀ is moot, since no m₀ exists. It is also infeasible: dim ℋ₂₇(R²⁴³) ≈ 10³⁷.

## 3. Numerical illustration of Theorem 1 at small N

`blocks_numeric.py` (log `logs/blocks_numeric.log`) builds 𝒜_N from the vector fields on monomials, removes the
non-harmonic part with K = |x|²Δ ⪰ 0 (which commutes with 𝒜_N), and diagonalises. Floating point; residuals below
10⁻¹³.

- N = 2: λ_min(𝒜₂|ℋ_m) = 6m for m = 1, …, 6. This equals the coherent upper bound and the pair bound
  (m/4)·24 = 6m, which coincide at N = 2. So at two copies λ_min = 6m exactly for every m (**proved**: the two bounds
  agree).
- N = 3: λ_min = 15.5, 30, 45.5, 60 for m = 1, …, 4.
  - The coherent upper bound is 15.5m.
  - The value 30 at m = 2 matches the −½ eigenvalue of M₃ in `OBSTRUCTIONS.md` line 426: 31 − 2·½.
  - The data fit 15.5m − ⌊m/2⌋ (**numerical**, m ≤ 4; conjectural pattern only). The bottom grows linearly, as
    κ₃ = 0 predicts.

## 4. Status summary

| claim | status |
|---|---|
| Open part = {N ≥ 5, m ≥ 27}; (iv) is the sharp per-pair bound and fails exactly there | proved |
| Lemma 1 (exact coherent Rayleigh quotient at every m) | proved; exact check N ≤ 3 |
| Theorem 1 (two-sided bound, λ_min/m² → κ_N) | proved |
| κ_N ≤ 0 for N ≥ 2 (explicit qubit zero, padded) | proved, exact |
| κ_N = 0 numerically for N = 2..6 (no negative skew J found) | numerical |
| Corollary 3: large-m blocks at N ⇔ skew endpoint at N; open part ⇔ full endpoint | proved (given README §3 Prop. S, cited) |
| λ_min(𝒜₂|ℋ_m) = 6m for all m | proved |
| λ_min(𝒜₃|ℋ_m) = 15.5m − ⌊m/2⌋ | numerical (m ≤ 4), conjectured pattern |
| Explicit m₀ with blocks m ≥ m₀ PSD for all N | not obtainable without proving the endpoint |

Files (all in `/home/user/MAJOR/lemma/agentZ/`): `coherent_exact.py`, `kappa_numeric.py`, `blocks_numeric.py`,
`logs/*.log`, `.gitignore`. The user's repository was not modified; nothing was committed.
