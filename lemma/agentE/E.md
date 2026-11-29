# Agent E: the map route at a = 5/6 (Conjecture MP)

All scripts are in this folder. Numerics are floating point and use alternating least-eigenvector minimisation from
random complex starts (`lib.py`). They are used only to find mechanisms. "Proved" means a complete argument is written
out here. Nothing was committed.

Notation. On one qutrit:
- D(X) = Tr(X) I and T is the transpose;
- F = (5D − id − 2T)/12 and TF := T∘F = (5D − 2id − T)/12;
- E = (3D − id)/12 (entanglement breaking, E ⪰ D/6) and W = (D − T)/2, with Choi(W) = P_anti and
  W(X) = ½ Σ_{i<j} A_ij X A_ijᵀ, A_ij = E_ij − E_ji. So F = E + W/3;
- G = F − D/6 = (3D − id − 2T)/12;
- Φ_S := T_S∘F^{⊗n}, and MP(n) is the statement Φ_S(ρ) ⪰ 6^{−n} Tr ρ for all S.

MP₂(n) is the statement that every Φ_S is two-positive. For S = all copies it is n-copy undistillability of ρ_F.

## 0. Literature (route 2): nothing applies directly

- MP implies NPT bound entanglement. By [MRW, Thm 4] the existence of any tensor-stable positive map that is neither
  completely positive nor completely copositive is equivalent to NPT bound entanglement. So no published theorem can
  imply MP unless it already settles the open problem. I found none that does.
- Park and Youn, arXiv:2306.00654, characterise k-positivity of every single O(d)-covariant map aD + b id + cT, and
  the Schmidt number of every O⊗O-invariant state. This covers the one-copy facts used below (F completely positive;
  TF two-positive and not three-positive). It says nothing about tensor products.
- The one-symmetry-class extension, arXiv:2602.09860 (symplectic group), proves PPT² inside its class. Neither paper
  treats tensor powers.
- Filippov–Magadov (qubit Pauli maps) and Theorem 7.18/7.19 cover real planes. On a real plane both halves of 𝒫_{5/6}
  are completely positive qubit maps. The restriction of F is the Pauli map with normalised eigenvalues
  (−3/7, 1/7, −3/7); that of TF is (−3/7, −1/7, −3/7), which lies on the boundary of the CP tetrahedron. So MP without
  the margin is trivial on inputs supported on real planes at every copy: the output is block diagonal, and each block
  is a product of CP qubit maps. This is consistent with the minimisers being real products.

## 1. Reformulations (proved, elementary)

**R1.** MP(n) ⟺ for every state ρ, every partial transpose of F^{⊗n}(ρ) − 6^{−n} Tr ρ I is PSD. So MP(n) holds
trivially on inputs that are PPT across the relevant cut, and its whole content is that F^{⊗n} sends NPT inputs to PPT
outputs with a margin.

**R2 (peeling through G).** F ⊗ Φ_S − 6^{−n−1} D^{⊗(n+1)} = G ⊗ Φ_S + (D/6) ⊗ (Φ_S − 6^{−n}D^{⊗n}). Hence

    MP(n) and GP(n) ⟹ MP(n+1),   where GP(n): G ⊗ Φ_S is positive for all S.

The same holds with TG = T∘G on the new copy.

**R3 (GP is a qubit-reference statement).** Since Σ_{i<j} A_ij X A_ijᵀ = Tr(X)I − Xᵀ, we have

    G(X) = (1/12) Σ_{i<j} A_ij (2X + Xᵀ) A_ijᵀ.

So (G⊗Φ)(ρ) = (1/12) Σ_p (Λ ⊗ Φ)(ρ_p), where ρ_p = (A_p ⊗ I)ρ(A_p ⊗ I)ᵀ lives on (plane p) ⊗ rest and Λ = 2id + T on
the plane. For an input on one plane, the other two terms land on the orthogonal third basis vector with the factor
3Φ(⟨k|ρ|k⟩). Hence, for positive Φ:

    G ⊗ Φ ⪰ 0  ⟺  Λ_{1/3} ⊗ Φ ⪰ 0 on C² ⊗ (inputs),   Λ_c := (1 − c) id₂ + c T₂.

Facts about the set of good c:
- The c for which Λ_c ⊗ Φ_S ⪰ 0 holds for all S form an interval. It is symmetric about ½, because the global
  transpose exchanges (c, S) with (1 − c, S^c).
- MP₂ is the statement at the end points c ∈ {0, 1}. GP is the statement at c = 1/3. So MP₂ ⟹ GP. This is the
  coordinator's "MP₂ at m plus MP at m gives MP at m + 1", with the hypothesis weakened to one interior point of the
  segment.
- Λ_{1/3} is the Pauli map (1, 1/3, 1). It is positive, but neither CP nor coCP.

**Numerics.** GP(n) holds for n ≤ 3 (every S) and for n = 4 (S of size 0, 1, 2 tested), with least value exactly 0.
See `t1_basic.py` and `t6_gp4.py`. The zeros are the real-x zeros of G. So GP has no slack: like MP₂, it is a corner
statement.

## 2. Entanglement annihilation with margin at two copies (Lemma C2, proved)

**Lemma C2.** For every state ρ on C³ ⊗ C³, the operator (F ⊗ F)(ρ) − I/36 is separable. Hence so are all its partial
transposes, T_S∘F^{⊗2}(ρ) − I/36. In particular F ⊗ F is entanglement annihilating.

*Proof.* Write F⊗F − D⊗D/36 = G⊗F + (D/6)⊗G.
- (D/6 ⊗ G)(ρ) = (I/6) ⊗ G(ρ₂) is a product of PSD operators, since G(xx*) ⪰ (3 − 1 − 2)/12 = 0.
- By R3, (G⊗F)(ρ) = (1/12) Σ_p (Λ ⊗ id)[(id_p ⊗ F)(ρ_p)], with ρ_p ⪰ 0 on 2 ⊗ 3.
- (id₂ ⊗ F)(ρ_p) is PPT, because its partial transpose is (id₂ ⊗ TF)(ρ_p) and TF is two-positive. A PPT state on 2 ⊗ 3
  is separable (Horodecki), so (id₂ ⊗ F)(ρ_p) = Σ α_k ⊗ β_k.
- Then (Λ⊗id) of it is Σ (2α_k + α_kᵀ) ⊗ β_k, again separable. ∎

**Induction attempt.** Define:
- C(n): F^{⊗n}(ρ) − 6^{−n} I is fully separable for every state ρ;
- D(n): (id₂ ⊗ F^{⊗n})(σ) is fully separable (across R | 1 | … | n) for every σ, with R a qubit.

Then **C(n) ∧ D(n) ⟹ C(n+1)**, by the same proof with F^{⊗n} in place of F (the map Λ acts on R only). C(n) for every n
implies MP for every n, so it would give NPT bound entanglement.

**Where it breaks.**
- D(1) is true: F is 2-entanglement breaking.
- D(n) implies PPT of (id₂ ⊗ F^{⊗n})(σ) across R | rest, that is, two-positivity of (TF)^{⊗n}: n-copy undistillability
  of ρ_F. So D is as hard as the target, and it has zero slack.
- Peeling D(n+1) costs a reference doubling. Splitting F = E + W/3 on one copy, the E-term reduces to D(n), but the
  W-term needs (id₄ ⊗ F^{⊗n}) with a four-dimensional reference R ⊗ plane. Already at n = 1, (id₄ ⊗ F) has entangled
  outputs (Choi(F) is entangled). So the termwise induction for D fails at its first step.
- **Evidence (weak).** At the zeros of two-positivity of TF⊗TF (minimisers of MP₂ at m = 2), the outputs
  Z = (id₂⊗F⊗F)(xx*) still pass the second DPS level, i.e. a PPT two-copy symmetric extension of R
  (`t3_mp2min.py`, `t4_D2.py`, `dps.py`; the required noise is t* ≈ 1e−7).
- Level 3 was not completed: the machine's shared memory limit killed the run.

## 3. Termwise expansions: exact failure points (numerical values; rational guesses in brackets)

Every natural one-copy expansion has a negative term:

| term | least output eigenvalue | consequence |
|---|---|---|
| G ⊗ G | −1/72 | F = D/6 + G cannot be iterated |
| G ⊗ W | −0.020833 (−1/48) | GP cannot be peeled with F = E + W/3 |
| G ⊗ E ⊗ W | −0.0052083 (−1/192) | " |
| G ⊗ W ⊗ F | −0.0086806 (−5/576) | " |
| G ⊗ TW ⊗ F | −0.017361 (−5/288) | " |
| TF ⊗ W ⊗ W | −0.0138889 (−1/72) | MP at n = 3, S = {1}: Q⊗Q term negative |
| TF ⊗ W^{⊗3} | −0.0069444 (−1/144) | |
| TF^{⊗2} ⊗ W^{⊗2} | −0.0057870 (−5/864) | |
| TF ⊗ id₂, TF ⊗ id₃ | 0, −1/18 | TF is 2-positive, not 3-positive |

`t1_basic.py`, `t2.py`, `t5_absorb.py`, `t7_m3.py`.

**General barrier (proved; it holds at every a < 1).**
- Pulling a copy out through rank-two Kraus operators (W, or F) multiplies the reference dimension by 2.
- Two pulls need four-positivity of the remaining factor, and on qutrit outputs four-positivity is complete
  positivity.
- For every completion 𝒫_a = F_a + T∘F_a with a < 1, T∘F_a is not CP. Otherwise F_a would be CP and coCP, and then 𝒫_a
  would be completely positive, which needs a ≥ 1.
- So every two-step Schmidt-number bookkeeping of this kind fails at every a < 1, not only at the corner a = 5/6. The
  slack in a cannot repair it.

## 4. Margin absorption (n = 3 works; it breaks at n = 4)

For S = {1}, expand only the copies outside S: TF ⊗ F^{⊗m} = Σ_k (TF ⊗ Q^{⊗k} ⊗ E^{⊗(m−k)}) up to ordering. Each
E-copy can be stripped by the EB argument:
- (E⊗Ψ)(ρ) = Σ σ_j ⊗ Ψ(ρ_j);
- this is ⪰ (λ/6) Tr ρ if λ = λ_min(Ψ) ≥ 0, and ⪰ (λ/4) Tr ρ if λ < 0 (λ_max of E-outputs is 1/4).

So λ_min ≥ Σ_k C(m,k) 3^{−k} c_k w_k^{m−k}, where c_k = λ_min(TF ⊗ W^{⊗k}) and w_k = 1/6 or 1/4 according to the sign of
c_k.
- **n = 3, S = {1}.** The bound is 1/216 + 0 + c₂/9. It is positive iff c₂ > −1/24, and numerically c₂ = −1/72.
  This gives λ_min ≥ 1/324 = (2/3)·6^{−3}.
- **Reduction.** MP-positivity at n = 3 for every S (|S| = 2 by the global transpose) reduces to the single 27-dim
  inequality λ_min(TF ⊗ W ⊗ W) > −1/24. I did not prove it rigorously. The crude plane-compression bound gives only
  min λ_min(TF ⊗ id₃) = −1/18, which is not enough.
- This is not new as a positivity statement, since Theorem 7.13 already gives positivity of 𝒫_{5/6}^{⊗3}. It is
  recorded as a mechanism.
- **n = 4.** The same bound is −6.4·10^{−4} for |S| = 1, and +1.3·10^{−4} for |S| = 2 if one is allowed
  c(TF²⊗W) = 0. That value is MP₂, which is unproved. `t5_absorb.py`.
- **Why it cannot scale.** Absorbing a negative term t^{|A|}λ_A E^{⊗A^c}⊗I_A uses E^{⊗n} ⪰ e_min^{|A|} E^{⊗A^c}⊗I_A
  (proved, by repeated measure-and-prepare). The number of negative terms grows binomially, so any budget split of
  E^{⊗n} needs Σ_k C(n,k)(tω/e_min)^k ≤ 1, which fails for large n at every t > 0. And the λ_max/λ_min ratio of
  E-outputs (3/2 per copy) makes the crude version fail already at n = 4. The bound has to be per-copy
  multiplicative, and the per-copy remainder G is not tensor-closed (G⊗G < 0).

## 5. Husimi/kernel picture of 𝒫_a (route 3; proved, negative)

𝒫_a has no spin-1 part. So ⟨Y, 𝒫_a^{⊗n} X⟩ = ∫∫ f_X(u⃗) 𝒦(u⃗, v⃗) f_Y(v⃗), where:
- f_X(u⃗) = ⟨u⃗|X|u⃗⟩ ≥ 0, with real product unit vectors u⃗ ∈ (S²)^n;
- 𝒦 is unique up to components with some copy of degree l ∉ {0, 2}.

A pointwise nonnegative choice of 𝒦 exists exactly when 𝒫_a^{⊗n} is real measure-and-prepare, i.e. entanglement
breaking. That forces a ≥ 1. So positivity for a < 1 must use that f_X ranges over Husimi functions of PSD operators,
not over all nonnegative functions.

The l ≤ 2 P-function of a pure one-copy y is never nonnegative: it needs c₂ = 5c₀, against the bound c₂ ≤ 2c₀. So
P-function duality covers only output test vectors that are thick at every copy (κ ≤ 2/5), and these are exactly the
ones Section 7 already treats as free.

## 6. Summary against the barriers

- **Decomposability.** Lemma C2 and the C/D induction produce separable outputs. They are not decomposable
  certificates of the maps, so they are not excluded by Proposition 7.3. But the inductive step needs D(n), which
  contains ρ_F-undistillability.
- **Fixed blocks.** Everything that closes for all n in this analysis is a corner statement (MP₂, GP, D(n): least
  value 0 at products of a one-copy zero with real products). Every expansion with slack (R2, Section 4) has a negative
  term from the first copy where two W-type factors meet.

## 7. Bottom line

Proved:
- R1–R3;
- Lemma C2 (two-copy entanglement annihilation with the exact margin 1/36, for every partial transpose);
- the implication C(n) ∧ D(n) ⟹ C(n+1);
- the every-a barrier of Section 3;
- the Husimi no-go of Section 5.

Reduced: MP-positivity at n = 3 (with λ_min ≥ (2/3)6^{−3}) to one 27-dimensional numerical bound.

Not achieved: any every-n statement. Every route found reduces to a qubit-reference (two-positivity-type) statement
for (TF)^{⊗n}, which is ρ_F-undistillability.
