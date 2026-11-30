# agentSYM2: separability of the one-sided compressions Q_m, free sites, and Sym³ blocks

Labels: **[proved]** (argument here; the inputs it cites are taken as true), **[numerical]**, **[conjecture]**.
**[certificate]** marks an exact rational identity: the weights are exact rationals and the identity was checked in exact
arithmetic, but the block profiles of the product vectors were computed in floating point (they agree with the stated
rationals to 1e−14). Only `lemma/agentSYM2/` was written. Nothing was committed. No jobs are left running.

Setting: s = 2/5, W = 1 − s|Ω⟩⟨Ω| = 1 − 3sΦ on ℂ³_R ⊗ ℂ̄³_C, where Ω = Σ|jj⟩ and Φ = |Ω⟩⟨Ω|/3. The labs are R (range)
and C (co-range). Q_m = (P_m ⊗ I) W^{⊗m} (P_m ⊗ I) acts on H_R ⊗ H_C, with H_R = Sym^m(ℂ³) and H_C = (ℂ̄³)^{⊗m}, so that
q(C) = ⟨C|Q_m|C⟩. Lemma S (user, taken as true): Q_m ⪰ 0 for m ∉ {1, 3}.

The work was retargeted mid-run. The first part of the run (§5) addressed the conjecture of SYM.md, which Lemma S now
settles. §1–§4 answer the new tasks.

## 0. Verdict

1. **Q_m is separable across R | C for every m ∉ {1, 3}.**
   - Q_2 [certificate, with every profile also checkable by hand].
   - Q_5 [certificate].
   - All other m [proved from these two, §1.3].
   - PPT is automatic for every m [proved]: Q_m^Γ = (P_m ⊗ I)(1 − sF)^{⊗m}(P_m ⊗ I) ⪰ 0.
2. **Free sites [proved, given (1) and EP_k].** Let C have rank ≤ 2, k free sites, and any number of blocks of size
   ∉ {1, 3}. In each block the range, or the co-range, must be symmetric; this can be chosen block by block. Then
   q(C) is an average of q_k(C_x) over rank-≤2 contractions C_x on the k free sites. So EP_k ⇒ q ≥ 0, and the case
   **k ≤ 7 is covered** because EP_k is known there. With no free sites (k = 0) the conclusion holds at any rank.
3. **Sym³ blocks.**
   - Write A₃ = Q₃ + (1/25)P_e, where e = vec(P₃)/√10. Then A₃ is separable [certificate], A₃e = 0, and
     A₃ ⪰ (1/15)(1 − P_e).
   - Consequence [proved]: one Sym³ block, or one free site, together with any separable PSD rest gives
     q ≥ (17/375)·⟨C|1⊗R|C⟩ (resp. ≥ (1/5)·⟨C|1⊗R|C⟩) for rank ≤ 2, **without using EP**.
   - For several bad blocks, an LP of rank-2 inequalities (§3) certifies q ≥ 0 for up to 6 Sym³ blocks (no free sites),
     for 1 free site with ≤ 3 Sym³ blocks, and for 2 free sites with ≤ 1 Sym³ block.
     More cases follow by dissolving Sym³ blocks into free sites and using EP_k (Table 3).
4. Task (2), "separable + PSD remainder", is not needed: the remainder is 0.

## 1. Separability of Q_m

### 1.1 Reduction to a finite cone [proved]
- Q_m commutes with two groups that act locally across R | C:
  - u^{⊗m} ⊗ ū^{⊗m} for u ∈ U(3);
  - permutations of the C-lab sites, because x ∈ Sym^m lets one move a permutation of the R-sites onto the C-sites.
- Under U(3) × S_m the space H_R ⊗ H_C is multiplicity-free:
  - it decomposes as ⊕_λ (Sym^m ⊗ V̄_λ) ⊗ S_λ;
  - Sym^m ⊗ V̄_λ is multiplicity-free by Pieri. Its components are ν = (|β|, −β₂, −β₁), where β ⊂ λ has two rows
    and λ/β is a horizontal strip.
- So Q_m = Σ_b q_b P_b over blocks b = (λ, ν).
- Twirling T over U(3) × S_m is a local operation and maps product states to separable states:
  T(|x⟩⟨x|) = Σ_b p_b(x)/d_b · P_b, with p_b(x) = ⟨x|P_b|x⟩.
- Conversely, if Q_m is separable, then Q_m = T(Q_m) is a positive combination of twirled products.
- Hence **Q_m is separable ⇔ (d_b q_b)_b ∈ cone{(p_b(a⊗b))_b : a ∈ Sym^m, b ∈ H_C}.**
  This is an LP in #blocks variables: 5 for m = 2, 9 for m = 3, 16 for m = 4, 25 for m = 5.
- Scripts:
  - `sepcone.py` runs column generation with alternating eigen-steps over product vectors.
  - `sep_struct2.py` runs the LP over a fixed family of structured products, then solves the support system exactly
    in rationals.

### 1.2 Certificates
**Q₂** (`cert_m2.log`, exact weights). Blocks (λ, ν; q; dim):
- ((2), 0; 9/25; 1)
- ((2), adj; 0; 8)
- ((2), 27; 1; 27)
- ((1,1), 8; 2/5; 8)
- ((1,1), 10; 1; 10)

The decomposition is

    Q₂ = (126/5)·T(|22⟩⟨22| ⊗ |00⟩⟨00|) + (18/5)·T(|22⟩⟨22| ⊗ |σ⟩⟨σ|) + (48/5)·T(|11⟩⟨11| ⊗ |σ⟩⟨σ|)
         + (54/25)·T(|Φ_S⟩⟨Φ_S| ⊗ |Φ⟩⟨Φ|),

with σ = (|01⟩ − |10⟩)/√2 in the C-lab, Φ_S = (|00⟩ + |11⟩ + |22⟩)/√3 ∈ Sym², and Φ the same vector in the C-lab.
The profiles are:
- |22⟩⊗|00⟩: pure 27. Its weight (−2, 0, 2) is extremal.
- |22⟩⊗σ: pure 10 of λ = (1,1). The weight 2e₃ − e₁ − e₂ is not a root.
- |11⟩⊗σ: 2/3 on the 8 and 1/3 on the 10.
- Φ_S⊗Φ: 1/6 on ν = 0 and 5/6 on the 27.

The block identity is exact:
- 27 = 126/5 + (54/25)(5/6);
- 10 = 18/5 + (48/5)(1/3);
- 8·(2/5) = (48/5)(2/3);
- 9/25 = (54/25)(1/6);
- 0 = 0.

So Q₂ is separable. This is a **[proved]** statement, since every profile above is a weight or Clebsch–Gordan fact
that can be checked by hand.

**Q₅** (`cert_m5.log`) [certificate].
- The structured family has 13 056 products. Range factors are Dicke states and GHZ-type states. Co-range factors are
  products of local vectors from {0, 1, 2, ±, (0+1+2)/√3, Fourier}, with at most one singlet, ∧³ or Φ pair.
- The LP is feasible. On its support of 25 products, the 25 × 25 system is solved exactly in rationals, and all 25
  weights are strictly positive.
- The ν = 0 block, with eigenvalue 3/3125, is carried by a single product, GHZ₀₁₂ ⊗ |00000⟩, with weight 189/3125.

**Q₄**: column generation finds a decomposition (`sep_m4.log`) [numerical]. Q₄ is separable anyway by §1.3.

### 1.3 All m ∉ {1, 3} [proved from Q₂, Q₅]
- For m = Σ_j m_j with m_j ∈ {2, 5}: P_m = P_m(⊗_j P_{m_j}) and W^{⊗m} = ⊗_j W^{⊗m_j}. Hence
  Q_m = (P_m ⊗ I)(⊗_j Q_{m_j})(P_m ⊗ I).
- A tensor product of R|C-separable operators is separable. Conjugation by P_m ⊗ I acts on the R-lab only, so it
  preserves separability.
- Every m ∈ {2, 4, 5, 6, …} is of the form 2a + 5b.
- The mirror operator Q′_m = (I ⊗ P_m)W^{⊗m}(I ⊗ P_m), for a symmetric co-range, is separable by the lab swap
  plus complex conjugation (q(C†) = q(C)).
- This re-proves Lemma S (Q_m ⪰ 0) in a stronger form, given the two certificates.

### 1.4 PPT [proved]
- On ℂ³ ⊗ ℂ̄³, Φ^Γ = F/3. Hence W^Γ = 1 − sF ⪰ 0, and Q_m^Γ = (P_m ⊗ I)(1 − sF)^{⊗m}(P_m ⊗ I) ⪰ 0 for every m.
- So for m ∉ {1, 3}, Q_m is PPT. For m ∈ {1, 3} it fails only because Q_m itself is not PSD.
- A₁ := W + (1/5)Φ = 1 − Φ is separable: its partial transpose is 1 − F/3, the Werner state at the separable
  boundary ⟨F⟩ = 0.

## 2. Free sites [proved, given §1 and EP_k]

**Theorem B.**
- Let the N sites be split into k free sites F and blocks B_j with |B_j| = m_j ∉ {1, 3}.
- Let C satisfy, for each j, either P_{B_j}C = C (range symmetric on B_j) or CP_{B_j} = C (co-range symmetric on B_j).
- Then q_{N,2/5}(C) = Σ_i w_i ∫ dg · q_{k,2/5}(C_{i,g}), with w_i > 0. Here
  C_{i,g} = (⟨g·a_i| ⊗ 1_F) C (|g·b_i⟩ ⊗ 1_F) is the contraction of all blocks with product vectors from the
  certificates of §1, and rank C_{i,g} ≤ rank C.
- Hence:
  - rank C ≤ 2 and EP_k (rank ≤ 2) imply q ≥ 0. EP_k is known for **k ≤ 7** (thick-site budget; k ≤ 3 exactly).
  - k = 0 gives q ≥ 0 at any rank (the coordinator's corollary of Lemma S).
  - If EP_k holds at some higher rank r, then so does the block-extended statement.

*Proof.* The full form is W^{⊗k} ⊗ ⊗_j Q^{(′)}_{m_j}, up to reordering of sites. Insert the separable decompositions.
∎

**Scope.** Every C whose range (or co-range) is block-symmetric apart from ≤ 7 free sites is covered. Blocks of size 3
can be dissolved into 3 free sites each (§3).

## 3. Sym³ blocks (and free sites) under rank ≤ 2

**Structure [proved, plus A₃ separable as a certificate].**
- A "bad" block of size m ∈ {1, 3} has Q_m = A_m − b·P_e:
  - e = vec(P_m)/√D_m (normalized identity, with D₁ = 3 and D₃ = 10);
  - A_m e = 0 and A_m ⪰ κ(1 − P_e);
  - m = 1: b = 1/5, κ = 1, A₁ = 1 − Φ (separable, §1.4);
  - m = 3: b = 1/25, κ = 1/15 (the smallest other eigenvalue of Q₃), and A₃ is separable [certificate].
- The certificate for A₃: `cert_m3plus.log`, 8 products, exact weights 151/5, 74/5, 234/5, 18, 42, 6, 12, 6.
- Q₃ + cP_e is separable also for c = 0.1 and c = 0.3 (`sep_m3.py`, [numerical]).

**Single-block rank lemma.** For a rank-≤2 operator D with range in Sym^m:
|⟨e|D⟩|² = |Tr D|²/D_m ≤ (2/D_m)‖D‖² =: ε‖D‖², with ε = 2/3 (m = 1) and ε = 1/5 (m = 3).

**Theorem C [proved].** Let C have rank ≤ 2, one bad block, and a rest whose form R is separable and PSD (any good
blocks as in §2, without free sites). Write R = Σ_j |a_j b_j⟩⟨a_j b_j| and C_j for the corresponding rank-≤2
contractions. Then

    q ≥ Σ_j [κ‖C_j‖² − (κ+b)|⟨e|C_j⟩|²] ≥ (κ − (κ+b)ε)·⟨C|1⊗R|C⟩,

with κ − (κ+b)ε = 1/5 (free site) and 17/375 (Sym³). These are exactly the single-block constants of SYM.md §2.3. So
rank ≤ 2 controls the negative mode P_e through its trace weight, block by block, once the rest is contracted with
products.

**Several bad blocks: LP certificate [proved for the listed cases].**
- Let B be the set of bad blocks. For T ⊆ B put X_T = ⟨C|A^{⊗(B∖T)} ⊗ P_e^{⊗T} ⊗ R|C⟩ ≥ 0.
- Because A_i P_{e_i} = 0, q = Σ_T ∏_{i∈T}(−b_i) X_T exactly.
- Rank ≤ 2 gives two facts:
  - contracting B∖T and R with products: X_T ≤ (2/D_T)·⟨C|A^{B∖T} ⊗ 1_T ⊗ R|C⟩, with D_T = ∏_{i∈T} D_{m_i};
  - from 1 ⪯ A_i/κ_i + P_{e_i}: X_T ≤ (2/D_T) Σ_{S⊆T} X_S/κ_{T∖S}.
- Minimizing q/X_∅ under these linear constraints (`badLP.py`, `badLP_table.log`) gives the following.

Table 3. LP lower bound on q/X_∅. Rows: k free sites. Columns: t Sym³ blocks. Any number of good blocks may be added.
A value ≥ 0 means certified.

| k \ t | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 0.85 | 0.70 | 0.549 | 0.397 | 0.242 | **0.085** | −0.077 |
| 1 | 0.60 | 0.45 | 0.298 | **0.144** | −0.013 | … | | |
| 2 | 0.20 | **0.047** | −0.109 | … | | | | |
| 3 | −0.20 | … | | | | | | |

Combined coverage, with any good blocks added [proved, given the certificates and EP_k for k ≤ 7]:
- From the LP: t ≤ 6 when k = 0; t ≤ 3 when k = 1; t ≤ 1 when k = 2.
- From EP_{k+3t}, by dissolving each Sym³ block into 3 free sites (needs k + 3t ≤ 7):
  - t ≤ 1 when k ≤ 4;
  - t ≤ 2 when k ≤ 1;
  - t = 0 for k = 5, 6, 7.
- The LP is lossy: it fails at k = 3, t = 0, where EP₃ is true. A sharper rank inequality is the natural next step.

## 4. What this gives for the generic case
- The obstruction is now precisely the free sites. Every C has range in V^{⊗N}, which is the k = N case of Theorem B.
- So the block-symmetric results reduce EP_N to EP_k on the free part. For an induction one needs, for example:
  (i) an EP_k margin q_k ≥ μ_k‖C‖² for rank 2, which would let free sites enter the §3 LP as an indefinite "bad"
  group; or
  (ii) a structural step that makes ≥ N − 7 sites block-symmetric.
- Neither is available. Generic rank-2 C have no site symmetry, so this is a class result, not a reduction for generic
  C [conjecture: no cheap reduction].
- At s = ½ nothing here applies: Q_m is indefinite there (γ_{n,k}(½) alternates).

## 5. Earlier part of the run (task 1 of the original brief; superseded by Lemma S)
- **All-rank spectrum on symmetric range × arbitrary co-range** [numerical, exact rational eigenvalues]
  (`symrange_full.py`, `full_spectrum.log`).
  - The minimum over the charge-0 sector equals the bosonic g_n for n = 2, 4, 5, 6 (0, 1/50, 0.00096, 0.01216).
  - Non-bosonic blocks have strictly larger eigenvalues.
  - n = 1, 3 have the single negative eigenvalue −1/5 or −1/25 (the identity mode).
  - This agrees with Lemma S.
- **Identities [proved].**
  - dq_{n,s}(C)/ds = −Σ_l q_{n−1,s}(Tr_l C), and Tr_l preserves symmetric range.
  - On block (λ, ν) the eigenvalue of T₁ = Σ_l Tr_l†Tr_l is (n(n+2) + Cas_λ − Cas_ν)/(2n), where Cas is the gl₃
    Casimir. It follows from Tr_l†Tr_l|_{Sym} = ((n+2)/n)·P_{contraction,l} and the cross-Casimir.
  - Hence E_n(λ,ν) is determined by one-step transfer weights N(λ → λ − □; ν) via
    E_n′(s) = −Σ N·E_{n−1}, with data in `transfer_n*.log`. I did not find a closed form for N in general. For
    β₂ = 0 it is N = n·(dim S_{λ′}/dim S_λ)·∏_r(c − ν_r + r)/(n·∏_{r≠i}(c − l_r − 1)) [numerical fit only].
- Original tasks 3–4 (s = ½, generic case) were not pursued after the retarget, except for the remark in §4.

## 6. Files (all in `lemma/agentSYM2/`)
- `sepcone.py`: builds Q_m, the block projectors and the twirled-product cone, and runs column generation.
  Logs: `sep_m4.log`; the m = 5 column-generation run was stopped in favour of the structured LP.
- `sep_struct2.py`: structured-product LP plus exact rational solve on the support. Logs: `cert_m2.log`,
  `cert_m3plus.log` (A₃ = Q₃ + P_e/25), `cert_m5.log`.
- `sep_m3.py`: Q₃ + cP_e for c ∈ {0.04, 0.1, 0.3}.
- `badLP.py`, `badLP_table.log`: §3 LP.
- `symrange_full.py`, `label_spectrum*.py`, `transfer*.py`, `tsplit.py`, `factor_E.py`, `moments.py`, `roots.py`,
  `fitN*.py`, `lab*.log`, `transfer_n*.log`, `tsplit*.log`, `full_spectrum.log`: §5.
