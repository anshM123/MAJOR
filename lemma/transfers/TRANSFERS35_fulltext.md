# TRANSFERS35: full-text theorem extraction

Source: arXiv PDFs fetched from https://arxiv.org/pdf/<id> and converted with pdftotext. Statements below are copied from the extracted text. Where the text extraction garbled a formula, this is noted as "rendering uncertain" and the structure is given instead of a guessed exact formula.

---

## 1. arXiv:1310.0017, Brandão–Harrow, "Product-state Approximations to Quantum Ground States"

Full-text status: VERIFIED (PDF read).

**Theorem 3 (Basic product-state approximation).** G=(V,E) D-regular, n=|V|, ρ any n-qudit state. Then there exists a globally separable σ such that
E_{(i,j)∈E} ||ρ_{Q_iQ_j} − σ_{Q_iQ_j}||_1 ≤ 12 (d² ln d / D)^{1/3}   (eq. 6; exponent 1/3 read from the extracted text).

**Corollary 4.** For H = (2/(nD)) Σ_{(i,j)∈E} H_{ij} with ||H_{ij}|| ≤ 1 on d-dim qudits, there is a product state |φ⟩ with tr(Hφ) ≤ e_0(H) + 12 (d² ln d / D)^{1/3}   (eq. 7).

**Theorem 6 (Clustered, regular graph).** Partition V into blocks V_1..V_{n/m} of size m. Φ̄_G = average block expansion; Ī = average over blocks of I(V_i : V_{−i})_ρ. Then there is σ separable w.r.t. the partition (σ = Σ_z p_z σ_z, σ_z product over blocks) with
E_{(i,j)∈E} ||ρ_{ij} − σ_{ij}||_1 ≤ 9 (d² Φ̄_G Ī … )^{1/6} + (1/m-type terms) (eq. 8; **rendering uncertain**: the extracted text does not allow an exact reading of the power and the 1/D, 1/m, 1/n terms, so do not quote this bound exactly).

**Lemma 16 (Informationally complete measurement).** Exists a measurement Λ on d dimensions with ≤ d⁸ outcomes (extracted text; exact form in paper).

**Theorem 17 (quantum decoupling by conditioning).** ρ on Q_1..Q_n. For every integer t ≤ n−k there is an integer m ≤ t such that, with i⃗ = (i_1..i_k) and j⃗ = (j_1..j_m) random disjoint ordered subsets, and x⃗ the outcomes of Λ^{⊗m} on Q_{j⃗}, and ρ_{j⃗,x⃗} the post-measurement state:
E_{j⃗} E_{i⃗} E_{x⃗} || ρ^{i⃗}_{j⃗,x⃗} − ρ^{i_1}_{j⃗,x⃗} ⊗ … ⊗ ρ^{i_k}_{j⃗,x⃗} ||_2² ≤ 4 ln(d) (18d)^k k² / t   (eq. 20; the trailing "/t" is read from the extraction, treat as likely but verify in the PDF).
Note: the bound is in the 2-norm on the post-measurement state, after measuring m ≤ t random sites.

**Lemma 19 (Self-Decoupling, classical).** X_1..X_n arbitrary joint distribution, µ a distribution on [n], k < |supp µ|. Then
E_{0≤k'<k} E_{(a,b,c_1..c_{k'})∼µ^{∧(k'+2)}} I(X_a : X_b | X_{c_1}..X_{c_{k'}}) ≤ (1/k) E_{i∼µ} I(X_i : X_{−i}).   (eq. 33)
µ^{∧m} = sampling m times without replacement. Corollary 20 (derandomized): exists k' < k and distinct c's with the same bound for a single pair drawn from µ^{∧2}.
Lemma 21 (bipartite version) is the two-family analogue.

**Mapping to TRANSFERS34.** Lemma 19 and Corollary 20 are exactly the "conditioning on a few sites makes most pairs nearly uncorrelated" statement: the mutual information between a random pair, after conditioning on at most k others, is bounded by the average single-site mutual information divided by k. Theorem 17 is the quantum version: measuring m ≤ t sites makes k chosen sites nearly product. This is the right tool for the "random branches have nearly maximally mixed marginals" half, because it gives decoupling after conditioning, with error O(1/t) in the 2-norm, not an energy error.
**Failing hypothesis.** The main theorems require a D-regular interaction graph and an energy functional; our object is a projector onto a rank-2 subspace, not a Hamiltonian ground state. Theorem 17 gives approximate product only for the post-measurement state of the k sites, and the error scales with d^k, so it does not reach εN marginals without a further argument. The flag/cat structure is not controlled by it.

---

## 2. arXiv:2210.08680, Bergamaschi, "Improved Product-state Approximation Algorithms for Quantum Local Hamiltonians"

Full-text status: VERIFIED (PDF read). Lemma 5.1 exists and is the one referred to.

**Definition 5.1 (cut matrix).** D = CUT(S,T,d): D_{uv} = d·1[u∈S]1[v∈T].

**Theorem 5.1 ([FK99], classical).** For a real matrix J and ε>0: cut decomposition J = Σ_{k=0}^{s} D^{(k)} + W with width s = O(ε^{-2}), coefficient length O(||J||_F/n), error ||W||_{∞→1} ≤ ε n ||J||_F, and ||W||_F ≤ ||J||_F. Found in time 2^{Õ(ε^{-2})}/δ² (implicit).

**Theorem 5.2 (quantum cut decomposition).** H = Σ_{u,v} H_{uv} 2-local on qudits of local dimension d' = 2d = O(1) (a power of 2), J_{uv} = ||H_{uv}||_∞. Let H_D be the cut decomposition of width s = O(ε^{-2}). Then for all product states ρ = ⊗_u ρ_u: |Tr[(H − H_D)ρ]| ≤ ε n ||J||_F.

**Lemma 5.1 (Hamiltonian Weak Regularity Lemma).** In the context of Theorem 5.2: ||H − H_D|| ≤ ε · n ||J||_F (operator norm; proof uses the separable approximation Theorem 4.1 plus Schatten duality).

**Mapping to TRANSFERS34.** This is an additive-error regularity statement for a Hamiltonian, with number of parts depending only on ε (not on N), so it is not a decomposition of a state into subexponentially many branches. Its error is ε n ||J||_F, which is linear in n, so it cannot give branch separation at the εN scale without rescaling.
**Failing hypotheses.** (a) Hamiltonian form, not a projector; (b) qudit dimension must be a power of 2 (d' = 2d); (c) the bound is additive, not structural; (d) the number of cut terms is O(ε^{-2}), a constant, so it does not give the subexponential branch count we need, and the regularity conclusion does not include the "far apart" condition.

---

## 3. arXiv:0907.5391, Bény–Oreshkov, "General conditions for approximate quantum error correction and near-optimal recovery channels"

Full-text status: VERIFIED (PDF read). Published as PRL 104, 120501 (2010) (per TRANSFERS34; not re-checked).

**Definitions.** Fidelity-based distance d(N,M) := max_ρ d_ρ(N,M) = 1 − F(N,M), where F_ρ(N,M) = f((N⊗id)(ψ_ρ), (M⊗id)(ψ_ρ)) and f is the root fidelity (eq. 5; not the diamond norm).

**Theorem 1 (complementary duality).** If N̂, M̂^c are complementary to N and M respectively, then
max_R F(RN, M) = max_{R'} F(N̂, R' M̂^c).   (eq. 3)
Proof sketch in text: Uhlmann + minimax; the same holds for the complementary expression. **This resolves the conflict in TRANSFERS34: the complementary-channel statement IS in the full text (Theorem 1), not only in a search snippet.**

**Corollary 2 (approximate KL).** A code defined by projector P is ε-correctable under noise N iff
P E_i† E_j P = λ_{ij} P + P B_{ij} P  with  d(Λ + B, Λ) ≤ ε,
where Λ(ρ) = Σ_{ij} λ_{ij} Tr(ρ) |i⟩⟨j| and (Λ+B)(ρ) = Λ(ρ) + Σ_{ij} Tr(ρ B_{ij}) |i⟩⟨j|. Equivalently: exists a state ρ_0 with d(N̂E, Λ) ≤ ε, with λ_{ij} = ⟨i|ρ_0|j⟩.

**Corollary 3 (near-optimality, M^c a projection, M^{c2} = M^c).**
(1/2) d(N̂, N̂ M̂^c) ≤ min_R d(RN, M) ≤ d(N̂, N̂ M̂^c)   (eq. 7). Proof uses the triangle inequality, giving a factor 2.

**Mapping to TRANSFERS34.** Corollary 2 gives a checkable approximate-KL criterion: a region is "approximately correctable" (erasure leaves no logical information) iff the complementary channel is close to a constant channel. This maps to "random branch = marginals nearly maximally mixed" (complementary output independent of input) and "flag branch = a sharp logical observable survives" (complementary output depends on input). The factor-2 constant in Corollary 3 is the constant to carry.
**Failing hypothesis.** The criteria are on code correctability for a single channel and a fidelity-based distance; they say nothing about the marginals of individual branches of a rank-2 subspace, and the parameter ε is not controlled uniformly in region size (no εN scaling stated). Corollary 3 needs M^c to be a projection, which the erasure of a region does satisfy, but the mapping from our balanced rank-2 condition to a channel is not in the paper.

---

## 4. Shimizu–Miyadera, "Stability of quantum states of finite macroscopic systems against classical noises, perturbations from environments, and local measurements"

Full-text status: VERIFIED. arXiv:quant-ph/0203106 (v2, 24 Sep 2002). The arXiv abstract page lists journal reference PhysRevLett.89.270403 (confirmed). The other related paper quant-ph/0202096 ("Stability of quantum states of finite macroscopic systems", Shimizu, Miyadera, Ukena) was also fetched and not read in full.

**Claims (text, not numbered theorems).**
(i) If ⟨(δA)²⟩ ≤ O(V) for every additive A, the pure state is not fragile under any WCN or WPE (Γ = O(V)). Γ = decoherence rate, defined through the α=2 Rényi entropy growth, Eq. (3).
(ii) If some additive Â has ⟨(δÂ)²⟩ = O(V²), the state is fragile in some WCN/WPE (Γ ≃ λ² O(V²) g(k_0) + …; fragile if g(k_0) = O(V^{−1+δ}), δ>0). Fragility is Γ ~ K V^{1+δ}, Eq. (fragility definition).
(iii) A state (pure or mixed) has the cluster property (correlations ⟨δâ(x)δb̂(y)⟩ → 0, with finite-V effective size Ω(ε)≪V) iff it is stable against local measurements (condition |P(b;a) − P(b)| ≤ ε for large |x−y| whenever P(a) ≥ ε, Eq. (6)).
Symmetric ground state of a symmetry-broken model: ⟨δM̂²⟩ = O(V²), so it is an AFS, consistent with being a superposition of pure-phase vacua.

**Index p.** The paper does not define "index p" by name in the text read. Fröwis–Dür (1205.3048, Sec. 4.1) attribute the index p to Shimizu–Miyadera: a pure state is macroscopic if there is a local additive A with V_ψ(A) = O(N^p), p = 2.

**Mapping to TRANSFERS34.** Result (ii) is the cat-type criterion: an O(V²) variance on one additive observable makes the state fragile. Result (iii) is exactly the cluster property, so it gives the "clustering implies stability" direction needed for flag branches.
**Failing hypotheses.** Results are for pure states in the extensive-variance sense, and fragility is a dynamical (noise) notion, not a decomposition of a fixed rank-2 subspace; for a mixed balanced subspace, (i) and (ii) do not decide branch structure.

---

## 5. Fröwis–Dür, "Measures of macroscopicity for quantum spin systems", arXiv:1205.3048 (v2, 2012)

Full-text status: VERIFIED (PDF read).

**Definition 2(a).** A state ρ is macroscopic if there is A = Σ_{i=1}^N A^{(i)}, ||A^{(i)}||=1, with F(ρ,A) = O(N²). Effective size N^F_eff(ρ) = max_A F(ρ,A)/(4N) (eq. 7). Macroscopic if N^F_eff = O(N).
**Definition 2(b).** Grouping of N qubits into n = O(N) groups of O(1) qubits; N^F_eff(ρ) = max_A F(ρ,A)/(4n) = O(N) (eq. 20).
**Definition 3 (relative Fisher information for a superposition).** For |ψ⟩ = (|ψ_0⟩ + |ψ_1⟩)/√2, N^{rF}_eff(ψ) = N^F_eff(ψ) / [ ½N^F_eff(ψ_0) + ½N^F_eff(ψ_1) ] (eq. 21; denominator read from extraction, verify). Macroscopic superposition if N^{rF}_eff = O(N).
**Sec. 4.1, index p (quoted from Shimizu–Miyadera):** pure ψ macroscopic if some local A has V_ψ(A) = O(N^p), p=2. For pure states, F = 4·variance, so index p and Def. 2(a) coincide. Index q for mixed states: ||[A,[A,ρ]]||_1 = O(N^q).
**Proposition 2.** Under the stated assumptions (superposition structure, |ψ_1⟩ = U_1⊗…⊗U_n|ψ_0⟩, orthogonality o(1)), the measures satisfy implications (i)–(iv) between Björk–Mana, relative Fisher, index q and Fisher effective sizes (equivalences and implications as in the paper).

**Decomposition theorem.** NOT PRESENT. The paper contains no theorem saying "extensive variance implies superposition of macroscopically distinct branches". It assumes a superposition structure rather than deriving one.

**Mapping to TRANSFERS34.** Def. 2(b) with groups of O(1) qubits is the right macroscopicity notion for the code (local groups, extensive effective size); the relative Fisher information (Def. 3) measures how "cat-like" a superposition of two branches is. Using these, a branch with N^F_eff = O(N) and a pair of branches with small relative Fisher information would be the flag branches.
**Failing hypotheses.** Def. 3 needs a two-term superposition of (near-)orthogonal states; our rank-2 subspace is not a superposition of two product branches a priori, and the measure is for pure states.

---

## 6(a). Cluster / extremal decompositions

**Raggio–Werner, "Quantum statistical mechanics of general mean field systems", Helv. Phys. Acta 62 (1989) 980–1003.** Not on arXiv. A CORE copy is listed at https://core.ac.uk/download/296289524.pdf, but the download returned non-PDF content (pdftotext failed), so no theorem statement was extracted. **BLOCKED** (exact statement not extracted).

**Fannes symmetric-state cluster-decomposition result.** Search did not locate the paper. **BLOCKED** (not found).

**Bratteli–Robinson, Operator Algebras and Quantum Statistical Mechanics 2 (extremal decomposition of symmetric states).** Book (Springer), not on arXiv. **BLOCKED** (not fetched).

---

## 6(b). Local indistinguishability vs logical operators

### Bravyi–Hastings–Michalakis, "Topological quantum order: stability under local perturbations", arXiv:1001.0344

Full-text status: VERIFIED (PDF read). Journal ref not checked in this pass.

**TQO-1 (formal).** For any square A ∈ S(r), r ≤ L*, and any operator O_A on A: P O_A P = c P for some complex c.
**TQO-2 (formal).** For square A ∈ S(r) and B ∈ S(r+2) containing A and its nearest neighbours, with ρ_A = Tr_{A^c}(P) and ρ_A^{(B)} = Tr_{A^c}(P_B): the kernels of ρ_A and ρ_A^{(B)} coincide.
**Theorem 1.** If H_0 obeys TQO-1,2, then for J ≤ J_0 and V = Σ_{r≥1} Σ_{A∈S(r)} V_{r,A} with max ||V_{r,A}|| ≤ J e^{−μr}, the spectrum of H_0+V lies in the union of intervals I_k = {λ : k(1−c_1 J) − δ ≤ λ ≤ k(1+c_1 J) + δ}, k in the spectrum of H_0 (constants depend only on μ and D; δ as defined in the paper).

**Mapping.** TQO-1 is exactly "no local operator distinguishes or connects orthogonal ground states". Flag branches correspond to a local operator acting as a logical operator on a small region, so TQO-1 failing is the flag structure. Hypothesis that fails: this theorem is about stability of a gap under perturbation, not about decomposition of a subspace.

### Flammia–Haah–Kastoryano–Kim, "Limits on the storage of quantum information in a volume of space", arXiv:1610.06169 (v3, 2021)

Full-text status: VERIFIED (PDF read). Published version not checked.

**Definition 1.** A region A is δ-correctable on Π if there is a recovery R_B^{AB} with (B-part Bures-type bound) ≤ δ for all code states ρ_{AB} ∈ Π (eq. 12). Code distance d = largest integer such that every region |A| < d is δ-correctable.
**Definition 2.** A is (δ,ℓ)-correctable if the recovery acts on AB = ℓ-neighbourhood of A (eq. 13).
**Definition 6.** Operator U is logical if it commutes with Π.
**Theorem 3 (information–disturbance).** δ_ℓ(A) := min_ω sup_B(…) defined in eq. 14; sup over recoveries of the recovery error equals δ_ℓ(A) (eq. 15 style statement).
**Theorem 7 (correctable region avoids logical operators).** If A is (δ,ℓ)-correctable, then for any logical unitary U^{ABC}, the pull-back V^{BC} satisfies ||(U − V)Π|| ≤ 4√δ and ||Π(U − V)|| ≤ 4√δ (eq. 22).
**Theorem 8 (converse; no locality needed).** Given lattice AB = Λ: if for any logical unitary U^{AB} there is V^B with ||V|| ≤ 1 and ||(U−V)Π|| ≤ δ, ||Π(U−V)|| ≤ δ (eq. 23), then A is correctable with error set by δ.
**Lemma 15 (exact dichotomy, commuting projector code Π, ABC = Λ, dist(A,C) ≥ ℓ ≥ w).** The following are equivalent:
(i) TQO: for any O_A on A, ⟨φ|O_A|φ⟩ = ⟨ψ|O_A|ψ⟩ for any two ground states;
(ii) decoupling: I_ρ(A : CR) = 0 for all ρ ∈ Π;
(iii) error correction: exists R^{AB}_B with R(ρ_{BC}) = ρ_{ABC} for all ρ ∈ Π;
(iv) disentangling unitary U^B with U ρ U† = ω^{AB1} ⊗ ρ^{B2C} for all ρ ∈ Π;
(v) cleaning: for any unitary U preserving Π, exists V^{BC} with U|Π = V|Π.
(i) is the Knill–Laflamme condition.

**Mapping to TRANSFERS34.** Lemma 15 is the cleanest exact statement of the dichotomy we need: region A carries a logical observable (flag branch, TQO-1 fails, (i) fails, no recovery from BC) versus region A decoupled and correctable (random-branch marginals, (ii)/(iii) hold). Theorem 7 gives the approximate version with √δ scaling.
**Failing hypothesis.** Lemma 15 requires Π to be a commuting projector code and a fixed lattice decomposition with separation ℓ ≥ w. Our rank-2 balanced subspace is not assumed commuting. Theorems 7–8 do not assume commutation but give only √δ-type estimates on logical operators, not a branch decomposition.

---

## BLOCKED

- Raggio–Werner (1989) exact statements: CORE copy https://core.ac.uk/download/296289524.pdf returned non-PDF content.
- Fannes symmetric-state cluster paper: not located by search.
- Bratteli–Robinson vol. 2: book, not on arXiv; not fetched.
- Shimizu–Miyadera "index p" as a named definition: not found in quant-ph/0203106 text; attributed via Fröwis–Dür Sec. 4.1.
- Bergamaschi weak-regularity bound (Lemma 5.1) and Bény–Oreshkov eq. (7) and Brandão–Harrow eq. (8): formulas partly garbled in text extraction; structure given, exact constants not verified from rendered PDF pages.
