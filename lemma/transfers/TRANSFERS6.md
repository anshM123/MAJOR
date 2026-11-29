
# TRANSFERS6: literature extraction for q_k(t,C) ≥ 0 (conjecture M_k)

Scope: literature extraction only. No proofs or calculations are added here. Quoted text was taken from pdftotext output of the files named in each section and, for formulas, checked against rendered page images where noted.

Notation: q_k(t,C) = Σ_{J⊆[k]} (−t)^{|J|} ‖Tr_J C‖²_F. Tomar uses this form. Bharti–Gajjala–Haug (BGH, arXiv 2607.24479) write q_k(α,C) = Σ_J α^{|J|} ‖Tr_J C‖²_2 with α = −t, so their α corresponds to Tomar's −t. Both use the same underlying object.

Sources:
- [T1] T. S. Tomar, "Undistillability of Werner states from three, four and five copies", Zenodo, local copy tomar_werner_copies.pdf (15 pp.).
- [T2] Same, supplement tomar_werner_supp.pdf (7 pp.).
- [BGH] K. Bharti, R. Gajjala, T. Haug, arXiv:2607.24479, local copy 2607.24479.pdf.
- [FHPV] T. C. Fraser, F. Huber, B. Pozsgay, I. Vona, arXiv:2607.24309, local copy.
- [FGP] J. Fu, L. Gao, S.-J. Park, arXiv:2607.21367, local copy.
- [SC] Z. Song, L. Chen, arXiv:2607.23416, local copy.
- [WZ] T. Wu, Q. Zou, arXiv:2608.02647, local copy.
- [Bra] S. Bravyi, arXiv:quant-ph/0301014 (fetched 2026-11-29, local copy /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/rw/bravyi/bravyi.pdf).
- [Kly] A. Klyachko, arXiv:quant-ph/0409113 (fetched, local copy /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/rw/klyachko/klyachko.pdf, 47 pp.).
- [CS06] B. Collins, P. Sniady, arXiv:math-ph/0402073 (fetched, local copy /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/rw/cs/cs.pdf).
- [Haar] arXiv:2307.08956, "Introduction to Haar Measure Tools in Quantum Information" (fetched, local copy /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/rw/haar/h.pdf).

## Part A. Tomar [T1], Section 9 ("Many copies"), verbatim from pdftotext

Formula glyphs are as extracted. Rendered pages 11-12 of tomar_werner_copies.pdf were checked for the definition of a_j, Lemma 9.1 with its proof, rows, (I1)-(I3) and the Theorem 9.2 proof up to "smallest slack". Those rendered parts agree with the extracted text. Pages 13-15 (rest of Theorem 9.2, Proposition 9.3) were not rendered.

9. Many copies
For more copies we combine the inequalities proved so far. Each of them can be applied to disjoint
groups of copies, and averaging over the positions of the groups turns it into a linear inequality in
 0 of rank at most two on (Cd )⊗k put
averaged partial-trace norms. For C =
k −1 ∥ TrJ C∥2F
aj (C) = ( ) ∑ (0 ≤ j ≤ k),
∥C∥2F
j
∣J∣=j
k
so that a0 = 1 and qk (t, C) = ∥C∥2F ∑j=0 (kj )(−t)j aj (C). We call (a0 (C), … , ak (C)) the profile of C .
Lemma 9.1. Let f (X) = ∑J⊆{1,…,m} cJ ∥ TrJ X∥2F be nonnegative for every operator X of rank at most
two on every product H1 ⊗ ⋯ ⊗ Hm of finite-dimensional spaces. Let C be an operator of rank at
most two on a product H1 ⊗ ⋯ ⊗ Hk of finite-dimensional spaces, let g1 , … , gm ⊆ {1, … , k} be disjoint
and nonempty, and put gJ = ⋃i∈J gi . (a) ∑J cJ ∥ TrgJ C∥2F ≥ 0. (b) If R ⊆ {1, … , k} is nonempty and
disjoint from all gi , then ∑J cJ (∥ TrgJ C∥2F + ∥ TrgJ ∪R C∥2F ) ≥ 0.
Proof. (a) Let W be the set of factors outside g1 ∪ ⋯ ∪ gm , and write C = ∑w,w′ Cww′ ⊗ ∣w⟩⟨w′ ∣ in a
product basis of the factors in W . Each Cww′ = (I ⊗ ⟨w∣) C (I ⊗ ∣w′ ⟩) has rank at most two, and it acts
on the product of the groups, each group taken as one factor. No factor in W is traced, so
∥ TrgJ C∥2F = ∑w,w′ ∥ TrgJ Cww′ ∥2F for every J , and the sum in (a) equals ∑w,w′ f (Cww′ ) ≥ 0.
(b) Let D be the dimension of the factors in R taken together, and write C = ∑x,y ∣x⟩⟨y∣ ⊗ Cxy in a
basis of these factors. For a unit vector ξ put Cξ = (⟨ξ∣ ⊗ I) C (∣ξ⟩ ⊗ I) = ∑x,y ξx ξy Cxy , an operator of
rank at most two on the other factors. For the uniform measure on unit vectors, E ξx ξy ξx′ ξy′ =
(δxy δx′ y′ + δxx′ δyy′ )/(D(D + 1)) [CS06]. Hence, for every set S of factors disjoint from R,
 2
D(D + 1) E ∥ TrS Cξ ∥2F = ∑ TrS Cxx + ∑ ∥ TrS Cxy ∥2F = ∥ TrS∪R C∥2F + ∥ TrS C∥2F .
F
x x,y
Applying (a) to each Cξ and averaging over ξ gives (b). □
The inequality in (b) is again of the form required of f , with R as one more factor. So (b) may be
applied repeatedly, with disjoint sets R1 , … , Rp .
d ⊗k
Now let C act on (C ) , and place the groups gi and the sets Rl uniformly at random among the
disjoint subsets of {1, … , k} with prescribed sizes ri = ∣gi ∣ and sl = ∣Rl ∣. Every union of some of these
sets is then a uniformly random subset of its size. The expectation of each norm ∥ TrS C∥2F that
occurs is therefore a∣S∣ (C) ∥C∥2F , and the inequality becomes ∑j rowj aj (C) ≥ 0, where rowj is the
coefficient of S j in
p
row(S) = ( ∑ cJ S ∑i∈J ri ) ∏ (1 + S sl ).
J l=1
We call ∑i ri + ∑l sl , which is at most k , the size of the row.
As inputs we use the following inequalities for operators X of rank at most two on products of finite-
dimensional spaces. The theorems that are stated for equal local dimensions extend to unequal ones
by the embedding of Lemma 2.3(a).
(I1) ∣ Tr X∣2 ≤ 2∥X∥2F , because ∣ Tr X∣ ≤ ∥X∥1 ≤ 2 ∥X∥F for rank at most two.
2 2 2 1 2
(I2) ∥ Tr1 X∥F + ∥ Tr2 X∥F ≤ 2∥X∥F + 2 ∣ Tr X∣ , which is q2 (1/2, X) ≥ 0 [FGP26, FHPV26, SC26,
BGH26].
(I3) ∥ Tr1 X∥2F − ∥ Tr2 X∥2F ≤ 2∥X∥2F − 12 ∣ Tr X∣2 [CR25, Theorem 2].
(I4) q3 (1/2, X) ≥ 0, which is Theorem 1.2.
(I5) q4 (79/160, X) ≥ 0 and (I6) q5 (9/20, X) ≥ 0, from Sections 6 and 7.
On groups of sizes r1 , r2 , … the polynomials ∑J cJ S ∑i∈J ri of these inputs are 2 − S r1 ,
2 − S r1 − S r2 + 12 S r1 +r2 , 2 − S r1 + S r2 − 12 S r1 +r2 and ∏i (1 − tS ri ) with t = 1/2, 79/160 and 9/20. By (I1) and
Lemma 9.1(a), every profile also satisfies 0 ≤ aj ≤ 2.
Fix k and X > 0, and put bj = (kj )(−X/k)j , so that qk (X/k, C) = ∥C∥2F ∑j bj aj (C). A certificate consists
of rows row(i) of size at most k and rationals yi ≥ 0. With r = b − ∑i yi row(i) ,
∑ bj aj = ∑ yi ∑ rowj aj + ∑ rj aj ≥ r0 + 2 ∑ min(0, rj ),
(i)
j i j j j≥1
because every row is nonnegative on profiles, a0 = 1 and 0 ≤ aj ≤ 2. We call the right-hand side the
slack of the certificate. If it is nonnegative, then qk (X/k, C) ≥ 0 for every C of rank at most two on
(Cd )⊗k .
Theorem 9.2. Let d ≥ 2 and let C be an operator of rank at most two on (Cd )⊗k . Then
qk (11/(5k), C) ≥ 0 for every k ≥ 6, and qk (56/(25k), C) ≥ 0 for every k ≥ 9.
Proof. We describe the case X = 11/5; the numbers for X = 56/25 follow in brackets (†, V11).
For 6 ≤ k ≤ 11 [9 ≤ k ≤ 13] there is an exact certificate for each k .
For 12 ≤ k ≤ K with K = 1010 [14 ≤ k ≤ K with K = 5450] we use only rows of size at most J = 12
[14], which Lemma 9.1 makes valid for every k ≥ J . A single limit certificate is built for the
objective (−X)j /j! = limk→∞ bj , truncated at degree J , and its slack is computed exactly at every
such k . Where it is negative, a certificate for that k replaces it. The coefficients of degree j > J ,
which no row reaches, are bounded through (kj )(X/k)j ≤ X j /j! and 0 ≤ aj ≤ 2.
j
For k > K we use (kj )(X/k)j − X j /j!
≤ Xj! j(j−1)
2k , where the difference has the favourable sign for
odd j . The slack at k is therefore at least the slack of the limit certificate for the limiting
objective, minus the bound for the degrees above J , minus E2 /k with E2 = ∑2≤j≤J, j even X j /(j − 2)!.
The choice of K keeps this positive.
The smallest slack over all k is 1.80 × 10−5 [8.8 × 10−7 ]. □
For k = 6 and k = 7 the linear program gives the slightly larger thresholds 0.368683 … and
0.318076 …, which are roots of explicit polynomials and carry exact certificates (†, V12). Theorem 1.5
follows from Theorem 9.2.
The constant 11/5 is about 4.6 times log φ ≈ 0.481, the common limit of kηk and kγk for the bounds of
9
[QGWG24] and [BGH26]. As k grows, the constants of Theorem 9.2 can be pushed up to 9/4 = 5 ⋅ 20 ,
a limit set by the five-copy input, but not beyond.
Proposition 9.3. (a) For every ε ∈ (0, 1/200] there is Kε such that qk (t, C) ≥ 0 for every k ≥ Kε , every
t ∈ [0, 9(1 − ε)/(4k)], every d and every C of rank at most two on (Cd )⊗k . For 10−4 ≤ ε ≤ 1/200 one can
take Kε = 47. (b) No certificate built from the rows of Lemma 9.1 and the inputs (I1)–(I6) proves
qk (t, ⋅) ≥ 0 for any t > 9/(4k).
Proof. (a) Put τ = 9/20, ρ = 1 − ε and x = 5τ ρ. As formal power series in S ,
xS k
) = ε + ρ (1 − τ S)5 Ek (S), Ek (0) = 1, (1 −
k
r
and the coefficient of S in log Ek = ∑r≥1 βr S r vanishes because x = 5τ ρ. Expanding eβS =
i
∑i≥0 e−β βi! (1 + S r )i writes Ek , modulo S k+1 , as a mixture of products ∏r (1 + S r )ir with weights
∏r e−βr βrir /ir !. These weights are nonnegative when every βr ≥ 0, and this holds for 2 ≤ r ≤ k
whenever k ≥ 40 and ε ≤ 1/200. We check it in exact rational arithmetic for r ≤ 300 and with an
explicit bound beyond (†, V13). Each term with ∑r rir ≤ k − 5 is the row of (I6) on five single copies
with ir sets Rl of size r. A Chernoff bound shows that the remaining terms change ∑j bj aj by at most
21177 (8/5)−k , using 0 ≤ aj ≤ 2. Hence ∑j bj aj ≥ ε − 21177 (8/5)−k at t = x/k , which is positive for large
k (†, V13). Lemma 2.3(b) covers the smaller values of t.
(b) The vector a = (1, 49 , 0, … , 0) satisfies every row. At this point only the constant and linear
coefficients of a row contribute, and since every base polynomial has a positive constant coefficient,
a factor 1 + S s can only increase the value. With n1 groups of size one, the base polynomials of (I6),
9 ⋅ 4 n = 1 − n1 ≥ 0, 1 − 79 ⋅ 4 ⋅ 4 > 0 and 1 − 1 ⋅ 4 ⋅ 3 > 0, and those of (I1)–
(I5) and (I4) are at least 1 − 20
9 1 5 160 9 2 9
(I3) are at least 2 − 89 > 0. The vector also satisfies 0 ≤ aj ≤ 2. But there ∑j bj aj = 1 − 49 kt < 0 for
t > 9/(4k), so no certificate exists. □

## Part A2. Tomar [T1], Section 2 (reduction, Lemma 2.2, Lemma 2.3, Corollary 2.4), verbatim

L((Cd )⊗3 ) of rank at most two.
Lemma 2.2. (a) For product operators, qk (t, ⨂m Cm ) = ∏m q1 (t, Cm ), where q1 (t, X) = ∥X∥2F − t∣ Tr X∣2 .
(b) If α < −1/2, then ρ(d, α) is three-copy distillable. (c) If EP3 (d) holds, then ρ(d, α) is three-copy
undistillable for all α ∈ [−1/2, 1].
Proof. (a) The partial trace of a product over J is the product of the traces of the factors in J and the
remaining factors. So the sum over J factorizes.
(b) Let P be a rank-two projector and let e ⊥ e′ be unit vectors in Cd . Then q1 (t, P ) = 2 − 4t and
q1 (t, ∣e⟩⟨e′ ∣) = 1. By (a), the rank-two operator C = P ⊗ ∣e⟩⟨e′ ∣ ⊗ ∣e⟩⟨e′ ∣ has q3 (t, C) = 2 − 4t, which is
negative for t = −α > 1/2, so ρ(d, α) is three-copy distillable by Theorem 2.1.
(c) This is the case k = 3, t = 1/2 of Corollary 2.4 below. □
Theorem 1.1 therefore follows from EP3 (d) for all d ≥ 3, which is Theorem 1.2 for equal local
dimensions. Zero padding extends this to arbitrary H1 , H2 , H3 .
For more than three copies we use the following monotonicity, in the dimension and in the
parameter. Write Φ = ∑i,j ∣ii⟩⟨jj∣ for the unnormalized maximally entangled projector of one copy.
With ψC = vec C one has qk (t, C) = ⟨ψC ∣(I − tΦ)⊗k ∣ψC ⟩.
Lemma 2.3. Let k ≥ 1 and 0 ≤ t′ ≤ t < 1. (a) If qk (t, C) ≥ 0 for every C of rank at most two on (CD )⊗k ,
then the same holds on (Cd )⊗k for every d ≤ D. (b) If qk (t, C) ≥ 0 for every C of rank at most two on
(Cd )⊗k , then qj (t′ , C) ≥ 0 for every j ≤ k and every C of rank at most two on (Cd )⊗j .
Proof. (a) For an isometry ι : Cd → CD the operator C ′ = ι⊗k C ι∗⊗k has the same rank as C , and
TrJ C ′ = ι⊗(k−∣J∣) (TrJ C) ι∗⊗(k−∣J∣) , so qk (t, C ′ ) = qk (t, C).
(b) First let t′ = t. For a unit vector u, the operator C ⊗ ∣u⟩⟨u∣⊗(k−j) has rank at most two, and the
argument of Lemma 2.2(a) shows that its value of qk (t, ⋅) is qj (t, C)(1 − t)k−j . Hence qj (t, ⋅) ≥ 0 for
j ≤ k . Now let t′ < t. Write I − t′ Φ = (t′ /t)(I − tΦ) + (1 − t′ /t)I and expand the j -fold tensor power. The
term with I − tΦ on a set S of copies contributes a positive multiple of
⟨ψC ∣(I − tΦ)⊗S ⊗ I∣ψC ⟩ = ∑x,y q∣S∣ (t, Cxy ), where Cxy are the matrix elements of C over the copies
outside S in a product basis. Each Cxy has rank at most two, so every term is nonnegative. □
Corollary 2.4. If qk (t, C) ≥ 0 for some t ∈ [0, 1) and every C of rank at most two on (Cd )⊗k , then ρ(d, α)
is k -copy undistillable for every α ∈ [−t, 1].
Proof. For −t ≤ α ≤ 0, Lemma 2.3(b) gives qk (−α, ⋅) ≥ 0, and Theorem 2.1 applies. For α > 0 every
term of qk (−α, C) is nonnegative. □

## Part A3. Tomar [T1], intro statements of Theorem 1.5, the bound table, and prior bounds

proof [Ano26] settled the qutrit case d = 3 with a quartic moment relaxation and an exact rational
certificate, and Wang's dimension lifting [Wan26] turns that certificate into three-copy
undistillability for α ≥ −(d + 5)/(5d + 1), a bound that tends to −1/5 as d → ∞. For three or more
copies, the first bound independent of d is Theorem IV.2 of [QGWG24]: ρ(d, α) is k -copy undistillable
for α ≥ −ηk , where ηk is the zero in (0, 1) of 1 + (1 − t)k − (1 + t)k . For k ≥ 4 the best such bound was
α ≥ −γk [BGH26, Corollary 9.3], with γk > ηk ; both kηk and kγk tend to arsinh(1/2) = log φ ≈ 0.481.

Theorem 1.3. Let d ≥ 2. The state ρ(d, α) is four-copy undistillable for every α ∈ [−79/160, 1] and
five-copy undistillable for every α ∈ [−9/20, 1].
Theorem 1.4. The qutrit state ρ(3, α) is four-copy undistillable for every α ∈ [−0.4979, 1], and five-
copy undistillable for every α ∈ [−0.47, 1].
Theorem 1.5. Let d ≥ 2. For every k ≥ 6 the state ρ(d, α) is k -copy undistillable for every
α ∈ [−11/(5k), 1], and for every k ≥ 9 it is k -copy undistillable for every α ∈ [−56/(25k), 1].
Since 79/160 and 9/20 exceed 1/3, Theorem 1.3 provides, in every dimension d ≥ 3, intervals of NPT

Table 1. Proven bounds: ρ(d, α) is k -copy undistillable for α at or above the entry. For k ≤ 3 the entry
is the threshold; for k ≥ 4 the threshold lies between −1/2 and the entry. Section 9 gives slightly
better bounds at k = 6, 7 and, through Proposition 9.3, for k ≥ 47. An entry at or above −1/d adds
nothing, since ρ(d, α) is PPT for α ≥ −1/d; for qutrits this happens from k = 7 on, and a dash marks
these entries.
copies k every d ≥ 2 qutrits, d = 3
1, 2, 3 −1/2 −1/2
4 −79/160 −0.4979
5 −9/20 −0.47
6 −11/30 −11/30
7, 8 −11/(5k) —
k≥9 −56/(25k) —
The inequalities for three, four and five copies are proved with variants of the quartic moment
relaxation of [Ano26]. Because C has rank at most two, it lifts to a pair of unit vectors, and qk
becomes linear in their fourth moments. The variables of the relaxation are these moments after
twirling, its constraints are positive semidefinite blocks and linear equalities that all physical

## Part A4. Tomar [T2], supplement: certificate records for Section 9 (verbatim)

the same margin
V11a Theorem 9.2 with X = 11/5: one k = 6, … , 11 – Sec.
exact slack certificate for each k 9
V11b Theorem 9.2 with X = 11/5: a limit rows of size at most 12; k ≤ 1010; – Sec.
certificate, checked at every k of 829 single-k certificates 9
its range, and a certificate for
single k where its slack is negative
V11c Theorem 9.2 with X = 11/5: a tail k > 1010 – Sec.
bound 9
V11d Theorem 9.2 with X = 56/25: the k = 9, … , 13; rows of size at most 14; – Sec.
same scheme k ≤ 5450; 4286 single-k certificates 9
V11e Theorem 9.2, both values of X last intervals [1155, ∞) and [2361, ∞); – Sec.
again: a checker that rebuilds smallest slacks 1.8 × 10−5 and 2.0 × 9
every row from its label, and an 10−4
independent construction with
interval tails
V12 Thresholds at k = 6, 7 (Section 9), 0.36868338597 … and 0.31807646831 … – Sec.
the smallest positive roots of 9
explicit polynomials: exact
parametric certificates (identity as
polynomials, root isolation, positive
multipliers on an isolating
interval), checked again by a
ID Statement checked Parameters Method Used
in
checker that rebuilds every row
from its label
V13a Proposition 9.3, the coefficients: 2 ≤ r ≤ k , k ≥ 40, ε ≤ 1/200 partly interval Sec.
βr ≥ 0, in exact rationals for r ≤ 300
arithmetic 9
and in interval arithmetic beyond,
and βr against a 50-digit series of
log Ek
V13b Proposition 9.3, the constants: the 21176.3 < 21177 at z = 8/5; k = 40, ε = partly interval Sec.
Chernoff constant and an 1/500 arithmetic 9
assembled certificate; every
number of rows V13a and V13b re-
derived with independent code

## Part B. Rank-two / quantum-marginal statements

### B1. Bravyi, quant-ph/0301014 (fetched; §1, eqs. (1)-(2))

Setting: mean-field states (ρ(1),…,ρ(n)) of pure states on (C²)^{⊗n}. Quoted: "Denote λ(i) the lowest eigenvalue of i-th qubit's density matrix ρ(i). By definition, λ(i) ∈ [0, 1/2]. Then (ρ(1),…,ρ(n)) ∈ M_pure if and only if for each i in the range 1, 2, …, n one has λ(i) ≤ Σ_{j≠i} λ(j). (1)"

Mixed two-qubit case, quoted: "(ρ_A, ρ_B) ∈ M(λ) if and only if λ_A ≥ λ_4 + λ_3, λ_B ≥ λ_4 + λ_3, λ_A + λ_B ≥ 2λ_4 + λ_3 + λ_2, |λ_A − λ_B| ≤ min{λ_1 − λ_3, λ_2 − λ_4}. (2)" with λ_1 ≥ λ_2 ≥ λ_3 ≥ λ_4 the spectrum of ρ_AB.

Relevance: these are statements about local spectra of pure or mixed states on qubit tensor products. They do not treat a rank-two subspace or a rank-two operator C on (C^d)^{⊗k}. The paper contains no rank-two statement. Its eq. (1) is the rank-one (pure-state) polygon inequality.

### B2. Klyachko, quant-ph/0409113 (fetched; survey, §3.3 and §6)

§3.3.2, quoted: "Pure state ψ ∈ H_I with scalar univariant margins exists iff informational capacities of the components δ_i = log dim H_i satisfy polygonal inequalities δ_i ≤ Σ_{j≠i} δ_j."

§3.3.3, quoted: "Theorem (Higuchi et al. [19], Bravyi [7]). Pure N-qubit state ψ ∈ H_N, dim H = 2 with univariant margins ρ_i exists iff their minimal eigenvalues λ_i satisfy polygonal inequalities λ_i ≤ Σ_{j≠i} λ_j. (3.7)"

§3.3.4, quoted: "Theorem (Bravyi [7]). Mixed two-qubit state ρ_AB with spectrum λ_1 ≥ λ_2 ≥ λ_3 ≥ λ_4 and margins ρ_A, ρ_B exists iff minimal eigenvalues λ_A, λ_B of the margins satisfy inequalities λ_A ≥ λ_3 + λ_4, λ_B ≥ λ_3 + λ_4, λ_A + λ_B ≥ λ_2 + λ_3 + 2λ_4, |λ_A − λ_B| ≤ min(λ_1 − λ_3, λ_2 − λ_4). (3.8)"

§3.3.5, quoted: "Theorem (Higuchi [17]). Pure state ψ ∈ H_A ⊗ H_B ⊗ H_C with margins ρ_A, ρ_B, ρ_C exists iff the following inequalities holds …" (seven inequalities in the ordered marginal spectra λ*_1 ≤ λ*_2 ≤ λ*_3). Klyachko adds: "It takes 46 pages to prove this!"

§6.3, Theorem 6.3.1, quoted: "Let ρ_A, ρ_B be marginal states of spectra λ_1 ≥ … ≥ λ_n, µ_1 ≥ … ≥ µ_n … Then maximal spectral norm of states ρ_AB with margins ρ_A, ρ_B is given by max ‖ρ_AB‖_∞ = Σ_i min(λ_i, µ_i) = 1 − ½ Σ_i |λ_i − µ_i|. (6.9)"

§6.4, Theorem 6.4.1, quoted: "There exists state ρ_AB of two component system with given margins ρ_A, ρ_B and rk ρ_AB ≤ max(rk ρ_A, rk ρ_B). (6.12)"

Relevance: nothing here bounds Σ_i λ_max of the reductions of a rank-two C. The nearest items are the pure-state polygon inequalities (B1, B2) and the spectral-norm formula (6.9).

### B3. Rank-two partial-trace inequalities (the statements that do exist for rank ≤ 2)

[BGH] Theorem 1.1 (arXiv:2607.24479; checked against the rendered page 2, eq. (2)), quoted: "Sharp rank-two partial-trace inequality. Let U and V be finite-dimensional complex Hilbert spaces. If C ∈ L(U ⊗ V) and rank C ≤ 2, then ‖Tr_U C‖²_2 + ‖Tr_V C‖²_2 ≤ 2‖C‖²_2 + ½|Tr C|². (2) If dim U, dim V ≥ 2, the two constants are jointly sharp."

[BGH] eq. (3)-(4), quoted: "q_k(α,C) := Σ_{J⊆[k]} α^{|J|} ‖Tr_J C‖²_2. … The state ρ_α is k-copy distillable exactly when q_k(α,C) < 0 for some C of rank at most two." and "For k = 2, Equation (4) is exactly Equation (2). For k ≥ 3, it is not a formal consequence of the two-copy theorem."

[BGH] Proposition 2.2, quoted: "(Partial-trace criterion for k copies) … ρ_α is k-copy distillable if and only if there exists C ∈ L((C^d)^{⊗k}) with rank C ≤ 2 such that q_k(α,C) < 0."

[BGH] Corollary 9.3, quoted: "(Dimension-free k-copy interval) For every d ≥ 2, every k ≥ 2, and every α ∈ [−1,1]: α ≥ −γ_k ⟹ ρ_α^{(d)} is k-copy undistillable. (92)" and "On the other hand, ρ_α is k-copy distillable whenever α < −1/2." (γ_k as defined in BGH eqs. (85)-(86), not extracted here.)

[BGH] Corollary 9.4, quoted: "Let φ = (1+√5)/2. Then lim_{k→∞} kγ_k = arsinh(1/2) = log φ. (93)"

[BGH] Lemma 3.2 (Marginal contraction), quoted: "Let e_1, e_2 be orthonormal in U_1 ⊗ ⋯ ⊗ U_k … Then, for every J ⊆ [k], ⟨δ, (ρ_JQ ⊗ I_{J^c}) δ⟩ = ½ ‖Tr_J C‖²_2. (26)" This is the only "contraction" identity in BGH; it is an expectation identity in a fixed vector, not a rank-preserving contraction.

[FHPV] Theorem A (arXiv:2607.24309; checked against the rendered page 3 image fhpv_p3-03.png), quoted: "Let d_1, d_2, r be positive integers with 1 ≤ r ≤ d_1 d_2, and let C ∈ M_{d_1 d_2}(C) have rank at most r. Then ‖tr_1(C)‖²_F + ‖tr_2(C)‖²_F ≤ r‖C‖²_F + (1/r)|tr(C)|². (4)" Theorem A with r = 2 gives the same inequality as [BGH] eq. (2).

[FHPV] Lemma 6.4 (rank-one case, quoted): "For every x, y ∈ C^{d_1} ⊗ C^{d_2}, ‖tr_1(xy*)‖²_F + ‖tr_2(xy*)‖²_F ≤ ‖xy*‖²_F + |tr(xy*)|². (32)"

[FHPV] Theorem A is for all ranks r, so it is a candidate source for a k-copy analogue with r = 2 fixed. The fetched text states Theorem A only for the two-factor case.

[BGH] Theorem 6.1 (quoted): "Let C ∈ L(U ⊗ V) satisfy rank C ≤ 2. Then ‖Tr_U C‖²_2 + ‖Tr_V C‖²_2 ≤ 2‖C‖²_2 + ½|Tr C|². If dim U, dim V ≥ 2, the constants are jointly sharp." Same as (2).

[BGH] Lemma 2.1 (Rank-two duality), quoted: "For every X ∈ L(H), ‖X‖_{(2),2} = max_{rank Z ≤ 2, ‖Z‖_2 = 1} |⟨Z, X⟩_HS|. (14)" (Ky Fan-type norm, proof via von Neumann's trace inequality.)

Not found: a published rank-two marginal theorem bounding Σ_i λ_max of the single-party or (k−1)-party reductions of a rank-two C on (C^d)^{⊗k}. Klyachko's survey and Bravyi's paper do not contain one. Searched text: "rank", "two-dimensional", "subspace", "Theorem", "Lemma".

## Part C. Haar / random-vector averaging identities

### C0. Haar moment operator for a fixed unit vector, [Haar] Theorem 22 (fetched; rendered page labelled p. 13, file /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/rw/haar/h.pdf)

Quoted: "Theorem 22. Let d, k ∈ N. For all |φ⟩ ∈ C^d, the moment operator is a uniform linear combination of permutations: E_{U∼μ_H} [U^{⊗k} |φ⟩⟨φ|^{⊗k} U^{†⊗k}] = P^{(d,k)}_sym / Tr(P^{(d,k)}_sym), (95) with P^{(d,k)}_sym = (1/k!) Σ_{π∈S_k} V_d(π) and Tr(P^{(d,k)}_sym) = dim(Sym_k(C^d)) = binom(k+d−1, k)."

This is the moment of a fixed unit vector for general k, stated in the Haar tutorial. It is an average over unitaries applied to |φ⟩, so it is the Haar-random pure-state moment. The tutorial's proof does not treat the uniform measure on unit vectors separately. The rendered page also confirms eq. (94): (Tr(O) − d^{-1} Tr(FO))/(d²−1) 𝟙 + (Tr(OF) − d^{-1} Tr(O))/(d²−1) F.

### C1. Unit-vector second moment, as used in Tomar [T1] Lemma 9.1(b)

Quoted from [T1], proof of Lemma 9.1(b): "For the uniform measure on unit vectors, E ξ_x ξ_y ξ̄_{x′} ξ̄_{y′} = (δ_{xy} δ_{x′y′} + δ_{xx′} δ_{yy′}) / (D(D+1)) [CS06]. Hence, for every set S of factors disjoint from R, D(D+1) E ‖Tr_S C_ξ‖²_F = ‖Tr_{S∪R} C‖²_F + ‖Tr_S C‖²_F."

Here C_ξ = (⟨ξ|⊗I) C (|ξ⟩⊗I) and D is the dimension of the factors in R. The source is cited as [CS06]. I checked the fetched Collins–Śniady text (math-ph/0402073, 26 pp.). It contains Weingarten integrals for U(d) and no statement of this unit-vector moment. The moment is therefore cited from Tomar, not verified against [CS06]. [Haar] Section 4 (Psym projector, Theorem 16) gives the symmetric-projector form; its eq. (93)-(94) is the Haar twirl of a two-copy operator O, not the unit-vector average. A search for an independent source of the unit-vector form gave no direct statement.

### C2. Haar twirl on two copies, [Haar] eq. (91)-(94) (fetched)

Quoted: "E_{U∼μ_H} U^{⊗2} O U^{†⊗2} = (Tr(O)+Tr(FO))/(d(d+1)) · (I+F)/2 + (Tr(O)−Tr(FO))/(d(d−1)) · (I−F)/2 (93)" and its simplified form "(Tr(O) − Tr(FO)/d)/(d²−1) I + (Tr(OF) − Tr(O)/d)/(d²−1) F (94)." Notation as in [Haar]: F is the swap, P_sym, P_asym the symmetric and antisymmetric projectors.

### C3. Use in the local papers

- [T1] Lemma 9.1(b): averaging a rank-two C over unit vectors on a block R, giving the identity in C1. Lemma 9.1(a) is the same as "every term in the sum is nonnegative" over product bases of the untraced factors.
- [T1] Lemma 2.2(a): q_k(t, ⊗_m C_m) = Π_m q_1(t, C_m), with q_1(t,X) = ‖X‖²_F − t|Tr X|². This is the product rule used in Lemma 2.3(b).
- [BGH] Lemma 3.2 (above, eq. (26)).
- [Haar] C0 (Theorem 22, moment of a fixed vector) and C2 (twirl); no Schmidt-number or 2-positivity application in the fetched text.

A web search for Haar second-moment identities used in Schmidt-number or 2-positivity arguments returned general pages (k-positivity under orthogonal symmetries, arXiv:2306.00654; Schmidt-number witnesses, arXiv:2511.12887) and no explicit statement of the unit-vector moment applied to k-positivity. Those pages were not fetched in full.

## Part D. Recursion in k, per-copy constants, and points to watch

1. Tomar [T1] Lemma 2.3(b), quoted: "If q_k(t,C) ≥ 0 for every C of rank at most two on (C^d)^{⊗k}, then q_j(t′,C) ≥ 0 for every j ≤ k and every C of rank at most two on (C^d)^{⊗j}." Proof for t′ = t, quoted: "For a unit vector u, the operator C ⊗ |u⟩⟨u|^{⊗(k−j)} has rank at most two, and the argument of Lemma 2.2(a) shows that its value of q_k(t,·) is q_j(t,C)(1−t)^{k−j}. Hence q_j(t,·) ≥ 0 for j ≤ k." Proof for t′ < t: expansion of I − t′Φ = (t′/t)(I − tΦ) + (1 − t′/t)I. The constant losses here are the factors (1−t)^{k−j} (monotone, no loss in sign) and (t′/t), (1−t′/t) (nonnegative). No multiplicative constant loss in q is stated.

2. Tomar [T1] Lemma 9.1 and Theorem 9.2 combine copies by the profile a_j(C) and a linear program over rows. The statement "q_k ≥ c·q_{k−1}" does not appear. The only recursion in k is Lemma 2.3(b), and Section 9 uses explicit k-dependent certificates.

3. Tomar [T1] Theorem 9.2, quoted: "Let d ≥ 2 and let C be an operator of rank at most two on (C^d)^{⊗k}. Then q_k(11/(5k), C) ≥ 0 for every k ≥ 6, and q_k(56/(25k), C) ≥ 0 for every k ≥ 9."

4. Tomar [T1] Section 9 (verbatim text in Part A, line about "9/4 = 5 ⋅ 20"): the constant 11/5 is said to be about 4.6 times log φ. The extraction reads "9/4 = 5 ⋅ 20", with the glyph garbled. That page (13) was not rendered, so the exact glyphs are unchecked. Proposition 9.3(a) uses τ = 9/20 and x = 5τρ, which suggests the intended value is 5·(9/20).

5. Tomar [T1] Proposition 9.3(b), quoted: "No certificate built from the rows of Lemma 9.1 and the inputs (I1)–(I6) proves q_k(t,·) ≥ 0 for any t > 9/(4k)."

6. Per-copy constant losses, from the fetched text:
   - Lemma 2.3(b): no constant loss stated for the reduction from k to j copies except (1−t)^{k−j}.
   - Theorem 9.2 slack: the limit certificate is for (−X)^j/j! = lim_k b_j, with truncation at degree J = 12 (or 14), and the tail bound (k choose j)(X/k)^j ≤ X^j/j! and 0 ≤ a_j ≤ 2. The slack is at least "the slack of the limit certificate for the limiting objective, minus the bound for the degrees above J, minus E_2/k with E_2 = Σ_{2≤j≤J, j even} X^j/(j−2)!".
   - Smallest slack: "1.80 × 10^{-5} [8.8 × 10^{-7}]".
   - Proposition 9.3(a): "for every ε ∈ (0, 1/200] there is K_ε such that q_k(t,C) ≥ 0 for every k ≥ K_ε, every t ∈ [0, 9(1−ε)/(4k)], every d and every C of rank at most two. For 10^{-4} ≤ ε ≤ 1/200 one can take K_ε = 47."

7. Points to check against other sources (already found in the fetched text):
   - Sign convention: [T1] q_k(t,C) with (−t)^{|J|}; [BGH] q_k(α,C) with α^{|J|}, α = −t. Constants in Tomar (I2) and BGH (2) agree: ½|Tr C|².
   - [T1] Theorem 9.2 is stated "for every k ≥ 6" with X/k scaling; [BGH] Corollary 9.3 gives γ_k with γ_k > η_k (Tomar intro). The two bounds are compared in [T1] intro.
   - [BGH] remarks that the k = 2 inequality "is not a formal consequence" for k ≥ 3. This is a statement about the two-copy theorem not implying the k-copy case.

