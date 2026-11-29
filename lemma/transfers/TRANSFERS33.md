# TRANSFERS33: coherence-vs-population bounds, PPT/SEP fidelity ceilings, n-copy fidelity bounds, and the number (1+√2)/4

Literature extraction only. No calculations. Quotes are verbatim from fetched text (pdftotext of arXiv PDFs; layout-flattened math rewritten only where marked, with no change of content).
Downloads (untrusted, not executed): /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit33/
Context: Faisal arXiv:2611.34921, Lemmas 5-6: K = |<00|τ|11>| ≤ (p00 p01 p10 p11)^{1/4} for two-qubit outputs τ of separable filterings of ρ^{⊗n}, giving Bell fidelity ≤ (1+√2)/4. Question: can bounds of this type be had without a product factorisation of the source map?

---------------------------------------------------------------------------------------------------

## 1. Coherence vs. populations for X-states / separable states / PPT states

### 1a. Yu & Eberly, quant-ph/0503089, "Evolution from entanglement to decoherence of bipartite mixed 'X' states"
- X-state, eq. (17): ρ_AB = [[a,0,0,w],[0,b,z,0],[0,z*,c,0],[w*,0,0,d]], "where a + b + c + d = 1."
- "For the X state defined in (17), concurrence [38] can be easily computed as
  C(ρ_AB) = 2 max{0, |z| − √(ad), |w| − √(bc)}."
  [So for an X-state: separable (C = 0) iff |w| ≤ √(bc) and |z| ≤ √(ad). In Faisal's labels w = <00|τ|11>, b = p01, c = p10: the PPT/separability condition is K ≤ √(p01 p10).]

### 1b. Hu (?) et al., arXiv:1202.0157, "Relations between entanglement, Bell-inequality violation and teleportation fidelity for the two-qubit X states"
- Positivity alone: "the anti-diagonal elements w and z satisfy |w|² ⩽ ad, |z|² ⩽ bc. (2)"
  [So positivity gives K ≤ √(p00 p11); the separability/PPT condition swaps in the other pair, K ≤ √(p01 p10).]

### 1c. Gühne & Seevinck, arXiv:0905.1349, "Separability criteria for genuine multiparticle entanglement" (THE GEOMETRIC-MEAN-OF-POPULATIONS FORM AND ITS PROOF TECHNIQUE)
- "Observation 4. (i) For fully separable three-qubit states, the following inequalities hold:
  |ρ1,8| ≤ (ρ2,2 · ρ3,3 · ρ4,4 · ρ5,5 · ρ6,6 · ρ7,7)^{1/6} (5)" and a companion (6) obtained by substitution.
- "(ii) Eq. (5) and Eq. (6) are connected via the substitution ρ2,2 ρ3,3 → ρ1,1 ρ4,4. ... Combining such substitutions, one also obtains new separability criteria, e.g. |ρ1,8| ≤ (ρ2,2 · ρ3,3 · ρ5,5 · ρ8,8)^{1/4}."
- PROOF METHOD (no product factorisation of any map; only convexity + pure-product equality): "Proof. The proof is essentially the same as before, using the concavity of more generalized functions [9]. The inequalities (5,7) are equalities for pure fully separable states. The substitutions as in Eq. (6) can be made, since ρ2,2 ρ3,3 = ρ1,1 ρ4,4, etc. holds for any pure fully separable state."
- The "before" (Observation 1 proof): "First, note that for two positive linear functions f(x) and g(x) the function h = √(fg) is concave, that is, h[rx1 + (1 − r)x2] ≥ rh(x1) + (1 − r)h(x2) for any mixing ratio r [9]. Consequently, the function √(ρ2,2 ρ7,7) + √(ρ3,3 ρ6,6) + √(ρ4,4 ρ5,5) − |ρ1,8| is concave in the state, since it is a sum of concave functions of the matrix entries (the absolute value is convex). So it suffices to prove its positivity for pure biseparable states, then mixtures of these will inherit the bound."
  [Two-qubit transcription of the same technique (not stated in the paper, structural only): for a pure product state |a>|b>, |ρ14|² = ρ11ρ44 = ρ22ρ33, and the geometric mean of the four diagonal entries is concave, so K ≤ (p00 p01 p10 p11)^{1/4} holds for every SEPARABLE two-qubit state τ by exactly this argument. This is the literature route to a Faisal-type Lemma 5 that needs no factorisation of the source map, BUT it needs τ itself separable (convex hull of products). It does not apply to a τ obtained by filtering an entangled ρ^{⊗n}.]

### 1d. Seevinck & Uffink, arXiv:0710.5326, "Partial separability and entanglement criteria for multiqubit quantum states"
- Full separability, N = 4 (eq. 66): "max{|ρ1,16|², |ρ2,15|², ..., |ρ8,9|²} ≤ min{ρ1,1 ρ16,16, ρ2,2 ρ15,15, ..., ρ8,8 ρ9,9} ≤ 1/256, ∀ρ ∈ D_4^{4-sep}."
  [Same structure: for fully separable states every anti-diagonal coherence squared is bounded by EVERY anti-diagonal population pair; geometric-mean forms are weaker consequences.]

### 1e. PPT / separable two-qubit Bell-fidelity ceiling 1/2
- Rains, quant-ph/9809082, "Lemma 2. Let σ be a p.p.t. state on a space V ⊗ V. Then F(σ) ≤ 1/dim V."
  Proof: "F(σ) = Tr(Φ+(V)Φ+(V)† σ) = Tr((Φ+(V)Φ+(V)†)^Γ σ^Γ). But (Φ+(V)Φ+(V)†)^Γ = (1/dim V) Σ_{i,j} |ij><ji|, and thus has eigenvalues of absolute value at most 1/dim V. So Tr((Φ+(V)Φ+(V)†)^Γ σ^Γ) ≤ (1/dim V) Tr(σ^Γ) = 1/dim V."
- M. & P. Horodecki, quant-ph/9708015 (reduction criterion), eq. (38): "f(ρ) ≤ 1/N for any separable ρ" (f = fully entangled fraction); the same holds for every state satisfying the reduction criterion (eq. (36): "Trρ P_ψ ≤ Trρ_A ρ^ψ_A").
- Verstraete & Verschelde, quant-ph/0203073, Theorem 1: "Given a mixed state of two qubits ρ with negativity equal to N and concurrence equal to C, then its fidelity F is bounded above by F ≤ (1+C)/2 ≤ (1+N)/2." Proof: "F ≤ Tr|ρ^Γ| = (1 + N)/2." Also: "the fidelity is always larger then 1/2 if the negativity exceeds (√2−1)/2."
  [Per-state bound: F ≤ Tr|ρ^Γ|/2, i.e. half the trace norm of the partial transpose. This is the single-copy form of the multiplicative n-copy bound in 2b.]

---------------------------------------------------------------------------------------------------

## 2. n-copy fidelity bounds under SEP / PPT operations in terms of a per-copy quantity

### 2a. Rains, quant-ph/9809082, "An improved bound on distillable entanglement"
- "Theorem 3. Let T be a p.p.t. superoperator with output dimension K and associated fidelity operator F_T. Then −1/K ≤ F_T^Γ ≤ 1/K". Proof: "Tr(F_T^Γ ρ) = Tr(F_T ρ^Γ) = Tr(Φ+(K)Φ+(K)† T(ρ^Γ)) = Tr(Φ+(K)Φ+(K)† (T^Γ(ρ))^Γ) = Tr((Φ+(K)Φ+(K)†)^Γ T^Γ(ρ)). Since −(1/K) ≤ (Φ+(K)Φ+(K)†)^Γ ≤ (1/K), and T^Γ(ρ) is a density operator, the result follows."
- Theorem 2 proof: "for any p.p.t. superoperator T : (V_A ⊗ V_B)^{⊗n} → V ⊗ V, we have F_T(σ^{⊗n}) ≤ 1/dim V. But the image of a p.p.t. operator under a p.p.t. superoperator is p.p.t., since T(ω)^Γ = T^Γ(ω^Γ)". "Theorem 2. For any state ρ and any p.p.t. state σ on the same bipartite Hilbert space, D_Γ(ρ) ≤ S(ρ||σ)."
- Non-additivity (abstract): "in contrast to the earlier bounds, the new bound is not additive in general. We give an example of a state for which the bound fails to be additive". "Since B_Γ is certainly subadditive, we can regularize to a stronger bound".
- "It is not too difficult to see that any separable superoperator is also p.p.t., and thus any 2-local superoperator is p.p.t."

### 2b. Rains, quant-ph/0008047, "A semidefinite program for distillable entanglement" (THE KEY PER-COPY / NO-FACTORISATION BOUND)
- "Theorem 3.1. For any state ρ and any positive integer K, F_Γ(ρ; K) = max_F Tr(Fρ), (3.4) where F ranges over Hermitian operators such that 0 ≤ F ≤ 1, −1/K ≤ F^Γ ≤ 1/K. (3.5)" (F_Γ(ρ;K) = max fidelity over all p.p.t. operations into C^K ⊗ C^K.)
- "Theorem 3.3. For any state ρ ∈ H(V ⊗ W) and any positive real number K, F_Γ(ρ; K) = min_{D∈H(V⊗W)} Tr(ρ − D)_+ + (1/K) Tr|D^Γ|. (3.22)"
- "Theorem 4.2. For any states ρ1 and ρ2, and any K, K′ > 0, F_Γ(ρ1; K′) F_Γ(ρ2; K/K′) ≤ F_Γ(ρ1 ⊗ ρ2; K) ≤ F_Γ(ρ1; K/Tr|ρ2^Γ|). (4.1)" Proof of the upper half: "let D be dual optimal for F_Γ(ρ1; K/Tr|ρ2^Γ|). Then, taking D′ = D ⊗ ρ2, ..."
- "Corollary 4.5. For any K > 0 and any state ρ, min(1, 1/K) ≤ F_Γ(ρ; K) ≤ min(1, Tr|ρ^Γ|/K). (4.8)"
  [Applied to ρ^{⊗n} with K = 2 this is a bound on the Bell fidelity of ANY p.p.t. (hence any separable) output of ρ^{⊗n} by (Tr|ρ^Γ|)^n/2, proved with no product structure of the map; the per-copy quantity is Tr|ρ^Γ|, multiplicative because the partial transpose of ρ^{⊗n} is (ρ^Γ)^{⊗n}. Only useful at small n since it grows with n.]
- "Corollary 4.4. For all K > 0, any state ρ, and any p.p.t. state ρ′, F_Γ(ρ ⊗ ρ′; K) = F_Γ(ρ; K)."
- "Corollary 4.6. For any pair of states ρ1, ρ2, D_Γ(ρ1) + D_Γ(ρ2) ≤ D_Γ(ρ1 ⊗ ρ2) ≤ D_Γ(ρ1) + log2 Tr|ρ2^Γ|." "Remark 1. Subtracting D_Γ(ρ1) from the inequality, we obtain the bound D_Γ(ρ) ≤ log2 Tr|ρ^Γ| of [5]."
- Isotropic states, Lemma 4.9: "If f ≤ 1/d, then for all K > 0, F_Γ(I_d(f); K) = 1/K." "Remark. In particular, we have F_Γ(I_d(f); d) = max(1/d, f); the fidelity of an entangled isotropic state cannot be increased by p.p.t. operations."
- "Theorem 4.13. For any states ρ and σ, D_Γ(ρ) ≤ S(ρ||σ) + log2 Tr|σ^Γ|. (4.53)"

### 2c. Wang & Duan, arXiv:1605.00348, "Nonadditivity of Rains' bound for distillable entanglement"
- Rains bound (refined form): "R(ρ) = min S(ρ||τ) s.t. τ ≥ 0, Tr|τ^{T_B}| ≤ 1. (1)"
- PPT relative entropy: "E_{R,PPT}(ρ) = min S(ρ||σ) s.t. σ, σ^{T_B} ≥ 0, Tr(σ) = 1. (2)" "E_{R,PPT}(ρ) equals to R(ρ) for every two-qubit state ρ [27]".
- "Theorem 1 There exists a two-qubit state ρ such that R(ρ^{⊗2}) < 2R(ρ). Meanwhile, E_R^∞(ρ) < R(ρ)."
- SDP bound E_W: "W(ρ) = max Tr ρR_AB, |R_AB^{T_B}| ≤ 1, R_AB ≥ 0. (6)"; E_M: "E_M(ρ) = − log M(ρ) = − log max Tr P_AB V_AB, s.t. Tr|V_AB^{T_B}| = 1, V_AB ≥ 0, where P_AB is the projection onto the support of ρ." Abstract: "We then introduce an additive semidefinite programming lower bound (E_M) for the asymptotic Rains' bound".

### 2d. Eggeling, Vollbrecht, Werner & Wolf, quant-ph/0104095, "Distillability via protocols respecting the positivity of partial transpose"
- "Theorem 1 Any NPT state, i.e., state with not positive partial transpose, is distillable via PPT-preserving channels."
- Construction: "A = (1/m)(1 − ε P_neg^{T2})" ... "With the above A we obtain tr ρA = (1 + εN(ρ))/m, (7) where N(ρ) is the negativity [14] ... we end up with a fidelity larger than 1/m".
- Upper estimate: "tr ρA = tr A^{T2} ρ^{T2} = tr A^{T2}(ρ+ − ρ−) ≤ (1/m) tr(ρ+ + ρ−) = (1/m)||ρ^{T2}||_1, (10)".
  [Consequence for the question: any n-uniform Bell-fidelity ceiling < 1 for NPT ρ cannot hold under PPT operations; a ceiling proof that only uses PPT-preservation of the map (Rains/EVWW style) must fail for NPT inputs. A Faisal-type ceiling needs SEP/LOCC structure that PPT-preservation does not capture.]

---------------------------------------------------------------------------------------------------

## 3. Fidelity ceilings strictly between 1/2 and 1; undistillable NPT states

### 3a. The standard reduction (Horodecki, quant-ph/9801069, "Mixed-state entanglement and distillation: is there a 'bound' entanglement in nature?")
- "It is remarkable, that the question whether a state is distillable or not has been reduced to the one whether there is a two-qubit entanglement in a collection of N pairs for some N. Thus the latter condition is the necessary and sufficient condition for any given state to be distilled. Indeed, as shown above, if a state ρ is distillable then there exist two-dimensional projections P_A and P_B so that the state ρ′ given by eq. (9) is inseparable. Conversely, if the latter condition is satisfied then ρ can be distilled by projecting ρ^{⊗N} locally by means of P_A and P_B and then applying the protocol proposed in [12] which is able to distill any two-qubit inseparable state."
- Dür, Cirac, Lewenstein & Bruß, quant-ph/9910022: N-distillable iff some Schmidt-rank-2 |Ψ> = a|e1>|f1> + b|e2>|f2> has "<Ψ|(ρ^{⊗N})^{T_A}|Ψ> < 0. (4)"; "ρ is distillable iff there exists an N for which it is N-distillable. Conversely, ρ is non-distillable iff it is N-undistillable ∀N."
- Verstraete & Verschelde, quant-ph/0303007, "Optimal teleportation with a mixed state of two qubits": "a mixed state of two qubits is entangled if and only if there exist trace-preserving LOCC operations such that the fidelity F* of the LOCC-processed state exceeds 1/2." Also: "The maximal fidelity for separable states is indeed given by F = 1/2." Theorem 1: "The bipartite local filtering operations probabilistically bringing an entangled mixed state of two qubits ... [to maximal fidelity are] given by the filtering operations bringing the state into its unique Bell-diagonal normal form[15], yielding a fidelity larger than 1/2."
  Theorem 2: "The optimal trace-preserving LOCC protocol maximizing the fidelity of a given state ρ consists of a 1-LOCC protocol where one party applies a state-dependent filter. ... The optimal filter and fidelity F* can be found by solving the following convex semidefinite program: maximize F* = 1/2 − Tr Xρ^Γ under the constraints: 0 ≤ X ≤ I4, −I4/2 ≤ X^Γ ≤ I4/2." ("it will turn out that the optimal PPT-protocol is always physically implementable")
  [Logical consequence of 3a (stated by these sources, no computation): for an undistillable ρ every two-qubit output of a product filter on ρ^{⊗n} is separable, hence has Bell fidelity ≤ 1/2. Conversely, a two-qubit filtered output with F > 1/2 is entangled, hence distillable, hence ρ is distillable. So an n-uniform ceiling c with 1/2 < c < 1 is never tight for an undistillable state: the true ceiling for such states is 1/2. A ceiling (1+√2)/4 can still certify D = 0 only through the uniform-in-n "F stays bounded away from 1" route (distillability requires F → 1), not by itself excluding entangled outputs.]

### 3b. Finite-n ceilings: Watrous, quant-ph/0312123, "Many copies may be required for entanglement distillation"
- "for every positive integer n there exists a state ρ that is distillable, but given n or fewer copies of ρ every distillation procedure outputting a single shared pair of qubits will output those qubits in a separable (i.e., unentangled) state."
  [So a ceiling F ≤ 1/2 (or any c < 1) at each fixed n does NOT imply undistillability; the bound must be uniform in n.]

### 3c. NPT bound-entanglement candidates: DiVincenzo, Shor, Smolin, Terhal & Thapliyal, quant-ph/9910026, and Dür et al. quant-ph/9910022
- DiVincenzo et al. "Definition 2 : We say that density matrix ρ is pseudo one-copy undistillable if, for all Schmidt rank two states |φ>, ... n-copy undistillable if and only if ρ^{⊗n} is pseudo one-copy undistillable." "Conjecture: States ρ(c, ε) of Eq. (3.24), for sufficiently small positive ε, are undistillable."
- Dür et al.: "we will show that for β ≤ 4^{−N} the state ρα is N-undistillable"; "ρα is 1-distillable iff β > 1/2".

### 3d. Single-copy fidelity thresholds strictly below 1: P. Horodecki & Demianowicz, quant-ph/0501105, "Unconditional fidelity thresholds in single copy distillation ..."
- "It has been shown that for some highly mixed states there exists an unconditional threshold value F_threshold < 1 (see [5, 6])."
- "the authors of Ref. [5] have proven that for so-called 2 ⊗ 2 Werner states there is no possibility to increase F at all."
- "Proposition 3 Any mixed d_A ⊗ d_B state of full rank is not m ⊗ m SCQD under any separable operation. In particular there exists threshold value of singlet fraction F^m_max < 1 that can be achieved with action of LOCC operations on ρ." Proof key step: "Because ρ is of full rank we have ρ = p_min I ⊗ I + (1 − d² p_min)σ ... the denominator c_n of (12) satisfies c_n ≥ p_min > 0." (compactness of normalised filters)
- "Proposition 4 If Alice and Bob share any strictly mixed d ⊗ d then there always exists threshold value of singlet fraction F_max < 1 Alice and Bob can achieve with help of any tracepreserving LOCC operations."
  [These are single-copy (n = 1) ceilings in (1/2, 1) for entangled, distillable states; they are not undistillability certificates.]
- Badziag, Horodecki, Horodecki & Horodecki, quant-ph/9912098: "We show that bistochastic processes cannot improve fidelity of two-qubit states. We also show that in order to have their fidelity improvable by a local process, the bipartite states must violate the so-called reduction criterion of separability."

---------------------------------------------------------------------------------------------------

## 4. The number (1+√2)/4

- Not found in the fetched literature as a named ceiling for distillation or Bell fidelity. Web searches (exact strings "(1+\sqrt{2})/4", "\frac{1+\sqrt{2}}{4}", "0.6036") returned no source using it as a fidelity ceiling; hits were (2+√2)/4 (a different number: optimal phase-covariant cloning / CHSH-related) and the Verstraete-Verschelde bounds.
- Nearest related statement found: Verstraete & Verschelde quant-ph/0203073: "the fidelity is always larger then 1/2 if the negativity exceeds (√2−1)/2", and their lower bound "F ≥ max((1+C)/4, C)" (Theorem 2) which has the (1 + ·)/4 shape.
- Horodecki formula for fidelity (quoted in quant-ph/0203073): "F(ρ) = (1 + λ1 + λ2 − Sgn(det(R̃))λ3)/4 with {λi} the ordered singular values of R̃" — any (1 + x)/4 value is of this form.
- Horodecki^3 quant-ph/9606027 (teleportation vs CHSH): "F_max = (1/2)(1 + N(ρ)/3)" with "N(ρ) := Tr√(T†T)"; "M(ρ) = max_{i>j}(u_i + u_j) where u_i are eigenvalues of matrix T†T [5]. Then the inequality M(ρ) ≤ 1 is equivalent to the Bell-CHSH one." (Possible source of √2 factors; no direct (1+√2)/4 statement found.)

---------------------------------------------------------------------------------------------------

## 5. Summary for the "without product factorisation" question (pointers, no new math)
1. Gühne-Seevinck concavity + pure-product-equality technique proves geometric-mean coherence bounds for SEPARABLE τ with no factorisation of any map (1c). Needs τ separable.
2. Rains SDP (2b) / EVWW (2d): for ANY PPT (so any separable) operation on ρ^{⊗n}, F ≤ (Tr|ρ^Γ|)^n / K, with no factorisation; per-copy quantity Tr|ρ^Γ|. PPT-only arguments cannot give n-uniform ceilings for NPT ρ (EVWW Theorem 1).
3. Two-qubit outputs: F > 1/2 ⇔ entangled ⇔ (via 3a) source distillable. A ceiling strictly between 1/2 and 1 is consistent only as a non-tight bound; uniformity in n is essential (Watrous 3b).
4. (1+√2)/4 has no located literature precedent as a ceiling.
