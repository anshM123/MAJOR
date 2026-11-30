# TRANSFERS37: logical action of local depolarizing-type maps on codes

Scope: literature search only. Abstracts were read via arXiv abs pages or search snippets. Full-text formulas were NOT verified in this pass, so every formula item below is marked UNVERIFIED unless stated otherwise. No derivations.

Setting recap: M(X) = X - (1/2)Tr(X) I on a qutrit, with eigenvalue 1 on traceless operators and -1/2 on I. Target: an isometry E: C^3 -> block of b qutrits with flat single-site marginals such that the compressed M^{tensor b} acts on the logical qutrit like M.

## 1. Logical / effective channels of depolarizing noise

**Rahn, Doherty, Mabuchi, "Exact performance of concatenated quantum codes", arXiv:quant-ph/0206061 (PRA 2002).**
- Verified (abstract): gives a procedure for deriving the map between physical and effective channels for a given code and recovery; the net effect of coding, decoherence and recovery is an exact effective channel on the logical qubit; the map for a concatenation is the composition of the constituent maps; exact threshold error probabilities are computed for certain codes under symmetric depolarizing noise.
- UNVERIFIED: the explicit formula (not in abstract).
- Relevance: supports the composition/effective-channel framework. Does not address qutrits or non-CP maps. Does not directly give eigenvalues of M^{tensor b}.
- Companion preprint: arXiv:quant-ph/0111003, "Exact and Approximate Performance of Concatenated Quantum Codes".

**Shi and Chen, arXiv:2305.01301.** Search snippet only. Derives undetectable-error enumerators from quantum MacWilliams identities and gives exact logical-error asymptotics for small codes under depolarizing noise (e.g. rho_L ~ 16.2 rho^2 for [[9,1,3]]). Qubit-only. UNVERIFIED.

**Tensor-network enumerators, arXiv:2308.05152 ("Quantum Lego Expansion Pack").** Search snippet only. Claims exact logical error expressions under depolarizing and coherent noise for some stabilizer/subsystem codes. Qubit-focused. UNVERIFIED.

**Qutrit/qubit twirl-to-depolarizing templates (search snippets only, not verified):**
- arXiv:1005.3374 ("Quantum Stabilizer Codes for Correlated and Asymmetric Depolarizing Errors"): uses a [[5,1,3]] model p_{k|j} = (1-mu) p_k + mu delta_{kj}. Qubit.
- arXiv:1511.00059 ("Generality of the concatenated five-qubit code"): notes twirling turns any channel into a depolarizing channel with the same channel fidelity, and per-level effective channels are depolarizing. Qubit.
- A 2026 qutrit teleportation preprint (arXiv:2610.03235) uses a four-qutrit code with effective depolarizing strength (1-mu) eps. Not the [[5,1,3]]_3 code.
- Qutrit magic-state paper arXiv:2003.07164: defines depolarizing rate delta = 3 eps/2 in the qutrit setting.

No source found giving the logical depolarizing parameter of [[5,1,3]]_3 or [[3,1,2]]_3.

## 2. Weight enumerators and logical channels

**Rains, "Quantum weight enumerators", arXiv:quant-ph/9612015 (published 1998).**
- Verified (abstract): defines two new enumerators as an alternative to Shor-Laflamme's; they are linked by a simpler duality (MacWilliams-type) transform; gives a simpler minimum-distance criterion; extends to block codes with more than two states per unit (i.e. qudits).
- Not verified: the names A, B and the explicit transform. Shor-Laflamme enumerators are the standard A_j, B_j; the qudit generalization should be checked in the full text.
- Relevance: the natural tool if the logical action of M^{tensor b} is expressible through code/dual weight distributions. The abstract does not state such a formula. This link is an inference, not a verified result.

**Shor-Laflamme enumerators** (cited through Rains): the basis for the A_j, B_j formulas the query asks about. Not separately fetched.

**Rains, "Quantum shadow enumerators", arXiv:quant-ph/9611001.** Listed in search results; not fetched.

## 3. Flat marginals, AME states, enumerators

**Scott, "Multipartite entanglement, quantum-error-correcting codes, and entangling power of quantum evolutions", arXiv:quant-ph/0310137 (PRA 69, 052330, 2004).**
- Verified (abstract): average bipartite entanglement over all cuts is a multipartite entanglement measure; it gives a formula relating a code's weight distribution to the average entanglement of encoded states; it shows average bipartite entanglement singles out self-dual codes (maximally entangled states); it gives an explicit formula for multipartite entangling power.
- UNVERIFIED: the explicit weight-distribution formula.
- Relevance: a route from enumerators to single-site marginal flatness (1-uniform states). It does not give M^{tensor b} eigenvalues.

**Huber and Grassl, "Quantum codes of maximal distance and highly entangled subspaces", arXiv:1907.07733 (Quantum 4, 284, 2020).** Cited in search results only; not fetched. The AME tables are maintained by Huber and Wyderka (URL in BLOCKED).

**Background:** arXiv:1506.08857 (AME states, combinatorial designs, multi-unitary matrices). Shows AME states correspond to designs; search snippet only.

## 4. Positive but not CP maps on codes

**Shabani and Lidar, arXiv:quant-ph/0610028, "Quantum Error Correction Beyond Completely Positive Maps".** Search snippet, not fetched. States that known QEC reversibility conditions are necessary and sufficient only for CP maps. Proposes a linear-QEC framework in which any linear map has an associated CP map.

**Byrd et al., arXiv:2007.11083 (PRA 102, 062415).** Search snippet, not fetched. States that CP code conditions applied to a non-CP map can send the code space outside the map's domain, giving non-positive output; gives sufficient conditions preserving positivity.

No source found computing the logical action of the reduction map (or M = id - (1/2)Tr·I, which is positive but not CP on qutrits) on codes.

## Assessment

- Effective-channel framework (Rahn et al.) and enumerator theory (Rains, Scott) are the right tools, but none of the verified abstracts gives a formula for eigenvalues of M^{tensor b} on a flat-marginal code. The bridge from enumerators to those eigenvalues is not in the literature I could check.
- The M map is positive, not CP. The Shabani-Lidar / Byrd framework says logical action is well-defined only when the associated CP construction is handled, so results for CP channels do not transfer automatically.
- Practical next step: fetch the full text of quant-ph/9612015 and quant-ph/0206061 and check for a qudit enumerator formula for the effective channel, then test numerically on [[3,1,2]]_3 and [[5,1,3]]_3 (not done here).

## BLOCKED / not verified in this pass

- Full-text formulas for Rahn et al. (quant-ph/0206061): https://arxiv.org/pdf/quant-ph/0206061
- Full text of Rains (quant-ph/9612015): https://arxiv.org/pdf/quant-ph/9612015
- Full text of Rains shadow enumerators (quant-ph/9611001): https://arxiv.org/pdf/quant-ph/9611001
- Full text of Scott (quant-ph/0310137): https://arxiv.org/pdf/quant-ph/0310137
- Huber-Grassl (arXiv:1907.07733): https://arxiv.org/abs/1907.07733
- AME table (Huber, Wyderka): https://huberfe.github.io/ame
- Shabani-Lidar (quant-ph/0610028): https://arxiv.org/abs/quant-ph/0610028
- Byrd et al. (arXiv:2007.11083): https://arxiv.org/abs/2007.11083
- Shi-Chen (arXiv:2305.01301): https://arxiv.org/abs/2305.01301
- Quantum Lego (arXiv:2308.05152): https://arxiv.org/abs/2308.05152

## Full-text extraction

Source: arXiv PDFs fetched from https://arxiv.org/pdf/<id> and extracted with pdftotext into /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit37/. Equation numbers are the paper's own. The unversioned quant-ph/0610028 PDF URL returned 404; https://arxiv.org/pdf/quant-ph/0610028v1 worked. No derivations beyond the one-line identity below.

**Correction to the sections above.** The map M(X) = X - (1/2)Tr(X) I is NOT positive. For X = |0><0| it gives diag(1/2, -1/2, -1/2). It is Hermitian-preserving with real Kraus-type coefficients (+1 for id, -1/2 for each |a><b|·|b><a|), so it is a non-positive, non-CP Hermitian map. The "positive, not CP" wording in sections 4 and Assessment should be read this way.

**Identity (one line, from the paper's definitions).** M_s^{⊗n}(X) = Σ_J (-s)^{|J|} Tr_J(X) ⊗ I_J, so <P, M_s^{⊗n}(P)> = Σ_J (-s)^{|J|} Tr[(Tr_J P)^2] with no extra dimension factor. With S = J^c this is Σ_S (-s)^{n-|S|} A'_S(P,P), where A'_S is Rains' unitary enumerator (Rains 9612015, Sec. 3, definition after "Enumerators for codes of block size greater than 2": A'_S(M1,M2) = Tr_S(Tr_{S^c}(M1) Tr_{S^c}(M2))).

**1. Rains, quant-ph/9612015 (qudit-capable).**
- Shor-Laflamme enumerators (Sec. 1, unnormalized): A_d(M1,M2) = Σ_{wt E=d} Tr(E M1) Tr(E M2); B_d = Σ_{wt E=d} Tr(E M1 E M2); A(x,y) = Σ_d A_d x^{n-d} y^d.
- Qudit MacWilliams, Thm 18 (uniform local dim D): A(x,y) = B((x+(D^2-1)y)/D, (x-y)/D). Qubit case D=2 is Thm 7.
- Positivity: Thm 2, K B_d(P,P) ≥ A_d(P,P) ≥ 0.
- Depolarizing: no formula in the paper (grep for "depolar" is empty).
- Verdict: gives the enumerator machinery for A'_S and A_d, but no formula for M_s^{⊗n} and no logical action.

**2. Rains, quant-ph/9611001 (qubit only).**
- Shadow enumerator (Thm 4, Thm 8): S(x,y) = A((x+3y)/2, (y-x)/2). Defined via the shadow of an additive code over Pauli errors, and via σ_y^{⊗n} conjugation for general codes.
- Positivity (Thm 3, Cor 7): for PSD M, N, S_d(M,N) = B_d(M, Ñ) ≥ 0, where Ñ = σ_y^{⊗n} N σ_y^{⊗n}.
- Qudit shadow: only a conjecture (Rains 9612015, Sec. 4). Not usable for qutrits here.

**3. Rahn, Doherty, Mabuchi, quant-ph/0206061 (qubit, Pauli basis).**
- Recovery-to-decoder form: D_σ = 2 Σ_j A_j E_σ A_j† (Eq. 13), and for projective recovery D_σ = 2 Σ_j R_j E_σ R_j† (Eq. 16).
- Logical matrix: G_{σσ'} = tr(D_σ N[E_{σ'}]) (Eq. 15), where E_σ = B σ B†/2 is the encoding of the logical Pauli σ, so E[σ] = 2E_σ.
- Eq. (15) uses only linearity and trace, so it is a valid definition for a non-CP linear N such as M^{⊗n}. CP is needed only for the recovery to be physical. This is my inference, not the paper's claim.
- Symmetric depolarizing (Sec. V, Eqs. 32-36) gives explicit results for bit-flip and Shor codes only.
- Verdict: the exact logical-matrix recipe is Eq. (15) with Eq. (13)/(16) for D_σ. It is Pauli-only, and the qutrit Weyl analogue is not in the paper.

**4. Scott, quant-ph/0310137 (qudit).**
- Weyl-basis Shor-Laflamme enumerators: Eqs. (28)-(29). Rains-type relation: A'_m = D^{-m} Σ_{i≤m} [(n-i)!/((m-i)!(n-m)!)] A_i (Eq. 32), and the B-analogue (Eq. 33).
- m-uniform (k-uniform) state: all m-party marginals equal D^{-m} 1 (Def. before Prop. 2; Prop. 2).
- Entanglement from weights: Q_m(ψ) = 1 - (m/(D-1)) Σ_{i=1}^{m} [m!(n-i)!/(n!(m-i)!)] A_i (Eq. 38, final form). Eq. (30) prefactor is garbled in pdftotext; check before use.
- Verdict: gives the exact route from weight enumerators to flat marginals. It does not give M^{⊗n} eigenvalues or logical action.

**5. Shabani-Lidar, quant-ph/0610028, and Byrd-Gonzales-Dilley, arXiv:2007.11083.**
- Shabani-Lidar: Thm 3 (necessary): P E'_i† E_j P = γ_ij P (Eq. 5). Thm 4 (sufficient): P E_i† E_j P = α_ij P and the primed analogue (Eq. 6). Cor. 1 (Hermitian maps, Φ = Σ c_i E_i ρ E_i† with real c_i): necessary and sufficient P E_i† E_j P = λ_ij P with λ Hermitian (Eq. 8). M is of this form, so Cor. 1 applies. The paper states that recovery may need a non-CP R, but gives no logical-action formula.
- Byrd et al.: Thm 1 and Cor. 1 (Eqs. 23-30). If an NCP map has a negative η_i and the CP code conditions hold, the code space can leave the domain of the map (non-positive output), unless error and recovery are applied jointly. This applies to M, since M(|0><0|) is not positive.

**BLOCKED / not fetched in this pass:** Huber-Grassl arXiv:1907.07733, Shi-Chen arXiv:2305.01301, Quantum Lego arXiv:2308.05152, AME table https://huberfe.github.io/ame. All five requested papers were fetched.
