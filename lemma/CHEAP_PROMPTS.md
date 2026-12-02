SHARED CONTEXT (paste into both chats)

Problem. For C of rank ≤ 2 on (C^3)^{⊗n}, define
  q(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖²_F.
Conjecture: q(C) ≥ μ_n‖C‖²_F for all n, with μ_n = (1/3)(3/5)^n. Even q > 0 for all n would prove NPT bound entanglement in d = 3.
Equality holds on P ⊗ |0…0⟩⟨0…0|, where P is a rank-2 projector on one site. It is proved for n ≤ 10 (computer-assisted) and for many structured classes at all n.

Exact reformulation (verify numerically first). Write C = UW†, with U: C² → (C^3)^{⊗n} an isometry, W arbitrary, N = ‖C‖² = Tr W†W. Let 𝒲 = ⊗_j (I − (2/5)·Swap_j) act on two copies of (C^3)^{⊗n}; then 𝒲 ⪰ (3/5)^n. Define the 4×4 PSD matrix
  K = (U⊗W)† 𝒲 (U⊗W)   on C²⊗C².
Then:
- q = Tr(K·F) = Tr(K P_sym) − ⟨ψ⁻|K|ψ⁻⟩, where F swaps the two C² factors.
- The target says: the symmetric part of K beats the singlet part by μ_n N.
- The single bad term is the singlet energy ⟨ψ⁻|K|ψ⁻⟩ = ‖(u₀⊗w₁ − u₁⊗w₀)/√2‖²_𝒲.

DEAD (do not retry; each has an exact counterexample):
- descent by contracting one site, carrying any finite number of parameters;
- fixed convex relaxations (SDP/SOS/PPT/DPS);
- positive combinations of fixed-size block certificates (capped at n = 10);
- perturbation from the equality set (the cubic term grows with n);
- product-test (Harrow–Montanaro) domination;
- choosing a logical frame or swap so that diag + c·⟨τ|K|τ⟩ ≥ singlet for a fixed c. False for every fixed c < 1 at large n; exact counterexamples at n = 4..9, e.g. n = 5: C = |v⟩⟨v| + |Fv⟩⟨Fv| with F = X^{⊗5} and v = 3|10011⟩−|00111⟩+|01011⟩+|01101⟩−|01110⟩+|10101⟩−|10110⟩−|11001⟩+|11010⟩+|11100⟩.

LESSON: every counterexample to a candidate inequality is FAR from the equality set, where q is huge (q/μN ~ (√2)^n). A working inequality must exploit the actual size of q there. It must be non-linear, and must not throw away slack far from equality.

TEST FAMILIES (any candidate must pass all of these at n = 2..6 before being believed):
- equality: P ⊗ |0^{n−1}⟩⟨0^{n−1}|;
- tilted spectator: P ⊗ |a⟩⟨b_θ| ⊗ |0⟩⟨0|^{…};
- GHZ±: |0^n⟩⟨0^n| ± |1^n⟩⟨1^n|;
- GSCI: |a^n⟩⟨a^n| + |b^n⟩⟨b^n| with |⟨a,b⟩| = 1/2;
- C_k = xx† + yy† with x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩;
- the n = 5 projector above;
- random rank-2 C.

---

CHEAP AGENT 1 — find a mechanism (ideas, quickly tested)
Propose 5 genuinely different ways the symmetric part of K could control the singlet term for every n, using that K comes from a product map U⊗W and a tensor-product operator 𝒲. Examples of directions:
- a monotonicity under adding a site (K_n → K_{n+1} via (I − s·Swap) ⊗ 𝒲_{n−1});
- an entropy/log-convexity argument (𝒲 = exp of a sum of local terms);
- a variational characterisation of the singlet energy;
- a symmetrisation over the two copies (the two-copy space has its own swap symmetry);
- comparison with the s = 1/2 two-copy theorem applied to clever two-site groupings.
For each idea: state it as one precise inequality, test it numerically on the TEST FAMILIES at n = 2..5, and report pass/fail with numbers. Keep only what passes everywhere. Label PROVED / NUMERICAL / CONJECTURE.

CHEAP AGENT 2 — understand the far region
The hard cases for every proof method are far from equality. Study them:
1. For random and adversarial rank-2 C at n = 3..7 (qubit-supported is enough), plot q/(μN) against d, the distance to the equality set. Also plot the singlet energy and the symmetric energy separately. Is there a clean lower bound q ≥ μN·f(d) with f(0) = 1 and f growing?
2. Look at the PT counterexamples (range and co-range in adjacent Hamming-weight sectors). Is there an exact formula for q on "two adjacent Hamming sectors" planes, for every n? Prove q > 0 (ideally ≥ μN) on that whole class for all n.
3. Propose a split of all rank-2 C into "near equality" (where a local argument works) and "far" (where q is large). Give a concrete far-region inequality that holds numerically on all TEST FAMILIES and does not degrade with n.
Report numbers, exact statements and counterexamples. Label PROVED / NUMERICAL / CONJECTURE.
