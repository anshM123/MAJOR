# User's independent audit of agentSYM (1 Dec 2026; taken as given)

1. **Reflection lemma, k ≥ 2: passes.** With m = n − k and f_k(u) = u^k(1−u)^{k+1}:
   - f₂(2/5 + t) − f₂(2/5 − t) = 2t³(1/5 − t²) ≥ 0 on [0, 2/5];
   - f_k = f₂·[u(1−u)]^{k−2}, and (2/5+t)(3/5−t) − (2/5−t)(3/5+t) = (2/5)t ≥ 0.
2. **k = 1: passes.** Beta(2,3) has mean 2/5, so I_{1,1} = 0. The reflected difference 2t(t² − 3/25) changes sign once, so I_{m,1} > 0 for every odd m ≥ 3.
3. **k = 0: passes.**
   - γ_{n,0}(s) = (1−s)^{n+2} + (−1)^n s^{n+1}(n+2−s).
   - For odd n at s = 2/5 the condition is (3/2)^{n+1} ≥ (5n+8)/3, which holds from n = 5 on.
   - The exceptions are γ_{1,0} = −1/5 and γ_{3,0} = −1/25.
4. **Flaw:** γ_{2,1}(2/5) = 0. So the uniform bound q ≥ 0.36·(0.6)^n‖C‖² is FALSE as stated at arbitrary rank. Nonnegativity survives.
5. **Still unverified:**
   - the SU(3) spectral reduction q = Σ_k γ_{n,k}‖Π_kC‖², which agentSYMCHK is checking;
   - novelty against the literature.
6. **Next target:** rank C ≤ 2 and ran C ⊆ Sym^n(ℂ³), with an ARBITRARY co-range ⇒ q_{n,2/5}(C) ≥ 0.
