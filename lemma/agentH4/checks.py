import numpy as np, itertools, h4lib as h
rng = np.random.default_rng(7)
# (1) thinning inequality E[(-sigma t)^K] >= l_s E[t^K], s=0.55, l_s=1-2s (upper bound on l_s; check on random C)
s = 0.55; sig = 3*s-1; ls = 1-2*s; worst = np.inf
for t in range(200):
    N = 3; C = h.rank2(N, rng); P = h.click_law(C, N); k = np.arange(N+1)
    for tt in np.linspace(0, 1, 21):
        worst = min(worst, (P*(-sig*tt)**k).sum() - ls*(P*tt**k).sum())
print("(1) min_C,t E[(-sig t)^K]-l_s E[t^K] over 200 random C (N=3):", worst)
# (2) mixing identity: r_{s'}(C) = sum_J lam^|J|(1-lam)^{N-|J|} * [no-click on J^c, ratio_s on J]; check via generating fn
for (s1, s2) in [(0.4, 0.5)]:
    lam = (s1-1/3)/(s2-1/3); N = 3; C = h.rank2(N, rng); P = h.click_law(C, N); k = np.arange(N+1)
    lhs = (P*(1-3*s1)**k).sum(); rhs = (P*(lam*(1-3*s2))**k).sum()   # E[(lam(1-3s2))^K]
    print("(2) E[(1-3s')^K] vs E[(lam(1-3s))^K]:", lhs, rhs, " ratio_s' direct:", h.ratio(C, s1, N))
# (3) rank-2 trace-norm bound: ||Tr_F((Z^dag (x) I) C)||_F <= sqrt2 ||Z||_op ||C||_F, Z = I_U on m=2 flag sites, U=span{0,1}^2
m, N = 2, 3; worst = 0
PU = np.zeros((9, 9)); 
for w in itertools.product([0, 1], repeat=2): i = 3*w[0]+w[1]; PU[i, i] = 1
for t in range(2000):
    C = h.rank2(N, rng); C /= np.linalg.norm(C)
    Y = np.kron(PU, np.eye(3)) @ C
    c = h.ptrace(Y, [0, 1], N); worst = max(worst, np.linalg.norm(c)**2/2)   # ||Z||_op^2=1 for Z=P_U
print("(3) max ||Tr_F(P_U C)||^2/(2||C||^2) over random rank-2 (must be <=1):", worst)
