"""agentSHD: check script.  Every line of chk.out is tagged [..] and referenced from PROOF.md.
run:  cd lemma/agentSHD && python3 -I chk.py > chk.out"""
import sys, os, itertools, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
from shd import *
from scipy.optimize import minimize
from scipy.optimize import linprog
torch.manual_seed(0); rng = np.random.default_rng(0)
t = 2 / 3; lam = 1 + 2 * t
c2 = lambda k, tt=t: (-1) ** k * ((1 + 2 * tt) ** k - 1) + (2 * tt ** k if k % 2 else 0)        # T2  (TWB Prop F)
c1 = lambda k, tt=t: (-1) ** k * ((1 + 2 * tt) ** k - 1) + (2 * tt if k % 2 else 0)             # T1  (SV_n, PSD)
cm = lambda k, tt=t: (-1) ** k * ((1 + 2 * tt) ** k - 1) - (2 * tt if k % 2 else 0)             # T3  (SV_n, Hermitian indefinite)
def F(cf, P, n): return sum(cf(k) * P[k] for k in range(n + 1))
def say(tag, msg): print(f'[{tag}] {msg}', flush=True)
def randframe(n, d): return frame(torch.randn(d ** n, 2, dtype=CT), n, d)
def qn_direct(C, n, d, s=-0.4):
    """q_n(C) = sum_J s^{|J|} ||Tr_J C||^2 by explicit partial traces."""
    X = C.reshape((d,) * (2 * n)); tot = 0; L = 'abcdefghijklmnop'
    for R in range(2 ** n):
        keep = [j for j in range(n) if R >> j & 1]; up = list(L[:n]); lo = list(L[n:2 * n])
        for j in range(n):
            if not R >> j & 1: lo[j] = up[j]
        Y = torch.einsum(''.join(up) + ''.join(lo) + '->' + ''.join(up[j] for j in keep) + ''.join(lo[j] for j in keep), X)
        tot = tot + s ** (n - len(keep)) * (Y.abs() ** 2).sum()
    return tot.real

# ---------------------------------------------------------------- 1. pattern form and reduction
err1 = err2 = err3 = 0; oddq = 0
for (n, d) in [(3, 2), (4, 2), (5, 2), (3, 3), (4, 3)]:
    for trial in range(3):
        U = randframe(n, d); a, b = float(rng.uniform(.05, 1)), float(rng.uniform(.05, 1))
        V = U * torch.tensor([a ** .5, b ** .5], dtype=CT); C = V @ V.conj().T
        p = pattern(V, n, d); P = agg(p, n)
        lhs = (5 / 3) ** n * qn_direct(C, n, d) - (a * a + b * b - 4 / 3 * a * b)
        err1 = max(err1, abs(lhs - F(c1, P, n)).item())
        s0, s1, q = laws(U, n, d)
        err2 = max(err2, (P - (a * a * s0 + b * b * s1 + 2 * a * b * q)).abs().max().item())
        err3 = max(err3, abs(sum(P[k] for k in range(1, n + 1, 2)) - a * b).item())
        oddq = max(oddq, abs(sum(q[k] for k in range(1, n + 1, 2)) - 0.5).item())
say('ID1', f'(5/3)^n (q_n(C) - (3/5)^n(a^2+b^2-4ab/3)) = sum_T c1(|T|) p_T : max error {err1:.1e}  (n,d) in (3,2),(4,2),(5,2),(3,3),(4,3)')
say('ID2', f'p = a^2 s + b^2 s\' + 2ab q (aggregated laws): max error {err2:.1e};  sum_odd p = ab: err {err3:.1e};  q(odd) = 1/2: err {oddq:.1e}')
ok = all(Fr(2, 3) ** 0 * 0 == 0 for _ in [0])
tt = Fr(2, 3)
d12 = [(2 * tt - 2 * tt ** k) if k % 2 else 0 for k in range(1, 41)]
say('ID3', f'c1(k) - c2(k) = 2t - 2t^k >= 0 (odd), = 0 (even), exact for k<=40: {all(x >= 0 for x in d12)}  =>  T2 implies T1')
ev = [((1 + 2 * tt) ** k - 1) for k in range(0, 41, 2)]
say('ID4', f'c(0)=c(1)=0 for T1,T2 (exact): {c1(0)==0 and abs(c1(1))<1e-15 and abs(c2(1))<1e-15};  c(even)=lam^k-1>=0 for T1,T2,T3 (k<=40 exact): {all(x >= 0 for x in ev)}')
# frame-ratio equivalence: Phi(a,b) = a^2 S + b^2 S' + 2ab Q
U = randframe(4, 2); S, S2, Q = SSQ(U, 4, 2, c2)
mins = min((a * a * S + b * b * S2 + 2 * a * b * Q).item() for a in np.linspace(0, 1, 201) for b in [1 - a])
say('ID5', f'random frame n=4: S={S:.4f} S\'={S2:.4f} Q={Q:+.4f}; min over a+b=1 of a^2S+b^2S\'+2abQ = {mins:+.4f}; Q+sqrt(SS\') = {(Q+(S*S2).sqrt()).item():+.4f}')

# ---------------------------------------------------------------- 2. thinning lemma
def g_exact(m, cf_exact):
    return sum(Fr(comb(m, k)) * cf_exact(k) for k in range(m + 1)) / 2 ** m
c2e = lambda k: (-1) ** k * ((1 + 2 * tt) ** k - 1) + (2 * tt ** k if k % 2 else 0)
c1e = lambda k: (-1) ** k * ((1 + 2 * tt) ** k - 1) + (2 * tt if k % 2 else 0)
cme = lambda k: (-1) ** k * ((1 + 2 * tt) ** k - 1) - (2 * tt if k % 2 else 0)
cl2 = all(g_exact(m, c2e) == ((-tt) ** m + ((1 + tt) ** m - (1 - tt) ** m) / 2 ** m - (1 if m == 0 else 0)) for m in range(0, 41))
cl1 = all(g_exact(m, c1e) == ((-tt) ** m + (tt if m else -1 + 1)) - (0 if m else 0) for m in range(1, 41)) and g_exact(0, c1e) == 0
clm = all(g_exact(m, cme) == ((-tt) ** m - tt) for m in range(1, 41)) and g_exact(0, cme) == 0
say('THIN1', f'closed forms (exact, m<=40): g2(m) = (-t)^m + ((1+t)^m-(1-t)^m)/2^m [m>=1], g1(m) = t+(-t)^m, g3(m) = (-t)^m - t, all g(0)=0: {cl2 and cl1 and clm}')
say('THIN2', f'signs (exact, m<=60): g2>=0 {all(g_exact(m, c2e) >= 0 for m in range(61))}, g1>=0 {all(g_exact(m, c1e) >= 0 for m in range(61))}, g3<=0 {all(g_exact(m, cme) <= 0 for m in range(61))};  g2(1)=g1(1)={g_exact(1, c2e)},{g_exact(1, c1e)}')
for tv in [Fr(1, 10), Fr(1, 2), Fr(9, 10), Fr(1)]:
    c2v = lambda k, tv=tv: (-1) ** k * ((1 + 2 * tv) ** k - 1) + (2 * tv ** k if k % 2 else 0)
    assert all(g_exact(m, c2v) >= 0 for m in range(41))
say('THIN3', 'g2(m) >= 0 also for t in {1/10, 1/2, 9/10, 1}, m <= 40 (superadditivity (a+b)^m >= a^m + b^m, a=1-t, b=2t)')
errT = 0
for (n, d) in [(3, 2), (4, 2), (5, 2), (3, 3), (4, 3)]:
    pis = [torch.linalg.qr(torch.randn(d, d, dtype=CT))[0][:, 0] for _ in range(n)]
    pi = kron(*pis); w = torch.randn(d ** n, dtype=CT)
    for cf, ce in [(c2, c2e), (c1, c1e), (cm, cme)]:
        q = agg(walsh(cross_profile(pi, w, n, d), n), n)
        lhs = F(cf, q, n)
        # excitation count of w in the product basis adapted to pi
        Ubases = [torch.linalg.qr(torch.stack([p] + [torch.randn(d, dtype=CT) for _ in range(d - 1)], 1))[0] for p in pis]
        Ub = kron(*Ubases)
        wc = Ub.conj().T @ w
        rhs = 0
        for idx in range(d ** n):
            digs = []; x = idx
            for _ in range(n): digs.append(x % d); x //= d
            m = sum(1 for dd in digs if dd != 0)
            rhs += abs(wc[idx].item()) ** 2 * float(g_exact(m, ce))
        errT = max(errT, abs(lhs.item() - rhs))
say('THIN4', f'cross term Phi(pi,w) = sum_x |w_x|^2 g(#excited(x)) for product pi, random w (T1,T2,T3; (n,d) up to (5,2),(4,3)): max error {errT:.1e}')

# ---------------------------------------------------------------- 3. Theorem P
def phi_of(V, n, d, cf):
    return F(cf, agg(pattern(V, n, d), n), n)
worst = {('T1'): 9, 'T2': 9, 'T3': 9}; chain = 9; rankdrop = 0
for (n, d) in [(3, 2), (4, 2), (5, 2), (6, 2), (7, 2), (3, 3), (4, 3)]:
    for trial in range(4):
        pi = kron(*[torch.randn(d, dtype=CT) for _ in range(n)]); pi = pi / pi.norm()
        w = torch.randn(d ** n, dtype=CT); g = float(rng.uniform(0.05, 3))
        V = torch.stack([g ** .5 * pi, w], 1); nrm = (V.abs() ** 2).sum()
        for nm, cf in [('T1', c1), ('T2', c2)]:
            val = phi_of(V, n, d, cf) / nrm ** 2; worst[nm] = min(worst[nm], val.item())
        chain = min(chain, ((phi_of(V, n, d, c2) - phi_of(w[:, None], n, d, c2)) / nrm ** 2).item())
        # T3: C = g pi pi^+ - w w^+ (indefinite):  quadratic form value with c3 via polarisation
        sp = F(cm, agg(walsh(cross_profile(pi, pi, n, d), n), n), n); sw = F(cm, agg(walsh(cross_profile(w, w, n, d), n), n), n)
        x = F(cm, agg(walsh(cross_profile(pi, w, n, d), n), n), n)
        worst['T3'] = min(worst['T3'], ((g * g * sp + sw - 2 * g * x) / nrm ** 2).item())
        # rank-drop lemma
        C = V @ V.conj().T; Cp = torch.linalg.pinv(C, hermitian=True)
        gam = 1 / (pi.conj() @ Cp @ pi).real; R = C - gam * torch.outer(pi, pi.conj())
        ev = torch.linalg.eigvalsh(R)
        rankdrop = max(rankdrop, abs(ev[-2].item()) / ev[-1].item(), max(0, -ev[0].item()))
say('P1', f'random C = g pi pi^+ + w w^+ with pi product ((n,d) up to (7,2),(4,3)): min normalised T1 {worst["T1"]:+.3e}, T2 {worst["T2"]:+.3e}, T3 (C = g pi pi^+ - w w^+) {worst["T3"]:+.3e}')
say('P2', f'chain Phi_T2(C) - Phi_T2(ww^+) = 2 g Phi(pi,w) >= 0: min normalised {chain:+.3e};  rank-drop lemma C - pi pi^+/<pi|C^+|pi> is rank-1 PSD: max defect {rankdrop:.1e}')
# adversarial over (product pi, w, gamma)
for (n, d) in [(4, 2), (5, 2), (3, 3)]:
    D = d ** n
    def objP(x, cf=c2):
        pis = [torch.complex(x[2 * d * j:2 * d * j + d], x[2 * d * j + d:2 * d * j + 2 * d]) for j in range(n)]
        pi = kron(*pis); o = 2 * d * n
        w = torch.complex(x[o:o + D], x[o + D:o + 2 * D]); V = torch.stack([pi, w], 1)
        return phi_of(V, n, d, cf) / ((V.abs() ** 2).sum()) ** 2
    def fgP(x):
        xt = torch.tensor(x, requires_grad=True); v = objP(xt); v.backward(); return v.item(), np.nan_to_num(xt.grad.numpy().copy())
    b = min(minimize(fgP, rng.standard_normal(2 * d * n + 2 * D), jac=True, method='L-BFGS-B').fun for _ in range(4))
    say('P3', f'adversarial min over (product pi, w) of Phi_T2/(TrC)^2, n={n} d={d}: {b:+.3e}')
# separable states, any rank
sepmin = 9
for (n, d) in [(3, 2), (4, 2), (3, 3)]:
    for trial in range(5):
        r = int(rng.integers(2, 9)); vs = [kron(*[torch.randn(d, dtype=CT) for _ in range(n)]) for _ in range(r)]
        V = torch.stack(vs, 1); sepmin = min(sepmin, (phi_of(V, n, d, c2) / ((V.abs() ** 2).sum()) ** 2).item())
say('P4', f'Phi_T2 on random separable states of rank 2..8 ((3,2),(4,2),(3,3)): min normalised {sepmin:+.3e} (>=0, Corollary P)')

# ---------------------------------------------------------------- 4. Theorem Sp (common spectator)
errS = 0; ineqS = 9
for (nc, m, d) in [(2, 2, 2), (2, 3, 2), (3, 2, 2), (2, 2, 3), (1, 4, 2)]:
    Uc = randframe(nc, d); phi = torch.randn(d ** m, dtype=CT); phi = phi / phi.norm()
    a, b = float(rng.uniform(.05, 1)), float(rng.uniform(.05, 1))
    Vc = Uc * torch.tensor([a ** .5, b ** .5], dtype=CT); V = (Vc[:, None, :] * phi[None, :, None]).reshape(-1, 2)
    n = nc + m; P = agg(pattern(V, n, d), n); Pc = agg(pattern(Vc, nc, d), nc)
    sM = agg(walsh(cross_profile(phi, phi, m, d), m), m)
    El = sum(sM[k] * lam ** k for k in range(m + 1)); Elt = sum(sM[k] * (lam ** k - t ** k) for k in range(m + 1))
    Ot = sum(Pc[k] * t ** k for k in range(1, nc + 1, 2)); pur = sum((-1) ** k * Pc[k] for k in range(nc + 1))
    rhs = El * F(c2, Pc, nc) + (El - 1) * pur - 2 * Elt * Ot
    errS = max(errS, abs(F(c2, P, n) - rhs).item())
    ineqS = min(ineqS, (F(c2, P, n) - El * F(c2, Pc, nc)).item())
say('SP1', f'identity Phi_T2(C_c (x) phi phi^+) = E lam^M Phi_c + (E lam^M - 1)||C_c||^2 - 2E(lam^M - t^M) O_t : max error {errS:.1e}')
hm = [(1 - tt) * (1 + 2 * tt) ** m - 1 + tt ** (m + 1) for m in range(0, 41, 2)]
say('SP2', f'h(m) = (1-t)lam^m - 1 + t^(m+1) >= 0 for even m<=40 (exact, t=2/3): {all(x >= 0 for x in hm)}; Phi - E lam^M Phi_c >= 0: min {ineqS:+.3e}')
# 2-site core: Phi_c = c(2) p_12 >= 0, any d ;  3-qubit core: star sum p_jk >= 3 p_123
st = 9
for trial in range(200):
    V = torch.randn(8, 2, dtype=CT); P = agg(pattern(V, 3, 2), 3) / ((V.abs() ** 2).sum()) ** 2
    st = min(st, (P[2] - 3 * P[3]).item())
say('SP3', f'core facts: 2-site Phi_c = c(2) p_12 (c(0)=c(1)=0); 3-qubit star P_2 - 3P_3 >= 0 on 200 random rank-2: min {st:+.3e} (proved in agentT23 Cor 4\')')

# ---------------------------------------------------------------- 5. qubit reformulations
n = 3; V = torch.randn(8, 3, dtype=CT); rho = V @ V.conj().T; rho = rho / torch.trace(rho).real
Pa = [torch.eye(2, dtype=CT), torch.tensor([[0, 1], [1, 0]], dtype=CT), torch.tensor([[0, -1j], [1j, 0]], dtype=CT), torch.tensor([[1, 0], [0, -1]], dtype=CT)]
K = 0
for idx in itertools.product(range(4), repeat=n):
    Pm = Pa[idx[0]]
    for i in idx[1:]: Pm = torch.kron(Pm, Pa[i])
    wgt = sum(1 for i in idx if i)
    K += ((1 - t) / 2) ** (n - wgt) * ((1 + t) / 2) ** wgt * torch.trace(Pm @ rho).real ** 2
Pk = agg(pattern(V / (V.abs() ** 2).sum().sqrt(), n, 2), n)
say('Q1', f'qubit Pauli form K_n(rho) = sum_P ((1-t)/2)^#I ((1+t)/2)^#sigma (Tr P rho)^2 = sum_T (-lam)^|T| p_T: {K.item():.10f} vs {sum((-lam) ** k * Pk[k] for k in range(n+1)).item():.10f}')
# induction identity and MON equivalence
from step3 import site_mats, step as step3
def Dop(Y, m):
    Z = Y
    for j in range(m):
        Zr = Z.reshape(2 ** j, 2, 2 ** (m - j - 1), 2 ** j, 2, 2 ** (m - j - 1))
        tr = torch.einsum('aibcid->abcd', Zr)
        Z = ((1 + t) * Zr - t * torch.einsum('abcd,ij->aibcjd', tr, torch.eye(2, dtype=CT))).reshape(2 ** m, 2 ** m)
    return Z
def Kf(X, m): return torch.einsum('ij,ij->', X.conj(), Dop(X, m)).real
def Phi1op(X, m): return Kf(X, m) - (1 + t) * (X.abs() ** 2).sum() + t * torch.trace(X).real ** 2
n = 4; V = torch.randn(16, 3, dtype=CT); rho = V @ V.conj().T; rho = rho / torch.trace(rho).real
Rr = rho.reshape(8, 2, 8, 2); A, B, Kb = Rr[:, 0, :, 0], Rr[:, 1, :, 1], Rr[:, 0, :, 1]
stp = (1 + t) * (Kf(Kb, 3) - (Kb.abs() ** 2).sum()) - t * (torch.einsum('ij,ij->', A.conj(), Dop(B, 3)).real - torch.trace(A).real * torch.trace(B).real)
say('IND1', f'Phi1_n(rho) = Phi1_(n-1)(A) + Phi1_(n-1)(B) + 2 step  (split of last qubit): {Phi1op(rho, 4).item():.10f} vs {(Phi1op(A, 3) + Phi1op(B, 3) + 2 * stp).item():.10f}')
P = agg(pattern(V / (V.abs() ** 2).sum().sqrt(), 4, 2), 4)
mon_pattern = sum(c1(k) * (4 + 2 * k) / (3 * 4) * P[k] for k in range(5))
avgstep = sum(step3(rho, 4, j, 'avg') for j in range(4)) / 4
say('IND2', f'average over sites j and Haar bases of 2*step = sum_T c1(|T|)(n+2|T|)/(3n) p_T : {2 * avgstep.item():.10f} vs {mon_pattern.item():.10f}')
# MON: also = Phi1_n - E_{j,U} sum_a Phi1_{n-1}(branch);  verify with explicit random-basis Monte Carlo is unnecessary: P^s average identity
say('IND3', 'E_U sum_a (U|a><a|U^+)^{(x)2} = (I+F)/3 = (2/3)P^s  (Haar 2-design), hence RHS of MON = (2/(3n)) sum_T (n-|T|) c1(|T|) p_T  [algebra]')

# ---------------------------------------------------------------- 6. refutations / necessity
# rank-3 qutrit
phi3 = torch.zeros(9, dtype=CT); phi3[0] = phi3[4] = phi3[8] = 1 / 3 ** .5
V = torch.kron(torch.eye(3, dtype=CT) / 3 ** .5, phi3[:, None])    # C = I/3 (x) Phi_3, rank 3
P = agg(pattern(V, 3, 3), 3)
say('REF1', f'rank-3 qutrit C = I_3/3 (x) |Phi_3><Phi_3|: P_k = {P.numpy().round(6)}; T2 = {F(c2, P, 3).item():+.6f} (exact -20/81 = {-20/81:+.6f}); T1 form = {F(c1, P, 3).item():+.6f} (-40/243 = {-40/243:+.6f})  => rank 2 is needed')
# [[5,1,3]] code: Down fails at |T| = 5
X, Z, I2 = Pa[1], Pa[3], Pa[0]
def pstr(s):
    M = {'X': X, 'Z': Z, 'I': I2}[s[0]]
    for ch in s[1:]: M = torch.kron(M, {'X': X, 'Z': Z, 'I': I2}[ch])
    return M
gens = ['XZZXI', 'IXZZX', 'XIXZZ', 'ZXIXZ']
Pc = torch.eye(32, dtype=CT)
for gstr in gens: Pc = Pc @ (torch.eye(32, dtype=CT) + pstr(gstr)) / 2
ev, evec = torch.linalg.eigh(Pc); Vc = evec[:, ev > 0.5] / 2 ** .5
p5 = pattern(Vc, 5, 2); P5 = agg(p5, 5)
say('REF2', f'[[5,1,3]] code projector (rank {int((ev > 0.5).sum())}): P_k = {P5.numpy().round(6)}; Down at T=[5]: sum_j p_([5]-j) - 5 p_[5] = {(P5[4] - 5 * P5[5]).item():+.6f} (= -5/64); T2 value {F(c2, P5, 5).item():+.4f} >= 0')
# Up fails: GHZ_3 (x) |0>
V = torch.stack([ket([0, 0, 0, 0], 2, 4), ket([1, 1, 1, 0], 2, 4)], 1) / 2 ** .5
p = pattern(V, 4, 2)
say('REF3', f'Up fails: C = (|000><000|+|111><111|)/2 (x) |0><0|: p_123 = {p[7].item():.6f} (=1/16) > p_1234 = {p[15].item():.6f}')
# fixed-site step fails
rho = torch.kron(torch.tensor([[.5, 0, 0, .5], [0, 0, 0, 0], [0, 0, 0, 0], [.5, 0, 0, .5]], dtype=CT), torch.eye(2, dtype=CT) / 2)
Rr = rho.reshape(4, 2, 4, 2); A, B, Kb = Rr[:, 0, :, 0], Rr[:, 1, :, 1], Rr[:, 0, :, 1]
stp = (1 + t) * (Kf(Kb, 2) - (Kb.abs() ** 2).sum()) - t * (torch.einsum('ij,ij->', A.conj(), Dop(B, 2)).real - torch.trace(A).real * torch.trace(B).real)
best = max(step3(rho, 3, j, 'max').item() for j in range(3))
say('REF4', f'fixed-site induction step fails: rho = Phi+ (x) I/2, split on site 3 (any basis): step = {stp.item():+.6f} (= -5/27); best site/basis step = {best:+.6f}')
# Omega_pi PSD only for product pi
from omega import Omega
vals = {nm: torch.linalg.eigvalsh(Omega(v, 4, 2, 'T2')).min().item() for nm, v in
        [('product', ket([0] * 4, 2, 4)), ('W_4', wstate(4)), ('GHZ+_4', ghzpm(4)[:, 0]), ('Bell(x)00', kron(torch.tensor([1, 0, 0, 1], dtype=CT) / 2 ** .5, ket([0, 0], 2, 2)))]}
say('REF5', 'lambda_min of the cross operator Omega_pi (n=4, T2): ' + ', '.join(f'{k} {v:+.4f}' for k, v in vals.items()) + '  (the product lemma does not extend to entangled pi)')
# LP relaxations fail
from lp1 import run as lp1run
from lp2 import run as lp2run
r1 = lp1run(3, 'T1', True); r2, _ = lp2run(3, 'T1')
say('REF6', f'n=3 LP over qubit weight enumerators (A,B,shadow >=0, odd mass <= 1/4, purity ratio): min T1 = {r1.fun:+.4f}; with split enumerators of the L-purification: {r2.fun:+.4f}  (true min = 0: LP bounds are insufficient)')
from mon import Delta
from lp1 import mats
MP, MB, MG = mats(3); obj = np.array([float(Delta(3, k)) / 8 for k in range(4)])
rm = linprog(obj, A_ub=np.array(list(-MB) + list(-MP) + [MB[0]]), b_ub=[0] * 8 + [1], A_eq=[np.eye(4)[0]], b_eq=[1], bounds=[(0, None)] * 4)
say('REF7', f'MON_3 is not LP-implied either: LP min {rm.fun:+.4f} (numerical true min 0)')
# GHZ_m (x) product closed forms for the extremal ratio
def rGHZ(m, which):
    S = 0.5 * ((1 + t) ** m + (-t) ** m - 1)
    Q = -0.5 * ((1 + t) ** m - (-t) ** m) + 0.5 + (t if which == 'T1' else ((1 + t) ** m - (1 - t) ** m) / 2 ** m)
    return -Q / S
for which in ['T1', 'T2']:
    U = ghzpm(5); S, S2, Q = SSQ(U, 5, 2, c1 if which == 'T1' else c2)
    say('GHZ', f'{which}: closed form r(5) = {rGHZ(5, which):.6f} vs direct {(-Q / (S * S2).sqrt()).item():.6f}; r(m), m=3..12: {[round(rGHZ(m, which), 4) for m in range(3, 13)]} (all < 1)')

# ---------------------------------------------------------------- 7. adversarial summary
if os.path.exists('adv.out'):
    best = {}
    for line in open('adv.out'):
        mm = re.match(r'(T\d) n=(\d) d=(\d) .*= ([+-][\d.]+)', line)
        if mm:
            key = (mm.group(1), int(mm.group(2)), int(mm.group(3))); best[key] = min(best.get(key, 9), float(mm.group(4)))
    for key in sorted(best):
        which, n, d = key
        ref = max(rGHZ(m, which) for m in range(3, n + 1)) if which in ('T1', 'T2') else float('nan')
        say('ADV', f'{which} n={n} d={d}: adversarial min Q/sqrt(SS\') = {best[key]:+.6f};  -max_(m<=n) r_GHZ(m) = {-ref:+.6f}  (violation iff < -1)')

# ---------------------------------------------------------------- 8. measurement monotonicity (MON) reduction, general d
def mub(d):
    if d == 2:
        return [torch.eye(2, dtype=CT), torch.tensor([[1, 1], [1, -1]], dtype=CT) / 2 ** .5, torch.tensor([[1, 1], [1j, -1j]], dtype=CT) / 2 ** .5]
    om = np.exp(2j * np.pi / 3)
    Bs = [torch.eye(3, dtype=CT)]
    for k in range(3):
        Bs.append(torch.tensor([[om ** (a * j + k * j * j) for a in range(3)] for j in range(3)], dtype=CT) / 3 ** .5)
    return Bs
def branches(V, n, d, j, Bm):
    """columns of V restricted by <a|_j in basis Bm: returns list of (d^(n-1) x r) matrices"""
    X = V.reshape((d,) * n + (V.shape[1],)); X = torch.movedim(X, j, 0)
    Y = torch.einsum('ab,b...->a...', Bm.conj().T, X)
    return [Y[a].reshape(d ** (n - 1), V.shape[1]) for a in range(d)]
errM = 0
for (n, d) in [(4, 2), (3, 3)]:
    V = torch.randn(d ** n, 2, dtype=CT)
    lhs = F(c1, agg(pattern(V, n, d), n), n)
    avg = 0; Bs = mub(d)
    for j in range(n):
        for Bm in Bs:
            for Vb in branches(V, n, d, j, Bm):
                avg += F(c1, agg(pattern(Vb, n - 1, d), n - 1), n - 1)
    avg = avg / (n * len(Bs))
    P = agg(pattern(V, n, d), n)
    mon = sum(c1(k) * ((d - 1) * n + 2 * k) / ((d + 1) * n) * P[k] for k in range(n + 1))
    errM = max(errM, abs((lhs - avg) - mon).item())
say('MON1', f'Phi1_n(C) - E_(site j, basis from a complete MUB set = 2-design) sum_a Phi1_(n-1)(<a|C|a>_j) = sum_T c1(|T|)((d-1)n+2|T|)/((d+1)n) p_T : max error {errM:.1e} ((4,2),(3,3))')
V = torch.stack([ket([0, 0, 0, 0], 2, 4), ket([1, 1, 1, 0], 2, 4)], 1) / 2 ** .5; P = agg(pattern(V, 4, 2), 4)
m1 = sum(c1(k) * (4 + 2 * k) * P[k] for k in range(5)); m2 = sum(c2(k) * (4 + 2 * k) * P[k] for k in range(5))
say('MON2', f'C = GHZ_3 (x) |0><0| / normalised, n=4 d=2: T1-MON sum c1 (n+2k) P_k = {m1.item():+.6f} (= +5/27); T2-MON = {m2.item():+.6f} (= -5/18): the MON route works for T1 only')
P3 = lambda V: agg(pattern(V, 3, 2), 3)
st3 = min((lambda P: (sum(c1(k) * (3 + 2 * k) * P[k] for k in range(4)) - 280 / 9 * (P[2] - 3 * P[3])).abs().item())(P3(torch.randn(8, 2, dtype=CT))) for _ in range(20))
say('MON3', f'n=3, d=2: T1-MON = (280/9)(P_2 - 3P_3) identically (max deviation on 20 random {st3:.1e}), so MON_3 = star inequality (agentT23 Cor 4\')')
for (n, d) in [(4, 2), (5, 2), (3, 3)]:
    D = d ** n; wv = torch.tensor([c1(k) * ((d - 1) * n + 2 * k) for k in range(n + 1)])
    def vm(x):
        V = torch.complex(x[:2 * D], x[2 * D:]).reshape(D, 2); return (wv * agg(pattern(V, n, d), n)).sum() / ((V.abs() ** 2).sum()) ** 2
    def fgm(x):
        xt = torch.tensor(x, requires_grad=True); v = vm(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
    b = min(minimize(fgm, rng.standard_normal(4 * D), jac=True, method='L-BFGS-B', options={'maxiter': 3000}).fun for _ in range(4))
    say('MON4', f'adversarial min of T1-MON_(n,d)/(TrC)^2 over rank-2 PSD C, n={n} d={d}: {b:+.3e}')

# ---------------------------------------------------------------- 9. Theorem Sp identities for c1 (PSD) and c3 (indefinite)
e1 = e3 = 0
for (nc, m, d) in [(2, 2, 2), (2, 3, 2), (3, 2, 2), (2, 2, 3)]:
    Uc = randframe(nc, d); phi = torch.randn(d ** m, dtype=CT); phi = phi / phi.norm()
    a, b = float(rng.uniform(.05, 1)), float(rng.uniform(.05, 1)); n = nc + m
    U = (Uc[:, None, :] * phi[None, :, None]).reshape(-1, 2)
    s0, s1, q = laws(U, n, d); sc0, sc1, qc = laws(Uc, nc, d)
    sM = agg(walsh(cross_profile(phi, phi, m, d), m), m); El = sum(sM[k] * lam ** k for k in range(m + 1))
    for sign, cf in [(+1, c1), (-1, cm)]:
        P = a * a * s0 + b * b * s1 + 2 * sign * a * b * q; Pc = a * a * sc0 + b * b * sc1 + 2 * sign * a * b * qc
        extra = (El - 1) * (a * a + b * b - 2 * t * a * b)
        err = abs(F(cf, P, n) - (El * F(cf, Pc, nc) + extra)).item()
        if sign > 0: e1 = max(e1, err)
        else: e3 = max(e3, err)
say('SP4', f'Theorem Sp: Phi_c1(C) = E lam^M Phi_c1(C_c) + (E lam^M - 1)(||C_c||^2 - 2t s1 s2) [PSD] err {e1:.1e};  same for c3 with C_c = aP0 - bP1 err {e3:.1e}')
