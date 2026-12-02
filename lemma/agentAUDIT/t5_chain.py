"""T5: the d=3 assembly (Lemma 8.2 Schmidt-adapted AB bound, plane decompositions, Theorem 2 chain)
and the two-point lemma 8.3, implemented independently in numpy."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from acore import ell, ops, rc

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
pairs = [(0, 1), (0, 2), (1, 2)]
def wbasis():
    B = []
    for i, j in pairs:
        W = np.zeros((3, 3), complex); W[i, j] = 1/np.sqrt(2); W[j, i] = -1/np.sqrt(2); B.append(W)
    return B
W0 = wbasis()

def T_of(X, dB):
    return np.einsum('ac,kl,abk,cdl->bd', eps, eps, X.reshape(2, dB, 2), X.reshape(2, dB, 2))
def S_of(X, dA):
    return np.einsum('bd,kl,abk,cdl->ac', eps, eps, X.reshape(dA, 2, 2), X.reshape(dA, 2, 2))
def dp(S1, S2):
    return np.trace(S1)*np.trace(S2)-np.trace(S1@S2)
def DA(X, dA, dB, site):
    o = ops(dA, dB); x = np.kron(X[:, 0], X[:, 1])
    sg = -1 if site == 'A' else 1
    M = (o['I']+sg*o['FA'])@(o['I']-sg*o['FB'])
    return np.sqrt(max(0.5*np.vdot(x, M@x).real, 0))
def plane_of(Om):
    U, s, Vh = np.linalg.svd(Om)
    return U[:, :2]
def compA(X, QA, dB=3):   # compress A to plane basis QA (3x2): coords
    return np.einsum('ai,abk->ibk', QA.conj(), X.reshape(3, dB, 2)).reshape(2*dB, 2)
def compB(X, QB, dA=3):
    return np.einsum('bj,abk->ajk', QB.conj(), X.reshape(dA, 3, 2)).reshape(dA*2, 2)
def sl2():
    M = rc(2, 2, rng=rng); return M/np.sqrt(np.linalg.det(M))

worst = {}
def upd(k, v):
    worst[k] = max(worst.get(k, -np.inf), v)

for trial in range(400):
    sc = rng.choice([0.2, 1, 5])
    X, Y = rc(9, 2, rng=rng), rc(9, 2, rng=rng)
    if trial % 4 == 1:   # low-rank / structured
        X[:, 1] = X[:, 0]*0.3+1e-3*X[:, 1]
    WA, WB, WAB = sl2(), sl2(), sl2()
    if trial % 4 == 2:
        WA = WB = WAB = np.diag(np.exp(1j*rng.uniform(0, 6.3, 2)))*1.0; WA = WA/np.sqrt(np.linalg.det(WA)); WB = WA; WAB = WA
    Xp = X@WAB
    CA, CB, CAB = X@WA@Y.conj().T, X@WB@Y.conj().T, Xp@Y.conj().T
    v = (np.kron(Xp[:, 0], Y[:, 1])-np.kron(Xp[:, 1], Y[:, 0])).reshape(3, 3, 3, 3)   # [a1,b1,a2,b2]
    Mx = np.array([[np.einsum('ac,bd,abcd->', a.conj(), b.conj(), v) for b in W0] for a in W0])
    U, s, Vh = np.linalg.svd(Mx)
    om = [sum(U[al, j]*W0[al] for al in range(3)) for j in range(3)]
    nu = [sum(Vh[j, be]*W0[be] for be in range(3)) for j in range(3)]
    # m in adapted basis diagonal?
    m = np.array([[np.einsum('ac,bd,abcd->', om[i].conj(), nu[j].conj(), v) for j in range(3)] for i in range(3)])
    upd('offdiag m', np.abs(m-np.diag(np.diag(m))).max()/(1+np.abs(m).max()))
    # N blocks and ell_AB decomposition
    tot = 0; bound = 0
    QA = [plane_of(o_) for o_ in om]; QB = [plane_of(n_) for n_ in nu]
    for i in range(3):
        for j in range(3):
            N = np.array([[2*np.einsum('ac,bd,ab,cd->', om[i].conj(), nu[j].conj(), Xp[:, k].reshape(3, 3), Y[:, l].reshape(3, 3))
                           for l in range(2)] for k in range(2)])
            val = np.sum(N.conj()*N.T).real
            tot += val
            if i != j:
                upd('offdiag block negative', -val)
            else:
                XJ = compB(compA(X, QA[i]).reshape(2, 3, 2).reshape(6, 2), QB[j], dA=2)
                YJ = compB(compA(Y, QA[i]).reshape(6, 2), QB[j], dA=2)
                TJ = dp(T_of(XJ, 2), T_of(YJ, 2)); SJ = dp(S_of(XJ, 2), S_of(YJ, 2))
                upd('|detN| vs 1/4|T+S|', abs(abs(np.linalg.det(N))-0.25*abs(TJ+SJ))/(1+abs(TJ+SJ)))
                upd('block >= -2|detN| violation', -(val+2*abs(np.linalg.det(N))))
                if i == 0: TS = []
                TS.append((TJ, SJ))
    lAB = ell(CAB, 3, 3, 'AB')
    upd('ell_AB block sum identity', abs(tot-lAB)/(1+abs(lAB)))
    boundAB = -0.5*sum(abs(T+S) for T, S in TS)
    upd('ell_AB >= Schmidt bound violation', boundAB-lAB)
    # plane decompositions of ell_A, ell_B and D's
    XA = [compA(X, Q) for Q in QA]; YA = [compA(Y, Q) for Q in QA]
    XB = [compB(X, Q) for Q in QB]; YB = [compB(Y, Q) for Q in QB]
    lA = ell(CA, 3, 3, 'A'); lB = ell(CB, 3, 3, 'B')
    upd('ell_A plane decomposition', abs(lA-sum(ell(XA[j]@WA@YA[j].conj().T, 2, 3, 'A') for j in range(3)))/(1+abs(lA)))
    upd('ell_B plane decomposition', abs(lB-sum(ell(XB[j]@WB@YB[j].conj().T, 3, 2, 'B') for j in range(3)))/(1+abs(lB)))
    dAX = DA(X, 3, 3, 'A'); dBX = DA(X, 3, 3, 'B'); dAY = DA(Y, 3, 3, 'A'); dBY = DA(Y, 3, 3, 'B')
    upd('D^A plane decomposition', abs(dAX**2-sum(DA(XA[j], 2, 3, 'A')**2 for j in range(3)))/(1+dAX**2))
    upd('D^B plane decomposition', abs(dBX**2-sum(DA(XB[j], 3, 2, 'B')**2 for j in range(3)))/(1+dBX**2))
    # step 1/2 bounds (Prop 8.4 per plane)
    stepA = sum(-2*DA(XA[j], 2, 3, 'A')*DA(YA[j], 2, 3, 'A')+0.5*abs(TS[j][1]) for j in range(3))
    stepB = sum(-2*DA(XB[j], 3, 2, 'B')*DA(YB[j], 3, 2, 'B')+0.5*abs(TS[j][0]) for j in range(3))
    upd('ell_A >= stepA violation', stepA-lA)
    upd('ell_B >= stepB violation', stepB-lB)
    chain = stepA+stepB+boundAB
    final = -2*(dAX*dAY+dBX*dBY)
    upd('chain >= final violation', final-chain)
    upd('GSL\' violation (rel)', (final-(lA+lB+lAB))/(1+abs(final)))
for k, v in worst.items():
    print(f'{k:36s} {v:+.2e}')

# ---------------- two-point lemma ----------------
def twopoint(G):
    g02, g12, g22 = G[0, 2], G[1, 2], G[2, 2]
    a, b = abs(g02), abs(g12)
    if a+b == 0:
        al, be = 1.0+0j, 0j
    else:
        al, be = b/np.hypot(a, b), a/np.hypot(a, b)
        # relative phase: al*g12 and be*g02 opposite
        ph = np.angle(g02)-np.angle(g12)+np.pi
        al = al*np.exp(1j*ph)
    w0 = np.array([al, be])
    G01 = G[:2, :2]
    q = g22*(w0@G01.conj()@w0)
    phi = (np.pi-np.angle(q))/2 if abs(q) > 0 else 0
    al, be = al*np.exp(1j*phi), be*np.exp(1j*phi)
    e = np.eye(3)
    Vp = np.stack([e[0]+al*e[2], e[1]+be*e[2]], 1)/np.sqrt(2)
    Vm = np.stack([e[0]-al*e[2], e[1]-be*e[2]], 1)/np.sqrt(2)
    return Vp, Vm
def wedge2(V):
    return np.outer(V[:, 0], V[:, 1])-np.outer(V[:, 1], V[:, 0])
mx = -np.inf; cons = 0
for trial in range(20000):
    G = rc(3, 3, rng=rng); G = G+G.T
    if trial % 5 == 1: G[0, 2] = G[2, 0] = 0
    if trial % 5 == 2: G[2, 2] = 0
    if trial % 5 == 3: G[:2, :2] = 0
    Vp, Vm = twopoint(G)
    cons = max(cons, np.abs(Vp@Vp.conj().T+Vm@Vm.conj().T-np.eye(3)).max(),
               np.abs(wedge2(Vp)+wedge2(Vm)-wedge2(np.eye(3)[:, :2])).max())
    r = (np.linalg.norm(Vp.T@G@Vp)+np.linalg.norm(Vm.T@G@Vm))/np.linalg.norm(G)
    mx = max(mx, r)
print(f'two-point lemma: constraints err {cons:.1e}; max (||V+^T G V+||+||V-^T G V-||)/||G|| = {mx:.12f}')
# adversarial on the two-point construction
from scipy.optimize import minimize
def f(p):
    G = (p[:9]+1j*p[9:]).reshape(3, 3); G = G+G.T
    Vp, Vm = twopoint(G)
    return -(np.linalg.norm(Vp.T@G@Vp)+np.linalg.norm(Vm.T@G@Vm))/np.linalg.norm(G)
best = min(minimize(f, rng.standard_normal(18), method='Nelder-Mead', options=dict(maxiter=6000, fatol=1e-14, xatol=1e-10)).fun for _ in range(20))
print(f'two-point lemma adversarial (Nelder-Mead, 20 starts): max ratio = {-best:.12f}')
