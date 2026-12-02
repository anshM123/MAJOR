"""Does sup_n h(n)/(1-p(n)) alone dominate sum_c h(e_c)?  And where is the P3 maximiser relative to rho_B?"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(9)
def suphp(P, starts=16):
    Pt = torch.tensor(P); Mt = MmatsT(Pt); rB = torch.einsum('lac,lbc->ab', Pt, Pt.conj()); best = (-1, None)
    def f(x):
        p = torch.tensor(x, requires_grad=True); nn = torch.complex(p[:3], p[3:]); nn = nn/torch.sqrt(torch.sum(torch.abs(nn)**2))
        pn = torch.real(nn.conj() @ rB @ nn)  # p(n) = <n|rho_B|n> ?  check convention below
        v = -CnT(Mt, nn)**2/(1-pn); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        o = minimize(f, rng.standard_normal(6), jac=True, method='L-BFGS-B')
        if -o.fun > best[0]: best = (-o.fun, o.x)
    return best
# convention check: p(n) used in V2eT is Tr X, X = (e^dag Psi)(...)^dag -> p = sum |sum_a conj(e_a) P[l,a,c]|^2 = e^dag rho_B^T e?
P = normP(rand_psi(3, rng)); e = rng.standard_normal(3)+1j*rng.standard_normal(3); e /= np.linalg.norm(e)
X = np.einsum('a,lac->lc', e.conj(), P); rB = np.einsum('lac,lbc->ab', P, P.conj())
print('p conv check', np.sum(np.abs(X)**2), np.real(e.conj() @ rB @ e), np.real(e.conj() @ rB.T @ e))
for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy', '../agentSTAR/npT_3_9_1e-2.npy', '../agentSTAR/npT_4_9_1e-2.npy']:
    P = normP(np.load(f)); s, x = suphp(P); n = x[:3]+1j*x[3:]; n /= np.linalg.norm(n)
    rB = np.einsum('lac,lbc->ab', P, P.conj()); w, U = np.linalg.eigh(rB)
    sp, xp = supP3(P, rng); m = xp[:3]+1j*xp[3:]; m /= np.linalg.norm(m)
    print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.6f} sup h/(1-p) {s:.6f}  supP3 {sp:.6f} | eig rhoB {np.round(w,4)} |<n*,vmin>| {abs(np.vdot(U[:,0], n)):.3f} |<nP3,vmin>| {abs(np.vdot(U[:,0], m)):.3f} |<n*,nP3>| {abs(np.vdot(n,m)):.3f}')
