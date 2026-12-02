"""T1: consistency of definitions / reformulation (Lemma 1.1, (0.1)), affinity in t."""
import numpy as np
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acore import *

rng = np.random.default_rng(1)
dA = dB = 3
o = ops(dA, dB)
worst = {}
def upd(k, v):
    worst[k] = max(worst.get(k, 0), v)

for trial in range(200):
    u0, u1, v0, v1 = [rc(9, rng=rng) for _ in range(4)]
    t = rng.uniform(0.05, 1.5)
    # Etilde = sum_{S nonempty} t^|S| L_S
    Et = Etilde(dA, dB, t)
    upd('Etilde expansion', np.abs(Et-(t*o['LA']+t*o['LB']+t*t*o['LAB'])).max())
    # (0.1): ell_S(A,B) polarisation == zeta_S ; ell_S(A) == E^S_0
    al, be = rc(2, rng=rng)
    A = al*np.outer(u0, v0.conj()); B = be*np.outer(u1, v1.conj())
    for S in ('A', 'B', 'AB'):
        lam = np.exp(1j*rng.uniform(0, 2*np.pi))
        lhs = ell(A+lam*B, dA, dB, S)
        zeta = np.vdot(kron(u0, v1), o['L'+S]@kron(u1, v0))
        E0 = np.vdot(kron(u0, v0), o['L'+S]@kron(u0, v0)).real
        E1 = np.vdot(kron(u1, v1), o['L'+S]@kron(u1, v1)).real
        rhs = abs(al)**2*E0+abs(be)**2*E1+2*np.real(np.conj(al)*be*lam*zeta)
        upd('ell polarisation', abs(lhs-rhs)/(1+abs(lhs)))
        # sigma1 sigma2 phase independent and = |al be| DU DV
        sv = np.linalg.svd(A+lam*B, compute_uv=False)
        DU = np.sqrt(np.vdot(u0,u0).real*np.vdot(u1,u1).real-abs(np.vdot(u0,u1))**2)
        DV = np.sqrt(np.vdot(v0,v0).real*np.vdot(v1,v1).real-abs(np.vdot(v0,v1))**2)
        upd('s1s2', abs(sv[0]*sv[1]-abs(al*be)*DU*DV)/(1+sv[0]*sv[1]))
    # D^A^2 + D^B^2 = D^2
    x = kron(u0, u1)
    DA2 = 0.5*np.vdot(x, (o['I']-o['FA'])@(o['I']+o['FB'])@x).real
    DB2 = 0.5*np.vdot(x, (o['I']+o['FA'])@(o['I']-o['FB'])@x).real
    upd('DA2+DB2=D2', abs(DA2+DB2-DU**2)/(1+DU**2))
    upd('DA2>=0 violation', max(0, -DA2))
for k, v in worst.items():
    print(f'{k:25s} worst err {v:.2e}')

# ---- Lemma 1.1 equivalence check: AH slack sign vs. min over phases/ratio of reformulated form
# min over (alpha,beta,lambda) of sum_S t^{|S|} ell_S(C_S) + 2 t s1 s2 should be >=0 iff AH slack >=0.
# Direct numerical minimisation over parameters (independent of the algebra).
from scipy.optimize import minimize
def reform_min(u0, u1, v0, v1, t):
    DU = np.sqrt(np.vdot(u0,u0).real*np.vdot(u1,u1).real-abs(np.vdot(u0,u1))**2)
    DV = np.sqrt(np.vdot(v0,v0).real*np.vdot(v1,v1).real-abs(np.vdot(v0,v1))**2)
    def f(p):
        r, pA, pB, pAB = p
        al, be = np.cos(r), np.sin(r)
        A = al*np.outer(u0, v0.conj()); B = be*np.outer(u1, v1.conj())
        val = 0
        for S, ph in (('A', pA), ('B', pB), ('AB', pAB)):
            val += t**len(S)*ell(A+np.exp(1j*ph)*B, 3, 3, S)
        return val+2*t*abs(al*be)*DU*DV
    best = min((minimize(f, rng.uniform(0, 2*np.pi, 4), method='Nelder-Mead',
                         options=dict(xatol=1e-10, fatol=1e-13, maxiter=4000)) for _ in range(6)),
               key=lambda r: r.fun)
    return best.fun
print('\nLemma 1.1 equivalence (sign agreement, AH slack vs reformulated min), t=2/3 and t=1.3:')
agree = 0; n = 0
for trial in range(12):
    u0, u1, v0, v1 = [rc(9, rng=rng) for _ in range(4)]
    for t in (2/3, 1.3):
        zS, e0, e1, DU, DV = quantities(u0, u1, v0, v1, 3, 3, t)
        K = sum(abs(z) for z in zS.values())-t*DU*DV
        closed = (e0+e1)/2-np.sqrt(((e0-e1)/2)**2+K**2) if K >= 0 else min(e0, e1)
        m = reform_min(u0, u1, v0, v1, t)
        n += 1; agree += abs(m-closed) < 1e-6*(1+abs(closed))
        print(f'  t={t:.3f} numeric min {m:+.8f} closed form {closed:+.8f}')
print(f'  agreement {agree}/{n}')
