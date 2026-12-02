"""Rigorous-style refutation of sqrt(V) superadditivity.  Upper bound on V(s1+s2):
V = T - tau_roof(rho_LC) <= T - sup_{C-bases} sum_{C-planes} C(rho_LC^pi)^2   (CAF: tau_roof >= Croof^2 >= sum_pi C_pi^2).
Lower side exact: V(s_i) = T_i - C(rho_LC,i)^2 for rank <= 2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
def Vexact_r2(P):
    if P.shape[2] == 1: return Tval(P)
    rLC = np.einsum('lac,mad->lcmd', P, P.conj()).reshape(4, 4); return Tval(P) - C4(rLC)**2
def Vupper(P, rng, starts=8):
    # swap roles: state on L x C with "B-index" = C (dim r=3) and purifier B: Psi'[l,c,a] = Psi[l,a,c]
    Q = np.transpose(P, (0, 2, 1)).copy(); best = 0; Pt = torch.tensor(Q); Mt = MmatsT(Pt)
    def f(x):
        p = torch.tensor(x, requires_grad=True); U = orthT(torch.complex(p[:9], p[9:]).reshape(3, 3))
        v = -sum(CnT(Mt, U[:, k])**2 for k in range(3)); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        o = minimize(f, rng.standard_normal(18), jac=True, method='L-BFGS-B'); best = max(best, -o.fun)
    return Tval(P) - best, best
rng = np.random.default_rng(8); found = 0
for t in range(200):
    P1 = rand_psi(1, rng)*rng.uniform(.3, 1); P2 = rand_psi(2, rng)*rng.uniform(.3, 1)
    rhs = (np.sqrt(Vexact_r2(P1)) + np.sqrt(Vexact_r2(P2)))**2
    P = np.concatenate([P1, P2], 2); vu, caf = Vupper(P, rng)
    if vu < rhs - 1e-9:
        found += 1; np.save('superadd_counter.npy', P)
        print(f'VIOLATION: V(s1+s2) <= {vu:.6f} < (sqrtV1+sqrtV2)^2 = {rhs:.6f}   [T {Tval(P):.6f}, CAF lower bound on tau_roof {caf:.6f}]')
        print('  V(s1) =', Vexact_r2(P1), ' V(s2) =', Vexact_r2(P2)); break
print('violations found:', found)
