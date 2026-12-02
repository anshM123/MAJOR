"""Named families: reduced ratio r = -Q/sqrt(SS') for T1/T2 (need r <= 1) and r3 = Q_-/sqrt(SS') for T3 (need <= 1);
also the direct minimum over (a,b) of the normalised functional.  writes fams.out"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shd import *
t = 2 / 3
cfs = {'T1': c_T1, 'T2': lambda k: c_T2(k, t), 'T3': lambda k: (-1) ** k * ((1 + 2 * t) ** k - 1) - (2 * t if k % 2 else 0)}
def bell(s):
    v = torch.zeros(4, dtype=CT)
    if s == '+': v[0] = v[3] = 1
    elif s == '-': v[0] = 1; v[3] = -1
    elif s == 'p': v[1] = v[2] = 1
    else: v[1] = 1; v[2] = -1
    return v / 2 ** .5
def fams(n):
    F = {'GHZ': ghz(n), 'GHZpm': ghzpm(n), 'Wcore': wcore(n), 'W,Dicke2': torch.stack([dicke(n, 1), dicke(n, 2)], 1),
         'Dicke0,n': torch.stack([dicke(n, 0), dicke(n, n)], 1)}
    if n % 2 == 0:
        k = n // 2
        F['Bell+^k,Bell-^k'] = torch.stack([kron(*[bell('+')] * k), kron(*[bell('-')] * k)], 1)
        F['Bell+^k,Psi+^k'] = torch.stack([kron(*[bell('+')] * k), kron(*[bell('p')] * k)], 1)
    U, _ = torch.linalg.qr(torch.stack([ghzpm(n)[:, 0] + 0.3 * wstate(n), dicke(n, 2) + 0.2 * ghzpm(n)[:, 1]], 1)); F['GHZ+W,D2+GHZ- (no product)'] = U
    torch.manual_seed(n); F['random'] = frame(torch.randn(2 ** n, 2, dtype=CT), n, 2)
    return F
def cyc(n):   # qutrit cyclic code: words with 1 at i, 2 at i+1
    ws = []
    for i in range(n):
        bits = [0] * n; bits[i] = 1; bits[(i + 1) % n] = 2; ws.append(ket(bits, 3, n))
    om = np.exp(2j * np.pi / n)
    u0 = sum(ws) / n ** .5; u1 = sum(om ** i * ws[i] for i in range(n)) / n ** .5
    return torch.stack([u0, u1], 1)
with open('fams.out', 'w') as fo:
    def out(s): print(s); fo.write(s + '\n')
    for n in range(3, 8):
        for nm, U in fams(n).items():
            row = []
            for w, cf in cfs.items():
                S, S2, Q = SSQ(U, n, 2, cf)
                r = (-Q if w != 'T3' else Q) / (S * S2).sqrt() if S * S2 > 1e-12 else torch.tensor(float('nan'))
                fmin = min((a * a * S + (1 - a) ** 2 * S2 + 2 * a * (1 - a) * (Q if w != 'T3' else -Q)).item() for a in np.linspace(0, 1, 101))
                row.append(f'{w}: r={r.item():+.4f} min={fmin:+.4f}')
            out(f'n={n} d=2 {nm:28s} ' + '  '.join(row))
    for n in [3, 4]:
        U = cyc(n); row = []
        for w, cf in cfs.items():
            S, S2, Q = SSQ(U, n, 3, cf); r = (-Q if w != 'T3' else Q) / (S * S2).sqrt()
            row.append(f'{w}: r={r.item():+.4f}')
        out(f'n={n} d=3 {"cyclic code (1 at i, 2 at i+1)":28s} ' + '  '.join(row))
