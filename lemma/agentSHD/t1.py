import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
t = 2/3
c2 = lambda k: c_T2(k, t)
def rep(name, U, n, d):
    for nm, cf in [('T1', c_T1), ('T2', c2)]:
        S, S2, Q = SSQ(U, n, d, cf)
        r = (-Q / (S * S2).sqrt()).item() if S * S2 > 1e-14 else float('nan')
        print(f'{name:12s} n={n} {nm}: S={S:.5f} S\'={S2:.5f} Q={Q:+.5f}  -Q/sqrt(SS\')={r:+.4f}  Q+sqrt={Q+(S*S2).sqrt():+.5f}')
for n in range(3, 8):
    rep('GHZ', ghz(n), n, 2); rep('GHZpm', ghzpm(n), n, 2); rep('Wcore', wcore(n), n, 2)
    rep('W,0..01', torch.stack([wstate(n), ket([0]*(n-1)+[1],2,n)],1), n, 2) if False else None
    D = torch.stack([dicke(n, 1), dicke(n, 2)], 1); rep('Dicke12', D, n, 2)
    D = torch.stack([dicke(n, 0), dicke(n, n)], 1)
