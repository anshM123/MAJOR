import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
n=2; B=basis(n); pts = np.load('../agentG3Q/n2_tight.npy')
print(pts.shape)
rng=np.random.default_rng(0)
P = rand_psi(n,rng); print('rand F', F(P,B,n))
for Psi in pts:
    print('F', F(Psi,B,n), {S:round(v,4) for S,v in sectors(Psi,B,n).items()})
    tot = 0
    for Ku in odd_subsets(n):
        for Kv in odd_subsets(n):
            C = parity_component(Psi,Ku,Kv,n); tot = tot + C
            print('  comp',Ku,Kv,'norm',round(np.linalg.norm(C),4))
    print('  recon err', np.abs(tot-Psi).max())
    # F with off-diagonal components removed
    Pd = parity_component(Psi,(0,),(0,),n)+parity_component(Psi,(1,),(1,),n)
    print('  F(diag only)', F(Pd,B,n), ' F(diag - off)', F(2*Pd-Psi,B,n))
