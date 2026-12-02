# Explicit counterexample to the multi-form Wootters (convex-roof) decomposition for K=3:
# tau = (I, sigma_x, sigma_z) realised by rho = w1 w1^* + w2 w2^* on C^2 (x) C^4.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
torch.set_default_dtype(torch.float64)
exec(open('/home/user/MAJOR/lemma/agentAMAH2/t3_roof.py').read().split("worst=-9")[0].replace("K=int(sys.argv[1]); r=int(sys.argv[2]); m=int(sys.argv[3]); trials=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))","K=3; r=2; m=6; rng=np.random.default_rng(0)"))
w1=[[1,0],[0,1],[-2,0],[0,1]]; w2=[[0,1],[-1,0],[0,0],[1,0]]
W=torch.tensor(np.array([w1,w2],dtype=complex))
print('sqrt Q(rho) =',np.sqrt(Qmixed(W).item()),' (expect sqrt 6 =',np.sqrt(6),')')
# any pure x = h1 w1 + h2 w2 has Q(x) = 2 |h|^4 :
for _ in range(3):
    h=rng.standard_normal(2)+1j*rng.standard_normal(2)
    X=torch.einsum('i,ilj->lj',torch.tensor(h),W)
    print('Q(x)/(2|h|^4) =',Qpure(X).item()/(2*np.linalg.norm(h)**4))
print('hence every decomposition has sum sqrt Q = sqrt2 * Tr rho/... =',np.sqrt(2)*2,'>',np.sqrt(6))
