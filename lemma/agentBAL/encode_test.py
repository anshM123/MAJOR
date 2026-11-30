import numpy as np
from ballib import *
Gs=np.load('Gs.npy',allow_pickle=True).item()
def apply_G(C,n,G):
    k=int(round(np.sqrt(G.shape[0]))); T=C.reshape((k,)*(2*n)).astype(complex)
    Gt=G.reshape(k,k,k,k)  # G[(i,j),(i',j')]
    for s in range(n):
        T=np.moveaxis(np.tensordot(Gt,T,axes=([2,3],[s,n+s])),[0,1],[s,n+s])
    return T.reshape(C.shape)
def enc_ratio(C,n,G): return np.real(np.vdot(C,apply_G(C,n,G)))/np.linalg.norm(C)**2
inputs={}
z=np.zeros(27); z[0]=1; o=np.zeros(27); o[13]=1
inputs['odd GHZ zero n=3']=(np.outer(z,z)+np.outer(o,o),3)
X=np.load('../agentIND/min_M5_bal_strong_N5_s11_0.npy'); X=X.reshape(243,-1)
if X.shape[1]!=2: X=X.reshape(-1,2)
inputs['IND M5 minimiser']=(X@X.T,5)
u=np.zeros(3);u[0]=1; v=np.zeros(3); v[1]=1; T1=np.outer(u,v)
inputs['traceless |0><1|^3']=(np.kron(np.kron(T1,T1),T1),3)
for nm,(C,n) in inputs.items():
    r0=ratio(C,n); W0=click_law(C,n)[0]
    print('%-22s n=%d ratio %.5f  W0=Pr(K=0) %.4f | GHZ-pad baseline ratio (2/3)*r = %.5f'%(nm,n,r0,W0,2/3*r0))
    for cn in ['[[3,1,2]]','[[5,1,3]]','[[7,1,3]]']:
        G=Gs[cn]; re=enc_ratio(C,n,G)
        print('     encoded by %-10s ratio %.6f   (retention r_out/r_in = %s)'%(cn,re,'%.4f'%(re/r0) if abs(r0)>1e-12 else 'inf (input is a zero, output > 0)'))
