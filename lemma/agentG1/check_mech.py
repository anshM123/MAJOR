# For each point: |gamma|, norms of the B-outputs B12=B(x1,y2), B21=B(x2,y1) and their product defect,
# product defect of each input vector. Mechanisms: (P) an input is product (user's lemma);
# (O) an output B12 or B21 is a product vector of norm <=1 (=> |gamma| <= its norm, Lemma O).
import torch,sys
from g1lib import *
from cplib import Kten
def red(v,i,n):
    T=torch.movedim(v.reshape((3,)*n),i,0).reshape(3,-1); return T@T.conj().T
def pdef(v,n):
    v=v/v.norm(); return sum(1-torch.linalg.eigvalsh(red(v,i,n))[-1].item() for i in range(n))
for f in sys.argv[1:]:
    d=torch.load(f); x,y=d['x'],d['y']; n=round(torch.log(torch.tensor(float(x.shape[0]))).item()/torch.log(torch.tensor(3.)).item())
    K=Kten(x,y,n); B12=K[:,0,1]; B21=K[:,1,0]; g=torch.vdot(B12,B21)
    print('%-34s n=%d |g|=%.5f |B12|=%.4f |B21|=%.4f pdef(B12)=%.1e pdef(B21)=%.1e pdef(x1,x2,y1,y2)=%s'%(f.split('/')[-1],n,g.abs(),B12.norm(),B21.norm(),
        pdef(B12,n) if B12.norm()>1e-9 else 0,pdef(B21,n) if B21.norm()>1e-9 else 0,['%.1e'%pdef(v,n) for v in [x[:,0],x[:,1],y[:,0],y[:,1]]]))
