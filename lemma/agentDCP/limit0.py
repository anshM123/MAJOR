# rho->0 limit of DCP: D1 = x1 y1^dag rank-one slice operator (all |J|>=2 traces 0), D2 = x2 y2^dag orthonormal frame.
# limit DCP: 9|<P1 D1, D2>|^2 <= (2-a)(1+beta2), a = sum_i ||Tr_i D1||^2.  maximise F = lhs-rhs (no tangent condition).
import torch,sys,time
from dlib import *
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); torch.manual_seed(seed); D=3**n
def build(p):
    x=orth(torch.complex(p[0],p[1])); y=orth(torch.complex(p[2],p[3])); return x,y
for k in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True)
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7]:
        opt=torch.optim.LBFGS([p],max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); x,y=build(p)
            M=dcp_block(x,y,n)  # in the limit gamma=-c exactly when D1 on slice
            a=S1(x[:,:1],y[:,:1],n); pen=S2(x[:,:1],y[:,:1],n)
            F=M[0,1].abs()**2-(2-a)*M[1,1].real
            loss=-F+lam*pen; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x,y=build(p); M=dcp_block(x,y,n); a=S1(x[:,:1],y[:,:1],n); pen=S2(x[:,:1],y[:,:1],n)
        F=M[0,1].abs()**2-(2-a)*M[1,1].real
    print(k,'pen %.1e a %.5f beta1 %.5f (1-a=%.5f) |gamma| %.5f beta2 %.5f F %.6f'%(pen,a,M[0,0].real-1,1-a,M[0,1].abs(),M[1,1].real-1,F),flush=True)
    torch.save((x,y),'pts/lim0_n%d_%d_%d.pt'%(n,seed,k))
