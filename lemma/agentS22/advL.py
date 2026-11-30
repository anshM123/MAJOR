# adversarial test of cross-term lemmas on the slice, SVD gauge parametrisation
import sys, torch, numpy as np
from crosslib import *
n=int(sys.argv[1]); which=sys.argv[2]; nst=int(sys.argv[3]); seed=int(sys.argv[4])
torch.manual_seed(seed); d=3; D=3**n
def unpack(p):
    A=torch.complex(p[0],p[1]); B=torch.complex(p[2],p[3])
    e,_=torch.linalg.qr(A); f,_=torch.linalg.qr(B)
    s=torch.stack([torch.tensor(1.0), torch.exp(p[4,0,0])])
    return e,f,s
def quantities(p):
    e,f,s=unpack(p)
    X=e*s; Y=f
    f0,s1,s2,_=stats(X,Y,n,d)
    c11=torch.linalg.vector_norm(cross(e[:,0],f[:,0],n))**2
    c22=torch.linalg.vector_norm(cross(e[:,1],f[:,1],n))**2
    a=cross(e[:,0],f[:,1],n); b=cross(e[:,1],f[:,0],n)
    c12=torch.linalg.vector_norm(a)**2; c21=torch.linalg.vector_norm(b)**2
    G12=torch.real(torch.vdot(a,b))
    return f0,s1,s2,c11,c22,c12,c21,G12,s
def margin(q):
    f0,s1,s2,c11,c22,c12,c21,G12,s=q
    s1_,s2_=s[0],s[1]
    if which=='L1':   # CS relaxation, SC form
        return (s1_**2+s2_**2 + s1_**2*c11 + s2_**2*c22 - 2*s1_*s2_*torch.sqrt(c12*c21+1e-30))/f0
    if which=='L1tn': # CS relaxation, trace-norm form
        return (2*s1_*s2_ + s1_**2*c11 + s2_**2*c22 - 2*s1_*s2_*torch.sqrt(c12*c21+1e-30))/f0
    if which=='L2':
        return 1 + torch.sqrt(c11*c22+1e-30) - torch.sqrt(c12*c21+1e-30)
    if which=='L3':   # each cross norm <= 1 + ?
        return 1 + torch.sqrt(c11*c22+1e-30) - torch.sqrt(c12)*torch.sqrt(c21)
    if which=='SC':
        return 2 - s1/f0
best=1e9
for st in range(nst):
    p=torch.randn(5,D,2)*1.0; p[4]=0; p[4,0,0]=torch.randn(())*0.5
    p.requires_grad_(True)
    for lam in [10.,100.,1e3,1e4,1e5]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            opt.zero_grad(); q=quantities(p); L=margin(q)+lam*q[2]/q[0]; L.backward(); return L
        opt.step(cl)
    with torch.no_grad():
        q=quantities(p); m=margin(q).item(); pen=(q[2]/q[0]).item()
        print(f"st {st}: margin {m:.6f} pen {pen:.1e} S1/f0 {(q[1]/q[0]).item():.5f} s2/s1 {q[8][1].item():.4f} c11 {q[3].item():.4f} c22 {q[4].item():.4f} c12 {q[5].item():.4f} c21 {q[6].item():.4f} G12 {q[7].item():.4f}",flush=True)
