import sys, torch; sys.path.insert(0,'.'); from plib import *
torch.set_num_threads(3)
n=6; N=3**n; s=0.4; best=None
for sd in range(2):
    g=torch.Generator().manual_seed(sd); p=torch.randn(4,N,2,generator=g).requires_grad_()
    o=torch.optim.LBFGS([p],lr=1,max_iter=400,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        o.zero_grad(); C=lowrank(p,N); v=q(C,n,s)/torch.sum(torch.abs(C)**2); v.backward(); return v
    o.step(cl); C=lowrank(p.detach(),N); v=(q(C,n,s)/torch.sum(torch.abs(C)**2)).item(); print(sd,v,flush=True)
    if best is None or v<best[0]: best=(v,C)
torch.save({'q':best[1]},'t1_n6_s0.4.pt'); print('formula',0.2*0.6**5)
