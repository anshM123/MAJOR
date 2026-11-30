"""Test candidate (C1): sum_k c_k b_k >= 0  (c_k=(1-(-2)^k)/3), i.e. f(C) >= 2 S lambda_+,
by maximising the ratio (-sum c_k b_k)/lam+ = {float(v/q["lam"]):+.4f}  violation over rank-2 slice operators (penalty)."""
import torch, numpy as np, itertools, sys
torch.set_default_dtype(torch.float64)
L='abcdefghijklmnop'
def marg(T,keep,n,coh=True):
    # T: (3,)*n+(r,) ; returns marginal on keep (+aux if coh)
    a=L[:n]+'z'; b=''.join(L[i].upper() if i in keep else L[i] for i in range(n))+('Z' if coh else 'z')
    out=''.join(L[i] for i in keep)+('z' if coh else '')+''.join(L[i].upper() for i in keep)+('Z' if coh else '')
    R=torch.einsum(a+','+b+'->'+out,T,T.conj()); m=int(round(R.numel()**0.5)); return R.reshape(m,m)
def quantities(X,Y,n):
    D=X.shape[0]; TX=X.reshape((3,)*n+(2,)); TY=Y.reshape((3,)*n+(2,))
    Qy,Ry=torch.linalg.qr(Y); W=X@Ry.conj().T
    TW=W.reshape((3,)*n+(2,)); TQ=Qy.reshape((3,)*n+(2,))
    subsets=[J for k in range(n+1) for J in itertools.combinations(range(n),k)]
    FC={}; FW={}
    for J in subsets:
        # ||Tr_J C||^2 = Tr(rho^X_{J E} rho^Y_{J E}^T) with coherent aux
        A=marg(TX,J,n,True); B=marg(TY,J,n,True)
        FC[J]=torch.real(torch.sum(A*B.T))         # Tr(A B)
        A2=marg(TW,J,n,False); B2=marg(TQ,J,n,False)
        FW[J]=torch.real(torch.sum(A2*B2.T))
    def mob(F):
        return {T:sum((-1)**(len(J)-len(T))*3.0**(-len(J))*F[J] for J in subsets if set(T)<=set(J)) for T in subsets}
    hC=mob(FC); hW=mob(FW); S=FC[()]
    a={T:hC[T]/S for T in subsets}; b={T:(2*hW[T]-hC[T])/(3*S) for T in subsets}
    lam=0.5*sum((-2.0)**len(T)*(a[T]+b[T]) for T in subsets)
    bk=[sum(b[T] for T in subsets if len(T)==k) for k in range(n+1)]
    pen=sum(FC[J] for J in subsets if len(J)>=2)/S
    S1=sum(FC[(i,)] for i in range(n))
    return dict(S=S,lam=lam,bk=bk,pen=pen,f=2*S-S1,FC=FC)
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int(sys.argv[2]); ns=int(sys.argv[3]); start=sys.argv[4] if len(sys.argv)>4 else 'rand'
    torch.manual_seed(seed); D=3**n
    for st in range(ns):
        if start=='rand':
            p=torch.randn(2,D,2,2)
        else:
            from points import spinflip_point, prodvec_point, to_XY
            C=spinflip_point(n,seed*10+st)[0] if start=='sf' else prodvec_point(n)
            X,Y=to_XY(C); p=torch.zeros(2,D,2,2); p[0,:,:,0]=torch.tensor(X.real); p[0,:,:,1]=torch.tensor(X.imag); p[1,:,:,0]=torch.tensor(Y.real); p[1,:,:,1]=torch.tensor(Y.imag)
            p=p+0.05*torch.randn_like(p)
        p.requires_grad_(True)
        for lamp in [1e1,1e3,1e5,1e7]:
            opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
            def closure():
                opt.zero_grad(); X=torch.complex(p[0,...,0],p[0,...,1]); Y=torch.complex(p[1,...,0],p[1,...,1])
                q=quantities(X,Y,n); viol=-sum((1-(-2.0)**k)/3*q['bk'][k] for k in range(1,n+1))
                loss=-viol/(q['lam']+1e-4)+lamp*q['pen']+(torch.log(q['S']))**2; loss.backward(); return loss
            try: opt.step(closure)
            except Exception as e: print('err',e); break
        with torch.no_grad():
            X=torch.complex(p[0,...,0],p[0,...,1]); Y=torch.complex(p[1,...,0],p[1,...,1]); q=quantities(X,Y,n)
            v=-sum((1-(-2.0)**k)/3*q['bk'][k] for k in range(1,n+1))
            torch.save(p.detach(),f"c2pt_{n}_{seed}_{st}_{start}.pt"); print(f"n={n} seed={seed} st={st} start={start}: ratio (-sum c_k b_k)/lam+ = {float(v/q["lam"]):+.4f}  violation = {float(v):+.3e}  pen {float(q['pen']):.1e}  f/S {float(q['f']/q['S']):.4f}  lam+ {float(q['lam']):.4f}  bk {[round(float(x),4) for x in q['bk']]}",flush=True)
