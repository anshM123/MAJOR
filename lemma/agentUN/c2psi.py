# Choi-type operators: Theta = Gamma^{T2} = (1/s) (x)(I - s dOm) - (1/s-1) I   [Choi of G, G(X)=Tr_1[(X(x)I)Gamma]]
#                      Cpsi  = (1/s) (x)(dOm - s I) - (1/s-1) (x) dOm          [Choi of Psi]
# r-compression norm: max over r-dim S1, S2 of ||P (Op) P||, P = P_S1 (x) P_S2 (input sites | output sites)
import torch, sys
torch.set_default_dtype(torch.float64)
C=torch.complex128
def build(n,d,s,which):
    I=torch.eye(d*d,dtype=C); Om=torch.zeros(d*d,dtype=C)
    for i in range(d): Om[i*d+i]=1
    O=torch.outer(Om,Om)
    a,b = (I-s*O, I) if which=='theta' else (O-s*I, O)
    A=a; B=b
    for k in range(1,n): A=torch.kron(A,a); B=torch.kron(B,b)
    T=(A-(1-s)*B)/s
    perm=[2*i for i in range(n)]+[2*i+1 for i in range(n)]
    return T.reshape((d,)*(4*n)).permute(perm+[2*n+p for p in perm]).reshape(d**(2*n),d**(2*n))
def run(Op,D,r,starts=4,seed=0):
    torch.manual_seed(seed); best=0
    for st in range(starts):
        P=torch.randn(4,D,r).requires_grad_(True)
        opt=torch.optim.LBFGS([P],max_iter=1000,line_search_fn='strong_wolfe',tolerance_grad=1e-11,tolerance_change=1e-14)
        def comp():
            V1,_=torch.linalg.qr(torch.complex(P[0],P[1])); V2,_=torch.linalg.qr(torch.complex(P[2],P[3]))
            V=torch.kron(V1,V2); M=V.conj().T@Op@V; return torch.linalg.eigvalsh((M+M.conj().T)/2)
        def cl():
            opt.zero_grad(); e=comp(); l=-torch.maximum(e[-1],-e[0]); l.backward(); return l
        opt.step(cl)
        with torch.no_grad(): e=comp(); best=max(best,max(e[-1].item(),-e[0].item()))
    return best
if __name__=='__main__':
    n,d=int(sys.argv[1]),int(sys.argv[2]); s=float(eval(sys.argv[3])); which=sys.argv[4]
    Op=build(n,d,s,which); print('full norm',torch.linalg.eigvalsh(Op)[[0,-1]].numpy().round(4))
    for r in [int(t) for t in sys.argv[5].split(',')]:
        print('n',n,'d',d,'s',round(s,4),which,'r',r,'max',run(Op,d**n,r,starts=int(sys.argv[6]) if len(sys.argv)>6 else 4),flush=True)
