# user's examples: n=4 counterexample to 2t<=S_B and the n=8 fully thick version; compute all quantities
import torch, itertools, sys
from math import comb
torch.set_default_dtype(torch.float64); CD=torch.complex128
def word(n,levels):  # levels: list of 3-vectors per site -> product vector
    v=torch.ones(1,dtype=CD)
    for l in levels: v=torch.kron(v,torch.tensor(l,dtype=CD))
    return v
def e(n,i,one,zero): return word(n,[one if s==i else zero for s in range(n)])
def mcross(a,b,J,n):
    # Tr_{J^c}(a b^dag) as matrix on J
    A=a.reshape((3,)*n); B=b.reshape((3,)*n); Jc=[s for s in range(n) if s not in J]
    L='abcdefghijklmnop'; U='ABCDEFGHIJKLMNOP'
    ia=''.join(L[s] for s in range(n)); ib=''.join(L[s] if s in Jc else U[s] for s in range(n))
    out=''.join(L[s] for s in J)+''.join(U[s] for s in J)
    M=torch.einsum(ia+','+ib+'->'+out,A,B.conj()); m=3**len(J); return M.reshape(m,m)
def ip(x,y,xp,yp,J,n):  # <Tr_J x y^dag, Tr_J xp yp^dag> = Tr[ Tr_{J^c}(xp x^dag) Tr_{J^c}(y yp^dag) ]
    return torch.trace(mcross(xp,x,J,n)@mcross(y,yp,J,n))
def analyse(xs,ys,ss,n,name):
    allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
    # Gram of dyads per J
    dy=[(k,l) for k in range(2) for l in range(2)]
    W={J:torch.tensor([[ip(xs[k],ys[l],xs[kp],ys[lp],J,n) for (kp,lp) in dy] for (k,l) in dy],dtype=CD) for J in allJ}
    # orthonormality check
    S=sum(s**2 for s in ss)
    c=torch.tensor([ss[0],0,0,ss[1]],dtype=CD)  # C = sum s_k x_k y_k^dag
    eE=torch.tensor([ss[0],0,0,-ss[1]],dtype=CD)
    nrm=lambda v,J:(v.conj()@W[J]@v).real.item()
    Sk=lambda v,k:sum(nrm(v,J) for J in allJ if len(J)==k)
    print(name,'||C||^2',nrm(c,()),'S2(C)',Sk(c,2),'S1(C)/S',Sk(c,1)/S)
    t=ss[0]**2*sum((-1)**len(J)*W[J][0,0].real.item() for J in allJ if len(J)>=2)
    B=[sum((-1)**len(J)*W[J][i,i].real.item() for J in allJ) for i in (0,3)]
    SB=ss[0]**2*B[0]+ss[1]**2*B[1]; Delta=Sk(eE,1)
    print('  4t=%.6f 2S_B=%.6f Delta=%.6f  (A) slack 2S_B+Delta-4t=%.6f  integrated target sum_i int q + 2S_B = %.6f  (=2S-S1 = %.6f)'%(4*t,2*SB,Delta,2*SB+Delta-4*t,Delta-4*t+2*SB,2*S-Sk(c,1)))
    # click sectors of E
    SE=[Sk(eE,k) for k in range(n+1)]
    H=[sum((-1)**(j-k)*comb(j,k)*SE[j]/3**j for j in range(k,n+1)) for k in range(n+1)]
    print('  E sectors H_k:',[round(h,6) for h in H],' TF: H2 <= H1 + (2/3)S_B ?', H[2] <= H[1]+2*SB/3+1e-12, ' TF slack', H[1]+2*SB/3-H[2])
    G=sum((-1)**len(J)*W[J] for J in allJ)+W[()]
    print('  corner form G eigenvalues (orthonormal basis assumed):',torch.linalg.eigvalsh(G).tolist())
if __name__=='__main__':
    r2=2**-0.5
    n=4; zero=[1,0,0]; one=[0,1,0]
    E_=[e(n,i,one,zero) for i in range(n)]; Hh=[e(n,i,zero,one) for i in range(n)]
    z=(E_[0]+E_[1])*r2; a=(E_[2]+E_[3])*r2; b=(Hh[2]+Hh[3])*r2; v=-(Hh[0]+Hh[1])*r2
    analyse([z,a],[b,v],[1.,1.],n,'n=4 exact')
    if len(sys.argv)>1:
        n=int(sys.argv[1]); al=3**0.5/2; be=0.5
        u=[1/n**0.5]*n; w=[(-1)**i/n**0.5 for i in range(1,n+1)]
        def fam(sign_choice):
            pass
        # fully thick version: e_i^pm = 0..(al 1 +- be 2)..0, h_i^pm = 1..(al 0 +- be 2)..1 ; guess: z uses e^+, a uses e^-? (see note)
        for sz,sa in [(1,-1),(1,1)]:
            ep=lambda i,sg: e(n,i,[0,al,sg*be],zero); hp=lambda i,sg: e(n,i,[al,0,sg*be],one)
            z=sum(u[i]*ep(i,sz) for i in range(n)); a=sum(w[i]*ep(i,sa) for i in range(n))
            b=sum(w[i]*hp(i,sz) for i in range(n)); v=-sum(u[i]*hp(i,sa) for i in range(n))
            nz=[float(torch.linalg.norm(q)) for q in (z,a,b,v)]
            print('norms',nz,'<z,a>',abs(torch.vdot(z,a)).item(),'<b,v>',abs(torch.vdot(b,v)).item())
            analyse([z/nz[0],a/nz[1]],[b/nz[2],v/nz[3]],[1.,1.],n,'thick n=%d signs %s'%(n,(sz,sa)))
