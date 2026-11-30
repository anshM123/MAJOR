# Hessian of q_{1/2} (full form) on the rank-2 manifold at the three n=5 zeros; kernel decomposition
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
Z=torch.load('middle_qhalf_zeros_n5.pt',weights_only=False); n=5; D=3**n; s=0.5
def Cof(p): X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3]); return X@Y.conj().T
def f(pflat): p=pflat.reshape(4,D,2); return q(Cof(p),n,s)
res={}
for key,C in Z.items():
    t0=time.time()
    js=joint_support(C,n); Us=[j[1] for j in js]; Cr=rotate_local(C,n,Us)
    # zero leak
    Cq,idx=qubit_block(Cr,n); Cr2=torch.zeros_like(Cr); Cr2[idx[:,None],idx[None,:]]=Cq; Cr=Cr2
    Cr=Cr/torch.linalg.norm(Cr)*2**.5
    U,S,Vh=torch.linalg.svd(Cr); X=U[:,:2]*S[:2].sqrt(); Y=Vh[:2].conj().T*S[:2].sqrt()
    p0=torch.stack([X.real,X.imag,Y.real,Y.imag]).reshape(-1)
    print(key[-14:],'q at rotated, deleaked:',f(p0).item(),'Sk',np.round(S_k(Cr,n),12).tolist())
    H=torch.autograd.functional.hessian(f,p0,vectorize=True)
    e,V=torch.linalg.eigh(H); print(' eig min %.2e  #|e|<1e-8: %d  smallest positive %.4f  (%.0fs)'%(e[0],(e.abs()<1e-8).sum(),e[e>1e-8][0],time.time()-t0))
    K=V[:,e.abs()<1e-8]
    # map kernel to C-space
    def dC(v):
        p=v.reshape(4,D,2); Xd=torch.complex(p[0],p[1]); Yd=torch.complex(p[2],p[3]); return Xd@Y.conj().T+X@Yd.conj().T
    KC=torch.stack([torch.view_as_real(dC(K[:,j])).reshape(-1) for j in range(K.shape[1])],1)
    rk=lambda A: int((torch.linalg.svdvals(A)>1e-7*torch.linalg.svdvals(A)[0]).sum())
    kdim=rk(KC)
    # LU tangent + scaling
    gens=[]
    basis=[]
    for a in range(3):
        for b in range(3):
            E=torch.zeros(3,3,dtype=CD); 
            if a==b: E[a,a]=1j
            elif a<b: E[a,b]=1;E[b,a]=-1
            else: E[a,b]=1j;E[b,a]=1j
            basis.append(E)
    for i in range(n):
        for G in basis:
            Gf=torch.ones(1,1,dtype=CD)
            for j in range(n): Gf=torch.kron(Gf, G if j==i else torch.eye(3,dtype=CD))
            gens.append(Gf@Cr-Cr@Gf)
    gens.append(Cr)
    LU=torch.stack([torch.view_as_real(g).reshape(-1) for g in gens],1); ludim=rk(LU)
    # qubit-sector kernel: kernel vectors supported on qubit words (both X and Y)
    qmask=torch.zeros(D,dtype=torch.bool); qmask[idx]=True
    Pq=torch.zeros(4,D,2); Pq[:,qmask,:]=1; Pq=Pq.reshape(-1).bool()
    Hq=H[Pq][:,Pq]; eq,Vq=torch.linalg.eigh(Hq); Kq=Vq[:,eq.abs()<1e-8]
    Kqf=torch.zeros(H.shape[0],Kq.shape[1]); Kqf[Pq]=Kq
    KqC=torch.stack([torch.view_as_real(dC(Kqf[:,j])).reshape(-1) for j in range(Kqf.shape[1])],1); qdim=rk(KqC)
    # leak-sector kernel
    Hl=H[~Pq][:,~Pq]; el,Vl=torch.linalg.eigh(Hl); nl=(el.abs()<1e-8).sum().item()
    span=rk(torch.cat([LU,KqC],1)); tot=rk(torch.cat([LU,KqC,KC],1))
    print(' C-space dims: kerH=%d  LU+scale=%d  qubit-sector kernel=%d  span(LU,qubitker)=%d  span(all)=%d  leak-block zero modes=%d  min leak-block eig %.4f'%(kdim,ludim,qdim,span,tot,nl,el[el>1e-8][0]))
    res[key]=dict(kdim=kdim,ludim=ludim,qdim=qdim,span=span,tot=tot,emin=e[0].item())
    torch.save(dict(Cr=Cr,X=X,Y=Y,KC=KC,e=e),'h1_%s.pt'%key[-6:-3])
