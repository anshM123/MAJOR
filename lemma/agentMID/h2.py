# clean Hessian spectra at the 3 zeros after projecting onto the exact LU-qubit Lambda family
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
Z=torch.load('middle_qhalf_zeros_n5.pt',weights_only=False); n=5; D=3**n
sy=torch.tensor([[0,-1j],[1j,0]],dtype=CD); Sy=sy
for _ in range(n-1): Sy=torch.kron(Sy,sy)
def Cof(p): X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3]); return X@Y.conj().T
for key,C in Z.items():
    js=joint_support(C,n); Us=[j[1] for j in js]; Cr=rotate_local(C,n,Us)
    Cq,idx=qubit_block(Cr,n)
    # within-qubit frame is arbitrary; find SU(2)-compatible form: test antisym of M=Cq Sy^T; after rotation Us columns may carry phases -> fix by fitting
    M=Cq@Sy.T; A=(M-M.T)/2
    print(key[-14:],'|Sym M|/|M| before projection %.2e'%(torch.linalg.norm(M+M.T)/2/torch.linalg.norm(M)))
    U,S,Vh=torch.linalg.svd(A); A2=U[:,:2]@torch.diag(S[:2]).to(CD)@Vh[:2]
    Cq2=A2@torch.linalg.inv(Sy.T); Cn=torch.zeros(D,D,dtype=CD); Cn[idx[:,None],idx[None,:]]=Cq2; Cn=Cn/torch.linalg.norm(Cn)*2**.5
    print('  q1/2 after projection %.2e'%q(Cn,n,.5).item(), ' S_k',np.round(S_k(Cn,n),10).tolist())
    U,S,Vh=torch.linalg.svd(Cn); X=U[:,:2]*S[:2].sqrt(); Y=Vh[:2].conj().T*S[:2].sqrt()
    p0=torch.stack([X.real,X.imag,Y.real,Y.imag]).reshape(-1)
    H=torch.autograd.functional.hessian(lambda v:q(Cof(v.reshape(4,D,2)),n,.5),p0,vectorize=True)
    e=torch.linalg.eigvalsh(H)
    k=(e.abs()<1e-9).sum().item()
    print('  #zero eig %d (gauge 8 -> zero-set tangent %d); eigs around gap:'%(k,k-8),np.round(e[k-2:k+6].numpy(),6).tolist(),' min eig %.1e'%e[0])
    torch.save(Cn,'zero_clean_%s.pt'%key[-6:-3])
