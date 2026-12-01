import sys; sys.path.insert(0,'.')
from remlib import *
np.set_printoptions(precision=4, suppress=True)
def info(f,n):
    C=torch.tensor(np.load(f)); C=C/C.abs().pow(2).sum().sqrt()
    Y,Z=rank2_factors(C)
    out=[]
    for i in range(n):
        T=Y.T.reshape(2,*([3]*n)).movedim(i+1,1).reshape(2,3,-1); rY=torch.einsum('kap,kbp->ab',T,T.conj())
        T=Z.T.reshape(2,*([3]*n)).movedim(i+1,1).reshape(2,3,-1); rZ=torch.einsum('kap,kbp->ab',T,T.conj())
        out.append((np.linalg.eigvalsh(rY.numpy()).round(4), np.linalg.eigvalsh(rZ.numpy()).round(4)))
    herm=(C-C.conj().T).abs().pow(2).sum().sqrt().item(); ev=np.linalg.eigvals(C.numpy()); ev=ev[np.argsort(-abs(ev))][:2]
    # principal angles between ran and corange
    U,_,_=torch.linalg.svd(Y,full_matrices=False); V,_,_=torch.linalg.svd(Z,full_matrices=False)
    ang=torch.linalg.svdvals(U.conj().T@V).numpy()
    print(f, 'R/mu',(R(C,n).item()/mu(n)), 'herm-defect',round(herm,4),'eig',ev.round(4),'cos ran/coran',ang.round(4))
    for i,(a,b) in enumerate(out): print('  site',i,'ran marg',a,'coran marg',b)
    print('  egs',[round(x.item(),4) for x in egs_ratios(C,n)],'nc',[round(x.real.item(),4) for x in noclick_ratios(C,n)],
          'q(T_i)/|C|^2',[round(q(ptrace(C,n,i),n-1).real.item(),4) for i in range(n)])
for f,n in [('worst_egs_n2_s2.npy',2),('worst_egs_n3_s2.npy',3),('worst_nc_n2_s2.npy',2),('worst_nc_n3_s2.npy',3)]:
    info(f,n)
