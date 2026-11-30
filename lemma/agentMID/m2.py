# refine product-vector test (more ALS iterations) for points with pd<1e-2; final classification
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
pts=load_points(); R=torch.load('m1_rows.pt',weights_only=False)
out=[]
for r in R:
    src,n,C=pts[r['k']]; X,Y,s=frames(C)
    pdx,pdy=r['pdx'],r['pdy']
    if pdx<1e-2: pdx=prod_dist2([X[:,0],X[:,1]],n,starts=4,iters=3000,seed=1)
    if pdy<1e-2: pdy=prod_dist2([Y[:,0],Y[:,1]],n,starts=4,iters=3000,seed=1)
    r['pdx2'],r['pdy2']=pdx,pdy
    d2=r['leak']+r['sfd']**2*(1-r['leak'])
    pv=min(pdx,pdy)
    if r['lam3']<1e-6 and r['sfd']<1e-5: c='A: LU-qubit spin-flip zero'
    elif r['lam3']<1e-6: c='B: LU-qubit supported plane (proved class), q>0'
    elif pv<1e-7: c='C: product vector in ran C or ran C* (proved class)'
    elif r['q5']<0.05: c='D: near LU-qubit SF zero'
    else: c='E: other'
    r['cls']=c; r['d2']=d2; out.append(r)
    print('%3d %-44s n=%d %s q1/2=%.2e q2/5=%.4f pd=(%.1e,%.1e) d2=%.1e q/d2=%.3f'%(r['k'],src[:44],n,c[:2],r['q5'],r['q4'],pdx,pdy,d2,r['q5']/max(d2,1e-30)),flush=True)
torch.save(out,'m2_rows.pt')
import collections
print(collections.Counter(r['cls'] for r in out))
for c in sorted(set(r['cls'] for r in out)):
    L=[r for r in out if r['cls']==c]; print(c,len(L),'q1/2 in [%.2e,%.2e]'%(min(r['q5'] for r in L),max(r['q5'] for r in L)),'q2/5 min %.4f'%min(r['q4'] for r in L))
