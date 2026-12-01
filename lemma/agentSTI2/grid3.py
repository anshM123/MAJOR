"""E_n^mode envelope witnesses on the GHZ_n region (n given), grid in (m,u)."""
import sys; sys.path.insert(0,'.')
import numpy as np, time
from multiprocessing import Pool
from envn import *
n=int(sys.argv[1]); NM=int(sys.argv[2]); MODES=sys.argv[3].split(','); NST=int(sys.argv[4])
MS=np.linspace(0.5,1,NM); US=np.linspace(0,1,NM)
def tauG(m,u): return (np.sqrt(m)-np.sqrt(1-m))**2+u*4*np.sqrt(m*(1-m))
def task(a):
    mode,i,j=a; x,D,B=ghz_point(n,MS[i],tauG(MS[i],US[j]))
    r=best_at(n,D,B,mode,x,nstart=NST,seed=100*i+j)
    Rg=quants(C_of(x,n)[0],n)['R']/mu(n)
    return mode,i,j,(Rg if r is None else min(Rg,r[1]['Rmu'])),(None if r is None else r[0])
if __name__=='__main__':
    t=time.time()
    tasks=[(mo,i,j) for mo in MODES for i in range(NM) for j in range(NM) if not (MS[i]==1 and j>0)]
    with Pool(4) as p: res=p.map(task,tasks,chunksize=1)
    out={}
    for mo in MODES: out['E_'+mo]=np.full((NM,NM),np.nan); out['X_'+mo]=np.empty((NM,NM),object)
    for mo,i,j,r,x in res: out['E_'+mo][i,j]=r; out['X_'+mo][i,j]=x
    for mo in MODES:
        out['E_'+mo][-1,1:]=out['E_'+mo][-1,0]
    np.savez('grid%d.npz'%n,MS=MS,US=US,**out)
    print('done %.0fs'%(time.time()-t))
    for mo in MODES: print(mo); print(np.round(out['E_'+mo],3))
    S_=0.4; print('GHZ line'); print(np.round([[5-6*(0.6**(n-1)+(-S_)**(n-1)*(tauG(m,u)-1))/(15*mu(n)) for u in US] for m in MS],3))
