"""Envelope E2^mode on the GHZ2 contraction region, grid in (m,u):
m = max(|a|^2,|b|^2)/w in [1/2,1];  tau_G = (sqrt m - sqrt(1-m))^2 + u*4 sqrt(m(1-m)).
Pass 2 (if argv[1]=='2') re-seeds every point with the neighbours' witnesses."""
import sys; sys.path.insert(0,'.')
import numpy as np, time, os
from multiprocessing import Pool
from env3 import *
MS=np.linspace(0.5,1,11); US=np.linspace(0,1,11)
MODES=['eq','mean','max','min']
def tauG(m,u): return (np.sqrt(m)-np.sqrt(1-m))**2+u*4*np.sqrt(m*(1-m))

def task(args):
    mode,i,j,seeds=args
    m,u=MS[i],US[j]; x,D,B=ghz_point(m,tauG(m,u))
    best=best_at(D,B,mode,x,nstart=5,seed=100*i+j)
    for sx in seeds:
        try: xx=solve(D,B,mode,sx,seed=7)
        except Exception: continue
        ok,rep=verify(xx,D,B,mode)
        if ok and (best is None or rep['R']<best[1]['R']): best=(xx,rep)
    if best is None: return (mode,i,j,None,None)
    return (mode,i,j,best[1]['Rmu'],best[0])

if __name__=='__main__':
    pas=sys.argv[1] if len(sys.argv)>1 else '1'
    prev=np.load('grid2_pass1.npz',allow_pickle=True) if pas=='2' else None
    tasks=[]
    for mode in MODES:
        for i in range(len(MS)):
            for j in range(len(US)):
                if MS[i]==1 and j>0: continue
                seeds=[]
                if prev is not None:
                    X=prev['X_'+mode]
                    for di,dj in [(-1,0),(1,0),(0,-1),(0,1),(-1,-1),(1,1)]:
                        ii,jj=i+di,j+dj
                        if 0<=ii<len(MS) and 0<=jj<len(US) and X[ii,jj] is not None: seeds.append(X[ii,jj])
                tasks.append((mode,i,j,seeds))
    t=time.time()
    with Pool(4) as p: res=p.map(task,tasks,chunksize=1)
    out={}
    for mode in MODES:
        E=np.full((len(MS),len(US)),np.nan); X=np.empty((len(MS),len(US)),object)
        if prev is not None: E=prev['E_'+mode].copy(); X=prev['X_'+mode].copy()
        out['E_'+mode]=E; out['X_'+mode]=X
    for mode,i,j,r,x in res:
        if r is not None and not (r>=out['E_'+mode][i,j]):
            out['E_'+mode][i,j]=r; out['X_'+mode][i,j]=x
    for mode in MODES:
        E=out['E_'+mode]
        for j in range(1,len(US)): E[-1,j]=E[-1,0]; out['X_'+mode][-1,j]=out['X_'+mode][-1,0]
    np.savez('grid2_pass%s.npz'%pas,MS=MS,US=US,**out)
    print('done %.0fs'%(time.time()-t))
    for mode in MODES:
        print(mode); print(np.round(out['E_'+mode],3))
    print('GHZ line 5-6beta:'); print(np.round(np.array([[ (1-2*S*(1-S*tauG(m,u))-S*S*tauG(m,u))/MU2 for u in US] for m in MS]),3))
