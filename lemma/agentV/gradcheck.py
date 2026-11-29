import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from t3_minmax import *
rng=np.random.default_rng(3); k=2; N=9
C=rand_rank2(N,rng)
x=rng.standard_normal(12)
f0,g,_=inner_obj(x,C,1,k)
h=1e-6; gn=np.array([(inner_obj(x+h*e,C,1,k)[0]-inner_obj(x-h*e,C,1,k)[0])/(2*h) for e in np.eye(12)])
print('inner grad err',np.abs(g-gn).max(), np.abs(g).max())
mm=MinMax(k,rng)
def Cof(y):
    U,V=unpackUV(y,N); return U@V.conj().T
def dCof(y,HR):
    U,V=unpackUV(y,N); gU=2*HR@V; gV=2*HR.conj().T@U
    g=np.concatenate([gU.ravel(),gV.ravel()]); return np.concatenate([g.real,g.imag])
y=rng.standard_normal(8*N)
R,g=RandGrad(y,mm,Cof,dCof)
# finite diff along random direction with fixed inner optimum (Danskin): compare
dvec=rng.standard_normal(8*N); h=1e-5
Rp=RandGrad(y+h*dvec,mm,Cof,dCof)[0]; Rm=RandGrad(y-h*dvec,mm,Cof,dCof)[0]
print('outer dir deriv', (Rp-Rm)/(2*h), g@dvec)
