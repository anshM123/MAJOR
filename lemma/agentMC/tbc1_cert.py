"""TBC_1(1) on no-click residuals of random alpha-fractions: maximise mu with (-sig)^k - mu - sum lam_a a^k h(k) >= 0, all k<=400."""
import numpy as np
from scipy.optimize import linprog
sig=0.2; K=400
h=lambda k:(-sig)**k+(sig**2 if k>=2 else 0)
al=np.linspace(0.005,1,200)
cols=[np.array([a**k*h(k) for k in range(K+1)]) for a in al]
A=np.column_stack([np.ones(K+1)]+cols); c=np.array([(-sig)**k for k in range(K+1)])
res=linprog(np.r_[-1,np.zeros(len(cols))],A_ub=A,b_ub=c,bounds=[(None,None)]+[(0,None)]*len(cols),method='highs')
lam=res.x[1:]; mu=res.x[0]
print("mu =",mu); print("support:",[(round(al[i],3),round(lam[i],4)) for i in range(len(al)) if lam[i]>1e-9])
slack=c-A@res.x; print("min slack over k<=400:",slack.min())
