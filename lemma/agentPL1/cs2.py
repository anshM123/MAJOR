import sys; sys.path.insert(0,'.')
from bench import *; from conc import *
def chk(U0,U1):
    o=cq(U0,U1); return o['GA']-DAsq(U0,U1), o['GB']-DBsq(U0,U1), o['GA']+o['GB']-gram(U0,U1), o['lA'][0]*o['lA'][1]-o['lB'][0]*o['lB'][1]
rng=np.random.default_rng(3)
for _ in range(3): print('norm checks',np.round(chk(rnd(2,rng),rnd(2,rng)),10))
def P1sharp(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1); a=cq(U0,U1); b=cq(V0,V1)
    return a['cA']*b['cA']+r(E0,E1,'A')-abs(z['A'])
def CS2(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1); a=cq(U0,U1); b=cq(V0,V1)
    tU=a['GA']+a['GB']-a['cA']**2-a['cB']**2; tV=b['GA']+b['GB']-b['cA']**2-b['cB']**2
    e0=E0['A']+E0['B']+E0['AB']; e1=E1['A']+E1['B']+E1['AB']
    return a['cA']*b['cA']+a['cB']*b['cB']+np.sqrt(max(tU*tV,0))+np.sqrt(max(e0*e1,0))-abs(z['A'])-abs(z['B'])-abs(z['AB'])
def CS2sep(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1); a=cq(U0,U1); b=cq(V0,V1)
    tU=a['GA']+a['GB']-a['cA']**2-a['cB']**2; tV=b['GA']+b['GB']-b['cA']**2-b['cB']**2
    return a['cA']*b['cA']+a['cB']*b['cB']+np.sqrt(max(tU*tV,0))+r(E0,E1,'A')+r(E0,E1,'B')+r(E0,E1,'AB')-abs(z['A'])-abs(z['B'])-abs(z['AB'])
run(P1sharp,'P1sharp',ds=(2,),starts=6)
run(CS2,'CS2',ds=(2,),starts=10)
run(CS2sep,'CS2sep',ds=(2,),starts=10)
