import sys, torch, itertools; sys.path.insert(0,'.'); from plib import *
exec(open('t3.py').read().split("print('points:'")[0])
keep={}
for src,n,C in pts:
    if n==5 and any(t in src for t in ['PV_sec1_r2_s1','skew_n5_n5_0_1_51_0']):
        nr=torch.sum(torch.abs(C)**2)
        for s in (0.4,0.5):
            v=[(lambda t:(t[0]-t[1]).item())(PI_terms(C,n,s,i,j))/nr.item() for i,j in itertools.combinations(range(n),2)]
            print(f"{src} s={s} q={(q(C,n,s)/nr).item():.3e} pair (Y-X)/|C|^2 in [{min(v):.3e},{max(v):.3e}]")
        keep[src]=C
torch.save(keep,'middle_qhalf_zeros_n5.pt')
