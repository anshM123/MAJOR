import sys; sys.path.insert(0,'.')
from bench import *
for d in [2,3]:
    for k,v in families(d).items():
        z,E0,E1,D,DA,DB=allq(*v); sA,sB=P1slacks(*v)
        print(d,k,'pl1 %.3f II %.3f'%(slack_pl1(*v),slack_II(*v)),'P1slk %.3f %.3f'%(sA,sB),'z',np.round([z['A'],z['B'],z['AB']],3))
