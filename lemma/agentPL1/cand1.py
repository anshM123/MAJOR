import sys; sys.path.insert(0,'.')
from bench import *
def secP1(xy):
    def f(U0,U1,V0,V1):
        g,E0,E1,GU,GV=allsec(U0,U1,V0,V1); return sq(GU[xy],GV[xy])+sq(E0[xy],E1[xy])-abs(g[xy])
    return f
def flipP1(U0,U1,V0,V1):
    g,E0,E1,GU,GV=allsec(U0,U1,V0,V1)
    return sq(GU['as'],GV['as'])+sq(E0['as']+E0['aa'],E1['as']+E1['aa'])-abs(g['as']-g['aa'])
def Q2(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1); e0=E0['A']+E0['B']+E0['AB']; e1=E1['A']+E1['B']+E1['AB']
    return D+np.sqrt(max(e0*e1,0))-abs(z['F']+z['AB'])-abs(z['AB'])
for xy in ['as','aa']: run(secP1(xy),'secP1_'+xy,starts=6)
run(flipP1,'flipP1',starts=6)
run(Q2,'Q2',starts=6)
