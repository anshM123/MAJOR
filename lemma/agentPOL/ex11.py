import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(1)
x=np.load('adv_dist_sum_1.npy')
def frm(p):
    Z=(p[:16]+1j*p[16:32]).reshape(8,2); Q,_=np.linalg.qr(Z); return [Q[:,0],Q[:,1]]
U=frm(x[:32]); V=frm(x[32:64]); pu=frame_psi(U); pv=frame_psi(V)
np.set_printoptions(precision=5,suppress=True)
for nm,(a,b) in {'UU':(pu,pu),'VV':(pv,pv),'UV':(pu,pv)}.items():
    g=np.array([ginf(rho_jL(a,j),rho_jL(b,j),rng,nst=10)[0] for j in range(3)])
    DU,XU,_=comps(a); DV,XV,_=comps(b)
    print(nm,'g(inf)',g,' exc %.5f'%(g.sum()+2*DU@DV-6*XU*XV))
# Schmidt structure of U, V frames
for nm,W in [('U',U),('V',V)]:
    for j in range(3):
        print(nm,j,'lam',np.round(wootters_lams(rho_jL(frame_psi(W),j)),4))
