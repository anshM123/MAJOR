import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
exec(open('ex6.py').read().split("np.set_printoptions")[0].split("rng=np.random.default_rng(8)")[1])
rng=np.random.default_rng(8)
np.set_printoptions(precision=4,suppress=True)
x=np.load('adv_dist_sum_1.npy')
def frm(p):
    Z=(p[:16]+1j*p[16:32]).reshape(8,2); Q,_=np.linalg.qr(Z); return [Q[:,0],Q[:,1]]
U=frm(x[:32]); V=frm(x[32:64]); f=feats(U,U); fv=feats(V,V); fuv=feats(U,V)
print('exc UV %.4f UU %.4f VV %.4f'%(fuv['exc'],f['exc'],fv['exc']), 't_U',f['t'],'t_V',fv['t'],'h',f['hU'],fv['hU'])
print('R_sum %.4f'%(((fuv['DU']-fuv['DV'])**2).sum()-3*(fuv['XU']-fuv['XV'])**2))
for j in range(3):
    P=pieces(U,V,j); print(j,{k:np.round(v,4) for k,v in P.items()})
