import sys; sys.path.insert(0,'.')
from extra import *
rng=np.random.default_rng(5)
for n in [2,3]:
    Y,Z=Mn_point(n,g=0,rng=rng)
    print('Mn',n,'gsci per site/mu', [round(gsci_min(Y,Z,n,i,starts=4)/mu(n-1),5) for i in range(n)], 'dmin', dsci_min(Y,Z,n,starts=3), 'D_n', Dk(Y,Z,n)[0].item())
C=torch.tensor(np.load('/home/user/anshm123/werner-npt-research/contraction-notes/data/sci_counterexample_n3.npy'))
Y,Z=rank2_factors(C); n=3
Rn=R(C,3).item()
g=[gsci_min(Y,Z,3,i,starts=8) for i in range(3)]
print('repoCE R3/mu3',Rn/mu(3),' gsci/mu2',np.round(np.array(g)/mu(2),4),' GSCI ratio',Rn/(0.6*min(g)))
Dn,f2=Dk(Y,Z,3); dm=dsci_min(Y,Z,3,starts=6)
print('repoCE D3/|C|^2',(Dn/f2).item(),' min contr D2/|X|^2',dm,' DSCI ratio',(Dn/f2).item()/(0.6*dm))
