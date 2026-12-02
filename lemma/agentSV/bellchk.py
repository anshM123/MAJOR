import numpy as np, sys
sys.argv=['x','2','0','0']
exec(open('ah.py').read().split("def unpack")[0])
phi=np.zeros(9);phi[0]=phi[4]=1/np.sqrt(2); psi=np.zeros(9);psi[1]=psi[3]=1/np.sqrt(2)
zs,e0,e1,DU,DV=quantities(phi,psi,psi,phi)
print('e0,e1=',e0,e1,' DU,DV=',DU,DV,' z_S=',np.round(zs,6),' sum|z|=',sum(abs(z) for z in zs),' AH slack=',t*DU*DV+np.sqrt(e0*e1)-sum(abs(z) for z in zs))
