"""k=2: support function of the law region conv(L_2) in direction f=(0,cos th, sin th); find normal cone at p*."""
import numpy as np
from rlib import *
k=2; L=Law(k); ps=law_star(k)
for th in np.linspace(-np.pi/2, np.pi, 37):
    f=np.array([0,np.cos(th),np.sin(th)])
    h,C=L.maximise(L.wdiag_from_f(f),starts=8,seed=1,init=[extremal(k)])
    print(f"th={th/np.pi:+.3f}pi f=({f[1]:+.3f},{f[2]:+.3f}) h={h:.6f} f.p*={f@ps:.6f} gap={h-f@ps:.2e} law={np.round(L.law(C),4)}")
