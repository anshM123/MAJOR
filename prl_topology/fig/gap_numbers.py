import numpy as np
from scipy.optimize import brentq
def sigma(H):
    a = 2*np.cosh(H/2)
    r = np.roots([1,-3,-6*a*a,-(a**4+4*a*a-4)])
    x = max(z.real for z in r if abs(z.imag)<1e-9)
    return 2*np.arccosh(x/2)
Hc = brentq(lambda H: sigma(H)-2*H, 1, 4)
f = lambda H: H/(6*np.arcsinh(0.5*np.tanh(H/2)))
print("Hc", Hc, "hexagon ratio at Hc", f(Hc))
print("g1 excl", brentq(lambda H: f(H)-2, 3, 8), "g2 excl", brentq(lambda H: f(H)-3, 5, 12))
print("slope", 1/(6*np.log((1+5**.5)/2)), 1/Hc, 2/5.03)
for H in [4,6,7,10,20,100]:
    lo = max(0,int(np.ceil(f(H)-1e-12))-1); up=min(int(np.ceil(H/Hc))-1, 2*int(np.ceil(H/5.03))-1)
    print(H, lo, up)
