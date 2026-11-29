"""(b) exterior band mass, hexagon comparison test, q_min(H) bounds, energies (Tasks 1b,2,3,4)."""
import numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy import sinh,cosh,tanh,arcsinh as ash,arccosh as ach
Hc=2.457283307908998
# ---- Palesi sigma(H) (paper Eq.10)
def sigma(H):
    if H>60: return 4*H/3   # sigma=4H/3+O(e^{-H/3})
    a=2*np.cosh(H/2); f=lambda x: x**3-3*x**2-6*a**2*x-(a**4+4*a**2-4)
    x=brentq(f,0,10*a**2+10); return 2*np.arccosh(x/2)
print("sigma(Hc)-2Hc =",sigma(Hc)-2*Hc)
# ---- (b) exterior-side band: K=-1/s^2 (r<0) -> -1 (r>W); asymptotic BTZ horizon L_inf=2pi sqrt(f^2-f'^2)
def Linf_over_H(s,W):
    S=lambda x: 0 if x<=0 else (1 if x>=1 else x*x*(3-2*x))
    K=lambda r: -1/s**2+(1/s**2-1)*S(r/W)
    sol=solve_ivp(lambda r,y:[y[1],-K(r)*y[0]],[0,W],[1.0,0.0],rtol=1e-11,atol=1e-12)
    f,fp=sol.y[:,-1]; return np.sqrt(f*f-fp*fp)
for s in [2,5]:
    print(f"s={s}: L_inf/H for band W=0.01,0.3,1,3:",[round(Linf_over_H(s,W),5) for W in [0.01,0.3,1,3]])
# ---- hexagon test, constant curvature -k^2: z_k(a,b,d) <= z_1(a,b,d)?  (conjecture: K>=-1 => z<=z_hyp)
def z_k(a,b,d,k):
    c=(sinh(k*a/2)*sinh(k*b/2)*cosh(k*d)-cosh(k*a/2)*cosh(k*b/2))
    return 2*ach(c)/k if c>1 else np.nan
viol=0;tot=0;rng=np.random.default_rng(1)
for _ in range(20000):
    a,b=rng.uniform(0.05,12,2); k=rng.uniform(0.05,1); d=rng.uniform(0,6)
    z1=z_k(a,b,d,1); zk=z_k(a,b,d,k)
    if np.isnan(zk): continue
    tot+=1; viol+= (np.isnan(z1) or zk>z1+1e-9)
print("const-curv hexagon test: violations of z_k<=z_1:",viol,"/",tot)
# ---- q_min bounds (genus 0, n=4, J=0): q >= 1-kappa^2, kappa sinh(kappa r) = pi/H
r_rig=0.396   # rigorous universal collision radius (collars.py, returning case, all M>=2)
def q_lb_collar(H,r):
    f=lambda k: k*sinh(k*r)-np.pi/H
    return 1-brentq(f,1e-9,1.0)**2 if f(1.0)>0 else 0.0
print("\n   H   claimed: max(0,1-s^2/4H^2,1-4pi/H) | new rigorous (r*=0.396) | conditional (r=r_M) | upper 1-Hc^2/H^2 | H^2(1-q) range")
for H in [3,5,8,12,20,40,100,1000]:
    old=max(0,1-sigma(H)**2/(4*H*H),1-4*np.pi/H)
    rM=ash(1/tanh(H/2))
    new=max(old,q_lb_collar(H,r_rig)); cond=max(old,q_lb_collar(H,rM)); up=1-Hc**2/H**2
    print(f"{H:6} {old:.4f} | {new:.4f} | {cond:.4f} | {up:.5f} | [{Hc**2:.2f}, {H*H*(1-new):.1f}]")
# ---- energies in units of c (L_AdS=1, 1/(8 pi G)=c/(12 pi)); dust energy in C: (area-4pi(g+1))*c/(12pi)
print("\nScaled genus-0 star: E_dust/c=(H^2/Hc^2-1)/3 ; boundary BTZ total 4*H^2/(48pi^2)")
for H in [3,5,10,20,50]:
    Ed=(H*H/Hc**2-1)/3; Eb=4*H*H/(48*np.pi**2)
    # rigorous lower bound: area(C) >= 4H sinh(k r)/k >= 4 H r_rig  ->  E_dust >= (4 H r - 4pi)/(12 pi)
    Elb=max(0,(4*H*r_rig-4*np.pi)/(12*np.pi))
    print(f"H={H}: E_dust/c construction={Ed:.3f}, rigorous lower={Elb:.3f}, boundary BTZ energy/c={Eb:.3f}, ratio dust/BTZ={Ed/Eb:.2f}")
print("4pi^2/Hc^2 =",4*np.pi**2/Hc**2, "; handle exchange rate in capacity: 4pi/(8piG) = 1/(2G) = c/3")
# genus-g covers of scaled star: E_dust(g)/c <= ((H/Hc)^2/(g+1) - (g+1))/3
H=20; print("H=20 cover family E_dust/c vs g:",[round(max(0,((H/Hc)**2/(g+1)-(g+1))/3),2) for g in range(0,9)])
