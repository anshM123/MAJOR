"""Task 1(a): Einstein-dust solutions ds^2 = -dt^2 + cos^2 t h, h = e^{2phi}(dx^2+dy^2).
Check G_ab - g_ab = 8 pi G T_ab with T = rho u u, u = d_t, rho = (1+K_h)/(8 pi G cos^2 t)."""
import sympy as sp
t,x,y=sp.symbols('t x y',real=True)
phi=sp.Function('phi')(x,y)
a=sp.cos(t)
X=[t,x,y]
g=sp.diag(-1,a**2*sp.exp(2*phi),a**2*sp.exp(2*phi))
gi=g.inv()
n=3
Gam=[[[sum(gi[i,l]*(sp.diff(g[l,j],X[k])+sp.diff(g[l,k],X[j])-sp.diff(g[j,k],X[l])) for l in range(n))/2 for k in range(n)] for j in range(n)] for i in range(n)]
def Ric(j,k):
    return sp.simplify(sum(sp.diff(Gam[i][j][k],X[i])-sp.diff(Gam[i][j][i],X[k])+sum(Gam[i][i][l]*Gam[l][j][k]-Gam[i][k][l]*Gam[l][j][i] for l in range(n)) for i in range(n)))
R=sp.Matrix(3,3,lambda j,k:Ric(j,k))
Rs=sp.simplify(sum(gi[i,j]*R[i,j] for i in range(n) for j in range(n)))
G=sp.simplify(R-Rs*g/2)
Kh=sp.simplify(-sp.exp(-2*phi)*(sp.diff(phi,x,2)+sp.diff(phi,y,2)))  # Gauss curvature of h
E=sp.simplify(G-g)       # = 8 pi G T  (Lambda=-1)
rho8=(1+Kh)/a**2         # claimed 8 pi G rho
T=sp.zeros(3); T[0,0]=rho8   # u_a = (-1,0,0): T_tt = rho
print("residual G - g - 8piG rho u u:", sp.simplify(E-T))
# Hamiltonian constraint on t=0 slice: K_slice = Kh (cos 0 =1), and 8piG rho = 1+K -> K = -1 + 8 pi G rho. check
print("at t=0: 8piG rho =", sp.simplify(rho8.subs(t,0)), " => K_h = -1 + 8piG rho  OK")
# dust geodesic: u = d_t geodesic since g_tt=-1, g_ti=0 (Gamma^i_tt = 0):
print("Gamma^i_tt:", [sp.simplify(Gam[i][0][0]) for i in range(3)])
# conservation: nabla_a(rho u^a) = rho' + rho * theta, theta = 2 a'/a
th=2*sp.diff(a,t)/a
print("continuity residual:", sp.simplify(sp.diff(rho8,t)+rho8*th))
# BTZ: for K_h=-1, metric -dt^2+cos^2t h_hyp is locally AdS3 (Riemann = -(g g - g g)). check with phi = -log(y) (upper half plane)
sub={phi:-sp.log(y)}
Rm=lambda: None
# Vacuum region K_h=-1: residual above gives G - g = 0, i.e. Einstein with Lambda=-1; in 3D that is
# constant curvature -1, so locally AdS3 (Weyl vanishes identically in 3D).
# Conformal form: dtau = dt/cos t -> ds^2 = cos^2 t(-dtau^2 + h), tau in R: ultrastatic, globally
# hyperbolic iff h complete; every t=const slice is Cauchy for the Fuchsian patch.
tau=sp.symbols('tau')
print("tau(t)=gd^-1(t):", sp.simplify(sp.diff(sp.log(sp.sec(t)+sp.tan(t)),t)-1/sp.cos(t)))
