"""Referee check: numbers quoted for the 'star' entropy pattern (Letter Eq. (3), SM Sec. S5).

Checks
  * H_c from the closed form of Thm S21 (arcsinh vs arccosh), from P_a(a^2-2)=0,
    from Eq. (3) at g=0, and from the cubic 8c^3-4c^2-6c+1 of Cor. S24.
  * hexagon identity behind Thm S22 (regular right-angled hexagon, alternate sides 2r).
  * stretch-area identity int_0^x sinh(artanh(tanh r cosh u)) du = arcsin(sinh x sinh r).
  * thresholds 5.740130407755090, 8.659019065930; slope 1/(6 log phi); g_min bounds at H=6,10,100.
  * 2/5.03, 2/H1*, 15% window; S/c = H_c/6.
  * Palesi-type sigma(H)/H -> 4/3, so bound (a) of Sec. S7.3 -> 5/9.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 40

# --- Thm S21 closed form --------------------------------------------------
ac = mp.mpf(4)/3 + mp.mpf(8)/3*mp.cos(mp.acos(mp.mpf(5)/32)/3)
print("a_c                         =", ac)
print("a_c^3-4a_c^2+4              =", ac**3 - 4*ac**2 + 4)
print("2*arcsinh(a_c/2)  [as printed in (S21)] =", 2*mp.asinh(ac/2))
print("2*arccosh(a_c/2)  [consistent with a=2cosh(H/2)] =", 2*mp.acosh(ac/2))

a, x = sp.symbols('a x')
P = x**3 - 3*x**2 - 6*a**2*x - (a**4 + 4*a**2 - 4)
print("P_a(a^2-2) factorisation:", sp.factor(sp.expand(P.subs(x, a**2 - 2))))

# --- Eq. (3) at g = 0 -----------------------------------------------------
f = lambda H, k: H - 6*k*mp.asinh(mp.tanh(H/2)/2)
Hc_eq3 = mp.findroot(lambda H: f(H, 1), 2.4)
print("H_c from Eq.(3), g=0        =", Hc_eq3)
c = sp.symbols('c')
roots = [r for r in sp.Poly(8*c**3 - 4*c**2 - 6*c + 1, c).nroots(n=35) if r.is_real and r > 1]
print("cubic root c>1 -> 6 arccosh c =", [6*mp.acosh(mp.mpf(str(r))) for r in roots])
print("S/c = H_c/6                 =", Hc_eq3/6)

# --- hexagon identity (Thm S22 equality case) ------------------------------
for r in [0.3, 0.8813735870, 1.5]:
    r = mp.mpf(r)
    d = 2*r
    coshb = (mp.cosh(d) + mp.cosh(d)**2)/mp.sinh(d)**2   # right-angled hexagon, alternate sides d,d,d
    b = mp.acosh(coshb)
    print(f"hexagon r={float(r):.4f}: b={b}  2 arcsinh(1/(2 sinh r))={2*mp.asinh(1/(2*mp.sinh(r)))}")

# --- stretch area identity --------------------------------------------------
for r, X in [(0.5, 0.3), (1.0, 0.6), (0.88, 0.4)]:
    lhs = mp.quad(lambda u: mp.sinh(mp.atanh(mp.tanh(r)*mp.cosh(u))), [0, X])
    print(f"stretch identity r={r}, x={X}: {lhs}  vs {mp.asin(mp.sinh(X)*mp.sinh(r))}")

# --- tetrahedral surface at H_c: seams 2r with sinh r = coth(H/2) ----------
H = Hc_eq3
r = mp.asinh(1/mp.tanh(H/2))
coshseam_pants = (mp.cosh(H) + mp.cosh(H/2)**2)/mp.sinh(H/2)**2  # pants (H,H,2H) seam between the H cuffs
print("seam from pants(H,H,2H) =", mp.acosh(coshseam_pants), " 2r =", 2*r)
print("cuff = 3 hexagon sides  =", 3*2*mp.asinh(1/(2*mp.sinh(r))), " H =", H)

# --- thresholds -------------------------------------------------------------
for k, quoted in [(2, '5.740130407755090'), (3, '8.659019065930')]:
    root = mp.findroot(lambda H: f(H, k), 3*k)
    print(f"Eq.(3) ratio = {k} at H = {root}  (quoted {quoted})")
phi = (1 + mp.sqrt(5))/2
print("1/(6 log phi) =", 1/(6*mp.log(phi)), " asinh(1/2)=log phi:", mp.asinh(0.5) - mp.log(phi))
for Hv in [6, 10, 100]:
    ratio = Hv/(6*mp.asinh(mp.tanh(mp.mpf(Hv)/2)/2))
    print(f"H={Hv}: ratio={ratio}, g>= {int(mp.ceil(ratio)) - 1}")
print("2*ceil(100/5.03)-1 =", 2*int(mp.ceil(100/5.03)) - 1)
print("2/5.03 =", 2/5.03, " 2/5.0380683317 =", 2/5.0380683317,
      " window =", (2/5.03)/(1/(6*mp.log(phi))) - 1)
print("2 H_c =", 2*Hc_eq3, " 3 H_c =", 3*Hc_eq3)
print("H/pi - 1 at H=10:", 10/mp.pi - 1)

# --- sigma(H): largest-root trace of P_a, sigma/H -> 4/3 -------------------
for Hv in [5, 8.27, 20, 80]:
    av = 2*mp.cosh(mp.mpf(Hv)/2)
    xs = max([mp.re(z) for z in mp.polyroots([1, -3, -6*av**2, -(av**4 + 4*av**2 - 4)], maxsteps=200, extraprec=200)])
    sig = 2*mp.acosh(xs/2)
    print(f"H={Hv}: sigma/H={sig/Hv}, bound (a) q >= {1 - sig**2/(4*Hv**2)}")
