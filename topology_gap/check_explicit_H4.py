"""Direct check of the explicit H=4, p=3 wormhole: left = X_H (pants (4,4,1) glued balanced along alpha),
right = (f_p^{-1})^* X_H.  Enumerate all simple closed curves with left trace below a cutoff via the
Farey tree, compute paired lengths L = (l_L + l_R)/2 and report the cheapest internal cut.
Both marking conventions (l_R(g) = l_L(M^{-1} g) or l_L(M g)) are tested.  Run: python3 check_explicit_H4.py"""
import math

H, a_alpha, p = 4.0, 1.0, 3
acuff = 2*math.cosh(H/2); A = acuff**2; lam = 2*A; q = A*A + 4*A - 4
x = 2*math.cosh(a_alpha/2)
C = x*x + lam*x + q
y = (2*lam + math.sqrt(4*lam*lam + 4*(x-2)*C))/(2*(x-2))
TMAX = 2*math.cosh(30)          # all curves with length < 60
def norm(s):
    r, t = s
    if r < 0 or (r == 0 and t < 0):
        r, t = -r, -t
    return (r, t)
par = lambda s: (s[0] % 2, s[1] % 2)
trace = {norm((1, 0)): x, norm((0, 1)): y, norm((1, 1)): y}
stack = [[((1, 0), x), ((0, 1), y), ((1, 1), y)]]
while stack:
    tr = stack.pop()
    for i in range(3):
        (s1, t1), (s2, t2) = [tr[j] for j in range(3) if j != i]
        si, ti = tr[i]
        tn = t1*t2 - lam - ti
        cand = [(s1[0]+s2[0], s1[1]+s2[1]), (s1[0]-s2[0], s1[1]-s2[1])]
        sn = cand[0] if norm(cand[0]) != norm(si) else cand[1]
        if tn <= ti or tn > TMAX or norm(sn) in trace:
            continue
        trace[norm(sn)] = tn
        new = list(tr); new[i] = (sn, tn)
        stack.append(new)
length = {s: 2*math.acosh(t/2) for s, t in trace.items()}
print("curves enumerated:", len(length), " left systole:", min(length.values()))
M = ((p, p-1), (p*p+1, p*p+1-p))
Minv = ((M[1][1], -M[0][1]), (-M[1][0], M[0][0]))
app = lambda Mx, s: (Mx[0][0]*s[0] + Mx[0][1]*s[1], Mx[1][0]*s[0] + Mx[1][1]*s[1])
w = math.asinh(1/math.sinh(0.5))
for name, Mx in [("l_R(g)=l_L(M^-1 g)", Minv), ("l_R(g)=l_L(M g)", M)]:
    best = []
    for s, lL in length.items():
        sR = norm(app(Mx, s))
        lR = length.get(sR, 60.0)   # lower bound if not enumerated
        best.append(((lL + lR)/2, s, lL, lR, sR in length))
    best.sort()
    print(name, "cheapest internal paired lengths:")
    for b in best[:4]:
        print("   L=%.4f slope=%s lL=%.4f lR=%.4f exact=%s" % b)
    print("   collar bound 2w(p+1) =", 2*w*(p+1), "; peripheral pair cost 2H =", 2*H)
