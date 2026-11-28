"""Check Lemma 13 (balanced seed with prescribed HRT separator) by Farey-tree enumeration,
and Theorem 14's intersection identity (82). Run: python3 check_lemma13.py"""
import math, random

def farey_min_by_parity(lam, trip, depth=12):
    """trip: list of (slope, trace) Farey triple; lam: dict parity->lambda.
    Returns dict parity -> sorted list of smallest traces found (excluding nothing)."""
    par = lambda s: (s[0] % 2, s[1] % 2)
    found = {}
    for s, t in trip:
        found.setdefault(par(s), []).append((t, s))
    stack = [(trip, 0, None)]
    while stack:
        tr, d, last = stack.pop()
        if d >= depth:
            continue
        for i in range(3):
            if i == last:
                continue
            others = [tr[j] for j in range(3) if j != i]
            (s1, t1), (s2, t2) = others
            si, ti = tr[i]
            tn = t1*t2 - lam[par(si)] - ti
            cand = [(s1[0]+s2[0], s1[1]+s2[1]), (s1[0]-s2[0], s1[1]-s2[1])]
            sn = cand[0] if cand[0] not in (si, (-si[0], -si[1])) else cand[1]
            found.setdefault(par(sn), []).append((tn, sn))
            new = list(tr); new[i] = (sn, tn)
            if tn < 1e9:
                stack.append((new, d+1, i))
    return {k: sorted(v)[:3] for k, v in found.items()}

bad = 0
for H in [0.5, 1, 2, 3, 4, 6]:
    acuff = 2*math.cosh(H/2); A = acuff**2; lam = 2*A; q = A*A + 4*A - 4
    for a in [0.3*H, H, 1.5*H, 1.9*H, 2*H]:
        x = 2*math.cosh(a/2)
        C = x*x + lam*x + q
        y = (2*lam + math.sqrt(4*lam*lam + 4*(x-2)*C))/(2*(x-2))
        # Fricke residual for (x,y,y)
        res = x*x + 2*y*y - x*y*y + lam*x + 2*lam*y + q
        lamd = {(1, 0): lam, (0, 1): lam, (1, 1): lam}
        out = farey_min_by_parity(lamd, [((1, 0), x), ((0, 1), y), ((1, 1), y)], depth=12)
        alpha_cls = out[(1, 0)]
        unique = alpha_cls[0][1] == (1, 0) and (len(alpha_cls) < 2 or alpha_cls[1][0] > x*(1+1e-12))
        if not unique:
            bad += 1
        print(f"H={H} a={a:.3f} fricke_res={res:.1e} alpha uniquely shortest in class: {unique};"
              f" next in class trace {alpha_cls[1][0] if len(alpha_cls)>1 else None:.4g} vs x={x:.4g}; y={y:.4g}")
print("Lemma 13 failures:", bad)

# (82): i((r,s),(2m,1)) + i((r,s),(-2m,1)) = 4 max(|r|, 2m|s|) >= 8m for s != 0
ok = all(2*abs(r - 2*m*s) + 2*abs(r + 2*m*s) == 4*max(abs(r), 2*m*abs(s))
         for m in range(1, 6) for r in range(-30, 31) for s in range(-30, 31))
print("(82) identity holds on grid:", ok)
