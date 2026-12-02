"""Exact values on structured families: CGSL / AH / SEP excess with t-weighted, sitewise budgets. Usage: famtab.py n t"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
import twb
from fams import families
n = int(sys.argv[1]); t = float(eval(sys.argv[2]))
print(f'n={n} t={t:.4f}  (excess must be <= 0)')
print(f'{"family":12s} {"F(t)":>9s} {"B_tw":>8s} {"B_site":>8s} | {"CGSL_tw":>9s} {"CGSL_site":>9s} {"AH_tw":>9s} {"SEP_tw":>9s}')
for nm, f in families(n).items():
    U, V = twb.frame_np(*f, n, 2)
    row = []
    lhs, Btw = twb.quantities(U, V, n, t, 'CGSL', 'tw'); _, Bs = twb.quantities(U, V, n, t, 'CGSL', 'site')
    out = [lhs.item(), Btw.item(), Bs.item(), (-lhs / 2 - Btw).item(), (-lhs / 2 - Bs).item(),
           twb.excess(U, V, n, t, 'AH', 'tw').item(), twb.excess(U, V, n, t, 'SEP', 'tw').item()]
    print(f'{nm:12s} ' + ' '.join(f'{x:+9.4f}' if i != 1 and i != 2 else f'{x:8.4f}' for i, x in enumerate(out)), flush=True)
