"""final table: range-side and co-range-side (adjoint) Theorem H slacks for every test point."""
import sys, glob, re, collections, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *; from load_pts import middle_and_mins
torch.set_num_threads(4)
pat = re.compile(r"^(\S+)\s+n=(\d) m=([\d.]+) (\w+)\s+obj=d_(\w) c_ref=([-\d.]+) d=([-\d.]+) slack=([-+\d.]+) t=([\d.]+)(?: d1@opt=([\d.]+) slack1=([-+\d.]+))? \| exact \|\|dG\|\|=([\d.]+) slackW=([-+\d.]+)")
R = collections.defaultdict(list)
for f in glob.glob('t_ref_*.log'):
    for line in open(f):
        mm = pat.match(line)
        if not mm: continue
        g = mm.groups()
        R[(g[0], g[2])].append(dict(kind=g[3], obj=g[4], c=float(g[5]), d=float(g[6]), sl=float(g[7]), t=float(g[8]),
                                    sl1=float(g[10]) if g[10] else None, slW=float(g[12])))
cl = {(r[0], round(r[2], 6)): r for r in torch.load('t_classify.pt', weights_only=False)}
rows = []
for lab, n, C in middle_and_mins():
    if n > 5: continue
    mr = lmin(Gmat(frame_of(C), n)).item(); ma = lmin(Gmat(frame_of(C.conj().T), n)).item()
    r = R.get((lab[:50], f'{mr:.4f}'), []); a = R.get((('ADJ' + lab)[:50], f'{ma:.4f}'), [])
    c = cl[(lab, round(mr, 6))]
    grp = 'MIN' if lab.startswith('MIN') else ('GENUINE' if c[-1] > 1e-3 else 'near-class')
    br = max(r, key=lambda x: x['sl']) if r else None; ba = max(a, key=lambda x: x['sl']) if a else None
    best = max([x for x in (br, ba) if x], key=lambda x: x['sl'])
    side = 'range' if best is br else 'corange'
    s1 = max([x['sl1'] for x in r + a if x['sl1'] is not None] + [-9])
    sW = max([x['slW'] for x in r + a] + [-9])
    rows.append((grp, lab, n, mr, ma, best, side, s1, sW, c[-1], bool(a)))
for grp, lab, n, mr, ma, b, side, s1, sW, dist, hasadj in sorted(rows, key=lambda x: (x[0], x[2], -x[5]['sl'])):
    print(f"{grp:10s} {lab[4:46]:42s} n={n} m={mr:.4f}/{ma:.4f} distcls={dist:.0e} | best provable slack {b['sl']:+.4f} "
          f"[{side},{b['kind']},d_{b['obj']},c_ref={b['c']:.3f},d={b['d']:.3f},t={b['t']:.2f}] | best d_1-slack {s1:+.4f} | ideal {sW:+.4f}{'' if hasadj else ' (no adj run)'}")
tot = collections.Counter(); cert = collections.Counter(); cert1 = collections.Counter()
for x in rows:
    tot[(x[0], x[2])] += 1; cert[(x[0], x[2])] += x[5]['sl'] > 0; cert1[(x[0], x[2])] += x[7] > 0
print('\ncertified by Theorem H (best of d_J, d_1) / total:', {f'{g} n={n}': f'{cert[(g, n)]}/{tot[(g, n)]}' for g, n in sorted(tot)})
print('certified by Theorem H (d_1 at the d_J optimum) / total:', {f'{g} n={n}': f'{cert1[(g, n)]}/{tot[(g, n)]}' for g, n in sorted(tot)})
