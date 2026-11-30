import glob, re, torch, collections
marg = [r for r in torch.load('t_margin.pt', weights_only=False) if r[1] <= 5]
st = torch.load('t_struct.pt', weights_only=False)
assert len(marg) == len(st)
info = {(round(mr[2], 4), mr[1]): (sr[2], sr[4], sr[0]) for mr, sr in zip(marg, st)}
pat = re.compile(r"^(\S+)\s+n=(\d) m=([\d.]+) (\w+)\s+obj=d_(\w) c_ref=([-\d.]+) d=([-\d.]+) slack=([-+\d.]+) t=([\d.]+)(?: d1@opt=[\d.]+ slack1=[-+\d.]+)? \| exact \|\|dG\|\|=([\d.]+) slackW=([-+\d.]+)")
per = collections.OrderedDict()
for f in sorted(glob.glob('t_ref_[abc]?.log')) + sorted(glob.glob('t_ref_adj?.log')):
    for line in open(f):
        mm = pat.match(line)
        if not mm: continue
        lab, n, m, kind, obj, c, d, sl, t, dW, slW = mm.groups()
        key = (round(float(m), 4), int(n))
        per.setdefault(key, {})[(kind, obj)] = dict(lab=lab, c=float(c), d=float(d), sl=float(sl), t=float(t), slW=float(slW))
cert = collections.Counter(); tot = collections.Counter(); out = []
for key, dct in per.items():
    if len({k for k, o in dct}) < 4: continue
    m, n = key; leak, tail6, lab = info[key]
    bp = max(dct.items(), key=lambda kv: kv[1]['sl']); bw = max(dct.items(), key=lambda kv: kv[1]['slW'])
    grp = 'MIN' if lab.startswith('MIN') else ('MID~class' if (leak < 1e-3 or tail6 < 1e-6) else 'MID-genuine')
    tot[(grp, n)] += 1; cert[(grp, n)] += bp[1]['sl'] > 0
    out.append((grp, n, m, leak, tail6, bp, bw, lab))
for grp, n, m, leak, tail6, bp, bw, lab in sorted(out, key=lambda r: (r[0], r[1], -r[5][1]['sl'])):
    (k, o), v = bp
    print(f"{grp:11s} {lab[4:44]:40s} n={n} m={m:.4f} leak={leak:.0e} tail6={tail6:.0e} | best provable: {v['sl']:+.4f} [{k},d_{o}] c_ref={v['c']:.3f} d={v['d']:.3f} t={v['t']:.2f} | ideal-Weyl {bw[1]['slW']:+.4f} [{bw[0][0]}]")
print('\ncertified (provable slack>0)/total:', {f'{g} n={n}': f'{cert[(g, n)]}/{tot[(g, n)]}' for g, n in sorted(tot)})
