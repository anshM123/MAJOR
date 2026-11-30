import torch
st = torch.load('t_struct2.pt', weights_only=False); po = torch.load('t_prodov.pt', weights_only=False)
mg = [r for r in torch.load('t_margin.pt', weights_only=False) if r[1] <= 5]
rng = st[0::2]; cor = st[1::2]
assert len(rng) == len(po) == len(mg)
rows = []
for r, c, p, m in zip(rng, cor, po, mg):
    lab, n = r[0], r[1]
    dq = min(r[2], c[2]); dp = min(p[3], p[4]); dt = min(r[4], c[4])
    d = min(dq, dp)
    rows.append((lab, n, m[2], r[2], c[2], p[3], p[4], r[4], c[4], d))
th = 1e-3
for x in sorted(rows, key=lambda x: -x[-1]):
    tag = 'MIN' if x[0].startswith('MIN') else ('GENUINE' if x[-1] > th else 'near-class')
    print(f"{tag:10s} {x[0][4:48]:44s} n={x[1]} m={x[2]:.4f} qubit-leak r/c={x[3]:.0e}/{x[4]:.0e} prod-defect r/c={x[5]:.0e}/{x[6]:.0e} tail6 r/c={x[7]:.0e}/{x[8]:.0e}")
print('genuine (dist to qubit & product-ray classes > 1e-3 on both sides):', sum(1 for x in rows if x[-1] > th and not x[0].startswith('MIN')), 'of', sum(1 for x in rows if not x[0].startswith('MIN')))
torch.save(rows, 't_classify.pt')
