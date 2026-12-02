exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'claude_indep_cx_check.py')).read().split("c=np.array")[0])
p=unit([1,0,0,0]); bell=unit([1,0,0,1])
for t in [2/3,1/2**0.5,0.8,0.9,1.0]: print(t, gap(p,p,bell,bell,t))
