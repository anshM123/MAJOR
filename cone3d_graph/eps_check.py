"""cutoff independence of the naive-label-graph deficit (3 parties, AdS3)"""
import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
import ads3_label_graph as M
P=[(0.0,0.0),(0.044,0.317),(-0.031,1.737),(0.041,2.14)]
for eps in [1e-2,1e-3,1e-4,1e-5]:
    M.EPS=eps
    for nb in [600,2400]:
        M.NB=nb
        out=[]
        for conv in ['C0','C1']:
            S,res,worst,sh,gam=M.run(P,3,conv)
            out.append(round(worst,5))
        print('eps',eps,'NB',nb,'worst C0,C1:',out)
