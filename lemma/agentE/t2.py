import numpy as np, itertools
from lib import *
rng = np.random.default_rng(2)
def rep(name, maps, starts=20):
    v, x, y = altmin(maps, rng, starts=starts)
    print(f"{name:40s} min = {v: .6e}", flush=True)
    return v
rep("G x W", [G, W]); rep("TG x W",[TG,W])
rep("G x W x F", [G, W, F]); rep("G x W x TF", [G, W, TF])
rep("G x E x Q? (G x E x W)", [G,E,W])
rep("G x Q x F + G x E x F -> G x F x F", [G,F,F])
rep("G x TW x F", [G, TW, F]); rep("G x TW x TF", [G, TW, TF])
