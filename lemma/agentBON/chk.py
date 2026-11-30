import numpy as np
from bonlib import *
from scipy.optimize import check_grad, approx_fprime
import sys; sys.argv=['x','4','2','1','same']
exec(open('opt_same.py').read().split('f, m =')[0])
z = np.random.default_rng(1).standard_normal(2*D)
print(f_same(z)[0], np.linalg.norm(approx_fprime(z, lambda t: f_same(t)[0], 1e-6) - f_same(z)[1]))
z = np.random.default_rng(1).standard_normal(4*D)
print(f_gen(z)[0], np.linalg.norm(approx_fprime(z, lambda t: f_gen(t)[0], 1e-6) - f_gen(z)[1]))
x = np.load('best_same_5_2.npy'); 
