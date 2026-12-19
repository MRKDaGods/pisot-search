import numpy as np, math
from scipy.optimize import minimize

def max_energy(t,mean):
    # maximize sum_{j<k} log|y_j-y_k|, y in [0,4], mean fixed. Parametrize sorted via softmax gaps? use SLSQP multi-start
    best=None
    for trial in range(6):
        if trial==0:
            # Chebyshev-like scaled to mean approx: roots in [0, 2*mean] arcsine quantiles
            k=np.arange(1,t+1); y=mean*(1-np.cos((2*k-1)*math.pi/(2*t)))  # in [0,2mean], mean=mean
            y=np.clip(y,1e-4,3.9999); y=y+(mean-y.mean())
        else:
            rng=np.random.default_rng(trial); y=np.sort(rng.uniform(0,4,t)); y=y+(mean-y.mean()); y=np.clip(y,0.001,3.999)
        def neg(y):
            d=np.abs(y[:,None]-y[None,:]); iu=np.triu_indices(t,1)
            return -np.sum(np.log(np.maximum(d[iu],1e-12)))
        def grad(y):
            g=np.zeros(t)
            for j in range(t):
                diff=y[j]-y; diff[j]=np.inf; g[j]=-np.sum(1/diff)
            return g
        cons=[{'type':'eq','fun':lambda y: y.mean()-mean,'jac':lambda y: np.ones(t)/t}]
        r=minimize(neg,y,jac=grad,bounds=[(0,4)]*t,constraints=cons,method='SLSQP',options={'maxiter':500,'ftol':1e-12})
        if best is None or r.fun<best.fun: best=r
    return -best.fun, np.sort(best.x)

for (name,t,L,ceil) in [("A37 L15",17,15,23.5),("A37 L14",17,14,24),("B37 L16",17,16,25),("B36 L15",17,15,24.5),
                        ("A22 L7",9,7,12.5),("B22 L10",10,10,13),("A25 L10",11,10,14),("B25 L11",11,11,15.5),
                        ("A28 L10",12,10,17),("B28 L13",13,13,17.5),("cheb mean2",17,1,34)]:
    mean=ceil/t; E,y=max_energy(t,mean); req=-(t-1)*math.log(L)
    print(f"{name}: t={t} mean_ceil={mean:.4f} max_pairE={E:.4f} required>={req:.4f} margin={E-req:+.4f} yrange=({y[0]:.3f},{y[-1]:.3f})")
