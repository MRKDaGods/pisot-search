import numpy as np, math
from scipy.optimize import minimize
# aux polys low->high
H=[("y",[0,1]),("y-1",[-1,1]),("y-2",[-2,1]),("y-3",[-3,1]),("y-4",[-4,1]),
   ("Q5",[1,-3,1]),("Q7",[-1,6,-5,1]),("Q8",[2,-4,1]),("Q12",[1,-4,1]),
   ("2y2-4y+1",[1,-4,2]),("3y2-7y+3",[3,-7,3])]
def analyze(case,d,L):
    if case=='A': degA=d-3; C=6
    else: degA=d-2; C=4
    t=degA//2; delta=degA%2
    ceil=2*t+delta-( (3+L/2) if case=='A' else (2+L/2))
    def quantities(y):
        Y=y.sum(); F0=2*(2*t+delta-Y)/L-C/L-1
        iu=np.triu_indices(t,1); pairE=np.sum(np.log(np.maximum(np.abs(y[:,None]-y[None,:])[iu],1e-14)))
        slogy=np.sum(np.log(y)); slog4=np.sum(np.log(4-y))
        if case=='A':
            logprod=(delta+1)*slogy+2*slog4+2*t*math.log(L)+4*pairE
        else:
            logprod=(delta+1)*slogy+slog4+2*t*math.log(L)+4*pairE
        logterm=math.log(2*t)+(-d*math.log(L)-logprod)/(2*t)
        term=math.exp(logterm)
        # extras
        Q0=L*np.exp(slogy); Q4=L*np.exp(slog4)
        if case=='A':
            term+=1/((2 if delta else 1)*Q4)
            if delta: term+=1/(2*Q0)
        else:
            if delta: term+=1/Q0
        return Y,F0,term,pairE
    def obj(y):
        Y,F0,term,pE=quantities(y)
        if F0<=1e-9: return 10+ (Y-ceil)  # infeasible region penalize? actually F0<=0 already ruled out, avoid
        return math.log(term/F0)
    cons=[]
    for name,coeff in H:
        deg=len(coeff)-1
        def make(coeff=coeff,deg=deg):
            return {'type':'ineq','fun':lambda y: np.sum(np.log(np.maximum(np.abs(np.polyval(coeff[::-1],y)),1e-14)))+deg*math.log(L)}
        cons.append(make())
    # mean below ceiling but F0>0 automatically if Y<ceil; also Y not too low? F0 formula fine
    cons.append({'type':'ineq','fun':lambda y: ceil-0.01-y.sum()})
    best=None
    rng=np.random.default_rng(1)
    inits=[]
    # cluster inits at cyclotomic y values
    cyc=[0.382,1,1.382,2,2.618,3,0.198,1.555,3.247,0.586,3.414]
    for trial in range(14):
        if trial<5:
            y=np.array([cyc[i%len(cyc)] for i in range(t)],float)+rng.normal(0,0.05,t)
        elif trial<9:
            y=np.sort(rng.uniform(0.05,3.9,t))
        else:
            y=np.linspace(0.1,3.8,t)+rng.normal(0,0.1,t)
        y=np.clip(y,0.02,3.98)
        # scale toward mean ceil/t*0.95
        y=y*(ceil*0.92/y.sum()); y=np.clip(y,0.01,3.99)
        r=minimize(obj,y,bounds=[(0.005,3.995)]*t,constraints=cons,method='SLSQP',options={'maxiter':400,'ftol':1e-10})
        if best is None or r.fun<best.fun: best=r
    y=np.sort(best.x); Y,F0,term,pE=quantities(y)
    auxmin=min(np.sum(np.log(np.abs(np.polyval(c[::-1],y))))+(len(c)-1)*math.log(L) for _,c in H)
    print(f"{case} d={d} L={L} t={t} delta={delta} ceil={ceil:.2f} best log(term/F0)={best.fun:.3f} Y={Y:.3f} F0={F0:.4f} term={term:.4f} pairE={pE:.2f} auxslack={auxmin:.3f}")
    print("  y=",np.round(y,3))
for args in [('A',37,15),('A',37,14),('B',37,16),('B',36,15),('A',22,7),('B',22,10),('A',25,10),('B',25,11),('A',28,10),('B',28,13)]:
    analyze(*args)
