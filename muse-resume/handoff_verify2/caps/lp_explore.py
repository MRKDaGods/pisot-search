import numpy as np, itertools, math
from scipy.optimize import linprog

# dictionary of integer polys as coeff list low->high, name
def add(D,name,coeff):
    if name not in [n for n,_ in D]: D.append((name,tuple(coeff)))

def build(kind):
    D=[]
    if kind>=1:
        for k in range(5): add(D,f"y-{k}",[-k,1])
    if kind>=2:
        # cyclotomic-type quadratics / cubics (monic, roots in (0,4))
        polys={
         "y2-3y+1":[1,-3,1],      # Phi5
         "y2-5y+5":[5,-5,1],      # Phi10
         "y2-4y+2":[2,-4,1],      # Phi8
         "y2-2y-1":[-1,-2,1],     # roots 1+-sqrt2 (one >? 2.414,-0.414)
         "y2-6y+7":[7,-6,1],      # 3+-sqrt2
         "y2-4y+1":[1,-4,1],      # 2+-sqrt3
         "y2-2y+1?":None,
         "y3-5y2+6y-1":[-1,6,-5,1], # Phi7? sum5
         "y3-7y2+14y-7":[-7,14,-7,1], # Phi14? sum7
         "y3-6y2+9y-3":[-3,9,-6,1], # Phi9 sum6
         "y3-6y2+12y-8":None,
         "y2-3y+3":[3,-3,1],
         "y2-2y+2":[2,-2,1],
         "y2-4y+5":[5,-4,1],
         "y2-2y+3":[3,-2,1],
         "y2-6y+11":[11,-6,1],
        }
        for n,c in polys.items():
            if c: add(D,n,c)
    if kind>=3:
        # non-monic linears p y-q, root in [0,4]
        for p in range(2,7):
            for q in range(0,4*p+1):
                if math.gcd(p,q)==1:
                    add(D,f"{p}y-{q}",[-q,p])
    if kind>=4:
        # small integer quadratics a y^2+b y+c, primitive, bounded
        for a in range(1,4):
            for b in range(-12,3):
                for c in range(-2,13):
                    if math.gcd(math.gcd(a,b),c)!=1: continue
                    # keep values not huge on [0,4]: max |h| <= 40 maybe
                    vals=[abs(a*y*y+b*y+c) for y in np.linspace(0,4,41)]
                    if max(vals)>40: continue
                    add(D,f"{a}y2{b:+d}y{c:+d}",[c,b,a])
    if kind>=5:
        # small cubics monic-ish
        for a in range(1,3):
            for b in range(-12,1):
                for c in range(-2,25):
                    for d0 in range(-8,9):
                        if math.gcd(math.gcd(a,b),math.gcd(c,d0))!=1: continue
                        vals=[abs(a*y**3+b*y*y+c*y+d0) for y in np.linspace(0,4,41)]
                        if max(vals)>60: continue
                        add(D,f"{a}y3{b:+d}y2{c:+d}y{d0:+d}",[d0,c,b,a])
    return D

def solve(t,L,D,ngrid=1601):
    ys=np.linspace(0.0005,3.9995,ngrid)
    # remove grid points extremely close to roots of any h (log very negative, harmless but numeric)
    A=[]; degs=[]
    for name,coeff in D:
        v=np.polyval(coeff[::-1],ys)
        A.append(np.log(np.maximum(np.abs(v),1e-12)))
        degs.append(len(coeff)-1)
    A=np.array(A).T  # grid x m
    m=len(D)
    # variables w_m, beta ; minimize t*beta + logL * sum deg_i w_i
    # s.t. A w - beta <= ys
    c=np.concatenate([np.array(degs)*math.log(L),[t]])
    Aub=np.hstack([A,-np.ones((len(ys),1))])
    res=linprog(c,A_ub=Aub,b_ub=ys,bounds=[(0,None)]*m+[(None,None)],method="highs")
    if not res.success: return None
    w=res.x[:m]; beta=res.x[m]
    LB=-res.fun  # alpha=1
    # continuum check on finer grid: max phi(y)-y
    ys2=np.linspace(0,4,200001)[1:-1]
    phi=np.zeros_like(ys2)
    for wi,(name,coeff) in zip(w,D):
        if wi>1e-9:
            phi+=wi*np.log(np.maximum(np.abs(np.polyval(coeff[::-1],ys2)),1e-300))
    excess=np.max(phi-ys2-beta)
    used=[(D[i][0],round(float(w[i]),5)) for i in range(m) if w[i]>1e-6]
    return LB,beta,excess,used,sum(degs[i]*w[i] for i in range(m))

cases=[
 ("A d37 L15",17,15,23.5),("A d37 L14",17,14,24.0),
 ("B d37 L16",17,16,25.0),("B d36 L15",17,15,24.5),
 ("A d22 L7",9,7,12.5),("B d22 L10",10,10,13.0),
 ("A d25 L10",11,10,14.0),("B d25 L11",11,11,15.5),
 ("A d28 L10",12,10,None),("B d28 L13",13,13,None),
]
# ceilings: A d28 deg25 t12 d1: 24+1-(3+5)=17 ; B d28 deg26 t13 d0:26-(2+6.5)=17.5
cases[-2]=("A d28 L10",12,10,17.0); cases[-1]=("B d28 L13",13,13,17.5)

for kind in [1,2,3,4]:
    D=build(kind)
    print(f"\n=== dictionary kind{kind} size {len(D)}")
    for name,t,L,ceil in cases:
        r=solve(t,L,D)
        print(f"{name}: t={t} L={L} ceil={ceil} LB={r[0]:.4f} gap={ceil-r[0]:+.4f} beta={r[1]:.4f} Ddeg={r[4]:.3f} excess_fine={r[2]:.2e} used={r[3]}")

for kind in [5]:
    D=build(kind)
    print(f"\n=== dictionary kind{kind} size {len(D)}")
    for name,t,L,ceil in cases[:4]:
        r=solve(t,L,D,ngrid=1201)
        print(f"{name}: ceil={ceil} LB={r[0]:.4f} gap={ceil-r[0]:+.4f} beta={r[1]:.4f} Ddeg={r[4]:.3f} excess={r[2]:.2e} used={r[3]}")
