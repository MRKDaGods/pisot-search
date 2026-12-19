#!/usr/bin/env python3
import concurrent.futures, math, os, re, subprocess, time
BASE=os.path.dirname(os.path.abspath(__file__))
BIN=os.path.join(BASE,'enum_opt')
CASES=[(18,33,0),(19,35,0),(18,35,1),(19,37,1)]
WORKERS=4

def log(msg):
    with open(os.path.join(BASE,'results.log'),'a') as f: f.write(msg+'\n')

def threshold(m,S):
    cmax=int(math.comb(m,2)*(S/m)**2)
    for e2 in range(1,cmax+1):
        E2=e2/math.comb(m,2); rho=E2/(S/m)
        if E2*rho**(m-2)>=1-1e-9:
            return e2,cmax
    return cmax+1,cmax

def run_branch(args):
    m,S,req,e2=args
    cand=os.path.join(BASE,f'cand_m{m}_S{S}_req{req}_e2_{e2}.txt')
    if os.path.exists(cand): os.remove(cand)
    env=dict(os.environ,LAGUERRE_POINTS='0',USE_TAYLOR='0',FUTURE_PRODUCT='1',
             BRANCH_LO=str(e2),BRANCH_HI=str(e2),CANDIDATES_PATH=cand)
    t=time.time()
    out=subprocess.run([BIN,str(m),str(S),str(req)],env=env,capture_output=True,text=True)
    elapsed=time.time()-t
    mm=re.search(r'solutions_superset=(\d+).*nodes:((?: \d+)+)',out.stdout)
    if not mm:
        return e2,0,[],elapsed,out.stdout+out.stderr
    sols=int(mm.group(1)); nodes=[int(x) for x in mm.group(2).split()]
    return e2,sols,nodes,elapsed,''

def write_progress(m,S,req,elapsed,done,total,sols,nodes):
    with open(os.path.join(BASE,'progress.txt'),'w') as f:
        f.write(f"stage=running_optimized\nm={m}\nS={S}\nrequire_f4_neg={req}\n")
        f.write(f"elapsed_sec={int(elapsed)}\ntop_branches_done={done}\ntop_branches_total={total}\n")
        f.write(f"solutions_superset={sols}\nnodes="+','.join(str(x) for x in nodes)+"\n")
        f.write("note=nodes/solutions count completed e2 branches only; 4 workers in parallel, branches descending e2\n")

log(f"optimized run started {time.strftime('%Y-%m-%dT%H:%M:%S%z')}: future-product prune, 4 parallel e2 branches, candidate saving; validation m=8 counts matched draft (10,227,2792,25338)")
for m,S,req in CASES:
    lo,hi=threshold(m,S)
    branches=list(range(hi,lo-1,-1))
    log(f"case m={m} S={S} req={req} started {time.strftime('%Y-%m-%dT%H:%M:%S%z')} e2={lo}..{hi} branches={len(branches)}")
    start=time.time(); done=0; sols=0; nodes=[0]*m
    write_progress(m,S,req,0,0,len(branches),0,nodes)
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs=[ex.submit(run_branch,(m,S,req,e2)) for e2 in branches]
        for fut in concurrent.futures.as_completed(futs):
            e2,s,nd,el,err=fut.result()
            done+=1; sols+=s
            for i,v in enumerate(nd): nodes[i]+=v
            if err: log(f"branch error m={m} S={S} e2={e2}: {err.strip()}")
            write_progress(m,S,req,time.time()-start,done,len(branches),sols,nodes)
    # concatenate candidates
    cand_out=os.path.join(BASE,f'candidates_m{m}_S{S}_req{req}.txt')
    with open(cand_out,'w') as out:
        for e2 in branches:
            p=os.path.join(BASE,f'cand_m{m}_S{S}_req{req}_e2_{e2}.txt')
            if os.path.exists(p):
                out.write(open(p).read()); os.remove(p)
    elapsed=time.time()-start
    log(f"case m={m} S={S} req={req} DONE solutions_superset={sols} elapsed_sec={elapsed:.0f} nodes={','.join(str(x) for x in nodes)} candidates={os.path.basename(cand_out)}")
log(f"ALL_DONE {time.strftime('%Y-%m-%dT%H:%M:%S%z')}")
with open(os.path.join(BASE,'progress.txt'),'w') as f:
    f.write("stage=all_done\n")
