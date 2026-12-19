# Race: hint-ordered enumeration vs ledger-hybrid

Status: implemented + validated, NOT launched. Old search untouched.
New racer: same cases, same exhaustive task set, same candidate definition,
same enumerators (enum_r2/enum_u2 copies), same split-on-timeout and ledger
semantics. Only task ORDER differs (hint scores, ranking only, no exclusion),
plus separate ledger/progress/results/scores files in this directory.

## Hint evaluation for THIS search (a/b prefixes, 0 candidates so far)

Setup: P degree d<=37, trace -2, pad F=x^k P, k=N-d, N=39 (m=19) or
N=37 (m=18, d<=36). F*=P*. A=F-F*=(x-1)x^m a(t), B=F+F*=(x+1)x^m b(t),
t=2+x+x^-1. (Exponent is m, not m-1: deg A=1+m+m=2m+1=N.)
Family d=38 example padded to N=39 (k=1): a,b root sum 36 (between the
S=35 a-case and S=37 b-case), e(a)=1,36,591,5869,... e_m(a)=1;
e(b)=1,36,593,5927,... e_m(b)=3; u-prefixes a2,a3 = (-21,55) a, (-19,45) b.
So family prefixes are NOT in any search case; proximity is a proxy only.

### 1. Cyclotomic reciprocal difference
Hint: Phi_p | P*-P (p=2,3,5,7,11,13), i.e. P*(zeta)=P(zeta), zeta order p.
Padding twists this: a(t_{p,j})=0 iff P*(zeta)=zeta^k P(zeta), and
b(t_{p,j})=0 iff P*(zeta)=-zeta^k P(zeta), where t_{p,j}=2+2cos(2pi j/p):
p=2:0; 3:1; 5:2.618,0.382; 7:3.247,1.555,0.198;
11:3.683,2.831,1.715,0.715,0.081; 13:3.771,3.137,2.241,1.291,0.497,0.057.
Equivalent to hint only if k=0 mod p (k=N-d unknown) or P(zeta)=0.
p=2: a(0)!=0 always (e_m>=1); hint [2]-divisibility (automatic for even d)
translates to e_m(a)=|P(-1)| (below), family value 1.
=> No exact sieve. Task score s1 = log-distance of normalized (E2,E3)
   to family (moment proximity proxy). Candidate-level: exact divisibility
   of P*-P can be scored once a pair reconstructs P; |a(t_{p,j})| resultant
   is a soft twisted analogue. Neither excludes anything.

### 2. Bump / zero / dominant root
P(x)=0 for x in (0,1) or x=beta is a PAIR condition:
(x-1)a(t)+(x+1)b(t)=0 at t=2+x+1/x (t~4.512 for x~0.496, t~5.334 for
beta~3.001), i.e. extrapolation of a,b beyond [0,4].
=> No single-polynomial task score except family-proximity proxy
   s2 = normalized power-sum (p2,p3) distance to family. True bump/zero/beta
   scoring only after candidate pairs reconstruct P. Missing/ambiguous
   features: separate queue, never discard (per hints file).

### 3. Behavior at -1 and unit status — exact translations exist
s=(-1)^k. A(-1)=-2e_m(a)=2sP(-1)  =>  e_m(a) = -sP(-1), |P(-1)|=e_m(a).
B'(-1)=e_m(b)=s[2P'(-1)+(d-k)P(-1)].
Hints P(-1)=1, P'(-1)=-(d+2)/2 imply k odd, e_m(a)=1, e_m(b)=k+2
(family: k=1, 1 and 3 — matches). Also b(4)=P(1),
a(4)=(k-d)P(1)+2P'(1). P(0)=1 (unit) has no single a/b value; it is a
pair-reconstruction property.
=> Task score s3: future-product upper bound U=E_k(E_k/E_{k-1})^(m-k) >= e_m;
   closeness of U to target (1 a-case, 3 b-case) ranks tasks that can still
   have small e_m. Candidate score: e_m itself. Still ranking only:
   e_m(a)>1 candidates remain eligible (P(-1) != +-1 possible a priori).

No hint yields a provably necessary condition beyond existing sieves.
All three scores logged separately per task in scores_m{m}_S{S}_req{req}.jsonl
(rank, coord, prefix, s1, s2, s3, em_upper_bound, combined=s1+s2+s3).
Ordering: combined ascending. Split children re-enter at front (as old
driver) and are rescored on resume.

## Files
- race_driver.py (patched copy of ledger_driver.py; progress_new.txt,
  results_new.log, hint ordering, RACE_WORKERS env, default 2)
- hint_scores.py, enum_r2, enum_u2 (copies)
- ledger.jsonl (seeded by sync from old ledger: 2292 completed tasks,
  0 candidates, snapshot 2026-12-19 ~02:36 EST; re-sync before launch)
- sync_completed.py (merge completed old->new; reverse merge refused
  unless --force-offline, i.e. old driver stopped)
- race_status.py (old vs new progress + union coverage by task key)
- validate_m8.py

## Validation
Hint-ordered driver, m=8, both coords: S13=10, S14=227, S15req=2792,
S16req=25338 — all OK (51.7s under CPU contention). Scores journals written.

## Launch plan (main agent)
1. Re-sync completed tasks (old driver keeps running; read-only on old):
   cd ~/workspace/pisot-trace-minus2/race_new && python3 sync_completed.py --from ~/workspace/goals/pisot-trace-2-enumeration-degrees-18-and-19/hidden_files --to .
2. Launch new racer, 2 workers (background):
   cd ~/workspace/pisot-trace-minus2/race_new && RACE_WORKERS=2 python3 race_driver.py
   First it generates pending prefix tasks for case (18,33,0) (listing
   children per branch; minutes of CPU, ledger-batched, resumable), skipping
   imported completed tasks. progress_new.txt appears after generation.
3. Old racer: already running with 2 workers, progress.txt unchanged.
   progress_old.txt: snapshot copy for reporting, e.g. cp old progress.txt
   to race_new/progress_old.txt at each poll (do not modify old driver).
   Note on worker counts: ~1.5 CPUs total, so 2+2 workers share CPU
   (each racer gets ~half). Restarting old driver to change workers is
   possible (ledger preserved, in-progress batch re-issued) but not
   recommended; equal share is what makes the race fair.
4. Poll: python3 race_status.py
5. Merge coverage union after race / before any proof claim: stop both
   drivers, then sync_completed.py both directions (reverse with
   --force-offline), verify candidate sha256 via driver resume.

## Race metric and risks
- Primary: union coverage (completed task keys) and time-to-first-candidate.
- Secondary: nodes/tasks per elapsed hour from progress files — BIASED by
  ordering (easy-first inflates task rate; family-like tasks are heavy
  high-e2 tasks, so hint ordering may look slower while covering the
  most promising region). Compare like-for-like via completed e2 branches.
- Expected benefit: low for exhaustive proof (ranking does not reduce total
  work; both racers must cover everything, and concurrent racing duplicates
  pending work). Real upside: finding a candidate early (especially m=19
  cases, nearest family), and measuring hint predictive value via scores
  journal vs outcomes. Downside: CPU sharing halves old search speed;
  generation overhead at launch; duplicated pending tasks across racers
  (completed work is not duplicated thanks to sync, in-progress is).
- certified_complete=false caveat unchanged (numeric margins).
