# Pisot polynomials — Drew's hypothesis and trace -2 proof work

Detail behind the Pisot entries in `~/MEMORY.md`. Open this when working on Drew's Pisot minimality proofs, the trace -2 enumeration/pipeline, or the general conjecture.

## Drew's hypothesis (2026-12-19)

The smallest-degree Pisot polynomial for trace -k has beta slightly above k+1, with largest interior modulus approaching 1 from below as k grows. Candidate table (trace, degree, beta; all proven to be Pisot numbers, minimality conjectured except trace -1):

- (-1, 16, 2.015560586)
- (-2, 38, 3.001386943)
- (-3, 72, 4.000245068)
- (-4, 122, 5.000064102)
- (-5, 188, 6.000021450)
- (-6, 270, 7.000008503)
- (-7, 368, 8.000003816)
- (-8, 486, 9.000001882)

Degrees 16, 38, 72, 122, 188, 270 are not in OEIS (checked 2026-12-19).

## Verification state (2026-12-19)

- General conjecture D(k)=3+sum_{j=1}^{2k+2}(p_j-1) refuted for k>=29 (Herglotz construction, r=59, m=2 gives trace -29 degree 7362 vs D(29)=7642).
- D(2)=38 and 3<=k<=28 minimality remain open.
- For trace -2 units, the L=1 cyclotomic branch is completely pruned below 38: the d=37 c0=-1 survivor A=[2][3][5][7][11][13] was killed exactly by Z[omega] integrality (LB 7.680 > F0=7, verified 2026-12-19).
- Large-L caps L>=17/20 and later degree-dependent caps (d37: L<=14/15) are unproven as stated (Smyth LP unspecified); weaker caps obtained independently (d37: L<=20/23, LP-numeric). Mod-2 filter proved: case B even d => 2|Q(0).
- Non-unit Theorem1 mostly proved: c0<=-2 => c1<=-|c0|(|c0|+2) exact; c0>=2 only c1>=c0(c0+2) (claimed (c0+1)^2 off by one). Beta ceiling |c0|<=11, c1 windows, c0<=-10 kill unverified. Branch B Q_S reduction proved; Q_T even-d root location gap.
- Low-L hunt 134,838 candidates cannot be exhaustive; factor-based/sampled heuristic only.
- L>=2 units (Stage2 Q enumeration infeasible beyond t~8-9) and non-units not yet covered. Pipeline worker restarted 2026-12-19 with --caps-mode weaker + mod-2 filter; old racer continues.

This verification state came from handoff documents Drew uploaded and subagent verifications reported in chat, recorded 2026-12-19.

Drew approved any additional search techniques ahead of time on 2026-12-19; do not ask before adopting new pruning/search methods for the trace -2 work.

Paused at Drew's request 2026-12-19 11:06 EST: both workers stopped, progress hook disabled. State: old racer m=18 S=33, 14,706/114,575 tasks, 0 candidates; pipeline 320/913 weaker-caps tasks (t<=8 complete), 0 survivors, interleaving B9/A9 split tasks. Resume: ledger_driver LEDGER_WORKERS=1; pipeline worker.py --t-max 17 --caps-mode weaker --window 4 --sub-timeout 120; re-enable hook pisot-enumeration-progress.
