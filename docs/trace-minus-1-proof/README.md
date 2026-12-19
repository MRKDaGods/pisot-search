# Independent replication of the Pisot degree-16 lower bound

Written from scratch; shares no code with Enumerate.cs, Interlace.py or Verify.py.

1. enum.c (C, long double): walks the normalized derivatives g_k = f^(8-k)/(8-k)!.
   Each constant term is bounded by interlacing with the roots of g_(k-1); prune when g_k's
   second-largest root is not below 4. Intervals are widened by 1e-6 so the output is a superset.
   `gcc -O2 -o enum enum.c -lm && ./enum 8 16` writes mine8..16.txt (run.log has node counts).
2. filt.py (exact, Fractions + own Sturm sequences): keeps octics with 8 distinct real roots,
   all positive, at least 7 strictly below 4, and f(4)<0 when S>=15.
   `python3 filt.py mine*.txt` writes exact8..16.txt.
   Result: 0,0,0,0,0,10,227,2792,25338 rows. Identical as sets to roots8..16.txt in the draft.
3. pairs.py (python-flint, certified arb/acb): for each parity-matched pair, exact gcd; for coprime
   pairs, certified real roots checked against 0<a1<b1<...<a7<b7<a8, b7<4<b8. Separately, for every
   pair it rebuilds P=(A+B)/2 stripped of powers of x and counts roots outside the unit circle with
   certified enclosures.
   S_a=13: 722 pairs, 721 common factor, 1 wrong order, 0 survivors.
   S_a=14: 82315 pairs, 76623 common factor, 5692 wrong order, 0 survivors.
   Every common-factor pair gives P with a unit-circle root. Every coprime pair gives P with
   3, 5, 7, 9, 11 or 13 roots outside the circle, never exactly 1.
   Witness: irreducible over Z, one root 2.01556058558598..., all others of modulus <= 0.99089, trace -1.
