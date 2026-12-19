// Enumerate totally positive Q(y)=L*prod(y-y_j), roots in (0,4), integer coeffs,
// root sum e1 < ceiling.  Derivative chain on monic f=Q/L; e_k in (1/L)Z.
// Usage: enum_q t L ceiling_num ceiling_den [max_nodes]
//        enum_q t L ceiling_num ceiling_den e1lo e1hi e2lo e2hi e3lo e3hi
// Prefix ranges on E_k=L*e_k (k=1,2,3); hi=0 means unbounded.
// Subtasks with disjoint prefix ranges partition the full Q set exactly.
//
// Optional env ENUM_Q_MODE:
//   (unset)/RAW : case-independent exact prunes (y + w=4-y + u=2-y bounds)
//   A0, A1, B0, B1 : add exact in-tree whole_lb (Schur-Hermite + Schur [0,4] disc
//                    + exact n=t disc + F0-coupled Q0/Q4 floors + Q0_max/Q4_max)
//                    plus exact mod-2 Q0/Q4>=2 and even E_t for standalone B0
//   A1B0        : shared A1/B0 qcache mode (prunes only when min(lb_A1, lb_B0) > F0)
// Optional env ENUM_Q_TRACE: negative trace k (default 2; use 1 for trace -1)
//
// Output: one line per Q: integer coefficients L, -L e1, L e2, ... (descending)
// Stderr: nodes by level, solutions, elapsed.
// Build: gcc -O3 -march=native -o enum_q enum_q.c -lm
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

enum { MODE_RAW=0, MODE_A0=1, MODE_A1=2, MODE_B0=3, MODE_B1=4, MODE_A1B0=5 };

int t, L, mode=MODE_RAW, trace_k=2;
double ceiling, logL=0.0, herm_const=0.0, schur04_log=1e100, t_log_t=0.0;
int m_pairs=0;
long long nodes[64]={0}, solutions=0, max_nodes=0;
double binom_[64][64], pow2_[64];
__int128 ibinom_[64][64];
__int128 ipow4_[64], ipow2_[64];
long long E_[64]; // E_k = L*e_k integer, E_[0] = L
__int128 EW_[64]; // EW_k = L*e_k(4-y) exact positive integer, EW_[0] = L
__int128 AU_[64]; // AU_k = L*a_k(u) exact signed integer for u = 2 - y
long long elo[4]={0,1,1,1}, ehi[4]={0,0,0,0}; // prefix ranges, hi=0=inf
double cur_F0=0.0, cur_log_disc_max=0.0;
double cur_q0_floor=1.0, cur_q4_floor=1.0;
double u_mag_[64], u_tail_[64]; // precomputed at n=2
time_t start_time;

static inline double eval_poly(double *g,int deg,double x){
  double v=0; for(int i=0;i<=deg;i++) v=v*x+g[i]; return v;
}

static inline double pow_int(double x, int p){
  double r=1.0;
  while(p>0){ if(p&1) r*=x; x*=x; p>>=1; }
  return r;
}

static inline double calc_whole_lb(int is_A, int delta, double log_disc_max,
                                   double Q0_max, double Q4_max){
  int d = 2*t + delta + (is_A ? 3 : 2);
  int a_exp = delta ? 2 : 1;
  int b_exp = 1 + (is_A ? 1 : 0);
  int c_exp = (2*t - 2) + delta + (is_A ? 1 : 0);
  double logP_max = 2.0*log_disc_max + a_exp*log(Q0_max) + b_exp*log(Q4_max) - c_exp*logL;
  double extra_min = 0.0;
  if(delta) extra_min += is_A ? (0.5 / Q0_max) : (1.0 / Q0_max);
  if(is_A)  extra_min += delta ? (0.5 / Q4_max) : (1.0 / Q4_max);
  return (2.0*t) * exp((-(double)d * logL - logP_max) / (2.0*t)) + extra_min;
}

static inline double mode_whole_lb(double log_disc_val, double Q0_val, double Q4_val){
  if(mode==MODE_A0)       return calc_whole_lb(1, 0, log_disc_val, Q0_val, Q4_val);
  else if(mode==MODE_A1)  return calc_whole_lb(1, 1, log_disc_val, Q0_val, Q4_val);
  else if(mode==MODE_B0)  return calc_whole_lb(0, 0, log_disc_val, Q0_val, Q4_val);
  else if(mode==MODE_B1)  return calc_whole_lb(0, 1, log_disc_val, Q0_val, Q4_val);
  double lbA = calc_whole_lb(1, 1, log_disc_val, Q0_val, Q4_val);
  double lbB = calc_whole_lb(0, 0, log_disc_val, Q0_val, Q4_val);
  return fmin(lbA, lbB);
}

static inline void emit_solution(void){
  solutions++;
  for(int i=0;i<=t;i++){
    long long c = (i==0)? L : ((i%2)? -E_[i] : E_[i]);
    printf("%s%lld", i?" ":"", c);
  }
  printf("\n"); fflush(stdout);
}

void rec(int k,double *g,double *roots){
  nodes[k]++;
  if(max_nodes && nodes[k]>max_nodes) return;
  if(k==t){
    if(roots[t-1]>=4.0-1e-10) return;
    if(mode==MODE_B0 && (E_[t]&1)) return;
    emit_solution();
    return;
  }
  int n=k+1;
  double h[64]={0};
  for(int i=0;i<=k;i++) h[i]=(t-k)*g[i]/(k-i+1);
  double hv[64];
  double low=-1e100, high=1e100;
  if(n%2==0) low=fmax(low,0.0); else high=fmin(high,0.0);
  for(int i=1;i<=k;i++){
    double v=eval_poly(h,n,roots[i-1]);
    hv[i-1]=v;
    if((n-i)%2==0) low=fmax(low,-v); else high=fmin(high,-v);
  }
  // Newton + Maclaurin upper bounds on e_n (E_n = L e_n)
  if(n>=2 && E_[n-1]>0){
    double En1=(double)E_[n-1]/L/binom_[t][n-1];
    double En2=(n-2==0)?1.0:(double)E_[n-2]/L/binom_[t][n-2];
    double emax=binom_[t][n]*En1*En1/En2;
    emax=fmin(emax, binom_[t][n]*pow(En1,(double)n/(n-1)));
    if(n%2==0) high=fmin(high,emax); else low=fmax(low,-emax);
  }
  long long Emin=1;
  long long Emax;
  if(n%2==0){ // c=e_n in (low,high)
    Emax=(long long)ceil(high*L-1e-7)-1;
    Emin=fmax(Emin,(long long)floor(low*L+1e-7)+1);
  } else {    // c=-e_n in (low,high) => e_n in (-high,-low)
    Emax=(long long)ceil(-low*L-1e-7)-1;
    Emin=fmax(Emin,(long long)floor(-high*L+1e-7)+1);
  }
  if(n<=3){ if(Emin<elo[n])Emin=elo[n]; if(ehi[n]&&Emax>ehi[n])Emax=ehi[n]; }
  if(n==t && Emin < (long long)cur_q0_floor) Emin = (long long)cur_q0_floor;

  double req0 = cur_q0_floor / L - 1e-9;
  double req4 = cur_q4_floor / L - 1e-9;

  for(long long E=Emin;E<=Emax;E++){
    if(n==t && mode==MODE_B0 && (E&1)) continue;
    E_[n]=E;
    double c=((n%2==0)?1.0:-1.0)*((double)E/L);
    double Ewn=0.0;

    // --- Pre-root-finding exact in-tree prunes (n >= 2) ---
    if(n>=2){
      // 1. y future-product bound on |Q(0)| = L*e_t(y) >= cur_q0_floor
      double En = (double)E / L / binom_[t][n];
      double En1 = (double)E_[n-1] / L / binom_[t][n-1];
      double Q0_max = (n<t) ? (L * En * pow_int(En / En1, t - n)) : (double)E;
      if(Q0_max < cur_q0_floor - 1e-12) continue;

      // 2. Exact __int128 w = 4 - y symmetric polynomial EW_n = L * e_n(w)
      __int128 ew_int = 0;
      for(int i=0;i<=n;i++){
        __int128 term = ibinom_[t-i][n-i] * ipow4_[n-i] * (__int128)E_[i];
        if(i&1) ew_int -= term; else ew_int += term;
      }
      if(ew_int < 1) continue;
      if(n==t && mode==MODE_B0 && (ew_int & 1)) continue;
      EW_[n] = ew_int;
      Ewn = (double)ew_int / L / binom_[t][n];
      double Ewn1 = (double)EW_[n-1] / L / binom_[t][n-1];
      double Ewn2 = (n==2) ? 1.0 : ((double)EW_[n-2] / L / binom_[t][n-2]);
      if(Ewn > Ewn1 * Ewn1 / Ewn2 + 1e-12) continue;
      double Q4_max = (n<t) ? (L * Ewn * pow_int(Ewn / Ewn1, t - n)) : ((double)ew_int);
      if(Q4_max < cur_q4_floor - 1e-12) continue;

      // 3. Variance V, Schur [0,4] disc cap, and shifted u = 2 - y magnitude + tail bounds
      __int128 au_sum = 0;
      for(int i=0;i<=n;i++){
        __int128 term = ibinom_[t-i][n-i] * ipow2_[n-i] * (__int128)E_[i];
        if(i&1) au_sum -= term; else au_sum += term;
      }
      AU_[n] = (n&1) ? -au_sum : au_sum; // exact L * a_n(u)
      if(n==2){
        double e1 = (double)E_[1] / L;
        double e2 = (double)E / L;
        double V = ((double)(t - 1) / t) * e1 * e1 - 2.0 * e2;
        double Qsum = 4.0*t - 4.0*e1 + e1*e1 - 2.0*e2;
        if(V <= 1e-12 || Qsum <= 1e-12) continue;
        double log_disc_unit = fmin(m_pairs*log(V) + herm_const, schur04_log);
        cur_log_disc_max = (2*t - 2)*logL + log_disc_unit;
        double qm = sqrt(Qsum / t);
        double qp = 1.0;
        for(int j=0;j<=t;j++){ u_mag_[j] = binom_[t][j] * qp; qp *= qm; }
        double acc = 0.0;
        for(int j=t;j>=0;j--){ u_tail_[j] = acc; acc += u_mag_[j] * pow2_[t - j]; }
      } else {
        double abs_au = fabs((double)AU_[n]) / L;
        if(abs_au > u_mag_[n] + 1e-6) continue;
      }
      // Symmetric u-space tail prunes: h(2)=|Q(0)|/L >= q0_floor/L and (-1)^t h(-2)=|Q(4)|/L >= q4_floor/L
      if(n < t){
        double ph2 = 0.0, ph4 = 0.0;
        for(int j=0;j<=n;j++){
          double aj = (double)AU_[j] / L;
          double w2 = pow2_[t - j];
          ph2 += aj * w2;
          ph4 += ((j&1) ? -aj : aj) * w2;
        }
        if(ph2 + u_tail_[n] < req0 || ph4 + u_tail_[n] < req4) continue;
      }

      // 4. Exact in-tree whole_lb AM-GM prune (Schur-Hermite + Schur [0,4], and EXACT disc at n==t!)
      if(mode!=MODE_RAW){
        double log_disc_use = cur_log_disc_max;
        if(n == t){
          // Exact algebraic identity: disc(f) = t^t * prod_{i=0}^{t-2} |f(r_i)|, where f(r_i) = hv[i] + c!
          double ld = (2*t - 2)*logL + t_log_t;
          int degen = 0;
          for(int i=0;i<k;i++){
            double fv = fabs(hv[i] + c);
            if(fv < 1e-13){ degen = 1; break; }
            ld += log(fv);
          }
          if(!degen && ld < log_disc_use) log_disc_use = ld;
        }
        double lb = mode_whole_lb(log_disc_use, Q0_max, Q4_max);
        // Conservative relative margin 1e-7 at n==t (float hv[i]+c) vs 1e-9 at n<t
        double margin = (n == t) ? (1.0 + 1e-7) : (1.0 + 1e-9);
        if(lb > cur_F0 * margin) continue;
      }

      // At n == t, c in (low, high) and E >= 1 and EW_[t] >= 1 ALREADY guarantee
      // strict sign alternation at 0, roots[0..t-2], 4 => t distinct roots in (0,4)!
      // Skip all t Newton root-finding loops at the leaf level!
      if(n == t){
        // Verify strict sign alternation against cached hv[i] + c (guard against float margin edge)
        int ok_leaf = 1;
        for(int i=0;i<k;i++){
          double fv = hv[i] + c;
          if((t - (i+1)) % 2 == 0){ if(fv <= 1e-13){ ok_leaf=0; break; } }
          else                    { if(fv >= -1e-13){ ok_leaf=0; break; } }
        }
        if(ok_leaf){
          nodes[t]++;
          emit_solution();
        }
        continue;
      }
    }

    double gnew[64]; memcpy(gnew,h,sizeof(double)*(n+1)); gnew[n]=c;
    double rr[64]; int ok=1;
    for(int i=0;i<n;i++){
      double lo=(i==0?0.0:roots[i-1]);
      double hi=(i<k?roots[i]:4.0);
      double flo=(i==0) ? c : (hv[i-1] + c);
      double fhi=(i<k)  ? (hv[i] + c) : ((n>=2) ? Ewn : eval_poly(gnew,n,4.0));
      if(flo==0||fhi==0||(flo>0)==(fhi>0)){ ok=0; break; }
      double x=(lo+hi)/2;
      for(int it=0;it<40 && hi-lo>1e-12;it++){
        double fm=0,fp=0;
        for(int ii=0;ii<=n;ii++){ fp=fp*x+fm; fm=fm*x+gnew[ii]; }
        if((fm>0)==(flo>0)){ lo=x; flo=fm; } else hi=x;
        double xn=(fp!=0)?x-fm/fp:(lo+hi)/2;
        if(xn<=lo||xn>=hi) xn=(lo+hi)/2;
        x=xn;
      }
      rr[i]=(lo+hi)/2;
    }
    if(ok){
      if(rr[n-1]>=4.0-1e-10) ok=0;
      for(int i=1;i<n;i++) if(rr[i]-rr[i-1]<1e-8) ok=0;
    }
    if(ok) rec(n,gnew,rr);
  }
}

int main(int argc,char**argv){
  t=atoi(argv[1]); L=atoi(argv[2]);
  ceiling=(double)atoll(argv[3])/(double)atoll(argv[4]);
  if(argc==6) max_nodes=atoll(argv[5]);
  if(argc>=11){ for(int k=1;k<=3;k++){ elo[k]=atoll(argv[3+2*k]); ehi[k]=atoll(argv[4+2*k]); } }
  { const char *mv=getenv("ENUM_Q_MODE");
    if(mv && mv[0]){
      if(strcmp(mv,"A0")==0) mode=MODE_A0;
      else if(strcmp(mv,"A1")==0) mode=MODE_A1;
      else if(strcmp(mv,"B0")==0) mode=MODE_B0;
      else if(strcmp(mv,"B1")==0) mode=MODE_B1;
      else if(strcmp(mv,"A1B0")==0) mode=MODE_A1B0;
      else mode=MODE_RAW;
    }
    const char *tk=getenv("ENUM_Q_TRACE");
    if(tk && tk[0]) trace_k = atoi(tk);
  }
  start_time=time(NULL);
  logL = log((double)L);
  m_pairs = t * (t - 1) / 2;
  t_log_t = (t >= 1) ? ((double)t * log((double)t)) : 0.0;
  if(t >= 2){
    double s=0.0;
    for(int j=1;j<=t;j++) s += (double)j * log((double)j);
    herm_const = s - (double)m_pairs * log((double)t * (t - 1));
    // Exact Schur (1918) max of log prod_{i<j}(y_i - y_j)^2 on [0, 4]
    double ls = (double)t * (t - 1) * log(2.0);
    for(int k=2;k<=t;k++){
      ls += (double)k * log((double)k)
          + (k > 2 ? (double)(k - 2) * log((double)(k - 2)) : 0.0)
          - (double)(2*k - 3) * log((double)(2*k - 3));
    }
    schur04_log = ls;
  }
  for(int i=0;i<64;i++){
    binom_[i][0]=binom_[i][i]=1;
    ibinom_[i][0]=ibinom_[i][i]=1;
    pow2_[i] = pow(2.0, i);
    for(int j=1;j<i;j++){
      binom_[i][j]=binom_[i-1][j-1]+binom_[i-1][j];
      ibinom_[i][j]=ibinom_[i-1][j-1]+ibinom_[i-1][j];
    }
  }
  ipow4_[0]=1; ipow2_[0]=1;
  for(int i=1;i<60;i++){ ipow4_[i]=ipow4_[i-1]*4; ipow2_[i]=ipow2_[i-1]*2; }
  E_[0]=L; EW_[0]=L; AU_[0]=L;

  // Elementary AM-GM lower bound on E1: sum y_j >= t * (q_floor / L)^(1/t)
  double base_q_floor = (mode==MODE_B0) ? 2.0 : 1.0;
  long long e1_amgm_base = (long long)ceil((double)t * L * pow(base_q_floor / L, 1.0 / t) - 1e-9);
  if(e1_amgm_base < 1) e1_amgm_base = 1;
  long long e1_start = (elo[1] > e1_amgm_base) ? elo[1] : e1_amgm_base;

  for(long long E1=e1_start; (double)E1/L < ceiling-1e-12 && (!ehi[1]||E1<=ehi[1]); E1++){
    double S=(double)E1/L;
    if(S>=4.0*t) break;
    E_[1]=E1;
    EW_[1]=(__int128)4*t*L - (__int128)E1;
    AU_[1]=(__int128)E1 - (__int128)2*t*L; // a_1(u) = -T = e_1(y) - 2t

    cur_q0_floor = base_q_floor;
    cur_q4_floor = base_q_floor;
    if(mode!=MODE_RAW){
      int is_A = (mode==MODE_A0 || mode==MODE_A1 || mode==MODE_A1B0);
      int delta = (mode==MODE_A1 || mode==MODE_B1 || mode==MODE_A1B0) ? 1 : 0;
      long long a1 = 2LL*t*L - E1 + (delta ? L : 0);
      cur_F0 = 2.0*(double)a1/((double)L*L) - (is_A ? 2.0*(trace_k+1) : 2.0*trace_k)/L - 1.0;
      if(cur_F0 <= 0.0) continue;
      // Exact F0-coupled integer floors on |Q(0)| and |Q(4)| from extra_min < F0:
      if(mode==MODE_B1){
        double q0f = floor(1.0 / (cur_F0 * (1.0 + 1e-9))) + 1.0;
        if(q0f > cur_q0_floor) cur_q0_floor = q0f;
      } else if(mode==MODE_A0){
        double q4f = floor(1.0 / (cur_F0 * (1.0 + 1e-9))) + 1.0;
        if(q4f > cur_q4_floor) cur_q4_floor = q4f;
      } else if(mode==MODE_A1){
        double qf = floor(0.5 / (cur_F0 * (1.0 + 1e-9))) + 1.0;
        if(qf > cur_q0_floor) cur_q0_floor = qf;
        if(qf > cur_q4_floor) cur_q4_floor = qf;
      } else if(mode==MODE_A1B0){
        // Safe for BOTH A1 (0.5/Q < F0) and B0 (Q >= 2): take min(A1_floor, 2)
        double qfA = floor(0.5 / (cur_F0 * (1.0 + 1e-9))) + 1.0;
        double qf = fmin(qfA, 2.0);
        if(qf > cur_q0_floor) cur_q0_floor = qf;
        if(qf > cur_q4_floor) cur_q4_floor = qf;
      }
      // Re-check AM-GM E1 and EW1 with tightened cur_q0_floor / cur_q4_floor
      long long e1_min_f0 = (long long)ceil((double)t * L * pow(cur_q0_floor / L, 1.0 / t) - 1e-9);
      long long ew1_min_f0 = (long long)ceil((double)t * L * pow(cur_q4_floor / L, 1.0 / t) - 1e-9);
      if(E1 < e1_min_f0 || EW_[1] < ew1_min_f0) continue;
    } else {
      if(EW_[1] < e1_amgm_base) continue;
    }

    double g[2]={(double)t,-S}; double roots[1]={S/t};
    if(roots[0]>=4.0) continue;
    rec(1,g,roots);
  }
  long long tot=0; for(int k=1;k<=t;k++) tot+=nodes[k];
  fprintf(stderr,"t=%d L=%d ceiling=%.6f mode=%d solutions=%lld nodes_total=%lld elapsed=%lld nodes:",t,L,ceiling,mode,solutions,tot,(long long)(time(NULL)-start_time));
  for(int k=1;k<=t;k++) fprintf(stderr," %lld",nodes[k]);
  fprintf(stderr,"\n");
  return 0;
}
