// Enumerate totally positive Q(y)=L*prod(y-y_j), roots in (0,4), integer coeffs,
// root sum e1 < ceiling.  Derivative chain on monic f=Q/L; e_k in (1/L)Z.
// Usage: enum_q t L ceiling_num ceiling_den [max_nodes]
//        enum_q t L ceiling_num ceiling_den e1lo e1hi e2lo e2hi e3lo e3hi
// Prefix ranges on E_k=L*e_k (k=1,2,3); hi=0 means unbounded.
// Subtasks with disjoint prefix ranges partition the full Q set exactly.
// Output: one line per Q: integer coefficients L, -L e1, L e2, ... (descending)
// Stderr: nodes by level, solutions, elapsed.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
int t, L;
double ceiling;
long long nodes[64]={0}, solutions=0, max_nodes=0;
double binom_[64][64];
long long E_[64]; // E_k = L*e_k integer
long long elo[4]={0,1,1,1}, ehi[4]={0,0,0,0}; // prefix ranges, hi=0=inf
time_t start_time;
static inline double eval_poly(double *g,int deg,double x){
  double v=0; for(int i=0;i<=deg;i++) v=v*x+g[i]; return v;
}
void rec(int k,double *g,double *roots){
  nodes[k]++;
  if(max_nodes && nodes[k]>max_nodes) return;
  // future product: E_t >= 1/L  (since |Q(0)|>=1 integer)
  if(k>=2 && k<t){
    double Ek=(double)E_[k]/L/binom_[t][k];
    double Ek1=(double)E_[k-1]/L/binom_[t][k-1];
    if(Ek1>0){
      double rho=Ek/Ek1;
      if(Ek*pow(rho,t-k) < 1.0/L - 1e-12) return;
    }
  }
  if(k==t){
    if(roots[t-1]>=4.0-1e-10) return;
    solutions++;
    for(int i=0;i<=t;i++){
      long long c = (i==0)? L : ((i%2)? -E_[i] : E_[i]);
      printf("%s%lld", i?" ":"", c);
    }
    printf("\n"); fflush(stdout);
    return;
  }
  int n=k+1;
  double h[64]={0};
  for(int i=0;i<=k;i++) h[i]=(t-k)*g[i]/(k-i+1);
  double low=-1e100, high=1e100;
  if(n%2==0) low=fmax(low,0.0); else high=fmin(high,0.0);
  for(int i=1;i<=k;i++){
    double v=eval_poly(h,n,roots[i-1]);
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
  // all roots <4: if g_k has root >4 impossible here (roots<4 enforced),
  // second-largest root of g_{k+1} < largest root of g_k <4 automatically;
  // largest root <4 enforced by bracket hi=4 sign test below.
  // c = (-1)^n e_n, e_n = E_n/L, E_n>=1 integer (coeff nonzero: roots>0)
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
  for(long long E=Emin;E<=Emax;E++){
    double c=((n%2==0)?1.0:-1.0)*((double)E/L);
    E_[n]=E;
    double gnew[64]; memcpy(gnew,h,sizeof(double)*(n+1)); gnew[n]=c;
    double rr[64]; int ok=1;
    for(int i=0;i<n;i++){
      double lo=(i==0?0.0:roots[i-1]);
      double hi=(i<k?roots[i]:4.0);
      double flo=eval_poly(gnew,n,lo), fhi=eval_poly(gnew,n,hi);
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
  start_time=time(NULL);
  for(int i=0;i<64;i++){ binom_[i][0]=binom_[i][i]=1; for(int j=1;j<i;j++) binom_[i][j]=binom_[i-1][j-1]+binom_[i-1][j]; }
  // e1 = E1/L, 0<e1<ceiling, also each root<4 => e1<4t automatically if ceiling<=4t
  for(long long E1=elo[1]; (double)E1/L < ceiling-1e-12 && (!ehi[1]||E1<=ehi[1]); E1++){
    double S=(double)E1/L;
    if(S>=4.0*t) break;
    E_[1]=E1;
    double g[2]={(double)t,-S}; double roots[1]={S/t};
    if(roots[0]>=4.0) continue;
    if(t==1){ rec(1,g,roots); }
    else rec(1,g,roots);
  }
  long long tot=0; for(int k=1;k<=t;k++) tot+=nodes[k];
  fprintf(stderr,"t=%d L=%d ceiling=%.6f solutions=%lld nodes_total=%lld elapsed=%lld nodes:",t,L,ceiling,solutions,tot,(long long)(time(NULL)-start_time));
  for(int k=1;k<=t;k++) fprintf(stderr," %lld",nodes[k]);
  fprintf(stderr,"\n");
  return 0;
}
