#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
// Enumerate h(u)=prod(u-u_i), u_i=2-r_i, integer coefficients a_j,
// a_1=-T where T=sum u_i=2m-S. Roots: all u_i<2, at least m-1 roots >-2,
// distinct real. require_neg: f(4)=(-1)^m h(-2)<0.
int m; long long T; int require_neg;
long long nodes[64]={0}, solutions=0;
double binom_[64][64];
long long a_[64];
time_t start_time;
int a2_lo=-1000000000, a2_hi=1000000000;
long long prefix_[64]; int prefix_len=0; int list_depth=0;
int use_h2_prune=1; int use_sv=0; double root_tol=1e-10; int use_newton=1; int use_future=1; int use_mag=1;
const char *candidates_path=NULL;
static inline double eval_poly(double *g,int deg,double x){
  double v=0; for(int i=0;i<=deg;i++) v=v*x+g[i]; return v;
}
static inline double pow_int(double x,int p){
  double r=1.0; while(p>0){ if(p&1) r*=x; x*=x; p>>=1; } return r;
}
double Qsum; double pow2_[64]; double mag_n[64]; double tail_bound_[64];
long long total_nodes=0;
void rec(int k,double *g,double *roots){
  nodes[k]++; total_nodes++;
  if(use_sv && k>=4){
    // power sums p_j=sum u_i^j for j<=k from a_1..a_k
    double p[64]={0}; p[0]=m;
    for(int j=1;j<=k;j++){
      double sum=0;
      for(int i=1;i<j;i++){ double ei=((i%2)?-1.0:1.0)*a_[i]; sum+=((i%2)?1.0:-1.0)*ei*p[j-i]; }
      // p_j = sum_{i=1}^{j-1} (-1)^{i-1} e_i p_{j-i} + (-1)^{j-1} j e_j ; e_i=(-1)^i a_i
      // (-1)^{i-1}e_i = -a_i
      sum=0; for(int i=1;i<j;i++) sum+=-(double)a_[i]*p[j-i];
      sum+=((j%2)?1.0:-1.0)*j*(((j%2)?-1.0:1.0)*a_[j]);
      p[j]=sum;
    }
    int K=k/2;
    double ev[64]={0}; ev[0]=1;
    for(int j=1;j<=K;j++){
      double sum=0; for(int i=1;i<=j;i++) sum+=((i%2)?1.0:-1.0)*ev[j-i]*p[2*i];
      ev[j]=sum/j;
      if(ev[j]<=-1e-6) return; // e_j(u^2)>0 for j<m
    }
    double es[64]={0};
    for(int j=0;j<=K;j++){
      double sum=0; for(int i=0;i<=j;i++) sum+=binom_[m-i][j-i]*pow(4.0,j-i)*((i%2)?-1.0:1.0)*ev[i];
      es[j]=sum;
    }
    for(int j=1;j<K;j++){
      double Ev=ev[j]/binom_[m][j], Ev1=ev[j-1]/binom_[m][j-1], Ev2=ev[j+1]/binom_[m][j+1];
      if(Ev*Ev < Ev1*Ev2-1e-9) return;
      double Es=es[j]/binom_[m][j], Es1=es[j-1]/binom_[m][j-1], Es2=es[j+1]/binom_[m][j+1];
      if(Es*Es < Es1*Es2-1e-9) return;
    }
  }
  if(list_depth && k==list_depth){
    for(int i=2;i<=k;i++) printf("%s%lld",i>2?" ":"",a_[i]);
    printf("\n"); return;
  }
  if(k==m){
    double h2=eval_poly(g,m,2.0);
    if(h2<0.5) return;
    if(require_neg){
      double f4=((m%2)?-1.0:1.0)*eval_poly(g,m,-2.0);
      if(f4>=-0.5) return;
    }
    solutions++;
    if(candidates_path){ FILE *cf=fopen(candidates_path,"a"); if(cf){ for(int i=1;i<=m;i++){ long long ei=0; for(int j=0;j<=i;j++) ei+=(long long)(binom_[m-j][i-j]*pow2_[i-j])*(j==0?1:a_[j]); fprintf(cf,"%s%lld",i>1?" ":"",ei); } fprintf(cf,"\n"); fclose(cf);} }
    return;
  }
  int n=k+1;
  double h[64]={0};
  for(int j=0;j<=k;j++) h[j]=binom_[m-j][n-j]*(double)a_[j];
  double low=-1e100, high=1e100;
  for(int i=1;i<=k;i++){
    double v=eval_poly(h,n,roots[i-1]);
    if((n-i)%2==0) low=fmax(low,-v); else high=fmin(high,-v);
  }
  low=fmax(low,-eval_poly(h,n,2.0));
  if(k>=1 && roots[0]<-2.0){
    double v=eval_poly(h,n,-2.0);
    if(k%2==0) low=fmax(low,-v); else high=fmin(high,-v);
  }
  if(use_newton && n>=2){
    double En1=((n-1)%2?-1.0:1.0)*(double)a_[n-1]/binom_[m][n-1];
    double En2=(n-2==0)?1.0:(((n-2)%2?-1.0:1.0)*(double)a_[n-2]/binom_[m][n-2]);
    double C=1.0; // Newton: E_{n-1}^2 >= E_{n-2} E_n for normalized E
    if(En2!=0){
      double bound=En1*En1/(C*En2);
      double ebound=binom_[m][n]*bound;
      if(En2>0){ if(n%2==0) high=fmin(high,ebound+1e-6); else low=fmax(low,-ebound-1e-6); }
      else { if(n%2==0) low=fmax(low,ebound-1e-6); else high=fmin(high,-ebound+1e-6); }
    }
  }
  double mag=binom_[m][n]*pow2_[n];
  if(n>=3){
    double mag2=mag_n[n];
    if(mag2<mag) mag=mag2;
  }
  if(use_mag){ low=fmax(low,-mag-1e-6); high=fmin(high,mag+1e-6); }
  // e_n(r)=sum_{j=0}^n binom(m-j,n-j)2^{n-j}a_j > 0 (r_i>0)
  {
    double partial=0; for(int j=0;j<n;j++) partial+=binom_[m-j][n-j]*pow2_[n-j]*(double)a_[j];
    low=fmax(low,-partial); // c>-partial iff e_n(r)>=1 for integer c,partial
  }
  long long cmin=(long long)floor(low+1e-7)+1;
  long long cmax=(long long)ceil(high-1e-7)-1;
  if(n==2){ if(a2_lo>cmin)cmin=a2_lo; if(a2_hi<cmax)cmax=a2_hi; }
  if(n-2<prefix_len){ long long want=prefix_[n]; if(want<cmin||want>cmax) return; cmin=cmax=want; }
  double lower_bound=(double)(T-2*m+2)-1.0;
  for(long long c=cmin;c<=cmax;c++){
    a_[n]=c;
    if(n==2){
      Qsum=(double)T*T-2.0*(double)c;
      // Precompute mag_n[j] and tail_bound_[j] ONCE per a2 subtree (eliminates O(m) pow() per node)
      double qm=(Qsum>0.0)?sqrt(Qsum/m):0.0, qp=1.0;
      for(int j=0;j<=m;j++){ mag_n[j]=binom_[m][j]*qp; qp*=qm; }
      double acc=0.0;
      for(int j=m;j>=0;j--){ tail_bound_[j]=acc; acc+=mag_n[j]*pow2_[m-j]; }
    }
    // future-product prune in r coordinates
    if(use_future && n>=2){
      double er_n=0,er_n1=0;
      for(int j=0;j<=n;j++) er_n+=binom_[m-j][n-j]*pow2_[n-j]*(double)a_[j];
      for(int j=0;j<=n-1;j++) er_n1+=binom_[m-j][n-1-j]*pow2_[n-1-j]*(double)a_[j];
      if(er_n<0.5 || er_n1<0.5) continue;
      double Ek=er_n/binom_[m][n], Ek1=er_n1/binom_[m][n-1];
      if(Ek*pow_int(Ek/Ek1,m-n)<1.0-1e-9) continue;
    }
    if(use_h2_prune && n>=2){
      double partial=0; for(int j=0;j<=n;j++) partial+=(double)a_[j]*pow2_[m-j];
      if(partial+tail_bound_[n]<1.0-1e-9) continue;
      if(require_neg){
        // Exact symmetric f(4) = (-1)^m h(-2) = sum_{j=0}^m (-1)^j a_j 2^{m-j} <= -1
        double partial_f4=0;
        for(int j=0;j<=n;j++) partial_f4+=((j&1)?-1.0:1.0)*(double)a_[j]*pow2_[m-j];
        if(partial_f4-tail_bound_[n]>-1.0+1e-9) continue;
      }
    }
    double gnew[64]; memcpy(gnew,h,sizeof(double)*(n+1)); gnew[n]=(double)c;
    double rr[64]; int ok=1;
    for(int i=0;i<n;i++){
      double lo=(i==0?lower_bound:roots[i-1]);
      double hi=(i<k?roots[i]:2.0);
      double flo=eval_poly(gnew,n,lo);
      double fhi=eval_poly(gnew,n,hi);
      if(flo==0 || fhi==0 || (flo>0)==(fhi>0)){ ok=0; break; }
      double x=(lo+hi)/2;
      for(int it=0;it<30 && hi-lo>root_tol;it++){
        double fm=0,fp=0;
        for(int j=0;j<=n;j++){ fp=fp*x+fm; fm=fm*x+gnew[j]; }
        if((fm>0)==(flo>0)){ lo=x; flo=fm; } else hi=x;
        double xn=(fp!=0)?x-fm/fp:(lo+hi)/2;
        if(xn<=lo || xn>=hi) xn=(lo+hi)/2;
        x=xn;
      }
      rr[i]=(lo+hi)/2;
    }
    if(ok){
      if(n>=2 && rr[1]<=-2.0+1e-10) ok=0;
      if(rr[n-1]>=2.0-1e-10) ok=0;
      for(int i=1;i<n;i++) if(rr[i]-rr[i-1]<1e-8) ok=0;
    }
    if(ok) rec(n,gnew,rr);
  }
}
int main(int argc,char**argv){
  m=atoi(argv[1]); T=atoll(argv[2]); require_neg=atoi(argv[3]);
  const char *v;
  if((v=getenv("A2_LO"))) a2_lo=atoi(v);
  if((v=getenv("A2_HI"))) a2_hi=atoi(v);
  if((v=getenv("H2_PRUNE"))) use_h2_prune=atoi(v);
  if((v=getenv("NEWTON"))) use_newton=atoi(v);
  if((v=getenv("FUTURE"))) use_future=atoi(v);
  if((v=getenv("MAG"))) use_mag=atoi(v);
  if((v=getenv("SV_NEWTON"))) use_sv=atoi(v);
  if((v=getenv("ROOT_TOL"))) root_tol=strtod(v,NULL);
  candidates_path=getenv("CANDIDATES_PATH");
  if((v=getenv("LIST_DEPTH"))) list_depth=atoi(v);
  if((v=getenv("PREFIX"))){ char buf[1024]; strncpy(buf,v,sizeof(buf)-1); buf[sizeof(buf)-1]=0;
    char *tok=strtok(buf,","); while(tok && prefix_len<60){ prefix_[prefix_len+2]=atoll(tok); prefix_len++; tok=strtok(NULL,","); } }
  start_time=time(NULL);
  for(int i=0;i<64;i++){ binom_[i][0]=binom_[i][i]=1; for(int j=1;j<i;j++) binom_[i][j]=binom_[i-1][j-1]+binom_[i-1][j]; }
  for(int i=0;i<64;i++) pow2_[i]=pow(2.0,i);
  a_[0]=1; a_[1]=-T;
  double g[2]={(double)m,-(double)T}; double roots[1]={(double)T/m};
  rec(1,g,roots);
  if(!list_depth) printf("m=%d T=%lld req=%d solutions=%lld elapsed=%lld nodes:",m,T,require_neg,solutions,(long long)(time(NULL)-start_time));
  if(!list_depth){ for(int k=1;k<=m;k++) printf(" %lld",nodes[k]); printf("\n"); }
  return 0;
}
