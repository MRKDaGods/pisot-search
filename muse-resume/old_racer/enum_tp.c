#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
int m; double S; int require_neg;
long long nodes[64]={0}, solutions=0, pruned_laguerre=0;
double bounds_[64]; double binom_[64][64];
long long e_[64];
time_t start_time; long long top_total=0, top_done=0; int top_k=2;
const char *progress_path=NULL;
static inline double eval_poly(double *g,int deg,double x){
  double v=0; for(int i=0;i<=deg;i++) v=v*x+g[i]; return v;
}
void write_progress(const char *stage){
  if(!progress_path) return;
  FILE *f=fopen(progress_path,"w"); if(!f) return;
  fprintf(f,"stage=%s\nm=%d\nS=%.0f\nrequire_f4_neg=%d\nelapsed_sec=%lld\ntop_branches_done=%lld\ntop_branches_total=%lld\nsolutions_superset=%lld\nnodes=",stage,m,S,require_neg,(long long)(time(NULL)-start_time),top_done,top_total,solutions);
  for(int k=1;k<=m;k++) fprintf(f,"%s%lld",k>1?",":"",nodes[k]);
  fprintf(f,"\n");
  fclose(f);
}
void rec(int k,double *g,double *roots){
  nodes[k]++;
  if(k==m){
    if(require_neg && eval_poly(g,m,4.0)>=0) return;
    solutions++; return;
  }
  if(k>=2 && roots[k-2]>=4.0) return;
  int n=k+1;
  double h[64]={0};
  for(int i=0;i<=k;i++){
    int power=k-i;
    h[i]=(m-k)*g[i]/(power+1);
  }
  double low=-1e100, high=1e100;
  if(n%2==0) low=fmax(low,0.0); else high=fmin(high,0.0);
  for(int i=1;i<=k;i++){
    double v=eval_poly(h,n,roots[i-1]);
    if((n-i)%2==0) low=fmax(low,-v); else high=fmin(high,-v);
  }
  low=fmax(low,-bounds_[n]); high=fmin(high,bounds_[n]);
  // Newton inequality upper bound for e_n: E_n <= E_{n-1}^2/E_{n-2}, for n>=2
  if(n>=2 && e_[n-1]>0){
    double En1=(double)e_[n-1]/binom_[m][n-1];
    double En2=(n-2==0)?1.0:(double)e_[n-2]/binom_[m][n-2];
    double emax=binom_[m][n]*En1*En1/En2;
    if(n%2==0) high=fmin(high,emax); else low=fmax(low,-emax);
  }
  // Laguerre inequalities at sample points, linear in c
  for(int ti=0;ti<=8;ti++){
    double t=ti*0.5;
    double hv=0,hp=0,hpp=0;
    for(int i=0;i<=n;i++){ hpp=hpp*t+hp; hp=hp*t+hv; hv=hv*t+h[i]; }
    hpp*=2;
    // (n-1)hp^2 - n(hv+c)hpp >=0
    double A=-n*hpp;
    double B=(n-1)*hp*hp-n*hv*hpp;
    if(A>1e-12) low=fmax(low,-B/A);
    else if(A<-1e-12) high=fmin(high,-B/A);
    else if(B<0){ pruned_laguerre++; return; }
  }
  // At most one root >4: derivative sign changes at 4
  {
    double deriv[64]; int signs[64];
    // deriv[j]=h^{(j)}(4), j=1..n (c only affects j=0)
    {
      double coef[64]; memcpy(coef,h,sizeof(double)*(n+1));
      // Taylor shift: coef[n-j] becomes h^{(j)}(4)/j!
      for(int j=0;j<=n;j++){
        for(int i=1;i<=n-j;i++) coef[i]+=4.0*coef[i-1];
      }
      for(int j=1;j<=n;j++){ deriv[j]=coef[n-j]; signs[j]=(deriv[j]>0)-(deriv[j]<0); }
    }
    int changes=0;
    for(int j=1;j<n;j++) if(signs[j]!=0 && signs[j+1]!=0 && signs[j]!=signs[j+1]) changes++;
    if(changes>1) return;
    double h4=eval_poly(h,n,4.0);
    if(changes==1){
      // sign(h4+c) must equal signs[1] (or zero) to avoid extra change
      if(signs[1]>0) low=fmax(low,-h4); else if(signs[1]<0) high=fmin(high,-h4);
    }
  }
  long long cmin=(long long)floor(low+1e-7)+1;
  long long cmax=(long long)ceil(high-1e-7)-1;
  if(k+1==top_k) top_total=cmax-cmin+1;
  for(long long c=cmin;c<=cmax;c++){
    if(c==0) continue;
    e_[n]= llabs(c);
    double gnew[64]; memcpy(gnew,h,sizeof(double)*(n+1)); gnew[n]=(double)c;
    double rr[64];
    double upper=n*S/m;
    int ok=1;
    for(int i=0;i<n;i++){
      double lo=(i==0?0.0:roots[i-1]);
      double hi=(i<k?roots[i]:upper);
      double flo=eval_poly(gnew,n,lo);
      double fhi=eval_poly(gnew,n,hi);
      if(flo==0 || fhi==0 || (flo>0)==(fhi>0)){ ok=0; break; }
      double x=(lo+hi)/2;
      for(int it=0;it<30 && hi-lo>1e-12;it++){
        double fm=0,fp=0;
        for(int i=0;i<=n;i++){ fp=fp*x+fm; fm=fm*x+gnew[i]; }
        if((fm>0)==(flo>0)){ lo=x; flo=fm; } else hi=x;
        double xn=(fp!=0)?x-fm/fp:(lo+hi)/2;
        if(xn<=lo || xn>=hi) xn=(lo+hi)/2;
        x=xn;
      }
      rr[i]=(lo+hi)/2;
    }
    if(ok){
      if(n>=2 && rr[n-2]>=4.0-1e-10) ok=0;
      for(int i=1;i<n;i++) if(rr[i]-rr[i-1]<1e-8) ok=0;
    }
    if(ok) rec(n,gnew,rr);
    if(n==top_k){ top_done++; write_progress("running"); }
  }
}
int main(int argc,char**argv){
  m=atoi(argv[1]); S=strtod(argv[2],NULL); require_neg=atoi(argv[3]);
  if(argc>4) progress_path=argv[4];
  start_time=time(NULL);
  for(int i=0;i<64;i++){ binom_[i][0]=binom_[i][i]=1; for(int j=1;j<i;j++) binom_[i][j]=binom_[i-1][j-1]+binom_[i-1][j]; }
  for(int k=0;k<=m;k++) bounds_[k]=binom_[m][k]*pow(S/m,k);
  e_[0]=1; e_[1]=(long long)S;
  double g[2]={(double)m,-S}; double roots[1]={S/m};
  write_progress("starting");
  rec(1,g,roots);
  write_progress("done");
  printf("m=%d S=%.0f req=%d solutions_superset=%lld elapsed=%lld nodes:",m,S,require_neg,solutions,(long long)(time(NULL)-start_time));
  for(int k=1;k<=m;k++) printf(" %lld",nodes[k]);
  printf("\n");
  return 0;
}
