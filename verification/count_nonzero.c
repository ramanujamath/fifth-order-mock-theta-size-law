/* Counts admissible N and nonzero coefficients a_i(N) for N < 3*10^7, i = 0, 1,
   and computes the constant C of the paper. Needs about 1 GB of memory.
   gcc -O2 -o count_nonzero count_nonzero.c -lm && ./count_nonzero */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll; typedef unsigned u;
int main(){ int X=30000000; 
 for(int i=0;i<2;i++){ int c=i?9:1; int*a=calloc(X,4); int r1=i?3:1,r2=i?7:9;
  for(ll x=1;x<46000;x++){int q=x%10; if(q!=r1&&q!=r2)continue;
   for(ll y=0;10*y<x;y++){ll m=x*x-40*y*y; if((m-c)%40)continue; ll N=(m-c)/40; if(N<X) a[N]+=(q==r1?1:-1)*(y&1?-1:1)*(y?2:1);}}
  u*R=malloc(4l*X); char*bad=calloc(X,1),*k=calloc(X,1); for(int n=0;n<X;n++)R[n]=40u*n+c;
  char*s=calloc(35000,1);
  for(int p=2;p<35000;p++){ if(s[p])continue; for(int z=2*p;z<35000;z+=p)s[z]=1; if(p==2||p==5)continue;
   ll e=1,b=10%p; for(int q=(p-1)/2;q;q>>=1){if(q&1)e=e*b%p;b=b*b%p;} int in=e!=1;
   int n0=0; while((40ll*n0+c)%p)n0++;
   for(ll n=n0;n<X;n+=p){int v=0;while(R[n]%p==0)R[n]/=p,v++; if(in){if(v&1)bad[n]=1;} else k[n]++;}}
  ll adm=0,nz=0,viol=0; ll ka[20]={0},kz[20]={0}; double kl[20]={0}; ll ad[8]={0};
  for(int n=0;n<X;n++){ if(R[n]>1){ll p=R[n],e=1,b=10; for(ll q=(p-1)/2;q;q>>=1){if(q&1)e=e*b%p;b=b*b%p;} if(e!=1)bad[n]=1; else k[n]++;}
   if(bad[n]){if(a[n])viol++;continue;} adm++; ka[k[n]]++; if(a[n]){nz++;kz[k[n]]++;kl[k[n]]+=log(abs(a[n]));}
   if(n==299999||n==2999999||n==X-1)printf(" N<%d adm %lld nz %lld\n",n+1,adm,nz);}
  printf("i=%d adm=%lld nonzero=%lld nonadm-with-nonzero=%lld\n",i,adm,nz,viol);
  for(int q=0;q<10;q++)if(ka[q])printf("  k=%d adm=%lld frac nz=%.4f mean log|a| (nz)=%.3f\n",q,ka[q],(double)kz[q]/ka[q],kl[q]/kz[q]);
 }
 // constant C
 int M=100000000; char*s=calloc(M,1); double pr=1; for(ll p=2;p<M;p++){if(s[p])continue; for(ll z=p*p;z<M;z+=p)s[z]=1; if(p==2||p==5||p>2000000)continue;
  ll e=1,b=10%p; for(ll q=(p-1)/2;q;q>>=1){if(q&1)e=e*b%p;b=b*b%p;} if(e!=1)pr/=1-1.0/p/p;}
 double L1=4*log(3+sqrt(10))/sqrt(40); double C=5/sqrt(M_PI)*sqrt(.4*L1*pr); printf("L1=%.6f C=%.6f  C X/sqrt(log 40X)=%.0f\n",L1,C,C*X/sqrt(log(40.*X)));
}
