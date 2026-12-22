// common.h -- shared helpers: Hasse-derivative CA check for split degree-12 polys over F_p.
// f = prod (x - r_i). Hasse derivative D^k f(a) = coeff of (x-a)^k in f = e_{12-k}(a - r_i)
// (valid in every characteristic). CA condition: for every k in [D,11] some root a has D^k f(a)=0.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64; typedef unsigned int u32;
static int P;
static const long long C12[13]={1,12,66,220,495,792,924,792,495,220,66,12,1};

// r sorted ascending, length 12. Returns 1 iff conditions k=D..11 all hold.
static int ca_check(const int *r,int D){
  int S=0; for(int i=0;i<12;i++) S+=r[i]; S%=P;
  int need=0; for(int k=D;k<=11;k++) need|=1<<k;
  int covered=0;
  if(D<=11){ // k=11 quick necessary test: c_11(a)=12a-S
    int ok=0; for(int i=0;i<12;i++){ if((12*r[i]-S)%P==0){ok=1;break;} } if(!ok) return 0; }
  for(int i=0;i<12;i++){
    if(i>0&&r[i]==r[i-1]) continue;
    int a=r[i]; int co[13]; co[0]=1; for(int k=1;k<13;k++)co[k]=0; int deg=0;
    for(int j=0;j<12;j++){
      int d=((a-r[j])%P+P)%P;
      for(int k=deg+1;k>=1;k--) co[k]=(co[k-1]+d*co[k])%P;
      co[0]=(d*co[0])%P; deg++;
    }
    for(int k=D;k<=11;k++) if(co[k]==0) covered|=1<<k;
    if((covered&need)==need) return 1;
  }
  return 0;
}
static int ipow(int a,int e){ long long r=1,b=a%P; while(e){ if(e&1)r=r*b%P; b=b*b%P; e>>=1;} return (int)r; }
static int inv(int a){ return ipow(a,P-2); }
static void sort12(int *v){ for(int i=1;i<12;i++){int x=v[i],j=i-1; while(j>=0&&v[j]>x){v[j+1]=v[j];j--;} v[j+1]=x;} }
static int cmp12(const int*a,const int*b){ for(int i=0;i<12;i++){ if(a[i]!=b[i]) return a[i]<b[i]?-1:1;} return 0; }
// power sum
static int psum(const int*r,int i){ long long s=0; for(int t=0;t<12;t++) s+=ipow(r[t],i); return (int)(s%P); }
