// Exhaustive enumeration of core pairs (A,B), A,B<=N, with A*sigma(B) = k*B*sigma(A), 1<=k<=KMAX,
// gcd(A,B)<=64 and compat(A,B,h) for some wanted cell (h,k)  (condition (2) of proof.md).
// usage: pairsieve N KMAX wanted.txt out.txt     (wanted.txt: lines "h,k")
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <set>
using namespace std;
typedef uint64_t u64; typedef uint32_t u32;
static u32 *spf;
static inline u64 sigma(u32 n){
  u64 s=1;
  while(n>1){u32 p=spf[n]; u64 t=1,pw=1; while(n%p==0){n/=p;pw*=p;t+=pw;} s*=t;}
  return s;
}
static inline u64 gcd64(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static inline u64 mix(u64 x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static inline u64 key(u64 num,u64 den){u64 g=gcd64(num,den);num/=g;den/=g;return mix(num)*0x9E3779B97F4A7C15ULL ^ mix(den+0x1234567ULL);}
struct Rec{u64 h;u32 n;};
static bool compat(u64 A,u64 B,u64 h){
  u64 g=gcd64(A,B); if(h%g) return false; u64 a=A/g,b=B/g,H=h/g;
  if(gcd64(H,a*b)!=1) return false;
  return ((H+a+b)&1)==0;
}
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); int KMAX=atoi(argv[2]);
  set<pair<int,int>> wanted; { FILE*f=fopen(argv[3],"r"); int h,k; while(fscanf(f,"%d,%d",&h,&k)==2) wanted.insert({h,k}); fclose(f);}  
  FILE*out=fopen(argv[4],"w");
  spf=(u32*)calloc(N+1,4);
  for(u64 i=2;i<=N;i++) if(!spf[i]){ for(u64 j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i; }
  vector<Rec> R; R.reserve(N);
  for(u64 n=1;n<=N;n++){ R.push_back({key(sigma(n),n),(u32)n}); }
  sort(R.begin(),R.end(),[](const Rec&a,const Rec&b){return a.h<b.h;});
  fprintf(stderr,"sorted\n");
  u64 found=0;
  for(int k=1;k<=KMAX;k++){
    for(u64 A=1;A<=N;A++){
      u64 sA=sigma(A);
      u64 kk=key(sA*k,A);
      auto it=lower_bound(R.begin(),R.end(),kk,[](const Rec&a,u64 v){return a.h<v;});
      for(;it!=R.end()&&it->h==kk;++it){
        u64 B=it->n; if(B==A) continue;
        // exact check A*sigma(B) == k*B*sigma(A)
        unsigned __int128 l=(unsigned __int128)A*sigma(B), r=(unsigned __int128)k*B*sA;
        if(l!=r) continue;
        u64 g=gcd64(A,B); if(g>64) continue;
        for(int h=g;h<=64;h+=g) if(wanted.count({h,k}) && compat(A,B,h)){ fprintf(out,"%llu %llu %d %d\n",(unsigned long long)A,(unsigned long long)B,k,h); found++; }
      }
    }
    fprintf(stderr,"k=%d done found=%llu\n",k,(unsigned long long)found); fflush(out);
  }
  fclose(out);
}
