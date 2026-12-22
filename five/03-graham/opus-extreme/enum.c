/* Enumerate ALL maximum cliques for Graham GCD problem at height H.
   Vertices: reduced p/q with q<p<=H. Edge u~v iff reduced height of u/v <= H.
   A clique of size H-1 plus the vertex 1 is an equality set of size H
   (normalized so min element = 1). Root greedy coloring certifies omega<=H-1.
   Output: one line per clique: "H k p1/q1 p2/q2 ..." (sorted by value).
   Usage: ./enum Hlo Hhi */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef uint64_t u64;
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int NV,W,H;
static int *P_,*Q_;
static u64 *ADJ;               /* NV x W */
static long long nodes,found;
static int stackv[2048];
#define ADJROW(i) (ADJ+(size_t)(i)*W)
static int popc(const u64*s){int c=0;for(int w=0;w<W;w++)c+=__builtin_popcountll(s[w]);return c;}
static int cmpval(const void*a,const void*b){int i=*(int*)a,j=*(int*)b;
  long long l=(long long)P_[i]*Q_[j],r=(long long)P_[j]*Q_[i];return l<r?-1:l>r;}
static int rootcolors;
static void emit(int k){
  int idx[2048];memcpy(idx,stackv,k*sizeof(int));qsort(idx,k,sizeof(int),cmpval);
  printf("%d %d",H,k);for(int i=0;i<k;i++)printf(" %d/%d",P_[idx[i]],Q_[idx[i]]);printf("\n");found++;
}
static void search(u64*P,int depth,int r){
  nodes++;
  if(r==0){emit(depth);return;}
  int cnt=popc(P); if(cnt<r)return;
  /* greedy sequential coloring */
  int *order=malloc(sizeof(int)*cnt),*col=malloc(sizeof(int)*cnt);int m=0,c=0;
  u64 *U=malloc(8*W),*Qs=malloc(8*W);memcpy(U,P,8*W);
  while(m<cnt){c++;memcpy(Qs,U,8*W);
    for(int w=0;w<W;w++)while(Qs[w]){int b=__builtin_ctzll(Qs[w]);int v=w*64+b;
      Qs[w]&=Qs[w]-1;U[w]&=~(1ULL<<b);
      const u64*a=ADJROW(v);for(int x=w;x<W;x++)Qs[x]&=~a[x];
      order[m]=v;col[m]=c;m++;}
  }
  if(depth==0)rootcolors=c;
  u64*NP=malloc(8*W);
  for(int t=cnt-1;t>=0;t--){
    if(col[t]<r)break;
    int v=order[t];const u64*a=ADJROW(v);
    for(int w=0;w<W;w++)NP[w]=P[w]&a[w];
    stackv[depth]=v;search(NP,depth+1,r-1);
    P[v>>6]&=~(1ULL<<(v&63));
  }
  free(NP);free(order);free(col);free(U);free(Qs);
}
int main(int argc,char**argv){
  int lo=atoi(argv[1]),hi=atoi(argv[2]);
  for(H=lo;H<=hi;H++){
    clock_t t0=clock();
    int cap=H*H;P_=malloc(4*cap);Q_=malloc(4*cap);NV=0;
    for(int p=2;p<=H;p++)for(int q=1;q<p;q++)if(gcd(p,q)==1){P_[NV]=p;Q_[NV]=q;NV++;}
    W=(NV+63)/64;if(W==0)W=1;ADJ=calloc((size_t)NV*W,8);long long E=0;
    for(int i=0;i<NV;i++)for(int j=i+1;j<NV;j++){
      long long a=(long long)P_[i]*Q_[j],b=(long long)Q_[i]*P_[j];
      long long g=(long long)gcd(P_[i],P_[j])*gcd(Q_[i],Q_[j]);
      long long h=(a>b?a:b)/g;
      if(h<=H){ADJ[(size_t)i*W+(j>>6)]|=1ULL<<(j&63);ADJ[(size_t)j*W+(i>>6)]|=1ULL<<(i&63);E++;}
    }
    u64*P=calloc(W,8);for(int i=0;i<NV;i++)P[i>>6]|=1ULL<<(i&63);
    nodes=found=0;rootcolors=0;
    /* also certify no clique of size H: search with r=H must find none -> covered by root coloring */
    search(P,0,H-1);
    double s=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"# H=%d V=%d E=%lld rootcolors=%d maxcliques=%lld nodes=%lld sec=%.3f\n",H,NV,E,rootcolors,found,nodes,s);
    printf("# H=%d V=%d E=%lld rootcolors=%d maxcliques=%lld nodes=%lld sec=%.3f\n",H,NV,E,rootcolors,found,nodes,s);
    fflush(stdout);
    free(P);free(ADJ);free(P_);free(Q_);
  }
}
