// casas_search.c -- accelerated exact search, normalized split degree-12 Hasse Casas-Alvero over F_p, p>=13.
// Normalization (p>12 so 12!,C(12,j) invertible):
//  k=11 forces mean of roots to be a root: translate so sum r=0 and 0 in R.
//  Let j>=2 be first index with power sum P_j(R)!=0. Condition k=12-j forces a root a!=0 with a^j=kappa;
//  scale a->1. Normal form T_j: 0,1 in R, P_i=0 (i<j), P_j = j*C(12,j).
//  Enumerate R = {0,1} u M, |M|=10, by meet-in-the-middle on (P1,P2) (sorted split 5+5), then filter.
// usage: casas_search p D   (D=1 full CA; D>1 partial depth for validation, restricts to j<=12-D)
#include "common.h"
typedef struct { u64 el; u32 key; u32 next; } Ent;
int main(int argc,char**argv){
  P=atoi(argv[1]); int D=argc>2?atoi(argv[2]):1;
  int pw1[256],pw2[256],pw3[256],g3[256];
  for(int x=0;x<P;x++){ pw1[x]=x; pw2[x]=x*x%P; pw3[x]=pw2[x]*x%P; g3[x]=(int)((660LL*pw3[x]-1980LL*x)%P); if(g3[x]<0)g3[x]+=P; }
  // N entries = C(P+4,5)
  u64 NB=1; { u64 n=P+4; NB=n*(n-1)*(n-2)*(n-3)*(n-4)/120; }
  u64 cap=1; while(cap<2*NB) cap<<=1; int shift=0; while((1ULL<<shift)<cap)shift++; 
  Ent*tab=malloc(NB*sizeof(Ent)); u32*head=malloc(cap*sizeof(u32)); memset(head,0xff,cap*sizeof(u32));
  u64 ne=0;
  u64 n_m2=0,n_f2=0,n_c2=0,n_m3=0,n_f3=0,n_c3=0,n_sol=0,n_orb=0,n_solsum=0;
  int tgt2_1=(P-1)%P, tgt2_2=(131)%P, tgt3_2=(P-1)%P;
  int jmax=12-D;
  for(int m=P-1;m>=0;m--){
    // insert B with min = m
    for(int b2=m;b2<P;b2++)for(int b3=b2;b3<P;b3++)for(int b4=b3;b4<P;b4++)for(int b5=b4;b5<P;b5++){
      int q1=(m+b2+b3+b4+b5)%P, q2=(pw2[m]+pw2[b2]+pw2[b3]+pw2[b4]+pw2[b5])%P, q3=(pw3[m]+pw3[b2]+pw3[b3]+pw3[b4]+pw3[b5])%P;
      u32 key=q1*P+q2; u32 h=(u32)((key*2654435761u)>>(32-shift)); if(shift==0)h=0;
      Ent*e=&tab[ne]; e->el=(u64)m|((u64)b2<<8)|((u64)b3<<16)|((u64)b4<<24)|((u64)b5<<32)|((u64)q3<<40); e->key=key; e->next=head[h]; head[h]=(u32)ne; ne++;
    }
    // query with A having max = m
    for(int a1=0;a1<=m;a1++)for(int a2=a1;a2<=m;a2++)for(int a3=a2;a3<=m;a3++)for(int a4=a3;a4<=m;a4++){
      int q1=(a1+a2+a3+a4+m)%P, q2=(pw2[a1]+pw2[a2]+pw2[a3]+pw2[a4]+pw2[m])%P, q3=(pw3[a1]+pw3[a2]+pw3[a3]+pw3[a4]+pw3[m])%P;
      int A5[5]={a1,a2,a3,a4,m};
      for(int typ=0;typ<2;typ++){
        if(typ==0 && D>10) continue;
        if(typ==1 && jmax<3) continue;
        int t1=((typ==0?tgt2_1:tgt2_1)-q1)%P; if(t1<0)t1+=P;
        int t2=((typ==0?tgt2_2:tgt3_2)-q2)%P; if(t2<0)t2+=P;
        u32 key=t1*P+t2; u32 h=(u32)((key*2654435761u)>>(32-shift)); if(shift==0)h=0;
        for(u32 ei=head[h];ei!=0xffffffffu;ei=tab[ei].next){
          Ent*e=&tab[ei]; if(e->key!=key) continue;
          int q3B=(int)((e->el>>40)&0xff);
          int P3=(1+q3+q3B)%P;
          int R[12]; R[0]=0;R[1]=1; for(int i=0;i<5;i++)R[2+i]=A5[i]; for(int i=0;i<5;i++)R[7+i]=(int)((e->el>>(8*i))&0xff);
          int j;
          if(typ==0){
            n_m2++;
            if(D<=9){ // k=9 prefilter: need root a with 660a^3-1980a == P3
              int ok=0; for(int i=0;i<12;i++) if(g3[R[i]]==P3){ok=1;break;} if(!ok) continue; }
            n_f2++; j=2;
          } else {
            n_m3++;
            if(P3!=0 && P3!=660%P) continue;
            sort12(R);
            j=3; if(P3==0){ j=0; for(int i=4;i<=11;i++){ if(psum(R,i)!=0){j=i;break;} } if(j==0) continue; }
            if(j>jmax) continue;
            if(psum(R,j)!=(int)((j*C12[j])%P)) continue;
            n_f3++;
          }
          sort12(R);
          if(!ca_check(R,D)) continue;
          if(typ==0) n_c2++; else n_c3++;
          n_sol++;
          // orbit rep test: lambda^j=1 and lambda^{-1} in R ; R must be minimal
          int present[256]={0}; for(int i=0;i<12;i++)present[R[i]]=1;
          int isrep=1;
          for(int lam=1;lam<P&&isrep;lam++){ if(ipow(lam,j)!=1)continue; if(!present[inv(lam)])continue;
            int S[12]; for(int i=0;i<12;i++)S[i]=lam*R[i]%P; sort12(S); if(cmp12(S,R)<0) isrep=0; }
          if(!isrep) continue;
          int stab=0; int canon[12]; int have=0;
          for(int lam=1;lam<P;lam++){ int S[12]; for(int i=0;i<12;i++)S[i]=lam*R[i]%P; sort12(S);
            if(cmp12(S,R)==0)stab++; if(!have||cmp12(S,canon)<0){memcpy(canon,S,sizeof S);have=1;} }
          int osz=(P-1)/stab; n_orb++; n_solsum+=osz;
          printf("SOL p=%d j=%d size=%d stab=%d R=",P,j,osz,stab); for(int i=0;i<12;i++)printf("%d%s",R[i],i<11?",":""); 
          printf(" canon="); for(int i=0;i<12;i++)printf("%d%s",canon[i],i<11?",":""); printf("\n");
        }
      }
    }
  }
  printf("SUM p=%d D=%d tableB=%llu match_j2=%llu pass_k9filter_j2=%llu full_j2=%llu match_j3p=%llu pass_norm_j3p=%llu full_j3p=%llu raw_sol=%llu orbits=%llu total_tracezero_solutions=%llu\n",
    P,D,(unsigned long long)ne,(unsigned long long)n_m2,(unsigned long long)n_f2,(unsigned long long)n_c2,(unsigned long long)n_m3,(unsigned long long)n_f3,(unsigned long long)n_c3,(unsigned long long)n_sol,(unsigned long long)n_orb,(unsigned long long)n_solsum);
  return 0;
}
