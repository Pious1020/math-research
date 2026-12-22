// Exhaustive test of the purely complement-side claim of induction/proof.md
// sections 5-6:
//   F any graph on N vertices with |E(F)| <= 2N-7, such that
//   (H1) no two leaves of F share their neighbour,
//   (H2) no F-edge with both endpoint degrees <= 4 lies in an F-triangle,
//   (H3) two distinct vertices of L={c<=3} have <=1 common neighbour, and
//        none if adjacent,
//   then F has two disjoint groups (section 4 definition) with no F-edge between.
// With FULL defined, (H2),(H3) are replaced by the full "no contraction (1)"
// condition (stronger hypothesis, so fewer graphs). Reads graph6 of F on stdin.
// Build: c++ -O2 -std=c++17 groups_exhaustive.cpp -o groups
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cstdint>
using Row = uint32_t;
static int pc(Row r){return __builtin_popcount(r);}
int main(int argc,char**argv){
    bool full = argc>1 && !strcmp(argv[1],"full");
    char line[256];
    long long total=0, hyp=0, bad=0;
    while (scanf("%255s",line)==1){
        int N=line[0]-63; ++total;
        Row a[32]={}; int k=0, m=0;
        for(int j=1;j<N;++j) for(int i=0;i<j;++i,++k)
            if(((line[1+k/6]-63)>>(5-k%6))&1){a[i]|=1u<<j;a[j]|=1u<<i;++m;}
        if (m>2*N-7) { fprintf(stderr,"edge count\n"); return 2; }
        int c[32]; for(int i=0;i<N;++i) c[i]=pc(a[i]);
        bool ok=true;
        // H1
        for(int u=0;u<N&&ok;++u) for(int v=u+1;v<N;++v)
            if(c[u]==1&&c[v]==1&&(a[u]&a[v])) {ok=false;break;}
        if(!ok) continue;
        if(full){
            for(int u=0;u<N&&ok;++u) for(int v=u+1;v<N;++v){
                int i=(a[u]>>v)&1, s=pc(a[u]&a[v]);
                if(i+s>=2 && c[u]+c[v]-2*i-s<=5){ok=false;break;}
            }
        } else {
            for(int u=0;u<N&&ok;++u) for(int v=u+1;v<N;++v){
                bool adj=(a[u]>>v)&1; int s=pc(a[u]&a[v]);
                if(adj && c[u]<=4 && c[v]<=4 && s>0){ok=false;break;}
                if(c[u]<=3 && c[v]<=3 && (s>=2 || (adj&&s>=1))){ok=false;break;}
            }
        }
        if(!ok) continue;
        ++hyp;
        // enumerate groups as bitmasks
        std::vector<Row> g;
        for(int v=0;v<N;++v) if(c[v]==0) g.push_back(1u<<v);
        for(int u=0;u<N;++u) for(int v=u+1;v<N;++v){
            bool adj=(a[u]>>v)&1;
            if((c[u]<=3&&c[v]<=3&&!(a[u]&a[v])) ||
               (adj && ((c[u]==2&&c[v]<=4)||(c[v]==2&&c[u]<=4))))
                g.push_back((1u<<u)|(1u<<v));
        }
        for(int u=0;u<N;++u) if(c[u]<=3) for(int v=u+1;v<N;++v) if(c[v]<=3&&!((a[u]>>v)&1))
            for(int w=v+1;w<N;++w) if(c[w]<=3&&!((a[u]>>w)&1)&&!((a[v]>>w)&1)&&!(a[u]&a[v]&a[w]))
                g.push_back((1u<<u)|(1u<<v)|(1u<<w));
        bool found=false;
        for(size_t x=0;x<g.size()&&!found;++x){
            Row nb=0; for(Row t=g[x];t;t&=t-1) nb|=a[__builtin_ctz(t)];
            for(size_t y=x+1;y<g.size();++y)
                if(!(g[x]&g[y]) && !(nb&g[y])){found=true;break;}
        }
        if(!found){++bad; if(bad<=20) printf("COUNTEREXAMPLE %s\n",line);}
    }
    printf("total=%lld satisfying-hypotheses=%lld without-two-groups=%lld mode=%s\n",
           total,hyp,bad,full?"full-(1)":"H2+H3");
    return bad?1:0;
}
