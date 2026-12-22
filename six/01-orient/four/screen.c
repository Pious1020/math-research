#define main oldmain
#include "../opus-four/reduce_irr.c"
#undef main

int main(int argc, char **argv) {
    char line[256];
    long N=0, count[5][8]={{0}},NH[5][8]={{0}},NS[5][8]={{0}},D[5][8]={{0}};
    while(fgets(line,sizeof line,stdin)){
        if(!decode(line,0))return 1;
        if(thmA()||pendant()) continue;
        int d=4,k=7;
        for(int i=0;i<n;i++){
            if(deg[i]<d)d=deg[i];
            if(c[i]<k)k=c[i];
        }
        ++N;
        ++count[d][k];
        if(has_hub())continue;
        ++NH[d][k];
        int weak=0;
        for(int i=0;i<n;i++){
            int ok=1;
            for(int j=0;j<n;j++)if(j!=i&&pc((adj[j]|(1u<<j))&adj[i])<2){ok=0;break;}
            if(ok){weak=1;break;}
        }
        if(!weak)++NS[d][k];
        if(has_pqr())continue;
        ++D[d][k];
        if(argc>1)printf("%s",line);
    }
    fprintf(stderr,"N=%ld\n",N);
    for(int d=2;d<=4;d++)for(int k=0;k<8;k++)if(count[d][k])fprintf(stderr,"d%d k%d all=%ld nohub=%ld noweakhub=%ld noPQR_or_hub=%ld\n",d,k,count[d][k],NH[d][k],NS[d][k],D[d][k]);
    return 0;
}
