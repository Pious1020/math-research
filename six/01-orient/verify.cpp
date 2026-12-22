// Exact check of all ordered pairs in the orientation of each graph produced by geng.
// Usage: geng -cq -d2 n m:m | ./verify n d <(gzip -dc certificates/nNdD.txt.gz)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <array>

static void require(bool yes, long i, const char *why) {
    if (!yes) {fprintf(stderr,"failure at line %ld: %s\n",i,why); std::exit(1);}
}
int main(int argc, char** argv) {
    if (argc!=4) return 2;
    int n=atoi(argv[1]),d=atoi(argv[2]),m=(n-d)*(n-d+1)/2+d+1;
    if(n<7 || n>14 || m>63 || (d!=3 && d!=4))return 2;
    FILE* in=fopen(argv[3],"r");if(!in)return 2;
    char g[80],r[80]; long count=0; int s,ns,ms;
    unsigned long long h;
    const unsigned full=(1u<<n)-1;
    while (scanf("%79s",g)==1) {
        ++count;
        require(fscanf(in,"%d %d %d %llx %79s",&s,&ns,&ms,&h,r)==5,count,"missing certificate");
        require(!strcmp(r,g) && n==g[0]-63 && int(strlen(g))==1+(n*(n-1)/2+5)/6,count,"graph mismatch");
        require(s==1 && n==ns && m==ms && (h>>m)==0,count,"invalid header");
        // Closed outgoing neighborhoods. Boolean matrix multiplication with loops
        // is equivalent to extending every walk by zero or one edge.
        std::array<unsigned,14> row{},prev{},next{};
        for(int u=0;u<n;++u)row[u]=1u<<u;
        int k=0,e=0;
        for(int v=1;v<n;++v)for(int u=0;u<v;++u,++k) {
            if(!((g[1+k/6]-63)&(32>>(k%6))))continue;
            require(e<m,count,"too many edges");
            unsigned bit=(h>>e++)&1;
            row[bit?v:u]|=1u<<(bit?u:v);
        }
        require(e==m,count,"too few edges");
        prev=row;
        for(int t=1;t<d;++t) {
            for(int u=0;u<n;++u) {
                unsigned z=0;
                for(unsigned x=prev[u];x;x&=x-1) z|=row[__builtin_ctz(x)];
                next[u]=z;
            }
            prev=next;
        }
        for(int u=0;u<n;++u)require(prev[u]==full,count,"missed pair");
    }
    require(count>0 && fscanf(in,"%79s",r)==EOF && !ferror(in) && !ferror(stdin),count,"extra data or read error");
    printf("PASS n=%d d=%d m=%d graphs=%ld\n",n,d,m,count);
    fclose(in);
}
