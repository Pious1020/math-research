// Search and independently verify an orientation with the marked triangles.
// Build with c++ -O3 -std=c++17. Input is graph6 of the MISSING edges.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>

namespace {
constexpr int n=12;
using Row=uint32_t;
using Mat=std::array<Row,n>;
constexpr Row full=(1u<<n)-1;
uint64_t rng=88172645463325252ULL;
uint64_t draw() {
    rng^=rng<<13; rng^=rng>>7; rng^=rng<<17;
    return rng;
}
char line[100];
[[noreturn]] void fail(const char* why) {
    fprintf(stderr,"FAIL %s input %s\n",why,line);
    std::exit(1);
}
inline Row bit(int i) { return Row(1)<<i; }
int size(Row r){return __builtin_popcount(r);}
int first(Row r){return __builtin_ctz(r);}
inline Row extend(const Mat& a, Row x) {
    Row y=0;
    for (;x;x&=x-1) y|=a[first(x)];
    return y;
}
// Search only. A 3-step closed walk in a loopless orientation is a triangle.
int penalty(const Mat& a,Row marked) {
    int e=0;
    for (int i=0;i<n;++i) {
        Row b=a[i], c=extend(a,b), d=extend(a,c);
        e+=size(full&~(bit(i)|b|c|d));
        if (marked&bit(i)&~d) e+=2;
    }
    return e;
}
// Separate verification of every edge and every prescribed conclusion, using
// only the original graph6 string and the proposed directed adjacency matrix.
void verify(const Mat& a) {
    int k=0;
    int deg[n]={};
    for (int j=0;j<n;++j) {
        if (a[j]&(bit(j)|~full)) fail("loop or index");
        for(int i=0;i<j;++i,++k) {
            int missing=((line[1+k/6]-63)>>(5-k%6))&1;
            int arcs=((a[i]>>j)&1)+((a[j]>>i)&1);
            if (arcs!=1-missing) fail("edge");
            deg[i]+=arcs; deg[j]+=arcs;
        }
    }
    for (int i=0;i<n;++i) {
        Row reached=bit(i)|a[i];
        bool triangle=false;
        for (int j=0;j<n;++j) if (a[i]&bit(j)) {
            reached|=a[j];
            for (int l=0;l<n;++l) if (a[j]&bit(l)) {
                reached|=a[l];
                if (a[l]&bit(i)) triangle=true;
            }
        }
        if (reached!=full || (deg[i]>=6 && !triangle) || deg[i]<2) fail("distance, triangle or degree");
    }
}
int run() {
    int k=0,m=0,deg[n]={};
    std::pair<int,int> e[66];
    if (line[0]!=63+n || line[12]) fail("order or length");
    for(int i=1;i<=11;++i) if(line[i]<63 || line[i]>126) fail("invalid graph6");
    for(int j=0;j<n;++j) for(int i=0;i<j;++i,++k) {
        if ((line[1+k/6]-63)&(32>>(k%6))) continue;
        e[m++]={i,j};
        deg[i]++;deg[j]++;
    }
    if (m<49 || m>66 || *std::min_element(deg,deg+n)<2) fail("size or degree");
    Row marked=0;
    for(int i=0;i<n;++i) if(deg[i]>=6)marked|=bit(i);
    for (int attempt=0;attempt<100;++attempt) {
        Mat a{};
        for (int j=0;j<m;j++) {
            auto [s,t]=e[j];
            if(draw()&1)std::swap(s,t);
            a[s]|=bit(t);
        }
        int z=penalty(a,marked);
        for (int i=0;z>0 && i<1500;++i) {
            auto [s,t]=e[draw()%m];
            a[s]^=bit(t); a[t]^=bit(s);
            int y=penalty(a,marked);
            if(y<=z || draw()%100<3) z=y;
            else { a[s]^=bit(t);a[t]^=bit(s); }
        }
        if (z==0) {
            verify(a);
            return m;
        }
    }
    fail("no witness located");
}
}
int main() {
    uint64_t counts[67]={}, total=0;
    while (scanf("%99s",line)==1) { ++counts[run()];++total; }
    if (ferror(stdin)||counts[49]!=7738587 || counts[66]!=1)fail("input incomplete");
    for (int i=49;i<=66;++i) printf("edges=%d graphs=%llu\n",i,(unsigned long long)counts[i]);
    printf("PASS n=12 edges>=49 min-degree>=2 marked-degree>=6 graphs=%llu\n",
           (unsigned long long)total);
}
