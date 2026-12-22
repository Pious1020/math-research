// Substitute a 4-vertex diagram into each vertex of another.  Every
// transversal is the outer diagram.  Search a tournament for mixed triples.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
using U=unsigned int;
using L=unsigned long long;
constexpr U ALL=(1<<20);
static int ix[6][6][6], pi2[6][6], pi3[6][6][6], rep[ALL];
static vector<int> types;
static int sign3(int c,int a,int b,int d) {
    return ((c>>ix[a][b][d])&1)^(a>b)^(a>d)^(b>d);
}
void init(){
    int id=0,t=0,h=0;
    for(int a=0;a<6;a++)for(int b=a+1;b<6;b++){
        if(b<4)pi2[a][b]=h++;
        for(int c=b+1;c<6;c++){
            if(c<4)pi3[a][b][c]=t++;
            array<int,3> q{a,b,c};
            do {ix[q[0]][q[1]][q[2]]=id;}while(next_permutation(q.begin(),q.end()));
            ++id;
        }
    }
    assert(id==20 && t==4 && h==6);
    fill(rep,rep+ALL,-1);
    for(int c=0;c<(int)ALL;c++){
        if(rep[c]!=-1)continue;
        types.push_back(c);
        array<int,6> p{0,1,2,3,4,5};
        do{
            int word=0;
            for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)
                word|=sign3(c,p[i],p[j],p[k])<<ix[i][j][k];
            rep[word]=c;
        }while(next_permutation(p.begin(),p.end()));
    }
    assert(types.size()==1512);
}
struct Diagram {
    int x,y;
    U h,a,b;
};
vector<Diagram> patterns(int c,int label){
    vector<Diagram> ans;
    for(int x=0;x<6;++x)for(int y=0;y<6;++y)if(x!=y){
        int pos[4],k=0;
        for(int i=0;i<6;i++)if(i!=x&&i!=y)pos[k++]=i;
        bool ok=true;
        for(int v:pos)if(sign3(c,x,y,v)!=label)ok=false;
        if(!ok)continue;
        Diagram d{x,y,0,0,0};
        for(int a=0;a<4;++a)for(int b=a+1;b<4;++b){
            d.a|=sign3(c,x,pos[a],pos[b])<<pi2[a][b];
            d.b|=sign3(c,y,pos[a],pos[b])<<pi2[a][b];
            for(int e=b+1;e<4;++e)d.h|=sign3(c,pos[a],pos[b],pos[e])<<pi3[a][b][e];
        }
        ans.push_back(d);
    }
    return ans;
}

struct Term {
    // origin of each observed triple, in four tables and one 6-bit tournament
    U xt[16], xb[16], yt[64], yb[64], t[64];
    int side;
};
static vector<Term> tests;
static void addtest(vector<int> v,int side){
    Term r{}; r.side=side;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++){
        int a=v[i],b=v[j],c=v[k],p=-1,n=64;
        U *dst=nullptr;
        if(a==-1){
            if(b/4==c/4){dst=r.yb;p=pi2[b%4][c%4];}
            else{dst=r.yt;p=pi2[b/4][c/4];}
        }else if(a/4==c/4){
            dst=r.xb;p=pi3[a%4][b%4][c%4];n=16;
        }else if(a/4==b/4){
            dst=r.t;p=pi2[a%4][b%4];
        }else if(b/4==c/4){
            dst=r.t;p=pi2[b%4][c%4];
        }else{
            dst=r.xt;p=pi3[a/4][b/4][c/4];n=16;
        }
        for(int z=0;z<n;z++)if(z>>p&1)dst[z]|=1<<ix[i][j][k];
    }
    tests.push_back(r);
}
static void gentests(vector<int>& v,int group,int side){
    if(v.size()==6){addtest(v,side);return;}
    if(group==4)return;
    for(int mask=0;mask<16;mask++){
        int c=__builtin_popcount(mask);
        if(c==1&&mask!=1)continue;
        if(v.size()+c>6)continue;
        for(int j=0;j<4;j++)if(mask>>j&1)v.push_back(4*group+j);
        gentests(v,group+1,side);
        for(int j=0;j<c;j++)v.pop_back();
    }
}
int test(int c,Diagram top,Diagram bottom){
    L candidates=~0ULL;
    for(auto& t:tests){
        int word=t.xt[top.h]|t.xb[bottom.h];
        if(t.side==1)word|=t.yt[top.a]|t.yb[bottom.a];
        if(t.side==2)word|=t.yt[top.b]|t.yb[bottom.b];
        for(L z=candidates;z;z&=z-1){
            int p=__builtin_ctzll(z);
            if(rep[word|t.t[p]]==c)candidates&=~(1ULL<<p);
        }
        if(!candidates)return -1;
    }
    return __builtin_ctzll(candidates);
}
int main(){
    init();
    vector<int> v{-1};gentests(v,0,1);gentests(v,0,2);v.clear();gentests(v,0,0);
    fprintf(stderr,"%zu subset tests\n",tests.size());
    int pc=0,fail=0,success=0,twin=0;
    for(int c:types){
        if(!c)continue;
        auto first=patterns(c,0),second=patterns(c,1);
        if(first.empty()){++pc;continue;}
        bool ok=false,neq=false;
        for(auto top:first){
            for(auto bot:second){
                if(top.a==top.b&&bot.a==bot.b)continue;
                neq=true;
                int w=test(c,top,bot);
                if(w<0)continue;
                printf("%d %d %d %d %d %d\n",c,top.x,top.y,bot.x,bot.y,w);
                ok=true;break;
            }
            if(ok)break;
        }
        if(!ok){printf("%d %s\n",c,neq?"open":"twin");++fail;if(!neq)++twin;}
        else ++success;
    }
    fprintf(stderr,"PC %d OK %d fail %d including twins %d\n",pc,success,fail,twin);
}
