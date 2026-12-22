// Graph6 input from geng. Every family is a set of masks, never a multiset.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
constexpr int N=10;
int n,full,closed[N],co[N],freq[N],family[1<<N],ng,gen[1<<N];
unsigned seen[1<<N],epoch;
int lb(int x){return x&-x;}
int idx(int x){return __builtin_ctz((unsigned)x);}
void decode(const string& s){
    n=int(s.at(0))-63; assert(1<=n && n<=N && s.size()==size_t(1+(n*(n-1)/2+5)/6));
    full=(1<<n)-1;
    for(int i=0;i<n;i++) closed[i]=1<<i;
    int p=0;
    for(int j=1;j<n;j++) for(int i=0;i<j;i++,p++){
        if((s[1+p/6]-63)&(32>>(p%6))) {closed[i]|=1<<j;closed[j]|=1<<i;}
    }
    for(int i=0;i<n;i++)co[i]=full^closed[i];
}
// Bron-Kerbosch on the complement.
void maximal(int a,int p,int x){
    if(!(p|x)) {gen[ng++]=a;return;}
    int cand=p & ~co[idx(p|x)];
    while(cand){
        int b=lb(cand),i=idx(b);
        maximal(a|b,p&co[i],x&co[i]);p^=b;x|=b;cand^=b;
    }
}
int unions(const int* g,int gn){
    ++epoch; assert(epoch!=0);
    int count=1; seen[0]=epoch; family[0]=0;
    for(int j=0;j<gn;j++){
        if(seen[g[j]]==epoch) continue;
        int prev=count;
        for(int i=0;i<prev;i++){
            int z=g[j]|family[i];
            if(seen[z]!=epoch) {seen[z]=epoch;family[count++]=z;}
        }
    }
    fill(freq,freq+n,0);
    for(int j=1;j<count;j++)
        for(int z=family[j];z;z-=lb(z))freq[idx(z)]++;
    assert(count>=2 && seen[full]==epoch);
    return count;
}
struct Min {
    int a=2,b=1;string code,vectorstr; long long ties=0;
    void update(int x,int y,const string& g){
        if(x*b<a*y){
            a=x;b=y;code=g;ties=0;
            ostringstream o;
            for(int i=0;i<n;i++)o<<(i?",":"")<<freq[i];
            vectorstr=o.str();
        }
        if(x*b==a*y)ties++;
    }
    void print(const string& label)const{
        if(ties)cout<<label<<" "<<a<<" "<<b<<" "<<ties<<" "<<code<<" "<<vectorstr<<"\n";
    }
};
struct Stats {
    long long ngraphs=0, counter=0, anybelow=0, alleq=0, maxeq=0, anyeq=0, freqeq=0, freqbelow=0;
    Min most,least,most_noempty,noncluster,connected,twinfree;
    void record(const string& g, int m, bool cluster, bool conn, bool distinct){
        int lo=*min_element(freq,freq+n),hi=*max_element(freq,freq+n);
        ngraphs++;counter+=(2*hi<m);anybelow+=(2*lo<m);
        alleq+=(2*hi==m && hi==lo);maxeq+=(2*hi==m);
        bool eq=false;
        for(int i=0;i<n;i++) {freqbelow+=2*freq[i]<m;freqeq+=2*freq[i]==m;eq|=2*freq[i]==m;}
        anyeq+=eq;
        least.update(lo,m,g);most.update(hi,m,g);most_noempty.update(hi,m-1,g);
        if(!cluster)noncluster.update(hi,m,g);
        if(conn)connected.update(hi,m,g);
        if(conn && distinct)twinfree.update(hi,m,g);
    }
    void print(const string& tag)const{
        cout<<tag<<" "<<ngraphs<<" "<<counter<<" "<<anybelow<<" "<<alleq<<" "<<maxeq<<" "<<anyeq<<" "<<freqeq<<" "<<freqbelow<<"\n";
        most.print(tag+".most");least.print(tag+".least");most_noempty.print(tag+".most_noempty");
        noncluster.print(tag+".noncluster");connected.print(tag+".connected");twinfree.print(tag+".connected_distinct");
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string g;Stats cn,mis;
    long long clusters=0,wrong_component_eq=0,components_checked=0,wrong_simplicial_eq=0,wrong_cluster=0;
    while(getline(cin,g)){
        decode(g);
        bool cluster=true,distinct=true;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            if(closed[i]==closed[j])distinct=false;
            else if(closed[i]&(1<<j))cluster=false;
        }
        clusters+=cluster;
        int vis=1,rem=1;
        while(rem){int add=closed[idx(rem)]&~vis;vis|=add;rem=(rem-lb(rem))|add;}
        int m=unions(closed,n);
        cn.record(g,m,cluster,vis==full,distinct);
        for(int i=0;i<n;i++){
            bool clique_component=true;
            for(int y=closed[i];y;y-=lb(y)) if(closed[idx(y)]!=closed[i]){clique_component=false;break;}
            bool simplicial=true;
            for(int y=closed[i];y;y-=lb(y)) if(closed[i]&~closed[idx(y)]){simplicial=false;break;}
            wrong_simplicial_eq+=(simplicial!=(2*freq[i]==m));
            wrong_component_eq+=(clique_component!=(2*freq[i]==m));components_checked++;
        }
        wrong_cluster+=(cluster!=(2*(*max_element(freq,freq+n))==m));
        ng=0;maximal(0,full,0);
        m=unions(gen,ng);mis.record(g,m,cluster,vis==full,distinct);
    }
    cn.print("closed");mis.print("maximal");
    cout<<"checks "<<clusters<<" "<<components_checked<<" "<<wrong_component_eq<<" "<<wrong_simplicial_eq<<" "<<wrong_cluster<<"\n";
}
