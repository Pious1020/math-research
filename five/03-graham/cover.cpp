// A covering by certified primes. No probabilistic primality test.
// For H = n-1 in [L,R], record the gap g to the largest prime p<=2L.
// Then p=2L-g, and 2R-p <= floor(sqrt(L))-1.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
using namespace std;
using u64=uint64_t;
using u32=uint32_t;
vector<u32> primes;
u64 root(u64 x){
    u64 r=sqrt((long double)x);
    while(r*r>x)--r;
    while((r+1)*(r+1)<=x)++r;
    return r;
}
void sieve(u32 b){
    vector<char> composite(b+1);
    for(u32 p=2;p<=b;++p) if(!composite[p]){
        primes.push_back(p);
        if(u64(p)*p<=b)for(u32 k=p*p;k<=b;k+=p)composite[k]=1;
    }
}
bool prime(u64 x){
    const auto r=root(x);
    for(u32 p:primes){
        if(p>r)break;
        if(x%p==0)return false;
    }
    return x>=2;
}
struct Segment{
    vector<uint16_t> gaps;
    vector<u64> missed;
    u64 lo,hi;
    void run(){
        u64 l=lo;
        while(l<=hi){
            u64 limit=root(l)-1;
            u64 g=1;
            while(g<=limit && !prime(2*l-g))g+=2;
            if(g>limit){
                gaps.push_back(0);missed.push_back(l);++l;
            }else{
                assert(g<=65535);
                gaps.push_back(g);
                l+=(limit-g)/2+1;
            }
        }
    }
};
int main(int argc, char**argv){
    assert(argc==6);
    u64 start=stoull(argv[1]),end=stoull(argv[2]);int threads=stoi(argv[3]),parts=stoi(argv[4]);
    assert(start>=16 && start<=end && end<=10000000000000ULL && parts>=1 && threads>=1);
    auto t=chrono::steady_clock::now();
    sieve(root(2*end)+1);
    vector<Segment> chunks(parts);
    atomic<int> next(0);
    for(int j=0;j<parts;++j){
        chunks[j].lo=start+(end-start+1)*j/parts;
        chunks[j].hi=start+(end-start+1)*(j+1)/parts-1;
    }
    vector<thread> pool;
    for(int j=0;j<threads;j++)pool.emplace_back([&](){
        for(;;){int id=next.fetch_add(1);if(id>=parts)return;chunks[id].run();}
    });
    for(auto& q:pool)q.join();
    ofstream f(argv[5],ios::binary);assert(f);
    f<<start<<" "<<end<<" "<<parts<<"\n";
    size_t maxgap=0,count=0,missed=0;
    for(auto&s:chunks){
        for(auto g:s.gaps){
            if(g){maxgap=max(maxgap,size_t(g));count++;}
            f.put(g&255);f.put(g>>8);
        }
        for(auto h:s.missed){cout<<"uncovered H "<<h<<"\n";missed++;}
    }
    f.close();assert(f);
    cout<<"from "<<start<<" through "<<end<<" primes "<<count<<" largest start gap "<<maxgap<<" missed "<<missed<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\n";
}
