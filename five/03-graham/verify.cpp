// Independent reader for the finite cover, with fresh exact primality checks.
// Compile without disabling the bounds checks. Failures always throw, even with NDEBUG.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <vector>
using namespace std;
using Z=uint64_t;
using Wide=__uint128_t;
void check(bool ok){if(!ok)throw runtime_error("certificate rejected");}
Wide square(Z z){return Wide(z)*z;}
int main(int argc,char**argv){
    int jobs=argc==2?stoi(argv[1]):6;check(jobs>=1);
    Z l,r,k;check(bool(cin>>l>>r>>k));
    check(l==16 && r==2219999999999ULL && k==512 && cin.get()=='\n');
    vector<Z> ps,holes;
    for(Z i=0;i<k;i++){
        Z a=l+(r-l+1)*i/k, end=l+(r-l+1)*(i+1)/k-1;
        while(a<=end){
            int low=cin.get(),high=cin.get(); check(low>=0 && high>=0);
            Z gap=low+256*high;
            if(!gap){holes.push_back(a++);continue;}
            Z w=Z(sqrt(double(a)));check(square(w)<=a && square(w+1)>a && gap<w);
            Z p=2*a-gap;
            Z b=min(end,(p+w-1)/2);
            // Direct check on the right endpoint. It implies the same inequalities
            // throughout the interval as H increases from a to b.
            check(a<=b && p>b && p<2*a && (p&1));
            check(square(2*b-p)<=p-b && 2*square(p-b)>square(b));
            ps.push_back(p);a=b+1;
        }
    }
    check(cin.get()==EOF);
    // Every composite odd p<=2r has a prime factor below 2,110,000.
    // Sieve odd divisor candidates by crossing off multiples starting at 3q.
    constexpr int cap=2110000;
    check(square(cap)>2*r);
    vector<bool> bad(cap,false);vector<unsigned> trial;
    for(int q=3;q<cap;q+=2) if(!bad[q]){
        trial.push_back(q);
        for(int h=3*q;h<cap;h+=2*q)bad[h]=true;
    }
    vector<thread> ts;
    for(int j=0;j<jobs;++j) ts.emplace_back([&,j]{
        for(size_t i=j;i<ps.size();i+=jobs){
            Z p=ps[i];
            for(unsigned q:trial){
                if(Z(q)*q>p)break;
                check(p%q!=0);
            }
        }
    });
    for(auto& t:ts)t.join();
    cout<<"verified "<<ps.size()<<" primes\n";
    for(auto a:holes)cout<<"hole "<<a<<"\n";
    cout<<"end "<<r<<"\n";
}
