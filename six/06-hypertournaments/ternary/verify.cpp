// Verify the entire arity-three single-constraint classification at size six.
// C++17, standard library only. No solver and no search data except diagrams.txt.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Six = array<int,6>;
static constexpr int N = 1<<20;
static int type[N];
static int triple[6][6][6];
static vector<int> needed;
static int nclasses=0, pc=0;
static void check(bool b, const char* msg) {
    if (!b) throw runtime_error(msg);
}

// An increasing triple has its stored bit. Cyclic shifts preserve it,
// and reversing the first and last arguments flips it.
static void fill(int (&T)[6][6][6],int i,int j,int k,int value) {
    T[i][j][k]=T[j][k][i]=T[k][i][j]=value;
    T[k][j][i]=T[j][i][k]=T[i][k][j]=1-value;
}

static void classify(){
    fill_n(type,N,-1);
    for(int f=0;f<N;++f) if(type[f]<0){
        ++nclasses;
        int bit=0;
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)
            fill(triple,i,j,k,(f>>bit++)&1);
        Six p{0,1,2,3,4,5};
        do {
            int g=0,offset=0;
            for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)
                g |= triple[p[i]][p[j]][p[k]]<<offset++;
            check(g>=f && (type[g]<0 || type[g]==f),"orbit mismatch");
            type[g]=f;
        } while(next_permutation(p.begin(),p.end()));
        bool constant=false;
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
            int count=0;
            for(int k=0;k<6;k++)if(k!=i && k!=j)count+=triple[i][j][k];
            constant |= count==0 || count==4;
        }
        if(!constant) ++pc;
        else if(f!=0) needed.push_back(f);
    }
    check(nclasses==1512 && pc==263 && needed.size()==1248,"unexpected type counts");
}

static vector<int> bits(string s,int width){
    check(s.size()>2 && s.substr(0,2)=="0x","expected hexadecimal integer");
    vector<int> ret;
    for(int i=int(s.size())-1;i>=2;--i){
        auto x=string("0123456789abcdef").find(s[i]);
        check(x<16,"invalid hexadecimal digit");
        for(int j=0;j<4;j++)ret.push_back((x>>j)&1);
    }
    while(int(ret.size())>width){
        check(ret.back()==0,"out-of-range bits");
        ret.pop_back();
    }
    ret.resize(width,0);
    return ret;
}

// The two new points are 0 and 1, the base is 2,...,n+1.
static int w[19][19][19];
static int induced(int a,int b,int c,int d,int e,int f){
    return (w[a][b][c] | (w[a][b][d]<<1) | (w[a][b][e]<<2) | (w[a][b][f]<<3) |
           (w[a][c][d]<<4) | (w[a][c][e]<<5) | (w[a][c][f]<<6) |
           (w[a][d][e]<<7) | (w[a][d][f]<<8) | (w[a][e][f]<<9) |
           (w[b][c][d]<<10) | (w[b][c][e]<<11) | (w[b][c][f]<<12) |
           (w[b][d][e]<<13) | (w[b][d][f]<<14) | (w[b][e][f]<<15) |
           (w[c][d][e]<<16) | (w[c][d][f]<<17) | (w[c][e][f]<<18) |
           (w[d][e][f]<<19));
}

static long long sidechecks=0, demands=0;
static void verify(int F,int n,string base,string first,string second){
    check(n==16 || n==17,"base size");
    auto h=bits(base,n*(n-1)*(n-2)/6);
    auto x=bits(first,n*(n-1)/2), y=bits(second,n*(n-1)/2);
    check(x!=y,"identification is possible");
    int p=0,q=0;
    for(int i=2;i<n+2;i++)for(int j=i+1;j<n+2;j++){
        w[0][i][j]=x[p];
        w[1][i][j]=y[p++];
        for(int k=j+1;k<n+2;k++)w[i][j][k]=h[q++];
    }
    // Every six-set missing at least one of the two new vertices.
    for(int a=0;a<n+2;a++)for(int b=max(2,a+1);b<n+2;b++)
    for(int c=b+1;c<n+2;c++)for(int d=c+1;d<n+2;d++)
    for(int e=d+1;e<n+2;e++)for(int f=e+1;f<n+2;f++){
        check(type[induced(a,b,c,d,e,f)]!=F,"forbidden copy in a side");
        ++sidechecks;
    }
    // For a link that is zero on a transversal, those four vertices force F.
    for(int i=2;i<18;i++)w[0][1][i]=0;
    for(int a=2;a<6;a++)for(int b=6;b<10;b++)
    for(int c=10;c<14;c++)for(int d=14;d<18;d++){
        check(type[induced(0,1,a,b,c,d)]==F,"zero transversal failed");
        ++demands;
    }
    // With no zero transversal, one of the four rows is entirely one.
    for(int i=2;i<18;i++)w[0][1][i]=1;
    for(int i=2;i<18;i+=4){
        check(type[induced(0,1,i,i+1,i+2,i+3)]==F,"one row failed");
        ++demands;
    }
}
int main(int argc,char** argv){
    classify();
    ifstream input(argc>1?argv[1]:"diagrams.txt");
    string x,y,z,line;
    int code=0,n=0,sizes[18]={};
    try {
        for(int expected:needed){
            check(bool(getline(input,line)),"missing certificate");
            istringstream row(line);
            check(bool(row>>code>>n>>x>>y>>z) && expected==code,"type coverage");
            string bad;
            check(!(row>>bad),"extra column");
            verify(code,n,x,y,z);
            sizes[n]++;
        }
        check(!getline(input,line),"extra certificate");
    } catch(const exception& e) {
        cerr<<"At code "<<code<<", "<<e.what()<<endl;
        return EXIT_FAILURE;
    }
    cout<<N<<" labelled tables, "<<nclasses<<" orbits\n"
        <<"One linear orbit, "<<pc<<" pair-cancelling orbits, "<<needed.size()<<" ordinary AP failures\n"
        <<"Bases of size 16: "<<sizes[16]<<", size 17: "<<sizes[17]<<"\n"
        <<sidechecks<<" forbidden-type exclusions on sides\n"
        <<demands<<" forced copies on zero transversals and one rows\n"
        <<"All certificates passed.\n";
}
