// Coverage audit for families.cpp. Requires C++17.
// Build in the directory holding both source files. No external libraries.
#define main unused_original_main
#include "families.cpp"
#undef main
#include <map>
#include <cstdint>
#include <cassert>

namespace independent {
using Prefix = pair<unsigned,unsigned>;
using Order = array<int,4>;
using Count = uint64_t;
vector<Order> perms;
constexpr unsigned colors=(1u<<24)-1;

// Give a directed edge its own bit by an explicit index formula.
unsigned point(int u,int i,int j) {
    if(i>j) return point(u,j,i);
    int pair_number = i*(7-i)/2+j-i-1;
    int signe = ((u & (1<<i))?2:0)+((u & (1<<j))?1:0);
    return 1u<<(4*pair_number+signe);
}

struct Alternative {
    // Order can be used exactly if it passes the fixed rank test, avoids all
    // bits in 'outside' as polar points, and contains 'inside' in the body.
    int corner;
    unsigned outside[24]{},inside[24]{};
};
struct Test {
    unsigned absent=0, present=0;
    vector<Alternative> options;
};
vector<Test> tests;

// For each possible support and each complete order, precompute a direct
// sufficient condition. The four magnitudes are encoded as 3,2,1,0,
// assigning high bit 2 to the leading coefficient and 1 to the fine term.
void compile_tests() {
    Order p={0,1,2,3};
    do {perms.push_back(p);} while(next_permutation(p.begin(),p.end()));
    for(int code=0;code<81;code++){
        vector<int> F,Z;
        int zbits=0;
        for(int i=0,t=code;i<4;i++,t/=3){
            if(t%3==1) F.push_back(i);
            if(t%3==2) {Z.push_back(i);zbits|=1<<i;}
        }
        if(F.empty()||Z.empty()) continue;
        for(int s=0;s<16;s++) if(!(s&zbits)){
            Test test;
            for(auto a:F)for(int j=0;j<4;j++)
                if(a!=j && !(zbits&(1<<j))) test.absent|=point(s,a,j);
            if(F.size()==2 && Z.size()==2) test.present=point(s,F[0],F[1]);
            for(int u=0;u<16;u++) if((u&~zbits)==s){
                Alternative alt{};
                alt.corner=u;
                for(int t=0;t<24;t++){
                    auto order=perms[t];
                    int v[4];
                    for(int a=0;a<4;a++) v[order[a]]=3-a;
                    int low=3, high=0;
                    for(int i:F) low=min(low,v[i]);
                    for(int j:Z) high=max(high,v[j]);
                    if(low>high) continue;
                    // When the leading indicator is nonnegative, a tie
                    // involving singletons is resolved by excluding all
                    // adverse pure endpoint pairs.
                    if(F.size()==1 && Z.size()==1) {
                        alt.outside[t]=point(u^(1<<Z[0]),F[0],Z[0]);
                    } else if(low==1 && high==2 && F.size()==2 && test.present
                           && (F[0]==order[0] || F[1]==order[0])) {
                        alt.inside[t]=point(u^(1<<order[1]),order[2],order[1]);
                    } else if((low>>1)==(high>>1) && (F.size()==1 || Z.size()==1)){
                        for(auto i:F) for(auto j:Z)
                            if(v[i]<v[j]) alt.outside[t]|=point(u^(1<<j),i,j);
                    } else {
                        alt.inside[t]=1u<<30; // impossible
                    }
                }
                test.options.push_back(alt);
            }
            tests.push_back(std::move(test));
        }
    }
}

void verify(const V& masks,unsigned Dreq,unsigned Sreq,unsigned Free){
    int witness[16];
    for(int u=0;u<16;u++) {
        if(!masks[u] || (masks[u]&~colors)) abort();
        // Test the highest permutation in each mask, different from
        // the lowest-permutation witness used by the main certificate.
        witness[u]=31-__builtin_clz(masks[u]);
    }
    for(const auto& test:tests){
        if(test.absent&Dreq || (test.present&~(Sreq|Free))) continue;
        bool ok=false;
        for(const auto& alt:test.options){
            int t=witness[alt.corner];
            if(!(alt.outside[t]&(Dreq|Free)) && !(alt.inside[t]&~Sreq)) {ok=true;break;}
        }
        if(!ok){cerr<<"failed partial state "<<Dreq<<" "<<Sreq<<" "<<Free<<endl;abort();}
    }
}

Count pow3[25],wins2[25]{};
Count verify_subtree(unsigned d,unsigned s,unsigned freebits,int k){
    if((d&s)||((d|s)&freebits)||__builtin_popcount(freebits)!=24-k) abort();
    V possibilities;
    possibilities.fill(colors);
    create(d,d|freebits,s,s|freebits);
    work=0;limit=k==24?3000000:450;
    if(search(possibilities,nc)){
        verify(possibilities,d,s,freebits);
        ++wins2[k];
        return pow3[24-k];
    }
    if(k==24) abort();
    unsigned b=1u<<schedule[k];
    if(!(b&freebits))abort();
    Count result=0;
    for(int assignment:{0,1,2})
        result+=verify_subtree(assignment==1?d+b:d,assignment==2?s+b:s,freebits-b,k+1);
    if(result!=pow3[24-k])abort();
    return result;
}

Prefix representative(int a) {
    // Normalize a square by all eight signed coordinate permutations.
    int entry[2][2];
    for(auto& row:entry) for(auto& cell:row){cell=a%3;a/=3;}
    int best=100;
    Prefix result{};
    for(int swap=0;swap<2;swap++)for(int x=0;x<2;x++)for(int y=0;y<2;y++){
        int code=0,d=0,s=0;
        for(int i=0;i<2;i++)for(int j=0;j<2;j++){
            int c=swap?entry[j^x][i^y]:entry[i^x][j^y];
            code=code*3+c;
            if(c==1)d|=1<<(2*i+j);
            if(c==2)s|=1<<(2*i+j);
        }
        if(code<best){best=code;result={d,s};}
    }
    return result;
}
int run(){
    pre();
    compile_tests();
    pow3[0]=1;
    for(int i=1;i<=24;i++)pow3[i]=3*pow3[i-1];
    map<pair<Prefix,Prefix>,Count> weight;
    for(int i=0;i<81;i++)for(int j=0;j<81;j++){
        Prefix a=representative(i),b=representative(j);
        ++weight[{min(a,b),max(a,b)}];
    }
    Count covered=0;
    for(auto state:weight){
        auto a=state.first.first,b=state.first.second;
        covered+=state.second*verify_subtree(a.first+(b.first<<20),a.second+(b.second<<20),0xffff0u,8);
    }
    if(covered!=pow3[24] || weight.size()!=231)abort();
    cout<<"Tests per witness: "<<tests.size()<<"\n";
    for(int k=8;k<=24;k++) cout<<k<<" "<<wins2[k]<<"\n";
    cout<<"Verified "<<covered<<" colorings from "<<weight.size()<<" representative roots.\n";
    return 0;
}
}
int main(){return independent::run();}
