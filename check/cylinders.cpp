// Exact test of the eight-cylinder certificate, five strip rows and eight lines
// per record. Compile with C++17 and run  ./cylinders < cylinders.txt
#include <array>
#include <iostream>
#include <algorithm>
#include <cstdlib>
using namespace std;
using I = long long;
using W = __int128;
using R = array<I,4>;
constexpr int D = 10000;
constexpr int U = 5;
constexpr int N = U+8;
I dot(const R& a,const R& b) {
    I value=0;
    for(int i=0;i<4;++i) value+=a[i]*b[i];
    return value;
}
R A[N];
I minor3[N][N][N][4], minor4[N][N][N][N];
int total=0;
void require(bool ok) {
    if(!ok) {
        cerr<<"failed on record "<<(total+1)<<"\n";
        exit(1);
    }
}
void check() {
    for(int i=0;i<N;++i){
        for(auto x:A[i]) require(-D<=x && x<=D);
        if(i>=U) require(0<dot(A[i],A[i]) && dot(A[i],A[i])<=D*D);
    }
    bool spanU=false,spanV=false;
    for(int a=0;a<N;++a)for(int b=a+1;b<N;++b)for(int c=b+1;c<N;++c){
        for(int k=0;k<4;++k) {
            int i=(k+1)%4,j=(k+2)%4,l=(k+3)%4;
            auto &r=A[a],&s=A[b],&t=A[c];
            // cyclic reordering of three columns has positive parity
            minor3[a][b][c][k]=(k%2?-1:1)*
                (r[i]*(s[j]*t[l]-s[l]*t[j])+r[j]*(s[l]*t[i]-s[i]*t[l])+r[l]*(s[i]*t[j]-s[j]*t[i]));
        }
    }
    for(int a=0;a<N;++a)for(int b=a+1;b<N;++b)
    for(int c=b+1;c<N;++c)for(int d=c+1;d<N;++d) {
        I det=0;
        for(int k=0;k<4;++k) det+=A[a][k]*minor3[b][c][d][k];
        minor4[a][b][c][d]=det;
        if(d<U && det)spanU=true;
        if(a>=U && det)spanV=true;
    }
    require(spanU && spanV);
    for(int a=0;a<U;++a)for(int b=a+1;b<N-3;++b)
    for(int c=b+1;c<N-2;++c)for(int d=c+1;d<N-1;++d)
    for(int e=max(U,d+1);e<N;++e){
        const int id[]={a,b,c,d,e};
        int n=1;
        while(id[n]<U)++n;
        I q[5],w[5][5][4];
        for(int i=0;i<5;++i) {
            int rest[4],m=0;
            for(int j=0;j<5;++j) if(j!=i) rest[m++]=id[j];
            q[i]=(i%2?-1:1)*minor4[rest[0]][rest[1]][rest[2]][rest[3]];
        }
        for(int i=0;i<n;++i)for(int j=n;j<5;++j){
            int rest[3],m=0;
            for(int p=0;p<5;++p)if(p!=i && p!=j) rest[m++]=id[p];
            for(int k=0;k<4;++k) w[i][j][k]=((i+j)%2?1:-1)*minor3[rest[0]][rest[1]][rest[2]][k];
        }
        // Cofactors for the 5 by 6 system A*x = s*h or s*g.
        for(int mask=0;mask<16;++mask){
            I s[5];
            for(int i=0;i<5;++i)s[i]=((mask>>i)&1)?-1:1;
            I h=0,g=0;
            for(int i=0;i<n;++i)g+=s[i]*q[i];
            for(int i=n;i<5;++i)h-=s[i]*q[i];
            if(h==0 || g==0 || (h<0)!=(g<0))continue;
            h=abs(h);g=abs(g);
            R x{};
            for(int i=0;i<n;++i)for(int j=n;j<5;++j){
                I sg=s[i]*s[j];
                for(int k=0;k<4;++k)x[k]+=sg*w[i][j][k];
            }
            for(int i=0;i<5;++i)
                require(abs(dot(x,A[id[i]]))==(i<n?h:g));
            bool feasible=true;
            for(int i=0;i<N;++i)
                if(abs(dot(x,A[i]))>(i<U?h:g)){ feasible=false; break; }
            if(feasible) {
                W norm=0;
                for(I y:x) norm+=(W)y*y;
                const W H=(W)h*h,G=(W)g*g;
                require(norm*(D*D)<H-H/100+G);
                require(norm*(D*D)<=9*G);
            }
        }
    }
}
int main(){
    int n,index;
    while(cin>>n){
        for(int i=0;i<4;++i) require(bool(cin>>index));
        for(auto& r:A)for(auto& y:r)require(bool(cin>>y));
        check();
        ++total;
    }
    require(cin.eof() && total>0);
    cout<<"Checked "<<total<<" eight-cylinder covers.\n";
}
