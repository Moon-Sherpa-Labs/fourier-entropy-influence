// Independent six-bit cross-check. No recursion by edge deficit.
// First evaluate every 5-cube mask, then test all ordered pairs that
// could meet the given edge minima. Separately enumerate k <= 6 naively.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U=std::uint64_t;
using V=std::uint32_t;
static void check(bool b){if(!b)throw std::runtime_error("six-bit validation failed");}
static int ones(U u){return __builtin_popcountll(u);}
static int P[33],threshold[33],price[65];
static std::vector<V> halves[33][81];
static std::vector<U> screens, small6, all6;
static U tested[7], unresolved[7], lowermax[7], counts[33], intervals[33];
static U Hpoint;
static int values[64][64];

static inline int edges(V a) {
    return ones(a & (a>>1) & 0x55555555u)+ones(a & (a>>2) & 0x33333333u)
           +ones(a & (a>>4) & 0x0f0f0f0fu)+ones(a & (a>>8) & 0x00ff00ffu)
           +ones(a & (a>>16));
}
static int edge64(U a) {
    return edges(V(a))+edges(V(a>>32))+ones(V(a)&V(a>>32));
}
static U score(U mask,int k,int e) {
    // Unnormalized Fourier transform with full integrated energy check.
    int a[64];
    for(int i=0;i<64;i++)a[i]=(mask>>i)&1?-1:1;
    for(int z=1;z<64;z*=2)for(int x=0;x<64;x+=2*z)for(int j=x;j<x+z;j++) {
        int l=a[j],r=a[j+z]; a[j]=l+r; a[j+z]=l-r;
    }
    int norm=0,energy=0;U L=0;
    for(int j=0;j<64;j++){
        int w=a[j]*a[j];norm+=w;energy+=ones(j)*w;
        L+=price[std::abs(a[j])];
    }
    check(norm==4096 && energy==128*(6*k-2*e));
    return L;
}
static bool close(U lower,int cut) {
    return (lower+4096)*768>=Hpoint*128*cut;
}
static void split() {
    // Determine requested 5-cube bins using only the loose cross-edge
    // upper bound min(i,j), then fill them by an unpruned direct scan.
    int least[33];
    std::fill(least,least+33,81);
    for(int k=1;k<=32;k++)if(threshold[k]<=P[k])
        for(int i=0;i<=k;i++)
            least[i]=std::min(least[i],threshold[k]-P[k-i]-std::min(i,k-i));
    U seen=0;
    for(U m=0;m<(U(1)<<32);m++) {
        int i=ones(m),e=edges(V(m));++seen;
        check(e<=P[i]);
        if(e>=least[i])halves[i][e].push_back(V(m));
    }
    check(seen==(U(1)<<32));
    std::cout<<"full half scan "<<seen<<"\n";
    for(int k=1;k<=32;k++)if(threshold[k]<=P[k]) {
        for(int i=0;i<=k;i++){
            int j=k-i;
            for(int a=0;a<=P[i];a++)for(int b=0;b<=P[j];b++) {
                if(a+b+std::min(i,j)<threshold[k])continue;
                for(V x:halves[i][a])for(V y:halves[j][b]){
                    int e=a+b+ones(x&y);
                    if(e<threshold[k])continue;
                    U mask=U(x)|(U(y)<<32);
                    check(ones(mask)==k && e==edge64(mask));
                    U L=score(mask,k,e);
                    if(close(L,6*k-2*e)){
                        std::cout<<"possible "<<mask<<" "<<L<<"\n";intervals[k]++;
                    }
                    screens.push_back(mask);counts[k]++;
                }
            }
        }
        std::cout<<"matched-bin "<<k<<" "<<counts[k]<<" "<<intervals[k]<<"\n";
    }
    std::sort(screens.begin(),screens.end());
    check(std::adjacent_find(screens.begin(),screens.end())==screens.end());
}
static void brute(U mask,int start,int k,const int* c) {
    // Every minority set of sizes one through six, regardless of cutoff.
    for(int x=start;x<64;x++){
        U next=mask|(U(1)<<x);
        int a[64];U L=0;
        for(int s=0;s<64;s++) {
            int v=c[s]-2*values[x][s];
            a[s]=v;L+=price[std::abs(v)];
        }
        const int j=k+1,e=edge64(next);
        ++tested[j];lowermax[j]=std::max(lowermax[j],L);
        if(close(L,6*j-2*e)) {
            ++unresolved[j];small6.push_back(next);
        }
        if(e>=threshold[j])all6.push_back(next);
        if(j<6)brute(next,x+1,j,a);
    }
}
int main(int argc,char** argv) {
    check(argc==2);
    for(int i=1;i<=32;i++)P[i]=P[i-1]+ones(i-1);
    for(int k=1;k<=32;k++){check(bool(std::cin>>threshold[k]));check(0<=threshold[k] && threshold[k]<=P[k]+1);}
    for(int i=0;i<=64;i++){check(bool(std::cin>>price[i]));check(price[i]>=0 && price[i]<=4096*4096);}
    Hpoint=price[62]+63*price[2];
    split();
    for(int x=0;x<64;x++)for(int s=0;s<64;s++)values[x][s]=(ones(x&s)%2)?-1:1;
    int initial[64]={64};
    brute(0,0,0,initial);
    for(int k=1;k<=6;k++)std::cout<<"direct-small "<<k<<" "<<tested[k]<<" "<<unresolved[k]<<" "<<lowermax[k]<<"\n";
    std::vector<U> local;
    for(U m:screens)if(ones(m)<=6)local.push_back(m);
    std::sort(all6.begin(),all6.end());
    check(all6==local);
    std::sort(small6.begin(),small6.end());
    for(U m:small6)std::cout<<"direct-close "<<m<<"\n";
    std::ofstream result(argv[1],std::ios::binary);
    for(U m:screens)for(int p=0;p<8;p++)result.put(char(V(m>>(8*p))&255));
    result.close();check(bool(result));
    std::cout<<"paired masks "<<screens.size()<<" direct-small kept "<<local.size()<<"\n";
}
