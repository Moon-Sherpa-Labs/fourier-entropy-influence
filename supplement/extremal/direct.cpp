// Full unpruned truth-table sweep, one process, no threads.
// Reads a certified lower log table and no search cutoff. Outputs counts,
// masks within one edge of minimum boundary, and all unresolved comparisons.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include <cstdlib>

using std::uint64_t;
using std::uint32_t;
using std::int32_t;
using std::int8_t;

static void require(bool ok) {
    if (!ok) throw std::runtime_error("direct invariant failed");
}
static int pc(uint32_t x){return __builtin_popcount(x);}
struct Half {
    int8_t a[16];
    unsigned weight, cut;
};
struct Bucket {
    uint64_t count=0;
    uint64_t first=UINT64_MAX, last=0;
    uint64_t maxLower=0;
};
static int lower[33];
static uint64_t cost[16][33][33];
static int opt[17];
static Bucket counts[17][81];

template<int D>
void sweep() {
    constexpr int N=1<<D, H=N/2, L=1<<H;
    constexpr uint64_t area=uint64_t(N)*N;
    constexpr uint64_t I0=2*N*D;
    uint64_t H0=lower[N-2]+(N-1)*lower[2];
    int maxInternal=0;
    for(int k=0;k<=N/2;k++) {
        if(k) maxInternal+=pc(k-1);
        opt[k]=maxInternal;
    }
    // Pack three nonnegative sums. At D<=5 the completed energy is at most
    // D*N*N <= 5120 and norm is N*N <= 1024, so neither 13-bit field carries.
    for(int s=0;s<H;s++) for(int i=-H;i<=H;i++) for(int j=-H;j<=H;j++){
        uint64_t entropy=lower[std::abs(i+j)]+lower[std::abs(i-j)];
        uint64_t mass=(i+j)*(i+j)+(i-j)*(i-j);
        uint64_t degree=mass*pc(s)+(i-j)*(i-j);
        cost[s][H+i][H+j]=(entropy<<26)+(mass<<13)+degree;
    }
    std::vector<Half> rows(L);
    for(int u=0;u<L;u++) {
        auto& r=rows[u];r.weight=pc(u);r.cut=0;
        for(int x=0;x<H;x++)for(int bit=1;bit<H;bit*=2)
            if((x&bit)==0) r.cut+=((u>>x)^(u>>(x+bit)))&1;
        // Direct sums, no fast transform. All pairs of these rows are used below.
        for(int s=0;s<H;s++) {
            int w=0;
            for(int x=0;x<H;x++)
                w+=(((u>>x)^pc(s&x))&1)?-1:1;
            r.a[s]=static_cast<int8_t>(w+H);
        }
    }
    uint64_t visited=0, potential=0, listed=0;
    for(unsigned u=0;u<L;u++) {
        const auto& x=rows[u];
        std::array<const uint64_t*,H> table{};
        for(int i=0;i<H;++i) table[i]=cost[i][int(x.a[i])];
        for(unsigned v=0;v<L;v++) {
            const auto& y=rows[v];
            const uint32_t mask=(uint32_t(u)<<H)|v;
            unsigned k=x.weight+y.weight;
            k=std::min(k,unsigned(N-k));
            const unsigned cut=x.cut+y.cut+pc(u^v);
            // All N coefficients enter these paired terms for every table.
            uint64_t packed=0;
            for(int s=0;s<H;s++) packed+=table[s][int(y.a[s])];
            require((packed&8191)==2*N*cut && ((packed>>13)&8191)==area);
            const uint64_t score=packed>>26;
            ++visited;
            require(cut<=unsigned(D*N/2) && k<=N/2 && 2*opt[k]+cut>=D*k && ((D*k-cut)&1)==0);
            Bucket& z=counts[k][cut];
            z.count++;
            z.first=std::min(z.first,uint64_t(mask));
            z.last=mask;
            z.maxLower=std::max(z.maxLower,score);
            if(k==0) {require(score==0 && cut==0);continue;}
            const uint64_t energy=2*N*cut;
            // Every table whose rigorous entropy interval could reach the point
            // benchmark is sent to the exact power comparator. No pruning by edges.
            if((score+area)*I0>=H0*energy) {
                std::cout<<"potential "<<mask<<" "<<score<<" "<<energy<<"\n";
                ++potential;
            }
            // Additional audit stream of masks based on the raw edge count only.
            if(pc(mask)<=N/2 && (D*k-cut)/2+1>=unsigned(opt[k])) {
                std::cout<<"edge "<<mask<<"\n";
                ++listed;
            }
        }
    }
    require(visited==(uint64_t(1)<<N));
    for(int k=0;k<=N/2;k++)for(int b=0;b<=D*N/2;b++) {
        const auto& z=counts[k][b];
        if(z.count)
            std::cout<<"bucket "<<k<<" "<<b<<" "<<z.count<<" "<<z.first<<" "<<z.last<<" "<<z.maxLower<<"\n";
    }
    std::cout<<"end "<<D<<" "<<visited<<" "<<potential<<" "<<listed<<"\n";
}
int main() {
    std::ios::sync_with_stdio(false);
    int d;require(bool(std::cin>>d));require(d>=0 && d<=5);
    const int N=1<<d;
    if(!d) {std::cout<<"bucket 0 0 2 0 1 0\nend 0 2 0 0\n";return 0;}
    for(int i=0;i<=N;i++){
        require(bool(std::cin>>lower[i]));
        require(lower[i]>=0 && lower[i]<=N*N*4096);
    }
    if(d==1)sweep<1>();
    if(d==2)sweep<2>();
    if(d==3)sweep<3>();
    if(d==4)sweep<4>();
    if(d==5)sweep<5>();
    return 0;
}
