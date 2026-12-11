// Each line is an ordinary one-byte-order graph6 graph with at most 10 vertices.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using I = std::int64_t;
struct Graph {
    int size;
    int adj[11]{}, degree[11]{};
    explicit Graph(const std::string &line) {
        size = int(line[0])-63;
        if (size<3 || size>10 || line.size() != 1+size_t((size*(size-1)/2+5)/6))
            throw std::runtime_error("expected a single graph6 graph of order 3..10");
        int bit=0;
        for(int j=1;j<size;++j)for(int i=0;i<j;++i,++bit){
            int word=line[1+bit/6]-63;
            if(word<0||word>63)throw std::runtime_error("invalid graph6 character");
            if(word & (32>>(bit%6))){
                adj[i]|=1<<j; adj[j]|=1<<i; ++degree[i]; ++degree[j];
            }
        }
    }
};
struct Candidate {
    int m,n,mn;
    std::array<int,3> weights,multiplicities;
    I seen=0,possible=0,matches=0;
    explicit Candidate(int m,int n):m(m),n(n),mn(m*n),
        weights{2*n,m+n-1,2*m},
        multiplicities{n*(n-1)/2,m*n,m*(m-1)/2} {}
    bool eligible(const Graph &g) const {
        // Short all vertices except i,j for a resistance lower bound.
        // Delete all except the direct edge and the two-edge paths for an upper bound.
        std::array<int,8> histogram{};
        for(int j=1;j<g.size;++j)for(int i=0;i<j;++i){
            const int di=g.degree[i], dj=g.degree[j], edge=(g.adj[i]>>j)&1;
            const int common=__builtin_popcount(unsigned(g.adj[i]&g.adj[j]));
            const int bottom=di*dj-edge, top=di+dj-2*edge;
            int mask=0;
            for(int k=0;k<3;++k){
                if(weights[k]*bottom>=mn*top && weights[k]*(common+2*edge)<=2*mn)
                    mask|=1<<k;
            }
            if(!mask)return false;
            ++histogram[mask];
        }
        for(int set=1;set<7;++set){
            int available=0,need=0;
            for(int t=1;t<8;++t)if(t&set)available+=histogram[t];
            for(int k=0;k<3;++k)if(set&(1<<k))need+=multiplicities[k];
            if(available<need)return false;
        }
        return true;
    }
    bool matches_exactly(const Graph &g) const {
        // Fraction-free elimination of the grounded Laplacian against the identity.
        const int r=g.size-1;
        I a[10][20]{};
        for(int i=0;i<r;++i)for(int j=0;j<r;++j){
            a[i][j]=i==j?g.degree[i]:-((g.adj[i]>>j)&1);
            a[i][r+j]=i==j;
        }
        I last=1;
        for(int k=0;k<r;++k){
            const I pivot=a[k][k];
            if(!pivot)throw std::runtime_error("input must consist of connected graphs");
            for(int i=0;i<r;++i)if(i!=k){
                for(int j=k+1;j<2*r;++j){
                    const __int128 num=__int128(pivot)*a[i][j]-__int128(a[i][k])*a[k][j];
                    const __int128 quot=num/last;
                    if(quot*last!=num || quot<std::numeric_limits<I>::min() ||
                       quot>std::numeric_limits<I>::max())
                        throw std::runtime_error("nonintegral or oversized intermediate");
                    a[i][j]=static_cast<I>(quot);
                }
                a[i][k]=0;
            }
            last=pivot;
        }
        // Check the inverse identity exactly before using the computed integers.
        for(int i=0;i<r;++i)for(int j=0;j<r;++j){
            __int128 sum=__int128(g.degree[i])*a[i][r+j];
            for(int t=0;t<r;++t)if(g.adj[i]&(1<<t))sum-=a[t][r+j];
            if(sum!=(i==j?last:0))throw std::runtime_error("inverse identity fails");
        }
        std::array<int,3> counts{};
        for(int i=0;i<r;++i)for(int j=i+1;j<=r;++j){
            __int128 res=a[i][r+i];
            if(j<r)res+=__int128(a[j][r+j])-2*__int128(a[i][r+j]);
            int k=0;
            while(k<3 && mn*res!=__int128(last)*weights[k])++k;
            if(k==3)return false;
            ++counts[k];
        }
        return counts==multiplicities;
    }
    bool is_target(const Graph &g) const {
        // Test every adjacency against the bipartition defined by the degree classes.
        for(int i=0;i<g.size;++i) {
            if(g.degree[i]!=m && g.degree[i]!=n)return false;
            for(int j=0;j<i;++j)
                if(bool(g.adj[i]&(1<<j))!=(g.degree[i]!=g.degree[j]))return false;
        }
        return true;
    }
    void consider(const Graph &g) {
        ++seen;
        if(!eligible(g))return;
        ++possible;
        if(!matches_exactly(g))return;
        ++matches;
        if(!is_target(g))throw std::runtime_error("nonisomorphic match");
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 2;
    const int size=std::stoi(argv[1]);
    if(size<8||size>10)return 2;
    std::vector<Candidate> tests;
    for(int n=3;n+2<=size-n;++n)tests.emplace_back(size-n,n);
    std::ios::sync_with_stdio(false);
    std::string line;
    while(std::getline(std::cin,line)){
        if(line.empty())continue;
        Graph g(line);
        if(g.size!=size)return 2;
        for(auto &c:tests)c.consider(g);
    }
    for(auto &c:tests)std::cout<<c.m<<" "<<c.n<<" "<<c.seen<<" "<<c.possible<<" "<<c.matches<<"\n";
}
