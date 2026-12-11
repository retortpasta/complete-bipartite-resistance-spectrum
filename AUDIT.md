# Independent checks of the resistance-multiset result

## Analytic steps

For short pairs $uw$ and $vw$, write $s=e_u+e_v-2e_w$. The identity $s^TL^+s=4a-R_{uv}$ follows by expanding the three resistance forms. Testing the lower bound $36/(6N-2n+2)$ against $4a-b$ gives the numerator $2(3m^2-mn-2m-14n^2-9n-1)$ after multiplication by $mn$. With $k=3m-7n$, three times the polynomial in parentheses is $k^2+13kn-2k-41n-3$. Its value at $k=4$ is $11n+5$ and it increases thereafter.

At the exceptional boundary $m=3n-1$, the voltage difference at a nonterminal of a short pair has absolute value strictly below $2n$, by Section 5. The only allowed nonzero absolute value is $2n-2$. Modulo $2n-2$, the harmonic equation at that vertex therefore reduces to $2n(A_{xu}-A_{xv})=0$. For $n\ge3$, the two possible terminal incidences must agree. Swapping short twins then proves the required transitivity. This argument covers $K_{3,8}$ without relying on the imbalance inequality.

For the bipartite argument, if the competitor has part sizes $p,q$, the Kirchhoff index of $K_{p,q}$ follows from its positive Laplacian eigenvalues $p,q,p+q$ with their standard multiplicities. Strict increase under deletion follows by testing the deleted edge's own pair. For a balanced competitor the strict comparison with the target minimum reduces to $(m-n)(m+n)>2m$, which holds when $m-n\ge2$.

## Finite checks

A repeat of the supplied exact census produced 7,123 graphs at order 8, 194,066 at order 9, and 9,743,542 at order 10. Its four target multisets each had one realization. The code checks the defining integer matrix identity for its candidate grounded Laplacian inverses. The source of the unlabeled biconnected graphs in both checks is nauty's `geng -C`.

An independent check solves every grounded Laplacian system in the field modulo $1{,}000{,}000{,}007$ and compares the full histogram directly, without the pairwise filters in the exact census. This modulus exceeds every principal minor that occurs as a pivot numerator. Indeed the complete graph dominates every graph on the same vertices in positive semidefinite order. Its principal minor of size $j<N$ is $N^{j-1}(N-j)\le N^{N-2}\le 10^8$. Connectedness makes each grounded leading minor positive. Thus the modular pivots exist and any exact match survives. Each target graph itself realizes the exact histogram.

The unfiltered modular run confirmed one graph per target across all three orders.

| Target | Graphs checked | Unique surviving graph6 string |
| --- | ---: | --- |
| $K_{3,5}$ | 7,123 | `G?B~vo` |
| $K_{3,6}$ | 194,066 | `H??F~z{` |
| $K_{3,7}$ | 9,743,542 | `I???F~}~_` |
| $K_{4,6}$ | 9,743,542 | `I??F~z{~?` |

To reproduce the second check, extract the C++ block and feed it the nauty graphs.

```sh
sed -n '/^```cpp$/,/^```$/{/^```/!p;}' AUDIT.md > audit.cpp
c++ -O3 -std=c++17 audit.cpp -o audit
for n in 8 9 10; do geng -q -C "$n" | ./audit; done
```

```cpp
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
using Z = std::int64_t;
constexpr Z p = 1000000007;
Z inverse(Z a) {
    Z b=1;
    for (Z k=p-2; k; k/=2,a=a*a%p) if(k%2) b=b*a%p;
    return b;
}
int main() {
    std::string s;
    long count=0, matches[5]={};
    while(std::cin >> s) {
        ++count;
        int n=s.front()-63, h=n-1, bit=0;
        Z a[10][20]={};
        for(int v=1;v<n;++v) for(int u=0;u<v;++u,++bit)
            if((s[1+bit/6]-63) & (32 >> (bit%6))) {
                ++a[u][u];
                if(v<h) {
                    ++a[v][v];
                    a[u][v]=a[v][u]=p-1;
                }
            }
        for(int i=0;i<h;++i) a[i][h+i]=1;
        for(int i=0;i<h;++i) {
            if(!a[i][i]) return 2;
            const Z scale=inverse(a[i][i]);
            for(int c=i;c<2*h;++c) a[i][c]=a[i][c]*scale%p;
            for(int j=0;j<h;++j) if(i!=j) {
                Z q=p-a[j][i];
                for(int c=i;c<2*h;++c) a[j][c]=(a[j][c]+q*a[i][c])%p;
            }
        }
        auto b=[&](int i,int j) {return i==h||j==h?Z(0):a[i][h+j];};
        for(int q=3;q<=(n==10?4:3);++q) {
            int m=n-q;
            std::array<int,3> freq{};
            for(int j=1;j<n;++j) for(int i=0;i<j;++i) {
                Z scaled=(b(i,i)+b(j,j)-2*b(i,j)+2*p)*m*q%p;
                if(scaled==2*q) ++freq[0];
                if(scaled==n-1) ++freq[1];
                if(scaled==2*m) ++freq[2];
            }
            if(freq==std::array<int,3>{q*(q-1)/2,q*m,m*(m-1)/2}) {
                ++matches[q];
                std::cout<<"K("<<q<<","<<m<<") "<<s<<'\n';
            }
        }
    }
    std::cout<<count<<' '<<matches[3]<<' '<<matches[4]<<'\n';
}
```
