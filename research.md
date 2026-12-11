# Recognizing complete bipartite graphs from pairwise resistances

Yusuke Saito · 11 December 2026 · AI-assisted research note · Unrefereed

## Result

Let every edge of a finite connected simple graph have resistance one. Write its effective resistances between unordered pairs of distinct vertices into a single multiset, retaining the multiplicities and discarding the vertex labels.

**Theorem.** For integers $m>n\ge 3$ satisfying $3m\ge 7n+4$, the resistance multiset of $K_{m,n}$ determines that graph among all finite connected simple graphs.

**Theorem for a part of size three.** Every $K_{3,m}$, for every positive integer $m$, is determined by its resistance multiset among all finite connected simple graphs. The proof combines the analytic criterion, a separate argument at $m=8$, a finite exhaustion for $m=5,6,7$, and the previously established small cases. The same exhaustion settles $K_{4,6}$.

**Theorem for bipartite competitors.** For all positive $m,n$, every connected simple bipartite graph with the resistance multiset of $K_{m,n}$ is isomorphic to it. When both target parts have size at least two, every graph with this multiset is also 2-connected. In particular, any counterexample to the general conjecture must be 2-connected and contain an odd cycle.

Liu, Pan, Jin and Li prove the result for $m>3n+1$, for balanced and almost balanced parts, and when the smaller part has two vertices. Their Conjecture 4.1 asks for all pairs of parts. This note extends the imbalance range to an asymptotic ratio of $7/3$. For example it covers $K_{3,9}$, $K_{4,11}$ and $K_{5,13}$.

[Primary source, Theorems 3.1–3.4 and Conjecture 4.1](https://arxiv.org/html/2512.14195v1)

## 1. Electrical identities

Write $N=m+n$, $L$ for the graph Laplacian, $P=I-\mathbf1\mathbf1^T/N$, and $L^+$ for the Moore–Penrose inverse. With $e_i$ a coordinate vector and $R$ the hollow matrix of labeled resistances, unit-current injection gives

$$
R_{ij}=(e_i-e_j)^T L^+(e_i-e_j),\qquad L^+=-PRP/2.
$$

Indeed the first expression is the voltage drop for the demand $e_i-e_j$. Expand it into diagonal and off-diagonal entries of $L^+$. The diagonal terms disappear under double centering, giving the second expression because $PL^+P=L^+$. In particular, a labeled $R$ recovers $L$ and hence every edge.

For later use set $f_x=mn(R_{xv}-R_{xu})$ for a fixed pair $u,v$. Expansion of $R$ gives

$$
Lf=2mn(e_u-e_v).
$$

In particular $f$ is harmonic at every other vertex. The same identity evaluated at $u$ and divided by $mn$ gives the local rule

$$
2=\deg(u)R_{uv}+\sum_{x\sim u}(R_{ux}-R_{vx}).
$$

We use the resistance triangle inequality and its equality case. For $x$ different from $u,v$, the voltage $f_x$ lies between the terminal voltages by the harmonic maximum principle. It can equal the terminal value at $u$ only if all paths from $x$ to $v$ pass through $u$. To see this, equality propagates to every neighbor of a harmonic vertex and hence along every path up to the first terminal. The resulting voltage inequalities give $|R_{xv}-R_{xu}|\le R_{uv}$ with strict inequality if the graph has no cut vertex. If $t$ is a cut vertex separating $x$ and $y$, the unit current passes through $t$ and $R_{xy}=R_{xt}+R_{ty}$.

In $K_{m,n}$ the Laplacian acts by $m$ on zero-sum vectors supported on the part of size $n$, by $n$ on those supported on the part of size $m$, and by $N$ on vectors that are constant on each part and perpendicular to $\mathbf1$. Substitution into the voltage formula gives the three distinct values

$$
a=\frac2m,\qquad b=\frac{m+n-1}{mn},\qquad c=\frac2n
$$

with multiplicities $\binom n2$, $mn$ and $\binom m2$, respectively. For the cross value, the squared projections of a cross demand onto the three spaces are $1-1/n$, $1-1/m$ and $1/n+1/m$. Our hypothesis gives $m>2n$ and $a<b<c$.

## 2. Recognizing the short-distance classes

Suppose $H$ has the same resistance multiset. Its number of vertices is $N$, as recovered from the multiset size. Write $t_i=N-1-\deg_H(i)$ for the degree of vertex $i$ in the complement graph. For any pair $i,j$, the edge $ij$ if present and all length-two paths between them are parallel in the network consisting of these paths alone. If $A_{ij}$ indicates adjacency, the number of common neighbors is at least $\deg i+\deg j-2A_{ij}-(N-2)$. By deleting other edges we can only reduce conductance. Therefore
$$
1/R_{ij}\ge A_{ij}+\tfrac12|N(i)\cap N(j)|
\ge (N-t_i-t_j)/2 .
$$
Since $R_{ij}\ge a=2/m$, we get $t_i+t_j\ge n$ for all $i\ne j$.

Suppose $uw,vw$ are distinct pairs of resistance $a$. Set $s=e_u+e_v-2e_w$ and let $\overline L$ be the complement Laplacian. Expanding in complement degrees and adjacency indicators gives
$$
 s^T\overline Ls=t_u+t_v+4t_w-2\overline A_{uv}
          +4\overline A_{uw}+4\overline A_{vw}
 \ge 2n-2.
$$
Indeed $t_u+t_w$ and $t_v+t_w$ are each at least $n$. As $L+\overline L=NP$ and $s^Ts=6$, we have $s^TLs\le6N-2n+2$. Cauchy–Schwarz in an eigenbasis of $L$ on $\mathbf1^\perp$ yields
$$
 4a-R_{uv}=s^TL^+s\ge \frac{36}{s^TLs}\ge \frac{36}{6N-2n+2}.
$$
The first equality is the polarization identity for $s=(e_u-e_w)+(e_v-e_w)$. The right side exceeds $4a-b$ when
$$
 3m^2-mn-2m-14n^2-9n-1>0.
$$
In fact, on writing $k=3m-7n$, three times the left side is $k^2+13kn-2k-41n-3$, positive for $k\ge4$ and $n\ge3$. We conclude $R_{uv}<b$ and hence $R_{uv}=a$.

Thus equality or short resistance defines an equivalence relation. Every short class has size at most $n$ by the total multiplicity of $a$.

## 3. Recovering twins by harmonicity

Fix a short pair $u,v$. Their terminal values $f_u,f_v$ are $2n,-2n$. For $x$ outside this pair either both $R_{xu},R_{xv}$ are $a$ or both belong to $\{b,c\}$. Every such $f_x$ is a multiple of $h=m-n+1$ because $mn(c-b)=h$. Reducing $Lf=0$ at $x$ modulo $h$ gives

$$
2n\big(\mathbf1_{xu\in E}-\mathbf1_{xv\in E}\big)\equiv0\pmod h.
$$

If $h$ does not divide $2n$, this forces $u$ and $v$ to have identical neighborhoods outside the pair. Since $h>n$, the only exceptional case has $h=2n$ and $m=3n-1$.

In the exceptional case, the 2-connectivity proved in Section 5 gives $|f_x|<2n$ at every nonterminal. Since $h=2n$ divides $f_x$, we have $f_x=0$. Harmonicity again forces identical external neighborhoods.

For any short pair of these twins let $A_{uv}$ be its adjacency indicator. Their common degree $k$ satisfies $L(e_u-e_v)=(k+A_{uv})(e_u-e_v)$. It follows that $a=2/(k+A_{uv})$, so each endpoint of a short pair has degree at least $m-1$.

## 4. Separating the large distances

Let $u$ be an endpoint of a short pair and suppose $R_{uv}=c$ for some $v$. Put $k=\deg u$. Among the neighbors of $u$ at most $n-1$ belong to its short class. The local rule and $R_{vx}\le c$ give

$$
2\ge k a+(k-n+1)(b-a)\ge (m-1)a+(m-n)(b-a).
$$

The last expression equals $2+((m-n)(m-n-1)-2n)/(mn)$, strictly greater than two since $m>2n$ and $n\ge3$. Hence the sets of endpoints of short and long pairs are disjoint. Their respective sizes are at least $n$ and $m$ by the multiplicities. As there are only $N$ vertices, the two sets have exactly those sizes. Every pair in the first set is short, every pair in the second is long, and every cross pair has resistance $b$. This is the labeled resistance matrix of $K_{m,n}$ after a permutation of labels. Double centering and inversion recover its Laplacian, proving the theorem.

## 5. Excluding cut vertices at every imbalance

Let $m\ge n\ge2$. At $m=n$ the ratio of largest to smallest resistance is less than two. The same holds at $m=n+1$. A cut vertex would give an additive triple of distances, which rules out these cases. For $m\ge n+2$ the three distinct distances in Section 1 are ordered $a<b<c$. If a sum of two allowed values is again allowed, the only possibilities are $a+a=b$ at $m=3n+1$, $a+a=c$ at $m=2n$, and $a+b=c$ at $m=3n-1$, as direct substitution shows. In particular $2b>c$ when $n>1$. These parameter choices are distinct.

Suppose $t$ were a cut vertex. For any component $D$ after removal of $t$, every resistance between $t$ and $D$ can be measured in the subgraph induced by $D\cup\{t\}$. Other components are attached only at $t$ and carry no current. Its minimum resistance is at least $2/(|D|+1)$ by comparison with the complete graph on that many vertices.

In the two double-value cases all vertices must have resistance $a$ to $t$, since distances across different components add. Thus every component has at least $m-1$ vertices. This would give $N\ge2m-1$, impossible for $m\ge n+2$.

In the case $m=3n-1$, additivity forces exactly two components. The vertices in one component are all at distance $a$ from $t$ and those in the other all at distance $b$. Indeed the distance for a single vertex forces the opposite type in any other component. Three components cannot have pairwise opposite types. The first component has at least $m-1$ vertices. The second together with $t$ contains at most $n+1$ vertices. Its resistances to $t$ are at least $2/(n+1)$, strictly greater than $b$ since
$$
 2mn-(m+n-1)(n+1)=2(n-1)^2>0\qquad(m=3n-1).
$$
The contradiction proves 2-connectivity in all cases.

## 6. All bipartite competitors

Order the target parts as $n\le m$. If the competitor is bipartite, its part sizes $p\le q$ sum to $N$. Its labeled edge set is contained in the corresponding $K_{p,q}$. Write $F$ for the sum of all unordered pairwise resistances, also called the Kirchhoff index. Summing the explicit resistances, or multiplying the trace of $L^+$ by $N$, gives
$$
 F(K_{p,q})=\frac{N^2(N-1)}{pq}-2N+1 .
$$
Rayleigh monotonicity gives $F(K_{m,n})=F(H)\ge F(K_{p,q})$, whence $pq\ge mn$ and $q\le m$. If $q=m$, the two complete bipartite graphs coincide up to labels. Any deleted edge strictly increases the effective resistance between its endpoints: the edge was in parallel with the network after deletion. The competitor is connected, so deletion of even one edge would make $F(H)>F(K_{p,q})$. Therefore $H=K_{p,q}$.

It remains to exclude $q<m$. This requires $m-n\ge2$, so the minimum target resistance is $2/m$ if $n\ge2$. For $n=1$, the target is a star whose multiset consists of $N-1$ entries of value one and all remaining entries of value two. A connected graph with all resistances at least one must be a tree, since every edge on a cycle has resistance less than one. On a tree resistance is graph distance, so diameter at most two forces a star. We may therefore assume $n\ge2$. When $p<q$, every resistance in $K_{p,q}$ is at least $2/q>2/m$, by the three formulas and $q-p\ge1$. When $p=q=N/2$, the minimum resistance is $4(N-1)/N^2$, also strictly larger than $2/m$ because $(m-n)N>2m$. Deleting edges never decreases a resistance, so both possibilities contradict the multiset. The case $N=2$ has only one connected graph.

## 7. The entire family with a part of size three

At $m=3n-1$, $n\ge3$, the conclusion of Section 3 holds even without the short-class estimate from Section 2. Take a short pair $u,v$. Section 5 gives $|f_x|<2n$ at nonterminals. The three nonzero positive differences of the scaled resistances are $2n-2,2n,4n-2$. Therefore every nonterminal voltage is divisible by $2n-2$, and $2n-2$ does not divide $2n$. The harmonic congruence at each nonterminal shows that $u,v$ are twins. The transposition of twins preserves the graph and all resistances. If $uw$ and $vw$ are both short, swapping $u$ and $w$ proves $uv$ short too. Short classes therefore have size at most $n$. Section 4 now applies since $m>2n$.

For $K_{3,m}$, the original paper and the star case cover $m=1,2,3,4$. The boundary argument covers $m=8$. The imbalance theorem covers $m\ge9$. To finish $m=5,6,7$ we generated each simple biconnected graph of the corresponding order once up to isomorphism, using nauty's `geng -C`. Section 5 justifies this restriction. For order ten we also tested $K_{4,6}$.

| Target | Graphs generated | After pairwise bounds | Exact matches |
|---|---:|---:|---:|
| $K_{3,5}$ | 7,123 | 256 | 1 |
| $K_{3,6}$ | 194,066 | 1,173 | 1 |
| $K_{3,7}$ | 9,743,542 | 3,452 | 1 |
| $K_{4,6}$ | 9,743,542 | 189,343 | 1 |

Here is why the filters preserve every candidate. With $i,j$ fixed and $A$ their adjacency indicator, shorting all other vertices together yields
$$
 R_{ij}\ge (d_i+d_j-2A)/(d_i d_j-A).
$$
Indeed the two stars incident to $i,j$ reduce to two parallel-edge bundles joined in series, in parallel with the optional edge. Deleting every edge except the direct edge and the two-edge paths gives $1/R_{ij}\ge A+|N(i)\cap N(j)|/2$. For each pair mark which target values fit both bounds. For each subset of target values, the sum of its target multiplicities cannot exceed the number of pairs permitting some value in that subset.

The survivors are checked using integer fraction-free elimination on the grounded Laplacian. If $M$ is that matrix, the program computes an integer $D>0$ and a matrix $B$ and explicitly checks $MB=DI$ before using $B/D$ as the inverse. Padding by a zero ground row and column, the pairwise resistance is $(B_{ii}+B_{jj}-2B_{ij})/D$. Exact cross multiplication and multiplicity matching leave one graph in each row. Its degrees define the two parts, and the program verifies every adjacency against those parts. The counts of generated biconnected graphs also match [OEIS A002218](https://oeis.org/A002218). The enumeration relies on the isomorph-free generator from [McKay and Piperno's nauty](https://users.cecs.anu.edu.au/~bdm/nauty/).

Run `python3 -I -B run_census.py` with `nauty-geng` or `geng` on the executable path and a GCC- or Clang-compatible C++17 compiler. An explicit generator path can be supplied with `--geng`. The original run used nauty 2.7. The checker validates each census row, generator exit and solver exit.

## 8. Scope and verification

The general conjecture includes pairs outside this range. For example $K_{5,7}$ satisfies neither this sufficient condition nor the parameter families established in the cited paper. The proof uses the simplicity and unit conductances of the graph. In particular the Euclidean argument uses an upper bound for $L$ supplied by the complete simple graph.

The accompanying Python script verifies the multiset from an exact grounded Laplacian inverse, reconstructs that Laplacian from the labeled resistance entries, and illustrates the threshold. The tests use rational arithmetic and include the first qualifying larger part for each $3\le n\le100$. The analytic and finite arguments are given in Sections 1–7. Literature checked on 11 December 2026 includes the original preprint and later searches by title and conjecture. The analysis has not undergone peer review.
