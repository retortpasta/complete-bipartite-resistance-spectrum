# Complete bipartite graphs are determined by their resistance spectra

**Yusuke Saito · 13 December 2026 · AI-assisted with OpenAI Codex · Unrefereed manuscript**

**Abstract.** Assign one ohm to each edge of a finite connected simple graph. We show that the multiset of effective resistances between distinct vertices determines every complete bipartite graph up to isomorphism. This gives a proposed proof of Conjecture 4.1 of Liu, Pan, Jin and Li. In the three-value case the main obstruction is a vertex incident with both a smallest and a largest resistance. We exclude such vertices by counting long pairs in neighborhoods and then by decomposing the trace of an auxiliary adjacency matrix. The argument is analytic throughout.

## 1. Statement and electrical identities

**Theorem.** Let $m,n$ be positive integers. If a finite connected simple graph $G$ has the same multiset of pairwise effective resistances as $K_{m,n}$, with unit edge resistances in both graphs, then $G$ is isomorphic to $K_{m,n}$.

Liu, Pan, Jin and Li [1] establish the balanced and almost balanced cases, the case of a part of size two, and the range $m>3n+1$ for $m\ge n$. We give the details for all sizes. Our earlier note [2] treated some further families. Here the small cases also follow directly, without a graph census.

The multiset has one entry for each unordered pair of distinct vertices, so it fixes the order $N=m+n$. Assume $m\ge n$. Let $D_i$ be the degree of $i$, $N(i)$ its neighbor set, and $A_{ij}$ the adjacency indicator. A **partner** of $i$ means another vertex, whether adjacent or not. Let $L$ be the Laplacian of $G$, $L^+$ its Moore–Penrose inverse, $R$ the labeled resistance matrix and $J$ the all-ones matrix. Writing $\Pi=I-J/N$ gives

$$
 R_{ij}=(e_i-e_j)^T L^+(e_i-e_j),\qquad L^+=-\tfrac12\Pi R\Pi .
$$

The first identity computes the voltage drop under unit current. The second follows by expanding and double centering, since $L^+\mathbf1=0$. Consequently a labeled resistance matrix determines $L$ and every edge. Also $\sum_{ij\in E(G)}R_{ij}=N-1$ by summing the quadratic forms over edges and using $\operatorname{tr}(L^+L)=N-1$.

For the target, the Laplacian acts by $m$ on the zero-sum subspace of the $n$-vertex part, by $n$ on its counterpart in the $m$-vertex part, and by $N$ along the remaining direction perpendicular to $\mathbf1$. A demand across parts has squared projection lengths $1-1/n$, $1-1/m$ and $1/n+1/m$ on these three spaces. Thus the scaled matrix $S=mnR$ has the following multiset, merging equal values.

| Location in the target | Scaled value | Multiplicity |
|:---|:---:|---:|
| Within the smaller part | $a=2n$ | $\binom n2$ |
| Across parts | $b=m+n-1$ | $mn$ |
| Within the larger part | $c=2m$ | $\binom m2$ |

Our main tool is the local identity, valid for each $j\ne i$,

$$
 q_i:=2mn-\sum_{x\sim i}S_{ix}
     =\sum_{x\sim i}(S_{ij}-S_{xj}). \tag{1}
$$

In fact $L(S_{\cdot j}-S_{\cdot i})=2mn(e_i-e_j)$, by expanding the resistances. Its $i$-th coordinate gives (1). At a minimum pair $ij$, we have $q_i\le S_{ij}A_{ij}$. At a maximum pair we have $q_i\ge S_{ij}A_{ij}$. In particular an endpoint of a minimum pair cannot be incident with an edge attaining a strictly larger maximum.

For $x=e_i-e_j$, Cauchy–Schwarz on $\mathbf1^\perp$ gives

$$
 R_{ij}(D_i+D_j+2A_{ij})=(x^TL^+x)(x^TLx)\ge4. \tag{2}
$$

Equality holds exactly when $x$ is an eigenvector of $L$, equivalently when $i,j$ have identical neighbors outside their pair. We call such vertices twins. Swapping them is an automorphism. For a nonedge we also use $R_{ij}\ge1/D_i+1/D_j$: sending one unit of current costs at least $1/D_i$ in the incident edges of $i$ and $1/D_j$ at $j$ by Cauchy–Schwarz, and the two sets of edges are disjoint.

## 2. The cases with a small part or at most two values

For $n=1$ the target has resistances one and, when present, two. An edge on a cycle has resistance less than one by the parallel path along the cycle. Thus $G$ is a tree. Its resistances are graph distances, so diameter at most two makes it a star.

Suppose $n\ge2$ and $m=n$ or $n+1$. There are two values $b<c$ with $c=2m$. If $D_z<n$ then $q_z\ge c$, excluding every smaller entry in its row by (1). A row consisting entirely of $c$ off the diagonal gives $q_y=c$ for every neighbor $y$ of $z$, by (1) with reference $z$. This would propagate through $G$, contrary to the presence of $b$. Hence $D_z\ge n$ for all $z$.

For $m=n$, the sum of edge resistances now gives $|E(G)|\le n^2$, so equality holds, every degree is $n$ and every edge is of type $b$. All $n^2$ such entries are used. Every nonedge attains equality in (2) at value $c$. A vertex and its $n-1$ nonneighbors therefore have the same open neighborhood of size $n$. This gives the required complete bipartite graph.

For $m=n+1$, suppose $D_i=m+h$ with $h>0$. Then $q_i<0$, so its row has only $b=2n$ off the diagonal and $q_i=-2nh$. Taking a neighbor as reference gives $q_i\ge b-2(D_i-1)=-2h$, a contradiction. A degree-$m$ vertex meeting a pair of value $c$ would have $q_i=0$. All its neighbors would be at value $b$ from it and $c$ from the opposite endpoint. The pair is a nonedge by (1), and the degree sum is at least $N$, so it has a common neighbor. This neighbor would meet both a minimum pair and a maximum edge. Thus every endpoint of a $c$-pair has degree $n$. Fix one such endpoint. Its $m-1$ nonneighbors must all be at value $c$ by (2), and so also have degree $n$. Equality in (2) gives identical open neighborhoods. The resulting independent set of size $m$ exhausts the multiplicity of $c$. The remaining entries equal $b$, as required.

For $n=2$ and $m\ge4$, the maximum unscaled resistance is one. An edge attaining it would be a bridge, giving resistance greater than one between some two vertices across the cut. Indeed unit current between them must cross that edge and at least one further edge. Let $e_a,e_b$ count edges of the other two types. The edge sum gives $4e_a+(m+1)e_b=2m(m+1)$. Since $e_a\le1$ and $m+1>4$, we have $e_a=0$ and $e_b=2m$. The unique short pair is a nonedge, so (2) forces both degrees to be $m$, the maximum possible at those endpoints. Their edges exhaust the graph.

## 3. Three distinct values and a degree bound

We henceforth take $n\ge3$ and $d=m-n\ge2$. Write $\alpha=b-a=d-1$ and $\beta=c-b=d+1$. Call a pair short, middle or long according as $S_{ij}$ is $a,b$ or $c$. The set $P$ consists of vertices with no long partner, $Q$ of vertices with no short partner, and $W$ of vertices having both. Members of $W$ are called mixed. For now $P$ and $Q$ can overlap.

If $W$ is empty, short and long pairs have disjoint endpoint sets. Their multiplicities require at least $n$ and $m$ endpoints respectively. This forces equality in both counts, with every pair within each set of its assigned type and all cross pairs middle. Double centering then proves the theorem. Our task for $d\ge3$ will be to establish precisely this separation.

**Lemma 1.** Every vertex has degree at least $n$.

Suppose a vertex $z$ has degree at most $n-1$. Then $q_z\ge c$, so $z\in Q$. If $r$ neighbors of $z$ are at distance $b$, we have $q_z=c(n-\deg z)+\beta r$. All other neighbors are joined to $z$ by long edges and thus belong to $Q$. If $S_{zj}=b$ for any $j$, the local identity gives $q_z\le b+\alpha r$, since only those $r$ neighbors could be short to $j$. This is impossible because $c>b$ and $\beta>\alpha$. Thus $S_{zj}=c$ for every $j\ne z$.

Put $Y=N(z)$ and $U=V\setminus(\{z\}\cup Y)$. Applying the identity with $j=z$ gives $q_i=c$ on $Y$ and $q_i=0$ on $U$. In particular $Y\subseteq Q$. For $y\in Y$ and any other $j\in Q$, a middle distance would give $q_y\le b$ by the local identity. Thus all such pairs are long.

Let $F$ be any connected component of the induced graph on $U$. If $i\in F$ and $S_{ij}=c$, all neighbors of $i$ are long to $j$, by $q_i=0$. Propagating along paths in $F$ shows that $j$ lies outside $F$ and is long to every vertex of $F$. Hence there is no long pair in $F$. In addition, if $y$ is adjacent to $x\in F$ but long to any $i\in F$, propagation from $i$ with fixed partner $y$ would make $xy$ a long edge, contradicting $q_x=0$. If $i,j\in F$ had $S_{ij}=b$, every neighbor of $i$ would then be at distance $b$ from $j$, by the same identity. This property propagates along a path to $j$ and contradicts $S_{jj}=0$. Consequently all pairs in $F$ are short. The multiplicity of $a$ gives $|F|\le n$.

Every short pair lies within some such component. Indeed endpoints in $Y$ or at $z$ are excluded. For a nonadjacent short pair $i,j$ the inequality

$$
 \deg i+\deg j\ge 2m
$$

follows from (2). Both degrees are at most $m$ by $q_i=q_j=0$, so equality holds and both have degree $m$. Then every neighbor of $i$ is short to $i$ because $\sum_{x\sim i}S_{ix}=2mn$. These $m$ neighbors all belong to its component of $U$, contradicting the size bound. Therefore every short pair is adjacent. A singleton component would now belong to $Q$ and could have no neighbor in $Y$ because those pairs are long. Connectivity rules this out.

For $i\in F$ let $r_i$ count its neighbors in $Y$. Their distances to $i$ are all $b$. Taking $j\in F$ distinct from $i$, each of these neighbors must also be at distance $b$ from $j$. Indeed it cannot be short to $j$ and cannot be long to any vertex in $F$. The local identity at $i$ with reference $j$ gives $0=a-\alpha r_i$. Hence $r_i=2n/\alpha>0$. The equality $\sum_{x\sim i}S_{ix}=2mn$ now reads $2n(|F|-1)+br_i=2mn$, which gives $|F|+r_i=m$.

Choose a neighbor $y\in Y$ of $i$. Every vertex of $F$ has middle distance to $y$, and any other member of $Y$ is long to $y$. The local identity at $i$ with reference $y$ becomes $0=b-\beta(r_i-1)$. Substituting $r_i=2n/\alpha$ gives $2n=d(d-1)$ and $r_i=d$. Thus every component has order $m-d=n$. The multiplicity of $a$ allows exactly one component, so $\deg z=|Y|=m-1>n-1$, the desired contradiction.

**Lemma 2.** Every endpoint of a long pair has degree at most $m-1$.

At such a vertex $i$, $q_i\ge0$ gives $D_i\le m$. At equality $q_i=0$, every neighbor is short to $i$ and, by (1), long to any fixed long partner $j$ of $i$. The nonadjacent pair $i,j$ has degree sum at least $N$ by Lemma 1. A common neighbor would meet a short pair and a long edge, which is impossible.

## 4. Parts differing by two

Let $m=n+2$. Here $a=2n$, $b=2n+1$, $c=2n+4$. We first show that no degree exceeds $m$.

Suppose $D_i=m+h$ with $h\ge1$. Since $q_i\le-2nh<0$, $i$ has no long partner. Let $k$ count its middle edges, so $-q_i=2nh+k$. If $k>0$, applying (1) to a middle neighbor gives

$$
 2nh+k\le 3(D_i-1)-b=n+2+3h.
$$

Thus $(2n-3)h+k\le n+2$, forcing $h=1$ and $n\le4$. For $n=3$, at most three of the six neighbors are short to $i$, whereas $k\le2$. For $n=4$ we get $k=1$, so all six short pairs are at $i$. Take a short neighbor $j$. Among the other six neighbors let $v$ be the number long to $j$. The rest are middle to $j$, and (1) gives $6+3v=a-q_i=17$, impossible.

Hence all $D_i$ neighbors are short to $i$. For each neighbor $j$, denote its numbers of short, middle and long partners among the other neighbors by $s_j,u_j,v_j$. Then

$$
 s_j+u_j+v_j=n+1+h,\qquad u_j+4v_j=2n(h+1).
$$

If $h\ge2$, then $3v_j\ge2n(h+1)-(n+1+h)\ge5n-3\ge3(n+1)$. This exceeds the total long incidence budget $m(m-1)$ after summing over more than $m$ neighbors. For $h=1$ we get $4s_j+3u_j=8$, whence $(s_j,u_j,v_j)=(2,0,n)$. The neighbors of $i$ use $n(n+3)/2$ long pairs, leaving just one elsewhere.

For $n=3,4$ the $n+3$ short pairs at $i$ already exceed $\binom n2$. Thus $n\ge5$. Among the $n-2$ nonneighbors of $i$ at least one, say $y$, has no long pair into $N(i)$. It follows that

$$
 2n=-q_i=\sum_{z\sim i}(S_{zy}-S_{iy})\le n+3,
$$

a contradiction. This proves the maximum degree bound.

### Identifying the high-degree vertices

Every nonedge between vertices of degrees at most $n+1$ is long, since $2/(n+1)>b/(mn)$. Some vertex has degree $m$, or else at least $mn+\binom n2$ edges would be required, exceeding $(n+1)^2=mn+1$. Let $X$ be the set of degree-$m$ vertices. By Lemma 2 they have no long partners, and $q_i\le0$ for each $i\in X$.

Any two vertices of $X$ are nonadjacent. Indeed a middle edge between them would force $q_i\ge b$, and a short edge would give $q_i\ge a-(m-1)>0$. A middle nonedge between $i,j\in X$ would force $q_i=q_j=0$, because neither has a long partner. Both endpoints would have exclusively short neighbors, and every neighbor of $i$ would be middle to $j$, contradicting the existence of a common neighbor. Thus every pair in $X$ is short and attains equality in (2).

Write $B$ for the common neighborhood of $X$, of size $m$. Partition $B=B_s\cup B_b$ by distance from $X$, well defined because the members of $X$ are twins. Put $k=|B_b|$, so $q_x=-k$ for $x\in X$. Let $T$ be the $n-|X|$ vertices outside $X\cup B$. Each $y\in T$ is middle to $X$, since a short nonedge would require $D_y\ge m$. Moreover $D_y=n+1$, since $1/n+1/m>b/(mn)$ for a possible degree of $n$.

Suppose $T$ is nonempty. No $y\in T$ can be short to $w\in B$. Such a pair would be adjacent, with equality in (2), contradicting their different adjacencies to $X$. Applying (1) at $x\in X$ with reference $y\in T$ gives

$$
 k=3|\{w\in B:S_{wy}=c\}|.
$$

Also $y$ has no long edge since $q_y\le2mn-2n(n+1)=2n<c$. If $y$ has $p_y$ short neighbors, then $q_y=n-1+p_y$. Applying (1) in the reverse direction gives

$$
 n-1+p_y=|N(y)\cap B_s|\le m-k.
$$

Thus $k\le3$. The value $k=0$ would make $y$ middle to every vertex of $B$, hence adjacent to all $m$ of them, impossible. Therefore $k=3$, and every $y\in T$ is adjacent to all $n-1$ members of $B_s$.

Each $u\in B_s$ is now adjacent to the $n$ vertices of $X\cup T$, leaving at most one further neighbor inside $B$. Every nonlong pair inside $B$ is an edge. Applying (1) at $x\in X$ with reference $u$ gives, with $s,v$ counting short and middle partners of $u$ in $B$,

$$
 4s+3v=4(m-1)-2n-k=2n+1 .
$$

But $s+v\le1$, a contradiction. Thus $T$ is empty. The $n$ vertices of $X$ account for every short pair. All cross pairs are middle and use every middle occurrence, leaving only long pairs inside $B$. This proves the theorem when $d=2$.

## 5. Short pairs between mixed vertices

**Lemma 3.** If $d\ge3$, no two mixed vertices form a short pair.

Suppose two mixed vertices form a short pair. By Lemma 2 each has degree at most $m-1$, so equality must hold in

$$
\deg u+\deg v+2\,\mathbf1_{u\sim v}\ge 2m.
$$

Thus they are adjacent twins of degree $m-1$. Conversely adjacent twins of this degree form a short pair. Equality of closed neighborhoods defines their class $T$, of size $t\ge2$. Swapping any two members preserves all resistances. Every short partner of $w\in T$ outside $T$ lies in $P$.

In fact every short partner of $w$ is a neighbor. If one such partner $v$ were a nonneighbor, the local identity would give $q_w\le0$, hence $q_w=0$, and all neighbors of $w$ would be short to $v$. Taking a long partner $z$ in the same identity, all those neighbors would also be long to $z$. Each would be mixed, so none could be adjacent to $z$, since a mixed vertex has $q_i\le a<c$ and an incident long edge forces $q_i\ge c$. Nor can $w$ be adjacent to $z$. This leaves $\deg z\le N-2-(m-1)=n-1$, a contradiction.

Let $U$ be the short neighbors of $w$ outside $T$ and $E$ the middle neighbors, of sizes $u,r$. The three sets $T,U,E$ are common to the entire class. A mixed vertex has no incident long edge, so

$$
t+u+r=m,\qquad q_w=a-\alpha r,\qquad q_w\ge\beta u.
$$

For the last bound evaluate the identity at a long partner of $w$, using $U\subseteq P$. Also $q_w<\beta t$. Otherwise adding the two lower bounds gives $\beta m\le4n+(3-d)r$, impossible for $d\ge3$.

Each $v\in U$ has degree at least $m$, since degree $m-1$ would give the same adjacent twins as above, contrary to $v\in P$. Hence $q_v\le0$. Two vertices in $U$ cannot be middle to each other, as the local identity would give $q_v\ge\alpha t>0$ from the common short neighbors in $T$ and the absence of long pairs at the other vertex. Thus every pair within $T\cup U$ is short. Its size is at most $n$ by the total short multiplicity. In particular $r\ge d$. For each $v\in U$, evaluating $q_w$ at $v$ yields $q_w=a-\alpha|\{y\in E:S_{vy}=b\}|$. Comparing with $q_w=a-\alpha r$, all of $E$ is middle to every member of $U$.

### The middle neighbors

For every $y\in E$, the identity for $q_w$ at $y$ now gives

$$
\beta\,|\{x\in E:S_{xy}=c\}|
=\alpha\bigl(r+1+|\{x\in E:S_{xy}=a\}|\bigr).
$$

In particular $y$ has a long partner in $E$. Since all $t$ members of $T$ are neighbors of $y$ at middle distance from this partner, $q_y\ge\beta t$.

We show $E\subseteq Q$. If $y\in E$ belongs to another mixed twin class of size $t'\ge2$ arising from a short mixed pair, then $w$ is in turn a middle neighbor of every member of that class. Applying the preceding inequalities to both classes gives $\beta t\le q_y<\beta t'$ and $\beta t'\le q_w<\beta t$, impossible. Any remaining mixed $y\in E$ has all its short partners in $P$. Since $q_y>0$, they are all adjacent to it. Choose such a partner $v$. It lies outside $U$, so $v$ is middle to all of $T$. Evaluating $q_y$ at $v$ gives

$$
\beta t\le q_y\le a-\alpha t.
$$

Consequently $t\le n/d$. For $d\ge4$ this contradicts $t\ge m-2n/\alpha> n/d$, by $2n\ge\alpha r+\beta u\ge\alpha(r+u)$. For $d=3$ let $s\ge1$ denote the number of short partners of $y$. Then $q_y=2mn-b\deg y+2s$ and $q_y\ge4s$ by its long partner. This yields $\deg y<2mn/b=n+2-2/(n+1)$. Thus $q_y\ge2n-2+2s\ge a$, again impossible. This proves the assertion about $E$.

### Counting long pairs

Every member of $E$ therefore has precisely $j=\alpha(r+1)/\beta$ long partners in $E$. We finish by considering the sign of $q_w$.

If $q_w>0$, all $n$ nonneighbors of $w$ must be long to it. Indeed short nonneighbors have already been excluded, and a middle nonneighbor $z$ gives $q_w\le\alpha u$ because all members of $T$ are middle to $z$ and those of $E$ have no short partners. This contradicts $q_w\ge\beta u$ and $q_w>0$. Denote these long nonneighbors by $D$. For $z\in D$ the local identity gives

$$
q_w\ge\beta\bigl(u+|\{y\in E:S_{yz}=b\}|\bigr).
$$

The other pairs from $z$ to $E$ are long. Counting long pairs between $T,D$, between $E,D$, and inside $E$ gives

$$
\binom m2 \ge nt+n(r+u-q_w/\beta)+rj/2
=n(m-q_w/\beta)+rj/2.
$$

After multiplication by $2\beta$ and rearrangement this says

$$
0\ge(d-3)n^2+\beta n-\beta d\alpha+2\alpha nr+\alpha r(r+1),
$$

impossible since $d\ge3$ and $r(r+1)\ge d(d+1)=d\beta$, leaving at least the positive term $\beta n$.

If $q_w=0$, then $u=0$ and every long partner of $w$ is long to all members of $E$. If $r>d$, then $j<r-1$, so each $y\in E$ has a middle partner in $E$. As the latter has no short partner, $q_y\le b$, so $y$ has no incident long edge. Thus no neighbor of $y$ is long to $w$. But the local identity evaluated at $w$ gives $q_y\ge b+\alpha(t-1)>b$ from the neighbors in $T$. Finally if $r=d$, then $t=n$. Each $y\in E$ has $q_y\ge\beta n$, hence $b\deg y\le2mn-\beta n=bn$ as $y\in Q$. All its neighbors belong to $T$. This disconnects $T\cup E$ from the remaining $n$ vertices, a final contradiction.

## 6. The remaining mixed vertices

Let $d\ge3$ and suppose $W$ is nonempty. By Lemma 3, all short partners of every $w\in W$ lie in $P$. Write $r_w$ for the number of these partners. No middle edge from $w$ goes to $P$, since (1) with that endpoint as reference would give $q_w\ge b>a$. Put

$$
 K=\frac{2mn}{b},\qquad k=\lfloor K\rfloor,\qquad \eta=2mn-bk .
$$

If $q_w=0$, every neighbor of $w$ is long to any long partner of $w$, so no neighbor lies in $P$. Applying (1) to a short partner then shows that every neighbor is short to that partner. Hence $N(w)\subseteq W$, all its incident edges are middle, and $D_w=K$.

If $q_w>0$, all its short partners are adjacent by (1). A long partner gives $q_w\ge\beta r_w$ since those short partners are in $P$. Consequently

$$
 0<2r_w\le q_w-\alpha r_w=2mn-bD_w\le a<b .
$$

Thus $D_w=k$ and $\eta>0$. At least one such vertex exists: otherwise the nonempty $W$ would have no edge to its complement, which contains a short partner in $P$. As $K$ is then nonintegral, every $w\in W$ satisfies the positive case. We have

$$
 q_w=\eta+\alpha r_w,\qquad 2r_w\le\eta,\qquad \beta r_w\le a.
 \tag{3}
$$

In particular $d\le2n-1$. Also $n+1\le k\le m-2$, since $K-n=n(d+1)/b>1$ and $m-K=m(d-1)/b>1$.

If $v\in P$ is short to a member of $W$, (2) gives $D_v\ge2m-2-k\ge m$. Equality at $m$ would force twins of different degrees. Hence $D_v>m$ and $q_v<0$. This makes $v$ short to every other vertex of $P$: a middle pair with reference in $P$ gives only nonnegative summands in (1). If some $x\in P$ had no short partner in $W$, then for any $w\in W$ the pair $wx$ would be a middle nonedge. The only neighbors of $w$ short to $x$ would be its $r_w$ partners in $P$, so $q_w=\alpha r_w$, contrary to (3). Thus $P$ is pairwise short and disjoint from $Q$.

Every middle pair from $w\in W$ to $W\cup Q$ is an edge. Indeed at a middle nonedge the positive contributions in (1) could come only from the $r_w$ neighbors in $P$, again giving $q_w\le\alpha r_w$. Conversely every edge from $w$ into $W\cup Q$ is middle. The multiplicity of short pairs gives $|W|+|P|\ge n$, so $|Q|\le m$.

### Counting common partners

On the vertex set $W$ let $A$ denote the adjacency matrix of the induced graph. Let $F$ and $H$ record the edges from $W$ to $P$ and $Q$, respectively. Let $D$ here denote the symmetric zero-diagonal matrix of **middle pairs** within $Q$, regardless of adjacency. Put $p=|P|$ and $q=|Q|$.

For $w\in W$ and $z\in W\cup Q$, $z\ne w$, let $t$ count their common middle partners in $W\cup Q$ and $h$ their common short partners in $P$. We claim

$$
 \beta t+\alpha h=\eta-2r_w+(\beta k-c)\mathbf1_{\{S_{wz}=b\}}.
 \tag{4}
$$

At a long pair the $r_w$ neighbors in $P$ contribute $\beta r_w+\alpha h$ to (1) and the others contribute $\beta t$. At a middle pair the first group contributes $\alpha h$, and the others contribute $b-\beta(k-r_w-1-t)$. Substitution of (3) proves (4). With $z\in W$ the symmetry of (4) gives the same $r_w$ for all $w$. Write this common positive number as $r$, including when $|W|=1$.

Writing (4) in blocks gives, with $J$ of the appropriate dimensions,

$$
 \beta(A^2+HH^T)+\alpha FF^T
  =(\beta k-\eta)I+(\eta-2r)J+(\beta k-c)A,
 \tag{5}
$$

$$
 \beta(AH+HD)=(\eta-2r)J+(\beta k-c)H .
 \tag{6}
$$

Indeed the diagonal on the left of (5) is $\beta(k-r)+\alpha r=\beta k-2r$. For a column $f$ of $F$ the reference vertex in $P$ gives

$$
 Af=\delta f+(\eta/\alpha)\mathbf1,\qquad \delta=k-a/\alpha .
 \tag{7}
$$

To see this, (1) at $w$ gives $q_w=a-\alpha(k-r-(Af)_w)$ for a short pair and $q_w=\alpha(r+(Af)_w)$ for a middle pair. Summing (7) over columns, using $F\mathbf1=r\mathbf1$, proves that $A$ is regular of degree

$$
 \ell=\delta+\frac{\eta p}{\alpha r}>\delta\ge1 .
$$

### A trace contradiction

Set $\gamma=k-c/\beta$. The bound $k\ge n+1$ gives $\gamma\ge(n-1)(d-1)/(d+1)>0$. We split the trace of $A$ over three mutually orthogonal invariant subspaces.

**First subspace.** The column space $V$ of $F$ contains $\mathbf1$ and is invariant by (7). On $V\cap\mathbf1^\perp$ the map $A-\delta I$ both takes values in the constants and preserves their orthogonal complement, hence vanishes. Thus the trace on $V$ equals $\ell+(\dim V-1)\delta\ge\ell$.

**Second subspace.** Project each column of $H$ orthogonally onto $V^\perp$ to form $U$, and let $V'$ be its column space. Since $H\mathbf1=(k-r-\ell)\mathbf1$, we have $U\mathbf1=0$. Projecting (6) gives

$$
 AU=U(\gamma I-D).
$$

In particular $V'$ is invariant, and $D$ preserves $\ker U$ and its orthogonal complement. By restriction of $U$ to $(\ker U)^\perp$, the operator $A$ on $V'$ is similar to $\gamma I-D$ on that complement. The complement is perpendicular to the constants, so its eigenvalues $\lambda_i$ for $D$ satisfy

$$
 \sum_i\lambda_i^2\le \|D-J/2\|_F^2=q^2/4 .
$$

Here the Frobenius norm squared is the sum of squared entries. All $q^2$ entries of $D-J/2$ are $\pm1/2$. The inequality follows by extending an orthonormal eigenbasis of the complement to an orthonormal basis of the full space. As $\gamma-\lambda\ge-\lambda^2/(4\gamma)$, the trace on $V'$ is at least $-q^2/(16\gamma)$. This argument includes an empty $Q$.

**Third subspace.** The orthogonal complement of $V+V'$ is the common kernel of $F^T,H^T$. On it, (5) implies that each eigenvalue is a root of

$$
 f(X)=\beta X^2-(\beta k-c)X-\beta k+\eta .
$$

We have $f(-1)=\eta-b<0$ and $f(-2)=2[(n-1)(m-1-k)+\beta]>0$. Hence one root lies strictly between $-2$ and $-1$ and the other is positive, since the sum is $\gamma>0$. A rational root in this negative interval cannot be an eigenvalue of an integer matrix, by the rational root theorem for the monic characteristic polynomial. If the two roots are irrational, they occur with equal multiplicities in this restriction: the common kernel is defined over the rationals and the restricted operator has rational characteristic polynomial. Their sum is positive. The third contribution to the trace is therefore nonnegative.

### Completing the trace estimate

For $d=3$, $k=n+1$ and $\eta=2n-2$ give $r=1$ by (3). Thus $\ell=1+(n-1)p\le k-r=n$, forcing $p=1$, $\ell=n$ and $H=0$. The first trace contribution is positive and the second vanishes. This contradicts the zero diagonal of $A$.

For $4\le d\le2n-1$ we have $k\ge n+2$ exactly when $n(d-3)\ge2(d-1)$. The exceptions $(n,d)=(3,4),(4,4),(5,4),(3,5)$ give $\eta=6,9,12,8$ respectively, each violating $\eta+\alpha\le a$. In the remaining range,

$$
 4\delta-m\ge3n+8-d-\frac{8n}{d-1},\qquad
 4\gamma-m\ge3n-d-\frac{8(n-1)}{d+1}.
$$

Both right sides are concave functions of $d$. At $4$ their values are $n/3+4$ and $(7n-12)/5$. At $2n-1$ they are $n+9-4n/(n-1)$ and $n-3+4/n$. The four endpoint values are positive for $n\ge3$, so both lower bounds are positive throughout the interval. Thus $16\gamma\delta>m^2\ge q^2$, and

$$
 0=\operatorname{tr}A\ge\ell-\frac{q^2}{16\gamma}>0 .
$$

This final contradiction excludes all mixed vertices. The separation argument of Section 3 recovers the labeled resistance matrix up to permutation, and hence the graph. This completes the proof.

## 7. Sources and reproducibility

**[1]** Xiang-Yang Liu, Xiang-Feng Pan, Yong-Yi Jin and Li-Cheng Li. [Characterization of Complete Bipartite Graphs via Resistance Spectra](https://arxiv.org/abs/2512.14195), arXiv:2512.14195v1, 2025. See especially [Conjecture 4.1](https://arxiv.org/html/2512.14195v1#S4).

**[2]** Yusuke Saito. [Recovering complete bipartite graphs from resistance data](https://github.com/retortpasta/complete-bipartite-resistance-spectrum/blob/8b1f4ec8367eec994ea790164b6199f7f7775684/paper/main.pdf), initial note, 11 December 2026. The present manuscript supersedes that partial result.

The [reproduction materials](https://github.com/retortpasta/complete-bipartite-resistance-spectrum) check rational examples, polynomial identities and the trace estimates. A separate census repeats the small-order experiments of [2]. The proof above uses neither the census nor a numerical eigenvalue calculation. OpenAI Codex assisted with the proof, calculations, review and writing. This manuscript has not undergone external peer review.
