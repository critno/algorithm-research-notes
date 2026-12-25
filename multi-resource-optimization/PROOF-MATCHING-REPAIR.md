# Budgeted perfect matchings in general graphs
## Linear repair, small reservations and scalar augmentation

25 December 2026. Consolidated research note. The three separate working notes are preserved. This version uses the stronger total repair lemma in Part I throughout. It includes the resource path and partial matching algorithms as appendices. Equation numbers are local to each part.

### Problem and conclusions

The input is an arbitrary undirected graph of even order $n$, $d\ge1$ nonnegative rational edge costs and one budget per coordinate. Discard edges positive in zero-budget rows and normalize the remaining budgets to one. For $0<\varepsilon\le1$, the desired output is an actual perfect matching costing at most $1+\varepsilon$ in every coordinate whenever a strict integral perfect matching exists. All results here concern resources only. Write $B=(C_0/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits})$. The polynomial exponent is an absolute constant. All algorithms are deterministic.

The following two results are unconditional statements about general graphs.

* In a nonempty graph admitting a perfect matching, a matching of edges each absent from every perfect matching has size at most $4(\alpha-1)$, where $\alpha$ is the independence number. In particular, if $M$ has deficit $k$ and $M\cup C$ has a perfect matching for an arbitrary other graph $C$ on the same vertices, a single weighted matching call buys at most $k+4\alpha(C)$ edges outside $M$ to obtain a perfect matching.
* For any sequence of adaptive cardinality-increasing scalar matching calls with minimum cost of additions at most $q$ in each queried direction, the increase in every coordinate through $k$ calls can be bounded by $(8d+4k)q$. The directions are explicitly computed and use no scalar price oracle beyond ordinary weighted matching.

The following **budget guarantees have additional hypotheses**. Let $K_0$ be the constant of Appendix A. A cheap edge costs at most $\tau$ in every coordinate and $C$ is the cheap subgraph.

| Sufficient condition | Running time |
|---|---|
| $C$ has a perfect matching and $(K_0d+4\alpha(C))\tau\le\varepsilon/2$. It also suffices for $C$ together with the extracted partial matching to have a perfect matching. | $B$ |
| $\alpha(C)\le a$ and $(K_0d+8a)\tau\le\varepsilon/2$. No cheap perfect matching is assumed. | $2^{O(a\log(2+a))}B$ |
| A specified partition into $r$ cheap cliques and $(K_0d+3r)\tau\le\varepsilon/2$, with arbitrary edges between cliques. | $2^{O(r)}B$ |
| A regular spectral expander with small local average cost in each coordinate, as in Part III. | $B$ |
| The same reservoir after excluding $b$ specified arbitrary vertices, under the degree and cost bounds of Part III. | $2^{O(b)}B$ |

In particular these are polynomial for fixed $\varepsilon$ and $d=O(\log n)$ when the respective extra exponents are $O(\log n)$. The cheap-graph test of the first row has no exponential dependence on its independence number. In that row neither the independence number nor a witness of the condition has to be supplied.

The unrestricted budget approximation is **open in this argument**. A strict integral perfect matching does not by itself give cheap completion, small independence number or small scalar increments. An example at the end makes this distinction explicit. The proof uses standard theorems of Tutte, Kotzig, weighted general matching optimization, rational polyhedral decomposition, Hobby–Rice, Hoeffding and the symmetric Lovász local lemma. The path subroutine and partial matching arguments in the appendices are prior ingredients of this project.

# Part I. Forbidden edges and linear total repair

## 1. A packing lemma for forbidden edges

In an undirected graph $A$ admitting a perfect matching, call an edge forbidden if **no** perfect matching of $A$ contains it. Write $\alpha(A)$ for the independence number.

**Lemma.** If $A$ is nonempty and admits a perfect matching, every matching $P$ composed of forbidden edges satisfies
$$
 |P|\le4(\alpha(A)-1).
 \tag{1}
$$
The number of forbidden edges themselves can be much larger. The disjointness in the statement is essential.

**Proof.** Induct on the number of vertices, with the empty matching immediate. Choose an edge $uv\in P$. The graph $A-\{u,v\}$ has no perfect matching, so by Tutte's theorem some set $T$ in it leaves more than $|T|$ odd components. By parity it leaves at least $|T|+2$. Set $S=T\cup\{u,v\}$ and $h=|S|\ge2$. As $A$ has a perfect matching, $A-S$ has at most $h$ odd components. It therefore has exactly $h$.

Fix any perfect matching $N$ of $A$. Each odd component of $A-S$ must use an $N$-edge to $S$, leaving exactly one such edge in each odd component and exhausting every vertex of $S$. Let $R$ be the $h$ partners of $S$ outside it. Every even component of $A-S$ retains a perfect matching from $N$. Every odd component $U$ retains a perfect matching after deleting its unique vertex of $R$. Call the resulting possibly disconnected or empty graph $U'$ in either case.

At most $2h$ edges of $P$ meet $S\cup R$. For every other edge of $P$ in a graph $U'$, that edge is still forbidden in $U'$. A perfect matching there using it could replace the restriction of $N$ there, producing a perfect matching of $A$ containing the edge. For each nonempty $U'$ the induction bound on remaining edges is at most $4(\alpha(U)-1)$. For an empty $U'$ the same upper bound is valid since $U$ was nonempty. The distinct components $U$ of $A-S$ are mutually nonadjacent. Their independence numbers sum to at most $\alpha(A)$. Thus
$$
 |P|\le 2h+4\sum_U(\alpha(U)-1)
 \le 2h+4(\alpha(A)-h)\le4(\alpha(A)-1),
$$
where the last inequality uses $h\ge2$. Induction uses smaller graphs throughout and does not require connectivity. This proves (1).

## 2. A single exact repair operation

Let $C$ be any spanning graph and $M$ any matching on its vertex set, possibly using other edges. Suppose only that $C\cup M$ has a perfect matching. Choose a perfect matching $N$ of $C\cup M$ maximizing $|N\cap M|$, by an ordinary zero-one weighted general matching call. If $M$ has edge deficit $k=|V|/2-|M|$, then
$$
 |M\setminus N|\le4\alpha(C),\qquad
 |N\setminus M|\le k+4\alpha(C).
 \tag{2}
$$
If the residual graph in the following proof is nonempty, both $4\alpha(C)$ terms can be replaced by $4(\alpha(C)-1)$.

Indeed remove all vertices of the common matching $N\cap M$ from $C\cup M$ to form $A$. The restriction of $N$ is a perfect matching in $A$. Every edge of $P=M\setminus N$ is forbidden in $A$. Otherwise replacing the residual matching by one that uses such an edge would retain all of $N\cap M$ and at least one more old edge. This contradicts optimality. Since $P$ is a matching, (1) gives the first assertion, using $\alpha(A)\le\alpha(C)$. The second follows from $|N|-|M|=k$. If $A$ is empty the claim is immediate. In particular one need not find any forbidden-edge sets or compute an independence number in order to perform the operation.

The use of $C\cup M$ in (2) is important. It is sufficient for the current matching to make a perfect completion possible together with $C$. The graph $C$ alone can fail Tutte's condition.

## 3. Consequences for simultaneous budgets

Use nonnegative normalized resources, $d\ge1$ and $0<\varepsilon\le1$. Take the partial-matching theorem of Appendix A. From any LP mixture of mean cardinality $r$ and costs at most $t$ it produces in $(C_0/\eta)^{O(d)}\operatorname{poly}(\text{input bits})$ a matching of size at least $r-K_0d$ and costs at most $(1+\eta)t$. It uses the general matching polytope with odd cuts. All graph tests and weighted optimizations in this note are ordinary general matching operations.

### 3.1. No exponential dependence on independence when a cheap completion exists

Let $C$ consist of all edges with each cost at most $\tau$. Compute a partial matching $M$ from the feasible full-matching LP with tolerance $\varepsilon/2$. If $C\cup M$ admits a perfect matching, use (2). Every newly inserted edge belongs to $C$. Therefore the actual answer has costs bounded by
$$
 c_i(N)\le 1+\varepsilon/2+(K_0d+4\alpha(C))\tau .
 \tag{3}
$$
In particular the target follows if
$$
 (K_0d+4\alpha(C))\tau\le\varepsilon/2 .
 \tag{4}
$$
A sufficient condition independent of $M$ is that $C$ itself admit a perfect matching. In this case only LP feasibility is needed for the initial step. The running time is deterministic $(C_0/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits})$, even when $\alpha(C)$ is unbounded as a function of $d$ and $\varepsilon$. One may try all thresholds given by the finitely many maximum-coordinate edge costs, reuse the same partial matching and check the resulting perfect matchings. This implementation does not need an estimate of $\alpha(C)$.

An equivalent useful implementation first finds $M$ and then uses the **first threshold** where $C\cup M$ has a perfect matching, as well as any higher thresholds desired. For each threshold the number of new edges in (2) is exactly computable. A posteriori success is guaranteed if this number times the threshold is within the unused budget in every row, or if the directly verified actual costs pass.

As an example, the cheap graph could be a disjoint union of $a$ large even cliques with $a=\lceil\sqrt n\rceil$ up to parity. The independence number is $a$. For $d=O(\log n)$, (4) allows $\tau$ of order $\varepsilon/\sqrt n$. A full perfect matching chosen arbitrarily in the cheap graph could cost order $\varepsilon\sqrt n$. The near-feasible partial matching plus (2) avoids paying for that whole matching. All other edges are unrestricted and no intercluster metric or expansion is required.


# Part II. Certifying an unknown reservation

## 1. Statements

Let $G$ be an arbitrary undirected graph of even order with $d\ge1$ nonnegative rational resource rows, positive budgets normalized to one, and $0<\varepsilon\le1$. Delete all edges positive in a zero-budget row first. Write $c(P)$ for the vector of edge sums. We assume there is a perfect matching $F$ with $c(F)\le\mathbf1$. The algorithm must output an actual perfect matching with all costs at most $1+\varepsilon$.

We use the deterministic partial-matching theorem of Appendix A. Let $K_0$ be its absolute constant for the **edge cardinality** deficit, so a fractional mixture of mean size at least $r$ and mean costs at most $t$ yields an actual matching of size at least $r-K_0d$ and costs at most $(1+\eta)t$ in $(C/\eta)^{O(d)}\operatorname{poly}(\text{input bits})$. Its LP uses actual matching polytopes, including odd-set inequalities. We also use the deterministic ordinary multi-budget path theorem on a DAG.

### Theorem A

Suppose the graph $C$ consisting of edges of cost at most $\tau$ in **each** row has independence number at most $a\ge1$, and
$$
 (K_0d+8a)\tau\le\varepsilon/2 .
 \tag{1}
$$
Then the desired perfect matching can be found deterministically in
$$
 2^{O(a\log(2+a))}(C_0/\varepsilon)^{O(d)}
              \operatorname{poly}(\text{input bits}) .
 \tag{2}
$$
It suffices to provide the integer upper bound $a$ and use the threshold from (1). There is no need to solve maximum independent set to run the algorithm. The claimed implication is for instances satisfying the bound. Taking $a\log(2+a)=O(d+\log n)$ gives the target dimension dependence with an absolute polynomial graph exponent. For $d=\Theta(\log n)$ and fixed tolerance this includes $a=O(\log n/\log\log(3+n))$.

### Theorem B

Suppose the vertices are partitioned into $r$ specified nonempty blocks, each of which induces a complete graph of edges costing at most $\tau$ in each coordinate, and
$$
 (K_0d+3r)\tau\le\varepsilon/2 .
 \tag{3}
$$
Then a deterministic bound is
$$
 2^{O(r)}(C_0/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits}) .
 \tag{4}
$$
The full target dependence holds for $r=O(d+\log n)$. All edges outside the specified cheap cliques are arbitrary. Other edges may also be available inside the blocks. The algorithm can retain expensive interblock edges in the final matching. It does **not** replace every block by an arbitrary cheap internal matching, whose total cost could grow with $n$.

The proof is based on reserving a small matching $J$ from the budget of a hidden witness, independently approximating a large remaining partial matching, deleting only actual conflicts and then using a short repair. The reservation certifies the **existence** of a perfect matching in the cheap graph after deleting its endpoints. That certificate may itself cost far more than the budget. It is used to prove the existence of short augmentations, not as the final completion.

## 2. Small reservation by uniqueness

We use Kotzig's bridge theorem in its classical form: every nontrivial connected graph with a unique perfect matching contains a bridge belonging to this matching. We first record an implication. In a connected graph with a unique perfect matching of $q$ edges the independence number is at least $(q+1)/2$.

For the proof, remove a matching bridge $xy$. On the side of $x$ remove $x$ as well, and on the side of $y$ remove $y$ as well. Every remaining component has a unique perfect matching by restriction and uniqueness. If both sides have remaining vertices, the two sides together have at least two components. Summing the inductive lower bounds gives at least $(q-1+2)/2$. If the $x$ side was a singleton, $x$ is independent of every vertex on the other side except $y$. Add $x$ to the independent sets in the remaining components, and use symmetry for $y$. The base of a single edge is immediate. For disconnected graphs sum the component bounds.

Take any perfect matching $F$. Among subsets $J\subseteq F$ such that $C-V(J)$ has a perfect matching, take an inclusion-minimal one. Such a subset exists by taking $F$ itself first. In the graph on $V(J)$ consisting of $J$ and the cheap edges on these vertices, $J$ is the unique perfect matching. Indeed a different one contains a nontrivial alternating cycle with $J$, all of whose non-$J$ edges are cheap. Removing the corresponding $J$-edges from the reservation and adding the opposite cycle edges to the former cheap completion contradicts minimality. Equivalently, if there are parallel edges, one may first discard all but one cheap realization of each adjacency in the auxiliary simple graph. A reserved edge with a cheap parallel realization could itself be released. Thus the uniqueness argument in the simple graph suffices.

The auxiliary graph has independence number at most $a$. The preceding bridge argument proves
$$
 |J|\le 2a .
 \tag{5}
$$
In particular when $F$ is the strict witness the reserved edges and the remaining edges of $F$ have a simultaneous **additive budget split**. We do not need to compute this particular inclusion-minimal set.

## 3. Short cheap augmentations even through noncheap matched edges

Suppose a graph on the currently available vertices has a cheap spanning subgraph $C'$ of independence number at most $a$ with a perfect matching. Let $M$ be any nonperfect matching, with edges permitted outside $C'$. There is a simple $M$-augmenting path all of whose additions lie in $C'$, adding at most $3a$ edges.

Existence without the length bound follows by taking the symmetric difference with the cheap perfect matching. Choose a shortest eligible path and write its successive vertices as
$$
 x_0,y_0,x_1,y_1,\ldots,x_{\ell-1},y_{\ell-1}.
$$
Here $x_i y_i$ are cheap nonmatching edges, $y_i x_{i+1}$ are matching edges and $x_0,y_{\ell-1}$ are exposed. Let $I$ contain those indices $j$ for which $x_i x_j$ is cheap for some $i<j$. All $x_j$ with $j\notin I$ form an independent set in $C'$, so there are at most $a$ such indices.

For $j\in I$ fix one such $i$. There is no cheap edge $y_{j-1}y_q$ with $q>j$. Otherwise follow the old prefix up to $x_i$, then use
$$
 x_i\ \xrightarrow{\ C'\ }\ x_j\
 \xrightarrow{\ M\ }\ y_{j-1}\
 \xrightarrow{\ C'\ }\ y_q
$$
and finish with the old suffix from $y_q$. The four displayed vertices are distinct, and the two inner vertices lie strictly between the prefix and suffix positions. Both chords are nonmatching because the matching on the path pairs $y_t$ with $x_{t+1}$. The replacement uses two additions in place of $q-i+1\ge3$. This contradicts minimality. In particular the vertices $y_{j-1}$ for $j\in I$ of each fixed parity of $j$ form an independent set. Thus $|I|\le2a$ and $\ell\le3a$.

The shortest path is obtainable in deterministic polynomial time. In $M\cup C'$ assign weight zero to $M$ and one to the other edges, and compute a minimum-weight matching of size $|M|+1$ by the ordinary general-matching algorithm with dummy vertices. An augmenting component in its symmetric difference with $M$ realizes the minimum number of additions. This avoids any assumption that a directed alternating walk in a graph with odd blossoms can be used without checking simplicity. The argument can be repeated after every flip, since existence of a cheap perfect matching is independent of the current matching.


### 3.1. Amortized improvement using all disjoint paths

There is a stronger estimate. If the current deficit is $k$, the shortest eligible augmentation has length $\ell$ in additions satisfying
$$
 k\lfloor\ell/2\rfloor\le3a,\qquad \ell\le1+6a/k .
 \tag{9}
$$
To see this, the symmetric difference with any cheap perfect matching gives $k$ vertex-disjoint augmenting paths. Within the vertex set of **each** path take a shortest eligible augmentation restricted to that set. These new paths are still disjoint and each has length at least the globally shortest length $\ell$.

Put $b=\lfloor\ell/2\rfloor$. In the first $b$ indices of each restricted path apply the chord argument of Section 3, defining $I$ for that prefix. The three independent sets are the $x_j$ without an earlier cheap $x$-neighbor and the two parity classes of $y_{j-1}$ for $j\in I$. At least one set has size at least $b/3$. Every vertex in it is the endpoint of a simple **even** alternating prefix starting at the first free vertex in this path and using at most $b-1$ additions when $b>0$. For $x_j$ use its ordinary prefix. For $y_{j-1}$ take the prefix to the earlier $x_i$, the cheap chord to $x_j$, and the matching edge back to $y_{j-1}$. This uses $i+1\le j\le b-1$ additions. The shortcut proof of independence uses the full restricted path, which is shortest on its own vertex set.

Two chosen vertices from different paths cannot be adjacent in $C'$. The two even prefixes are disjoint, no matching edge joins them across paths, and the connecting cheap edge would yield a simple augmentation of length at most $2b-1<\ell$. Consequently the union over all paths is independent, proving (9), with the case $b=0$ automatic.

For $k>3a$ this forces $\ell=1$. Iterating shortest augmentations from initial deficit $k_0$ to zero therefore buys at most
$$
 k_0+6a\sum_{j=1}^{\min(k_0,3a)}\frac1j
 \le k_0+6a(1+\lceil\log_2(3a)\rceil)
 \tag{10}
$$
cheap edges counted with multiplicity. This estimate does not assume that augmentations chosen at different steps were disjoint in advance. The disjoint family is used anew as a certificate for the length bound at the current matching.

## 4. A small separator set and a certificate for the reservation

We show how to search for a reservation satisfying (5) without $n^{O(a)}$ endpoint choices. All statements in this section are about the cheap graph $C$.

### 4.1. Splitting into resilient pieces

Start with the connected components of $C$ and $S=\varnothing$. Whenever a current component can be separated into at least two nonempty components by deleting at most $8a$ vertices, place such a separating set in $S$ and replace that component by the resulting components. A minimum separating set can be found using vertex-capacitated cuts for all nonadjacent pairs in a component, with the endpoints forbidden from deletion. A complete component does not require a cut.

At all times the number of remaining components is at most $a$, by choosing one independent vertex per component. Every split strictly increases that number. Thus we get
$$
 |S|\le8a^2,\qquad C-S=C_1\cup\cdots\cup C_r,\quad r\le a .
 \tag{6}
$$
Each $C_j$ has the property that after deleting at most $7a$ of its vertices, any even remainder has a perfect matching. Indeed if Tutte's condition failed, some set $U$ in the remainder would leave more than $|U|$ odd components. There can be at most $a$ odd components by independence. The parity of the even remainder forces at least $|U|+2$ odd components. The initial deletions together with $U$ thus give a separating set of size at most $8a$, contrary to termination. The empty remainder is permitted.

### 4.2. Only a few cross edges need to be recorded

Let $J$ be as in (5) and let $L$ be a perfect matching in $C-V(J)$. Consider its edges from $S$ to the pieces $C_j$. These edges have distinct $S$-endpoints. In the cheap graph induced on those $S$-endpoints take a maximal matching. Its unmatched vertices form an independent set of size at most $a$. Retain the cross edges at those unmatched vertices. Each paired set of two other $S$-endpoints defines an abstract edge between the two pieces met by their cross edges. Loops and parallel edges are allowed.

In this abstract multigraph retain a subset of at most $r-1$ edges with the same degree parities as the whole multigraph. Deleting cycles, including loops and two-edge cycles, until a forest remains suffices. For each abstract edge retained keep both original cross edges. For each discarded pair use the cheap edge pairing its two $S$-endpoints. The original internal $S$-matching is unchanged. The total number of retained cross edges, forming a matching $D$, is at most
$$
 |D|\le a+2(r-1)\le3a .
 \tag{7}
$$
The endpoints consumed in each outside piece have the same parity as before, so each remaining piece is even. Across all outside pieces at most $2|J|+|D|\le7a$ vertices are consumed. Section 4.1 supplies an internal cheap perfect matching in each. The old internal matchings there need not be retained. We have proved the following certificate.

* $J$ is a matching of at most $2a$ original edges.
* $D$ is a disjoint matching of at most $3a$ cheap edges from $S$ to the pieces.
* The unused part of $S$ has a cheap perfect matching. Each piece has an even number of unused vertices.

Conversely any $J,D$ satisfying these tests certify that $C-V(J)$ has a perfect matching. This argument includes arbitrary odd components and uses no bipartite hypothesis.

### 4.3. Deterministic search for $J$ within a resource cap

Guess disjoint subsets $P,Q\subseteq S$ of sizes at most $4a,3a$ to be the respective $S$-endpoints of $J,D$. By (6) this takes $2^{O(a\log(2+a))}$ guesses. Test by general matching that $C[S\setminus(P\cup Q)]$ has a perfect matching. Fix also $j_0=|J|\le2a$.

Color the vertices outside $S$ into $O(a)$ colors. We try a deterministic family injective on each set of at most $7a$ vertices in some member of the family. A construction of size and time $2^{O(a)}\operatorname{poly}(n)$ is recalled in Section 7. For the correct reservation and certificate all outside endpoints can be made colorful in a single trial.

Build a DAG of at most $5a$ selections. A state records used vertices of $P\cup Q$, used colors, the parity vector of used outside endpoints per piece, and the two edge counts. One transition selects either an original $J$-edge, paying its actual cost, or a cheap certificate $D$-edge at zero cost in the DAG. The former may only use $S$-vertices in $P$, the latter must use exactly one $S$-vertex in $Q$. Require every consumed vertex of $P\cup Q$ and every outside color to be new, including distinct colors for two outside endpoints of one edge. Update the parity and count fields. Accept when all required $S$-vertices are used, the counts satisfy $|J|=j_0$, $|D|\le3a$ and the parity of used vertices equals the order parity of each piece.

The DAG has $2^{O(a)}\operatorname{poly}(n,m)$ size for a fixed guess and coloring. Every accepting path is a real matching of the selected edges and passes the certificate. Conversely a favorable coloring realizes any hidden certificate with the prescribed data. An ordinary deterministic additive-resource path solver with tolerance $\zeta$ and caps $b_i$ thus yields a certified $J$ with costs at most $(1+\zeta)b_i$ whenever some reservation fits those caps. Zero caps are enforced by deleting positive transitions. The edges of $D$ have zero DAG cost because they only certify extendibility. They do **not** get inserted for free into the output matching.

## 5. Finishing Theorem A

Set $\zeta=\varepsilon/32$. For every $j_0$ in range, guess $b_i$ by rounding a possible value in $[0,1]$ upward to a multiple of $\zeta$, independently per row. For a minimal reservation $J^*\subseteq F$ from the hidden strict matching, some guesses satisfy
$$
 |J^*|=j_0,\quad c_i(J^*)\le b_i,\qquad
 c_i(F\setminus J^*)\le t_i:=1-b_i+\zeta .
 \tag{8}
$$
Find the certified $J$ from Section 4 for these guesses. Independently, solve the LP over the convex hull of matchings of the original graph, asking for mean cardinality at least $n/2-j_0$ and mean costs at most $t_i$. The same hidden branch is feasible by (8). The deterministic partial-matching algorithm gives $R$ of size at least $n/2-j_0-K_0d$ and costs at most $(1+\zeta)t_i$.

Delete the edges of $R$ incident to $V(J)$, at most $2j_0$. Keep $J$ fixed. The remaining matching on $V\setminus V(J)$ has deficit at most
$$
 (n/2-j_0)-(n/2-j_0-K_0d-2j_0)=K_0d+2j_0 .
$$
By (5) this is at most $K_0d+4a$. The reserved matching and the retained partial matching together cost at most
$$
 (1+\zeta)(b_i+t_i)=(1+\zeta)^2\le1+3\zeta .
$$
The cheap graph on the remaining vertices has a perfect matching by the certificate and independence number at most $a$. Apply the maximum-overlap repair of Part I on the remaining vertices. It buys at most $K_0d+8a$ cheap edges. Its additional costs are at most $\varepsilon/2$ by (1), even ignoring all refunds. The final union with $J$ is an actual perfect matching meeting the claimed budgets. Trying all branches and verifying the final answers proves (2). Empty instances or an empty residual graph can be handled immediately.

## 6. The faster block version

For Theorem B take as cheap graph just the disjoint union of the specified cliques. No separator search or guess on $S$ is needed. On the blocks take the abstract multigraph of interblock edges of the hidden strict perfect matching $F$. Its degree parities equal the block order parities. Erase cycles, including pairs of parallel edges, until a forest remains. The associated actual edges form a matching $J^*\subseteq F$ of size $j_0\le r-1$ meeting just those parities. Thus each block has even remainder after the reservation.

Find $J$ by the path DAG of Section 4.3 with no $S$ or $D$, using endpoint colors for $2r$ vertices and the $r$ parity bits. Only interblock edges are needed. Use the identical budget split (8) and the independently extracted partial matching. Delete conflicts with $J$ as before, leaving deficit at most $K_0d+2(r-1)$.

In the remaining partial matching take the abstract graph of its interblock edges. Delete from the **matching** the edges corresponding to a parity-equivalent forest of this abstract graph, of size at most $r-1$. All remaining interblock degrees are even. Since $J$ had left even size in each block, and every retained internal edge covers two vertices, there is now an even number of free vertices per block. Pair them arbitrarily using the specified cheap clique edges. Exactly the remaining deficit is added and this is at most $K_0d+3r$. Equation (3) pays for these edges. The other costs were already bounded by $1+3\zeta$. This proves (4) with no enumeration of actual interblock endpoint tuples.

One can also use the calculation of Section 4 with a supplied set $S$ of size $O(a)$ and at most $a$ pieces satisfying the deletion guarantee there. In that case the guesses on $S$ cost only $2^{O(a)}$, and Theorem A runs in $2^{O(a)}(C_0/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits})$. This latter variant still uses the independence bound in the short repair.

## 7. Coloring and bit complexity

Here are details of the deterministic coloring used in both bounds. For a desired set size $b$ capped at the ground set size, handle $b\le1$ directly. Enumerate all affine maps over a binary field of size the smallest power of two at least $\max(n,4b^2)$ and project their images to enough bits to have between $2b^2$ and $4b^2$ possible values. Distinct inputs have independent uniform images under a uniform affine map, so the expected number of collisions on any fixed $b$-set is less than one. Thus some map is injective there.

Order the reduced universe of size $O(b^2)$. With $t=\lceil\log_2(b+1)\rceil$, enumerate interval cuts into $\lceil b/t\rceil$ intervals. There are $2^{O(b)}$ choices and some cuts leave at most $t$ desired elements per interval. On the reduced universe enumerate polynomials of degree less than $t$ over its binary field, projecting output to a palette of power-of-two size in $[t,2t)$. For each subset of at most $t$ inputs the outputs are independent uniform by interpolation. A fraction at least $t!/t^t\ge e^{-t}$ of polynomials are injective on that subset. Enumerate these small subsets and greedily retain a family covering all of them, at each step covering at least this fraction of what remains. This yields $O(e^t t\log(b+1))=2^{O(t)}$ retained maps in construction time $2^{O(\log^2(2+b))}$. Independent choices of a retained map on each interval with disjoint palettes give a family of total size $2^{O(b)}\operatorname{poly}(n)$ and $O(b)$ colors. Finite fields here can be constructed by trial enumeration in the indicated times.

All graph cuts, ordinary matching LPs with rational decomposition, and weighted cardinality matching operations have polynomial bit complexity. The resource-path oracle takes $(C_0/\zeta)^{O(d)}$ times a fixed polynomial in its input. In particular the **size of the DAG** enters to an absolute power independent of $d$. There are $(C_0/\varepsilon)^{O(d)}$ cap guesses. Combining with the coloring and endpoint guesses gives (2) and (4). Any failure branch is discarded and every returned matching can be checked directly.

## 8. Range and open part

No cost is paid for the cheap graph's whole hypothetical completion. In particular these results allow $n\tau$ arbitrarily large. The independence-number condition is independent of the local mean and spectral conditions of Part III. A union of disjoint cliques need not contain any spanning expander. Conversely a sparse constant-degree expander can have linear independence number.

When $a$ is of order $d$, (1) permits per-edge costs of order $\varepsilon/d$ up to constants, but the general search still has a $2^{O(a\log(2+a))}$ factor coming from choosing $O(a)$ endpoints among $O(a^2)$ separator vertices. Removing that factor in general, or dispensing with a small cheap-graph parameter altogether, remains open in this argument.

# Part III. Scalar augmentation and a moving barrier

## 1. Result and its scope

Consider an arbitrary undirected graph with an even number of vertices, $d\ge1$ nonnegative rational edge resources and normalized budgets one. Remove edges violating zero budgets before normalization, and take $0<\varepsilon\le1$. Write $c(M)$ for the sum on a matching. The goal is an actual perfect matching with $c_i(M)\le1+\varepsilon$ for every $i$ whenever a simultaneous budget-one perfect matching exists.

This note gives a deterministic $(C/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits})$ algorithm under the following sufficient condition. We also give a more general scalar condition and an extension with exceptional vertices. We use the previously established deterministic partial-matching extraction theorem with $O(d)$ holes. Let $K_0$ denote an absolute constant such that its output has deficit at most $K_0d$ in **number of edges**. Only an upper bound on that constant is used.

Let the graph include a spanning, simple, $D$-regular subgraph $H$ on $n$ vertices, where $D\ge 2^{16}$. Let $A$ be its normalized adjacency matrix. Assume
$$
 \|A-\mathbf1\mathbf1^\top/n\|_2\le\rho\le1/64.
 \tag{1}
$$
The spectral norm here bounds the absolute values of both positive and negative nonconstant eigenvalues. Put
$$
 s=\max\{\rho^2,1/n\},\qquad
 L=2\left(\left\lceil\frac{\log n}{\log(1/(16s))}\right\rceil+2\right)+1 .
 \tag{2}
$$
It suffices that each resource separately satisfy the local mean bound
$$
 \frac1D\sum_{e\in E(H):\,e\ni v}c_i(e)\le \nu
 \quad\text{for every }v,i,\qquad
 64L\nu(8+4K_0)d\le\varepsilon/2.
 \tag{3}
$$
Only the subgraph $H$ is subject to (1)–(3). All other edges can have arbitrary resources and may participate in either the strict witness or the answer. Different rows may put their mass on entirely different neighbors. We do not require every edge in $H$ to be uniformly cheap in every row. In fact $H$ is needed only to certify progress. The algorithm of Sections 2–3 does not need to find $H$.

In particular $L=O(\log n)$ for fixed spectral ratio, and $L=O_\gamma(1)$ for $\rho\le n^{-\gamma}$ with fixed $\gamma>0$. In the complete graph case (3) allows incident means of order $\varepsilon/d$. This can be much larger than $1/n$. Finding a perfect matching just by taking arbitrary edges of $H$ need not meet even a constant budget. Section 5 gives the version with $O(d)$ exceptional vertices and a complete graph example. The result makes no assumption about bounded alternating-cycle differences, matroid representability, locality of cost profiles or graph width.

The main argument separates two issues.

* A scalar cardinality-increasing matching oracle is sufficient when its minimum charge for new edges is small in every nonnegative direction. A moving reciprocal barrier pays for all adaptive choices with no extra $\log d$ factor.
* For a strong spectral expander this scalar condition holds after an adversarial deletion of a small fraction of the incident edges at each vertex. A random partition respecting the **current matching** proves an alternating path is simple and short. The partition is needed only for existence. The actual algorithm uses weighted general matching.

This is a sufficient-condition theorem. The strict integral promise alone is not shown to imply (3) or the general scalar condition.

## 2. Scalar increment theorem on arbitrary graphs

For a current matching $M$ of size one or more edges short of perfection and a probability vector $w$ on the $d$ resources, define
$$
 a_M(w)=\min_{N:\,N\text{ matching},\ |N|=|M|+1}
               \sum_{e\in N\setminus M}w\cdot c(e).
 \tag{4}
$$
An empty minimum is infinite. This is an exact polynomial-time scalar oracle. Give edges of $M$ weight zero and the other edges the displayed nonnegative weight. To prescribe the cardinality $r=|M|+1$, add $n-2r$ dummy vertices, each adjacent at zero weight to every original vertex with no edges among dummies, and use minimum-weight perfect matching. In particular this operation enforces all odd-set requirements of general matching.

The same minimum equals the least weighted cost of the additions of a simple $M$-augmenting path. In the symmetric difference with any candidate $N$, at least one component is such a path and its additions are a subset of $N\setminus M$. Conversely flipping an augmenting path is a cardinality increase by one. Either realization may be used.

**Scalar increment theorem.** Start with an actual matching $M_0$ of deficit $k=n/2-|M_0|$. Suppose that for each current matching before perfection and each direction queried, $a_M(w)\le q$ for a common bound $q\ge0$. The deterministic algorithm below produces an actual perfect matching $M_f$ with
$$
 c_i(M_f)\le c_i(M_0)+(8d+4k)q\qquad(1\le i\le d).
 \tag{5}
$$
For a desired uniform extra allowance $\xi>0$, use $q=\xi/(8d+4k)$, and check the scalar objective at each step. If a check fails the algorithm can report the current matching and direction with the exact failed inequality. Such a failure is not a certificate of infeasibility of the original budgets.

A useful equivalent condition at a particular $M$ is that some convex combination of its one-step augmentation vectors has every coordinate at most $q$. This follows by finite minimax applied to (4). Equivalently one can use the addition vectors of all the cardinality-$|M|+1$ matchings. The directions and mixtures may change completely at later steps. No simultaneous choice of disjoint augmentations from different mixtures is required.

### 2.1. Proof by a moving reciprocal barrier

If $q=0$, minimize the sum of all resources on new edges at each step. Otherwise let $X$ denote cumulative additions, charging an edge again if it is removed and later reinserted. Initially $X=0$. After $t$ steps put
$$
 b_t=(8d+4t)q,\qquad
 \Phi_t=\sum_i\frac{1}{b_t-X_i}.
$$
Maintain positive denominators and $\Phi_t\le1/(8q)$, true initially. Before the next step put
$$
 s_i=b_t+4q-X_i,\quad
 U=\sum_i s_i^{-1},\quad V=\sum_i s_i^{-2},\qquad
 w_i=\frac12\left(\frac{s_i^{-1}}U+\frac{s_i^{-2}}V\right).
 \tag{6}
$$
Choose the minimum in (4), let $Y=c(N\setminus M)$ be its actual addition vector, and replace $M$ by $N$. Since $Y\ge0$ and $w\cdot Y\le q$,
$$
 \sum_iY_i/s_i\le 2qU\le1/4,\qquad
 \sum_i Y_i/s_i^2\le2qV.
$$
In particular no coordinate reaches the new barrier. Moreover
$$
 \sum_i\left(\frac1{s_i-Y_i}-\frac1{s_i}\right)
 \le 2\sum_iY_i/s_i^2\le4q V
 \le \sum_i\left(\frac1{s_i-4q}-\frac1{s_i}\right).
$$
The last term measures exactly the room obtained by advancing the barrier. It follows that $\Phi_{t+1}\le\Phi_t$. This proves the invariant and (5), since actual costs are at most $c(M_0)+X$. All computations in (6) use rational operations. The history does not recursively multiply the denominators of the queried directions. The entries of $X$ are sums of at most $kn$ input entries, and directions are freshly computed from these and $q$ at each step. Their bit lengths and all matching oracle inputs have polynomial size.

### 2.2. Initial partial matching

We use the whole-layer theorem in Appendix A. Its relevant form is the following. Given a polynomially described convex combination of matchings with coordinatewise mean at most $y$ and mean cardinality at least $r$, a deterministic algorithm in $(C/\eta)^{O(d)}\operatorname{poly}(\text{input bits})$ gives a matching of cardinality at least $r-K_0d$ and costs at most $(1+\eta)y$, for an absolute $K_0$. Rows of zero mean can be handled by forbidding edges positive in those rows. Increasing $K_0$ to any established upper bound is harmless.

To recall why this ingredient permits arbitrary graphs, the LP uses the convex hull of actual matchings, accessible by the general scalar matching oracle and standard rational decomposition. In dyadic merging all paired symmetric differences are disjoint paths and even cycles in separate copies. A whole-layer Hobby–Rice split of the $d$ signed cost functions and cardinality loses $O(d)$ edges total on that layer. The fast implementation uses small-trace block rounding on the initial large layers and an ordinary path search on the last $O(\log(2/\eta))$ layers, keeping cardinality as an exact counter. These are the ingredients of Appendix A. We use its dimension-uniform bound.

In Sections 1–3 take the LP over the perfect matching polytope, including odd sets, with $y=\mathbf1$. The strict promise implies feasibility. Using $\eta=\varepsilon/2$ and then $q=\varepsilon/[2(8d+4k)]$ in the scalar increment theorem proves the claimed approximation whenever the scalar bound holds. Under these structural hypotheses the initial promise could even be relaxed to LP feasibility.

## 3. Robust scalar augmentation on a nonbipartite expander

We first allow a set $Z$ of vertices to be unavailable, with the only restriction
$$
 |N_H(v)\cap Z|\le D/64\quad\text{for every }v\notin Z .
 \tag{7}
$$
Take $Z=\varnothing$ for the initial theorem. Let $F$ be an arbitrary set of forbidden reservoir edges, with at most $D/64$ incident at each remaining vertex. The condition on $F$ is counted in addition to (7).

**Lemma.** Let $M$ be any matching on $V(H)\setminus Z$, possibly using edges outside $H$. If at least two vertices are free, there is a simple $M$-augmenting path adding at most $L$ edges, all from $H-F$ on the remaining vertices. The endpoints may be any two distinct free vertices, in the sense that a pair is found by the proof, not prescribed.

### 3.1. A partition compatible with all current matched pairs

Force two distinct free vertices onto opposite sides $S,T$. Put the endpoints of each edge of $M$ on opposite sides by independent fair flips. Assign all other free vertices independently to either side. The variables are the matched pairs and the remaining free singletons.

For each $v\notin Z$, let $m_v$ count its neighbors remaining in $H-F$ outside $Z$. We have $m_v\ge31D/32$. Consider the number of these neighbors in $S$. Pairs contributing both endpoints are deterministic contributions of one. A pair contributing one endpoint gives a single fair bit, as does an unforced free neighbor. Thus this count differs in expectation from $m_v/2$ by at most one. Hoeffding's inequality bounds the probability that either side has fewer than $3D/8$ remaining neighbors by
$$
 2\exp(-D/128),
$$
since $31D/64-1-3D/8\ge D/16$. The event depends on at most $D$ variables, each participating in at most $2D$ events. The symmetric Lovász local lemma applies because
$$
 2e(2D^2+1)\exp(-D/128)<1
$$
for $D\ge2^{16}$. Hence a partition exists in which **every** remaining vertex has at least $3D/8$ unblocked neighbors in each side. We do not need to sample or compute this partition.

### 3.2. Growth from the two sides

Orient available edges from $S$ to $T$ and the matching steps from $T$ to $S$. Contract each matched pair to one state, retaining a free vertex as a singleton. A reservoir edge of the matching itself gives a self-loop which may be ignored. All other cross edges lead from the state containing their $S$-endpoint to the state containing their $T$-endpoint. A free vertex in $S$ has no incoming edges and one in $T$ has no outgoing edges.

Explore from a forced free vertex of $S$. Write $U\subseteq S$ for the outgoing endpoints of all currently reachable states within a given number of steps. If an available cross edge reaches a free vertex of $T$, the desired directed path has been found. Otherwise every cross neighbor is matched, and all their distinct mates are outgoing endpoints in the next reachable set. This remains true for a self-loop because its state was already reached. Let $N_T(U)$ denote all available neighbors in $T$. The partition and Cauchy–Schwarz yield
$$
 (3|U|/8)^2\le |N_T(U)|\,\|A\mathbf1_U\|_2^2
 \le |N_T(U)|\,|U|\big(\rho^2+|U|/n\big).
 \tag{8}
$$
Here $A$ is the **original** normalized adjacency, and dropping edges can only decrease the restricted neighbor counts used on the left. When $|U|\le sn$ the next size grows by at least $1/(16s)$ by (8). Once $|U|\ge sn$, one additional step gives size at least $n/16$, since $\rho^2\le s$ and $9/128>1/16$. Thus after at most $\lceil\log n/\log(1/(16s))\rceil+2$ steps an augmenting path has appeared or the reachable set has at least $n/16$ outgoing endpoints. The reverse exploration from the forced free vertex of $T$ gives the identical bound for a set of incoming endpoints $W\subseteq T$.

If neither exploration has already succeeded, these two sets have an available connecting edge. Indeed the original number of edges between the disjoint sets is at least
$$
 D\left(\frac{|U||W|}{n}-\rho\sqrt{|U||W|}\right)
 \ge (3D/64)\sqrt{|U||W|}.
$$
No endpoint is in $Z$, and at most $(D/64)\min(|U|,|W|)$ edges can have been forbidden. This proves existence of the connection.

The directed walk using that connection has at most $L$ forward edges. If it revisits a contracted state, erase the intervening directed cycle, including self-loops. Every remaining internal state is a distinct matched pair entered only at its $T$-endpoint and left only at its $S$-endpoint. Expanding those pairs gives a simple alternating augmenting path. This step is where the partition avoids the possibility of revisiting a pair in opposite orientations through an odd blossom. The argument proves the lemma for any current matching, including one produced by earlier calls to (4).

### 3.3. Scalar filtering

Fix a probability vector $w$. When $\nu>0$, forbid precisely the edges of $H$ with $w\cdot c(e)>64\nu$. The local mean bound (3) and nonnegativity imply at most $D/64$ forbidden edges incident at any vertex. For $\nu=0$ all reservoir edges have zero costs. The lemma supplies a path with added weighted cost at most $64L\nu$. This proves
$$
 a_M(w)\le64L\nu
 \tag{9}
$$
on the remaining graph for every current matching short of perfection. Sections 2–3 prove the theorem in Section 1.

The argument also works when the degree, spectral and deletion hypotheses are certified by a different reservoir for each queried $w$, provided the surviving edges of its filtered graph have weighted cost at most $q/L$. A single common graph is a simple way to certify all directions. The deterministic algorithm always calls (4) on the original available graph, so it never has to identify the reservoirs, directions' filters or partitions.

## 4. Optional row-dependent vertex credits

There is a polynomial-time preconditioning option for a given reservoir. For each row $i$ separately choose rational vertex numbers $y_{vi}$ satisfying
$$
 y_{ui}+y_{vi}\le c_i(uv)\quad\text{on all edges},\qquad
 0\le Y_i=\sum_v y_{vi}\le1 .
 \tag{10}
$$
Define $\widetilde c_i(uv)=c_i(uv)-y_{ui}-y_{vi}\ge0$. On every perfect matching $P$,
$$
 c_i(P)=Y_i+\widetilde c_i(P).
$$
Run the entire argument on the reduced nonnegative costs with target vector $y'_i=1-Y_i$ in the initial LP. The partial matching has reduced costs at most $(1+\varepsilon/2)y'_i\le y'_i+\varepsilon/2$. For the increment theorem the absolute slack is still $\varepsilon/2$ in original budget units. Thus one can impose the local mean bound on $\widetilde c$ instead of $c$. These credits need no bound individually, and can be negative. For a given $H$ their existence subject to the desired mean bounds is a rational linear feasibility problem. One can also work with the more general sufficient condition (4) directly on the reduced costs.

Only vertex terms that are constant on the set of perfect matchings are subtracted here. A positive dual value of an odd cut cannot be treated as a constant in this calculation, since a returned perfect matching could cross that cut more than once. Nothing in the proof drops odd-set constraints from the matching oracle.

## 5. Arbitrary exceptional vertices

Let $E$ be a specified exceptional set of $b$ vertices. Suppose $H$ satisfies (1)–(2) on the core $V\setminus E$ of size $n$ and $b\le D/64$. Core size need not be even. Only core edges of $H$ have to satisfy the local mean bounds, and incident costs of the exceptional vertices are unrestricted. Use the stronger numerical condition
$$
 64L\nu\,[8d+4(K_0d+b)]\le\varepsilon/2.
 \tag{11}
$$
Then the deterministic running time is
$$
 2^{O(b)}(C/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits}).
$$
One may use Section 4 credits on the whole input, with targets $y'_i=1-Y_i$, or use $Y_i=0$.

To prove this, decompose a hidden strict perfect matching into the edges $J^*$ meeting $E$ and its remaining core matching $R^*$. Set $\zeta=\varepsilon/32$. Guess the number $j$ of core partners of exceptional vertices, from zero to $b$, and guess an upper grid vector $a$ for the costs of $J^*$ by rounding up to multiples of $\zeta$. For the correct guesses the following hold in reduced units:
$$
 c_i(J^*)\le a_i,\qquad
 c_i(R^*)\le y'_i-a_i+\zeta=:t_i,\qquad
 |R^*|=(n-j)/2 .
 \tag{12}
$$
Here and below write $c$ for the working nonnegative costs. Ignore guesses with impossible parity, $t_i<0$ or $j>n$.

Compute a matching $J$ covering $E$, with exactly $j$ core partners, and costs at most $(1+\zeta)a$. This takes one deterministic resource-path search on a DAG of size $2^{O(b)}\operatorname{poly}(\text{input})$. First take any disjoint internal pairs of exceptional vertices using the subset of covered vertices as state. Then scan the core vertices, either skipping each or attaching it to one uncovered exceptional vertex. Track the count of attachments and end with all exceptional vertices covered. Each transition pays the actual edge vector. Zero-cap coordinates forbid positive edges. The path theorem used here is the ordinary monotone-bin search, for instance the version in Appendix B. This procedure guesses neither the identities nor an ordering of $j$ core partners.

Independently compute a fractional mixture of core matchings of mean cardinality at least $(n-j)/2$ and costs at most $t$. This is feasible for the correct guesses by (12). Use the partial theorem of Section 2.2 with tolerance $\zeta$ to obtain a core matching $R$ of size at least $(n-j)/2-K_0d$ and costs at most $(1+\zeta)t$. These computations depend only on the guessed caps and cardinality. In particular $R$ was not required to avoid the actual new partners chosen by $J$.

Let $Z$ be those $j$ partners. Delete from $R$ all edges incident to $Z$, at most $j$ edges. This gives $M_0$ on the remaining core of even size $n-j$, of deficit at most $K_0d+j$. Fix $J$ permanently. The union has costs at most
$$
 (1+\zeta)(a_i+t_i)=(1+\zeta)(y'_i+\zeta)
 \le y'_i+3\zeta .
$$
Condition (7) holds on the remaining core by $j\le D/64$. Apply (5) and (9) there, with extra allowance $\varepsilon/2$. By (11) the scalar tests all pass on this branch. The union with $J$ is perfect and, after restoring any credits, its costs are at most $1+3\zeta+\varepsilon/2<1+\varepsilon$. Try all guesses and check every answer. The number of grid vectors is $(C/\varepsilon)^{O(d)}$. If $b=O(d)$ the target dimension dependence is retained.

### A concrete complete-core case

If the core is complete on $n$ vertices with $n-1\ge2^{16}$, take $D=n-1$, $\rho=1/(n-1)$, and $s=1/n$. Formula (2) gives an absolute constant $L$. The only core cost assumption in (11) is then
$$
 \max_{v,i}\frac{1}{n-1}\sum_{u\ne v} c_i(uv)
 \le c_0\frac{\varepsilon}{d+b}
$$
for a sufficiently small absolute $c_0>0$. There is no triangle inequality. The core can have many edges that are individually expensive in some row. All edges meeting the $b$ specified exceptional vertices can have arbitrary values or be absent.

For an illustration of the distinction from simultaneous edgewise cheapness, on a complete even core partition the edges by a one-factorization into $d$ nearly equal families. In each family give an edge cost $a$ in that family's coordinate and zero elsewhere, then zero out a hidden perfect matching. Here $d\le n-1$. With $a$ a sufficiently small constant times $\varepsilon$, each local mean is at most $2a/d$, and the strict instance is feasible. Almost every edge can have maximum coordinate $a$, far larger than the scale $\varepsilon/d$ for an edgewise repair hypothesis. The example illustrates the local mean condition only. It is easy on its own because the zero matching can be found directly.

## 6. Remaining gap

The scalar increment theorem is not unconditional. For example after forming a particular nearly perfect matching it might be necessary to buy a path of total new cost one in a single row even though the hidden strict perfect matching is cheap after refunding many old edges. The theorem deliberately charges additions conservatively. A scalar test failing on such a matching does not rule out an affordable final solution. The expander argument circumvents this issue in its stated range by establishing the required inexpensive augmentations for **every** current matching. A general extension needs to handle large coordinated refunds, or produce partial matchings for which a different increment certificate holds.


# Scope of the remaining obstruction

Even the two-coordinate promise does not force a prescribed almost-perfect matching to have inexpensive scalar increments. For $r\ge3$, take just a cycle on $2r$ vertices numbered $0,\ldots,2r-1$. Give the even-indexed edges $(2j,2j+1)$ cost $(1/r,0)$ and the odd-indexed edges $(2j+1,2j+2\bmod 2r)$ cost $(0,1/r)$. Its two perfect matchings are both strictly feasible in the sense of the unit budget constraints.

Let $b=\lfloor(r-1)/2\rfloor$. Take the $b$ consecutive even-indexed edges starting at vertex zero, leave vertex $2b$ free, then take the odd-indexed edges starting at $2b+1,2b+3,\ldots,2r-3$, leaving $2r-1$ free. This partial matching has deficit one. For direction $(1/2,1/2)$ its least weighted cost of additions to perfection is
$$
 \frac{\min(r-b,b+1)}{2r}\ge\frac14 .
$$
The bound requested by the moving barrier for small $\varepsilon$ is smaller. The raw threshold graph below $1/r$ is empty and the partial matching alone cannot complete. At threshold at least $1/r$ the independence number of the cheap graph is $r$, and $4\alpha(C)\tau\ge4$. Thus the raw numeric repair tests need not apply even when both perfect matchings are feasible. This example concerns a specified intermediate matching and the stated sufficient tests. The cycle is easy to solve directly, and it provides no complexity lower bound or claim of failure on every initialization.

The unresolved issue is to choose and round a budget-aware partial matching while ensuring a completion of small **net** resource increase. The unconditional lemma of Part I controls the number of purchases whenever extension is possible, but does not bound their costs without information about the available edges. The scalar lemma of Part III can use different cheap edges in different directions, but charges all purchases without the benefits of deleting old edges. Neither result establishes the desired near-unit theorem for unrestricted perfect matching.

# Appendix A. A dimension-uniform partial matching algorithm

This appendix records the prior whole-layer partial rounding argument in the cardinality form used in the text, including explicit slack constants. It is included to specify the input and arithmetic guarantees of the subroutine.

**Lemma.** Given a rational convex combination of matchings on a common graph of average cost at most $y$ and average cardinality at least $r_*$, one can find deterministically an actual matching of costs at most $(1+\eta)y$ and cardinality at least $r_*-K_0d$ in $(C_0/\eta)^{O(d)}\operatorname{poly}(\text{input bits})$ time. Here $0<\eta\le1$, $d\ge1$, and $K_0=10000$ suffices. A smaller valid constant can be used instead. One may obtain a polynomial-size mixture by rational linear programming over the convex hull of matchings, using standard polynomial-time weighted general matching optimization and rational decomposition. Equivalently one may use the matching polytope including all odd-set constraints. Requiring perfect matchings at the input is handled by its perfect matching face.

Normalize the positive rows by $y_i$. Delete positive edges in a zero-target row, since the mixture has nonnegative costs. For a mixture with $s$ columns take a power of two $Q\ge(n+1)(s+1)$ less than twice this bound, put $\lfloor Q\lambda_j\rfloor$ copies of each column $j$ into separate slots, and fill the remaining slots with empty matchings. The mean cost cannot increase and the mean cardinality drops by at most one. Repeatedly replace $2r$ slots by $r$ slots. Pair the slots arbitrarily. Keep the common edges of each pair in its parent. The symmetric differences of each pair consist of disjoint alternating paths and even cycles, in a separate copy of the graph per pair. All resource constraints in the following step are aggregated **over the entire layer**.

### A.1. Early layers

Let $r_0$ be the first power of two at least $\eta^{-2}$. When $r\ge r_0$, put
$$
 \theta=\eta\,2^{\lfloor(\log_2 r)/2\rfloor}/32 .
$$
Let $F$ be the sum of all resource entries on all $2r$ child matchings. Call the sum of an edge's row costs its trace. Discard all edges of trace greater than $\theta$ in the differences, at most $F/\theta$ of them. Their removal leaves paths and unbroken cycles. Greedily split each path and each unbroken cycle of total trace greater than $\theta$ into consecutive blocks of trace at most $\theta$, viewing the cycle in a linear order. Components of total trace at most $\theta$ need only one block. A split component with trace $W>\theta$ has fewer than $2W/\theta+1$ blocks by pairing consecutive blocks. Hence at most $3F/\theta$ boundaries can cause conflicts, including cyclic seams. No conflict crosses a removed edge.

Each block has two options, retaining its first or its second alternating side. The absolute sum of differences of the resource coefficients is at most $\theta$. Add the extra row $\theta$ times retained cardinality. Its difference has absolute value at most $\theta$ by alternation. Each difference column has absolute sum at most $2\theta$. Start all choices at half. Preserve the active row sums and move to a vertex of that affine slice of the box with all previously integral coordinates fixed. If fractional coordinates remain, the active columns restricted to them have full column rank. There are at least as many active rows as fractional coordinates, so one active row has remaining absolute coefficient sum at most $2\theta$. Release it and continue. A released row changes subsequently by at most $2\theta$. This is polynomial rational LP computation since the active right sides are the initial targets and the other equations just fix choices. At the end remove one chosen edge at each conflict. All parents are actual matchings.

If $x_i$ was the mean cost and $W_*$ the mean cardinality before this step, the new means satisfy
$$
 x'_i\le x_i+2\theta/r,\qquad
 W_*'\ge W_*-(4F/\theta+2)/r .
$$
The first losses sum to at most $3\eta/16$ by the geometric series over all dyadic $r$. Throughout the early layers $F\le4rd$. Also
$$
 \sum_{r\ge r_0\text{ dyadic}}\theta^{-1}
 \le \frac{32\sqrt2}{\eta\sqrt{r_0}(1-1/\sqrt2)}<160.
$$
The resulting total mean cardinality loss is at most $2560d+4$.

### A.2. Remaining layers

Here we use the Hobby–Rice sign theorem. For $p$ integrable real functions on an interval, there is a step function taking signs with at most $p$ switches and zero signed integral against each function. One proof uses $p+1$ lengths proportional to the squared coordinates of a point of the sphere $S^p$ and signs equal to the coordinate signs. The vector of integrals is a continuous odd map into $\mathbb R^p$, so Borsuk–Ulam gives a zero. The usual two-matching topological merging method goes back to Grandoni, Ravi, Singh and Zenklusen. Here the sign theorem is applied to all pairs of a layer at once.

Concatenate the difference components, with a unit interval per edge in traversal order. Take $p=d+1$ functions, the resource rows and unit cardinality, with positive values on first-child edges and negative values on second-child edges. Choose first-child edges on plus portions and second-child edges on minus portions. With fractional pieces counted, each aggregate coordinate is exactly half the child aggregate, after restoring the common edges. Discard cut cells, losing at most $p$ in cardinality. Opposite signs at a boundary can create at most one conflict. A cycle with a seam conflict also has a sign switch inside it. Thus deleting at most another $2p$ edges gives a genuine matching in each parent, with total cardinality at least half the child total minus $3p$ and each aggregate resource at most half its former value.

Only existence of these parents is used. Construct a directed acyclic graph scanning all the components, choosing take or skip for each edge. Record whether the preceding edge was taken and, for a cycle, whether its first edge was taken, checking the seam. Use an exact integer cardinality counter and require the preceding cardinality lower bound. The common edges are fixed. Subtract their costs from the aggregate half-caps and use the remainder as the path budget. Feasibility follows from the sign theorem. Any zero cap forbids positive transitions in its row.

There are at most $L_0=\max(1,\log_2 r_0)$ remaining layers. Apply Appendix B to each graph with tolerance $\eta/(8L_0)$. Exact cardinality is respected by the graph itself. The total mean cardinality loss is at most $6(d+1)$ by the dyadic sum of $1/r$. The final mean cost per row is at most
$$
 (1+3\eta/16)\exp(\eta/8)\le1+\eta .
$$
Together with initial rounding the stated $K_0$ suffices. The scan graphs are polynomial in the slots and graph size. The factor $(C_0L_0/\eta)^{O(d)}$ is $(C_1/\eta)^{O(d)}$, since $L_0=O(1+\log(1/\eta))$. The only operations involving the analytic sign theorem appear in the existence proof.


# Appendix B. Ordinary resource paths on a directed acyclic graph

Here is the price-free specialization of the monotone-bin path method needed in the proof. Suppose a path exists in an explicit directed acyclic graph with its $d$ nonnegative totals at most their budgets. Normalize positive budgets to one and delete edges positive in any zero-budget coordinate. For $0<\varepsilon\le1$ the search returns an actual path with every total at most $1+\varepsilon$, using $(C_0/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bits})$ time. Keep exact rational totals. All logarithms in potentials below are natural, and no transcendental function has to be evaluated by the algorithm.

Put
$$
 \alpha=\varepsilon/8,\quad a=1/\alpha,\quad
 \eta=1/256,\quad \kappa=\eta/1024,\quad
 \Delta(l)=2^{\lfloor\log_2(\kappa/(a+l)^2)\rfloor},\qquad A=2^{16}/\varepsilon .
$$
At each vertex use labels $(b,\lambda)$ with
$$
 \lambda_i\in\eta\mathbb Z_{\ge0},\qquad
 \prod_i(1+\lambda_i/\eta)\le A^d,\qquad
 b_i\in[0,2]\cap\Delta(\lambda_i)\mathbb Z .
$$
An actual prefix $X$ is compatible if $|X_i-b_i|\le\Delta(\lambda_i)$. Process the graph vertices in topological order. Start with the empty path at the source with zero label. Offer every stored prefix extended by each outgoing edge to all compatible labels at the head, minimizing $\lambda\cdot X$ with the **receiving** label. Retain one pointer per nonempty label and screen final totals.

For a hidden strict path write $S$ for the prefix vector, $e=b-S$, $r=X-b$ and use
$$
 f(x)=-\log(1-ax_+)-ax_+,\qquad
 g(x)=f'(x)=\frac1{\alpha-x_+}-a,\qquad F(e)=\sum_i f(e_i).
$$
Track a sequence of stored labels as follows, coordinate by coordinate. Let $l$ be the old direction and $y=X_i+c_i$ the next offered total. If $l>0$ and $g(e_i)\le l-\eta$, decrease $l$ by $\eta$. Otherwise if $g(e_i)\ge l+\eta$ and $y>b_i$, increase by $\eta$. Otherwise hold $l$ fixed. Set $b'_i$ by rounding $\max(b_i,y)$ upward on the new mesh. When the mesh coarsens with $y\le b_i$, either the old center is already on the new mesh, or the rounding increment is at most the new mesh minus the old mesh by nesting. Thus the proposed offer is compatible in all cases.

Here are the induction estimates. Initially $e=0$ and $l=0$. Given $e_i<\alpha$ and $|g(e_i)-l|\le5\eta/4$, the change satisfies
$$
 |e'_i-e_i|\le\Delta(l)+\Delta(l')\le3\kappa/(a+l)^2 .
$$
The first inequality uses the old and offered residuals. The segment stays at least $1/[4(a+l)]$ from the barrier. Hence the gradient changes by at most $48\kappa\le\eta/4$. A direction change places the new direction within $\eta/4$ of the pre-step gradient. When an increase is blocked by $y\le b_i$ the center is unchanged and $e'_i\le e_i$. Thus the gradient bound persists. Centers are nondecreasing and below $1+\alpha$, so the total variation $V_i$ of each $e_i$ is at most three.

Between the pre-step positions of two consecutive changes in one coordinate, the gradient moves by at least $3\eta/4$ while the direction $l$ is held, with the first change compared to the origin. The endpoint bounds give a gradient Lipschitz bound $4(a+l)^2$ on the intervening interval of discrepancy values. Thus the variation consumed is at least $3\eta/[16(a+l)^2]$ and pays for $\eta\Delta(l)$. Summing these disjoint charges gives
$$
 \sum_j\Delta(\lambda_{j-1,i})|\lambda_{j,i}-\lambda_{j-1,i}|\le8\kappa V_i .
$$
At the receiving label the key comparison implies
$$
 \lambda_j\cdot(e_j-e_{j-1})\le\lambda_j\cdot(r_{j-1}-r_j).
$$
Use convexity at $e_j$, replace its gradient by $\lambda_j$ and sum by parts on the right. The terminal residual costs at most $d\kappa$. Thus at every prefix
$$
 F(e_J)\le(5\eta/4)\sum_i V_i+8\kappa\sum_i V_i+d\kappa
 \le d(15\eta/4+25\kappa)<d .
$$
To justify the label cutoff before each proposed step, use the bound for the preceding prefix and
$$
 1+l'/\eta\le(4+a/\eta)(1+g(e_i)/a),\qquad
 \log(1+g(e_i)/a)=f(e_i)+a(e_i)_+ .
$$
Their product bound is $(4+a/\eta)^d\exp(2d)\le A^d$. This validates the induction without assuming any missing label. At the endpoint $X_i\le S_i+\alpha+\kappa/a^2<1+\varepsilon$.

The number of directions is at most $A^{2d}(\sum_{k\ge1}k^{-2})^d$ by weighting each integer tuple by the reciprocal square of its product. The number of centers per direction is at most $\prod_i(1+4(a+\lambda_i)^2/\kappa)$, which is $(C_0/\varepsilon)^{O(d)}$ under the same cutoff. Enumerate directions by recursive bounded products and centers by their meshes. Trying every pair of labels across an arc only changes the absolute constant in the exponent. Each stored path has length at most the graph order. All exact sums, keys and mesh comparisons have polynomial bit length. This proves the subroutine.
