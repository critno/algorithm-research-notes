# Deterministic recovery of a path under simultaneous budgets

Research draft, 25 December 2026. This note gives a deterministic reduction from path recovery to linear optimization of approximate barycenters in small cost boxes. The last section implements that operation using a version of [box flow](https://github.com/critno/algorithm-research-notes/blob/main/multi-resource-optimization/research-notes/early-density-flow/BOX-FLOW.md). All hidden distributions are used only in the proof.

## Theorem

Let a directed graph have nonnegative rational edge costs in $d$ coordinates and budgets $B_i\ge 0$. For $0<\varepsilon\le 1$ there is a deterministic algorithm with running time

$$
(C/\varepsilon)^{O(d)}\operatorname{poly}(\text{input bit length})
$$

which returns a simple $s$–$t$ path of costs at most $(1+\varepsilon)B_i$ in every coordinate, or correctly declares that there is no path of costs at most $B_i$ in every coordinate. For $d=O(\log m)$ and fixed $\varepsilon$, the time bound is polynomial. The algorithm can return an augmented path on an intermediate instance.

Two features matter. A subproblem carries a vector close to the mean of a distribution on actual paths in a narrow box. When the subproblem is split, only one linear functional of that vector has to be protected. Separately, processing splits in depth-first order permits adaptive selection of the coordinates needing unusually narrow boxes. Their total precision cost is bounded at every split.

## 1. Interface for a narrow box

First remove positive-cost edges in zero-budget coordinates and discard those coordinates. Normalize the rest to budget one and delete edges with an entry larger than one. Solve ordinary reachability if no coordinates remain. The cases $s=t$ and graphs with at most one vertex are immediate. Use a layered graph of $H=n-1\ge 1$ steps, with zero padding at $t$. Costs of an edge and of a walk are denoted by $c_e$ and $X(P)$. At the end remove padding and erase cycles, which cannot increase any cost. All calls below use subgraphs with at most $H$ steps, possibly with a polynomial-size finite automaton included in their vertex labels.

Fix a layered subproblem with specified endpoints. For integers $j_i\ge 0$ and positive rational widths $\delta_i$, put

$$
C_i=[j_i\delta_i,(j_i+1)\delta_i],\qquad
C_i^+=[\max(0,(j_i-1)\delta_i),(j_i+2)\delta_i].
$$

Products of the intervals are denoted by $C,C^+$. For a given rational vector $\lambda\ge 0$ and tolerance $0<\eta<1$, use the following deterministic routine.

* It returns failure or a rational $b\in C^+$. Every returned $b$ has an associated distribution on actual subproblem paths, all with $X(P)\in C^+$, satisfying $\|\mathbb E X(P)-b\|_\infty\le\eta$.
* If any path has $X(P)\in C$, failure is impossible. For every such path the answer satisfies
  $$
  \lambda\cdot b\le\lambda\cdot X(P)+\eta\|\lambda\|_1.
  $$
* Its running time is $C_0^{O(d)}\prod_i(j_i+1)^{O(1)}\operatorname{poly}(\text{bit length},H,1/\eta)$. The output coordinates are rounded to multiples of $\eta/8$ and then clipped to $C_i^+$. Thus the output denominator need not retain the input objective's denominator.

Section 5 proves this interface directly. It does not ask for the distribution itself. In particular, the vector $b$ need not be the cost vector of any one path. An empty interval of layers with equal endpoints is handled separately by the singleton zero path with box $\{0\}$, $b=0$. An empty interval with unequal endpoints is impossible.

## 2. Splits and precision

Put

$$
w_e=1+\sum_i\lceil Hc_{e,i}\rceil,\qquad D=3dH,\qquad
h=\varepsilon/512,\qquad \eta=h/(100D^2).
$$

These integer weights satisfy $\sum_i X_i(P)\le w(P)/H$. A budget-feasible path of $H$ layers has $w(P)\le H+Hd+Hd\le D$. A node at depth $\ell$ has parameters

$$
k=2^\ell,\qquad r_\ell=2^{\lfloor\ell/4\rfloor},\qquad
W_\ell=\lfloor D/k\rfloor .
$$

Its subproblem is a pair of layered endpoints and the constraint $w(P)\le W_\ell$. Track the integer weight in the graph, using fresh states $0,\ldots,W_\ell$ starting from zero, and merge permitted final states. Never retain a previous node's weight automaton. A nonempty path requires $k\le D$.

A path of weight at most $W_\ell$ has a median edge such that the portions strictly before and strictly after it each have weight at most $W_{\ell+1}$. Take the first edge reaching half the total weight. Its positive weight makes this work also for odd totals. The algorithm tries all edges at all positions in the current layer interval. The two remaining portions become its left and right children with the indicated endpoints and weight caps. A chosen edge is fixed permanently.

There is one vector $E_\ell$, initially zero, per depth. Define its current active set by

$$
A_\ell=\{i:E_{\ell,i}\ge h/r_\ell\}.
$$

At depth $\ell$, the algorithm constructs both child boxes using the union $S=A_\ell\cup A_{\ell+1}$ as it stands before this split. With $k'=2k$ put

$$
\rho_i=
\begin{cases}
r_{\ell+1}&i\in S,\\
1&i\notin S,
\end{cases}
\qquad
\delta_i=\frac{h}{k'\rho_i}.
$$

Each nonempty child is assigned a box with these widths. Try all nonnegative indices satisfying

$$
\sum_i j_i/\rho_i\le 3d/h. \tag{1}
$$

This includes a box containing every possible child witness. Indeed choose $j_i=\lfloor X_i(P)/\delta_i\rfloor$ and use $\sum_i X_i(P)\le W_{\ell+1}/H\le 3d/k'$. Empty children use only the singleton box described earlier. Decisions in the two subtrees are deferred until both children have been assigned boxes and vectors.

## 3. Choosing a split deterministically

The root has $b=\mathbf 1$ and allowed box $R=[0,1]^d$. A nonroot node stores its returned vector $b$ and $R=C^+$ from its creation. At a nonempty node of depth $\ell$ set $\lambda=(E_\ell)_+$, with positive part taken coordinatewise. For each candidate median edge $e$ and child boxes, apply the routine of Section 1 at the common objective $\lambda$ to the two children. Skip on failure. Write the two answers as $b_L,b_R$ and the unexpanded child boxes as $C_L,C_R$. Require

$$
(c_e+C_L+C_R)\cap R\ne\varnothing,\tag{2}
$$

$$
u=c_e+b_L+b_R-b,\qquad
\lambda\cdot u\le 3\eta\|\lambda\|_1. \tag{3}
$$

Here the sum in (2) is an interval sum in each coordinate. Take the first passing candidate in any fixed order, add $u$ to $E_\ell$, then recursively process the left subtree to completion followed by the right subtree. No other vector is updated by this split. Empty children never need an update. If no choice passes, return the negative answer.

**Existence of a passing candidate.** Assume a true root witness. At the root it can be used directly. At any nonroot node the stored distribution guarantees at least one actual path $P$ with $X(P)\in R$, weight at most $W_\ell$, and

$$
\lambda\cdot X(P)\le \lambda\cdot b+\eta\|\lambda\|_1.
$$

Indeed one element is no worse than the mean in this particular direction. The direction can be decided long after $b$ was computed. Take that path's median edge and child indices as in (1). Condition (2) then holds. Both child calls succeed and their individual objective guarantees, added to the preceding inequality, give (3). This proves existence without locating $P$. Conversely every accepted child has its own promised distribution, even if there was no exact path in the child's unexpanded box. Future recursive calls rely only on the expanded box and stored vector.

There is no need to assemble a globally consistent family of distributions. Each nonempty split fixes a new edge position in an interval already determined by its endpoints. In the final ordered path $P_{\rm out}$ every nonroot vector cancels between its creation and its split, including the trivial zero vectors. Hence

$$
X(P_{\rm out})-\mathbf 1=\sum_\ell E_\ell. \tag{4}
$$

## 4. Error analysis and counting

For a nonroot node let $\Delta_i$ be the width of its unexpanded box set by its parent. Then $R_i$ has length at most $3\Delta_i$. For each child, every coordinate of its returned vector differs from every point of its unexpanded interval by at most $2\delta_i$. Using the point in (2) and $b\in R$ gives

$$
|u_i|\le 3\Delta_i+4\delta_i\le 6h/k. \tag{5}
$$

At the root the upper bound $u_i\le 6h$ alone holds and is enough. If a coordinate is active at the node's depth both when the node was created and just before it is split, then $\Delta_i=h/(kr_\ell)$ and $\delta_i\le h/(2kr_\ell)$. Thus in this case

$$
u_i\le 6h/(k r_\ell). \tag{6}
$$

A depth has at most $k$ updates. Consequently $\|\lambda\|_1\le 6dh$ by (5). Since $k\le D$, (3) gives $\lambda\cdot u\le dh^2/k^2$. For a nonroot depth, the positive-part square satisfies

$$
\|(E_\ell+u)_+\|_2^2\le
\|(E_\ell)_+\|_2^2+2(E_\ell)_+\cdot u+\|u\|_2^2.
$$

The increment is at most $38dh^2/k^2$. At the root after its only update the squared positive part is bounded by $36dh^2$. At every time, including those between two different subtrees, we therefore have

$$
\|(E_\ell)_+\|_2^2\le 38dh^2/k,\qquad
|A_\ell|\le 38d\,r_\ell^2/k\le 38d/\sqrt{k}. \tag{7}
$$

**The timing of refinement.** Between a node's creation and the instant it is split there can be at most one other update at its depth. For a left child there is none. For a right child its left sibling can update that depth once, and every subsequent operation in the left subtree has greater depth. Thus if just before a split $E_{\ell,i}\ge h/r_\ell+6h/k$, coordinate $i$ was already active when the node was created, by (5). It is still active, so (6) applies. Each update from below this threshold can overshoot it by at most $6h/k$. After the last such crossing there are at most $k$ updates of size at most $6h/(kr_\ell)$ from above. Including the root directly gives

$$
E_{\ell,i}\le h/r_\ell+12h/k+6h/r_\ell\le 19h/r_\ell.
$$

Because $\sum_{\ell\ge0}1/r_\ell=8$, (4) bounds every final cost by $1+152h\le 1+\varepsilon$.

**Size of the search.** By (7) we have $|S|\le 76d/\sqrt{k}$. Consequently $\prod_i\rho_i\le(2k)^{19d/\sqrt{k}}\le C_1^d$ for an absolute constant, since $\log(2k)/\sqrt{k}$ is bounded. Writing $q_i=\lfloor j_i/\rho_i\rfloor$ in (1), we have $\sum_i q_i\le 3d/h$. Enumerating these weak compositions and the remainders gives at most

$$
\binom{d+\lfloor 3d/h\rfloor}{d}\prod_i\rho_i\le(C_2/h)^d
$$

boxes per child, before testing (1). For any such box the arithmetic-geometric mean inequality yields

$$
\prod_i(j_i+1)\le \prod_i \rho_i\,\prod_i(1+q_i)
\le C_1^d(1+3/h)^d.
$$

Trying pairs of boxes and calling the routine costs $(C_3/\varepsilon)^{O(d)}$ times a polynomial in the input length. This cost is paid only at the at most $H$ nonempty nodes of the chosen decomposition. The procedure never explores the descendant trees of trial boxes. The construction and bounds also apply to unsuccessful runs up to the first failed split.

Every stored $b$ is quantized and clipped at simple rational endpoints. Each $E_\ell$ sums at most $H$ differences of such vectors and original costs, so its bit length is polynomial in the input and $H$. In particular, LP solution denominators are never propagated down the tree. The cap $D$ and $1/\eta=100D^2/h$ have polynomial value in $d,H,1/\varepsilon$. This proves the claimed bit complexity given the interface.

## 5. Implementing the narrow-box routine

We include the details because two-sided localization and a mean objective are important here. The construction uses elementary sampled boxes as in [BOX-FLOW.md](https://github.com/critno/algorithm-research-notes/blob/main/multi-resource-optimization/research-notes/early-density-flow/BOX-FLOW.md), with restrictions on the supports of individual generators at both ends of each edge. There is no need to simulate a random route.

### 5.1. A rectangle rule

On any product of $d$ finite integer intervals, there is a deterministic uniform multiset whose empirical probabilities differ from the uniform product measure by at most $\tau$ on every subrectangle. Its construction time and size are $2^{O(d)}\operatorname{poly}(1/\tau,d,\text{endpoint bit lengths})$.

For completeness, translate the factors to $[0,M_i-1]$. Independent uniform $L$-bit integers $U_i$ mapped by $\lfloor M_iU_i/2^L\rfloor$ have total variation error at most $\sum_i M_i/2^L\le\tau/8$ for suitable $L$. Each factor test is membership in a single interval on the $L$-bit integers. Determine it by reading high bits first. The probability of needing more than $t$ bits is at most $\min(1,2^{1-t})$, since at most two prefix cells can straddle endpoints. The reading time $T_i$ then satisfies $\mathbb E 2^{T_i/2}\le 8$ by summing the tail. Independence implies that at depth $B=2(3d+\lceil\log_2(16/\tau)\rceil)$ the overflow probability of the sequential decision tree is at most $\tau/16$.

On $N=dL$ bits use bias $\xi=\tau 2^{-B-4}$. Choose $Q=2^a$ between $2N/\xi$ and $4N/\xi$, enumerate $s,t\in\mathbb F_Q$, and output bits $\operatorname{Tr}(s t^i)$ for $0\le i<N$. Every nonempty parity has bias at most $N/Q$, by averaging over $s$ and counting roots of the resulting nonzero polynomial in $t$. The trace pairing is nondegenerate since the trace polynomial has degree less than $Q$ and is nonzero. An irreducible defining polynomial can be found even by enumerating candidates and trial factors in $\operatorname{poly}(Q)$ time. Each truncated leaf is a conjunction on selected bits and its multilinear parity expansion has absolute coefficient sum one. The error on any union of leaves is at most $2^B\xi$. Apply this to acceptance and to overflow. Together with the uniform overflow bound and mapping error, this proves the rule. Each mapped sample occurs with its multiplicity.

### 5.2. Safe generators and LP

For the input box of Section 1 set $U_i=(j_i+1)\delta_i$. Delete edges with any $c_{e,i}>U_i$, because nonnegativity excludes them from a path in $C$. Use scaled increments $a_{e,i}=c_{e,i}/U_i\in[0,1]$. Keep original costs for the objective. Let

$$
v_i=1/[16(j_i+1)],\qquad J=\prod_i[-v_i,v_i],\quad
K=[-1,2]^d,\quad F=[-2,3]^d.
$$

Use the lattice $(1/M)\mathbb Z^d$ for a common multiple $M$ of denominators of the scaled increments and all endpoints. The product of denominators suffices and has polynomial bit length. Restrict all boxes to this lattice. Write $N_J=|J|$, $A=|F|/N_J$, $B_K=|K|/N_J$. Then $A,B_K\le C_4^d\prod_i(j_i+1)$. Mass means a sum of density values divided by $N_J$.

Let $V$ and $L_E$ count vertices and edges of this particular layered subproblem. We can remove dead ends and reject if there is no path. For a nonempty subproblem write

$$
\gamma=\frac{\eta}{1000(H+1)},\qquad
\zeta=\frac{\gamma}{4(V+1)(B_K+1)},\qquad
\tau_F=\frac{\zeta}{4A}.
$$

Take a rectangle rule on $F$ of error $\tau_F$ with anchors $y_1,\ldots,y_p$. For any lattice $X\in[0,1]^d$ consider

$$
g_X(q)=\frac A p\sum_{j=1}^p
{\bf1}_{y_j\in X+J}{\bf1}_{q\in y_j+J}.
$$

Its mass differs from one by at most $A\tau_F$. It is supported on $X+2J$. At every $q$ it is within $A\tau_F$ of $|(X+J)\cap(q-J)|/N_J$, since this intersection is a rectangle in $F$. The latter function is exactly a translate of its value at $X=0$. In particular $|g_X(q-a)-g_{X+a}(q)|\le 2A\tau_F$ when both centers lie in $[0,1]^d$.

The source has fixed density $g_0$ and mass $Z$. For each edge use nonnegative coefficients $\alpha_{e,j}$ with sum at most two, defining

$$
f_e(q)=\sum_j\alpha_{e,j}{\bf1}_{q\in y_j+J}.
$$

Allow a coefficient only when its box and its translate by $a_e$ are both contained in $K$. On an edge entering the final vertex require in addition

$$
y_j+J+a_e\ \subseteq\
\prod_i[j_i/(j_i+1)-2v_i,\ 1+2v_i]. \tag{8}
$$

These are explicit interval tests. At every nonterminal vertex $z$ let $r_z$ be the incoming density minus the outgoing density, using translated incoming edges $f_e(q-a_e)$ and taking $g_0$ as source input. Put $B=4(L_E+1)$. Impose $|r_z(q)|\le\zeta$ at the points of a single rectangle rule on $K$ of error $\tau_K=\zeta^2/B^2$.

Define $F_e=\sum_j\alpha_{e,j}$, which equals the entire mass of $f_e$. Minimize the linear objective

$$
\lambda\cdot m,\qquad m=\sum_e F_e c_e
$$

by an exact rational LP, and report failure on infeasibility.

If an actual path has $X(P)\in C$, its scaled prefixes lie in $[0,1]^d$. Assign the density $g_X$ on the edge leaving scaled prefix $X$, zero on other edges. Every generator used is supported within $X+2J$ and translates into $X+a_e+2J$. These sets satisfy the restrictions, including (8) for the final edge. All sampled discrepancies are at most $2A\tau_F\le\zeta$. Thus the LP accepts, and for every such path its optimum satisfies

$$
\lambda\cdot m\le\lambda\cdot X(P)+H\gamma\|\lambda\|_1, \tag{9}
$$

because each used edge has mass within $A\tau_F\le\gamma$ of one and original costs are at most one.

### 5.3. Why the LP gives the required mean

For any feasible LP solution, $r_z$ is a signed sum of indicators of rectangles with absolute coefficient sum at most $B$. Its square is a sum of rectangle indicators of total absolute coefficient at most $B^2$, because pairwise intersections are rectangles. Hence the true mean square on $K$ is at most $\zeta^2+B^2\tau_K=2\zeta^2$. By Cauchy–Schwarz,

$$
S=\frac1{N_J}\sum_{z\ne t}\sum_{q\in K}|r_z(q)|
\le 2VB_K\zeta\le\gamma,\qquad |Z-1|\le\gamma.
$$

For the proof only, propagate the source mass through the full lattice. At a state with actual arrived mass density $a$ and total declared outgoing density $o$, distribute $\min(a,o)$ proportionally among declared outgoing densities, discarding the excess. When $o=0$ send zero. By induction every used edge density is dominated by $f_e$ and arrivals are bounded by the declared inputs. Loss at a state is at most $(r_z(q))_+$. Supports stay in $K$. Thus the mass $Z'$ of complete paths lies in $[Z-S,Z]$ and is positive. Normalize this complete mass to obtain a distribution, with unscaled mean $\mu$. Its paths start in $2J$ and end in (8), with displacement equal to their scaled cost. Consequently each unscaled cost lies between $j_i\delta_i-4v_i U_i$ and $(j_i+1)\delta_i+4v_i U_i$. Since $4v_i U_i=\delta_i/4$, all these paths belong to $C^+$.

At any layer cut the sum of the declared edge masses lies between $Z-S$ and $Z+S$, by summing the conservation residuals through the preceding layers. The complete paths contribute exactly $Z'$ mass across this cut, edgewise dominated by the declared masses. The total unused declared mass on the cut is therefore at most $2S$. With at most $H$ cuts and original edge costs bounded by one, this proves

$$
\|m-Z'\mu\|_\infty\le 2HS,\qquad
\|m-\mu\|_\infty\le 4H\gamma. \tag{10}
$$

Round $m$ coordinatewise to multiples of $\eta/8$ and then clip to $C^+$. Since $\mu\in C^+$, clipping cannot increase the distance to $\mu$. Therefore $\|b-\mu\|_\infty\le \eta/8+4H\gamma<\eta$ and $\|b-m\|_\infty\le \eta/8+8H\gamma$. Combining with (9) proves the requested objective inequality, since $\eta/8+9H\gamma<\eta$.

The two rectangle rules, all coefficients, and the rational optimization have size or running time polynomial in $2^d,A,B_K,V,L_E,H,1/\eta$ and the input bit length. Cardinalities of lattice rectangles are computed by products of integer interval sizes. The full lattice and distribution in the proof never have to be enumerated. This proves the interface and completes the theorem.

## Scope

The nonnegative increments are used to control all scaled prefixes of an exact box witness and to bound the total sizes of child boxes by integer path weights. The method here claims neither a signed endpoint-only result nor an efficient decoder of an arbitrary fixed transport certificate. It constructs a path by polynomially many new deterministic optimization calls, with adaptive two-sided boxes. It also avoids assuming that independently rounding scalar edge marginals preserves feasibility.
