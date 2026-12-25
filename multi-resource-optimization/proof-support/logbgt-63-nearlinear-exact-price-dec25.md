# Exact scalar pricing by two directions and adjacent multipliers

Research note, 25 December 2026. The starting point is the monotone signed-bin path algorithm of the native research team. The new step uses two adjacent values of a price multiplier and an all-vertices join. This note includes one explicit version of the bins to make the proof self-contained.

## 1. Result

Let a directed graph have $n$ vertices and $m$ arcs. There are $d\ge1$ nonnegative rational resource costs with budgets $B_i\ge0$, and a scalar additive price $p$. Assume prices are nonnegative, or more generally that there is no negative-price directed cycle on the relevant graph. This includes arbitrary signed prices on a DAG. For $0<\varepsilon\le1$, a deterministic algorithm returns an actual simple $s$–$t$ path with

$$
 c_i(P)\le(1+\varepsilon)B_i,\qquad
 p(P)\le \min\{p(Q): c_i(Q)\le B_i\ \forall i\}
$$

whenever the minimum on the right is over a nonempty family. If the strict family is empty the algorithm may return an augmented path or report infeasibility. An exact price cap may be imposed by a final check.

For nonnegative prices or a supplied feasible price potential the running time is

$$
 (C/\varepsilon)^{O(d)}(m+n\log(2+n))\,\operatorname{poly}(L),
$$

where $L$ includes the bit length of prices in common integer units, input coefficient precision and $\log(2+n)$. A logarithmic heap overhead can equivalently be included in the polynomial in $L$. With signed prices and no negative cycle, add the cost of a single deterministic negative-weight shortest-path computation, which can also be implemented by almost-linear exact min-cost flow as described below. For binary fractions (dyadic prices) the common scaling costs only the maximum fractional precision. For general rationals the statement explicitly charges the bit length after common scaling. Section 7 gives details and limitations.

The decisive comparison is between a prefix in a run at multiplier $\beta$ and a suffix in the run at $\beta/2$. A very large price saving can undermine the resource estimate on continuing the prefix. At the first scale where that happens, the saving already pays for the entire price loss of the previous-scale suffix. The algorithm need not recognize this event.

## 2. Preprocessing and bins

Delete arcs positive in a zero-budget row, drop these rows, normalize positive budgets to one and delete arcs exceeding any normalized budget. Remove vertices outside the ordinary source-to-target corridor. Handle trivial cases directly, using ordinary shortest paths if no rows remain. Use integer price units and, if necessary, reweight by a vertex potential so that $p_e\ge0$ for every retained arc. Every path price difference with the same endpoints is unchanged. In the reversed graph use the same reweighted price on the reversed arc.

One may assume the costs used by the algorithm have common denominators of polynomial bit complexity in $\log n+\log(1/\varepsilon)$. For example replace every normalized cost by its floor on a mesh $1/\lceil 8n/\varepsilon\rceil$. Strict feasibility is preserved. A simple path loses at most $\varepsilon/8$ per row on restoring the original costs. All comparator costs below refer to these rounded resources, and prices remain exact. One can first replace $\varepsilon$ by a dyadic number in $[\varepsilon/2,\varepsilon]$.

Set
$$
 \alpha=\varepsilon/8,\quad a=1/\alpha,\quad
 \eta=1/256,\quad \kappa=\eta/1024,\quad
 \delta(l)=2^{\left\lfloor\log_2(\kappa/(a+l)^2)\right\rfloor}.
$$
The meshes are nested powers of two. A label is a pair $(b,\lambda)$ in which $\lambda_i$ is a nonnegative integer multiple of $\eta$,
$$
 \prod_{i=1}^d(1+\lambda_i/\eta)\le (2^{16}/\varepsilon)^d,\qquad
 b_i\in[0,2]\cap \delta(\lambda_i)\mathbb Z.
 \tag{1}
$$
A stored representative is an actual walk from the current source to a vertex, with resource vector $X$ and price $p_X$, satisfying
$$
 |X_i-b_i|\le\delta(\lambda_i).
$$
The residual $r=X-b$ is signed. At a given label the key of a representative is
$$
 K_{\lambda,\beta}(X)=\lambda\cdot X+\beta p_X .
$$

Order labels by increasing $\sum_i b_i$, breaking ties by decreasing $\sum_i\lambda_i$ and then in any fixed way. Start the zero label at the source with the empty walk and keep it on ties. At each label run a multisource Dijkstra scan initialized by all its candidates from earlier labels. From a settled representative, extend along each outgoing arc and offer the extended walk to every compatible current or later label at the head. Compare offers by the receiving label's key. Within the current label a settled vertex need not be revisited. Save predecessor pointers to settled representatives.

The precise guarantee we need is local. For every settled representative and each compatible extension to a current or later label, the receiving vertex eventually has a representative of key at most the offered key. For a vertex already settled in the same label this follows because the extension adds $\lambda\cdot c_e+\beta p_e\ge0$ and settling keys are nondecreasing. In all other cases it follows from insertion and comparison. This reasoning permits compatibility to depend on the particular settled walk. It does not require optimal substructure for all walks in a box.

## 3. Following a strict comparator

Fix a strictly feasible comparator path in either orientation. Denote its prefix resources by $S_j$ and prices by $P_j$. The following label choices are for the proof only. At prefix $j$ put
$$
 e_j=b_j-S_j,\quad r_j=X_j-b_j,\quad G_j=P_j-p_{X_j}.
$$
Thus $G_j>0$ is a price saving. Use the empty representative at $j=0$. Define for $z<\alpha$
$$
 f(z)=-\log(1-z_+/\alpha)-z_+/\alpha,\quad
 g(z)=f'(z)=\frac{1}{\alpha-z_+}-a,\qquad F(e)=\sum_i f(e_i).
$$
The function $f$ is convex, nonnegative and continuously differentiable. We maintain
$$
 e_i<\alpha,\qquad |g(e_i)-\lambda_i|\le 5\eta/4.
 \tag{2}
$$
An old subscript is suppressed in coordinatewise statements. For an extension of resource charge $c$ set $y=X+c$. In one coordinate with old direction $l$ choose $l'$ by the following rules.

* If $l>0$ and $g(e)\le l-\eta$, take $l'=l-\eta$.
* If $g(e)\ge l+\eta$ and $y>b$, take $l'=l+\eta$.
* In every other case take $l'=l$.

Choose $b'$ by rounding $\max(b,y)$ **up** to a multiple of $\delta(l')$. Hence $b'\ge b$. If $y\le b$ the mesh cannot get finer. Nested meshes then imply
$$
 b'-b\le \delta(l')-\delta(l),\qquad y\ge b-\delta(l),
$$
so $|y-b'|\le\delta(l')$. For $y>b$ this same compatibility follows by rounding. Every increase of $l$ forces a strict increase of $b$. Thus the next label is the same or later in the scan, including when some directions decrease at unchanged centers.

Write $e'=b'-(S+c)$. Then
$$
 |e'-e|=|r-(y-b')|\le\delta(l)+\delta(l')
 \le \frac{3\kappa}{(a+l)^2}. \tag{3}
$$
From (2), $\alpha-e_+\ge1/[2(a+l)]$. Throughout the interval in (3) the distance of the positive part from $\alpha$ remains at least $1/[4(a+l)]$. Consequently $e'<\alpha$ and
$$
 |g(e')-g(e)|\le 48\kappa\le\eta/4.
$$
On a change of $l$ we have $|g(e)-l'|\le\eta/4$ before the step. When a possible increase is blocked by $y\le b$, the unchanged mesh gives $b'=b$, so $e'\le e$. These facts prove (2) inductively. In particular $b'<1+\alpha<2$ because the comparator prefix is feasible.

We will check the product cutoff (1) before each step in Section 5. All estimates through the new step use only (2) at the preceding step to choose and bound the new direction.

## 4. Total variation and the price inequality

For any tracked prefix ending at index $j$, in each row
$$
 V_i=\sum_{h=1}^j |e_{h,i}-e_{h-1,i}|
 \le b_{j,i}+S_{j,i}\le2+\alpha<3.
 \tag{4}
$$
Here both $b$ and $S$ are nondecreasing. We also have
$$
 \sum_{h=1}^j \delta(\lambda_{h-1,i})\,
 |\lambda_{h,i}-\lambda_{h-1,i}|\le 8\kappa V_i. \tag{5}
$$
To see this, consider the successive changes of this direction. Immediately after the previous direction change, measured at the pre-step discrepancy of that change, $g$ differed from the new level $l$ by at most $\eta/4$. For the first change start with $g(0)=l=0$. At the current pre-step discrepancy $g$ differs from $l$ by at least $\eta$ and at most $5\eta/4$. Thus between these two pre-step positions $g$ has changed by at least $3\eta/4$ in absolute value. On the real interval between their discrepancies the Lipschitz constant of $g$ is at most $4(a+l)^2$, by monotonicity of $g$ and the endpoint bounds. The variation consumed on this index interval is therefore at least $3\eta/[16(a+l)^2]$. The charge $\delta(l)\eta$ is at most $8\kappa$ times that variation. The charged index intervals have disjoint steps, giving (5).

At extension $h$ the local representative guarantee gives
$$
 \lambda_h\cdot(e_h-e_{h-1})
 \le \lambda_h\cdot(r_{h-1}-r_h)+\beta(G_h-G_{h-1}). \tag{6}
$$
Convexity bounds the increment of $F$ by $g(e_h)\cdot(e_h-e_{h-1})$. Replace this gradient by $\lambda_h$ using (2), then sum (6). Since $r_0=0$ and $G_0=0$, summation by parts yields
$$
 \begin{aligned}
 F(e_j)&\le \beta G_j+\frac{5\eta}{4}\sum_i V_i
 +\sum_{h=1}^j(\lambda_h-\lambda_{h-1})\cdot r_{h-1}
 -\lambda_j\cdot r_j \\
 &\le \beta G_j + d(15\eta/4+24\kappa+\kappa)
 \le \beta G_j + d/32 . \tag{7}
 \end{aligned}
$$
Here $l\delta(l)\le\kappa$ for every direction. In particular, while tracking is possible, **the price loss is at most $d/(32\beta)$**, including the last tracked vertex. A large positive $G_j$ can obstruct further tracking, and is handled next.

## 5. Why the finite label set is sufficient

For a fixed run, stop following the comparator as soon as a tracked vertex satisfies
$$
 \beta G_j>d . \tag{8}
$$
Include that vertex in the tracked portion. If no previous stop has occurred, (7) gives $F(e_{j-1})\le 33d/32$. This also holds at the empty prefix. For the candidate next direction $l'$ in a row we have $l'\le g(e)+3\eta$, where $e$ is the old discrepancy. Thus
$$
 1+l'/\eta\le (4+a/\eta)(1+g(e)/a),\qquad
 \log(1+g(e)/a)=f(e)+e_+/\alpha.
$$
Multiplying over all rows gives
$$
 \prod_i(1+\lambda_{j,i}/\eta)
 \le (4+a/\eta)^d\exp((33/32+1)d)
 \le (2^{16}/\varepsilon)^d.
$$
The product is therefore inside (1) **before** the new representative is chosen. Section 3 shows the center is also inside the cutoff. This completes the induction behind (7) even if the new vertex is the first stop. At every tracked vertex, including a stop,
$$
 X_{j,i}\le S_{j,i}+\alpha+\kappa/a^2. \tag{9}
$$

## 6. Joining two adjacent scales

Use the same integer prices in both directions. Let $U=1+n\max_e p_e$, taking the maximum to be zero if there are no edges. Start at a positive dyadic power $\beta_0=2^z$ with integer $z$ with $1/(2U)<\beta_0\le1/U$, and double up to the first $\beta\ge d$. Run the label algorithm from $s$ and from $t$ in the reversed graph at each multiplier. In particular every vertex is available as a possible join.

Keep the cheapest acceptable complete path among the following candidates.

* The forward answers at $t$ at each multiplier.
* At each adjacent pair $\beta/2,\beta$, and at each vertex $v$, every concatenation of a forward answer at $v$ from one multiplier and a backward answer at $v$ from the other. Use both choices of orientation and all label pairs.

A candidate can be screened by its stored totals in constant vector operations. Require each rounded resource total to be at most $1+2(\alpha+\kappa/a^2)$. Only the final winner needs to be unpacked. Erase cycles, which have nonnegative prices and resource costs, and restore the original resource values. The resulting simple path is within the requested budgets because $2(\alpha+\kappa/a^2)+\varepsilon/8\le\varepsilon$.

To prove the price claim, fix a strict optimum simple path $Q$. Follow it in the two directions separately. By nonnegativity every comparator prefix in either direction costs less than $U$, and representative prices are nonnegative, so the first multiplier has no stop (8).

If there is a first multiplier $\beta$ with a stop in either orientation, let $v$ be such a stopping vertex. The tracked piece of $Q$ there is replaced by an actual walk saving more than $d/\beta$. At $\beta/2$ there was no stop in the other direction, hence the complementary piece of $Q$ at that same vertex has a stored replacement losing at most
$$
 \frac{d}{32(\beta/2)}=\frac{d}{16\beta}.
$$
The join of these two walks is considered by the algorithm. It is strictly cheaper than $Q$ and passes the screen by (9) applied to both pieces. No relationship between their histories, bins or directions is needed.

If there is no stop, the final forward run reaches $t$ with price loss at most $d/(32\beta)<1$ in integer price units. Integrality gives price at most that of $Q$, and (9) gives the screen. Thus in all cases a passing candidate exists. A failure to find one certifies that the strict family was empty.

In this proof the optimum path, its discrepancy, the first stopping multiplier and the stopping vertex are all analysis devices. The implemented search uses a single pair of all-vertices tables at each scale and the two tables of the preceding scale. In particular it never solves a new path problem for a designated pivot vertex.

## 7. Size, arithmetic and scope

Write $A=2^{16}/\varepsilon$. The number of direction tuples is at most
$$
 A^{2d}\left(\sum_{q\ge1}q^{-2}\right)^d
$$
by weighting the integer tuples $q_i=1+\lambda_i/\eta$ with $\prod_i q_i^{-2}$. They can be enumerated by extending partial tuples while the product stays within the cutoff. For a fixed tuple, since the dyadic mesh is at least $\kappa/[2(a+l)^2]$, the number of center tuples is at most
$$
 \prod_i(1+4(a+\lambda_i)^2/\kappa)
 \le (C/\varepsilon)^{O(d)}
$$
using $(a+\lambda_i)\le a q_i$ and (1). The total label count $N$ is $(C/\varepsilon)^{O(d)}$. Each oriented run settles at most $nN$ representatives and scans at most $mN$ extensions with at most $N$ label comparisons per extension. Binary heaps suffice, and so does scanning $nN^2$ joins at each adjacent pair. Every stored walk has length at most $nN$ by the order of settlements. Predecessor pointers give linear reconstruction time in this length. Cycle erasure can be done by keeping a stack and the current position of each vertex.

The number of scales is $O(1+\log U+\log(d+1))$. All key comparisons use exact dyadic directions and multipliers and the fixed common resource mesh. Their bit lengths are polynomial in the integer price length, $\log(2+n)$, $d$, and $\log(2/\varepsilon)$. Label generation needs only rational comparisons, including power-of-two comparisons for the mesh. The functions $g$ and $f$ are used only in the analysis.

For general signed prices without a negative cycle, a standard potential $\pi$ satisfies $p_e+\pi(u)-\pi(v)\ge0$ for $e=uv$. One way to obtain it is to add a source $o$ with zero-price arcs to all vertices and compute shortest distances. Here is an explicit reduction to polynomially bounded integer min-cost flow. Temporarily write $p$ for the original signed integer price and include the arcs from $o$. For decreasing $k$ down to zero use $p^{(k)}_e=\lceil p_e/2^k\rceil$, starting large enough that these entries are zero or one. No stage has a negative cycle, since rounding up preserves the nonnegativity of every cycle sum. Compute the first distances directly. When going from $k$ to $k-1$, reweight the new prices by twice the old distances. Every resulting price is at least $-1$ because $p^{(k-1)}_e-2p^{(k)}_e$ is zero or $-1$. Every new reweighted shortest distance is at most zero, by using an old shortest path on which the old reduced prices vanish. Thus a simple new shortest path cannot contain a reweighted price above $n$ and we can discard all those arcs for this one computation. Add twice the old distance back to each computed distance to recover the new original distances, taking the distance of $o$ to be zero. Restore all original arcs at each new stage.

For a stage with bounded reweighted prices, supply $n$ units at $o$ and demand one at every original vertex with capacities $n+1$ on all remaining arcs. Find an integral optimal min-cost flow by the deterministic almost-linear exact min-cost-flow theorem of van den Brand et al. (FOCS 2023). Every path of a path decomposition is shortest to its endpoint, since the sum of shortest distances is attainable within capacity and all cycles have nonnegative price. Any cycles in the decomposition have price zero. Every original vertex is reachable from $o$ in the positive support and all support arcs are tight for the shortest distances. Thus a single traversal of the positive support recovers the integer distances without forming a full flow decomposition. Equivalently one may use a shortest-path solver directly. For signed prices on a DAG topological order suffices.

With unrestricted rational numerators and unrelated denominators one may clear denominators exactly, with bit complexity polynomial in the resulting common price length. A near-linear bound depending only on the **maximum individual** denominator length for unrelated denominators is not claimed by this scaling argument. With arbitrary negative cycles, even zero-resource minimum-price **simple** paths contain the longest simple path problem by assigning price $-1$ to every arc. The no-negative-cycle hypothesis can thus be dropped for a different model only with appropriate extra assumptions.

The same proof compares to any specified strict feasible path. It also gives a single exact upper-bound test for the scalar price in addition to the soft resource budgets.
