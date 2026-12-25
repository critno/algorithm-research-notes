# All targets with one exact price by a shared forward transition graph

Research note, 25 December 2026

## 1. Theorem

Let $G$ be directed with $n$ vertices and $m$ arcs, source $s$, $d\ge1$ nonnegative additive resources and one exact additive price. Assume prices are nonnegative integers in common units, or are supplied with a potential making them so. Normalize the resource budgets to one, removing any arc positive in a zero-budget coordinate. Let $0<\varepsilon\le1$. Use the nonnegative prices after reweighting in
$$
 U=1+n\max_e p_e .
$$

There is a deterministic algorithm constructing **one shared collection of path pointers for all targets**. For every vertex $v$ and every simple $s$-to-$v$ path $Q$ of resource vector at most $\mathbf1$, the collection at $v$ contains a simple path $P$ such that
$$
 p(P)\le p(Q),\qquad c_i(P)\le c_i(Q)+\varepsilon
 \quad(1\le i\le d).
 \tag{1}
$$
Consequently for each vertex with a strict feasible path, the minimum price of a stored path within the augmented budgets is at most the strict optimum. The additive menu in (1) is simultaneous over all comparators, not just the optimum at the all-ones cap.

The number of arithmetic and comparison operations on exact words, including heap overhead, is
$$
 (C/\varepsilon)^{O(d)}
 (m+n\log(2+n))\big(1+\log(2+dU)\big).
 \tag{2}
$$
Persistent simple-path pointers take an additional logarithmic factor on the vertex part if one counts individual persistent records instead of walk nodes. All words have bit length polynomial in the input coefficient width, $\log(2+n)$, $d\log(2/\varepsilon)$ and the common-unit price width. Section 8 separates the bit and output conventions. In particular the scale count here is linear in the common integer price bit width, outside the dimension exponent. A bound polylogarithmic in the bit width itself is not asserted. For polynomially bounded integer prices the graph work is near-linear with the uniform dimension factor.

The proof starts with the forward half of the adjacent-multiplier method in [EXACT-PRICE.md](logbgt-63-nearlinear-exact-price-dec25.md). It replaces all target-specific reversed searches by **one extra forward search per pair of adjacent scales**. The new graph records which transition of the coarser forward table was used, so that the signed price of a suffix has bounded total variation on a comparator. Clipping the initial credit lets all stopping points seed this same graph. Only two auxiliary nonnegative coordinates and one scalar direction for their difference need finer precision.

## 2. Forward table and tracking facts

Discard arcs exceeding one in any normalized resource. Round each remaining resource down on a mesh $1/\lceil8n/\varepsilon\rceil$. In Sections 2–7 all resource vectors use these rounded values. We can replace $\varepsilon$ by a smaller dyadic within a factor two. We recall the constants and the needed estimates from the monotone signed-bin method, including the transition property used here.

Put
$$
 \alpha=\varepsilon/8,\quad a=1/\alpha,\quad
 \eta=1/256,\quad \kappa=\eta/1024,\quad
 \Delta(l)=2^{\lfloor\log_2(\kappa/(a+l)^2)\rfloor},
 \qquad A=2^{16}/\varepsilon.
$$
A label is a pair $(b,\lambda)$ with
$$
 \lambda_i\in\eta\mathbb Z_{\ge0},\qquad
 \prod_i(1+\lambda_i/\eta)\le A^d,\qquad
 b_i\in[0,2]\cap\Delta(\lambda_i)\mathbb Z .
 \tag{3}
$$
It stores an actual walk with resources $X$, price $p_X$, and residual $r=X-b$ satisfying $|r_i|\le\Delta(\lambda_i)$. For a multiplier $\beta\ge0$ the receiving key is $\lambda\cdot X+\beta p_X$. Order labels by increasing $\sum_i b_i$, breaking ties by decreasing $\sum_i\lambda_i$ and then deterministically. Initialize the zero label at the source. At each label run a multisource Dijkstra scan with the offers coming from earlier labels. Each settled walk extends along every outgoing arc to every compatible current or later label. Ties at the initial label favor the empty walk. A same-label key increments by a nonnegative number. Therefore every compatible extension from a settled walk to a current or later label has a stored representative with receiving key no larger than the extension's key. This holds also if the receiving vertex was already settled at that label.

To track a comparator, let $S_j,P_j$ be its prefix resources and price, and write $e_j=b_j-S_j$, $G_j=P_j-p_{X_j}$. Start with all errors zero. Use the convex function
$$
 f_a(x)=-\log(1-a x_+)-a x_+,\qquad
 g_a(x)=f_a'(x)=\frac{1}{1/a-x_+}-a
 \qquad(x<1/a).
$$
For the next arc of resource $c$, in an ordinary coordinate with old direction $l$ and $y=X+c$, decrease $l$ by $\eta$ if $l>0$ and $g_a(e)\le l-\eta$. Otherwise increase by $\eta$ if $g_a(e)\ge l+\eta$ and $y>b$. Otherwise leave it unchanged. Round $\max(b,y)$ upward on the new mesh to obtain $b'$. Nested meshes give compatibility even if the mesh coarsens while $y\le b$. Increasing a direction forces a strict center increase, so the label is current or later.

For completeness, the following estimates are used both here and in the extra scan. If $|g_a(e)-l|\le5\eta/4$ and $e<\alpha$, then
$$
 |e'-e|\le\Delta(l)+\Delta(l')\le 3\kappa/(a+l)^2 .
$$
The distance to the barrier along the update is at least $1/[4(a+l)]$, so the gradient changes by at most $48\kappa\le\eta/4$. On an actual direction change the pre-step gradient is within $\eta/4$ of the new direction. If an attempted increase is blocked by $y\le b$, the center is unchanged and $e'\le e$. These facts preserve the gradient error $5\eta/4$. Also $b_i$ is nondecreasing and $b_i<1+\alpha$ on a strict comparator, hence
$$
 V_i:=\sum_j|e_{j,i}-e_{j-1,i}|<3,\qquad
 \sum_j\Delta(\lambda_{j-1,i})|\lambda_{j,i}-\lambda_{j-1,i}|
 \le 8\kappa V_i .
 \tag{4}
$$
For the latter estimate, between two pre-step positions of consecutive updates the gradient moves by at least $3\eta/4$ while the direction $l$ is held. The endpoint bounds and monotonicity bound its Lipschitz constant on the intervening interval of discrepancy values by $4(a+l)^2$. Thus the interval consumes variation at least $3\eta/[16(a+l)^2]$, which pays for $\eta\Delta(l)$. Use the initial position for the first update. The charged step intervals are disjoint.

Let $\sigma_j$ be the nonnegative difference between the offered key and the receiving stored key for the tracked transition. For $F(e)=\sum_i f_a(e_i)$ the local identity is
$$
 \lambda_j\cdot(e_j-e_{j-1})+\sigma_j
 =\lambda_j\cdot(r_{j-1}-r_j)+\beta(G_j-G_{j-1}).
$$
By convexity, the gradient error bound, summation by parts and (4),
$$
 F(e_J)+\sum_{j\le J}\sigma_j
 \le \beta G_J+d(15\eta/4+25\kappa)
 \le\beta G_J+d/32 .
 \tag{5}
$$
In particular the total slack is controlled, not merely the final resource deviation. Stop tracking immediately after the first vertex where $\beta G_J>d$, including that vertex in the tracked portion. Before a stop, (5) gives $F(e)\le33d/32$. Since $l'\le g_a(e)+3\eta$ and
$$
 \log(1+g_a(e)/a)= f_a(e)+ae_+ ,
$$
the next direction satisfies the product cutoff (3) before taking the transition. Specifically $1+l'/\eta\le(4+a/\eta)(1+g_a(e)/a)$, and the product is bounded by $(4+a/\eta)^d\exp((33/32+1)d)$. The induction gives for every tracked vertex, including a stop,
$$
 X_{J,i}\le S_{J,i}+\alpha+\kappa/a^2 .
 \tag{6}
$$
The tracking instructions, gradients, and stopping rule are used only in the proof.

## 3. The coarser forward table as a transition graph

Run the forward tables at positive dyadic multipliers starting at $1/(2U)<\beta_0\le1/U$ and doubling to the first multiplier at least $d$. Include all forward representatives in the final menu after screening. Fix an adjacent pair with coarser multiplier $\beta$ and finer multiplier $2\beta$.

Make a vertex $u$ for each stored representative of the **coarser** table. Write $v(u)$ for its original vertex. Add an edge $u\to v$ for every original arc $e:v(u)\to v(v)$ whose extension from $u$ is compatible with the label at $v$, where that label is current or later in the table order. The stored walk at $v$ need not be the extension, and the edge is included even when $v$ was already settled at that label. This is exactly the transition relation from Section 2. Each edge carries the original rounded resource vector $c_e$.

Define
$$
 \phi(u)=\beta p_{X_u}+\lambda_u\cdot r_u,\qquad
 \theta_{uv}=\beta p_e+\phi(u)-\phi(v).
 \tag{7}
$$
Although $\theta$ is signed, $\theta_{uv}+\phi(v)-\phi(u)=\beta p_e\ge0$. At any fixed endpoint vertex of this graph, a comparison of total signed charges is therefore a comparison of actual prices after restoring the potential.

Here is the main variation bound. Suppose the coarser tracking of a comparator has no stop. Its entire tracking sequence is a walk in this graph. On each step, the slack identity gives
$$
 \theta_{j-1,j}
  =\sigma_j+\lambda_j\cdot(e_j-e_{j-1})
            +(\lambda_{j-1}-\lambda_j)\cdot r_{j-1}.
 \tag{8}
$$
Indeed $X_{j-1}+c-X_j=r_{j-1}-r_j-(e_j-e_{j-1})$. By (4)–(5), $\sum\sigma_j\le33d/32$ and $|\lambda_i|\le A^d$. Consequently
$$
 \sum_j|\theta_{j-1,j}|
 \le 33d/32+3d A^d+24\kappa d .
 \tag{9}
$$
Every suffix has the same bound. In particular it is independent of the number of hops and of the bit length of the prices. The residual term in the potential in (7) is important. Without it, the changes of the individual representative residuals need not have bounded total variation.

## 4. All possible stops seed one search

Add a new source $o$ with $\phi(o)=0$. For every finer representative $W$ and every coarser vertex $u$ at its original endpoint, add a seed arc $o\to u$ carrying the rounded resource vector of $W$, with charge
$$
 \theta_{ou}=\max\{-2d,\  \beta p_W-\phi(u)\}.
 \tag{10}
$$
Thus $\theta_{ou}+\phi(u)\ge\beta p_W\ge0$. The seed represents the actual original walk $W$, and a subsequent edge in the graph appends just its original arc. It does **not** replace the actual walk by the one stored at that coarser vertex. For any resulting walk $Z$ to $u$ with total signed charge $\Theta$,
$$
 \beta p_Z\le \Theta+\phi(u).
 \tag{11}
$$

Choose a power of two $R$ between $16d A^d$ and $32d A^d$. Discard arcs of absolute charge greater than $R$ or any ordinary resource greater than two. We next identify the comparator walk that will survive.

Fix any original strict comparator $Q$ to any vertex $t$. The first multiplier has no stop since the nonnegative price of every prefix is less than $U$. If all multipliers have no stop, (5) at the final forward table gives price loss at most $1/32$ in integer units. Hence this table already supplies (1) after restoring resources.

Otherwise take the **first** multiplier $2\beta$ at which tracking stops and let $j$ be its stopping index. Write $W$ for its stopping walk and $u_j$ for the corresponding coarser vertex. If $P_j$ denotes the original comparator prefix price, then
$$
 \beta (P_j-p_W)>d/2,\qquad
 \beta(P_j-p_{X_{u_j}})\le d,\qquad
 |\lambda_{u_j}\cdot r_{u_j}|\le d\kappa .
$$
In particular $\beta P_j-\phi(u_j)\le(1+\kappa)d$. Also $\beta P_j-\phi(u_j)\ge-d/32-d\kappa$ by (5). The charge of the seed in (10) is in $[-2d,2d]$. In both clipping cases,
$$
 \theta_{ou_j}\le\beta P_j-\phi(u_j)-d/2 .
 \tag{12}
$$
For the unclipped case use the strict saving. For clipping use the lower bound on $\beta P_j-\phi(u_j)$. Thus clipping a very large saving does not destroy the margin needed below.

Follow this seed with the remainder of the **coarser tracking sequence** of $Q$, ending at its coarser vertex $u_t$. The coarser run had no stop. By (9), (10) and (6), the resulting graph walk $Z^*$ has
$$
 \begin{aligned}
 \sum_{e\in Z^*}|\theta_e|&\le R,\\
 c_i(Z^*)&\le c_i(Q)+\alpha+\kappa/a^2,\\
 \Theta(Z^*)+\phi(u_t)&\le\beta p(Q)-d/2 .
 \end{aligned}
 \tag{13}
$$
The last line follows by telescoping (7) with (12). The seed and suffix are both retained. The signed approximation in the next section only needs an absolute loss smaller than $d/2$.

## 5. An all-vertices signed additive estimate

We give a reusable lemma for the extra scan. In a directed graph with a source $o$, let $c$ consist of $d$ nonnegative resources and let $\theta$ be one signed arc charge with supplied potential $\phi$ such that
$$
 \theta_{uv}+\phi(v)-\phi(u)\ge0 .
$$
Let $R\ge1$ bound the total absolute charge of the comparator walks of interest. Use ordinary resource units divided by two, so their comparators have each ordinary total at most one. Keep $\theta$ in its original units. There is a deterministic shared search with
$$
 (C/\varepsilon)^{O(d)} R^{O(1)}
$$
labels per vertex and at most the same type of overhead on ordinary near-linear graph work. For every comparator ending at any specific vertex $v$, the representative at $v$ supplied by the proof has ordinary resource totals at most the comparator totals plus $\alpha+\kappa/a^2$ in the divided units and has signed charge at most the comparator's plus $1/8$. The exponent on $R$ is absolute, independent of $d$.

### 5.1. Auxiliary coordinates

Split the signed increment into the nonnegative coordinates $c^+=\max(\theta,0)$ and $c^-=\max(-\theta,0)$. In addition to the ordinary labels (3) use two nondecreasing centers $b^+,b^-$ on the **same fixed mesh** $\gamma$ in $[0,R+1]$. Their representative residuals are required to have absolute value at most $\gamma$. Use three auxiliary nonnegative directions $l_+,l_-,l_s$, each on a mesh $\zeta$, and a nonnegative integer counter $k$. Use the following explicit bounds, rounding the mesh down to a power of two where indicated:
$$
 L=2^{8d+16},\quad
 \zeta=1/(2^{12}(R+1)),\quad
 \gamma=2^{\left\lfloor\log_2(\zeta/(2^{12}L^2))\right\rfloor},
 \quad
 0\le l_\bullet\le L,\quad
 0\le k\le\left\lceil 40 L^2(R+1)/\zeta\right\rceil .
 \tag{14}
$$
For the applications $R$ is dyadic. The receiving key on an actual walk with ordinary vector $X$ and split totals $X^+,X^-$ is
$$
 \lambda\cdot X+l_+X^+ + l_-X^-+l_s(X^+-X^-).
 \tag{15}
$$
For a fixed label, add $l_s\phi(v)$ to this key at vertex $v$ when running Dijkstra. This does not affect comparisons at a vertex, and the increments are now nonnegative. Initial offsets for a multisource scan can have either sign.

Order labels first by increasing counter, then by the sum of all ordinary and auxiliary centers, then by decreasing sum of the ordinary directions. Break remaining ties deterministically. The scan offers every compatible extension to any current or later label, comparing by the receiving key. In particular the old local key inequality still holds. It is unnecessary to recognize a counter event during the scan.

### 5.2. Tracking directions without a signed monotonicity assumption

Use the ordinary rules in Section 2 on the divided resources. For the two extra nonnegative coordinates use
$$
 b^{\pm\prime}=\left\lceil\max(b^\pm,X^\pm+c^\pm)/\gamma\right\rceil\gamma .
$$
This gives compatibility with the fixed mesh. Write $S^\pm$ for the comparator prefix totals, $e_\pm=b^\pm-S^\pm$, $e_s=e_+-e_-$. Define $r_\pm$ as the representative minus its center, and $r_s=r_+-r_-$. A step changes $e_+$ and $e_-$ by at most $2\gamma$ each, and $e_s$ by at most $4\gamma$, by the identity between center error increments and the old and offered residuals.

For each of the three errors use $f_{16}$ and $g_{16}$ from Section 2, with barrier $1/16$. At the pre-step position, if $|g_{16}(e_\bullet)-l_\bullet|\ge\zeta$, change the direction to the closest nonnegative multiple of $\zeta$ to that gradient. Otherwise keep it. Increase the counter by one if **any** of the three auxiliary directions changed. The use of this counter allows either sign of change on the difference coordinate. There is no need to make its center or its direction monotone.

Here are the cutoff details. Let
$$
 \mathcal E=\sum_i f_a(e_i)+f_{16}(e_+)+f_{16}(e_-)+f_{16}(e_s).
$$
Assume $\mathcal E\le d$ just before a step. Then for each auxiliary error the reciprocal distance to its barrier on the positive side is at most $16\exp(d+1)$ by the logarithm identity of Section 2. With (14) the entire segment of length $4\gamma$ remains below the barrier, and there the derivative of the gradient is bounded by $L^2$. Thus the gradient changes by at most $\zeta/4$, and the new direction is inside its cutoff. Its post-step error from the gradient is at most $5\zeta/4$. The same facts imply $b^\pm\le R+1/16$, since comparator totals are at most $R$. Ordinary labels are inside (3) by the same calculation as before since their potential is at most $d$.

Each of the two nonnegative auxiliary errors has total variation at most $2R+1$, and the difference error has variation at most $4R+2$. Indeed both centers and both comparator totals are nondecreasing. A direction reset needs gradient variation at least $\zeta/2$ since its previous reset, or since the origin. Using the Lipschitz bound on the gradient gives the counter cutoff of (14), namely
$$
 k_{\max}=\left\lceil 40 L^2 (R+1)/\zeta\right\rceil .
 \tag{16}
$$
The total variation of all three gradients is at most $L^2(8R+4)$. The charged pre-step intervals are disjoint for each individual direction. This gives the claimed counter bound. In particular the counter is polynomial in $L,R$ and is independent of the number of edges in the comparator. When no counter increase is needed the auxiliary directions are identical, so the ordinary label order and the nondecreasing auxiliary centers ensure a current or later label.

### 5.3. Closing the potential bound

For all three auxiliary quantities use the identity between the change of error and the change of actual total minus the comparator increment, adjusted by the residuals. The signed identity is simply the positive identity minus the negative one. Since (15) is minimized at the receiving vertex, summing the key inequality and using convexity gives
$$
 \mathcal E_J\le \frac{d}{32}
  +\frac{5\zeta}{4}\sum_{\bullet\in\{+,-,s\}} V_\bullet
  +\sum_{\bullet}\sum_{j\le J}|l_{\bullet,j}-l_{\bullet,j-1}|
                       |r_{\bullet,j-1}|
  +\sum_\bullet l_{\bullet,J}|r_{\bullet,J}|.
 \tag{17}
$$
The first term is the same ordinary gradient and summation-by-parts error as in (5). There is no price term on the right. In this scan the signed price has its own direction on the left.

The auxiliary variation sum is at most $8R+4$. Each individual reset changes the direction by at most $2\zeta$ by the pre-step gradient bound and nearest rounding. There are at most three changes per counter event. Since $|r_\pm|\le\gamma$ and $|r_s|\le2\gamma$, the last two terms of (17) together are at most
$$
 12\gamma\zeta k_{\max}+4L\gamma <1/32
$$
by (14)–(16). The auxiliary gradient error is also less than $1/32$. We obtain $\mathcal E_J<d$, closing the induction from the empty initial state. Bounds on gradients, variations and counters were used only up to the current step, with the pre-step potential bound, so the argument also validates the label choices at the cutoff.

The ordinary output errors are at most $\alpha+\kappa/a^2$ as in (6). The signed output error is
$$
 (X^+-X^-)-(S^+-S^-)=e_s+r_s\le1/16+2\gamma<1/8 .
$$
This proves the signed additive lemma. Each extra direction, center and counter has only $\operatorname{poly}(L,R)$ choices. Since there are a constant number of them, this gives precisely $(C/\varepsilon)^{O(d)}R^{O(1)}$ labels. Keeping this overhead outside the power of $d$ is the reason for separating the auxiliary directions from the ordinary product cutoff.

## 6. Applying the signed scan simultaneously

On each shared graph of Sections 3–4 run Section 5 once, from $o$, with the ordinary resource vectors divided by two. For every original comparator $Q$ whose first stop is at the finer scale of this pair, the graph walk $Z^*$ in (13) is a valid comparator for this scan. In particular its divided ordinary coordinates are at most one. The signed guarantee supplies an actual graph walk to its **same** final coarser vertex $u_t$ with
$$
 \beta p_Z \le \Theta(Z)+\phi(u_t)
 \le\Theta(Z^*)+1/8+\phi(u_t)
 \le\beta p(Q)-d/2+1/8 <\beta p(Q).
$$
Here prices are always the original prices in reweighted integer units. Its rounded ordinary totals before division are at most
$$
 c_i(Q)+3(\alpha+\kappa/a^2).
$$
The no-stop case is already covered by the final forward table. Store the actual candidate walks for each original vertex, optionally excluding those above $1+3(\alpha+\kappa/a^2)$ in a rounded coordinate. The proof holds for every comparator independently on the very same computed data. There is neither a target-dependent choice of graph nor a target-dependent scan.

Cycle erasure in the original graph only decreases nonnegative resources and cannot increase the price. Restoring rounded resources on a simple path costs at most $\varepsilon/8$ per coordinate. Hence
$$
 3(\alpha+\kappa/a^2)+\varepsilon/8<\varepsilon .
$$
This proves (1). Adding back the endpoint-dependent price potential preserves comparisons of paths with the same endpoints.

## 7. Pointers and output conventions

During a forward scan, store one immutable walk node for each settled representative with its predecessor and last original edge. During the additional scan a seed pointer links to the corresponding finer walk node, and a regular extension appends its original edge to the previously stored graph walk. A different representative at a coarser vertex is used only for determining the edge and its charge. In particular no new copy of a long seed is needed.

For immediate simple-path access, maintain in parallel the loop-erased pointer of each walk. A simple pointer has its predecessor, last edge, resource and price totals, and a persistent dictionary of the vertices of that simple path, mapping each to its own prefix node. When the next edge ends at a new vertex, append it with a persistent insertion. If it ends at a previously visited vertex, return the prefix node recorded for that vertex. The dictionary associated to that prefix is already the correct shortened dictionary. Induction gives a simple path with no larger rounded costs and no larger price. The scan keys continue to use the original walk totals; loop erasure is an output operation only. A persistent segment tree gives $O(\log(2+n))$ time and additional records per extension and no overhead proportional to the full length of a seed. Exact original resource sums need not be stored for unrelated denominators: the rounded sums on the simple pointers and the uniform $\varepsilon/8$ restoration margin suffice for screening.

For just the best augmented answer at each vertex keep its minimum price and one final simple pointer. For a simultaneous additive menu, retain all final pointers with their rounded simple totals and prices. A query at cap $a'\in[0,1]^d$ can scan the local list for the cheapest pointer with rounded totals at most $a'+3(\alpha+\kappa/a^2)\mathbf1$. It covers every strict comparator at $a'$ and the returned actual path costs at most $a'+\varepsilon\mathbf1$. Alternatively precompute a grid of answers using a mesh at most $\varepsilon/4$ and upward rounding of the cap. The slack in the displayed inequality at the end of Section 6 absorbs this mesh. The grid contributes another $(C/\varepsilon)^{O(d)}$ factor. A single implicit pointer can be unpacked in time proportional to its simple path length plus one. Explicitly listing all requested paths adds their total output length, which can be quadratic even on a directed chain.

## 8. Work and precision

Let $B=(C/\varepsilon)^{O(d)}$ bound the ordinary labels. Indeed the direction count follows from $\prod_i(1+\lambda_i/\eta)\le A^d$ by weighting each integer tuple by the inverse square of that product. For a fixed direction, the number of centers is at most $\prod_i(1+4(a+\lambda_i)^2/\kappa)$, also of this form. Enumerate tuples recursively under the product cutoff. Computing dyadic meshes needs only integer comparisons.

The transition graph has at most $nB+1$ vertices and at most $(m+n)B^2$ edges including seeds. It can also be generated implicitly. Since $R\le32d A^d$, the signed scan has at most $(C/\varepsilon)^{O(d)}$ labels. At a fixed label use an ordinary priority queue with nonnegative reweighted increments. Scanning a settled edge against all compatible receiving labels, even by trying all labels, raises this parameter bound only to a constant power. Fibonacci heaps give the vertex-logarithmic form of (2), or one may include a logarithmic factor on the edge term with binary heaps. For the vertex term $\log(nB+2)=O(\log(n+2)+d\log(2/\varepsilon))$. Including the persistent output step preserves (2) as an operation bound. Processing adjacent pairs sequentially needs only two forward tables and one shared scan at a time, aside from output pointers.

If $L_p$ is the bit length of the nonnegative common-unit integer price bound $U$, the number of scales is $O(1+L_p+\log(2+d))$. Ordinary rounded resources have a common denominator of $O(\log(n/\varepsilon))$ bits. The potential in (7), the clipped charges and the meshes in the extra scan have common denominators with bit length $O(L_p+\log(2+n)+d\log(2/\varepsilon))$ up to absolute constants. A walk length is bounded by the number of settled states plus the length of one seed. The bit growth from summation is only logarithmic in that bound. Therefore all search arithmetic uses words of $O(L_p+\log(2+n)+d\log(2/\varepsilon))$ bits up to constant factors. Standard exact arithmetic adds its word-operation bit cost to (2); reading and rounding input coefficients must also be charged.

For a supplied feasible potential, reweight first. For dyadic prices common scaling adds the maximum fractional precision. For general unrelated rational denominators the bound is in terms of the bit length **after common scaling**, which may be much larger than the largest individual denominator length. The theorem by itself does not give a polylogarithmic number of operations as a function of an arbitrarily large common price bit width. It removes the graph-exponent overhead and keeps all price-width dependence outside the dimension exponent.
