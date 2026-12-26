# Exact output-optimal sparse Gibbs sampling at bounded treewidth

## Theorem

Let a static n-vertex graph of fixed treewidth t be supplied with a width-t decomposition of O(n) bags. Let every vertex label lie in a fixed alphabet of size s with default label 0, and assign arbitrary nonnegative rational unary and pairwise edge potentials, each fitting O(1) words. Assume partition function positive. The sparse output is the list of vertices of nonzero label and their labels; let K denote its random size.

There is deterministic \(s^{O(t)}n\log n\) preprocessing/storage, and expected \(s^{O(t)}(1+\mathbb E K)\) operations per **exact independent sample**. For fixed treewidth and fixed alphabet this is optimal output sensitivity, even with arbitrary rational factors and configurations with very few nondefault vertices. Worst-case temporary space within the same bound. No low-temperature/high-temperature or correlation-decay hypothesis. The graph and potentials remain fixed during repeated queries. Inputs rational word-count constant; all large exact arithmetic handled on rare branches. For clarity the stated asymptotics are for fixed s,t; exponential factors in s,t can be tracked for growing parameters, but precision and word-index qualifications require care.

Main idea: unlike usual balanced decomposition DP sampling that follows every positive descendant at a cost O(K log n), **compress unary paths when the current bag introduces only defaults and has exactly one positive child**. For each positive boundary state, precompute the distribution of its next non-unary terminal (first locally emitting or genuinely branching bag). Since decomposition height O(log n), storing all these endpoint distributions over all start states takes only \(s^{O(t)}n\log n\) total. Each terminal call either emits a new nonzero label or creates two positive child calls; therefore at most \(2K-1\) terminal calls. Exact numeric construction uses certified lower masses, alias sampling and rare exact residual reconstruction.

Standard treewidth factorization and bounded-depth decomposition are prior. We use the balanced binary decomposition theorem of Bodlaender–Hagerup: width-t decomposition with O(n) bags can be converted in O(tn) time to rooted binary decomposition of width ≤3t+2 and logarithmic depth (see Lemma 3.6 quoted in Bodlaender, Groenland, Jacob, DMTCS, https://dmtcs.episciences.org/volumes-full/916/916.pdf, and ESA2025 *Courcelle's Theorem for Lipschitz Continuity* https://drops.dagstuhl.de/storage/00lipics/lipics-vol351-esa2025/html/LIPIcs.ESA.2025.11/LIPIcs.ESA.2025.11.html). We do not claim a new decomposition theorem or counting DP. The new aspect is purely output-sensitive exact sampling via unary compression on a static balanced hierarchy.

## 1. Positive-subcomponent DP on a balanced decomposition

Use a rooted binary tree decomposition \(\mathcal T\) of width \(O(t)\), height \(h=O(\log n)\), size O(n). For each bag v, let \(B_v\) be its vertices, \(S_v=B_v\cap B_{\operatorname{parent}(v)}\) its separator (empty at root), and \(J_v=B_v\setminus S_v\) its newly introduced vertices. By connectivity of bags containing a given vertex, each graph vertex has exactly one highest bag, hence belongs to exactly one \(J_v\). Its unary factor is assigned to that bag. Each graph edge factor is assigned to the highest bag containing both endpoints: their two connected bag-occurrence subtrees have connected nonempty intersection, so this is well-defined. Both assignments computed in \(s^{O(t)}n\) time by scanning bag vertex/edge pairs and local parent bags (or with a dictionary for input edges).

Scale each input rational factor by common integer denominator of its constant many entries, making entries O(1)-word nonnegative integers (fixed alphabet), without changing probabilities. Let \(F_v(x)\) be product of factors assigned to bag v, for a label assignment x to \(B_v\). Number of factors assigned per bag ≤O(t²), all nonnegative.

For each v and separator label state \(\sigma:S_v\to[s]\), define
\[
 Z_v(\sigma,b)=\sum \text{product of factors assigned in the bag-subtree at v},
\]
over assignments of all vertices whose introduction belongs to that subtree, consistent with separator labels \(\sigma\), where flag \(b\in\{0,1\}\) specifies whether any such introduced vertex is nondefault. All factors in the subtree use only these introduced vertices and separator vertices, by running intersection. Thus given bag labels, child subtrees' assignments independent.

For a bag state \(\sigma\), choose labels x for \(J_v\), forming full bag labels y. Each child c has separator state \(\sigma_c=y|_{S_c}\). Enumerate each child's flag \(b_c\). Then one summand in \(Z_v(\sigma,b)\) is
\[
 F_v(y)\prod_{c\text{ child of }v}Z_c(\sigma_c,b_c),\qquad
 b=[x\text{ contains any nonzero}]\vee\bigvee_c b_c.
\]
Sum all compatible terms. Binary decomposition has at most two children. It is a nonnegative DP of \(s^{O(t)}\) terms/states per bag. Every global assignment identifies exactly one term recursively; label assignment at unique introduction is output once. Leaf empty introductions possible. A state of exact partition mass zero is simply infeasible.

Directed relative mantissa/exponent intervals compute all such DP entries in \(s^{O(t)}n\) operations to relative enclosure \(1\pm\eta\) for arbitrarily small fixed polynomial \(\eta=n^{-C}\). This is as in 06-DYNAMIC-FOREST-TOP-TREES.md: all operations positive; local factors integer O(1) words; mantissas \(O(\log n)\) bits with fixed precision multiplier, exponents O(1) words; each term accumulates at most polynomial n local rounding factors. Exact zeros detected. Ratios of positive nonnegative state sums with true result in [0,1] then have polynomially small **absolute** error independent of denominator size. No use of exact real transcendental instructions.

## 2. Unary continuation and terminal state

We only need to sample subcomponents known to have flag1. At a positive state (v,σ), a compatible term for \(Z_v(\sigma,1)\) is a **unary continuation** if:
- every label introduced in \(J_v\) is 0;
- exactly one child c has flag1 (any other child flag0).
Such a term's full bag assignment is uniquely determined by σ and introduced defaults, so for each child c there is at most one unary term. The child separator state \(\sigma_c\) is consequently uniquely determined as well. Let its unnormalized integer mass be \(Z_c(\sigma_c,1)\,W_{v,c}^{\sigma}\), where
\[
 W_{v,c}^{\sigma}=F_v(y^0)\prod_{a\ne c}Z_a(\sigma_a,0)
\]
and \(y^0\) extends σ with all newly introduced defaults. A zero mass means no transition.

All other terms are **terminal terms**: either at least one nondefault introduced label, or two children positive (or both). Let their summed integer mass be \(L_v^\sigma\ge0\). Hence
\[
 Z_v(\sigma,1)=L_v^\sigma+\sum_{c} W_{v,c}^{\sigma} Z_c(\sigma_c,1).
\]
Given positive state, the normalized terminal probability is \(L_v^\sigma/Z_v(\sigma,1)\), and normalized unary transition to child c is the corresponding term divided by the same denominator. Conceptually start at positive state (v,σ), follow unary transitions until first terminal; then sample local terminal term conditionally and recurse on its positive children. All skipped bags introduce only zeros and have no other positive child; no output is lost. A full path can't continue beyond finite leaves (a positive leaf has terminal mass positive). These are ordinary conditional probabilities under the original model.

There is no need to divide by a zero-assignment partition function or assume it positive. The decomposition into terminal and unary terms is a direct sum of nonnegative terms, so also valid for arbitrary hard constraints. Cases where terminal mass zero or one child's zero assignment impossible are handled naturally.

## 3. Precompute first-terminal distributions

For each possible start positive state (v,σ), perform a descendant walk of the decomposition tree following every possible unary continuation (as branches of the *distribution*, not simultaneously in one sample). For a descendant u reached by this walk, its separator state \(\sigma_u\) is deterministic given start σ and unique tree path. There is at most one visited state per descendant, because all intervening newly introduced labels are default and child path unique. Maintain the product of unary transition probabilities along path. Multiply it by terminal probability at u to obtain first terminal endpoint probability
\[
P_{v,\sigma}(u,\sigma_u)=\frac{L_u^{\sigma_u}}{Z_v(\sigma,1)}
             \prod_{(a,c)\text{ on path}} W_{a,c}^{\sigma_a}.
\]
This exact identity telescopes the intermediate \(Z_c(\sigma_c,1)\) denominators. The terminal event probabilities sum to 1 because at each step terminal vs unary transitions exhaust probabilities and every path finite. Coin choices for child flag zero have already been integrated into W, not generated separately. Ignore impossible states and zero-probability endpoints.

There are \(s^{O(t)}\) starting separator states per bag. For each one, this walk visits at most the number of descendant bags. Over all starts, the sum of subtree sizes is O(nh)=O(n log n), since each bag has O(log n) ancestors. Therefore all lists of possible endpoints and approximate probability masses can be built in \(s^{O(t)}n\log n\) time/storage. During each walk multiply certified relative interval bounds on unary and terminal ratios, keeping polynomial precision; O(log n) products per path error is absorbed by fixed extra guard bits. Each computed lower mass is rounded down to common dyadic denominator \(B=n^{O(1)}\) (power of two); store integer \(m_u\). Total missing mass in an endpoint list \(\delta'=1-\sum m_u/B\) at most \(O(n\eta+n/B)\). Build ordinary exact integer alias table over endpoint masses plus one dummy of mass \(B-\sum m_u\), in time linear in list size. Ordinary first-terminal query is O(1) word operations with exact finite-rational sampling.

### Exact rare residual endpoint probability

When dummy selected, sample exact residual instead of restarting or trusting numerical precision. Formula above expresses actual endpoint probability as a nonnegative integer mass \(M_u/Z_v(\sigma,1)\) where
\[
 M_u = L_u^{\sigma_u}\prod_{(a,c)\text{ on path}} W_{a,c}^{\sigma_a}.
\]
Every product weight involves local factors on path and child-subtrees with zero flags, together with final terminal-subtree weight, all disjoint assigned factor sets. Therefore numerator/denominator have O(nw) bits, and integer residual weights \(B M_u-m_u Z_v(\sigma,1)\) are nonnegative, summing to \((B-\sum m_u)Z_v(\sigma,1)\). Compute exact needed DP tables on-demand by depth-first positive integer recurrences; fixed \(s,t\), polynomial n word operations, extra \(s^{O(t)}n\) words (along stack already completed tables refer to disjoint subtrees). Compute endpoint mass one at a time by its tree path and exact W subcomponent values. Sample uniform integer below total residual, locate cumulative interval by scanning list. Uses standard big integer rejection and polynomial n operation bound independent of tiny probabilities/exponent of weight values. No huge exact endpoint list stored. Because endpoint list dummy probability \(O(n\eta+n/B)\) and at most O(n) terminal calls per sample, choose precision exponent once sufficiently large that all exact fallback work expected o(1). This preserves precise law while avoiding costly exact preprocessing.

A zero endpoint has lower mass zero, and exact residual weight zero; thus endpoint chosen by either branch always has positive L.

## 4. Terminal processing and output bound

Start at root separator empty and draw full-root flag b from exact conditional ratio \(Z(1)/(Z(0)+Z(1))\), using certified dyadic main/residual Bernoulli as in dynamic sampler. If b=0 return empty sparse configuration. Otherwise invoke first-terminal alias on root positive state.

When endpoint (u,σ_u) selected, sample one of its terminal terms with probability its exact integer mass divided by \(L_u^{\sigma_u}\). There are \(s^{O(t)}\) terms. Use certified dyadic lower-mass categorical draw and rare exact residual, as in 06-DYNAMIC-FOREST-TOP-TREES.md; all denominator ratios well-defined, no cancellation. Output every nonzero newly introduced label at u. For each child with flag1 call the corresponding child's first-terminal sampler independently, and skip flag0 child (all its introduced labels default). For skipped unary chains, all introduced labels fixed zero and sibling subtrees empty by definition, so there is nothing more to do. Conditional state labels carried down uniquely along skipped path; they are not new outputs. The sparse answer exactly reproduces the ordinary conditional DP ancestral sample by compressing its unary portions.

**Terminal call bound.** Every terminal call either emits at least one new nonzero introduced vertex or, if none emitted, has exactly two positive child calls. Each leaf of the compressed call tree must emit something (otherwise it would be nonterminal or infeasible). Thus at most K emitting calls, and at most K−1 non-emitting branch calls, since binary tree branch count ≤ leaf count−1. Therefore at most \(2K-1\) terminal calls pointwise for nonempty output. Root empty case constant work.

Every ordinary terminal call takes \(s^{O(t)}\) operations for local terminal term and actual outputs (at most O(t) introduced labels), O(1) alias first-terminal draw. Total expected \(s^{O(t)}(1+\mathbb EK)\). The whole exact residual expected work o(1) by Section 3, with single reusable polynomial-size buffer. Output list length K≤n and recursion depth at most decomposition height. Thus stated time/space.

The proof extends to hypergraph factors each supported inside a bag (fixed width/arity), by assigning each local factor to highest bag containing its entire support and scaling rationals; preprocessing depends on number of factors. For pairwise graph factors bounded-treewidth graphs have O(tn) edges, as assumed.

## 5. Relation to earlier tree samplers and model limits

For trees, the 04-FOREST-HARD-CORE.md and 05-TREE-GRAPHICAL-MODELS.md gives linear, not n log n, preprocessing. Fully dynamic forests have sparse exact \(O(1+E\min(n,K\log n))\) query and O(log n) update via top trees; the present first-terminal alias tables may be changed globally by a point factor edit, so no cheap update claim here. It is a static result for fixed bounded treewidth and fixed alphabet. It does not rely on the low-activity condition for general graphs. Exact exponent/mantissa wide-float extension and entropy recycling can be added using earlier primitives; the core theorem above is for rational input, word operation count.

The usual treewidth decomposition DP for partition sums and full configuration sampling is classical. The novelty claimed here is compression of positive-subcomponent unary chains by precomputed first-terminal distributions, obtaining optimal sparse output-time independent of depth and total input size after near-linear preprocessing, while retaining mathematically exact word-RAM probabilities. This is not a claim that all prior static samplers for bounded treewidth have been exhaustively searched.
