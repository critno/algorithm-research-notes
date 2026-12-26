# Path-source fault-tolerant reachability and polynomial-flow-value near-mincut sparsity

Private research checkpoint. Unit edge capacities, parallel occurrences allowed. No claim of priority until further screening.

## Sources

* Ahi, Choudhary, Pande, Pushpraj, Saggi, Maximum-Flow and Minimum-Cut Sensitivity Oracles for Directed Graphs, ITCS 2026, DOI 10.4230/LIPIcs.ITCS.2026.5, https://arxiv.org/html/2512.00153v1 . Section 9 seeks polynomial dependence on original maxflow lambda for cut oracle after >2 failures. Their general value oracle uses 2^{O((lambda+f)^4 log(lambda+f))} n log n space and corresponding exponential query. Their Lemma 2.4 bounds unused edges in minimal minimum+1 cuts by 2n; sparse graph for one-fault flow has O(lambda n).
* Baswana--Choudhary--Roditty, Fault-Tolerant Subgraph for Single-Source Reachability: General and Optimal, STOC2016/SICOMP2018, 2^k n edges.
* Lokshtanov--Misra--Saurabh--Zehavi, A Brief Note on Single Source Fault Tolerant Reachability, https://arxiv.org/html/1904.08150 , important-separator proof and (lambda,k)-connectivity FTRS generalization.
* Choudhary--Kumar--Saggi Sept2026, https://arxiv.org/html/2609.01283v1, algebraic general sensitivity oracle with soft-O((fn)^2) space and poly(f) value query; their quadratic size independent lambda is near-optimal for arbitrary lambda, but not linear in n at small lambda.

## Theorem A: path-source FTRS with permanent source path

Given directed H and a distinguished directed path P=(p_1,...,p_a) whose consecutive path edges never fail, for every integer f>=0 there exists subgraph H' containing P, with O(b(b+1)4^b n + a) edges for b=f+1, preserving reachability from EVERY p_i to every vertex v under all <=f failures of edges outside P. Computable in polynomial time for fixed f (explicit important separator enumeration and iterative pruning). More generally the permitted source sets can be any nested family, each having same path interpretation if used for single positions. Key is nested sources, not special graph topology.

### Cut argument

Treat path edges as undeletable: give each capacity b+1 or replace by b+1 parallel copies for separator computation (do not retain copies in final graph). All other edges unit. Separators size/capacity <=b never use permanent arcs. Standard important directed edge separator bound: <=4^b important (S,T) separators of size <=b, and every such cut is dominated by one of no greater size with superset reachable region (Lokshtanov et al. Lemma 2; Marx). Only minimal separators needed.

Fix sink vertex v, nonempty suffix source sets S_i={p_i,...,p_a}, nested; starting p_i reaches every S_i vertex via permanent path even after failures, so same reachability. If S_i contains v, v trivially reachable, no incoming edge essential; ignore those source sets. Minimum S_i-v cut value l_i monotone as source sets expand. Values exceeding b irrelevant. For each integer level l=0..b that occurs, choose largest suffix S* with mincut exactly l; choose minimum cut reachable region R* excluding v (from S* after its cut).

Claim: for any source suffix S subset S* with SAME mincut l, any S-v separator X of size<=b and reachable region R_X (not necessarily minimal cut; outgoing cut of its reached region <=|X|), there exists important S*-v separator Y size<=|X| with R_Y containing R_X.

Proof: R*=reach from S*, R_X reach from S in cut graph. Their union U contains S*, excludes v and is internally reachable from S*: every vertex of each region reached by a path staying in that region, source paths start in nested sources. Intersection contains S (since S subset S*). Directed outgoing cut capacity submodularity gives
 cap(delta+(U)) + cap(delta+(R_X intersect R*)) <= cap(delta+(R_X))+l <= |X|+l.
Intersection separates S from v, so its outgoing cap>=l. Thus U outgoing cap<=|X|, no permanent arc, its reached region exactly U. Important separator domination for S*,v yields Y. QED.

For every sink v, take union of all important S*-v separators size<=b across <=b+1 chosen suffixes. Contains at most b(b+1)4^b edges. If an incoming nonpermanent edge e=(u,v) is outside this union, it can be removed preserving all required reachability. Indeed otherwise some source p_i and failure set F size<=f witnesses loss of some target w. A surviving path using e must reach v; if v still reachable without e then replace prefix and reach w, contradiction. Thus v unreachable from S_i in H-(F union {e}), u reachable there (simple path prefix avoiding e), v reachable in H-F. Cut X=F union {e}, size<=b, reachable R_X contains u. Its mincut level <=b and source suffix has one of chosen representatives. By claim Y important for representative S* dominates R_X, so Y outgoing contains e (u inside, v outside), contradiction.

In current graph iteratively delete such nonpermanent incoming edge (recompute representatives/important separators after removal) until every vertex has <=b(b+1)4^b nonpermanent indegree. Each deletion preserves all property, composition valid. Retain permanent P. O_f(n) size; construction polynomial fixed f (can enumerate brute force subsets <=b and reachability, or standard important separators algorithm). This is an extension of Lokshtanov et al. single-source pruning using nested source sets and same-mincut-level union domination. It does NOT allow failures on P (indeed complete P->independent-target bipartite edges need quadratic if any P backbone edge can fail and all sources queried).

## Theorem B: edge sparsity of minimal near-mincuts for fixed excess

G unit-capacity directed, source s sink t, original maxflow lambda. For every fixed nonnegative slack k, union of all edges lying in inclusion-minimal s-t cuts of size <=lambda+k has size
 O(lambda n + Sum_{q=0}^k binom(lambda,q) (lambda-q+1) · K_{2k-1} n)
 = O_k((lambda+1)^{k+1} n),
where K_f=O((f+1)(f+2)4^{f+1}) from Theorem A (for k=0 simply lambda n). Can compute a containing set of this size in polynomial time for fixed k, without enumerating all minimal cuts. This is polynomial in lambda for fixed excess k, not jointly polynomial/exponential improvements in k. The result covers ALL minimal cuts of bounded excess; containing set may include irrelevant edges.

### Build certificates over canceled subsets

Choose integral maxflow f0 without circulation cycles, decomposed into lambda simple edge-disjoint s-t paths P_1..P_lambda (unit capacities). At most lambda(n-1) used arcs. For each subset B of <=k paths, cancel those paths from f0 to get feasible subflow g_B value lambda-|B|. Residual R_g has one residual occurrence per original edge: original forward if g(e)=0; reversed if g(e)=1. Parallel occurrences retain edge ID/direction; residual arcs may coincide in endpoint coordinates but must distinguish occurrences. Remaining flow paths occur reversed in R_g, as directed source paths (t to s).

For each such reversed path separately apply Theorem A in R_g treating that path's backbone arcs permanent, with failure budget 2k-1. Also construct ordinary single-source s FTRS with same budget (if no remaining paths, still exists). Include in containing set all original edges used by f0, plus ORIGINAL edges corresponding to FORWARD residual arcs in all certificates (including arcs of canceled paths if forward). No need include reversed residual arcs beyond f0-used since those already represented. Total size as claimed.

### Why every near-minimal cut edge covered

Let C=delta_G^+(S) be inclusion-minimal s-t cut of size lambda+i, 0<=i<=k, s in S,t outside. Standard minimal-cut fact: for each edge e=(u,v) in C there is simple s-to-t path using exactly e of C, hence s->u path wholly in S and v->t path wholly in complement T. For minimal arbitrary edge set C choose S=reachable from s after deleting C; every edge of C leaves S and has such witness (minimality), so partition form valid.

Residual outgoing capacity for any integral subflow g of value l is |C|-l: count unused original S->T edges plus reversed saturated original T->S edges, using net flow across cut. Under f0, let b=#saturated original T->S edges (backcrosses), r=#unused forward original cut edges. Then i=b+r. Let B be those f0 flow paths containing at least one backcross, q=|B|<=b<=i. Cancel them. In g_B, each remaining path crosses S->T exactly ONCE, never T->S, since starts s in S, ends t in T. Thus Z=delta_{R_g}^+(S) contains only FORWARD unused original cut edges, no reversed g arcs, and |Z|=i+q<=2k. Every remaining reversed flow path avoids all edges of Z.

If e used in f0, already included. Otherwise g(e)=0, e in Z. Transform minimality witness's prefix s->u inside S:
- if prefix contains no g-saturated edge, it is already residual forward path, start z=s;
- else choose LAST g-saturated edge of prefix, belonging to some clean remaining flow path P. Its head lies in S. Because P crosses S->T only once and never returns, the initial S segment of P contains that head. Reverse along this clean segment from its last S vertex z (tail of P's unique cut crossing) to head of chosen saturated edge. The rest of original prefix after this edge consists only of g-unused edges, hence forward residual, all inside S. Concatenate to obtain z->u residual walk wholly in S, z on reversed P.
For suffix v->t inside T:
- if no g-saturated edge, already residual path to w=t;
- else take FIRST saturated edge, prefix v->its tail unused forward residual in T; its flow path terminal T segment is clean, reverse from this tail to its first T vertex w (head of unique P cut crossing). Thus v->w residual walk wholly in T.
Concatenate z->u, e, v->w. It uses e as sole edge of Z. May simplify walk, e cannot disappear because starts S ends T. In R_g-(Z\{e}), z reaches w, but deleting e as well leaves no outgoing arc from S, so every such path must use the forward occurrence of e. Failures Z\{e} number <=2k-1 and none touch remaining reversed flow paths. If z=s use s-FTRS; otherwise certificate for reversed P containing z preserves all source-to-vertex reachability under those failures. It must include e occurrence. Hence e original edge in containing set.

This reasoning avoids the false assumption that Z itself is a minimal s-t cut in residual; terminals z,w depend on e and may not be s,t. Canceling bad paths is crucial to make source path permanent relative to Z failures. Generic path-source preserver under failures on own path is false (dense path->targets counterexample).

## Corollary: polynomial-lambda f-fault exact flow preserver

Set k=f (not f-1). Starting H=G, repeatedly remove an edge outside all minimal s-t cuts of size<=lambda+f in current H (or outside containing set from theorem B), until H equals containing edge set (or all remaining relevant). Every removal preserves maxflow after every <=f edge failures. Proof: if removing e changes value in H-F, then e lies in some mincut C' of H-F (size lambda_F<=lambda). Lift C' by F to an s-t cut of H, inclusion-minimalize. Edge e must remain, else C' minus e would too already disconnect H-F with smaller size. Thus e lies in a minimal H cut of size <=lambda+f, contradiction. Failures containing removed e are trivially unchanged. Initial lambda remains, so repeat. At termination O_f((lambda+1)^{f+1} n) edges, polynomial construction fixed f (can use theorem containing sets and repeat at most m removals). Retains exact values after any <=f edge failures; also flow witness computable by standard flow on H-F. Slack f-1 suffices only for listing original cuts that STRICTLY improve under failures, not preserving unchanged lambda under pruning.

## Scope, next target

This gives polynomial-flow-value sparse edge structures where existing ITCS26 oracle uses exponential dependence in lambda, but does not by itself deliver polylog value query (computing maxflow in sparse H takes at least graph scan). Sept2026 algebraic oracle gives quadratic-in-n space and poly(f) query independent lambda; differing regime. The accompanying CANCELED-PATH-FLOW-ORACLE.md gives stronger O_f(n) flow output query and O_f((lambda+1)^f n) space, independently of theorem A. Compact poly(λ,f) log n value query remains an open direction here. No claim of jointly polynomial f, nor unrestricted capacities/weighted mincost.
