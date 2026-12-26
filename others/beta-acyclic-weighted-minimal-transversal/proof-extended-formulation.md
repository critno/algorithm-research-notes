# Decomposable circuits and extended formulations for beta-acyclic minimal transversal polytopes

Research supplement, 26 December 2026. Uses the private-witness canonical decomposition in proof-canonical-decomposition.md and the incremental paired sweep in proof-dsu-sweep.md, both using Capelli's original colexicographic order.

## Theorem

For a beta-acyclic hypergraph of incidence size L (after removing isolated vertices and duplicate edges, and treating empty edges separately), the convex hull of incidence vectors of its inclusion-minimal transversals has an extended formulation with O(L^2 log^2(L+2)) variables and inequalities. The formulation can be constructed in polynomial time, using an O(L^2 log^2(L+2))-size monotone decomposable set-family circuit. In particular this applies to minimal clique transversals and minimal dominating sets of strongly chordal graphs, since their maximal-clique hypergraphs and closed-neighborhood hypergraphs are beta-acyclic.

The extended formulation is a description of the entire minimal-transversal polytope, not just a weighted optimizer. We do not claim an integral description using only the original variables, nor that adding arbitrary side constraints preserves integrality.

## 1. Set-family circuit

Interpret every canonical DP state F(x,e) as the family of all inclusion-minimal transversals of H^x_e using only vertices <=x. The exact positive recurrence from the main note constructs these families:
- Omitting x takes the Cartesian disjoint union product of the families of residual canonical components.
- Selecting x with a designated original private edge g takes the product of the families of its residual canonical components and the singleton family {{x}}.
- Take the union over omission and every private-edge choice g in H^x_e containing x.

Each residual component is canonical by Lemma (B), and has smaller vertex-index maximum than x. Its eligible vertex domain is exactly the vertex set of the residual component, so different components have disjoint domains. Also x is outside all its child domains. Therefore all products are decomposable: within any product, the sets from its factors have disjoint vertices. Every output set is a minimal transversal by the main proof, and every minimal transversal appears because each selected x has at least one original private witness that can be guessed. If several private witnesses produce the same set, the union may be nondeterministic (duplicate derivations); its support remains exactly the desired family.

Use gates for these operations: OR is family union, AND is all possible unions of independent factor sets, singleton leaf v represents {{v}}, constant-one leaf represents {empty}, and constant-zero leaf represents the empty family. Alternatively view this as a monotone formal polynomial circuit with variable z_v for a singleton, addition for OR, multiplication for AND, and zero/one constants. Monomial supports are the member sets; duplicate positive coefficients are irrelevant to optimization/convex hull and no cancellation occurs. Every output monomial is squarefree.

The naive independent recurrence already gives a polynomial-size circuit: at most np states, O(p) witness choices each, at most p component factors in each branch. To achieve the sharper incidence size bound use the sweep implementation below.

## 2. Compact circuit via incremental paired sweep

For each fixed x, and each option (omit x or choose one original private hyperedge g containing x), run the paired P/D union-find sweep from the previous note. P components are canonical edge families H^x_e encountered as increasing original edge prefixes are inserted. D components are the current residual components after removing edges containing x (when selected) and restricting allowed vertices to [<x] minus g, or [<x] without selecting x. Each D component has maxima z and f and, at the end of each insertion, family F(z,f) by the canonical decomposition lemma. These gates were already constructed at earlier vertex indices.

Replace each P component's numeric sum of D values with a product of their family gates. A residual edge with empty allowable restriction contributes a zero leaf. A P component with no residual edge factors contributes one. Use unique integer keys for D factors, e.g. the largest original edge rank of that D component; keys for distinct D components differ. Empty-restriction residual edges have their own edge keys, distinct from actual D components. Store the product as the root of a *persistent sparse segment tree* on keys [p]. A leaf holds its factor gate pointer; missing leaves represent one. Each internal node's root gate is a binary AND of its nontrivial child-root gates (empty side may be omitted). Inserting or removing a leaf creates O(log(p+2)) new segment nodes and AND gates, sharing untouched subtrees. Retain the historical roots that are referenced as actual state branch expressions.

When two D components merge, delete their old two keys from their current unique parent P component and insert the new key with gate F(z,f) using the updated maxima; do the same singleton insertion and zero-leaf insertion for new residual edges. There are O(p+L) D operations per sweep, yielding O(L log(p+2)) nodes/gates. During an incomplete insertion the temporary factors need not yet equal true residual components. They are only temporary product records; at the end of each fully processed edge all factors have their canonical residual meaning from the lemma. We never expose a temporary incomplete-insertion root as a state branch expression.

When P components merge, merge their product trees. Use the larger component (by number of its original inserted edges) as the destination. Enumerate factor leaves of the smaller component, inserting each as a persistent segment-tree update into the larger tree. The key sets are disjoint before the merge. A P component with b original edges has at most b factors (each actual D factor contains at least one distinct original edge, and each invalid empty-restriction factor is also one distinct original edge). Thus enumerating the smaller component's factors costs O(b) plus its persistent-tree traversal overhead, and inserting them costs O(b log(p+2)). Charge b to its original edges: each original edge belongs to a smaller P component at most O(log(p+2)) times since its component's edge count at least doubles on each such charge. Consequently all P merges create O(p log^2(p+2)) segment nodes and AND gates in one sweep. The persistent-tree traversal can enumerate nonempty leaves in O(b log(p+2)) time, within the same bound. Numeric DSU bookkeeping itself remains O(L alpha(n+p)).

After fully inserting edge e, its current P root represents the product of all true residual-component family gates for H^x_e. In the omission sweep, use that root as one OR child of F(x,e). In the select-g sweep, use it only if g is in the P component containing e (already inserted, same P root). Then AND it with the singleton leaf x and use the result as an OR child. If there is an invalid residual empty edge its zero factor correctly makes the whole branch family empty. This evaluates exactly the original positive recurrence for all canonical states. Every retained product root at a fully evaluated branch combines disjoint eligible vertex domains; hence every AND node reachable from this root is decomposable. A temporary intermediate product node inconsistent with the completed residual components cannot remain reachable from an exposed root unless all its retained factor leaves still belong to the final disjoint collection, in which case it too is decomposable. Prune unused gates after completion. This also handles temporary factors associated to partial D unions safely.

There are at most n+L=O(L) sweeps, exactly one per vertex for omission plus one per incidence for a witness option. Each costs O(L log(p+2)+p log^2(p+2)) circuit gates, segment nodes, and DSU operations; linking all branch roots to their OR state gates uses at most O(Lp) additional wires. Therefore the total number of gates/wires (and construction time, apart from standard near-constant DSU operations) is O(L^2 log^2(L+2)). The beta-elimination and colex ordering preprocessing from the sweep note fit this bound. Combine initial connected components by one AND at the full root; their vertex sets are disjoint. An empty hypergraph uses constant one, and an infeasible empty edge uses constant zero.

## 3. Flow extended formulation for a monotone decomposable circuit

Let C be the resulting rooted acyclic circuit with OR and AND gates and singleton/zero/one leaves. Gate sharing and multiple incoming wires are allowed, and a derivation can unfold the same gate more than once along different branches. We use nonnegative real variables theta_g for gate occurrence flows and y_{g,h} for each *wire* from parent gate g to child gate h (parallel wires, if any, have separate variables). Orient edges root-to-leaf.

Set theta_root=1, and for every nonroot gate h impose

    theta_h = sum of y_{g,h} over incoming wires.

For every OR gate g impose

    sum of y_{g,h} over outgoing wires = theta_g.

For every AND gate g impose

    y_{g,h} = theta_g for every outgoing wire.

For a zero leaf impose theta_g=0; a one leaf has no further constraint. Finally project to original vertex coordinates by

    x_v = sum_{g singleton leaf v} theta_g.

All theta and y variables are nonnegative. The number of variables and equalities/inequalities is linear in the circuit gate/wire count plus n. This is a polynomial-size extended formulation.

### Correctness

An ordinary derivation tree of the circuit starts with one root occurrence, picks exactly one outgoing wire at each OR occurrence, and takes every outgoing wire at each AND occurrence. Unfold shared gates as separate occurrences whenever they are reached by different wires. A valid derivation never reaches a zero leaf. For each gate and wire count the number of times it occurs in the derivation. These nonnegative integer occurrence counts satisfy all flow equations above: the root appears once, and telescope counts are conserved at OR while copied into each factor at AND. By decomposability the singleton leaves collectively specify a set with each vertex at most once, rather than a multiset. Thus its projected x is precisely the incidence vector of a member set of the circuit's support, hence a minimal transversal. Convex combinations of these flows are feasible, so their projected convex hull is contained in the projection of the formulation.

Conversely, fix any feasible real-valued flow. Define a random unfolding: at each reached occurrence of OR gate g with theta_g>0 choose outgoing wire (g,h) with probability y_{g,h}/theta_g; these probabilities sum to 1. At an AND occurrence take every outgoing wire deterministically. A zero-theta OR gate may be given any arbitrary distribution since it has expected occurrence zero, as will follow. Because the circuit is acyclic the resulting finite derivation tree is well-defined even with shared gates; counting occurrences rather than distinct gates is essential.

By induction in a topological order from root, the expected number of occurrences of each gate h equals theta_h. At the root the claim holds. At an OR parent of positive theta_g, conditional on the number of its occurrences, each occurrence contributes along wire (g,h) with the specified probability, so the expected wire occurrence count is theta_g times y_{g,h}/theta_g=y_{g,h}. If theta_g=0, its occurrence count (a nonnegative integer) has expectation zero and the gate is almost surely not reached; every outgoing wire also has y=0. At an AND parent, using each wire once per occurrence gives expected wire count theta_g=y_{g,h}. Summing over all incoming wires proves the induction step for h. Thus a zero leaf, whose theta is forced zero, is almost surely never reached. Every sampled derivation is valid with probability one, and through decomposability its output singleton vector is the 0/1 incidence vector of a minimal transversal. Expected output coordinates are exactly the projected x_v. The sample has finite (possibly very large) support as a derivation-tree distribution, hence x lies in the convex hull of those vectors. This proves the reverse inclusion and exactness.

Gate sharing therefore poses no integrality or probabilistic issue: each derivation may unfold a gate multiple times, and the equations and random experiment use occurrence counts, not a 0/1 gate activation model. In a given valid derivation nonempty singleton support cannot appear twice across different AND factors, precisely by the decomposability already proved.

## 4. Scope and graph consequences

The construction uses no weights; optimizing linear real weights over the obtained formulation gives the same minimal-transversal optimization problem established combinatorially earlier. It also describes the entire feasible convex hull. For strongly chordal graphs both maximal-clique hypergraphs and closed-neighborhood hypergraphs are beta-acyclic (Farber's totally-balanced matrix characterizations), giving polynomial-size extended formulations for minimal clique transversal and minimal dominating set polytopes. In the clique case L<=n+m; in the closed-neighborhood case L=n+2m. The circuit is nondeterministic because a selected vertex can have several private original edges. Therefore the construction does not directly count each distinct transversal once, and is not a replacement for the BCK counting theorem.

The key contributions are the positive canonical private-witness decomposition, persistent product aggregate implementation, and the direct occurrence-flow projection. The canonical component theorem itself is from Capelli LICS 2017, arXiv:1701.01461 (correct colexicographic edge order); BCK JCSS 2019 use this structural decomposition for a different, inclusion-exclusion counting algorithm.
