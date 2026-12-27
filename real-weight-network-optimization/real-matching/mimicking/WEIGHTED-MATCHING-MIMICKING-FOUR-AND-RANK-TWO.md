# Exact weighted matching mimicking networks: four terminals and rank two

## Scope, references, and contribution

For a finite undirected graph G with arbitrary real edge costs and a distinguished terminal set T, define f(X) as the minimum cost of a matching covering exactly (V(G) minus T) union X. If none exists, f(X)=infinity. An exact weighted matching mimicking graph has the same terminal labels and preserves every f(X), up to one common additive constant. We give such graphs for:
* at most four terminals: at most six vertices in a normalized signature, and at most ten after restoring arbitrary terminal states;
* arbitrarily many k terminals if, after a terminal twist, the only feasible covered-terminal sets have size zero or two: O(k) vertices and edges.

No general polynomial-size weighted or unweighted mimicking-network theorem is claimed. Eppstein and Vazirani, "NC Algorithms for Computing a Perfect Matching and a Maximum Flow in One-Crossing-Minor-Free Graphs" (SPAA 2019, SIAM J. Comput.; https://arxiv.org/abs/1802.00084) construct exact weighted mimics for at most three terminals. Eppstein's 2019 note https://11011110.github.io/blog/2019/05/25/more-matching-mimicking.html classifies four-terminal UNWEIGHTED patterns, and gives the terminal twist operation. The weighted four-terminal construction below uses the numerical exchange identity rather than pattern enumeration. Rincón, "Isotropical linear spaces and valuated Delta-matroids" (https://arxiv.org/abs/1004.4950) studies the tropical Wick relation used here. The rank-two treatment uses the classical equivalence of four-point tree metrics and rank-two tropical Plücker vectors, together with an explicit two-unit tree-flow matching gadget. Husic, Loho, Smith, Vegh, "On complete classes of valuated matroids" (SODA 2022, TheoretiCS https://theoretics.episciences.org/14792) discuss related weighted gammoid representations. The unweighted general matching-mimicking polynomial graph-size question is still listed in Jansen's 2026 kernelization survey; this note does not resolve it. Albrecht's 2018 dissertation https://arxiv.org/abs/1808.10496 Cor.2.1.13 proves an unweighted O(k r^2)-vertex digraph representation of a rank-r gammoid via cut-covering sets; that does not preserve arbitrary min-cost linkage values.

## 1. Normalization and the four-point identity

Assume some f(X0) is finite; otherwise a single isolated mandatory vertex makes every state impossible. Twist by X0: for each terminal x in X0, make the old terminal internal, add a new leaf terminal with its only incident edge to x of cost zero, and transfer the label x to that leaf. Coverage of the new leaf is exactly the complement of old coverage. Thus the twisted function is f'(X)=f(X symmetric_difference X0). In particular f'(empty)=f(X0) is finite; all feasible X have even cardinality. Subtract f'(empty) as a common additive constant and call the normalized function F. Undoing the twist using the same leaf operation restores the original signature, and one isolated forced matching edge can realize the additive constant if desired.

Write p_ij=F({i,j}) and q=F({1,2,3,4}) for any four distinct terminals; empty value is zero. The minimum of

  q, p12+p34, p13+p24, p14+p23

is either infinity throughout or is attained at least twice. Proof: represent a finite candidate by two minimum matchings with complementary coverage on these four labels and no other terminals covered. Their symmetric difference consists of alternating paths and cycles. Exactly four odd-degree endpoints occur: one on each of the four distinct terminal labels. Flip one of the two alternating paths in both matchings. The new coverage sets are again complementary, but are a different one of the four displayed groupings. Total matching cost stays unchanged, so its candidate value is no greater than the original. This proves the identity whenever a finite minimum exists. In particular q>=m, where m is the minimum of the three pair sums.

This argument does not require positivity or integrality of costs.

## 2. Four terminals

With fewer than four terminals, the normalized direct graph on terminals with edge costs p_ij already represents every feasible value (there are no even nonempty states except pairs). For four terminals define m as above.

Case q=m: the direct graph, omitting edges of infinite cost, realizes F, including q=infinity when all three pair sums are infinity.

Otherwise q>m and m is finite. By the identity two pair sums attain m. First suppose all six p_ij are finite. Relabel terminals so
  p13+p24 = p14+p23 = m,
  p12+p34 = m+g, g>=0.
There are real s_1,...,s_4 such that
  p_ij = s_i+s_j+min(t_i,t_j), with t1=t2=0,t3=t4=g.
Indeed s1=(p12+p13-p23)/2, s2=p12-s1, s3=p13-s1, s4=p14-s1. The two equal cross sums ensure the two remaining cross equations; the third-sum gap equation ensures p34=s3+s4+g.

Create two mandatory vertices a,b and the edge ab of cost zero. Join terminal i to a at cost s_i+t_i, and to b at cost s_i. Then the two matchings using a,b separately on terminals i,j have minimum cost p_ij. Set Delta=q-m>0 (allow infinity). Add terminal edge ij of cost p_ij+Delta for every finite p_ij if Delta is finite; omit them if Delta=infinity.
* Matching only the two mandatory vertices uses ab, costs zero.
* Matching exactly i,j as well uses either the two a,b links (cost p_ij) or ab plus direct edge (cost p_ij+Delta). Minimum p_ij.
* Covering all four terminals uses either ab plus two direct edges, at cost at least m+2Delta, or two a,b links covering a pair and one direct edge covering the complement, at cost at least m+Delta. A split attaining m realizes m+Delta if finite. If Delta=infinity, no such matching exists.

Now handle infinite pair costs. The two finite pair sums attaining m involve four distinct edges forming a 4-cycle: as before assume bipartition {1,2} and {3,4}, with all four cross p finite and the two cross sums equal. At least one of p12,p34 is infinite (all-finite already covered). Create mandatory a,b with zero edge ab; connect a only to 1,2 at weights alpha_1,alpha_2, and b only to 3,4 at weights beta_3,beta_4, so alpha_i+beta_j=p_ij on all cross edges. Such values exist by the equality of the two cross sums. Add cross direct edges of cost p_ij+Delta as above. If a same-side pair has finite cost, add its direct edge of exactly that cost; the other same-side edge is absent.
The empty and pair cases are as above, and an all-four match using a same-side direct edge would require a same-side complement, impossible because both a,b cannot cover the same side and the complement direct edge is absent. Thus the only all-four matchings use cross edges, with exact optimum q just as above.

The normalized graph has at most six vertices; undoing at most four twists gives at most ten vertices (plus two if one insists on an explicit additive constant edge). This is a complete characterization: the displayed four-point condition, with finite empty value and even parity, is both necessary and sufficient for a four-terminal weighted matching signature.

A pair-profile-only direct graph is not enough. For example, two mandatory vertices a,b each connected by zero edges to all four terminals, and ab of weight zero, allow all pairs at zero; without direct terminal edges, all four is infeasible. Adding zero terminal edges changes the full four-set optimum to zero without changing pair values.

## 3. Arbitrarily many terminals with rank-two coverage

Assume F(empty)=0 and no feasible state of size >=4. If no pair is feasible, leave all terminals isolated. Otherwise let p_ij=F({i,j}). Delete isolated labels (those having no finite p_ij) from the following construction; keep their terminal vertices isolated in the final graph.

For every four distinct nonisolated labels, the identity of Section 1 now says that the minimum of the three pair sums is attained twice (or all are infinite). Define i~j for distinct labels iff p_ij=infinity, and i~i. This is an equivalence relation: if x~y and y~z but p_xz finite, some w has p_yw finite; w differs from x,y,z. The sum p_xz+p_yw is then the unique finite minimum, contradiction.

Choose one representative from each equivalence class. Every inter-class pair cost is finite. Within a class, the cost offset from representative to another label i is independent of the outside label: for i,i' same class and j,j' both outside that class, distinct, the identity gives
  p_ij+p_i'j' = p_ij'+p_i'j,
because the third sum includes p_ii'=infinity and the displayed sums are finite. Thus real numbers u_i with u_rep=0 give
  p_ij=u_i+u_j+P_{C(i),C(j)}
for different classes, where P is the pair-cost matrix of the representatives. The case of only one outside label is immediate. There are at least two classes.

Let L be a sufficiently large real number, and set d_{CD}=L-P_CD for C!=D, d_CC=0. Choose L so all distinct distances are positive and every triangle inequality holds, e.g. larger than 3 times the maximum absolute finite P plus 1. The minimum-twice identity on P is exactly the four-point tree metric condition on d (the largest of three complementary sums is attained twice). Thus d is an additive tree metric on the classes, with nonnegative edge lengths and O(k) vertices. For completeness: root at one label r, put h_i=d(r,i) and h_ij=(h_i+h_j-d(i,j))/2. The triangle inequalities give 0<=h_ij<=min(h_i,h_j); the four-point identity with r gives h_ij>=min(h_ik,h_jk). The nested equivalence classes of the threshold relation h_ij>=h reconstruct a rooted dendrogram of O(k) branching nodes; attach each class-label leaf at height h_i, allowing zero edges, and r at the root. Heights of LCAs are h_ij. Edge lengths are height differences, so leaf distances are d. This constructive proof also works for two or three class labels by the same formulas and triangle inequalities.

For class C let depth(C) be the root-to-label length. Put gamma_i=u_i+L/2-depth(C(i)). Then for distinct classes,
  p_ij = gamma_i+gamma_j+2 depth(LCA(C(i),C(j))).

### Tree-flow gadget

Consider directed routes from terminal sources to the root:
* Every input i starts with cost gamma_i.
* Its class entry has capacity one (so two inputs of one class cannot both proceed).
* For each tree edge to parent, there are two parallel unit-capacity forward arcs, one cost zero, the other cost twice its nonnegative edge length.
* The root has capacity two; both inputs end there.

With two inputs from different classes the routes are forced in the underlying tree. An edge carries both flows iff it lies in the common rootward suffix, whose length is depth(LCA). The minimum total route cost is exactly p_ij. There is no two-input flow for same-class sources. The zero-input flow costs zero.

### Convert to an ordinary undirected matching gadget

For each tree node introduce two interchangeable slots, each represented by a mandatory pair (in_s,out_s) with a zero edge between them. For every class use an additional one-slot gate before its node. Input i is its own optional terminal source and joins the gate's in endpoint at cost gamma_i; gate out joins either in slot of its class-tree node at cost zero. Thus at most one input from each class can enter the tree. Every unit-capacity directed tree arc is represented by its own mandatory pair (in_e,out_e), zero internal edge, edges from each out-slot of the tail node to in_e at the arc cost, and from out_e to each in-slot of the head node at cost zero. This enforces one use per arc, and total node capacity two.

At the root introduce two mandatory sink vertices z1,z2, joined by a zero edge. Each root out-slot joins either z1 or z2 at zero cost.

In any matching covering all mandatory vertices, a slot or arc pair either uses its internal zero edge (inactive), or both endpoints are matched via the external transitions (active). Active pairs therefore form directed source-to-sink routes under the previous allocation, since the directed graph is acyclic. Their starts are precisely the covered input terminals. If z1z2 is used, there are no routes; if it is not, both sinks must be covered by two distinct routes. Therefore exactly zero or two input terminals can be covered, with exactly the costs and feasibility already computed. Conversely each feasible allocation is lifted to such a matching by using its transition edges, and matching unused pairs internally.

Every tree node and edge creates only O(1) pairs and edges; parallel-class gates plus real input terminals contribute O(k). Thus graph size is O(k). No lower-bound or characterization for higher-rank weighted matching signatures is claimed.

## 4. Algorithms and limitations

If the full normalized signature is supplied, the four-terminal construction takes constant arithmetic work and the rank-two construction can be obtained from O(k^2) pair values by a standard hierarchical tree reconstruction, e.g. O(k^3) elementary arithmetic suffices. If input is a large graph, these values can be computed by solving the relevant matching problems individually; the construction alone does not accelerate that input scan. The rank-two theorem describes graph representability of any such signature satisfying the required identities, hence in particular every weighted graph signature of this rank after a twist. It is not a theorem about arbitrary graphs having polynomial-size mimics, nor a dynamic matching algorithm. 
