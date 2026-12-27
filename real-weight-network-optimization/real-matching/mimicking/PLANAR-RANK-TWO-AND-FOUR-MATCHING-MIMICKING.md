# Elementary planar weighted matching mimics: rank two and four boundary terminals

## Results

For arbitrary real additive edge costs, preserve the exact cost of matching all mandatory (nonterminal) vertices and exactly a prescribed boundary subset, with all terminals on the boundary of a disk in their specified cyclic order.

1. A normalized signature with feasible sets only empty and pairs admits an O(k)-vertex/edge planar mimicking graph whenever its pair costs satisfy the positive tropical four-point (rank-two Plucker) identity. In particular this holds for every such planar graph signature.
2. Every planar weighted signature on four boundary terminals has a constant-size planar mimicking graph, preserving cyclic order and all costs up to one common constant. No bipartite assumption.

This follows by elementary alternating paths and a two-track graph; no Pfaffian positivity theorem is needed. For context see Eppstein–Vazirani, https://arxiv.org/abs/1802.00084 (weighted planar replacement for <=3 terminals), the familiar planar matching condensation identity (Kuo, boundary monomer Pfaffian theory), and Rincón's tropical Wick discussion (https://arxiv.org/abs/1004.4950). The positive rank-two Plucker identity is standard. The explicit real-cost construction below is an alternative to positive network parameterizations, and extends the preceding nonplanar four-terminal and rank-two results.

## 1. A planar four-point equality

As in the previous note, flip boundary states of any feasible subset by adding zero-cost pendant edges, then subtract its optimum as a common constant. The normalization is planar and preserves cyclic order. Thereafter F(empty)=0, and all feasible states have even parity.

Let 1,2,3,4 be any four distinct terminals in cyclic order. Set p_ij=F({i,j}), q=F({1,2,3,4}). Write A=p12+p34, B=p14+p23, C=p13+p24. Then

  min(q,C) = min(A,B).                    (1)

Proof: take optimal matchings representing any finite sum amongst q=F(empty)+F(all four), A,B,C. Their symmetric difference consists of alternating paths and cycles. Exactly the four designated terminal endpoints have degree one in this difference, so there are two vertex-disjoint paths pairing them. In a disk two vertex-disjoint paths cannot pair alternating cyclic terminal endpoints (13 and 24), because either path separates the disk between the other endpoints. Thus the path grouping is A or B, never C.

If the original split is empty/all or the crossing pairing C, flipping one alternating path in both matchings produces a noncrossing split A or B of their coverage sets. If the original split is A or B, flipping one path produces either empty/all (if actual paths group the same pairs) or crossing C (if actual paths group the other noncrossing pairs). The total cost of the two matchings stays unchanged. Consequently either finite left candidate is at least min(A,B), and either finite right candidate is at least min(q,C); these two inequalities give (1), including all-infinite cases. This proof works in any planar graph embedded with terminals on a disk boundary, even if some other terminals are absent (delete them for these queries).

## 2. Rank-two planar pair signature

Suppose feasible sets are only empty and pairs. For every cyclic quadruple (1) specializes to

  p13+p24 = min(p12+p34,p14+p23).         (2)

Conversely we will realize any p satisfying these equations, with infinity allowed, by a linear-size graph.

Delete loop labels (no finite pair with any other label) from the construction, reinsert them as isolated boundary vertices at their prescribed positions. On remaining labels, the relation i~j meaning i=j or p_ij=infinity is an equivalence relation, and there are class-independent unary offsets:
  p_ij=u_i+u_j+P_(C(i),C(j)) for different classes.
This follows from the ordinary min-twice four-point relation (implied by (2)), as proved in the earlier rank-two note: transitivity follows by choosing a partner of the middle label; same-class differences are constant across outside labels because the intra-class pair sum is infinity.

Every class occupies one consecutive cyclic interval among nonloop labels. Otherwise take x,z in that class, y,w outside, in cyclic order x,y,z,w. The crossing pair sum p_xz+p_yw is infinity, whereas both noncross sums are finite, contradicting (2). Thus class contraction to one representative preserves a cyclic order and all inter-class pair costs are finite. There are at least two classes if any pair exists.

We work first with class representatives and write k for their number. Rotate their order so two adjacent representatives are labeled 1,2 and the remainder 3,...,k. All p_ij now finite. If k=2, the final two-source gadget below works without tracks; alternatively a single terminal edge of cost p12 suffices.

For j>=3 and i<j both >=3 define
  B_j=p1j-p12,
  R_j=p2j-p1j,
  H_ij=pij-p1i-p1j+p12.
Define descent costs G_3=R_3 and G_t=H_(t-1,t) for t>=4.

Two useful consequences of (2) are:
  H_ik=min(H_ij,H_jk)      for 3<=i<j<k,
  R_j=min(R_i,H_ij)       for 3<=i<j.
The first is (2) on cyclic quadruple 1,i,j,k, subtracting common unary terms; the second is (2) on 1,2,i,j and subtracting p1i+p1j. By induction,
  H_ij=min_{i<t<=j} G_t,
  R_j=min_{3<=t<=j} G_t.

### Two directed tracks

Draw two horizontal parallel directed tracks, each advancing through positions 3,...,k from left to right. Source 1 enters the upper track on the left and source 2 the lower track. Track arcs cost zero. At every position t allow a directed arc from upper to lower vertex of cost G_t (descent). The lower vertex at position j has an outgoing arc to sink j of cost B_j. Sink terminals sit in order along the lower boundary. Source terminals 1,2 sit next to each other along the left boundary, so all terminal labels occur cyclically as 1,2,3,...,k. The network is acyclic and plainly planar, with O(k) nodes and arcs.

A route from source 2 to sink j stays on the lower track and costs B_j=p1j-p12. A route from source 1 to sink j must descend at t<=j and has minimum cost B_j+R_j=p2j-p12. Two disjoint routes to sinks i<j must route source 2 to i, and source 1 can descend only at t>i: otherwise the lower-track vertex visited before i is shared, or source 2 must pass i to reach j, again conflicting. Hence their joint optimum is
  B_i+B_j+H_ij = pij-p12.

### Ordinary matching gadget, including the empty state

Split every internal network vertex into mandatory in/out pair with zero internal edge, and each arc into an edge from the appropriate out to in endpoint of its stated cost. Each source i=1,2 has a mandatory out vertex and an optional leaf terminal i, linked by a zero edge. Each sink j>=3 is its optional in terminal. As in the prior planar-bipartite note, all incoming arcs and all outgoing arcs at any track vertex form contiguous wedges, so this splitting is planar.

The resulting bipartite graph realizes exactly the two-covered-terminal states: a covered source leaf consumes its source out vertex, and an unused leaf forces a route from that source out vertex. Any used sink is the end of a route. Internal pairs either route through or use their own zero edge. No directed cycles can occur. Thus the number of covered terminals is two. A matching covering pair {1,2} has zero cost, a matching covering {1,j} or {2,j} uses the single route just analyzed, and a matching covering {i,j} with both sink labels uses the two routes just analyzed.

Now add an ordinary edge between the two mandatory source out vertices, with real cost -p12. These two vertices sit next to each other near adjacent boundary labels, and their new edge can be drawn in their local boundary gap without crossing other edges. If it is chosen, neither source terminal is covered and no route starts, so all internal pairs use their zero edges and every sink is absent. This realizes the empty state at cost -p12. If it is not chosen, we have exactly two covered terminals as above. Add the common constant p12 to all matching values. Therefore empty costs zero and each pair has cost p_ij, and no other state is feasible. Note that the extra source-out edge joins two vertices of the same color, so the full gadget need not be bipartite; this is intentional.

### Restore parallel labels and loops

For each class representative terminal x, make x mandatory, attach another mandatory vertex y adjacent to x with cost zero, and attach all original optional label terminals i of its class to y with cost u_i (including the old representative label with u=0). If x is covered by the original gadget matching, then y must match exactly one of the class's real terminals and contributes its unary offset. If x is not covered in the original part, the mandatory edge xy must be used, and the class contributes no covered terminal. Thus the class can contribute at most one terminal and the desired pair values across distinct classes hold exactly. Because each class occupies a cyclic interval, this star fits in a small neighborhood of its representative boundary position, preserving planar order. Removed loop labels can be placed as isolated boundary vertices.

This is an O(k)-vertex, O(k)-edge planar graph for arbitrary rank-two pair signature satisfying (2). Its parameters can be computed by O(k^2) arithmetic on the supplied pair table. The construction also gives an elementary alternative to the tropical positive Grassmannian rank-two realization in this special matching setting.

## 3. Four arbitrary cyclic boundary terminals

Use (1) and p_ij,q,A,B,C as in Section 1. Let m=min(A,B). We distinguish cases.

### Case 1: q=m

Necessarily C>=m. If m=infinity, both noncross pair sums and crossing sum are infinite. At most one diagonal is finite. Use the four boundary cycle edges of costs p12,p23,p34,p14 when finite, and the at-most-one finite diagonal with its indicated cost. This graph is planar, every pair is correct and there are no two disjoint finite edges, so q=infinity.

Assume m finite. We want both diagonal costs p13,p24 while using the four direct boundary cycle edges at their exact p costs. If neither diagonal is finite, no extra gadget is needed. If exactly one is finite, draw that single direct diagonal; its complement is absent, so it cannot create an artificial four-terminal matching of lower cost. All four-terminal matchings have minimum m from the cycle.

If both diagonal costs are finite, then C finite. Rotate/reverse labels if needed so B=m (i.e., p14+p23=m). The contiguous bipartition {1,2}|{3,4} supports a planar two-internal-vertex gadget: draw a and b with edge ab of cost zero, connect a to 1,2 and b to 3,4 within the respective boundary intervals. Choose real costs alpha_i (i=1,2) and beta_j (j=3,4) such that
  alpha_1+beta_3=p13,
  alpha_2+beta_4=p24,
  alpha_1+beta_4>=p14,
  alpha_2+beta_3>=p23.
The first two equations fix the two diagonal costs, and the sum of the last two left sides is C>=B; choose the first inequality as equality and the other obtains the desired slack C-B. Such values can be assigned by setting alpha_1=0, beta_3=p13, beta_4=p14 and alpha_2=p24-p14.

Add all finite cycle direct edges of cost p_ij. Empty uses ab and costs zero. Each diagonal is obtained by the two a,b links, and each adjacent pair by its direct edge with ab; any alternative linked adjacent pair has no lower cost. Covering all four terminals either uses ab and two cycle direct edges (minimum m), or two a,b links and one complementary direct edge, which is possible only for linked noncrossing pairs and costs at least the corresponding noncross sum, hence at least m. The direct pair split attaining m realizes the optimum exactly.

The graph is planar: a and b have contiguous disjoint terminal neighborhoods, and the added edges are along the boundary cycle.

### Case 2: q>m

Then m finite and (1) forces C=m. Thus p itself satisfies the positive tropical rank-two condition (2) on these four labels, irrespective of infinite pair values. Construct the rank-two graph of Section 2, preserving the original empty and all pair values but with no feasible all-four state. Let Delta=q-m>0, possibly infinity. Add each finite boundary-cycle edge ij directly with cost p_ij+Delta when Delta finite; add none if Delta=infinity.

Empty remains unchanged. Every two-terminal state still has optimum p_ij, because an added direct edge can only be used instead of an empty rank-two matching and has no smaller cost. Covering all four terminals must use either one added direct edge and a rank-two matching covering the complementary pair, or two disjoint direct edges and an empty matching of the rank-two graph. These costs are at least m+Delta and m+2Delta respectively. Since a noncross partition attains m, its two adjacent pairs let one direct edge plus complementary base pair achieve m+Delta exactly. If Delta=infinity, all-four is infeasible as required.

All cycle edges can be drawn very near the disk boundary without crossing the existing internal graph. The construction remains planar.

Because there are only four terminals, both cases have a universal constant number of vertices and edges. Undo any original twist with pendant zero edges, preserving the cyclic order, and restore the common additive constant. The exact planar four-terminal claim is proved. This does not imply an unrestricted polynomial-size weighted planar mimicking network for arbitrary k; an elimination/synthesis theorem for higher-rank planar signatures remains unproved.
