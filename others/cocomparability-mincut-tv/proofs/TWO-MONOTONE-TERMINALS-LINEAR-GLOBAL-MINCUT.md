# Linear global minimum cut with two monotone external terminals on an incomparability graph

## Theorem and model

Let P be any finite poset on B, |B|=N, whose incomparability graph has unit edge capacities. Add two distinct external vertices L,R with attachment capacities l(v),r(v) to v∈B, all nonnegative INTEGERS. Assume u<v implies l(u)≥l(v), r(u)≤r(v). The direct L–R edge has any nonnegative integer capacity γ (0 absent). Given internal predecessor/successor counts p_v,q_v, exact global mincut value and partition can be computed in O(N) arithmetic/comparison operations and O(N) space, without listing the potentially quadratic internal edges. Integer bucket indexing/fixed arithmetic word or ordinary integer arithmetic model; no bit-complexity bound independent of input magnitude. With arbitrary real attachment capacities, the structural argument below does not apply (we require positive crossing incidence to contribute at least one unit).

This extends and simplifies the previous one-monotone-terminal O(N log²N) theorem: set one terminal isolated from the internal graph and connect it with sufficiently large γ to the other terminal, so no optimum separates them, or just remove its contribution and use the same same-side optimization. The old one-terminal theorem did not need a hull after this tangent trick. Also note opposite pinned terminals alone allow arbitrary real capacities by the monotone unary theorem.

Set d_v=N−1−p_v−q_v and w_v=d_v+2p_v=N−1+p_v−q_v. Thus w_v∈[0,2N−2] and strictly increases along strict comparable pairs.

## 1. Connectivity and trivial cuts

Compute internal score order by counting sort. A prefix is an ideal (strict increase along comparabilities), with cut capacity sum(prefix w)−s(s−1). The connected components of an incomparability graph are totally ordered in the poset: between two components all pairs comparable, direction constant along any incomparability edge, hence along component paths. Consequently the boundaries between connected components are exactly zero-capacity score prefixes. Scan and identify components; this includes isolated internal vertices. Connect each component node to L/R if any corresponding positive attachment, and L–R if γ>0. DSU or trivial component traversal decides augmented connectivity in O(N). If disconnected, return a component cut of value0. Handle N=0 by the direct terminal edge; N=1 can use direct enumeration.

Assume augmented graph connected. Let δ be its weighted minimum degree (internal d_v+l(v)+r(v), terminal sums+γ). A singleton cut of capacity δ is known.

## 2. Cuts with opposite terminals

Orient S as internal vertices on L side, R opposite. Actual cut value is
 γ+Σ_v l(v) + C_B(S)+Σ_{v∈S}(r(v)−l(v)).
The unary c_v=r(v)−l(v) is order-preserving. By the monotone-unary incomparability-cut theorem (finite isotonic projection proof in ISOTONIC-PROJECTION-TV-LEMMA.md), some optimum has internal S an ideal, including empty/full. For ideal S, unary-adjusted cut is Σ_S(w_v+c_v)−s(s−1), s=|S|. Use concavity tangent:
 −s(s−1) = min_{z=0,...,N} [z²+(1−2z)s].
The equality is at z=s, each tangent dominates elsewhere. Exchange the two finite minima. For each z the minimizing subset takes exactly vertices with w_v+c_v+1−2z<0 (ties arbitrary), a score ideal since w+c strictly increases along comparable pairs. Thus value is
 min_{0≤z≤N} z²+Σ_v min(0,w_v+c_v+1−2z)
 plus the constant above. This is computable in O(N) by the threshold-scan lemma in Section 6. Recover any minimizing ideal at best z; actual objective ≤ tangent value, hence equality by optimum.

## 3. Structural form when terminals together

For a global optimum cut with L,R both on the same side, write S⊆B nonempty as other side. If its capacity L0≥δ singleton already no worse, no need structural restriction. Suppose L0<δ. Then graph induced by S is connected: otherwise each connected component contributes separately its cut capacity, all nontrivial cuts have at least L0>0, contradicting minimality. Also |S|≥δ+1: summing weighted degrees over S gives L0≥sδ−2|E_B(S)|≥s(δ−s+1)≥δ for 1≤s≤δ. Each internal edge counted here has unit capacity; external attachments are crossing only. Since crossing incidence of any S vertex contributes at least 1, at most L0<δ vertices of S meet crossing edges. Find s0∈S with no crossing incidence, in particular l(s0)=r(s0)=0.

Every internal vertex outside S is comparable to s0. Partition B\S into D={v:v<s0}, U={v:s0<v}. Then D<U, no incomparability edges between D,U; also r(D)=0 and l(U)=0 by monotonicity.

We claim D and I=D∪S are poset ideals, i.e. no inversion w∈U,v∈S with w<v and no v∈S,w∈D with v<w. For first, consider an incomparable neighbor z of w in B\S. If z has no S neighbor, then z comparable to all S and uniformly below all or above all (transitivity along any incomparability path in connected S). Below implies z<s0<w, above implies z>v>w, both contradicting incomparability z,w. Therefore each such z has a crossing edge to S. Charge distinct crossing edges by their T-side endpoints z, also all edges incident w crossing into S. This yields d_w units. Additionally r(w)≤r(v), l(w)=0; charge r(w) units of the edge v–R, distinct from internal crossing edges. Thus L0≥d_w+r(w)+l(w)≥δ, contradiction. For second inversion exchange order directions and use l(w)≤l(v), r(w)=0, charging edge v–L. This proves structural claim.

## 4. Surrogate and ideal validity under relaxation

For arbitrary labels B=D ⊔ S ⊔ U, S nonempty, require r(D)=0,l(U)=0. Let x=|D|, y=|D∪S|, so 0≤x<y≤N. If D and I=D∪S are ideals, define
 H(D,S,U)=2Σ_D w + Σ_S(w+l+r) − x(x−1) − y(y−1).
Checking three pair types via C_B(S)=C_B(D)+C_B(I)−2|E_B(D,U)| shows actual augmented cut (S opposite both terminals) is H−2|E_B(D,U)| ≤H. For structural optimum in Section 3, D-U edges absent, equality. Therefore global optimum equals min of δ, optimum opposite terminals, and minimum H over eligible ideal labels with S nonempty. We may optimize H over arbitrary eligible labels: any fixed-cardinality optimum necessarily is ideal, because any u<v with label inversion strictly decreases H by swapping the two labels, preserving eligibility and counts:
* u∈S,v∈D: r(u)=0; swap cost change (w_u−l(u))−(w_v−l(v))<0.
* u∈U,v∈D: r(u)=0,l(v)=0; swap changes 2(w_u−w_v)<0.
* u∈U,v∈S: l(v)=0; swap changes (w_u+r(u))−(w_v+r(v))<0.
Thus no inversion in a minimum eligible assignment at fixed cardinality. In particular the global relaxed H minimizer is ideal. This proof also applies to each tangent surrogate below, since exchanges preserve counts.

## 5. Tangent separation and nonempty S

For integer parameters 0≤a<b≤N, replace each negative quadratic by its tangent. Finite min exchange is valid: for every eligible labels with S nonempty, min over a,b attained exactly at a=x,b=y. Each tangent surrogate is
 a²+b²+Σ_D [2w+2−2a−2b]+Σ_S [w+l+r+1−2b].
For fixed a,b each vertex selects minimum of eligible D,S,U costs (U=0). Separate into four categories:
 C: l>0,r>0, only S, cost w+l+r+1−2b.
 D-type: l>0,r=0, D or S, cost w+l+1−2b + min(0,w−l+1−2a).
 U-type: l=0,r>0, S or U, cost min(0,w+r+1−2b).
 Z-type: l=r=0, all labels. Since a<b, score t=w+1 satisfies: t≤2a choose D; 2a≤t≤2b choose S; t≥2b choose U (equal ties allowed). Minimum =min(0,t−2a)+min(0,t−2b).
Therefore ignoring nonempty temporarily, total separates F(a)+G(b), with
 F(a)=a²+Σ_{D-type}min(0,w−l+1−2a)+Σ_Z min(0,w+1−2a);
 G(b)=b²+Σ_C(w+l+r+1−2b)+Σ_{D-type}(w+l+1−2b)+Σ_{U-type}min(0,w+r+1−2b)+Σ_Z min(0,w+1−2b).
We must require at least one S. For any a,b, force a single witness vertex to S and choose all other labels pointwise minimum. This costs pointwise minimum plus smallest penalty among vertices. There is no need to impose cardinality consistency with a,b; finite min interchange ensures exact overall optimum.

Penalties:
 C if nonempty: 0.
 D-type: min max(0,2a−(w−l+1)) = max(0,2a−max_{D-type}(w−l+1)).
 U-type: max(0,min_{U-type}(w+r+1)−2b).
 Z-type: distance of set of Z scores t=w+1 to closed interval [2a,2b]. This is because cost S−min equals max(0,2a−t,t−2b).
For empty category disregard candidate.

Compute best F(a)+G(b)+penalty over a<b. Use prefix minima of F and suffix minima of G (with argmins).
* C: for each b≥1, prefix min F over a≤b−1 plus G(b).
* D/U-type: add the respective penalty to F or G and same scan.
* Z-type split three cases and take min:
  1. some t≤2a: for each a choose largest such t (nearest below), add 2a−t to F(a) and min G(b), b≥a+1.
  2. some t≥2b: for each b choose smallest such t, add t−2b to G(b) and min F(a), a≤b−1.
  3. some t∈[2a,2b]: for each t, minimize F(a)+G(b) with a≤floor(t/2), b≥ceil(t/2), a<b. For odd t, independent prefix/suffix minima automatically strict. For even t=2j, exclude the possible single pair a=b=j by taking min of cases a≤j−1,b≥j and a≤j,b≥j+1 (valid ranges only). Nearest-below/above and score occurrences use fixed bounded buckets. These cases cover all possible forcing penalties, and choosing the min over categories gives exact nonempty optimum.
Recover a,b, a forced witness (ties can choose any vertex attaining category extremum), then labels D,S,U by pointwise costs on others. Such globally optimal relaxed label assignment must be ideal by Section 4 exchange; if a comparable inversion existed, swapping would preserve S nonempty and decrease its optimal tangent, contradiction. Its true H ≤ chosen tangent and actual cut≤H; global min formula ensures no strict discrepancy at selected global optimum.

## 6. Linear threshold scan and complexity

Given integer scores x_i (possibly very large magnitude), all values Σ_i min(0,x_i−2z), z=0..N, computed in O(N+number of scores) arithmetic/index operations. Maintain count/sum of scores with x_i≤2z (equal terms0). Put x_i≤0 in initial bucket; discard x_i>2N; otherwise bucket at z=ceil(x_i/2)∈[1,N], storing count and sum of original x_i. Running cumulative count C_z,sum S_z gives S_z−2z C_z. No iteration through score magnitudes. Quadratic and linear terms evaluate directly. Z scores in [1,2N−1], so nearest ≤/≥ arrays by direct occupancy forward/back scans. Category extrema and direct sums linear. All scans O(N). Connectivity, singleton degree, tangent searches, and final labels all O(N), so theorem holds.

For ONE external terminal with increasing capacities, same-side proof directly holds with l=0 (there is no opposite-terminal case); formula and forcing S search unchanged. Thus also O(N) after counts, including disconnected detection.

## 7. Limitation and potential use

Contracting all elements below an internal poset interval into L, all above into R, where lower/upper sets are comparable to each other or disjoint ordered parts, yields exactly monotone attachments: internal incomparability with a lower point is decreasing along the retained poset, with an upper point increasing. The theorem can accelerate restricted recursive global cuts in such subproblems. It does NOT yet give a full nearlinear Gomory-Hu tree: singleton cuts can leave arbitrary external incidences, and isolating known contracted terminal can obscure minimum cut among retained internal vertices. Need nonempty/proper internal constraints in opposite-terminal subproblem (unary theorem currently allows empty/full) and control singleton recursions. Do not claim all-pairs result.
