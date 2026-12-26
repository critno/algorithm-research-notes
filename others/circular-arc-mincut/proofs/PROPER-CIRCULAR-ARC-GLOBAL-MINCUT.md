# Fully dynamic global edge mincut of proper circular-arc graphs

Private separate supplement, December 26 2026.

## Theorem

Given a changing proper circular-arc model on a fixed circle, where no arc properly contains another and arcs have positive length less than the circumference, the exact global edge-cut value of the implicit unweighted intersection graph is maintainable under insertion/deletion preserving properness in deterministic worst-case O(log²(N+2)) time, O(1) cached query and cut descriptor, and O(N) space. In particular includes arbitrary unit arcs on a circle. All coordinates/lengths real; closed arcs or a common half-open clockwise convention. Identical arcs allowed as separate vertices. No arbitrary pair connectivity claim here.

The result uses the implicit affine hull of OPTIMIZED-IMPLICIT-AFFINE-HULL.md on a circularly indexed gap sequence and an elementary two-boundary cut formula.

## 1. Common cyclic start/finish order and oriented edges

Fix circumference C and seam. Lift starts s_i∈[0,C), ordered by start and consistent ID ties; end e_i=s_i+length_i with 0<length_i<C. No proper containment implies e_i nondecreasing too: if s_i<s_j and e_i>=e_j, the unwrapped j arc would lie inside i; equal starts must represent identical arcs. Likewise e_N<=e_1+C by comparing last arc with first shifted by one turn; strict if starting positions differ. Extend s_{i+N}=s_i+C,e_{i+N}=e_i+C. These lifted sequences are nondecreasing.

For each vertex i consider its next N-1 vertices clockwise in lifted order. Add a directed orientation i->j exactly if that later lifted start s_j<=e_i (strict < for half-open). The direction's **edge arc** is the clockwise subarc/order segment from i's start to j's later start, spanning the successive circular gaps. This is not the whole model arc I_i. Every undirected intersection edge has at least one such orientation. An equal-start twin pair gets one orientation from its earlier ID to its later ID; the reverse would require traversing a full circle, not contained in a length<C arc. Other pairs may get one or TWO orientations. There are never spurious orientations.

The cyclic umbrella property: if oriented edge i->j spans intermediate index w, then i->w and w->j also exist (s_w<=s_j<=e_i and e_w>=e_i). In fact all vertices between i and j inclusive are pairwise adjacent via the corresponding clockwise direction. This follows solely from the lifted start/end orders. For a double orientation, actual model arcs I_i,I_j together cover the circle. Both vertices are then UNIVERSAL: if some distinct interval were disjoint from I_i, it would be wholly contained in I_j, contradicting properness (and cannot equal I_j because the double pair intersects). Same for I_j. For half-open, a double orientation uses strict containment of both starts in the other arc and still covers the circle; union covers with only touching at endpoints is not needed.

## 2. Double-pair case

Any graph with two universal vertices has global edge connectivity equal to its minimum degree delta. If a cut separates the two universal vertices, their incident crossing edges alone number n-1>=delta (the mutual edge counted once). If both universal vertices are on one side, other side has m>=1 vertices each incident to both, so cut capacity L>=2m. Also every vertex of that side has at most m-1 internal neighbors, so L>=m(delta-m+1). If m<=delta, the latter product is >=delta (concave quadratic on 1..delta); if m>delta, the former bound already gives >delta. Thus every cut >=delta, and singleton of minimum degree attains it.

Consequently if any double-orientation pair exists, simply return delta. Below assume no double pairs, so each edge is oriented exactly once.

## 3. Circular gap loads and the mincut formula

There is one combinatorial gap after each rank i (including seam gap after N). For a gap g let C_g be the set of oriented edge arcs spanning it, with load c(g)=|C_g|. Two distinct gaps g,h partition the rank circle into nonempty contiguous segments. An undirected edge has ends in different segments iff its unique oriented clockwise edge arc spans exactly one of g,h. Thus capacity of that contiguous-segment cut is

    cap(g,h)=|C_g symmetric_difference C_h|
            =c(g)+c(h)-2|C_g intersection C_h|.

We claim, when no double pairs exist,

    lambda = min(delta, sum of the two smallest loads on DISTINCT gaps).

Upper bound follows from singleton and actual cap(g,h)<=c(g)+c(h) for every gap pair.

If graph disconnected, at least two circular gaps between consecutive vertices lack their clockwise orientation: with at most one such missing orientation all vertices would be connected along the other consecutive edges. No oriented edge arc can span a missing-consecutive gap by cyclic umbrella; those two loads are zero, giving exact value.

Assume graph connected. If lambda=delta, done because every actual cut >=delta and each gap sum >=actual cut. Suppose lambda<delta. Both sides of a minimum cut (S,T) induce connected graphs.

### Each side forms a single circular run

If T has >=2 distinct runs in the circular order, each is bracketed by consecutive S vertices l,r in the restricted S circular order. At most one gap between consecutive S vertices can lack a CLOCKWISE orientation from its left to its right endpoint: if at least two were missing, no edge between S vertices could span those gaps (cyclic umbrella), and S would be disconnected. Therefore some T run is bracketed by an oriented edge l->r. All its T vertices are adjacent to both l,r, and form a clique.

Choose any v in this run. Every T neighbor u of v either belongs to this run (adjacent to both l,r), or lies outside it. In the latter case its unique oriented edge arc with v crosses at least one of the run's boundary S vertices on its clockwise order segment; by umbrella u is adjacent to that boundary vertex. (The oriented order segment cannot traverse a full turn.) Assign to each such T neighbor a crossing edge ul or ur with the chosen boundary. These are distinct, and none is incident to v. Together with all original crossing edges incident to v, cut capacity is >=deg(v)>=delta, a contradiction. Thus T has exactly one run, and so does its complement S. A nontrivial mincut below delta is a contiguous circular-segment cut, represented by two gaps.

### Its two gaps have no commonly spanning edge

Let g,h be those two boundary gaps. If an oriented edge arc spans both, its endpoints lie on one cut side, and the entire opposite segment V lies within its clockwise order segment. Cyclic umbrella gives a clique V of m>=1 vertices each adjacent to both opposite endpoints. Consequently cut capacity >=2m and also >=m(delta-m+1) by summing each v in V's degree lower bound minus its at most m-1 internal neighbors. As in the universal-vertex argument, either m<=delta gives latter bound >=delta or m>delta gives former >delta. Contradiction.

Hence C_g and C_h disjoint, so this optimal cut has value c(g)+c(h). This proves lower bound and equality with the displayed two-smallest formula. If the two-smallest sum is strictly below delta, the attained gap pair is an actual mincut: upper bound by its cap and the equality force both equal. If tied with delta, return a singleton instead.

The proof does NOT assert all equal-delta mincuts are contiguous.

## 4. Online rank-update data structures

Use order-statistic balanced tree of model arcs by lifted starts/tie IDs, storing their lifted ends (also ordered). Given an existing or prospective vertex v at rank t, compute:
- q_out: number of following ranks clockwise whose lifted starts fall inside v's interval before e_v; contiguous prefix of cyclic list excluding v;
- q_in: number of preceding ranks clockwise whose lifted ends reach s_v; contiguous suffix of preceding cyclic list excluding v.
Each query uses O(log N) binary searches in the common-periodic endpoint order (two ordinary rank ranges if wrap around seam). For equal starts, lifted later IDs at same coordinate count outgoing, earlier IDs count incoming; later rank shifted backward by full C has end<s_v and not falsely counted incoming. Use strict vs weak comparisons per arc convention.

The two neighbor sets are suffix/prefix of the same cyclic list of other vertices, so their overlap counts double-orientation pairs incident to v; q_both=max(0,q_out+q_in-(N-1)) with N including v. Maintain a global number of double pairs by adding this count at insertion and subtracting at deletion. Degree of v is q_out+q_in-q_both. To update existing vertices' degrees, add one on union of the incoming/outgoing contiguous cyclic ranges (the whole other list when overlap, otherwise those two disjoint ranges); equivalently add on both and subtract on overlap. Each cyclic range splits into at most two ordinary rank intervals. Deletion decrements analogously. The standard lazy range-add/min balanced sequence tree suffices for degree minima.

### Oriented gap loads

Maintain all oriented edge loads even if double pairs present, counting each orientation separately during that phase. Gap sequence contains point (x,c(x)), with x=rank of gap after vertex x, one gap per vertex (no duplicate seam record). When inserting at rank t>1, duplicate old gap t-1 into two adjacent gap records (one after predecessor, one after new vertex) with same old load; shift old ranks >=t by +1. If t=1, duplicate old seam load at new rank 1, shift every old gap rank +1, preserving seam after old last. If t=N+1 (append), normal split of old seam works. Empty/one-vertex cases use obvious zero-load bookkeeping. Why duplicate? The new vertex start only subdivides one gap; every previously oriented edge arc either spans the old gap (then spans both pieces), or spans neither. Existing orientation choices unchanged by insertion, including identical-start ties.

Now add new orientations' contributions:
- for outgoing length q_out ranks clockwise, the edge to successor h=1..q_out spans gaps after v and up to before that successor. At unwrapped gap rank x=t+j, j=0..q_out-1, load increases q_out-j.
- for incoming q_in predecessors, predecessor h steps earlier spans the h gaps from t-h up to t-1. At unwrapped gap x=t-j, j=1..q_in, load increases q_in-j+1.

Each expression is affine in unwrapped x. Split each rank range at seam if necessary, adjusting intercept by the translation of x modulo the new vertex count. A total constant number of affine shears on ordinary rank ranges. Incoming/outgoing both counted, even when an undirected edge has two orientations (their arcs are opposite directed circular routes, exactly partitioning the gaps). This is precisely the needed stored oriented load, queried only in no-double case.

Deletion reverses: determine incident orientations and subtract their affine ramps while old ranks valid, then coalesce the now equal adjacent gap loads before and after deleted vertex; remove gap after it and shift later gap ranks -1. If removing first vertex, predecessor is the old seam and the removed gap is rank 1; seam remains after old last, gets final shifted rank. Remove last vertex similarly. If no vertices remain, clear bookkeeping. No orientation of other remaining edges changes.

Use the optimized implicit affine hull (O(log²) per constant range edit, O(N) space) to maintain these rank points and their minimum. Two distinct smallest loads can be found by querying one minimizing gap i (O(log N) on root hull), then min on rank intervals [1,i-1] and [i+1,N] via O(log N) canonical subtrees and O(log N) min-y search each. Total O(log² N), cache their rank IDs. If double count>0 return cached delta; otherwise return min(delta,two-smallest sum), with exact descriptor singleton or pair of gaps. Actual witness cut defined by circular rank segment between those gaps. Global query O(1) from cache. Updates O(log² N) worst-case and O(N) space; no persistence or batch rebuild required, since all old rank points transform locally as above.

For N<2 use the no-nontrivial-cut convention. Full-circle arcs do not belong to a proper model with any strictly smaller arc; all full-circle arcs form complete graph, trivial. Unit arcs of length at least half circumference also form complete graph (a simpler special case).

## 5. Scope

The theorem includes proper circular-arc representations even if they are not unit representations. It is about supplied model edits preserving no proper containment, not arbitrary edge changes or recognition of such graphs. No assumption of arbitrary pair formula. The directed orientation is merely bookkeeping for circular gap loads and not a directed mincut objective.

As with other private research notes, a literature comparison is needed before claiming novelty. Static proper circular-arc recognition/representations are classical; this proof gives a simple global mincut characterization and connects it to the dynamic affine-hull primitive.
