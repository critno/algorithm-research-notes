
# Succinct all-pairs edge connectivity on binary-multiplicity twin blow-ups

Private companion to ALL-PAIRS-SCORE-MINCUT-ORACLE.md.

## Theorem
Start with a k-element poset P. Replace element v by K_v>0 distinguishable clones, where K_v is encoded in binary. Each class is either a chain (independent twins in the incomparability graph) or an antichain (clique twins). For distinct base elements v,w, every clone of v lies below every clone of w exactly when v<w in P. Otherwise all cross clones are incomparable. This determines an unweighted graph on N=sum K_v vertices, which can be exponentially larger than the input. Suppose weighted predecessor/successor counts
 P_v=sum_{u<v} K_u, Q_v=sum_{u>v} K_u
are supplied. In O(k log(k+2)) arithmetic/comparison time and O(k) words preprocess an exact mincut value oracle between any two INDIVIDUAL clones (specified by base and within-class index), with O(log(k+2)) query time. Return a compact threshold-plus-terminal-exceptions descriptor; expanding it by clone ranges in each class takes O(k), or by individual vertices takes O(N). Arithmetic on O(log N)-bit words with constant-factor wider products suffices. This does not expand the graph and does not assert the same answer for cuts constrained to keep each whole class together.

The weighted counts can be computed from a permutation representation of the base poset by weighted orthogonal dominance counting in O(k log k), or from interval endpoints by weighted sorted prefix sums. The oracle itself applies to arbitrary posets given these counts.

## Clone scores and degrees
The expanded graph is a unit incomparability graph, so the earlier score theorem applies without alteration. A chain class of size K has clone j in [1,K] with p=P_v+j-1, q=Q_v+K-j. Its score is
 x_{v,j}=N+p-q=N+P_v-Q_v+2j-K-1.
This is an arithmetic progression of step 2. Its degree, independent of j, is N-K-P_v-Q_v. An antichain class has common score x_v=N+P_v-Q_v and degree N-1-P_v-Q_v. When N=1 no distinct pair exists.

## Compress h
The earlier theorem needs the integer function
 h(z)=z^2+sum_{all clones c} min(0,x_c-2z), z=0,...,N.
For an antichain class use K min(0,x_v-2z), which has one breakpoint.

For a chain class write first score a=N+P_v-Q_v+1-K, scores a+2j with j=0,...,K-1. Count active negative terms by
 r(z) = clip( ceil((2z-a)/2), 0, K ) = clip(z-floor(a/2), 0,K).
Indeed a+2j<2z iff j<(2z-a)/2; ceil counts those j at least zero; at exact equality excluded term is zero anyway. Its total contribution is
 r(z)(a-2z)+r(z)(r(z)-1).
Here r is 0, an affine integer function z-floor(a/2), then K, with just two breakpoints. Thus on the integer z range this contribution is piecewise quadratic, and h itself is a quadratic polynomial on each of O(k) intervals. Sort and sweep all class breakpoints and sum coefficient differences at interval boundaries. This takes O(k log k); ties and clipping to [0,N] are straightforward. Use either adjacent interval including boundary since the piece formulas coincide there. Values and coefficients have polynomial magnitude in N; evaluation uses suitably wide integer arithmetic.

## Query
For each polynomial piece, precompute minimum and argmin of h(z)+Cz on its integer z interval, separately C∈{-2,0,+2}. A quadratic with nonpositive leading coefficient has minimum at an endpoint (constant case arbitrary), and with positive leading coefficient check the one or two closest integers to its vertex, clamped to the interval. Build a range-minimum data structure over piece minima. Therefore any restricted integer-z interval min of h(z)+Cz is evaluated in O(log k) by locating two endpoint pieces via binary search, partial-piece quadratic min and whole-piece RMQ. Empty intervals return +infinity.

Compute two queried individual clone scores and degrees in O(1). For a=min(x_s,x_t), b=max(x_s,x_t), evaluate
 lambda=min{d_s,d_t,
 a+min_{2z<a}(h(z)-2z),
 min_{a<=2z<=b}h(z),
 -b+min_{2z>b}(h(z)+2z)}.
This is precisely the earlier all-pairs theorem. The winning integer z is available. A singleton candidate gives its singleton shore, or complement. Otherwise use ordinary threshold shore x_c<2z with terminal of smaller score forced into it and larger forced out (ties as earlier theorem). For each chain class the selected clones form a prefix of length r(z); antichain class either all or none, plus at most two specified individual terminal exceptions in the full graph. Reporting class intervals takes O(k).

## Optional compressed path-value representation
The Steiner path value-tree representation from the original score theorem uses g(q)=min_z [h(z)+|2z-q|] on q=0,...,2N. It too admits O(k)-piece implicit representation. On q between two successive doubled z-boundaries, contributions from all earlier z-polynomial pieces are one line of slope +1 (prefix min of h-2z); all later pieces one line of slope -1 (suffix min of h+2z). For the one local piece split at floor(q/2),ceil(q/2). The minimum of each quadratic h±2z is realized at a fixed vertex-nearest integer clipped to bounds, or at an endpoint if concave/linear. Thus, for each parity of q, the local optimum is the minimum of O(1) candidate degree-at-most-two polynomials, each valid on an interval (constant clip breakpoints). Their lower envelope has O(1) pieces because pairwise polynomial differences have degree <=2. Sweep prefix/suffix minima and solve polynomial comparisons at integer q to express g in O(k) pieces (one can use O(log N) binary search per constant-degree breakpoint to avoid exact irrational roots). Hence an implicitly exponential Steiner path, with edge weight min(g(q),g(q+1)) and individual clone leaves at their AP score coordinates capped by degree, has a succinct real/arithmetic description. The RMQ oracle above does not require this additional construction or its possible logN factor.

## Limitations
A cut in the expanded graph may split a twin class. In particular the result is NOT the weighted vertex-product graph mincut with terminals forcing their classes intact. For the minimum over all retained individual terminals, the earlier extreme-score/min-degree corollary applies directly if the retained classes/ranges are specified, since only their score extrema and lowest degree are needed. There is no public novelty claim before checking succinct graph and blow-up cut literature.

