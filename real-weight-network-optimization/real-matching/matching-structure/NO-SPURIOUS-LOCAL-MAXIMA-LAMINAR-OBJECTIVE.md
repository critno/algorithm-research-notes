# No spurious local maxima in the fixed-price laminar completion objective

This supplements FIXED-VERTEX-PRICE-LAMINAR-COMPLETION.md. The scalar objective is nonconcave and can have strict suboptimal coordinate-wise maxima, but *every actual local maximum in the full n-dimensional real domain is global*. This is an existence theorem for improving directions, not an efficient direction oracle or iteration bound.

## Setup

On a critical odd n-vertex graph work in the internal odd-set dual convention: arbitrary real y and nonnegative z on all odd sets, including root after choosing its gauge. Domination requires y_u+y_v-sum_{B containing u,v} z_B <= c(uv). For each root v, the lower bound from any such certificate is

  L_v(y,z)=sum_{u!=v} y_u - sum_B k_B z_B,   k_B=(|B|-1)/2.

This inequality holds as each near-perfect missing v uses at most k_B edges inside B. The sum of root lower bounds is (n-1)sum y - n sum k_B z_B. For given y, the minimum penalty of feasible *laminar* z is C(y) computable by the previous theorem. Let F(y)=(n-1)sum y - n C(y).

The global maximum is sum U(v), attained by an optimal structured blossom dual (Gabow-Tarjan) after root gauge shift to z(root)=0.

## Uncrossing operation

Crossing means S,T overlap but neither contains the other. Write A=S\T, B=T\S, I=S∩T. Take δ=min available price of S,T. Decrease both by δ. If |I| odd, increase prices of I and S∪T by δ. Internal edge-coverage indicators satisfy χ_E(S)+χ_E(T)<=χ_E(I)+χ_E(S∪T), so domination preserved; k_S+k_T=k_I+k_union, so every L_v unchanged.

If |I| even, increase prices of A,B by δ and decrease y_u by δ for u∈I. For an edge, χ_E(S)+χ_E(T)<=χ_E(A)+χ_E(B)+#endpoints in I, so domination preserved. Here k_S+k_T−k_A−k_B=|I|. Hence L_v increases by δ if v∈I and unchanged otherwise. All replacement sets are odd nonempty; singleton prices irrelevant to edges but permitted, root allowed and nonnegative.

For later use note the crossing-potential sum z_B f(B), f(B)=|B|(n−|B|), decreases in either operation by at least 2δ. In odd intersection case decrease=2δ|A||B|>0. In even intersection case decrease=2δ |I| |V\(S∪T)|>0: n odd, A,B odd, I even, so outside nonempty (odd). Thus repeated uncrossing can be controlled by weighted operation volume, not integral prices.

## Stability of uncrossing relative to an existing laminar family

Let (y,z) attain C(y), and let (y*,z*) be global optimal structured dual. For small θ>0 form full feasible mixed dual ((1-θ)y+θy*, (1-θ)z+θz*). Keep old and new price labels separately even when same set. The old labels are laminar and constitute a skeleton, each positive old multiplier potentially decreasing but never increasing. New price total is initially θΣz*.

Phase 1: if any positive old S crosses positive new T, uncross using their labelled prices, and put both replacements in the new class. If an old price becomes zero, deactivate that old set from the reference skeleton permanently.

Claim: For every other active old R, at most one replacement set crosses R; if either does then T originally crossed R. Indeed R is nested with or disjoint from S. When R subset S, only intersection or S\T respectively can cross R, and lack of original crossing with T prevents either. When S subset R, only union or T\S can cross R; if T subset R they remain inside, if R subset T they contain R or are disjoint from R, and T disjoint R impossible since crosses S. When R disjoint S, only union or T\S can cross R; if T disjoint R they are disjoint, if R subset T they contain R, and T subset R incompatible with T crossing S. Cases R=S produce no crossing after replacement. This proves claim (including R containing or equal to S separately).

Thus Φ = Σ_new T z(T) · #{active old sets crossing T} decreases by at least δ per operation: old-cross count of the two replacements totals at most count(T)−1, and deactivating an old set only decreases Φ further. Initially Φ<=θ·(#old sets)Σz*. Total volume Σδ <=O(θ n Σz*). Old weights can lose only this much; new total can increase by at most δ per operation, hence remains O(θ n Σz*). All changes to y so far at most this volume in each coordinate.

Phase completion over arbitrary reals: choose a crossing pair maximizing min(old price,new price), if one exists. The operation volume sum is finite, so all coordinates converge if infinitely many steps (finite number of possible odd sets for this mathematical existence proof; variation per step O(δ)). The limit has no positive old/new crossing, otherwise a fixed crossing pair with both prices bounded below would trigger operation volume bounded below indefinitely, contradicting its finite sum. Feasibility and lower bounds preserved by continuity. Deactivated old labels are irrelevant; zero old prices in limit discarded.

Phase 2: keep old positive labels unchanged; uncross crossings between new labels only. All new sets are compatible with old skeleton. Uncross replacements remain compatible with that skeleton by same set-containment argument (now both operands compatible with old R; inspect disjoint/nested relations and use the fact operands cross). The total new potential Ψ=Σ_new f(B)z_B starts O(θ poly(n) Σz*). Every operation decreases Ψ≥2δ, so volume O(θ poly(n)Σz*). Use same maximum-min-price rule and compact limit argument if infinitely many uncrossings. The final positive family is globally laminar, prices nonnegative. y' satisfies ||y'-y||∞=O(θ·(||y*-y||∞+poly(n)Σz*)). Every individual L_v is at least its original mixed value, since uncrossing never decreases them.

Consequently

  F(y') >= (1−θ)F(y)+θ F(y*).

Indeed final laminar dual penalty might not be the minimum for y', but C(y') no greater than that penalty. If y is suboptimal, RHS>F(y). For arbitrarily small θ, y' arbitrarily close to y. This proves no suboptimal full-dimensional local maximum, and gives a stronger statement of simultaneous lower-bound nondecrease from the old certificate.

## Caution on algorithmic significance

The argument uses y*,z* only to prove improving directions exist; it does not know them or compute them. The uncrossing compactness proof is deliberately existential, not a polynomial-time uncrossing implementation on all odd subsets. It does not imply efficient local ascent, smoothness, convexity or a strongly polynomial weighted matching algorithm. The earlier K5 star example still gives strict coordinate-wise (not genuine local) maximum. Constructing a cheap joint direction using slack certificates / matching search remains open.
