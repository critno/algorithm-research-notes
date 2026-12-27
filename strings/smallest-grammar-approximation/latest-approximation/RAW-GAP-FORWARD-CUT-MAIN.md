# Synchronizing macro compression for the smallest grammar problem

Deterministic linear-time sublogarithmic approximation, consolidated proof (December 27, 2026). The entire construction uses one periodicity-aware macro parser, first at a constant scale and then at a larger scale. Short words use prefix/suffix tries, long periodic gaps use shared ordinary power rules, and the deterministic selector has only one local cost test with cumulative products. No weighted freezing, finite-field hashing, or separate recompression mechanism is needed. This mathematical research proof is not yet a published theorem.

## 1. Theorem and the actual algorithm

For a nonempty length-n string over a ranked integer alphabet, let g
be the minimum total RHS-symbol count of an ordinary acyclic straight-
line grammar (SLP). Put R=1+ceil(log_2(n/g)), interpreting n/g>=1
since a literal start of length n is always available. There is a
deterministic O(n) time word-RAM algorithm constructing an ordinary
SLP of size O(g R/log(2+R)). The algorithm needs only the overlapping
LZ77 phrase count z, obtainable in linear time on a ranked alphabet,
not g. The classical z<=g<=O(z(1+log(n/z))) implies
r=1+ceil(log_2(n/z))=Theta(R) for large r.

Choose a sufficiently large absolute integer tau0, a small fixed
c=1/10 (any fixed c<1/5), and in the main phase set

    tau=max(tau0,floor((2+r)^c)),
    B=C_B tau,
    b=ceil(C_b r/log(2+r)).

C_B and C_b are sufficiently large fixed constants. For large r,
B=Theta(tau), B^4=O(b), B^4 tau=O(b); any finite
bounded-r regime can use the fixed-scale algorithm below.
In burn-in use the same parser with constant tau=tau0 and the
corresponding fixed B. The number of burn-in stages is
L0=O(D_burn log(2+r)) with a sufficiently large absolute D_burn.

A visible macro parse is extremely simple. Rank the length-tau grams
of the current token word. Select periodicity-aware synchronizing
anchors by the exact weighted greedy priority order (section 2).
Each gap between successive anchors/sentinels becomes one ordinary
word or, if long and very periodic, two short fringes and one
canonical primitive power (section 3). Compile all distinct short
word requests by forward-only prefix/suffix trie cut (or literal spelling
in fixed-tau burn-in). Compile powers by sorted adjacent exponent
differences and a shared binary power table. This produces a shorter
word of ordinary grammar nonterminal handles. In the main phase
there are M=O(r tau³) actual histories; each executes just ONE macro
parse per stage, selected by a one-test cumulative product rule
(section 8). Return the least-cost actual grammar.

    z <- LZ77_count(T); r <- 1+ceil(log_2(n/z))
    W <- ranked T; G <- empty grammar
    repeat L0 stages (or O(r) when r is bounded):
        if |W| <= z or |W| is a fixed tiny constant:
            return G with literal start W
        weight all anchors equally
        gap_names <- MACRO_PARSE(W, fixed tau0, greedy priorities)
        W,G <- compile(gap_names, short words literal, adjacent powers)
    initialize M identical actual histories (W,G), endpoint maps L=U=id
    initialize cumulative template products to 1
    repeat b stages:
        refine old endpoint template classes by current maps
        for each history h:
            form weighted scores from persistent products
            average hidden trim D over tau+1 choices
            order gram priorities by exact weighted greedy resolution
            choose D minimizing the actual weighted surrogate score
            gap_names <- MACRO_PARSE(h.word, main tau, chosen priorities)
            h <- compile(gap_names, forward dictionary cut, adjacent powers)
            update current endpoint maps and cumulative products
    append literal residual starts; return least-size actual SLP

The hidden optimal grammar, its trims and power sources are comparison
objects only. D has no effect on the visible macro parse, but updates
the analytical endpoint maps of a history. The deterministic operations
use only the known word, ranks, intervals and weights of enumerated
templates. Section 9 proves fixed-scale burn-in using exactly the same
macro parser; it does not appeal to another grammar approximation
theorem.

## 2. Periodicity-aware anchors and exact weighted priority order

We use Kempa--Kociumaka, "String Synchronizing Sets: Sublinear-Time
BWT Construction and Optimal LCE Data Structure", STOC 2019,
arXiv:1904.04228, Construction 8.1, Lemma 8.2, Fact 8.7,
Lemma 8.8 and Fact 8.9. Let W be the current token word, length m.
All intervals are half-open and positions 0-based. If m<2tau, there are no real anchors; parse the single whole
short gap and continue (all nonstart retained intervals die).
Otherwise compute exact equality classes a_j of all length-tau grams.

Q consists of gram starts whose least period is <=tau/3. C consists
of non-Q starts whose length-(tau-1) prefix or suffix has least
period <=tau/3 (KK19's boundary set B, renamed C). Both predicates
depend only on gram content. Ignore Q classes, give C classes higher
priority than other classes, and use any strict total order of
classes within each category. Fix the order of C classes by their
exact rank. A legal anchor i, 0<=i<=m-2tau, is selected precisely
when the minimum eligible class among gram starts [i,i+tau] occurs
at an eligible endpoint i or i+tau. If no class is eligible, it is
not selected. Identical class occurrences share priority; distinct
classes always have different priorities. Thus anchor status
depends only on W[i,i+2tau). KK19 Lemma 8.2 gives

 anchor-free [a,a+tau) iff W[a,a+3tau-1) has least period <=tau/3,

for valid a. This holds for every chosen strict class order. Add
sentinels 0,m for gap parsing only.

The following local control is essential. The proof of KK19
Lemma 8.8 gives at most two C starts in each interval of length
ceil(tau/3); an anchor whose window meets C must have a C endpoint.
Thus there are O(|I|/tau+1) such anchors in any I, irrespective
of C order. In a window with no C, Fact 8.7 implies either all
grams Q (no anchor), or all non-Q. In the latter case equal gram
starts are spaced more than tau/3 apart (else small period), so
there are Omega(tau) distinct classes in that window. Under a
uniform random ordering of ordinary classes, the probability that
an endpoint class is first is O(1/tau). For any fixed interval I,

    E #anchors in I <= C_0 (|I|/tau+1).                      (1)

For a union of c fixed intervals of total length L this is
C_0(L/tau+c). These expectations are exact comparison probabilities
and no random choice is made in the final algorithm.

### Exact weighted greedy priority lemma

For any given rational weights w_i (in our application nonnegative)
on legal anchor indicators A_i, choose an ordinary-class order with
weighted sum <= its uniform-order expectation. Windows meeting C
or wholly Q have already fixed indicators. For every remaining
window i let S_i be its set of distinct ordinary classes, E_i the
set of its one or two distinct endpoint classes. Conditional on
no class from S_i having been placed so far, its expected indicator
is |E_i|/|S_i|. Once the first such class is placed its indicator
is resolved forever. The change in conditional weighted expectation
if class a is placed next is

    Delta(a)=sum_{unresolved i:a in S_i}
               w_i (1[a in E_i] - |E_i|/|S_i|).

Summing Delta over remaining classes yields zero. Take any class
with Delta<=0, assign the next priority, resolve its incident
unresolved windows and remove each resolved window's contribution
from every class therein. This does not increase conditional
expectation. Finish by assigning all classes. The incidence lists,
initial scores and withdrawals have O(m tau) total entries/updates;
an active list of nonpositive scores gives O(1) exact-arithmetic
list operations per change. Repeated classes are de-duplicated
within each window. Exact gram ranks and short periods can be
computed naively in m poly(tau) work after burn-in; no advanced
period implementation is needed.

The crucial difference from enumerating low-support hash seeds is
that the ensemble in section 8 supplies a weighted linear objective
directly to this lemma. There is no graph coloring, finite-field
hashing, collision error, or seed enumeration. 

## 3. Canonical long-gap parse

Each gap G=[a,b') between consecutive visible anchors (or
sentinels) is an exact substring of W. If |G|<=C_g tau,
make one ordinary token. Otherwise, for every starting position
i from a+1 through b'-3tau, the window [i,i+tau) is anchor-free;
it is valid (i<=m-3tau), so W[i,i+3tau-1) has least period
<=tau/3. Consecutive such substrings overlap in >=3tau-2
positions. By Fine–Wilf their shortest periods coincide:
a long overlap inherits both periods; their gcd is a period,
and since overlap contains at least a few copies of each
primitive root, neither shorter common divisor can occur
without contradicting that root's primitivity. The union
therefore has one period p<=tau/3. In particular the safe
core W[a+1,b'-2tau) is periodic with primitive period p
(provided C_g is a large enough constant). This conservative
core choice works at both sentinels even when no actual anchors
exist in the text. It is not necessary to extend to a maximal
periodic run outside the gap.

Let beta be the lexicographically least cyclic rotation of
a length-p root from that core, with respect to old token ranks.
The root is primitive, so its p rotations are distinct,
and phase uniquely determines the first position in the core
with the canonical rotation. Trim <p positions from its left,
and <p from its right, obtaining the maximal aligned power
beta^k inside the core. Its raw interval P is within O(tau)
of both gap ends. Both fringe words (gap enlarged relative
to safe core plus alignment remainders) have length O(tau).
All this depends only on the actual gap word, not its occurrence
or its external neighboring contexts.

Choose the original gap-length cutoff C_g sufficiently large that
any longer gap has aligned power raw length kp>=C_P tau, after
its O(tau) fringes. Here C_P is the fixed threshold specified
in section 5. Emit each nonempty fringe and the fresh special
power (batch,beta,k). Thus there is just one visible gap-length
threshold, all requests have length <=B=C_B tau, and k>=2.
A fringe ordinary token is named by its exact word
(with fresh batch/kind namespace). Different gap occurrences
with the same word give exactly the same token sequence; all
special powers with the same beta,k have the same name even if
their fringes differ. All new tokens are nonempty old substrings.
There are at most 3 tokens per gap, so expected visible length
<=3(E|anchors|+1)<=C m/tau+O(1).
The power base beta has length p<=tau/3 and its actual first
copy inside P is a short request. Ordinary tokens length<=B.
A singleton may retain its old output handle, but the formal
history marker of a special power is fresh. Names are content/
tuple ranks, no probability of equality error.

Implementation can compute periods by linear algorithms or naive
O(poly(tau)) per local query after burn-in; periodic core root
determined by its first 3tau tokens; compute least rotation by
naive comparisons or standard linear rotation algorithm.
Scan actual block words or their requested fringes/base; total
input read per parse <=O(m poly(tau)). No expansion beyond
the explicit current word is required.

## 4. Comparison intervals, one cost test, and short words

Binarize any optimum grammar into O(g) variables and at most two
reference slots per variable (split long RHS lists into binary
concatenations). Discard unused variables and inline terminal,
singleton and alias children so each remaining initial nonstart
owner has at most two slots, flush with its respective extreme
ends, and O(1) explicit literals; a missing slot leaves a short
explicit exterior. This skeleton is used only to prove bounds.
After burn-in it still has O(g) residual variables/slots and
explicit cap H_0=O(log r) (section 9); normalize dead/alias
variables and singleton literal children at that boundary.
Every ensuing stage uses this fixed normalized skeleton.

### Hidden interval geometry

At a stage take a common analytical trim integer D in [tau,2tau].
A nonstart old interval [l,r') keeps the interval from first real
anchor >=l+D to last real anchor <=r'-2tau-D. Declare it dead if
missing or non-increasing. Start keeps the whole word. The new
endpoints depend on contexts wholly inside the old interval, and
the two endpoint maps are independent and monotone. Thus equal
old owner words keep equal new words; surviving children are
contained in the parent; retained boundaries are whole gap
boundaries and no global token crosses them. No parent material
enters a child. Flush extreme endpoints stay flush (both make the
same search); nonstart intervals strictly shorten in token length
and dead slots never return.

A removed side is O(tau) positions next to its old endpoint
plus at most one additional anchor-free stretch, contributing
only O(1) more new tokens. If a child dies there are at most
one real anchor between its cutoffs, so its old word is covered
by two such endpoint bands and O(1) middle gaps. This means a
long gap meeting a surviving child's removed side in length
>>tau is unique there and covers that margin except O(tau).
A dead slot meets only O(1) long gaps. These geometric facts
will also be used for periodic sources (section 5).

Let s be an old owner's explicit token count. It is the part
of that old interval not covered by its still-live child slots.
For a nonstart, read the original endpoints in the initial
coordinate system as [a,b), left child [a,d), right child
[e,b). In the current word their coordinates are
[L(a),U(b)), [L(a),U(d)), [L(e),U(b)), where L/U compose the
chosen stage maps; absent slots allowed. Because the outer
child ends are flush, the old explicit piece is a clipped
central interval. The start is exceptional, with up to three
explicit pieces around its two child slots.

The crucial inner-band bound is independent of the far outer
endpoints. Consider a live old left child [l,d'). The parent's
new left search equals its child's even if that child dies.
Let u be the child's candidate last anchor <=d'-2tau-D
(with zero cap if missing). If the child survives, only the
right removed margin can become new parent explicit material,
inside [u,d'). If it dies, its candidate new left is >=u,
and the parent uses this very same left endpoint. Any retained
part of the dead child is again in [u,d'). Apart from anchor u
itself, every anchor in [u,d') must be after d'-2tau-D>=d'-4tau.
Hence this entire contribution is at most three times the
anchors in the FIXED band [d'-4tau,d') plus O(1) boundary/
anchor-free gaps. Mirror for the right child [e',r'): use
[e',e'+2tau) plus O(1). Clip to the legal anchor-start domain.
The far outer endpoints are irrelevant. Start does not trim,
so use both endpoint bands of every existing child, and
O(1) extra middle gaps in the dead case.

A gap intersecting an old explicit piece contributes at most
three tokens per anchor in that piece plus O(1) boundary tokens.
Consequently the true new explicit count s' is bounded by

    W_X=C_0+3 (#anchors in old explicit pieces
                    + sum #anchors in applicable fixed bands).

Here C_0 is a sufficiently large absolute constant, old dead
owners have W_X=0, and for a live zero-slot nonstart with
s<=4tau take W_X=0 (the two cutoffs make a nonempty new interval
impossible). All bands and intervals are known from old state,
independent of chosen anchors and D. Equation (1) gives
E W_X<=C_1 s/tau+C_2 under uniform ordinary priorities. Also,
pathwise s'<=s+C_3 tau: new explicit tokens meeting old explicit
positions are disjoint, and others meet the bounded bands or
the extra O(1) gaps. Thus over b stages every state has
s<=H=H_0+C_3 b tau=poly(r), and all needed short central
endpoint gaps are of the same order (section 8).

### A single cost potential

For a fixed state set I=1 for a live nonstart unary owner
with positive explicit exterior, Z=1 for a live zero-slot
nonstart. Define low=I or Z and U=low*s+C I, with C an
absolute integer. Zero exterior unary states are flush with
their single child on both sides, so they cannot regain
positive exterior while that child survives. A state entering
positive U from a state with U=0 must lose an original slot;
there are at most two such losses per owner per history.

For I=1 and s<=J (J a fixed absolute constant), let F_X(D)
count anchors between the two shifted search cutoffs on the
nonflush side. For left exterior [l,l+s) the interval is
[l+D,l+s+D); for right exterior [r'-s,r') it is
(r'-s-2tau-D,r'-2tau-D]. Set F=0 otherwise.
If positive-unary persists, the two kept boundaries differ
and this count is at least one. Under common uniform D,
each anchor can be counted in at most s of the tau+1 shifts.
By (1) on their union interval of length <=tau+J+O(1),
E F<=O(J/tau). Define

    Y_low=low*W_X+C(1[positive unary and s>J]+F_X(D)).

If the owner is currently low, then U'<=Y_low, since its
new size is at most W_X, and the extra C is needed only if
positive unary persists. In a non-low state Y_low=0 and any
new positive U is a slot-loss entry E_X<=s'+C. In general,
U'<=Y_low+E_X, with E_X otherwise zero. For the start and
dead owners U=Y_low=E_X=0.

Choose C>=24C_2, J>=24(C+C_2), and tau0 large enough that
C_1/tau<=1/24, short-unary E F<=1/24, and C_2<=s/24
when s>4tau. Then E Y_low<=U/12: long unary pays s/24+
C_2+C<=s/12; short unary pays <=s/24+C/12; zero slots
either die or pay <=s/12. All are comparison expectations.
Let Lambda=B^2, and use the single local cost potential and
single upper test

    V=s+Lambda U,                 Y=W_X+Lambda Y_low.

Pathwise and in comparison,

    V' <= Y + Lambda E_X,         E Y <= V/12+C_2.          (A)

All surrogates Y lie in [0,Q] for an integer Q=O(Lambda H),
and are affine linear functions of anchor indicators for fixed
old state and D. The current-map grouping and cumulative
one-test selector (section 8) will prove

    sum over stages/owners mean V = O(g b),                 (B)

and also Lambda times the mean sum of each owner's maximum
explicit size O(gb). No second-moment or separate unary
exit estimates will be needed.

### Actual request dictionary

Fix a batch. Each actual short request comes from an ordinary token or the first beta copy of a selected power. Let m_q count the requests.

**Forward-only dictionary cut lemma.** For m short requests W_i, each of length L_i≤B, construct the exact prefix and suffix tries of the requests (the latter is a trie of reversed words). Choose parent-closed sets A (prefix nodes) and D (suffix nodes), excluding the free empty roots. Let p_i and q_i be the largest selected prefix and suffix lengths of W_i (0 if none). We can deterministically find a choice within factor 3 of the minimum of

    F(A,D)=2(|A|+|D|)+Σ_i max(0,L_i−p_i−q_i)

in O(mB²) time once the tries are built, using O(mB) words. Different occurrences of the same word or repeated letters are counted separately as request positions.

Make a source and sink. For each nonempty suffix node q, add s→q capacity 2 and infinite parent→child trie edges. For each nonempty prefix node p, add p→t capacity 2 and infinite child→parent trie edges. Empty roots are not graph vertices. For every request position j=1,...,L_i add a unit edge from its suffix node of depth L_i−j+1 to its prefix node of depth j; keep parallel requests separately. "Infinite" may be implemented by any number larger than the sum of finite capacities, but no infinite capacity is ever explicitly manipulated.

Selected suffix nodes are on the sink side, selected prefix nodes on the source side. Infinite arcs force exactly parent closure. Unit arcs cross precisely for uncovered literal positions. Thus finite cut capacity is F.

Instead of computing maximum flow, give every nonempty trie node remaining capacity 2. Scan unit cross arcs in any deterministic order. For an arc q→p, find a nonempty ancestor of q (including q) with positive remaining capacity and a nonempty ancestor of p (including p) with positive capacity. If both exist decrement their capacities and mark this unit arc saturated, else leave it unsaturated. This sends one unit along a legal forward s→suffix ancestor→...→q→p→...→prefix ancestor→t path. Let T be total sent; T≤minimum F.

After the scan find vertices reachable from s along only non-saturated **forward** arcs, deliberately ignoring all reverse residual arcs. The sink cannot be reached: a forward path would contain an unsaturated unit arc whose two ancestor capacities remain positive. Both were positive when that arc was processed (capacities only decrease), so it would have been saturated. Reachable suffix nodes are exactly those with some nonempty ancestor still positive; every unsaturated cross arc from such a suffix reaches its prefix endpoint and all its ancestors. Compute these two reachability sets by trie scans.

The reachable cut is finite and every crossing finite arc is saturated. Its suffix selection costs 2 per saturated s edge, its prefix selection costs 2 per saturated t edge, and its literal costs 1 per saturated cross arc. Each of these three sums is at most T because the feasible flow uses exactly one edge of each type per unit. Hence F≤3T≤3min F. Direct ancestor searches cost O(B) per unit edge, and final scanning O(mB). This proves the lemma.

Compile selected prefix/suffix trie nodes parent-before-child, using only ordinary concatenations of parent and existing token symbol (or two smaller existing handles); length-one nodes need no new rule. For each request take its longest selected prefix and suffix, shorten one by parent closure if overlap occurs, and concatenate their at most two nonempty handles with uncovered literal tokens. This gives exact output, an acyclic SLP, and total incremental RHS cost F+2m.

For the comparison, expand every old original reference slot whose
current length is at most B, keeping the definitions for analysis.
Each remaining displayed reference is long (>B), at most two per
owner. Let a_q count all displayed literal positions across owners.
A displayed literal position is retained if it lies within its
owner's final kept interval, and popped otherwise; let h_q count the
popped ones. Form analysis-only sets A_end and A_start of length-
at-most-B words ending and starting, respectively, at popped literal
positions. Together they contain at most 2B h_q distinct words.

A suffix of length <=B of a displayed owner whose last position is
popped belongs to A_end: if the endpoint is in a long child, the
whole suffix fits into that child, and is popped there by containment
of retained child in retained parent. Descend until reaching a
displayed literal endpoint. Acyclicity terminates; prefixes are
symmetric.

Descend each chosen request Q into any long child containing it
wholly, stopping at the first owner where none does. Q is a
subinterval of one actual final token. It is therefore wholly inside
or wholly outside that owner's final kept interval; it cannot cross
a kept endpoint. If Q meets a long child at the stopping owner, the
intersection is a proper prefix or suffix, all popped in that child:
Q also meets something outside the child, so otherwise the final
token would cross its retained boundary. The request cannot contain
a whole long child because |Q|<=B.

If Q is inside the owner's retained interval, its displayed
literal center is contiguous and retained; the at most two remaining
pieces are child suffix and prefix from A_end and A_start. If Q
is outside, all its displayed literals are popped. If there is a
left-child suffix, combine it with the encountered literal fragment
and anchor at its last popped literal (or inherit the child suffix
anchor if no literal). If there is a right prefix, use its popped
anchor; with no left portion the literal fragment can instead be
combined with that prefix and anchored at the first literal. A
wholly literal request uses either popped endpoint. Thus every Q is
P E S, where P in A_end or empty, S in A_start or empty, E charges
only retained displayed literals.

Each retained literal position (owner,coordinate) is charged by at
most one request: across all occurrences of that old owner the
uniform retained interval and final token name containing that
coordinate are identical. Requests index distinct end names and
use one occurrence each, including special powers. Thus total
literal center length <=a_q. For the comparison dictionary select every witnessed P's prefix ancestors and every S's suffix ancestors. At most 2B h_q distinct anchored words each add <=B trie nodes. Its uncovered literal cost is <=a_q. The forward-cut lemma therefore gives actual cost O(m_q+a_q+B² h_q).

### Total short-word cost from (B)

Every original slot strictly shortens while alive, so the sum
over its lifetime of lengths at which it is substituted
(<=B) is at most B(B+1)/2. Across O(g) slots,
sum a_q=O(S+gB²), where S=sum old explicit counts. These
substitution literals also account for O(gB²) possible popped
anchors. Among original explicit positions, start never pops;
a two-original-slot nonstart with both children surviving in
this stage retains every old central literal. All other
possible old popped anchors come from old low states
(positive unary or live zero-slot, at most U per owner) or
from two-slot owners in a slot-loss batch (at most that
owner's max explicit count, at most twice over its history).
Consequently (B) and the rare-size bound yield

    mean sum a_q = O(gb),
    Lambda mean sum h_q = O(g B^4 + gb)=O(gb).

Every distinct new end name is explicit in some residual
representative: otherwise descend a retained reference slot
containing it, and repeat until no child contains it.
Thus the number m_q of distinct requests is bounded by the
sum of new explicit counts. Since Lambda=B², summing the
dictionary cost O(m_q+a_q+Lambda h_q) gives O(gb). This
includes special-power base requests. The argument uses
only the ordinary word dictionary and comparison intervals,
not any protected-center forest.

## 5. Raw-length periodic source accounting

Fix C_m, then C_long>4C_m+10, then C_off,C_src as below. Choose C_L>=2C_off, C_S>=2C_src and C_P larger than 4C_long and C_L+C_S, in particular >=2C_S. All are fixed constants.

### Margin and source trace

A long margin is charged in raw units. A surviving child Y has a removed left or right margin of raw length m_Y, uniform over its actual occurrences in the old hidden grammar. If a selected power P meets this margin in length ell>=C_long tau, it is the unique long intersecting gap power on this side at that occurrence. In a left removed margin all anchors except its final kept anchor lie within O(tau) of the old left endpoint (before the shifted cutoff); mirror right. A gap with a long intersection therefore ends at the new kept-left anchor (or starts at the kept-right anchor), with its opposite boundary before/inside the small old endpoint band. Its aligned power interval differs from the gap by O(tau) fringes. Hence

    0 <= m_Y-ell <= C_m tau.                            (1)

Choose C_long>4C_m+10. All long associations across occurrences of the same Y-side cover a common interior of its raw old margin of length >=2tau, after discarding the O(tau) uncertain fringes. Since primitive periods <=tau/3, Fine--Wilf and canonical rotation imply that they have the same primitive p and canonical beta. This is an equality of cyclic roots, not an assumption that the boundary phases match; canonical rotation removes phase. Define the uniform positive exponent witness

    b0 = floor((m_Y-C_m tau)/p).

Then b0 p<=ell and

    0 <= ell - b0 p <= C_m tau+p = O(tau).              (2)

The witness is an exponent; use b0 p when charging actual literal counts.

Trace unchanged outward margin through an extreme surviving child if the old exterior is empty. Both old outer endpoints and their common analytical trim searches coincide, so the raw margin interval, length, beta, p and b0 stay identical along this chain. Stop at one of:
- extreme old slot disappears in this macro (exceptional source event);
- positive old exterior, both extreme owner and child survive, and their new relevant endpoints align (exceptional permanent exterior-clearance event);
- no extreme child, so entire old margin is explicit;
- positive old exterior and new owner/child kept endpoints differ.

Exceptional source events number O(g) over the whole history: each original slot can disappear once, and each positive exterior on a side can clear at most once while its corresponding extreme slot survives because coincident endpoint maps preserve the empty exterior forever; new exterior-side changes require one of the at-most-two original slot losses. Disappearing owner events are included; no new slots are introduced. Each source (owner,side,batch) gives at most one indexed (batch,beta,b0) root/baseline because its common long margin has unique primitive cyclic beta. If unchanged flush chain traces multiple witnesses to same source, they have this same indexed key and are one group.

In the nonexceptional case with differing endpoints, the removed margin raw length is at most the old explicit exterior length plus C_src tau. For left: owner kept-start is first anchor >=old owner left+D; child kept-start is first >=old child left+D. When distinct and the owner is earlier, its anchor precedes the child's cutoff (otherwise the child search would already find it), and the cutoff is at most D<=2tau after child old left. Right is symmetric, using old right-2tau-D cutoff and a <=4tau tail. If no extreme child, the bound holds with additive zero. Thus for a used nonexceptional baseline with raw b0 p>=C_S tau, choose C_S>=2 C_src so

    b0 p <= m_source <= old explicit exterior + C_src tau
                       <= 2 old explicit exterior.

Indeed the exterior length is at least m_source-C_src tau>=b0p-C_src tau>=b0p/2. Sum over distinct used indexed large-raw baselines. There are at most two source sides per owner per batch, and each old explicit exterior is charged at most a constant multiplicity. Therefore

    sum of nonexceptional used b0 p >= C_S tau <= O(S),

where this notation means the sum of the raw baseline lengths **restricted to those at least C_S tau**. The exceptional indexed baselines number O(g). We do not need any bound on the number/sum of nonexceptional very small raw baselines.

### Selected power classification in raw units

Select one creation per distinct actual special name (batch,beta,k), in the earliest old-rule topological order containing that new explicit token, and in one fixed actual occurrence of that owner. All such chosen raw P intervals in a fixed owner's old occurrence are disjoint because they are actual distinct final token intervals. Every actual end name appears in at least one explicit position of the retained hidden grammar (descend into a child if necessary).

**Class 1: O(g) exceptional targets.** If the selected P intersects any old child slot that dies this macro, charge to that loss. Such dead interval meets only O(1) long gaps: between its shifted cutoffs at most one real anchor, outside are two O(tau) endpoint bands; a special power gap is of raw length at least C_P tau, so each band contains only O(1) such whole gaps, plus O(1) gaps crossing its endpoints. The middle with at most one anchor contributes O(1). This argument counts also a special P intersecting just a small part of the dead old slot. Thus O(1) selected charges per slot loss.

Otherwise if P has long associations (intersection >=C_long tau) with both surviving old child slots, it contains the old central gap. At earliest creator the new fresh selected power name appears in the owner's new gap. No strict descendant contains that name in its kept word (otherwise an earlier explicit owner would exist). No parent material subsequently enters descendants, so their later token histories forever lack the marker. While both slots survive, a marker-containing token remains between them. A later two-long power would contain that marked old token name in its central portion and, since a long intersection >=C_long tau contains at least a full old-name period of length <=tau/3, would have to contain the same marked name in a child. This is impossible. Hence at most one selected two-long target per owner over the history; O(g). This is independent of any exponent cutoff.

**Class 2: direct old-explicit targets.** If not exceptional and has no long association, its at most two old-child intersections each have raw length <C_long tau. Thus

    raw |P|=k p <= d_exp+2 C_long tau,

where d_exp is the number of old explicit positions in P. Because |P|>=C_P tau with C_P>=4 C_long, d_exp>=kp/2. Disjointness of selected raw intervals in each owner/step gives sum_class2 kp<=2S. In particular the smaller exponent sum k<=kp is O(S).

**Class 3: one long association.** All remaining selected powers have exactly one long surviving margin witness b0. By (2) and the other intersection length <C_long tau, writing k=b0+delta gives an integer delta>=0 with

    delta p = k p - b0 p <= d_exp + C_off tau.           (3)

Sum d_exp over these selected requests <=S.

- Large **raw** offset: delta p>=L_raw=C_L tau. Since C_L>=2 C_off, (3) implies delta p<=2 d_exp; total of such raw offsets is O(S), and number of such requests O(S/tau).
- Small raw offset: delta p<L_raw. Then b0 p=kp-delta p >=(C_P-C_L)tau>=C_S tau, so every associated witness group has a large raw baseline. By the source trace there are O(g+S/tau) distinct such groups: exceptional O(g) and nonexceptional raw baseline lengths each >=C_S tau and total O(S). This is the needed group-count suppression; no sqrt K or exponent-size assumption is involved.

For a nonexceptional baseline of raw length b0 p<C_S tau, any target with raw length >=C_P tau must have (first and every) offset delta p >=(C_P-C_S)tau>=max(C_L,C_S)tau by choice of C_P. In particular delta>=b0, so its first baseline-power cost will be absorbed by the large offset. Exceptional baselines may be handled by the exceptional sum regardless of raw length.

## 6. Shared doubling tables without exponent suppression

For one (batch,beta) with at least one selected power, choose its maximum exponent M_beta. Its raw length M_beta p>=C_P tau gives a long interval. Decompose through arbitrary containing children, then at most two partial paths; stop short covered fragments (<2tau), and charge other explicit positions/short fully-covered incidences by a tau-length context starting or ending at the fixed old coordinate. That context lies inside beta^infty, uniquely determines canonical primitive beta, so each old explicit position can charge at most two beta over all selected groups per batch; each fully covered short slot dies and charges O(tau) length at most twice globally. Long fully covered pure variable values identify beta and die; their d_beta,e_beta charges sum O(g). For completeness, the initial descent and the two partial paths do not repeat a type on any one path. Each pure long type expands via at most two previous long types, and its local explicit and short-slot contributions total at most A_beta. Hence each pure expansion has length at most A_beta 2^{d_beta}; the partial paths use O(e_beta) such covered incidences and O(A_beta+tau) other tokens. Consequently,

    M_beta p <= C (A_beta+tau)(1+e_beta) 2^{d_beta},
    sum A_beta <= O(S+g tau),   sum d_beta,e_beta<=O(g).  (4)

 It only needs the selected maximum raw interval to have length >2tau, which our criterion ensures.
We next bound the **number N_grp of step/base groups** for which any doubling table is needed. Select one actual target per group. If class1, there are O(g). If class2, its raw length>=C_P tau and class2 raw sum O(S), giving O(S/tau). If class3 large raw offset, total such offsets O(S) and each >=C_L tau, again O(S/tau). If class3 small raw offset, map to its large-raw witness group; different step/base groups map to distinct (batch,beta,b0) keys, so O(g+S/tau) by the class analysis. Hence

    N_grp = O(g+S/tau).                                (5)



Take logs of (4), weakening M_beta p>=M_beta. The d/e and additive constants summed are O(g+N_grp). If A_beta>=tau, use log(A_beta+tau)<=O(A_beta log(2+tau)/tau). If A_beta<tau, log(A_beta+tau)<=O(log(2+tau)) and use (5). Thus total ordinary doubling RHS cost is

    O(g + (S+g tau) log(2+tau)/tau
        + (g+S/tau) log(2+tau))
     = O(g log(2+tau) + S log(2+tau)/tau).

This is O(g log(2+tau)+S), more than enough because tau grows polynomially in r and b>>log tau. The O(tau) terminal-fragment contribution is paid by the table-group count.

## 7. Ordinary adjacent-exponent-gap cost

For the actual ordinary compiler, build the doubling handles beta^(2^j). For positive gap d of binary length L, group h=max(1,floor(log_2 L/2)) bits into radix 2^h, bucket positions by nonzero digit value v, concatenate their doubling handles, repeat each bucket product v times by ordinary binary powering and concatenate all bucket products. Since every factor is a power of beta, regrouping is exact. The cost O(L/h+2^h(h+1)) is O(phi(d)) as below. Then for each (batch,beta), sort actual target exponents 0=k0<k1<...; compile adjacent positive gaps d_j=k_j-k_prev in O(phi(d_j)) additional RHS using grouped digits and its shared doubling table, append once to prior target. Recall phi(x)=1+log(1+x)/log(2+log(1+x))<=O(1+log(1+x))<=O(x) for positive integral x.

Class1 O(g) targets with sum k=O(n) cost O(g(1+R/log(2+R))) by splitting log(1+k) at sqrt R and using sum log(1+k)=O(gR) from concavity. Class2 total raw length O(S) implies sum exponent/gap cost O(S).

For class3 group analytically by (batch,beta,b0). First target cost <=O(phi(b0)+1+log(1+delta)), later actual gap <=difference from its preceding target in this witness group, regardless of other groups interleaving. All exceptional indexed baselines number O(g), and their sum b0<=O(n) by assigning each a distinct first target k>=b0; their phi total O(g(1+R/log(2+R))). For nonexceptional large-raw baselines b0p>=C_S tau, sum b0p=O(S), so phi(b0)<=O(b0)<=O(b0p) bounds all first baseline costs by O(S). Nonexceptional small-raw baselines are absorbed into the large first offset as above, using delta>=b0.

All large raw offsets delta p>=L_raw have total O(S). Since delta>=1, their additive/logarithmic offset/gap cost is O(delta)<=O(delta p), hence O(S). For each witness group with small raw offset, these small offsets form an initial increasing sublist of its targets. Each gap after the first is at most its same-witness preceding offset difference, so the actual gaps telescope to at most L_raw/p<=L_raw. The first offset charge aside from baseline is O(1+log(1+delta))<=O(L_raw), including delta=0. Therefore the entire small-offset gap cost per such group is O(L_raw)=O(tau), and their O(g+S/tau) count gives O(g tau+S).

Combine with the shared doubling tables:

    total ordinary selected power cost
       = O(g(1+R/log(2+R)) + S + g tau).               (6)

This is pathwise in one macro history. Since mean S=O(gb), tau=O(b), and b=Theta(R/log R), the same desired approximation size holds.  No extra exponent assumption is needed for actual power runtime: every selected k>=2, actual contraction charges sum k<=2n, and compiling adjacent gaps costs O(sum gaps)<=O(sum k), with standard dense rank/exponent sorting.


## 8. Deterministic selection and the aggregate cost proof

### Persistent product rather than restarting every stage

Let M be the number of actual histories; each executes one actual
macro parse in each stage, including tiny residual words (single
short gap, no real anchors). For one initial hidden template j,
stage q and history i, let Y_{qij} be the actual surrogate and
mu_{qij} its conditional uniform comparison expectation given its
current old state. Define the cumulative product

    P_j = product_{q completed, i} (1+(Y_{qij}-mu_{qij})/(2Q)).

Each new factor is positive >=1/2, conditional expectation exactly
one, and affine nonnegative coefficient in its current Y. The
fixed-grid factor inequality, with 0<=Y,mu<=Q, is

    log(1+(Y-mu)/(2Q)) >= (Y-3mu)/(3Q).

Indeed put x=Y/(2Q),u=mu/(2Q) in [0,1/2], write the log as
log(1-u)+log(1+x/(1-u)), lower bound by -2u+(2/3)x.
No division by per-template mu occurs, so all products' denominators
have common fixed grids (tau+1 factorial, trim average and 2Q);
across Mb factors their bit lengths are polynomial in r.
All exact score sums add only O(log n) bits.

### Persistent refinement of template groups

The initial nonstart template keys are the short central gaps
[d,e] (length<=H0), ordered outer endpoints a<=d<=e<=b, and original
missing-slot tags (missing left imposes a=d, missing right e=b).
Retain the accumulated overlay of endpoint-value class breakpoints
for **all current old-state maps used so far**, across all M histories
and previous stages. The initial partition uses only first-stage
old maps. When preparing a new stage, refine this partition by
the current old-state maps. Per fixed initial [d,e], each history
adds O(H) breakpoints on each side (FAR-or-exact mapped value).
For each initial gap, current left outer class is FAR if
L(a)<U(d) (left slot still live), otherwise exact L(a) in the
short gap [U(d),L(e)], and mirror right. Ordered initial
endpoints and monotonicity exclude any other values. This class
information specifies the old clipped explicit interval, live
slot tags, fixed inner bands, and, for short unary, the critical
cutoff interval, by section 4. The cumulative overlay gives
O(M b H) classes per side; at most n' poly(r) total Cartesian
classes. The start can have initial short outer literal margins:
enumerate its two possible slot ranges by central gap of length
<=H0 and initial prefix/suffix lengths <=H0, O(n'(H0+1)^3)
candidates (one-slot takes only two short outer lengths; zero-slot
one candidate). Each root candidate is concrete, with root [0,m)
and current child endpoints obtained from its L/U maps; all old
explicit pieces and both endpoint bands known. Only the true root
is used in the analysis. This fits the same polynomial class bound.

Within each class all previously used old-state tests and their
comparison expectations agree for each history, since previous
classes were not merged. Thus its cumulative product is constant.
On refinement, simply copy the old class product into each new
subclass. Each old class splits into at most (O(MH)+1)^2=poly(r)
new subclasses in one stage. The sum of products can therefore
increase by at most a polynomial-in-r refinement factor per stage.
This does NOT create factors for all O(n'^3) endpoint tuples; the
number of accumulated breakpoints is polynomial per central gap,
and an inherited product is copied once per listed new subclass.
The sum still starts <=n' poly(r); fixed b=O(r/log r) stages give
total possible refinement inflation poly(r)^b=2^{O(r)}.

### Global contraction and actual greedy choice

At a stage after refinement let P=sum_j P_j be its current product
sum, positive. Add coefficient P/(eta * old mean visible length)
times the new mean global surrogate 3+3#anchors, with eta a small
inverse-polynomial rational (say eta=1/tau^2). The nonempty text
ensures old mean>=1. Conditional expectation at stage start equals
P plus coefficient times the comparison global mean. Fix histories
one at a time via the exact weighted priority order and then best
D. The yet-unfixed factors average to one; earlier persistent
products are fixed positive coefficients. Taking partial expectation,
all nonconstant terms are a nonnegative weighted sum of current
Y and global anchor surrogate. The same interval weights and exact
greedy rank resolution apply: compute each exact comparison
mu by prefix sums of anchor probabilities (fixed C/Q cases or
|E|/|S|), average the weighted critical cutoff intervals over
D, and use difference arrays for the sum of all intervals. Once
priorities fixed, enumerate the tau+1 D values for the best
actual weighted score. Execute one actual parse and update maps.

After actual choices, global surrogate mean is at most comparison
mean+eta*oldmean (because actual product sum is nonnegative).
This gives original geometric length contraction O(1/tau), plus
O(1), over b stages. Also the actual product sum itself grows by
at most 1+O(1/eta)=poly(r) in that stage. Combined with refinement,
the final cumulative sum of products is <=n' poly(r) 2^{C_0 r},
for a fixed C_0 (large r; bounded r uses fallback).

### Cumulative bad-class bound

A final class whose cumulative mean over histories violates

    sum_q mean_i Y_{qij} <= 3 sum_q mean_i mu_{qij} + b       (B)

has product P_j >= exp(M b/(3Q)). Choose

    M = ceil(C_4 r Q / b) = O(r Lambda tau),

with sufficiently large fixed C_4. Here H=O(H_0+b tau)=O(b tau)
for the large-r parameter range. The product threshold beats
the 2^{C_0 r} inflation and n'/z<=2^r by an arbitrarily large
fixed exponential margin. The apparent dependence of C_0 on
M causes no issue: refinement's log factor depends only on
log M=O(log r)+log C_4, so for large r a fixed chosen C_4 and
then larger bounded-r cutoff suffice. The number of bad final
template classes is <=z/poly(r). Here is the interior-cut injection: choose one occurrence of
each hidden normalized owner in the initial residual derivation
tree. For a two-slot rule use its internal operand boundary d;
for one slot use the cut at that slot's explicit exterior; for
zero slots use an internal literal cut (singleton aliases
removed). Cuts of distinct occurrences are distinct: disjoint
occurrences have disjoint interior cuts, and descendants lie
inside a single operand of an ancestor whereas its chosen cut
is an operand boundary. Each initial pair [d,e] and original
slot-tag type thus identifies at most a constant number of these
chosen owners; root is separate. Consequently the number of
actual hidden owners in bad cumulative classes is at most a
constant multiple of the class count.
The maximum cumulative test error per owner is O(bQ); hence
total bad-test error O(g) by choosing the fixed exponent margin.
The good classes' additive b in (B) sums to O(gb). This is
cumulative error over the entire history ensemble, not a per-stage
local guarantee. Such an aggregate bound suffices for the next
telescoping argument.

All selector work is n' poly(r); no priority seeds.

### Joint telescoping without any second moments

Let sums below be over all stages and hidden owners, averaged
over actual histories. Define A_X=sum_q s_{q,X}, M_X=max_q s_{q,X}
for a fixed owner/history. The geometric cap s_{q+1}<=s_q+C_3 tau
implies

    M_X <= O(H_0+tau+sqrt(tau A_X)),

by looking back floor(M_X/(2C_3 tau)) stages from a large maximum.
Those stages have s>=M_X/2 and enough exist because initial
s<=H_0. Sum over the original O(g) owners/histories and use
Cauchy--Schwarz:

    sum mean M_X <= O(g(H_0+tau)+sqrt(g tau sum mean s)).
                                                               (C)

Each positive entry E in (A) happens on an original slot loss,
at most two per owner, and E<=M_X+C. The old explicit size in a
two-slot owner's slot-loss batch also <=M_X, at most twice.

From (A), cumulative inequality (B), and total rare-test error,
adding initial V values gives

    sum mean V <= (1/4) sum mean V + O(gb)
                   + O(g Lambda H_0) + Lambda sum mean E.

Use (C) and s<=V:

    Lambda sum mean E
      <= O(g Lambda (H_0+tau+C)
             + Lambda sqrt(g tau sum mean V)).

By elementary Young / AM--GM, the square-root term times its
absolute constant is <=(1/4) sum mean V + O(g Lambda^2 tau).
Our parameters B^4 tau=O(b), Lambda=B^2, H_0=O(log r), imply
Lambda^2 tau=O(b) and Lambda(H_0+tau+C)=O(b).
Thus

    sum mean V = O(gb).

This simultaneously proves mean sum s=O(gb) and
Lambda mean sum U=O(gb); no separate count moments, exit count,
or per-stage concentration is necessary. From (C) again, Lambda sum mean M_X=O(gb). These are exactly
the aggregate bounds (B) used in section 4. Sections 4–7
complete the size proof.

## 9. Fixed-scale burn-in and worst-case linear time

Use the same exact synchronizing macro parser with sufficiently large CONSTANT
tau0, B=C_B tau0 constant.
Use all anchor weights equal to one; the exact greedy priority
order achieves total anchor count <=uniform comparison
expectation. Thus visible length m'<=3(#anchors+1)
<=C m/tau0+C'. For m above a fixed threshold, choose tau0
large so m'<=m/2. Otherwise finish with literal residual start.
The initial binarized grammar has O(g) slots and O(1)
explicit size per owner; use analytical D=tau0 throughout. For any number L of
such stages, the upward cap s'<=s+C tau0 gives pathwise
S=O(g(L+1)^2), and every distinct new name is explicit in
some representative. The constant B bounds every short request, so spell it literally.
Total short-word cost O(g(L+1)^2).
All periodic source/accounting lemmas of sections 5–7 are
pathwise for each fixed tau, with no moment or selector
hypothesis, and apply unchanged to these constant parameters.
Their power compile bound (6) is
O(g(1+R/log(2+R))+S)=O(g R/log(2+R)+g(L+1)^2).
This includes arbitrarily huge initial repetitions and does
not spell them literally.

For large r use L=L0=O(D_burn log(2+r)) stages, so the
burn-in cost O(g R/log(2+R)+g log²(2+r))=O(g r/log(2+r)).
The word shrinks geometrically and all constant-tau parse
work is O(m) per stage: exact fixed-length gram ranks and
short-word ranks by constant-pass integer sorting of dense
token ranks; short periods/rotation by bounded scans; greedy
rank scores have constant common denominator (fixed tau)
and O(log n) bits; the incidence lists have constant degree
per position. Actual gap/power sorting uses dense ranks and
exponents <=m, and power construction costs O(sum requested k)
by sorted adjacent gaps. Therefore total fixed-scale work
O(n). If residual m<=z or tiny, finish with literal start.
Otherwise residual length n'<=n/(2+r)^D_burn. The remaining
comparison grammar uses O(g) original slots and explicit
cap H_0=O(log r). Remove dead variables; inline singleton
literal children (at most two per owner), and bypass unary
aliases with identical kept values. These analysis-only
normalizations preserve extreme flush property and the
explicit cap; the main phase's selected representative
occurrences are chosen in this residual derivation tree.
The start may have short external explicit margins, all
covered by H_0.

If r is a bounded constant, simply run the same fixed-scale
algorithm O(r) stages until m<=z or tiny, with geometric
contraction and cost O(g r²+g R/log(2+R))=O(g).
This proves the bounded-r regime with no alternative
compression algorithm.

For large r the main phase uses tau=r^c as in section 1.
Exact current gram ranks and Q/C predicates, incidence
lists and weighted greedy order, canonical gaps and name
ranking use m poly(r) word work by dense integer sorting
and bounded scans. Ordinary word tries process only actual
requests (disjoint raw occurrences, total input lengths
O(m)); no unbounded log n factor is needed. Products and
template coefficients have poly(r)+O(log n) bits and can
be manipulated in poly(r) word operations; there are M=
poly(r) histories and b=poly(r) stages, and cumulative
old-state partitions n' poly(r) total entries. Ordinary
power compiler runtime is O(sum requested k) per history,
at most O(n') over the postburn stages because each power
saves at least k-1 visible tokens. Thus all postburn work
is n' poly(r), with a fixed polynomial exponent independent
of D_burn. Choose D_burn larger than that exponent (its
constant scales H_0 but does not increase polynomial degree).
This proves worst-case O(n) time. Exact overlapping LZ77
preprocessing on ranked alphabet is the standard linear-time
suffix-array/LPF operation; no other approximation theorem is
needed. All emitted rules are ordinary SLP concatenations,
and actual output reconstructs T exactly.

## 10. Scope

The classical KK19 anchors are used as grammar macro steps; canonical
periodic source charging, retained/popped dictionaries, fixed inner-band
linear surrogates and cumulative weighted rank selection are the main
new ingredients. Earlier weighted and finite-seed proofs are fallbacks.
Structural stress tests and practical single-history experiments are
separate; they are not a full implementation of the asymptotic ensemble.
