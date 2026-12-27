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
c=1/256 (or smaller), and in the main phase set

    tau=max(tau0,floor((2+r)^c)),
    K=ceil((2+tau)^4),
    B=C_B K tau,
    b=ceil(C_b r/log(2+r)).

C_B and C_b are sufficiently large fixed constants. For large r,
B=O(tau^5), B^5=O(b), B^6 tau=O(b), tau=o(sqrt K); any finite
bounded-r regime can use the fixed-scale algorithm below.
In burn-in use the same parser with constant tau=tau0 and the
corresponding fixed K,B. The number of burn-in stages is
L0=O(D_burn log(2+r)) with a sufficiently large absolute D_burn.

A visible macro parse is extremely simple. Rank the length-tau grams
of the current token word. Select periodicity-aware synchronizing
anchors by the exact weighted greedy priority order (section 2).
Each gap between successive anchors/sentinels becomes one ordinary
word or, if long and very periodic, two short fringes and one
canonical primitive power (section 3). Compile all distinct short
word requests by frequent prefix/suffix tries (or literal spelling
in fixed-tau burn-in). Compile powers by sorted adjacent exponent
differences and a shared binary power table. This produces a shorter
word of ordinary grammar nonterminal handles. In the main phase
there are M=poly(r) actual histories; each executes just ONE macro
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
            h <- compile(gap_names, short word tries, adjacent powers)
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

If k<K, emit one ordinary token for the entire gap (length
<=K tau+C tau<=B, including cases near the short cutoff).
If k>=K, emit a token for each nonempty fringe and one fresh
special power token indexed by (batch,beta,k), expanding exactly
to beta^k. A fringe ordinary token is named by its exact word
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
Let Lambda=B^3, and use the single local cost potential and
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

Fix a batch. Let m_q be the number of distinct actual end names
including power names. Each request is the short word (length at
most B) emitted as an ordinary token or the first base copy beta of
one selected special power. Select one occurrence per distinct end
name. Construct the prefix and suffix tries of the actual requests;
keep each nonempty word appearing at least B times in its respective
orientation. These retained trie nodes are parent-closed and number
O(m_q) (there are at most 2m_q B prefix/suffix incidents). Compile
them by one ordinary concatenation per node. For each request
choose a disjoint dictionary prefix and suffix minimizing uncovered
literal length; spell the center literally. No hidden rule or marked
position participates in this operation.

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
literal center length <=a_q. An absent anchored word appears fewer
than B times in its orientation and costs at most B literals per
use. Total omitted cost <=2h_q B³. The actual best dictionary split
cost is consequently O(m_q+a_q+h_q B³).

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
    Lambda mean sum h_q = O(g B^5 + gb)=O(gb).

Every distinct new end name is explicit in some residual
representative: otherwise descend a retained reference slot
containing it, and repeat until no child contains it.
Thus the number m_q of distinct requests is bounded by the
sum of new explicit counts. Since Lambda=B³, summing the
dictionary cost O(m_q+a_q+Lambda h_q) gives O(gb). This
includes special-power base requests. The argument uses
only the ordinary word dictionary and comparison intervals,
not any protected-center forest.

## 5. Canonical periodic margins and source classification

We select one creation per distinct special power name
(batch,beta,k), always at the earliest residual rule containing
its token in explicit new positions, in a fixed children-before-
parents order. Choose its occurrence within a fixed actual
occurrence of that owner and one explicit position if several.
For each batch, raw selected P intervals at each owner rep
are disjoint because they are distinct new tokens. We reason
on the old residual grammar, not on arbitrary substrings.

Set S=sum over batches/owners of old explicit token counts.
All estimates in sections 5–7 are pathwise in one history.
In the main phase, after averaging S=O(gb) by (B) of section 4; in fixed-scale burn-in, the same pathwise bounds are used with S=O(g log² r). All large constants C
in what follows are fixed and K>>tau².

**Margin fact.** Fix a surviving old child Y and one side.
Its removed old margin has length m_Y (uniform over occurrences).
If a selected long power P meets this margin in length
ell≥C_long tau for a sufficiently large constant C_long,
then it lies in the unique gap with long intersection there.
Moreover
    0 <= m_Y-ell <= C_m tau.                                 (2)
Proof for left: anchors before the first anchor after cutoff
l+D can occur only in the first D=O(tau) old positions.
A gap with long intersection cannot end in that small band
(the portion inside child would be O(tau)), so it ends at
the chosen kept-start anchor; it begins either before old
endpoint l or inside the small band. Its power subinterval
differs from entire gap by O(tau) fringes. It therefore covers
all but O(tau) of removed margin. Right symmetric using last
anchor before r-2tau-D; other anchors lie in last O(tau)
old positions. Both new child boundaries are real anchors,
so a power token outside cannot cross them. This proves (2).

In particular the long interior of the margin (discard
C_m tau at both ends) is covered by every associated large
intersection, when C_long is chosen >4 C_m+10. All these
powers have the same primitive period p and canonical rotation
beta: any two such interiors overlap in >=2tau old positions,
and distinct primitive periods <=tau/3 cannot both hold there
by Fine–Wilf. A length>=2p factor of beta^k has least period p,
since any shorter period would force a proper divisor period
in a complete root beta, contradiction. Thus define a uniform
positive integer witness for a long margin
    b_Y = floor((m_Y-C_m tau)/p),                             (3)
with C_m chosen as in (2). It depends only on Y, side, batch,
not on the surrounding parent or the request; b_Y p<=ell.
All large-margin associations of Y at this side use the same
beta,p,b_Y.

**Source tracing.** Follow this margin through Y's extreme
surviving child on that side, if its exterior was empty at
old boundary. Both old endpoints and kept endpoint match,
so margin length, long periodic core and b are unchanged.
Continue until one of:
- the extreme slot disappears in this macro step (exceptional);
- a positive old exterior is swallowed and new relevant
  kept endpoints of Y and that surviving extreme child agree
  (exceptional permanent exterior clearing);
- no extreme child exists, so margin old tokens all explicit;
- positive old exterior remains and kept endpoints differ.
In the last case, left kept-start of Y is earlier than child's
kept-start, hence is an anchor before child's cutoff l_child+D;
its margin includes at most D old child positions. Right kept
end is later than child's and after child's cutoff r_child-2tau-D,
so includes at most 2tau+D child positions. Thus in both
nonexceptional cases m_Y<= explicit exterior length + C tau.
If b>=sqrt(K)>>tau, this implies b<=m_Y<=2 explicit length.
There are at most O(g) exceptional SOURCE events globally:
each original slot loss once; each side's positive exterior can
clear at most once while its extreme slot survives, with at
most two slot-loss changes per owner. For each source identity
(owner,side,batch), uniform margin root beta is unique; b
unchanged along all flush references, so only one distinct
(beta,b) arises from that source. Hence among distinct used
witness groups (batch,beta,b), there are O(g) exceptional
groups, while nonexceptional groups with b>=sqrt K have total
b<=O(S) by charging the original explicit margin (at most
constant multiplicity per owner side and batch).

**Class 1 exceptional selected powers.** If selected P meets
an old child slot that disappears during this macro, charge
to that loss; the dead interval meets only O(1) large gaps
(section 4), so total O(g). Otherwise suppose P meets both
old surviving child slots in intersections of length
>=C_long tau. Then P contains the entire old central gap.
At new owner center P's fresh history name is present.
No strict descendant contains that name in its kept new
word, since it was selected at the earliest creator; any
appearance in a descendant would have a descendant explicit
owner for that name. In future no retained descendant can
acquire P in a token history, since only words within its
old kept interval generate its new kept tokens and no
parent material ever enters. Meanwhile a token carrying P
in its history stays in the owner's central gap as long as
both slots survive: it can be merged, but cannot leave
between the two kept child slots. A later two-long
power creation would be repetition of a short primitive
word beta' of old token NAMES, containing that marked
center token name. A long intersection with a surviving
child contains at least a full copy-length |beta'| in its
old name sequence; it would therefore contain that same
marked name with P history, impossible. (Either long side
suffices here, both required for covering central gap.)
Thus at most one selected two-long event per owner over
all batches. Class 1 has O(g) selected requests.

**Class 2 no long surviving margin.** For all remaining P,
any child intersection is length <C_long tau if no long one.
Then |P|=kp <= old explicit token count inside P + O(tau).
Since k>=K>>tau, its explicit count is >=kp/2>=k/2.
Selected raw P intervals at each owner disjoint; hence class
2 sum k<=2S.

**Class 3 one long surviving margin.** Remaining P has
exactly one long margin association; other intersection
(if any) length O(tau). Use witness b of (3). Then
    k=b+delta,  delta>=0,
    delta <= d_exp + C tau,                                 (4)
where d_exp is old explicit count inside P. This follows
from bp<=ell, b>= (m_Y-C_m tau)/p-1, and |P|=ell+d_exp+
(short child intersection). Sum d_exp<=S. Large delta
>=J_K:=floor(sqrt K)>>tau satisfies delta<=2 d_exp and its
aggregate offset is O(S). For small delta< J_K, b>=K-J_K;
the number of distinct witness groups there is
O(g+S/K) by source tracing. Notice we do NOT claim raw sum
of all offsets <=S: the O(tau) per request in (4) is paid
by the large/small split and K suppression. This distinction
is necessary for the macro parse.

Distinct selected special powers across batches satisfy
sum k<=O(n): each actual gap split containing beta^k has
raw length >=kp plus its nonempty fringe lengths, and
reduces visible length by at least k-1. Charge one actual
occurrence per distinct power, and sum telescoping. In
particular the exceptional source groups b used as first
request in a witness group can each be assigned to a distinct
actual requested exponent k>=b, so their sum b=O(n).

## 6. Shared doubling tables: a local-context charge

For each batch and primitive canonical base beta requesting a large
k, let M_beta=max k. Build the ordinary shared doubling table at
cost O(log M_beta). We prove the total

    O(g + (S+g tau) log K/sqrt K).                            (5)

Choose one actual occurrence of beta^M at its earliest new explicit
owner. Decompose its old interval in the derivation grammar:
descend any child containing it wholly until it splits, then
follow at most two partial-child paths, taking fully covered child
slots and explicit old positions along these paths. Stop a partial
fragment once its length is below 2tau, treating it as O(tau) raw
positions; there are at most two such terminal fragments (or one
before the first split). Each partial path is acyclic.

A fully covered long variable (length >=2tau) is a pure factor
of beta^infty, determining unique primitive cyclic beta because
its least period <=tau/3 and the factor is long enough (Fine--Wilf).
It and every wholly covered old reference slot disappear: their
entire interval lies inside one actual anchor gap, without enough
anchors to retain a nonempty word under the hidden trimming.
Recursively include all long pure descendants; terminate on short
fully covered child slots of length <2tau.

Here is a simpler accounting that does not require near-end
descent, disjoint selected top fragments, or separate side cases.
For any counted explicit old position p lying in a covered
fragment J of length >=2tau, at least one of the length-tau
contexts starting or ending at p fits inside J. Such a context
uniquely determines beta: it has period |beta|<=tau/3, and if it
had smaller least period, Fine--Wilf on length tau would make the
primitive cyclic root smaller. The context is also determined by
(owner type, old coordinate p, left/right orientation), independent
of the occurrence or selected interval. Thus each old explicit
position can be charged to at most two different beta in one batch.
A wholly covered short positive-length child slot is charged by
the same argument at its first raw position within the parent's
covered fragment. It contributes O(tau) for at most two bases and
dies in this batch. Empty slots contribute nothing. This argument
also applies within the long pure variables' expansions, using
their whole old word as J.

Let A_beta collect the distinct counted explicit positions and
O(tau) per corresponding distinct short fully covered child slot.
Then sum A_beta=O(S+g tau) across all batches. A fixed old position
is counted only constantly often per selected interval, because the
initial descent and each of the at most two remaining paths are
acyclic; in the pure DAG its local contribution is counted once.
Let d_beta count the long pure variable types needed, e_beta all
old reference incidences pointing to those types. Since these types
disappear and have unique beta, sum d_beta,sum e_beta=O(g) over
the entire history (the original slots never reappear). Each long
pure value has length <=A_beta 2^d_beta by child-before-parent
expansion with at most two child references and total nonrecursive
contributions bounded by A_beta. The at most two partial paths and
top use at most O(e_beta) fully covered long children, O(A_beta)
other contributions, plus O(tau) terminal fragments. Hence

    M_beta |beta| <= C(A_beta+tau)(1+e_beta) 2^d_beta.        (6)

If A_beta>=sqrt K then log(C(A_beta+tau)) is O(A_beta log K/sqrt K).
Otherwise A_beta+tau=O(sqrt K) because tau=o(sqrt K), and M_beta>=K
forces d_beta+log(1+e_beta)=Omega(log K), absorbing that logarithm.
Summing the logs of (6) gives (5).

## 7. Ordinary powers by adjacent exponent differences

For each (batch,beta), sort the distinct requested exponents
0=k_0<k_1<...<k_s and build the doubling table from section 6.
For every adjacent gap d_i=k_i-k_{i-1}, compile beta^d_i using
grouped binary digits, and concatenate its handle with the previous
power (for i=1, just use the gap handle). To compile gap d, write its
L-bit binary expansion in radix 2^b where b=max(1,floor(log_2 L/2));
bucket the nonzero radix digits by value v, concatenate the doubling
handles beta^(2^{b j}) for positions j in each bucket, repeat its
product v times by ordinary binary powering, and join all buckets.
Powers of the same base commute, so the result is exact, costing

    O(phi(d)), phi(x)=1+log(1+x)/log(2+log(1+x)).

The arithmetic/compiler never uses source witnesses. This uniform
construction replaces direct-vs-predecessor option selection.

For analysis, d_i<=k_i. Class 1 O(g) requests, sum k=O(n), cost
O(g(1+R/log(2+R))) (split log lengths <=sqrt R from the others
and use sum log(1+k)=O(gR)). Class 2 requests have sum k=O(S)
and k>=K, hence cost O(S log K/K).

Within each witness group (batch,beta,b) of class 3, sort just its
own k=b+delta. The first actual gap <=b+delta, costing O(phi(b)+
1+log(1+delta)); later actual predecessor at least the previous
target of this group, hence actual gap <=delta_j-delta_{j-1}.
No issue if unrelated groups interleave. Exceptional b's have
O(g) groups and sum b=O(n), hence same class 1 bound. Nonexceptional
b>=J=floor(sqrt K) first costs sum O(S log K/J); for b<J the first
delta>=K-J absorbs phi(b).

For every large offset delta>=J, (4) gives delta<=2d_exp and
aggregate sum O(S). Their costs O(1+log(1+delta)) sum
O(S log K/J). Small offsets are an initial part of each witness
group with b>=K-J; the first offset cost after the baseline is
O(J), and all subsequent actual adjacent gaps of this initial part
sum <=J by telescoping. Since phi(d)+1=O(d) for integer d>=1, the
whole small-offset cost is O(J) per group. There are O(g+S/K)
such groups. Combining with (5) gives total ordinary power cost

 O(g(1+R/log(2+R)) + g sqrt K
     + (S+g tau) log K/sqrt K).                              (7)

For K=Theta(tau^4) the expected/ensemble-mean S=O(g(b+H_0))
implies O(gb). No special handling of large k is concealed: each
group's gaps sum to M_beta and total M_beta<=sum requested k=O(n)
(or O(n') postburn), so its compiler can even spend O(d) time per
gap and stay within the contraction work budget.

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
Our parameters B^6 tau=O(b), Lambda=B^3, H_0=O(log r), imply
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
tau0, K=(2+tau0)^4 rounded up, B=C_B K tau0 constant.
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
pathwise for each fixed tau,K, with no moment or selector
hypothesis, and apply unchanged to these constant parameters.
Their power compile bound (7) is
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
