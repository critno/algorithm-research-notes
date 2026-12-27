# Selecting short descriptions by monotone end passes

This compiler uses the unfrozen simulation of [31_ENDNAMES](31_ENDNAMES.md).
Count all RHS symbols, including all references and operands of power rules.
For \(t\ge2\) rounds set \(D=2t,\ K=D^2,\ L=\lceil\log_2(2D)\rceil\).
All constructions below are deterministic given the visible history.

## 1. Statement and initial pieces

In one batch take one full history tree per distinct end name, including
large powers. The leaves are positions in the batch-input alphabet,
the internal nodes actual contractions. Write \(m\) for the number of
roots, \(e\) for the total old protected-gap length charged by these
roots as in (31.2), \(J\) for the number of exceptional owners and
\(U\) for their total batch-start explicit size. The last three parameters
are used only in the proof.

**Batch theorem.** A polynomial algorithm supplies the roots at cost
\[
                        O((m+e+U)L+DJL^2)                         \tag{38.1}
\]
apart from the following power interface. At every large run \(x^M\)
with \(M\ge K\), supply \(x^M\) and \(x^{M-D}\) from the handle for
\(x\), allowing sharing for the same base. This interface runs in
operation order. Its cost is accounted for separately in
[36_POWER_TRANSFER](36_POWER_TRANSFER.md). All other costs are included.

Force all large run names and all their internal descendants. An initial
piece is a maximal forced subtree or a single uncovered input leaf.
The pieces of every root are fixed before solving the linear program.

The following hidden facts detail the comparison used below.

* At most \(O(U+DJ)\) names \(C_0\) are created locally in exceptional
  owners. At each step at most four incoming units meet at most four
  output groups. Other new operations decrease the old explicit count
  by at least one each, with at most four gains to offset the decrease.
  Sum this estimate over the steps and exceptional owners.
* A surviving alias makes no operations. A name made in a protected
  owner stays in the central gap or in a token's history there, between
  its two surviving slots. Hence every internal operation in a supplied
  token **before transfer** belongs to \(C_0\). So does every internal
  node of a root explicit at an exceptional owner. This traces actual
  occurrences, since material never flows into a child.
* Choose one explicit occurrence of each end name at a final simulated
  owner. Trees of equal names are identical. At a protected owner its
  word consists of units supplied by the old left child, old gap
  letters, and units from the old right child. Any part can be empty,
  including both the gap and one side. Each unit goes into a single
  global output at its pass, so every end root meeting it takes it
  whole. The units on each side form a consecutive segment of a directed
  stream, in reading order. Inheritance through flush margins gives at
  most \(2J\) streams of length at most \(D\) by [31_ENDNAMES](31_ENDNAMES.md).

There are \(O(mD+e)\) internal occurrences outside \(C_0\). Ignore all
pre-transfer token histories. View each supplied unit as one abstract
leaf and each old gap letter as another. Each remaining operation joins
at least two such pieces, or compresses a single supplied run on its
own at transfer. The latter happens at most once per unit. The former
count is at most the number of abstract leaves. Indeed before transfer
an operation meeting the unit lies within a token of that unit, and
afterwards contains it whole. This proves the abstract-leaf count.
Every forced ordinary name occurs at least \(K\) times since it descends
from a large run. Every visible name occurs in some end tree. Thus the
number of forced ordinary names is
\[
                       O(U+DJ+(mD+e)/K).                        \tag{38.2}
\]

For a protected root shorten the two sides inward to whole initial
pieces. The middle now costs at most \(e_i+2\) pieces if the original
gap contributed \(e_i\) positions. Any forced piece crossing an old
cut takes whole units on the side it meets, since before transfer it
could not also have met the other side of that cut. The retained sides
are therefore still consecutive segments of the same unit streams.

## 2. Atoms, profiles and monotonicity

An atom \((x,k)\) denotes \(k\ge1\) copies of the actual pre-pass token
name \(x\), counted as one element of a list. Allow \(k<K\), and for
\(k\ge K\) require a visible large run \(x^M\) with
\[
                             M-D\le k\le M.                     \tag{38.3}
\]
Given \(x\), this costs \(O(L)\) symbols by ordinary binary powering,
or by appending at most \(D\) copies to the shifted power \(x^{M-D}\).
Every retained hidden unit passes the test. A large unit belongs to
a forced actual run. This entire run lies in the retained side or
the unit would have been removed at the cut. Other copies can come
only from the same side's earlier supplies. The new maximal child-end
run took all current copies at that endpoint, and each earlier unit
occupies at most one pre-pass token since it was already grouped.
This gives (38.3). No estimate of this form is used for a run spanning
both sides.

### Visible profiles for a prefix

Each root word \(Q\) has visible whole-token partitions at all steps.
No operation crossed its outer ends before it became a token, and it
persists afterwards. Put a cursor after any \(1\le c\le |Q|\) input
letters. At a run step remove from the prefix its maximal equal suffix.
At a pair step remove its last token if L. Record each nonempty removal
as one atom, then map the retained prefix by the visible contraction.
The boundary is valid because the preceding run letter differs, a
removed final L cannot pair with its predecessor, and a retained R
cannot pair forward. The empty prefix stays empty. Also allow \(c=|Q|\)
and an opening postponed to any step, using the actual whole word
partitions until opening. Order profiles by increasing \(c\), with
delayed full-word profiles last in order of increasing opening time.

Keep profiles reaching the empty prefix. Read their removals in reverse
chronological order. Take any nonempty prefix of this atom list ending
at an initial-piece boundary. Require (38.3) for large atoms only in
the retained list. A suffix uses the reversed construction, removing
left-end runs or an initial R and ordering by initial suffix length
and then opening time. Store words and atom lists in output order.

The true shortened sides are candidates. If the old child end is in
\(Q\), start there. Until its last included unit is sent, the passes
are the actual passes since a removal crossing the outer end of \(Q\)
would put a unit only partly in this end root. If the entire root is
inside an old child, start at the full word and open at the first pass
meeting the root. Previous transfers are outside it, and at opening
no unsent material intervenes at that end. All these positions are
eventually sent since the end root is explicit at its owner. Trimming
at initial pieces merely removes units from the inner end of the list.

**Monotonicity.** A raw position covered by two candidate prefixes is
sent no later in the smaller profile. At an open step the retained
endpoint before contraction is nondecreasing in the old endpoint.
It is the boundary before its final run, or the endpoint minus the
indicator of a final L. Valid boundaries preserve order in contraction.
Delaying opening at the full word only increases the retained prefix.
Induct over steps. The suffix statement uses suffix lengths. Thus the
pre-transfer token at a fixed covered position in the smaller profile
is equal to, or a descendant of, that in the larger profile. This is
a comparison of subtrees in one actual root history.

## 3. Representatives and the linear program

Separately per orientation enumerate all candidate atom lists and
all unions of two such lists along any consistent suffix-prefix overlap,
including length zero. Agreement means exact atom equality. Each
representative \(B\) has length \(|B|\le2D\) in atoms. Record every
interval embedding of every candidate in these representatives.

There exist representatives of total length \(O(DJ)\) containing all
true retained sides. For one directed stream, place its true intervals
on the stream, remove duplicates and properly contained intervals, and
order by left endpoint. Right endpoints increase strictly. Pick the
first interval. From a pick ending at \(r\) take the last later interval
starting at most at \(r+1\), if any. Otherwise begin a new component
at the next interval. Each skipped interval lies in the union of two
consecutive picks in its component. Picks two apart do not intersect,
so their total length is at most \(2D\). Use the union of consecutive
picks in each component, or the interval itself in a singleton component.
Their total length is at most \(4D\), and each union is enumerated.
The initially removed intervals are covered as well. Sum over streams.

All variables are in \([0,1]\). Use \(y_v\) for each internal operation
name, fixing forced names to one and requiring \(y_w\ge y_v\) for
every internal child \(w\) of \(v\). Letters have constant value one.
Use \(x_B\) for each representative. For each root \(i\) allow a direct
choice \(a_i\le y_{\mathrm{root}(i)}\). A side option \(p\) specifies a
profile, retained candidate and embedding in \(B(p)\). Introduce
\(z_{ip}\) for it. Let \(N(p)\) contain the internal base names of
its retained atoms and all their internal descendants. In each root
and orientation separately impose
\[
 \sum_p z_{ip}\le1,\quad
 \sum_{p:B(p)=B} z_{ip}\le x_B,\quad
 \sum_{p:v\in N(p)}z_{ip}\le y_v .                            \tag{38.4}
\]
For each initial piece \(j\) of root \(i\), let \(P_{ij},S_{ij}\)
be the total prefix and suffix masses reaching it. Impose
\[
              a_i+P_{ij}+S_{ij}+u_{ij}\ge1 .                 \tag{38.5}
\]
Minimize
\[
           L\left(\sum_{v\ {\rm ordinary}}y_v+
                     L\sum_B |B|x_B+\sum_{i,j}u_{ij}\right).   \tag{38.6}
\]
The sum over ordinary names excludes large runs. This is a rational
linear program of polynomial size. It is a relaxation, so no disjointness
constraint on the two sides is needed.

For a witness, buy the forced names and \(C_0\), including their
internal descendants. The latter are already in \(C_0\) by the same
no-inflow argument as in Section 1. Take the direct choice on exceptional
owner roots. On the other roots select the two true sides when nonempty
using the representatives just proved, and pay for the middle pieces.
All required base histories are in \(C_0\). Equations (38.2) and (38.3)
give an objective of \(O((m+e+U)L+DJL^2)\).

## 4. Rounding and construction

Activate the names with \(y_v\ge1/6\). This set is downward closed.
Build them in operation order at cost \(O(L\sum_{v\ {\rm ordinary}}y_v)\)
besides the power interface. A pair is literal over two handles and
an ordinary run uses binary powering. Roots already available, including
letters, need no more work. In every other root \(a_i<1/6\).

Take the longest prefix of initial pieces with prefix mass at least
\(1/3\) and the analogous suffix with suffix mass at least \(1/3\).
These masses are monotone by containment. If the two segments overlap,
shorten the suffix to remove the overlap. Every piece outside the two
segments has \(u_{ij}\ge1/6\) by (38.5). Call these the designated
segments before final trimming.

For each nonempty designated segment take all options reaching its
farthest piece from the relevant end. Their total mass \(w\) is at
least \(1/3\). Order by profile as in Section 2 and keep the first
\(w/2\) mass, splitting a boundary weight if necessary. For every
kept option **all its atoms meeting the designated segment have
available bases**. Indeed, choose a raw position of such an atom in
the segment. Every option in the last \(w/2\) mass covers that same
position. By monotonicity its base there contains the chosen base in
its history, with equality allowed. Thus the chosen base, if internal,
has \(y_v\ge w/2\ge1/6\) by (38.4). This argument is separate for
each atom. It asserts nothing about atoms farther down the option.

Form the final pieces by stopping at maximal activated subtrees,
input letters, and also any remaining run whose base is activated or
a letter. The last kind of piece, if needed, costs \(O(L)\) by binary
powering because its exponent is below \(K\). This partition coarsens
the initial one since forced names were activated. Each atom just
proved available lies in a single final piece. Its one supplied token
is available, or its equal tokens go into one actual run with available
base at that step, possibly a longer run. Either that run is a piece
or it was absorbed into a larger one. A singleton remains inside its
own available subtree or a larger piece.

Trim each designated segment inward to whole final pieces. This costs
at most two extra middle pieces. The other middle pieces each contain
an initial piece outside both designated segments, so all middle
costs together are \(O(L(m+\sum u_{ij}))\). Every kept option can
now supply its trimmed segment as an interval of **whole atoms** of
its representative. Indeed a final piece boundary cannot be inside
any of its atoms meeting the segment. This simultaneous alignment is
what allows an overlap in (38.5).

### Buying representatives

Ignore empty trimmed segments. For each other segment the sum of \(x_B\)
over representatives admitting a kept option is at least \(1/6\), by
the per-root, per-orientation constraints in (38.4). Choose each
representative independently with probability \(\min(1,24Lx_B)\).
The probability a segment is missed is at most
\(\exp(-4L)\le D^{-2}\). For a missed segment use one kept option and
spell its at most \(D\) available atoms directly, at cost \(O(DL)\).

For a hit use an embedding from a kept option in a chosen
representative. In each chosen representative build only the union
of the intervals actually used, separately per connected component.
All their atoms have available bases by the preceding argument.
This restriction matters because some atoms elsewhere in the same
representative may lack handles. Each atom costs \(O(L)\), and each
component has a binary segment tree built by splitting at midpoints
with one concatenation per internal node. An interval is a union of
\(O(L)\) complete nodes in output order, since at most two nodes per
level need further subdivision. Each query lies in a single component.
Use actual handle references for these nodes, the middle and both
sides, then join the root. No substring extraction is a grammar step.

The expected representative cost is
\(O(L^2\sum_B |B|x_B)\), the total expected fallback cost is
\(O(mDL/D^2)\), and root references cost \(O(mL)\). Everything else
is bounded as in Section 4. This proves (38.1) in expectation.

Make the rounding deterministic by conditional
expectation. Use the sum of the selected representative prices and
\(DL\) times the number of missed trimmed segments, times suitable
absolute integer constants. The miss probability is a product of
the independent remaining failure probabilities unless already hit.
Set the choices one by one to the better conditional mean. An exact
rational LP optimum of polynomial bit length and these finite products
suffice. Enumerating profiles, pairs of lists, overlaps, embeddings,
gate descendants and constraints is polynomial in the explicit length
and number of steps. Only the visible operation history is needed.

## 5. Summation

For \(t=\max(2,\lfloor\sqrt R\rfloor)\) and \(b=\lceil16R/t\rceil\),
the ordinary-grammar special case of the counting argument in
[33_RLSLP, Section 7](33_RLSLP.md) gives
\(\overline{\sum J}=O(g)\), \(\overline{\sum U}=O(g\sqrt b+b)\).
The start adds at most \(b=O(g)\) owner-batches. The contribution
\(\rho^t\sqrt b\) in that counting argument is bounded since
\(\rho=11/12<1\). By [31_ENDNAMES](31_ENDNAMES.md),
\(\overline{\sum(m+e)}=O(gb)\). Bars denote expectations or means
over the deterministic ensemble. Thus (38.1) sums to
\[
                         O(g\sqrt R\log^2(2+R)).
\]
Large and shifted powers remain separate. Nothing in this estimate
assumes a sublogarithmic power oracle.
