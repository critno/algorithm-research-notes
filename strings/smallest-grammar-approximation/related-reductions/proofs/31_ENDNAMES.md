# Unfrozen recompression and the cost of exceptional owners

This note supplies the simulation and averaging estimates for the batch
compiler. It assumes an explicit input of length \(n\ge2\), ordinary
total right-hand-side cost \(g=g^*\), and a fixed binarization of an
optimum with \(O(g)\) rules and original child slots. Delete unreachable,
empty and unit rules before binarization. Every original operand is
either one literal or a reference to a word of length at least two.
Use a distinguished start rule which is never referenced. The algorithm
does not know this comparison grammar.

## 1. Interface and conclusions

Do \(T=bt\) rounds in \(b\) batches of \(t\ge1\) rounds. A round first
replaces every maximal run \(a^k\), \(k\ge2\), by a fresh name. Next
give each current name a fresh fair L/R bit, pairwise independently
across distinct names, and merge all adjacent LR pairs. Intern the new
names by step, operation and operands, including the exponent. Singletons
keep their names. There is no freezing, threshold on actual lengths, or
preliminary phase. Batch cuts only determine which operation histories
are compiled. The hidden simulation continues across them.

Index boundaries by \(q=0,\ldots,b\). Write \(s_q(X)\) for the number
of explicit positions in comparison rule \(X\) at that boundary, with
zero for a dead rule. At the beginning of batch \(q<b\), the exceptional
owners are the following live rules, taking the union.

* The start.
* Any rule losing at least one of its original child slots in this batch.
* Any nonstart rule already having zero slots.
* Any nonstart rule with one slot and a nonempty exterior.

Let \(h_q\) be the sum of \(1+s_q(X)\) over these owners. The other
live rules are a nonstart alias with one surviving slot and no explicit
material, or a **protected** nonstart rule with two surviving slots and
only a central gap. Survival always means through the end of the batch.
There is no minimum length for a surviving slot.

Let \(m_q\) count distinct visible end names. Let \(e_q\) count the old
gap letters assigned to the literal centers of the chosen end-name
requests, one complete request per distinct end name. Let \(S\) be the
sum, over the \(T\) pre-run states, of all explicit counts. For the
visible length \(v_T\) at the end, we prove
\[
\begin{aligned}
 \mathbb E v_T&\le(3/4)^T n+1, &
 \mathbb E S&=O(gT),\\
 \mathbb E\sum_{q<b}(m_q+e_q)&=O(gb),&
 \mathbb E\sum_{q<b} h_q&=O(g\sqrt b+b).                    \tag{31.1}
\end{aligned}
\]
The same bounds hold for arithmetic means over a deterministic list
of histories, with an \(O(1)\) additive term allowed for the final
length. Section 7 gives an optional stronger exceptional-owner bound.

## 2. One simulation, with all nonstart ends always open

Keep the original reference slots until they disappear. Explicit
strings may flank the slots or occupy the gap between them. At each
step decide the passes on the old values, before any local replacement.

* In the run step a nonstart rule sends out its first and last maximal
  runs, including length-one runs. If they coincide send the whole word
  only once.
* In the pair step it sends out its initial singleton if R, and its
  final singleton if L. A single position cannot be sent twice.

The start sends nothing. A rule whose entire value goes out vanishes.
Transfer each pass to all references, in order, working from children
to parents. Compress the remaining exposed strings by the actual global
operation. Do not identify different residual rules, even aliases.

Here are the interval details. If an owner's prescribed removal reaches
a surviving child, the part that it needs has already been supplied by
that child. For a run this follows from the maximal run at the child's
end. For a pair pass the removal is a single appropriate endpoint.
After sending an end run the remaining boundary, if present, has a
different letter from the removed run. An initial R cannot pair forward
and a final L cannot pair backward. If an endpoint was kept in a pair
pass, its bit rules out an incoming LR pair from outside. Consequently
no contraction crosses a retained interval boundary. This argument
also applies when supplies pass through several owners in one step.
It proves inductively that every retained value occupies an interval
of whole global tokens, identically at every occurrence, and that a
surviving child is inside its surviving owner. Material flows out of
children only. Every visible token is realized by some explicit position.

An empty exterior next to an extreme child of a nonstart rule stays
empty while that child survives. On that side they send out exactly
the same material, in either kind of step. Thus two surviving original
slots imply no exterior, and a one-slot nonstart rule has at most one
nonempty exterior. Once such a rule becomes an alias it stays one
until the slot dies. The start is excluded from these assertions.

In particular the two outward streams of a protected rule pass through
unchanged from its two extreme children. An alias inherits the two
streams of its sole child. Tracing such inheritances in the acyclic
comparison grammar ends at exceptional owners. For a fixed batch there
are at most \(2h_q\) distinct directed source streams, each consisting
of at most \(2t\) units. A unit is a whole run or one singleton. Each
unit belongs to a single global output token of its step, even when the
run extends in context. No subsequent operation splits it.

For a protected owner, an old position in its central gap cannot pass
through either surviving slot. At every occurrence it belongs to the
same final name in that gap. Among one request per distinct end name
there is only one request that can pay for this position at this owner.
Use one occurrence of the owner where the chosen end token is explicit.
Then
\[
       e_q\le\sum_X s_q(X),\qquad m_q\le\sum_X s_{q+1}(X).     \tag{31.2}
\]
The statement is indexed by positions in a single comparison RHS.
Different occurrences of that RHS never multiply its charge.

## 3. Round contraction and uniform second moment

Fix a rule. Let \(s,u,s'\) denote its explicit count before a round,
after the run step and after the pair step. At most two units arrive
from each of at most two child slots per step, including those which
disappear. After compression each supplied unit contributes at most
one position. Thus
\[
       u\le s+4,\qquad s'\le s+8.                              \tag{31.3}
\]
Adjacent names after the global run step are different, by maximality
and freshness of the operation names. Among the at most three explicit
strings there are at least \(u-3\) internal edges. Each is LR with
probability \(1/4\). Sending out an initial R or a final L cannot cut
one of these pairs. No new supply can split an old internal edge.
Hence, conditionally on the pre-round history,
\[
 \mathbb E s'\le \tfrac34 u+4+\tfrac34\le\tfrac34s+8,\qquad
 \mathbb E (s')^2\le (s+8)(\tfrac34s+8)
                \le\tfrac78s^2+456.                           \tag{31.4}
\]
The initial count is at most two. Thus both moments are bounded by
absolute constants at all round boundaries. This proves the two
explicit-size estimates in (31.1) via (31.2). For the visible text
the same edge count, with one string and no supplies, gives
\(\mathbb E[v'\mid v,\text{history}]\le3v/4+1/4\), proving its
claimed estimate. Taking \(bt\ge16R\) for
\(R=1+\lceil\log_2(n/g)\rceil\) suffices for expected final length
\(O(g)\).

## 4. Positive unary exteriors contract in one ordinary round

For a nonstart owner with exactly one slot let \(j\) denote the length
of its exterior. Use the potential
\[
                    \Phi(j)=j+\mathbf1_{\{j>0\}}.
\]
Give the continuation potential value zero if its sole slot is lost.
Conditional on the entire old state, the expected continuation potential
after one ordinary round is at most \((11/12)\Phi(j)\).

To prove this, take a left exterior followed by the surviving child.
The right exterior is the reversal with L and R interchanged. The case
\(j=0\) follows from permanence of a flush margin. If the slot dies
during the run pass there is nothing to prove. Otherwise the new
exterior length \(d\) satisfies \(d\le j\). Indeed the nonempty old
exterior loses at least its first run, while the incoming child run
adds at most one position after compression. If \(d=0\) the margin
stays empty.

For \(d>0\) let \(a\) be the first exterior letter and \(c\) the first
letter of the child after the run step. Let \(F\) count the internal
LR pairs of the exterior. If the child survives the pair step the new
exterior length is at most
\[
       d-\mathbf1_{\{a\in R\}}+\mathbf1_{\{c\in R\}}-F .
\]
An arriving R may also pair with the old last exterior letter if it
is L, which can only reduce the length further. Set
\[
 W=d-\mathbf1_{\{a\in R\}}+\mathbf1_{\{c\in R\}}-F
       +1-\mathbf1_{\{d=1,\ a\in R,\ c\in L\}}.                  \tag{31.5}
\]
The first four terms are nonnegative, even if the child dies. If the
last indicator is one, the sole old letter is sent out and no new
letter arrives. Thus \(W\) dominates the continuation potential in
every outcome. Take \(W=0\) in the preceding zero cases.

All \(d-1\) internal edges have unequal endpoints. When \(d=1\) the
letters \(a,c\) are adjacent and different, so the last indicator has
expectation \(1/4\). The two singleton terms cancel in expectation
even when \(a=c\). Consequently
\[
 \mathbb E W=d+1-\tfrac{d-1}{4}-\tfrac14\mathbf1_{\{d=1\}}
           \le \tfrac{11}{12}\Phi(d)
           \le \tfrac{11}{12}\Phi(j).
\]
For \(d\ge2\) use \(3(d-1)\ge d+1\). This proves the contraction.

For a live zero-slot nonstart owner of length \(s\), the run pass
leaves at most \(\max(0,s-2)\) letters, counting a vanished owner as
zero. The internal LR edge bound for one explicit string, without
supplies, then gives expected new length at most \(3s/4\), also
for \(s=1\). Such an owner can never regain a slot.

## 5. Adaptive losses and summation over batches

For one fixed nonstart rule let \(V_q\) equal \(\Phi(s_q)\) in the
one-slot state, \(s_q\) in the live zero-slot state, and zero otherwise.
Let \(L_q\) indicate loss of at least one slot in batch \(q\). On every
history \(\sum L_q\le2\). For the histories starting the batch with
one slot, follow the continuation potential of Section 4 until the
slot dies and then set it to zero for the rest of that batch. For the
histories starting with zero slots follow their remaining length.
Give both quantities value zero on all other histories. At the next
boundary these two quantities cover \(V_{q+1}\) except possibly on
loss histories, where the shortfall is at most \(2s_{q+1}\). Thus
\[
 \mathbb E V_{q+1}\le(11/12)^t\,\mathbb E V_q
                     +2\mathbb E[L_qs_{q+1}].                  \tag{31.6}
\]
For \(i=0,1\), Cauchy–Schwarz over the batches and histories gives
\[
       \sum_{q<b}\mathbb E[L_qs_{q+i}]
       \le \sqrt{2\sum_{q<b}\mathbb E s_{q+i}^2}=O(\sqrt b).
\]
This handles adaptive loss times without conditioning a bounded
unconditional moment on the loss. Summing (31.6) and using
\((11/12)^t\le11/12\) gives \(\sum_q\mathbb E V_q=O(\sqrt b)\).
The exceptional contribution of this rule at a batch start is at most
\((1+s_q)L_q+2V_q\). The start contributes \(O(b)\) in expectation.
This proves the last bound of (31.1).

## 6. Deterministic histories in cubic time up to polylogarithms

Here \(T=O(\log(n+2))\) as for the approximation guesses. The procedure
replaces each expectation by an arithmetic mean over a common list.
It needs no optimum grammar.

**Local states.** Track every original interval of length at least two
in the actual global text, with start status only for the whole text.
An interval has its two current token endpoints or is empty. Remove
the prescribed end passes and map the remainder through the actual
global contraction. Section 2 proves this is well-defined and independent
of any internal split of the interval. For each triple \(l\le p<r\)
use the parent interval \([l,r]\) and children \([l,p],[p+1,r]\),
treating length-one children as literals. Each triple occurs in some
binary parse, so deleting its surviving child intervals from its
surviving owner gives precisely the corresponding explicit strings.
One fixed original occurrence of each comparison rule gives a fixed
triple in all histories.

**Tests.** At each round include for every triple \(s'\) and \((s')^2\).
Tag at the batch start the histories of this triple starting with one
slot, and separately those starting live with zero slots, excluding
the start in both cases. Include the bound \(W\) of (31.5) for the
one-slot continuations, with the specified zero convention also on
untagged or already discontinued histories. Include the new length
on the zero-slot histories, zero elsewhere. Write \(P=O(n^3)\) for
the number of tests. All test values are in \([0,H]\) for
\(H=100(2+8T)^2\) by (31.3). Treat the global length as a separate
scalar. The comparison distribution uses independent fair bits on
the post-run names, conditional on the history before this round.

At a round require the new mean of each test to be within
\(\epsilon=(T+2)^{-2}\) of the average of its one-step conditional
expectations. Require that the new mean global length be at most its
conditional average plus \(\epsilon\). By (31.4) both count recurrences
then hold for means with additive \(\epsilon\), so the same uniform
moment bounds hold. The actual unary continuation is bounded by its
test, and the zero-slot continuation is the other tagged test.
Both geometric recurrences of Section 4 therefore have additive
\(\epsilon\) in the means. Iterating them adds \(O(\epsilon)\) to
(31.6), with \(b\epsilon\le1\). Cauchy–Schwarz and the loss count
are unchanged. The length recurrence incurs at most \(4\epsilon\)
in total. This proves (31.1) for the resulting list.

**Obtaining the means.** Choose
\[
 \begin{gathered}
 N=\left\lceil\log_2\bigl(64(P+1)(n+2)/\epsilon\bigr)\right\rceil,\quad
 M=\left\lceil8NH^2/\epsilon^2\right\rceil,\qquad
 \gamma=\epsilon/(2H).
 \end{gathered}
\]
Begin with \(M\) identical histories. For one test in one round let
\(Y_j\) be its value for history \(j\) after random choices and let
\(\mu_j\) be its conditional mean. Form two terms
\[
            2^{-N}\prod_{j=1}^{M}
                \bigl(1\pm\gamma(Y_j-\mu_j)/H\bigr).
\]
Sum these over tests and signs, and add the new mean global length
divided by \(4(n+2)\). With independent choices across histories the
expected sum of the product terms is \(2P2^{-N}\), and the expected
scalar term is at most \(1/4\). Fix choices one history at a time
without increasing the conditional expected total. Each factor is
positive. If a mean test error exceeded \(\epsilon\), the appropriate
unscaled product would have natural logarithm at least
\(M(\gamma\epsilon/H-\gamma^2)\ge2N\), by
\(\ln(1+z)\ge z-z^2\) for \(|z|\le1/2\). Its scaled term alone would
exceed one, a contradiction. Positivity bounds the increase of the
mean global length by \(4(n+2)\cdot2P2^{-N}<\epsilon\). Reinitialize
the products each round.

**Implementing conditional expectations.** With preceding histories
fixed and later ones still random, the objective on a given history
is a constant plus a linear combination of the tests and global length.
After its deterministic run step there are only \(O(T+1)\) old explicit
positions per triple. Add the first and last token of each surviving
child to the candidate positions. A disappearing child in a pair pass
had at most two positions. Hence these candidates contain every
input position that could become exposed in the pair step. Parent and
child endpoint bits decide which candidates remain exposed before
the pair contractions. Count a new token only at the first input
position of its group. This uses those endpoint bits and the current
position and neighbor bits, a bounded number in all. No contraction
can straddle a kept interval. Squaring the count gives at most
\(O((T+1)^2)\) terms, each still using a constant number of bits.
Equation (31.5) is already a sum of such local terms. The scalar uses
one local term per global position.

Enumerate each constant-size truth table on its **distinct** bit
indices. Averaging gives all \(\mu_j\). Fix one name bit at a time
to the better conditional mean, updating only incident tables.
This takes \(O(n^3(T+1)^2+n)\) table operations per history and round.
Global run and pair maps, interval endpoints and direct subtraction
of child intervals suffice to list exposed positions without scanning
long child interiors. All local means have bounded dyadic denominators.
The rational product factors have common denominators of polylogarithmic
bit length even after multiplication over \(M\) histories. They are
reset every round. Thus the computation takes
\(n^3(\log(n+2))^{O(1)}\) bit operations after ranking the alphabet.
The least expensive completed grammar in the list costs at most the
mean. The independent randomized construction omits all interval tests.

## 7. Optional logarithmic bound for adaptive loss charges

One additional test per triple strengthens the last estimate of (31.1)
to \(O(g\log(T+2)+b)\). This refinement is independent of the compiler
and unnecessary for the basic bound.

Let \(r=129/128\), \(L\) be the smallest integer with
\(r^L\ge(T+2)^6\), and \(\Psi(s)=\min(r^s,r^L)\). If \(s\ge L\)
use the constant test \(r^L\). Otherwise use
\[
             A(s,s')=1+\frac{r^{s+8}-1}{s+8}s'.
\]
By (31.3) and the chord bound for a convex exponential this dominates
\(\Psi(s')\). For \(s\ge16\) below the cutoff, (31.4) gives
\[
 \mathbb E A(s,s')\le
      1+r^s r^8\bigl(\tfrac34+2/(s+8)\bigr)\le1+r^s.
\]
The remaining finitely many \(s\) cost \(O(1)\). Thus the test has
conditional expectation at most \(\Psi(s)+O(1)\) in every state.
It is linear in \(s'\) with known coefficients and has range
\(O((T+2)^6)\). Enlarge \(H\) accordingly in Section 6. This retains
the same time bound and gives mean \(\Psi(s)=O(T+1)\) at every time
both for random and deterministic histories.

By summing over times, the fraction of histories on which this fixed
rule ever reaches \(L\) is \(O((T+2)^{-4})\). Since pathwise
\(s\le2+8T\), its expected maximum is \(O(\log(T+2))\). The two sums
of loss charges in Section 5 are each at most twice this expected
maximum. The stated improvement follows.

## 8. Optional constant loss charge by shifting the batch boundaries

For \(T=bt\), complete the same sequence of rounds first. For each
\(u=1,\ldots,t\) consider the boundaries
\[
 \{0,T\}\ \cup\ \{u+jt:0\le j<b\},
\]
omitting duplicates. There are at most \(b+1\) batches, each of
length between 1 and \(t\). Nothing about the visible token operations,
their names or the comparison simulation depends on this offset.
For the arithmetic mean over offsets and histories, the exceptional
bound becomes
\[
 O\left(g\left[1+\frac{\log^3(T+2)}{t}\right]+b\right).          \tag{31.7}
\]
In particular it is \(O(g+b)\) whenever \(T=O(R)\) and
\(t\ge c R^\delta\) for fixed positive \(c,\delta\). For an algorithm
one can sample the offset independently, or take the best result
over all offsets. Use the maximum \(t\) in the compiler parameters
also for the two possibly shorter batches.

Here let \(s_i\) index the state after **round** \(i\) for one fixed
comparison rule, \(i=0,\ldots,T\). Use the cutoff \(L\) of Section 7.
Consider the \(b\) fixed, disjoint windows of \(t\) successive indices
in \(\{0,\ldots,T-1\}\) starting at multiples of \(t\). We first show
\[
 \mathbb E\max_{\text{fixed windows }I}\sum_{i\in I}s_i
                       =O(t+\log^3(T+2)).                     \tag{31.8}
\]
Set \(B_0=L+8,\ \lambda=1/(2B_0^2),\ A=(T+2)^6\), and put
\(X_i=s_{i+1}-3s_i/4-8\). Start a scalar \(Z=1\) at each fixed
window. While it has not reached \(A\) and \(s_i<L\), the tentative
new value is \(Z(1+\lambda X_i)\). Otherwise use \(Z\) itself.
Replace \(Z\) by the minimum of the tentative value and \(A\).
In an active update, \(|X_i|\le B_0\) by (31.3), and the conditional
expectation of \(X_i\) is nonpositive by (31.4). Thus the tentative
value is nonnegative, at most \(2A\), and has conditional expectation
at most \(Z\). Include this tentative value as a test for each triple
in Section 6. It is affine in \(s_{i+1}\) with known coefficients.
The mean \(Z\) at the end of a fixed window is at most
\(1+t\epsilon\). Reaching \(A\) makes that value permanent until reset.
The fraction of histories hitting \(A\) in any of these windows is at
most \(b(1+t\epsilon)/A\). The fraction ever reaching \(s_i\ge L\)
is \(O((T+2)^{-4})\) by Section 7.

On all remaining histories every window has untruncated product
less than \(A\). The elementary logarithm bound of Section 6 gives
\[
  \sum_{i\in I}X_i
       \le \lambda^{-1}\ln A+\lambda B_0^2t .
\]
For \(I=\{a,\ldots,a+t-1\}\), its left side is
\(\tfrac14\sum_{i\in I}s_i+s_{a+t}-s_a-8t\). Since \(s_a<L\),
the maximum sum is \(O(t+\log^3(T+2))\) there. On the discarded
histories it is at most \(t(2+8T)\). This proves (31.8).

Fix a history and an individual slot lost in round \(i\), with
\(1\le i\le T\). As the offset ranges over \(1,\ldots,t\), the
left boundary of its batch ranges without repetition over a subset
of the integers in \([i-t,i-1]\), except for possible repetitions
of 0. The right boundary ranges without repetition over a subset of
\([i,i+t-1]\), except for possible repetitions of \(T\). Each such
range, restricted to \(\{0,\ldots,T-1\}\), meets at most two fixed
windows. The mean of the two boundary counts added together is at
most \(s_0+s_T\) plus four times the maximum in (31.8) divided by
\(t\). This estimate holds simultaneously for both possible slot
losses, without any independence of their times. Equation (31.4)
bounds the expectations of \(s_0,s_T\) by constants.

Use these two loss charges in Section 5 instead of Cauchy–Schwarz.
Every nonempty batch contracts the continuation potential by at
least the factor \(11/12\) in the sense of (31.6). Sum that recurrence
for each offset and average over offsets to get (31.7). For a common
deterministic ensemble include the continuation tests of Section 6
for each offset, using its own batch-start tags. This adds only a
factor \(O(t)\) to the number of local tests. The tentative products
involve at most \(t\) rational factors with a common denominator of
polylogarithmic bit length after multiplication. The resulting time
bound remains \(n^3(\log(n+2))^{O(1)}\).
