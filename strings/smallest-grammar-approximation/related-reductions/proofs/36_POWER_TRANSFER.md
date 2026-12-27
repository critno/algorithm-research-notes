# The exponent coarsening lemma

For an integer target set $F$ let $A(F)$ be the minimum sum of arities of additions from a free unit 1 making all targets available. Output names are free. Binary addition count differs by a constant factor. Use polynomial time in the sum of targets, and let $\ell(F)=1+\lceil\log_2\max F\rceil$ for nonempty sets.

In a fixed history of the unweighted, no-freezing construction, index requests by $(i,a,k)$ where $i$ is a run step, $a$ a token name and $k\ge K$ an exponent of a visible maximal run. Here $K\ge4$ is arbitrary. Include **all** such powers, including intermediate ones, once per distinct triple. Let $N$ be their count and $S$ the sum of pre-run explicit sizes of the comparison grammar. Then
\[
 \sum k\le 2n,\qquad N=O(g\sqrt K+S/\sqrt K).                        \tag{P1}
\]
The first bound uses visible shortening by $k-1$. We use the following consequences of [W1](../03_POWERS.md), now with all ends open.

* A child supply is one whole old-symbol run, or at most two such units when the slot vanishes. A nonstart empty outer margin stays empty while the same child survives. Trace unchanged passes through such empty margins. There are $O(g)$ exceptional supply sources over the execution, since vanishing rules, slot losses and exhaustion of a nonempty exterior margin occur only $O(g)$ times. All other sources are pure old explicit runs, with sum of lengths at most $S$ counting each source once. 
* Choose the first children-before-parents creator of each requested name. Only $O(g)$ selected blocks meet disappearing slots or join both surviving supplies. For the latter, the first selected name fills the central gap and remains in its history while both slots survive. It is absent at birth in every strict descendant, never flows down, and thus cannot occur in a later descendant supply's history. This precludes another such two-sided block.
* Purely explicit selected blocks have sum of lengths at most $S$. Every other selected block has $k=d+\delta$ for one supply and a nonnegative explicit offset, with $\sum\delta\le S$. For $\delta\ge\sqrt K$ the count is at most $S/\sqrt K$. Otherwise $d\ge K-\sqrt K$, with $O(g+S/K)$ source values (including group index), and at most $\sqrt K$ small offsets each. This proves (P1).

## Rounded addition DAGs

Fix any integer $D\ge2$. For each group take
$F_{i,a}=\{\lfloor k/D\rfloor:k\ge D\text{ requested in this group}\}$. Then
\[
                       \sum_{i,a} A(F_{i,a})=O(g+S/D).               \tag{P2}
\]
This also holds for any subset of requests. The estimate pays for actual addition DAGs, not just distinct quotients.

Within each run pass compute the floors of all supply lengths in bottom-up order, separately by letter. Ignore formal zeros. For $v$ old explicit positions and $j\le4$ incoming run units of lengths $d_h$ used together,
\[
 \left\lfloor\frac{v+\sum_h d_h}{D}\right\rfloor
 =\lfloor v/D\rfloor+\sum_h\lfloor d_h/D\rfloor+c,\qquad 0\le c\le j .
\]
The full lengths determine $c$ for this existence proof. The local integer term costs at most $O(v/D)$ by adding units. A bounded number of ones pays for the carry. Unchanged supply transfers require no additions. Wholly explicit sources total $O(S/D)$. Only the exceptional sources combine different pieces. Each does so at bounded cost plus the local term, and old explicit material used at the ends is disjoint within a rule and pass. This constructs all rounded supply handles at total cost $O(g+S/D)$. No handle depends on another letter group.

For the $O(g)$ exceptional selected outputs, use the same formula on incoming supplies and explicit positions. Purely explicit outputs cost $O(S/D)$ in total. For a one-sided output with $\delta\ge D/2$ charge $O(\delta/D)$ including the carry. For $\delta<D/2$ and $k\ge D$ we have $d>D/2$. Only $\lfloor d/D\rfloor$ and its successor can be required per source value. Obtain the successor once, at cost at most two. There are $O(g+S/D)$ such indexed sources. This proves (P2). The different occurrences of a reused supply have incurred no repeated rounding cost.

## Visible oracle reduction

At guess $r$ put $D=(r+1)^4$. For $k>2^{2r}$ use binary powering. For the correct guess $r=R$ their total cost is $O(g)$ by (P1), monotonicity of $\log(k)/k$ and $n/g\le2^{R-1}$. Also use binary powering for $k<D$. For all remaining targets submit the quotient sets of (P2) restricted to $D\le k\le2^{2r}$. The sum of oracle input values over one history is at most $2n$. They are observable from the visible text.

In each group use $a^D$ as the unit, constructed once, and append each residue $a^{k\bmod D}$ by ordinary binary powering, omitting a zero residue. The total extra cost outside oracle additions is $O(g+N\log(2+r))$ at the correct guess. As the base handle is already available at this step there is no cycle. An oracle with nondecreasing approximation bound $\rho(\ell)$ gives total cost at most
\[
 O\left(g+\rho(2R+1)(g+S/D)+(g \sqrt K+S/\sqrt K)\log(2+R)\right).            \tag{P3}
\]
Trivial targets consisting of only the unit need no gate. Randomized oracle estimates can be taken conditionally on the fixed visible history.

## Giving access to the last few copies

For the compiler in [38](38_MASTER_LP.md) let $d=2t$, $K\ge d^2$ and $1\le d<D$. As well as $a^k$, prepare $a^{k-d}$ for every request. This does not change (P3). In a quotient family include also the positive predecessors of its quotients. For any binary addition $w=u+v$, construct $w-1=(u-1)+v$ in parallel, omitting zero and identifying aliases. The predecessor of the unit is a formal zero. Binarizing (P2) and doing this at every gate multiplies its bound by at most a constant. No negative operation appears in the output. The total of all submitted positive integers is at most $4n/D$. Each $\lfloor(k-d)/D\rfloor$ is either the quotient or its predecessor. Pay for its residue by the same method. The small and tail requests build both lengths directly. Thus any interval of length $j\in[k-d,k]$ copies of this base can now be spelled from one such handle and $O(\log(2+d))$ additional ordinary symbols.

With $t=\max(2,\lfloor\sqrt R\rfloor)$, $K=(2t)^2$ and mean $S=O(gR)$, (P3) is
\[
                         O(g(\rho(2R+1)+\sqrt R\log(2+R))).               \tag{P4}
\]
Here and below a mean is an expectation or an arithmetic ensemble mean as appropriate. A fixed polynomial unary time bound remains polynomial. All oracle calls in one history can be prepared before compiling any handles.

## Unconditional adaptive consequence

Let $P$ be the greatest integer exponent of a nonempty substring power in the input, with single copies allowed. We can use $1+\lceil\log P\rceil$ in place of $2R+1$ as an additional cap on the oracle bit parameter. Indeed a run of $k$ copies of a current symbol occurs as $k$ copies of its expansion in the original string. No computation of $P$ is necessary.

An elementary oracle has $\rho(\ell)=O(\ell/\log(2+\ell))$. Precompute all doubling powers of the unit up to the largest target in $O(\ell)$, then group binary digits per target at cost $O(\ell/\log(2+\ell))$ as in [W3](../03_POWERS.md). For maximum target greater than one the optimum pays $\Omega(\ell)$ by growth and at least the number of distinct nonunit targets. Hence the adaptive power term in (P4) is at most
\[
 O\left(g\left[\sqrt R\log(2+R)+\frac{L}{\log(2+L)}\right]\right),
 \quad L=\min\{2R+1,1+\lceil\log P\rceil\}.
\]
This alone leaves open the case of arbitrary large powers.
