# Deterministic square-root log-precision overhead by a barrier inside each split

25 Dec 2026 Beijing. This strengthens the deterministic leading-one upper of [logbgt-sharp-slowprecision-dec25.md](logbgt-sharp-slowprecision-dec25.md). Retain its outer depth-first invariants, the stratified near-linear oracle and joint median trials, but change the inner profile search. For \(p=\log_2(1/\varepsilon)\) the resulting deterministic time is
\[
 [C\sqrt{1+p}/\varepsilon]^d\operatorname{poly}(\text{input length},1/\varepsilon).
\]
The direct Las Vegas upper from [logbgt-leading-one-direct-lasvegas-dec25.md](logbgt-leading-one-direct-lasvegas-dec25.md) still eliminates this entire square-root factor. The following is an improvement of deterministic interval localization, not deterministic decoding of an arbitrary signed bounded-prefix flow.

## Root box and freedom to choose other support directions

Use the former notation \(h,\eta,k,\rho_i,\delta_i\) and \(T=\Theta(1+p)\), writing \(L=\lceil\sqrt T\rceil\). Add optional artificial filler arcs after the original terminal, one coordinate at a time, with binary denominations \(u,2u,\ldots\le1\), \(u\) a dyadic between \(h/128\) and \(h/64\). Each denomination can be skipped or added. Include the last power of two at most 1; their combined range covers every multiple of \(u\) from zero through \(\lfloor 1/u\rfloor u\). Every original feasible path extends to terminal loads all in \([1-u,1]\); any augmented extended path gives as good an original path by stripping the nonnegative fillers. This adds \(O(d\log(1/u))\) ordinary edges/stages. At root use \(R=[1-u,1]^d\) and \(b=\mathbf1\), giving a narrow terminal interval from the outset. Use the enlarged horizon to set \(D,\eta\).

At a split protect the outer direction \(\lambda=(E_\ell)_+/\|(E_\ell)_+\|_1\) (or zero) by an ordinary graph counter, so inner barycenter calls can instead minimize signed directions of our choice. On physical arc \(e\) count \(\lfloor H(\lambda\cdot c_e)/\eta\rfloor\) units, cap the total by \(\lfloor H(\lambda\cdot b+\eta)/\eta\rfloor\). All counts nonnegative. The original parent support gives some path in \(R\) satisfying this cap, whereas **every** cap-respecting path satisfies \(\lambda\cdot X\le\lambda\cdot b+2\eta\). This finite automaton has \(O(1+H^2/\eta)\) states and is rebuilt, never inherited. For \(\lambda=0\) omit it. The previous oracle’s convex scalar threshold penalty works also for a signed direction \(\beta\) normalized to \(\|\beta\|_1=1\) and any signed threshold: its objective coefficients still have absolute value at most one, the penalty remains convex, and mean approximation works in sup norm. The Markov lower bound for a random cheap label was not needed in this deterministic oracle.

## Initialize a genuinely narrow terminal box without enumerating all finest bins

As before choose a physical median. At the same time tile each original terminal parent interval \(R_i\) by intervals of length at most \(\delta_i\) (if necessary cover its last endpoint), and try these possibilities on the retained marker graph, with unrestricted left prefix and objective zero. At root the count is \(C^d\) by the filler; generally \(\prod_i(1+\operatorname{diam} R_i/\delta_i)\le C^d\), since \(\operatorname{diam} R_i\le4\Delta_i\) and the parent/child precision ratio is at most a constant times the new \(\rho_i\), whose product is \(C^d\). The true parent witness fits one candidate. A tiny constant kernel width, e.g. \(\delta_i/100\), initially permits only \(O(\delta_i)\) drift from \(R_i\).

We want the starting actual terminal range ultimately to have width \(O(\delta_i/(K L))\), where \(K\ge 10^3\) is a sufficiently large absolute constant. Do not enumerate all these bins at once. Instead, in \(O(1+\log L)\) geometric warm-up rounds let \(a_{j,i}=\delta_i(3/4)^j\) until \(a_{j,i}/100\) is within constant factors of \(\delta_i/(K L)\). Each round tiles the previous true widened range by intervals of length at most \(a_{j,i}\) and uses kernel width \(a_{j,i}/100\). Each axis has only a constant number of choices. A path in the earlier widened range supplies completeness. The chosen endpoint cannot drift outside the original \(R_i\) by more than the sum of the kernel expansions (plus outward grid rounding if employed), \(O(\sum_j a_{j,i}/100)=O(\delta_i)\), with small absolute constant. In the final warm-up round use intervals of length \(v_{0,i}=\delta_i/(KL)\) and this very kernel width, a further constant number of choices. The new genuine terminal support has width \(\le9v_{0,i}\). Let \(M_0\) be the reported terminal mean, rounded to a common sufficiently fine rational grid. Its distance from \(R\) is \(O(\delta_i)\) per coordinate. The original outer scalar cap holds throughout because it is an ordinary graph restriction.

## Barrier-steered localization of the prefix

Now perform \(T=\Theta(p+1)\) prefix narrowing rounds, with the old fixed per-axis prefix radix \(s_i\ge2\) rounding \((1+U_i/\delta_i)^{1/T}\); thus \(\prod_i s_i\le C^d\). Here \(U_i=\sup R_i+O(\delta_i)\), and a fixed envelope \(U_i+O(T\delta_i)\) also suffices below. Each round samples no randomness. At completion the prefix true support widths need only be \(O(\delta_i)\), not \(O(v_{0,i})\).

Write the last reported terminal mean as \(M_{t-1}\) and set
\[
 z_i=(M_{t-1,i}-M_{0,i})/\delta_i,\quad b_i=1-|z_i|,\quad
 \Phi(z)=-\sum_i\log(1-z_i^2).
\]
We will have \(b_i>0\) and \(\Phi\le d\). At round \(t\) choose a positive dyadic kernel halfwidth \(v_{t,i}\) between \(\delta_i b_i/(2KL)\) and \(\delta_i b_i/(KL)\). Set the signed original-cost objective proportional to \(\beta_i=2z_i/[(1-z_i^2)\delta_i]\), normalizing to \(\ell_1\)-norm one unless all zero. Take mean tolerance \(\kappa\le 2^{-10d}\min_i\delta_i/[10^6 (D+1)^2 (T+1)^2]\), also \(\kappa\le\eta/100\). This smaller inverse precision costs \(C^d\) times a polynomial, not an extra numerical-precision exponent per axis.

Enlarge the previous prefix box by its *previous* \(4v_{t-1}\) halo, partition each axis into \(s_i\) subintervals, with optional outward rounding to \(v_{t,i}\). Tile the previous true widened terminal box into subintervals of length at most \(v_{t,i}\) (rounding may enlarge this by a constant). Run the oracle on each pair of such boxes at the signed threshold \(\widehat\beta\cdot M_{t-1}+\kappa\), where \(\widehat\beta\) denotes the normalized objective. A previous support path no worse than its mean in this particular direction lies in one tested pair and implies success. Accept any passing pair, reporting its complete mean \(M_t\) to error at most \(\kappa\) (use the sum of left and right declared means plus the known marker, or the all-edge mean directly). This implies
\[
 \beta\cdot(M_t-M_{t-1})\le C\kappa\|\beta\|_1.
\]
The constant allows rounding at both ends. At the first prefix round the prior prefix box is unrestricted \([0,U]\), or \([0,U+O(\delta)]\) so every previous support path is included. All later prefix boxes are narrowed as specified.

The new true terminal support has width at most \(12v_{t,i}\). Both the previous mean and some point of the newly chosen tile lie within the previous true widened terminal interval (up to the \(\kappa\) mean tolerance and harmless outward endpoint rounding). Thus, writing \(\Delta z_i=(M_{t,i}-M_{t-1,i})/\delta_i\),
\[
 |\Delta z_i|\le C_0(v_{t-1,i}+v_{t,i}+\kappa)/\delta_i.
\]
One can take a fixed \(C_0\le100\) with the stated interval widths. If the preceding normalized change was at most a tenth of its then gap, the old and current \(b_i\) differ by at most a factor \(10/9\) in the needed direction. This is initially true at \(z=0\); by the chosen sufficiently large \(K\), the displayed estimate inductively gives \(|\Delta z_i|\le C_1 b_i/(KL)\le b_i/10\), and hence the same comparison of neighboring widths for the next round. The choice of \(\kappa\) is harmless here: while \(\Phi(z)\le d\), \(b_i\ge e^{-d}/2\), and all supplied tolerances are far smaller than \(v_{t,i}\).

Taylor's inequality for \(-\log(1-x^2)\) on this relative step has quadratic term bounded by \(C(\Delta z_i/b_i)^2\); its second derivative is \(2(1+x^2)/(1-x^2)^2\). The first-order term is precisely \(\beta\cdot(M_t-M_{t-1})\). While the barrier is \(\le d\) we have \(\|\beta\|_1\le 4 d e^d/\min\delta_i\). It follows that
\[
 \Phi(z+\Delta z)-\Phi(z)
 \le C\kappa\,4de^d/\min\delta_i+C_2d/(K^2L^2)\le d/(2T)
\]
on increasing \(K\) and shrinking the fixed tolerance constant if needed. Induction starting from zero proves the asserted positive gaps and \(\Phi\le d\) through all rounds. In particular \(|M_{t,i}-M_{0,i}|<\delta_i\) and
\[
 \prod_i b_i^{-1}=\prod_i (1+|z_i|)/(1-z_i^2)\le 2^d e^{\Phi(z)}\le(2e)^d.
\]
No logarithm needs to be evaluated by the algorithm: the gradient, gaps, radix tests and width choices use rational arithmetic. The barrier is analytical only.

## Final child certificate and complexity

The prefix widths obey the old contracting recurrence with every \(v_{t,i}\le\delta_i/(KL)\). Thus the final true prefix box has width at most \(\delta_i+O(\delta_i/(KL))\). The terminal box has width \(O(v_{T,i})\). Their difference minus \(c_e\) encloses the right load, and both full child boxes have width at most \(4\delta_i\). The final joint hidden terminal mean is within \(\delta_i+O(\delta_i)\) of the original parent allowed box, by barrier and warm-up. The returned marginal child means satisfy the same support and tiny-error invariant. The outer scalar graph cap gives \(\lambda\cdot(c_e+b_L+b_R-b)\le2\eta+O(\kappa)\). The coordinate step is at most \(\operatorname{diam}(R_i)+C\delta_i\), including its active-parent/active-child specialization, and at the root only its upper bound is needed. This reproduces the outer DFS proof with adjusted fixed numerical constants. If using a larger \(C\) in these diameter estimates, replace the original fixed \(152h\) constant by the corresponding absolute constant times \(h\) and choose the fixed proportionality \(h/\varepsilon\) sufficiently small. The timing proof still works verbatim with that common constant.

At each main round the ratio \(v_{t-1,i}/v_{t,i}\) is at most a fixed constant by the barrier step bound and dyadic rounding. Hence terminal tiling times prefix refinement uses only \(C^d\) oracle calls per round. The running box volume of prefix envelopes may use \(U_i+O(T\delta_i)\); the extra \(T\) is additive in normalized width and \(T=O(p+1)=O(1/h)\). By the old \(U\)-sum/AM–GM bound,
\[
 \prod_i(1+(U_i+O(T\delta_i))/v_{t,i})
 \le (C L)^d\Big(\prod_i b_i^{-1}\Big)\prod_i(1+T+U_i/\delta_i)
 \le (C' L/h)^d .
\]
For the last inequality write \(U_i/\delta_i=2k\rho_i U_i/h\), factor \(\rho_i\ge1\), use \(\prod\rho_i\le C^d\) and \(\sum U_i=O(d/k)\). The warm-up obeys the same or smaller leading volume. All smaller precision, extra scalar counters, finite-radix tilings and \(O(T+\log L)\) rounds add \(C^d\) and polynomial factors only. Dyadically round \(v_t\) as above, and quantize \(M_t\) to the fixed common \(\kappa\) grid; no iterative high-bit denominator explosion occurs. This proves the advertised deterministic bound. An exact small integer coordinate lift works as in the previous deterministic note, using exact prefix/terminal radix partition and no barrier coordinate there; the clipped integer state product is paid once. In particular \(\prod_i\min\{B_i+1,\sqrt{1+p}/\varepsilon\}\) is attainable up to the same \(C^d\) and polynomial factors.
