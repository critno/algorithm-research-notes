# Weak-monotone causal AND--OR derivations: approximation and certified exactification

This is a separate extension of STRICT-CAUSAL-AND-HYPERGRAPH-BMSSP.md. It does not remove the strict-monotonicity requirement from the exact theorem.

## Theorem

Use the same finite AND--OR derivation model, bounded tail arity r, nonnegative primary real labels, fixed source leaves, infinity for unavailable tails, and O(1) real-arithmetic rule evaluators. Instead of strict coordinate monotonicity/causality, assume every rule F satisfies on its finite domain:

* F is coordinatewise nondecreasing;
* F(x) >= max_i x_i;
* F(lambda x) <= lambda F(x) for lambda>=1 (subhomogeneity).

Assume the relevant domains are closed under nonnegative scaling and the perturbed evaluations below. For any 0<epsilon<=1, all finite optimum labels admit a deterministic simultaneous (1+epsilon)-approximation in O((n+m) log^{2/3}(n+2)) exact-real evaluation/comparison time, including an actual derivation witness. Zero and infinite optimum values are recognized exactly. The arithmetic operation count is independent of epsilon and the weight ratio. This is not a bit-complexity claim.

Examples include F(x)=max_i x_i+c with c>=0, F(x)=max_i(x_i+c_i) with c_i>=0, and F(x)=sum_i x_i+c. The min over incoming max-plus rules covers finite min--max reachability derivations (a minimizer chooses a rule and a maximizer chooses a tail). This is an AND--OR derivation result, not a theorem for arbitrary stochastic/nonterminating game payoffs.

## 1. Remove exact zero labels

A finite zero derivation can use only zero-valued tails, by weak causality. Determine the zero-optimum set by Horn closure: initialize designated zero sources; maintain a counter of not-yet-zero tails for each rule with F(0,...,0)=0; fire that rule when its counter is zero. This takes O(n+m) and produces witness rules at the first activation of each zero vertex. These witnesses form a DAG by chronological activation order. Conversely any zero derivation tree proves membership by induction on its height. Thus the closure is exact.

Fix all zero labels to zero and substitute their values into remaining rules. Delete rules into zero vertices. A remaining rule with no positive-variable tails and finite constant c has c>0 (otherwise its head would have been in the zero closure). Use a fresh fixed zero source q and a one-tail rule x->c+x for these positive constants. This preserves the evaluation at q=0 and gives a strict causal, coordinate-increasing interface. Its effective cost remains c. Incoming rules into fixed sources are never needed.

## 2. Strict perturbation

For each remaining ordinary rule of arity at most r, on positive tail labels define

    F_eta(x) = F(x) + eta sum_i x_i,
    eta = epsilon / (2 r n).

The remaining variable labels are strictly positive whenever finite; all originally zero vertices were removed or fixed. A positive original source remains unchanged. The new function is strictly coordinate-increasing because F is nondecreasing, and strictly causal in the primary labels because F>=max and eta sum_i x_i>0. The constant rule from the auxiliary zero source is strict at x=0 as well (and can be left unperturbed). Apply the exact strict AND--BMSSP theorem, using identity-copy trees for high tail incidence; do NOT perturb the identity-copy arcs. They add no original-rule depth.

Finite derivability is unchanged by perturbation: rules with finite tails have finite outputs in both problems, and no new rule is created except for the equivalent constant sources. In particular infinity labels are exact. Monotonicity and F_eta>=F show that every perturbed derivation value dominates its original counterpart, hence the perturbed optimum d_eta>=d.

## 3. Upper approximation and witnesses

The original optimum has a finite witness of depth at most n (counting original rules): if a node repeats along a root-leaf branch of a finite witness, the descendant value is at most the ancestor value by weak causality. Replace the ancestor's subtree with that descendant subtree, and use weak monotonicity at every enclosing rule. This does not increase the derivation value and strictly shrinks the tree. Repeat until no repeated node occurs on a branch. There are only finitely many such derivation trees (bounded depth and arity), so the finite optimum is attained in this family.

For lambda>=1,

    F_eta(lambda x)
    <= lambda [F(x)+eta sum_i x_i]
    <= lambda (1+r eta) F(x).

Induct on the depth ell of a chosen original derivation. Each perturbed child value is at most (1+r eta)^{ell-1} times its original value. Evaluate the parent using coordinate monotonicity and the inequality above; its perturbed value is at most (1+r eta)^ell times its original value. Constants and fixed sources satisfy the base case exactly. Apply this to an optimal original derivation to obtain

    d <= d_eta <= (1+r eta)^n d <= exp(epsilon/2) d <= (1+epsilon) d.

The last inequality holds on 0<=epsilon<=1. The strict algorithm returns a compact perturbed optimal rule DAG. Read this DAG in topological order and evaluate the ORIGINAL rules, restoring fixed zero arguments and their recorded zero witnesses as needed. The resulting actual derivation values p satisfy d<=p<=d_eta, so the approximation includes actual witnesses rather than merely numerical estimates.

The time bound follows from the exact strict theorem and linear preprocessing/recovery. A copy chain can be treated as identity in witness recovery. No numerical scale search is performed.

## 4. Certified exactification when the instance has a usable gap

Even with arbitrary real weights, the recovered original witness labels p give a simple exact certificate:

    p(v) <= F_h(p(tails)) for every h into v,

together with fixed source values, infinity convention, and witness correctness. Necessity holds for the exact optimum by the Bellman equation. Sufficiency follows by induction over every finite derivation tree, because p is a subsolution and the rules are monotone: p(v) is at most the value of any derivation of v. Since p itself comes from a derivation whenever finite, p>=d as well. This is an O(n+m) verification pass.

One may run the approximation with epsilon=1,1/2,1/4,..., recovering p and checking this certificate each time. Let M=max finite d(v)>0. Let g be the smallest strictly positive gap F_h(d(tails))-d(head) among rules with finite optimal tail values and non-source head (ignore zero heads already removed). If no such positive gap exists, set g=infinity. If epsilon M<g, every chosen perturbed rule h is tight for the original optimum: its selected perturbed candidate equals d_eta(v)<=d(v)+epsilon M, and monotonicity gives F_h(d(tails))<=F_eta,h(d_eta(tails))=d_eta(v). The gap assumption forces equality F_h(d(tails))=d(v). The chosen perturbed rule pointers form an acyclic DAG (strict causality of the perturbed rules, plus the zero witnesses), so evaluating the true rules on this DAG returns d exactly by induction. Certificate success is guaranteed by this stage.

The resulting deterministic gap-adaptive exact algorithm uses

    O((n+m) log^{2/3}(n+2) * (1+log^+(M/g)))

real operations (interpret the factor as 1 when no positive gap exists or M=0, and absorb the strict inequality at equality into the constant). Neither M nor g is needed by the actual algorithm; termination is certified. This is not a strongly polynomial exact bound on arbitrary real inputs, because g can be arbitrarily tiny. Exact recovery from a perturbed label by flooring also requires a specified numerical model; no ordinary word-RAM arithmetic on arbitrarily long rationals is asserted.
