# Deterministic worst-case deamortization of the Hexagon v3 guide-search recursion

Status: a conditional reduction against the stated deterministic structural Proposition 4 of Arkhipov/Grilnberger/de Vos (AI report, hexagon:2612.05898v3, Dec 2026), *Fully dynamic edge connectivity in n^{o(1)} update time*, https://hexagonmath.org/2612.05898v3 , downloaded as PRIOR-hexagon-2612.05898v3.pdf (36 pages). This note proves the deamortization from the proposition, not a new audit of its difficult structural and cost-data lemmas (§§6–10, Appendices). The source itself warns there is no complete human or formal verification. No external randomness, adaptive-adversary assumption, or random sample is needed in the following deamortization once a valid bounded-charge guide stream is supplied.

## Theorem

Fix a root guide H for an underlying physical graph G, with valid batches as in the source's Theorem 3 and cut domination parameter D satisfying |δ_G(X)|≤D|δ_H(X)| at all batch ends. Assume the source's deterministic Proposition 4 (the snapshot shortening/refinement and cost forwarding guarantee) for this recursive search. Given any uniform upper bound B_*≥D r_t+w_t+1 on every root batch charge, there is a deterministic algorithm that answers the search requirement of source Theorem 3 after every batch, in

    B_* · 2^{O((log n)^{7/8})}

worst-case time per batch and polynomial initialization/space, for any polynomial number U of batches. It works on any sequence satisfying the guide hypotheses, even if batches depend on earlier answers. Compared to Theorem 3, its dependence on a uniform maximum charge is worst-case, not amortized or expected at a specified update. If different instances have different known bounds B_*, sum their budgets.

This does **not** derandomize the guide sampler in source Lemma 2. In particular the source's near-linear expected root charge from rare sample changes is insufficient to apply the deterministic theorem with B_*=n^{o(1)}; we need a deterministic upper bound on actual root charges, or another mechanism.

## 1. Source interfaces used

Let ℓ=ceil(log₂(2n)), S=2^{ceil(ℓ^{7/8})}, R=2^{ceil(ℓ^{3/4})}, ψ=2^{ceil(√ℓ)}, h=ceil(log_ψ Q0), where Q0 bounds the root graph size polynomially. Depth d=O(ℓ^{1/8}) since next graph size ≤Q/√S as in source Proposition 4. A depth-j guide has cut bound parameter D_j=2^j D.

A batch has r structural edits and w cost edits, and the current structural coordinate x equals the cumulative r since initialization. Let Q be the predetermined size bound at this depth. For nonterminal depth, choose P=ψ^{floor(log_ψ(Q/S))}, so Q/(Sψ)<P≤Q/S. The snapshot grids have spacings L=P,P/ψ,…,1. For any shift z∈{0,…,P−1} use exactly the source's rule (16): most recent grid point at each spacing, clipped below at zero, rounded up to a completed structural batch end. This gives the permitted list of h refinements and their total length <P. On r=0 the list stays fixed. If r>0, and L is largest spacing with grid point in (x,x+r], source (17) bounds partial replacement structural length u<2ψL, if L<P. If L=P the full list is replaced.

Source Proposition 4 equations (12),(13): local work at depth j is at most
    S^{O(1)} ℓ^{O(j+1)} (D_j u + w + 1).
Forwarded r',w' satisfy
    r' ≤ R^{O(1)} u,
    w' ≤ R^{O(1)} D_j u + O(w).
For a full replacement take u=Q+r in the local bound, u=Q/S in the forwarding bounds. For cost-only batch u=0. Terminal depth directly answers in the same local-size bound, with u=r. Each depth has one incoming batch per root report, including empty batches. The sequence of edits forwarded to a child is determined by ancestor snapshots and input edits, and independent of choices/outputs of descendants. This independence is explicitly in source §5.3. It is essential for selecting shifts recursively, not a probabilistic assumption.

## 2. Deterministic multiscale shifts

For P=ψ^p use only ψ shifts indexed j=0,…,ψ−1:
    z_j = j(1+ψ+…+ψ^{p−1}) = j(P−1)/(ψ−1).
They are integral in [0,P−1]. At spacing L=ψ^a, a≥1, their residues mod L are j(L−1)/(ψ−1). Consecutive residues have distance (L−1)/(ψ−1)≥L/ψ, except the wraparound gap of size one.

Take any structural-coordinate interval (x,x+X] of integer length X<L. The number of shifts whose spacing-L grid meets the interval is at most Xψ/L+2. Indeed reduce the interval modulo L, splitting into at most two intervals on the residues' line, each meeting at most 1+length/(residue spacing) points. Endpoint conventions only improve or add the stated two. Hence the fraction is at most X/L+2/ψ. L=1 will never be in the large-spacing tests below.

## 3. One shift good for all backlog suffixes at one depth

Fix a batch index t and the full incoming stream to this depth. Consider root-index suffixes ending at t of lengths 1,2,4,…, clipped at t (at most H0=1+ceil(log₂ U)=O(ℓ) suffixes). Let X be the total r in any such suffix, so the structural interval is (x,x+X].

If X=0, no structural rebuilding occurs. Otherwise call a shift bad for that suffix if there is a grid crossing at a spacing L>ψ X. For each such spacing X/L<1 and the previous lemma applies. Sum X/L over geometrically growing L>ψ X: at most 2/ψ. Add 2/ψ per spacing, of which there are at most h. Thus at most (2+2h)/ψ fraction of shifts are bad for one suffix. Union over the H0 suffixes gives at most O(h H0/ψ)<1/2 for large n (small n handled as usual by direct polynomial-bounded computation). Therefore some shift is good simultaneously for every suffix: every large-boundary crossing at that depth in any selected suffix has L≤ψ X.

Notice this is a deterministic combinatorial statement about the shift list and one completely fixed stream, not an assertion that a chosen shift is random conditioned on its own past. In particular it applies to arbitrary stream contents.

## 4. Suffix charging

Fix such a good shift; take one selected suffix, length b batches, structural total X, cost edit total W. If X=0 all partial/full replacement charges are zero. Assume X>0.

A partial replacement at spacing L<P consumes length u<2ψL. The batch intervals on the structural coordinate are disjoint. There are at most floor(X/L)+1 of them meeting a spacing-L grid point in this suffix. Goodness implies L≤ψ X for every replacement. Hence the sum of partial u is bounded by

    2ψ Σ_{L<P, L≤ψ X} L (X/L+1)
      ≤ 2ψ (hX + 2ψX) = O(ψ(h+ψ)X).

Here Σ of those geometric spacings ≤2ψX. For full replacements, there are at most X/P+1 batches. If any occurs, goodness implies P≤ψ X. Then the total local full-rebuild charge is

    Σ (Q+r) ≤ Q(X/P+1)+X
             ≤ Sψ(X+P)+X = O(Sψ² X).

The corresponding total forwarding full-rebuild charge is

    Σ (Q/S) ≤ (Q/(SP))(X+P) ≤ ψ(X+P) = O(ψ² X).

Set Z_j=Σ_suffix(D_j r+w+1)=D_j X+W+b. Multiplying by source (12),(13), and using D_{j+1}=2D_j, ψ²,h≪R, yields simultaneous suffix bounds

    local work at depth j ≤ S^{O(1)} ℓ^{O(j+1)} Z_j,
    Z_{j+1} ≤ R^{O(1)} Z_j.

These have the same asymptotic form as source (18), but now hold for the particular suffixes ending at the chosen t. This is the key: full-rebuild local charge Q is never mistakenly propagated to the next depth; the forwarding bound uses Q/S.

## 5. Product of shifts and existence of a good replica

Enumerate all ψ choices of shift independently at every nonterminal depth. The depth bound d=O(ℓ^{1/8}) gives at most ψ^d=2^{O(ℓ^{5/8})}=n^{o(1)} replicas. All are actual deterministic executions of the source's snapshot/search algorithm, with the expanded shift family fixed at initialization. Each has its own mutable and persistent states. Number of replicas and per-replica polynomial space/time for initialization stay polynomial.

For any specific t, the root stream is fixed. Select one root shift good for all its dyadic suffixes ending t, by Section 3. This fixes the stream sent to the child independently of that child's shift. Select a good child shift for that stream and the same root-index suffixes. Continue down the hierarchy. The resulting vector is among the enumerated product replicas. On that replica the suffix bounds of Section 4 hold simultaneously at every level for every selected suffix. Iterating the forwarding inequality and summing local work gives

    total full-execution work on each such root suffix
       ≤ C_n Z_0,  C_n=2^{O(ℓ^{7/8})}.

This uses (d+1)log R=O(ℓ^{7/8}) and absorbs S and powers of ℓ, as in source (19). Since each root batch charge is ≤B_*, we have Z_0≤B_* b on a suffix of b batches.

The selection of this good vector is only an existence proof. We never need to compute which shifts meet the suffix criterion. The selected replica can vary with t.

## 6. Deterministic bounded-budget simulation

Initialize every replica before the first external batch. Give each replica an input queue. Whenever a root batch arrives append the batch to every queue and allow each replica at most 4 C_n B_* elementary steps on its unfinished search computations in chronological order, stopping earlier if its queue has caught up. Work may be paused mid-batch with explicit program state; as in source §2.2 the computation is ordinary operations with persistent structures. Count queue append, completion flags, and clock operations as polynomial-log overhead. The common root guide maintenance is external, and batch size r+w≤B_* (D≥1), so copying or sharing an immutable batch via pointer is within budget.

Say current if the queue including the just-arrived batch has finished and its latest stored result corresponds to that batch. This is maintained by a simple counter of processed batch indices. At every t some replica is current: choose the good product vector from Section 5. If its queue is behind, let a be the number of batches since its most recent emptied queue (or since initialization). It has used its entire time allowance for a consecutive batches through t, yet has unfinished work, so intrinsic work of those a batches is >4 C_n B_* a. Enlarge that suffix backwards to one of the selected dyadic suffixes of length b with a≤b<2a, clipped at t. All per-batch intrinsic work is nonnegative, and by Section 5 the work in this enlarged suffix is at most C_n B_* b≤2 C_n B_* a, a contradiction. The conceptual full-run intrinsic work remains well-defined even if a simulation has not reached that batch yet, because its shift choices and execution are fixed.

At a report, scan the completion counters of all ψ^d replicas and use the result from any current replica. This costs ψ^d=n^{o(1)} additional time, included in the total simulation budget (B_*≥1). If all incoming guide hypotheses hold, any fully current replica implements the source's deterministic correct search, so all current results meet its specification. No need to identify the good replica from Section 5, and no need to compare scores of many unfinished states.

Total worst-case time is
    ψ^d · 4 C_n B_* = B_* 2^{O(ℓ^{7/8})},
because the added ψ^d exponent 5/8 is strictly smaller than 7/8. Memory and initialization multiply source per-replica polynomial bounds by n^{o(1)}. Since the proof is pointwise in the realized stream and all replicas deterministic, it applies to adaptive streams as long as the guide validity and B_* promise are maintained.

## 7. Numerical charge checks and scope

A compact independent JavaScript check sampled 48 random structural streams (100 batches each) for ψ∈{16,32,64,128}, P=ψ³, Q=2ψ P, S=ψ for the toy coefficient ratios. It evaluated all repeated-digit shifts, all dyadic suffixes at each t, and the exact crossing counts. Across 4,800 report states the minimum fraction of shifts good simultaneously for all suffixes was 0.8125. The maximum ratio of the counted partial charge to ψ(h+2ψ)X was 0.984856 (our bound uses additional constant factors), and the corresponding full local charge divided by Sψ(1+ψ)X was 0.117736. This is only a check of grid counting, not of Hexagon's Proposition 4 itself.

The remaining general-mincut difficulty is a deterministic guide family with adequate coverage and small guaranteed root charge (for intermediate bounds e.g. B_*≈Λ rather than n). This deamortization removes the independent random-shift and random-replica issue for guide search. It does not convert the source's probabilistic first/second sampling into deterministic cut coverage or low recourse.
