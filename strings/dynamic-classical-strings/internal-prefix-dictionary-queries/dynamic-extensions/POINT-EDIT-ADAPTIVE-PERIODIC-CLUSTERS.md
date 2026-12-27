# Point substitutions: adaptive exact bordered-prefix count by short tokens and periodic clusters

This is NOT a worst-case polylogarithmic result. It complements the conditional square-root lower bound for arbitrary block moves: point-only updates still admit meaningful query-sensitive deterministic upper bounds without contradicting that lower bound.

## Theorem

Binary fixed-length text S, parameter L with 1<=L<=O(log N) (and L-bit words fitting a word-RAM word). Maintain O(NL) occurrence records, deterministic soft-O(L^2) worst-case update plus the polylogarithmic dynamic exact LCE interface. For a query [l,r] of length >=L let C be the number of clusters of occurrences of P=S[l,l+L) with starts in the inclusive range [l+1,r-L] (half-open text convention; see below), splitting whenever consecutive starts differ by more than L/2. Query takes soft-O(L(1+C)). A short query is answered by ordinary prefix function. In particular L=O(log N), C=polylog N gives polylog updates and queries; long globally periodic regions with huge occurrence counts may have C=1. Arbitrary alphabet can use explicit polynomial-log-length tuples (extra polynomial logarithmic factors) or exact dynamic string handles rather than one binary word.

Use 0-based half-open query [l,r). Thus qualifying long starts are integers k in [l+1,r-L], and endpoint positions are inclusive indices j in [l,r-1]. When r-l<L simply run the prefix function on this short fragment.

## 1. Short-word data structures

For every occurring word of each length 1,...,L maintain its sorted start set with rank count, successor, and first-gap-over-threshold queries. A deterministic balanced BST over start positions augmented with maximum successor gap supports each operation in O(log N). Inserting/deleting a position changes only its own gap and the preceding position's gap. Use exact word keys (binary packing plus length) and a balanced dictionary. No probabilistic hash is necessary.

There are O(NL) total start records. A point substitution at position x alters at most k occurrences of length k, so O(L^2) records across all lengths. Old/new k-mers can be obtained by reading O(L) chars around x and forming each packed window in word O(1), once this local window is available. Maintain exact LCE separately by deterministic dynamic string equality/LCE, e.g. PILLAR implementation of Kempa--Kociumaka. Preprocessing is O(NL polylog N) including the exact string structure.

## 2. Counting endpoints with a short border

Compute the ordinary prefix function of S[l..l+L-1] to find the set U of lengths k<=L for which the word P_k=S[l..l+k-1] is unbordered. Any prefix with a proper border of length <=L has a unique shortest nonempty proper border, and this border is itself unbordered: otherwise its own shorter border would be a shorter border of the entire prefix.

Conversely, at any endpoint j, at most one unbordered P_k can be its proper suffix: if P_k and P_h with k<h both are suffixes, P_k is simultaneously a prefix and proper suffix of P_h, contradiction. Thus U gives disjoint endpoint classes. For any inclusive endpoint interval [a,b] within [l,r-1], its short-bordered endpoint count is exactly

    short(a,b) = sum_{k in U} rank_count(P_k; starts in [max(l+1,a-k+1), b-k+1]).

An empty start range contributes zero. This is O(L log N). It includes precisely proper borders because every start exceeds l. No double-counting correction or inclusion-exclusion inside this sum.

## 3. One periodic cluster is an arithmetic progression

Let k<k' be consecutive starts in the length-L word's global occurrence set whose gap q=k'-k<=L/2. The word P_L has period q. Let p be its minimum positive period; p<=q. By Fine--Wilf, since p+q<=L, gcd(p,q) is a period, so p divides q. The two copies overlap by at least L/2 and start at a multiple of p, so their concatenated union is p-periodic. Every start between k and k' congruent to k modulo p gives another full occurrence. Since k,k' were consecutive, necessarily q=p.

Therefore all small consecutive gaps of P_L equal its same minimum period. On any range of start positions, each cluster is a full arithmetic progression (or singleton). Read its first/last and next first with the maximum-gap augmented tree; each cluster costs O(log N) to find, independent of its population.

## 4. Merging all full matches of a cluster in polylog time

Every start k in the cluster gives a full match interval [k,k+LCE(l,k)), clipped to query end r. Length is >=L, all consecutive start gaps <=L/2, so the union is contiguous.

For a singleton evaluate one LCE. Otherwise let k0 be the first start, kt the last, and p the common step. Let A be the maximum length of p-periodic prefix of the pattern suffix S[l:r), and R the maximum right-open endpoint of p-periodicity of the text starting at k0 and clipped at r. Compute

    A=min(r-l,p+LCE(l,l+p)),
    R=min(r,k0+p+LCE(k0,k0+p)).

The AP copies jointly lie in the p-periodic segment, hence R>=kt+L. All cluster starts are congruent modulo p and match the same initial period block of P. For any start k, if A != R-k, its clipped match length is exactly min(A,R-k). Indeed before that length periodic blocks coincide; if one sequence breaks periodicity earlier than the other, they mismatch at that position (and if a query boundary occurs first they are simply clipped). If A=R-k, both blocks may break at the same aligned position and continue matching, so compute the exact LCE for this only possible exceptional start.

The baseline endpoint min(k+A,R) is nondecreasing in k. Consequently the maximum actual match endpoint is obtained by evaluating the exact LCE at kt and, if it belongs to the cluster, at k=R-A. These two checks suffice; no progression enumeration. This handles artificial capping at r as well, since actual endpoints are clipped at r.

Collect the C resulting intervals in order of first start. Merge overlaps by linear sweep, obtaining pairwise disjoint union intervals I_1,...,I_s, s<=C.

## 5. Exact result

Every endpoint having a border of length >L is covered by a full match from a length-L occurrence's start k>l, hence belongs to the long-cluster union. Conversely every endpoint in one of the full match intervals is bordered, even those reached by fewer than L characters. Therefore

    B(l,r) = short(l,r-1) + sum_{I=[a,b] in merged union} ((b-a+1)-short(a,b)).

The sets I are disjoint. The formula correctly counts all endpoints only once. Time O(L(1+C) log N + C * dynamic-LCE-time), plus O(L) prefix function. Deterministic, all exact.

## 6. Limitation and usage

Worst-case C can be Theta(N/L), e.g. many isolated long occurrence blocks separated by unrelated text. This theorem gives no general polylog result, and the worst-case complexity of the direct algorithm is linear up to logarithms. It can be run adaptively together with the previous square-root static-block method or a linear prefix-function scan, making no worse claimed general bound. The advantage is cheap polylog point updates and polylog queries on either sparse long-prefix occurrences or a small number of dense periodic clusters, with a very simple data structure. The proof uses the same standard AP maximum-extension phenomenon as the earlier block-crossing lemma, but here jumps through global occurrence clusters using a short-word ordered set.

The related exact conditional lower bound under noncopying arbitrary cut-paste is in BLOCK-MOVE-OMV-LOWER-BOUND.md; this point-only data structure is not appropriate for that operation.
