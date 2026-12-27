# Prefix/suffix restricted Monge products via collapsed lazy profile histories

Private research, Dec 26 2026 afternoon. A simple independent transfer primitive, without Akiba guides or constrained-depth tuple family enumeration. Underlying range-add+chmax profile lazy collapse closely follows Koo--Moschetti arXiv:2611.37563v1 and sparse alignment note, specialized to arbitrary finite real anti-Monge factors.

## 1. Theorem

Given finite anti-Monge M (p x q), H (q x r) in condensed form, S=2+p+q+r+delta(M)+delta(H), preprocess ~O(S) time/space to answer

    max_{t in [a,b]} M(i,t)+H(t,j)

for arbitrary middle interval [a,b] and endpoint states i,j, in polylog exact time, comparison/real RAM. In particular all prefixes r and suffixes of middle layer: persistent profile histories with polylog entry and explicit ORIGINAL-output-coordinate profile lookup for each fixed (prefix endpoint, j). For arbitrary restricted subinterval via block compression, profile score lookup polylog but full original output jump-root materialization may need many original groups; no such root lookup bound stated for arbitrary subinterval. Witness maximizing t can be binary searched by restricting [a,b] halves, polylog.

Dynamic corollary: fixed M,H, editable intermediate scalar reward b(t) added once to score, arbitrary signed online contiguous range ADD and point replacement. Query any i,j and arbitrary allowed middle interval. Epoch E: worst query (E+1)polylog, amortized edit S/E polylog; immutable snapshot capture deamortization as bounded-length note gives both worst-case ~sqrt S at E=sqrt S, nearlinear space. This corollary is already subsumed by general bounded-length theorem but uses simpler specialized oracle. Range assignment unsupported.

## 2. Normalize prefixes for rank-one candidate update

For t=0,...,q-1 define P^t(u,j)=max_{s<=t} [M(u,s)+H(s,j)] and normalized actual profile

    F_j^t(u)=P^t(u,j)-H(t,j).

At first t=0 all F=M(:,0), uniform. All M columns available as nearlinear persistent absolute jump roots (each core changes one leaf in column sweep, scalar bases from border). At step t->t+1:

    F_j^{t+1}=max(F_j^t + Delta_j, M(:,t+1)),
    Delta_j=H(t,j)-H(t+1,j).

Delta is piecewise constant in j, nonincreasing because anti-Monge H; changes exactly at nonzero mixed differences in row boundary t of H, their number summed over all steps delta(H). Thus q+delta(H) total j bands, each applying identical map f -> max(f+Delta,M_new).

Three facts (direct from anti-Monge, no nonnegative reward premise):
1. If j<j', F_j^t>=F_j'^t pointwise: for every s<=t, H(s,j)-H(t,j) >= H(s,j')-H(t,j'), by anti-Monge. Take max.
2. Difference F_j^t-F_j'^t nonincreasing in u (P^t finite anti-Monge product, normalization constants cancel).
3. For any j in current band, old F_j^t+Delta_j minus M(:,t+1) nonincreasing in u: expand max over s<=t of M(u,s)-M(u,t+1)+H(s,j)-H(t+1,j); each term nonincreasing in u. Hence band update one crossing (old wins prefix, candidate wins suffix). First two facts hold again for completed t+1.

## 3. Outer persistent profile tree, collapsed map

Balanced outer segment tree on j (same as SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT Section3.2). At homogeneous node store current actual extremes (first j pointwise maximum, last j pointwise minimum), children possibly stale, cumulative pending additive constant U. A sequence of uniform add and chmax operations composes to f -> max(f+U,V). Let m0 be minimum profile at last synchronization, m*=max(m0+U,V) actual current min. For every stale member f>=m0, transformed exactly

    max(f+U,V) = max(f+U,m*).

So keep ONLY U and actual m*, no separate V. When applying full band update use Fact3 one-crossing splice on both extremes, increment pending U, update actual min. Partial operation pushes collapsed current tag into children. For each stale child extreme f, final f_new=max(f+U,m*) is actual homogeneous profile with j index <= parent min; by Fact2, f_new−m* nonnegative and nonincreasing in u. Therefore strict f+U>m* is a prefix, so push also one-crossing splice without needing separate monotonic comparison of stale original f. Set children's accumulated add tags plus U, actual new extremes/min; reset parent tag and continue. Rebuild internal extremes via child pointers. All modified nodes path-copied.

At one t step process disjoint j bands. Do NOT compare across mixed old/new snapshots: any full updated node is wholly inside an untouched homogeneous band. Before any partial descent push its prior homogeneous collapsed tag, then reset; mixture nodes touched only as partial ancestors and reset/identity pushes can be skipped. New homogeneous intervals are exactly true final profiles at t+1. This is same invariant as sparse alignment vertical floor bands, and handles arbitrary signed Delta. Root for completed step immutable.

Inner profile root arbitrary signed jumps with scalar base. One crossing found O(log p) simultaneous jump tree descent or log² by score binary search. Splice unchanged prefix/suffix absolute subtrees, compute one boundary jump, O(log p) new inner nodes. Uniform add base only. Outer band update O(log r) canonical nodes and pushes, polylog work/storage. Initialization outer O(r) with shared M(:,0) roots. Sum q+delta(H) bands, M-column roots p+q+delta(M) nearlinear. Thus all prefix outer roots/pending tags O(S polylog S), despite q*r possible actual floor profiles.

For requested prefix t and j, traverse one outer immutable root-to-leaf path and apply at most O(log r) collapsed maps bottom-up, each actual sync one-crossing splice. O(polylog S) temp nodes, release after query; actual P^t profile from normalized F plus uniform scalar H(t,j). Alternatively expand collapsed maps as max of O(log r) stored roots plus additive constants (sum of pending above each), no new root labels, as sparse alignment §3.3. Entry query polylog. For suffix product reverse BOTH u,t in M and BOTH t,j in H, preserving anti-Monge, apply prefix and map reflected coordinates.

## 4. Arbitrary middle interval through disjoint sparse table and redundant groups

Build balanced interval tree over t. For each nonempty tree block K=[l,r] preprocess prefix and suffix restricted-product histories WITHIN K. To avoid #blocks times large original outer dimensions, compress M rows and H columns on K before building. As in prior Monge box notes:
- M adjacent output row boundary active iff any M density between those rows and adjacent t cols BOTH inside K; groups R_K<=1+deltaM_K.
- H adjacent output column boundary active iff any H density between those cols and adjacent t rows BOTH inside K; groups C_K<=1+deltaH_K.
Take first row/col representatives rho,gamma, t0=first K. Differences from rep constant for all t∈K:

    M(u,t)-M(rho,t)=M(u,t0)-M(rho,t0),
    H(t,j)-H(t,gamma)=H(t0,j)-H(t0,gamma).

Hold throughout every smaller prefix/suffix restriction inside K, so recover original product entry by adding both offsets to compressed prefix/suffix answer. Build condensed representative factors using disjoint rectangle-density aggregation (core count no larger than local delta), boundary queries. At a depth K disjoint, sum |K|<=q and total local cores <=delta(M)+delta(H), thus total compressed dims and input size over all K levels O(S log S); histories ~O(S). Each block group map predecessor lookup polylog. No iteration over all p+r original endpoints per block. Build original factor entry oracles once.

For arbitrary [a,b], if singleton direct candidate. Otherwise choose minimal balanced t-tree node whose left child contains a and right child contains b. [a,b] is suffix of that left child + prefix of right child, disjoint. Query corresponding compressed histories with original row/col offset conversion, max of two. Polylog exact entry. Fixed prefix/suffix full original input can also retain full-original histories (one extra nearlinear build) if explicit original-row root needed. For arbitrary block restricted profile actual values available using compressed root plus row-group offset lookup; materializing full original jump array would need all row-group starts (could be many), not claimed polylog.

Witness: perform binary search by repeatedly splitting allowed [a,b] and choosing half whose restricted value equals optimum; finite, O(log q) restricted queries. Exact lex additive groups supported by same additive/order arguments; no finite large-M constraint.

## 5. Dynamic intermediate weights

Absorb snapshot b0(t) into M column constants, leaving core support unchanged. At epoch after E additive edits, residual b-b0 constant on at most 2E+1 middle intervals (point replacements separate singleton via delta=current desired-current). Intersect query allowed [a,b] with residual pieces. For each piece use static restricted product oracle + residual scalar (arbitrary signed). Take max; each path selects exactly one t, no ignored dirty state, exact. Build interval residual map by sorting additive boundary events O(E log S). Rebuild every E edits ~O(S/E) amortized. Capture immutable actual reward root, build next snapshot over next E updates, current old plus <=2E residual log, as DYNAMIC-BOUNDED-LENGTH-MONGE-BOX-FAMILIES §8. Worst ~S/E update and ~E query, E=sqrt S. Source/target indices arbitrary. No other vertices' rewards changing here; general bounded chain theorem handles those too.

## 6. Limits/further directions

Prefix-restricted histories are inherently indexed by TWO variables (t prefix endpoint and j family item). For fixed j increasing prefix t, or fixed t increasing j, profile differences have monotone direction along output u; but no global total ordered difference across arbitrary pairs with opposite movements. Therefore cannot simply flatten all (t,j) profiles into an ordered core matrix for next recursive multiplication without additional structure. Current bounded-length theorem still uses canonical disjoint restriction families and recursive core extraction. This prefix history gives useful transfer mechanism and simpler arbitrary middle interval queries, not unrestricted online signed arbitrary chain length.

Any fixed max-plus transfer L commutes with uniform shifts+pointwise max: L(max(f+alpha,g))=max(L(f)+alpha,L(g)). Could transform a whole historical profile circuit by replacing generator M(:,t) with L(M(:,t)), but to precompute arbitrary NEW restricted transfers for all history choices, must control families of generator products; open. Do not claim that merely reusing max circuit removes layer-count exponent.

Related primary: GGK ESA25 pair core theorem; Koo--Moschetti arXiv:2611.37563 lazy collapse prior; our static algebraic band update applies general antiMonge H row-core change profile, not weighted LIS-specific. No fine-grained lower bounds.

