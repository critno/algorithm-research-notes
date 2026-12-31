# Rectangular exponent extension: O(m^(579/400+epsilon)) time in linear words

This is an additional explicit exponent improvement to PROOF.md, reusing exactly its five weighted cases and local differentiation. We use only the *upper bound* from Amanov, van den Berg and Zuiddam, _Multiplying matrices via polynomials: exposition and barriers_, arXiv:2610.30054, https://arxiv.org/html/2610.30054v1 , Theorems 1.1–1.2 and Corollary 4.17. The paper defines the exponents directly by asymptotic tensor rank. It gives omega_F <= 9/4 and omega_F(1,k,1) <= 1+k+1/(4k) for k>=1/2, over every field. By permutation symmetry and homogeneity, for p>=k>0 the rectangular product of shape (k,k,p) has exponent at most
 T(k,p)=k+p+k^2/(4p).
No lower-bound claim is required. As in PROOF.md, realize arbitrarily small positive slack using a fixed bilinear formula with the indicated rational shape. Thus the theorem below is unconditional *relative to the stated published matrix multiplication upper bound*, not reliant on a conjecture. The word-RAM ring realization from PROOF.md applies also to these constant rectangular formulas. We do not claim a new fastest unconstrained-time scalar C4 algorithm: substituting the *full* rectangular product into the old method could improve its scalar time further at superlinear space (see §4).

## 1. Rectangular rank streaming for a panel

Fix rational k,p with p>=k>0, k+p>1. A graph-scale m product has rows and inner dimension O(m^k), cols O(m^p). Choose a fixed large integer t that is a power clearing denominators; a base bilinear formula of dimensions A=t^k,B=t^k,C=t^p has rank r<=t^(T+eta) for arbitrarily small fixed eta>0. This follows directly from their tensor-rank definition and choosing t sufficiently large in the subsequence clearing the rational denominators: constant-factor overhead is absorbed into eta. No use of arithmetic-circuit-to-rank conversion is necessary here. The fixed formula's three coefficient tensors need not be symmetric. Transpose/cyclic permutation of the trilinear matrix-multiplication tensor gives formulas of the same rank for the two reverse-product shapes as well.

Take D least depth such that t^(kD),t^(pD) pad the two dimensions. D=log_t m+O(1). Let d=floor(log_t(m)/(k+p)); t^((k+p)d) is at most m and at least a fixed fraction of m. Since k+p>1, d<=D for sufficiently large m. Use the tensor power of the formula with coarse depth D-d and leaf depth d. The two dense leaves have sizes t^(kd) x t^(kd) and t^(kd) x t^(pd), output t^(kd) x t^(pd), each O(m) words. The leaf rank r^d>=t^((k+p)d)=Omega(m) since the rank is at least the largest pair-dimension (flattening argument). Consequently a scan of all m input edge records per term is paid by the leaf product cost.

For a coarse term, obtain the coefficient of each input/output outer block by its mixed-radix digit product of the fixed coefficient tables: base A for row, B for inner, C for col. This is O(log m) arithmetic, not an explicit dense expanded tensor. Build the input leaves by a sparse scan and multiply. The number of terms is
 r^(D-d) = O(m^q') where q'=(T+eta)(1-1/(k+p)).
Their total dense product work per panel is O(r^D polylog m)=O(m^(T+eta) polylog m). As in PROOF.md §4 method S, each term contracts directly with the generated W wedge stream, adding the digit output coefficient times the local leaf entry and the two wedge edge weights. Adjoint W and direct wedge-edge derivative accumulated in the same scan; E Y^T, X^T E computed by the same rectangular formula with permuted axes; then sparse input scans with coefficient chain rule. All leaves and adjoints remain O(m) words, and constant extra leaf products per term fit r^D. This generalizes square streaming without assuming a large intermediate product fits in space.

For a bucket of M vertices of degrees approximately m^e, keep O(m^(1-e)) candidate vertices and split into panels of <=ceil(m^p) columns. In the numerical ranges below 1-e>=p, so number of panels is O(m^(1-e-p)). Product/input/gradient work over panels is O(m^(1-e-p+T+eta) polylog m). For each panel, generate W(a,b) via b-z edges with b in that panel and wedge a-z-b where deg(z)<=deg(b); ranking as in PROOF.md §1. A sweep over all panels emits O(m^(1+e)) wedges (plus O(m) sparse scans); each wedge belongs to precisely one panel. Repeat at most r^(D-d) times per panel. Total W stream and its gradient work is thus O(m^(1+e+q') polylog m). This is the key joint bound; we don't pay one full bucket scan for every panel.

## 2. Certified rational choice of thresholds

Set delta=179/400=0.4475, k=221/400=0.5525, D_H=ceil(m^delta), D_L=max(1,floor(sqrt D_H)). The high set count K=O(m^k), intermediate chosen b have dyadic bucket degree parameter e between delta/2=179/800 and delta. As before ceilings and dyadic boundaries change only constants. Choose panel column exponent p according to the following fixed ranges of e:

| e range | p |
|---|---:|
| [179/800, 9/40] | 13/20 |
| (9/40, 117/500] | 16/25 |
| (117/500, 1/4] | 3/5 |
| (1/4, 29/100] | 221/400 |
| (29/100, 179/400] | use ordinary square output tiling (PROOF.md method T) |

Endpoints of degree buckets are rounded to a power of two. For e below delta/2 or above delta due solely to integer/dyadic rounding, use the same first/last applicable method; at most constant factor changes. Every listed p>=k and <=1-e for its band. For the four streamed bands the upper bound on product exponent is 1-e_min-p+T(k,p), and on wedge exponent is 1+e_max+T(k,p)(1-1/(k+p)), neglecting arbitrarily small eta. The following exact rational inequalities (verified by accompanying script) have strictly positive margins from target 579/400:

| Band | Product exponent upper | Wedge exponent upper |
|---|---:|---:|
| first | 46277/32000 = 1.4461562500 | 1713569/1184000 = 1.4472711149 |
| second | 118517/81920 = 1.4467407227 | 1412345929/976896000 = 1.4457485024 |
| third | 111029/76800 = 1.4456901042 | 251255461/177024000 = 1.4193299270 |
| fourth | 461/320 = 1.4406250000 | 2253/1600 = 1.4081250000 |

The exact margins are, respectively, (43/32000, 271/1184000), (311/409600, 1711031/976896000), (139/76800, 4986779/177024000), and (11/1600, 63/1600). Small fixed rank slack eta can be absorbed into those margins (or allow arbitrary epsilon). For final high e>29/100=0.29, method T's product exponent from PROOF.md is 1.5+(9/4)/2-2delta-e <= 1.44; W generated once plus grouped-list scan overhead is O(m^(1+e)+m^(1+max(0,k-1/2))) polylog, below target because e<=delta. Cases A/C with all-high product tiled have exponent 1.5+9/8-3delta=1.2825; all other wedge/edge enumeration O(m D_H) by classification. Thus all five cases and the edge gradients use O(n+m^(579/400+epsilon)) deterministic total time and O(n+m) words. The graph is static and no hidden expected bounds occur. The result gives both total and every incident-edge simple four-cycle count.

## 3. Check scope and word RAM

We independently test actual unequal mixed-radix rank-term projections and their reverse local matrix products using a fixed 2 x 2 by 2 x 4 rectangular rank formula (two column panels of Strassen), leaf shapes 2x2x4; this test formula is not the asymptotically faster coefficient table from the published theorem. Exact rational exponent comparisons establish the listed sufficient margins separately. Full scalar/gradient identities and all five graph categories are already exhaustively/independently tested in PROOF.md's checker. Fixed degree coefficient field and modulus reconstruction (Section 6 of PROOF.md) use constant numbers of O(log(n+m))-bit words. Only the upper bound over characteristic zero is needed; no uncertain exact lower bound or nonuniform dynamic search for coefficients appears in the claimed algorithm (each constant formula fixed for the desired epsilon).

## 4. Comparison with unconstrained-time old method

Using 9/4 in the old square-exponent formula gives 16/11 = 1.454545..., so the rectangular streamed result 1.4475 improves even this. Using the full rectangular exponent directly without space limits on the classical high–medium product would balance
 (1-delta)+(1-delta/2)+(1-delta)^2/[4(1-delta/2)] = 1+delta,
 whose smaller root is delta=(7-sqrt(19))/6≈0.4401835. That ordinary method could have exponent ≈1.4401835 but potentially superlinear output/intermediate storage. We make no claim to beat that unconstrained bound, or firstness of the straightforward rectangular substitution. Our stronger result in this note is a certified *linear-space* time bound, including all-edge counts, obtained from rank streaming and explicit local derivatives; it also strictly improves the square-rank streaming time. The 1.4475 bound is the convenient rational feasible choice shown, not claimed optimal.
