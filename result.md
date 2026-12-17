# PC-90078: restrictions on the support of a shortest logical

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Partial solution.** For the frozen code of Qingyun Qian's
[Physics Commons #1147](https://github.com/OpenRSI-Foundation/physics-commons/issues/1147),
we use its pinned 620-column order, i.e. the two halves of 310 sites each
indexed by $(x,y)\in\mathbb Z_{31}\times\mathbb Z_{10}$, $10x+y$.
This calculation is independent of the earlier exclusion through 38.

Let $H_X=[A\ B]$ have the shifts $(0,0),(5,8),(6,7),(15,7)$ in A
and $(0,0),(14,8),(18,4),(20,6)$ in B; $H_Z=[B^T\ A^T]$.
We consider Z words $(u,v)$, meaning $Au+Bv=0$ modulo the subspace
$\{(Bt,At)\}$. Negating the site coordinates and exchanging sides
maps these words to X words. We check this permutation directly
on all the rows. Common translations permute the rows of both
matrices. All calculations are binary. Both ranks are 303; both
43-site supports in the challenge file pass the direct syndrome and
augmented-rank tests. In particular the distance is at most 43.

**Main result.** Among logicals of physical weight at most 43,
the least possible occupancy of the smaller half is exactly **9**,
in each sector. In Z the minimum weight subject to using at most
nine **left** sites is exactly **43**. All minimizers under this
restriction have split $(9,34)$: seven translation orbits of size
310, meeting exactly 62 logical classes in 35 supports each.
For X interchange left and right. In particular, any counterexample
to $d=43$ in Z must have at least ten left and nine right sites.

We also give short bases of the logical spaces: thirteen weight-43
words and one weight-46 word in each. This does not establish a
minimum weight for the last independent direction. We do not claim
a tighter unrestricted distance interval than the reported $39$ to
$43$. The small-side exclusions are computer-assisted. We describe
two complete enumerations and which calculations need a full replay.

## Single halves: exact result and logical quotient

**Claim 1.** Among nontrivial Z words supported only on the left
the minimum is 150; for the right it is 75. The subspaces of logical
classes they generate are complementary, of dimension seven each.
The minima are interchanged for X. These statements do not imply
that coset leaders of the same classes are supported on one side.

Let $\alpha$ be the image of $z$ in
$\mathbb F_2[z]/(z^5+z^4+z^3+z^2+1)$. Its first 31 powers are all
nonzero five-bit elements, and $\alpha^{31}=1$; the ring is a field
since all those elements are units. Both
$1+z^5+z^6+z^{15}$ and $1+z^{14}+z^{18}+z^{20}$ vanish at $\alpha$.
Define $C$ on 31 entries by
$f_i=c+\lambda(\alpha^i)$, for a bit $c$ and binary linear functional
$\lambda$ on the five-bit space. Then $C$ has dimension six and the
four weights $0,15,16,31$ with multiplicities $1,31,31,1$, by counting
a linear functional on the nonzero vectors.

Embed two components on even and odd $y$ respectively (repeat each
component five times). As all $y$ shifts of $B$ are even, $\ker B$
contains $C\oplus C$ in this representation. Similarly $\ker A$
contains the pairs $(f,f+c')$ with $f\in C$ and $c'$ a constant:
there are two even and two odd shifts. Binary ranks 298 and 303,
respectively, make the two containments equalities.

A left-only stabilizer has $At=0$ and hence $Bt=0$, so no nonzero
one exists. A right-only stabilizer has $t=(f,g)\in C\oplus C$
and its right part is $(D(f+g),D(f+g))$, where
$D=X^6+X^{15}$ and $X$ denotes the positive cyclic row-to-column
shift on the first coordinate. This follows by the vanishing
polynomial for $A$. On $C$, $D$ kills constants and maps homogeneous
linear forms bijectively to homogeneous linear forms since
$\alpha^6+\alpha^{15}\ne0$. Thus the right-only stabilizer dimension
is five, and every such nonzero stabilizer has weight 160.
This proves the two single-side minima and class dimensions.
Finally $B$ acts by a polynomial in shifts of orders 31 and 5, so
by Frobenius
$B^{2^{20}}=B$ since $31,5$ divide $2^{20}-1$.
Hence $\operatorname{im}B\cap\ker B=0$. If a left-only word in
$\ker A$ and a right-only word in $\ker B$ differ by a stabilizer,
the left word lies in that intersection and must vanish. This proves
directness, also checked by a rank of 317 after adjoining both spaces
to the 303-dimensional stabilizer space.

## Small exterior halves

**Claim 2.** A nontrivial logical of weight at most 43 must use
at least nine sites of each half. Equality in this occupancy bound
is attained by the challenge X support (34 left, 9 right) and its
image in Z.

Choose one half free, and enumerate the $k$ occupied sites on the
other (exterior) half. For every exterior site reduce its 310-bit
syndrome by the free columns, carrying the free vector used.
The sum of the reductions gives a residual and one free vector
$w$. The residual vanishes precisely when a completion exists.
Every free completion is then $w+\ker A$ or $w+\ker B$, respectively.

The program uses five 62-bit planes so the bit in position
$2i+b$ of plane $j$ is site $(i,2j+b)$. In the kernel every bit in
one five-site group is equal by Claim 1. A group with $a$ occupied
bits in $w$ contributes at least $\min(a,5-a)$ for any completion.
The sum of these bounds plus $k$ must be at most 43. The bit-sliced
expression adds one for any mixed group and a further one if the
second bit of $a$ is set; this is correct for all six possible
counts, independently checked on all 32 patterns. For survivors
the program checks every kernel translate and its actual weight.

The encoded basis consists of the free kernel vectors followed by
the 310 corrected exterior columns. It is independent by restriction
to the exterior coordinates. The audit compares residuals and
actual syndromes via their stacked rank. It checks that the encoded
vectors with both residual and tag zero contain every stabilizer,
and the dimension is exactly 303. Thus no nontrivial completion
is lost by the tag test. In the free-right case the five residual
coordinates label a site by its first coordinate, cycling once
through all 31 nonzero labels per 31 consecutive cyclic indices.
The optimized loop for the last exterior site tests exactly that
residue (or none for a required zero label).

For the cyclic enumeration use $t\mapsto(t\bmod31,t\bmod10)$.
The empty set and singletons are direct. In a larger set rotate
a largest gap to the last gap, between the last selected $t$ and 310.
All intermediate gaps are at most $310-t$, and $310-t\ge
\lceil310/k\rceil$. For the penultimate site $p$ the final site
must satisfy $2t\le310+p$. Conversely these caps with the actual
maximum of the preceding gaps enumerate every such normalized
set. Equal largest gaps may produce repetitions. Independently,
for each proposed final gap $g$, count compositions of $310-g$ into
$k-1$ positive parts bounded by $g$ by inclusion-exclusion. The
calculated totals agree with both logs. The more detailed dynamic program in
`gap.py` starts at 0, extends the current position by any step
from 1 to $g$, updates the five-bit sum by XOR and ends at
$310-g$. As in the search, it includes ties.

The independent controls recover both published supports from
their smaller sides when the cutoff is 43 and report no logical
with those same fixed exterior patterns at cutoff 42. The controls
are not an exclusion through 42 over all supports.

The following table gives the gap search counts. $N$ counts all
visits per orientation, $N_L$ those compatible when the exterior is
left (if right, all $N$ are compatible). $P$ is the number passing
the fibre bound for exact testing; $S$ counts stabilizer completions,
with subscripts indicating the **exterior** half. No nontrivial
completions occur. The empty support counts as a stabilizer.

$$
\begin{array}{r|r r|rr|rr}
k&N&N_L&P_L&S_L&P_R&S_R\\ \hline
0&1&1&1&1&1&1\\
1&1&0&0&0&0&0\\
2&155&5&0&0&0&0\\
3&15913&500&0&0&0&0\\
4&1223351&38315&2&2&2&2\\
5&74991572&2342973&0&0&1&0\\
6&3818334456&119319963&90&89&34&34\\
7&166098287958&5190596681&0&0&9&0\\
8&6301387614896&196918405996&2249&2226&1413&1402
\end{array}
$$

An exterior size $k=0$ to 7 uses the direct gap search; $k=8$
uses its accelerated last step. The C++ loops use exact unsigned
bit operations, five words per 310-bit mask and 64-bit counters.
The largest number of full exterior choices here, even before
normalization, is $\binom{310}9<2^{64}$. No floating-point test
or time limit cuts off a proof branch.

## A second solution method for the completions

Split each half into the 62-dimensional subspace of vectors
constant on each five-site fibre and the 248-dimensional subspace
of even parity on each fibre. The projection onto the former repeats
the fibre parity; call it $P$. Since five is odd this is a direct
sum. Both checks commute with $P$, and the free matrix $F$ ($A$
or $B$) is invertible on the even summand by Claim 1. For exterior
operator $D$ ($B$ or $A$) and exterior vector $e$, solve
$$
 Fx=D(I+P)e,\qquad Fy=DPe
$$
in the even and constant subspaces respectively. All completions
are $x+y$, with $x$ unique. For each unit $e$, the first solve
uses multiplication by $F^{2^{21}-3}$ on the right-hand side;
the exponent has binary digits 0 through 20 except digit 1 set.
Indeed $F^{2^{21}}=F^2$, since $2^{21}=2$ modulo 31 and modulo
10. Thus $F^{2^{21}-2}=I$ on the even part. The code also checks
the product for every location. Only four planes are needed since
their XOR is the fifth. The four-plane bound in the code is
checked on all 16 possible inputs.

The second solve uses just 62 rows. It is always possible if
the free matrix is $A$ (the full syndrome space and the image of
$A$ both have dimension 303). For free $B$, compatibility is
equivalent to
$$
 \sum_{(i,j)\in e} \alpha^{-i}=0.
$$
Here $e$ in the sum means the occupied exterior set. To see this,
apply the field-valued functional with coefficients $\alpha^{-i}$
separately on each parity of the syndrome. It kills the $B$ term,
and on either parity the $A$ term yields the displayed sum times
$\alpha^6+\alpha^{15}$, since the two even powers and two odd
powers have equal nonzero sums. The condition has binary rank five,
exactly the rank difference $303-298$, hence is sufficient too.

The linear map comparison in `mapcheck.py` checks, by stacked
rank, that the field condition has the same kernel as the physical
residual and that both even solutions agree on that kernel.
In this second search every surviving exterior support is emitted.
We solve for $y$ by elimination on the 62 positions. For $B$ its
two independent parity blocks permit separate minimizations over
64 translates each. For $A$ one can try all 128 choices. Zero
syndrome and row membership are checked on physical vectors.
If $2(43-k)<75$, two distinct light completions are impossible,
as their difference would be a nonzero free kernel vector of
weight below 75. Otherwise we check all translates of a solution.

For this search label sites instead by $(13t\bmod31,3t\bmod10)$,
also a cyclic ordering realizing the full translation group. Use
sorted positions $0=t_0<\dots<t_{k-1}<310$ subject to
$$
 kt_i\ge310i.
$$
Indeed extend the sorted sequence periodically by $t_{i+k}=t_i+310$.
The deviations $310i-kt_i$ are periodic, and rotating to start at
a maximum makes all subsequent deviations relative to it nonpositive.
Conversely every admissible start is such a maximum. Repetitions
are allowed. In particular when $k=9$ no two deviations in one
period coincide, by coprimality.

For $k=1,2,3$ the alternate scan is done directly in Python,
for $4\le k\le8$ in C++. The last support position, in a
free-$B$ run, is restricted to the required nonzero field label.
A dynamic program initializes with position zero and adds positions
in ascending order whenever the displayed inequality permits,
tracking the five-bit sum. These counts match the scans.
We also reduce all passing supports modulo translation. At eight
there are 2,118 left and 1,352 right orbits passing the bound.
To compare raw counts, multiply each orbit by the number of
maximizing starts (or largest gaps for the first search), divided by
the translation stabilizer size of the support: that many distinct
anchored sets occur. This recovers all $P,S$ entries for $1$ to
$8$. In particular none of the differing visit counts is taken as
an unexplained numerical tolerance.

## The boundary of nine left sites

**Claim 3.** Exactly seven translation orbits survive at nine
left sites, each of total weight 43. They yield 2,170 supports,
62 nonzero logical classes, 35 supports per class.

First, use the second method with $k=9$.
To avoid scanning the last three positions afresh, store the
triples satisfying the last three position inequalities in order
within buckets by the XOR of their three field labels. Match
the XOR of the first six positions (including zero), taking the
suffix in that bucket whose first index exceeds position six.
This exhausts precisely the compatible representatives by the
unique-start argument. We emit those with fibre lower bound
at most 34.

For an independent search, enumerate by horizontal multiplicities
$m_i$, using the physical 310-row elimination table. The set of
indices with odd multiplicity has odd size, at least three since
a singleton field label is nonzero. This set is proper and has
31 distinct rotations by primality. Keep the least integer bit
mask among them (it contains zero: otherwise shifting down
by one gives a smaller value). Horizontal rotation preserves
compatibility by the field condition. Assign one site count to
each such index and distribute all remaining pairs of counts as a
multiset of indices. The total nine is below the column capacity
ten. At least one odd count differs from five; at the first such
index, the count is invertible modulo ten. Normalize the sum of
the selected vertical coordinates there to zero modulo ten. A
unique vertical translation does this. For each count pattern
take the Cartesian product of all within-column subsets of the
prescribed sizes, subject only to this normalization. The order
of these factors is immaterial.

Independent counts use a 31-column dynamic program, starting
at count zero and field label zero. In column $i$, increasing the
total count by $a$ adds the label $(a\bmod 2)\alpha^{-i}$.
Use multiplicity 1 for count patterns or $\binom{10}a$ for actual
supports, retaining total nine and final label zero. Dividing by
31 and 310 respectively gives 213,503 count jobs and
6,532,492,987,200 compatible support representatives. The full
action is free: a support invariant under a nonidentity translation
would have size divisible by its order, which divides 310 and is
coprime to nine.

Both searches match this latter count. Take the lexicographically
first translated support (it suffices to move an occupied left
site to zero). The two lists after the fibre bound agree exactly:
one orbit has lower bound 33 and six have lower bound 34 on the
right. Solving both the 310-row and the split systems gives right
weight 34 for each. No second completion fits by the kernel bound.
Each resulting word raises rank 303 to 304; alternatively the left
weight is odd while every stabilizer has even weight on both halves.
The translated supports include the sector exchange of the
challenge X witness.

For the logical class count, reduce every translated vector by
**all** pivots of a triangular basis of the Z stabilizers, including
those beyond a nonpivot. Also compute the pairings with a basis of
$\ker H_Z$. These are complete invariants since
$(\ker H_Z)^\perp=\operatorname{row}H_Z$. The partitions coincide:
each support orbit meets the same 62 classes, five times each.
The seven explicit representatives are in `orbits.json`.

The proofs so far establish the claimed restricted distance.
They do not classify the case of nine **right** sites in Z. If
mixed Pauli errors are allowed, a nontrivial one must have a
nontrivial X or Z component, whose support is contained in the
union support. Thus the smaller-half bound of nine still applies.

## A short basis of each logical quotient

**Claim 4.** In each sector there is a basis of the 14 logical
directions with thirteen words of weight 43 and one of weight 46.
The following rank certificate is independent of the long searches.

In Z, let $D$ be the 310 translates of the challenge Z word and
$C$ the translates of the sector exchange of the challenge X word.
Each has rank seven modulo stabilizers. Their combined physical
rank is 316 and stays 316 upon adjoining the Z stabilizers. This
gives exactly the right-even hyperplane of $\ker H_X$: the kernel
has dimension 317, and right parity is nonzero on it, e.g. by
the single-side minimum 75. Every word of $C,D$ has even right
weight. The span of all seven nine-left orbits has physical rank
310 and equals the span of $C$ and the Z stabilizers.

Here is an additional Z support in the same zero-based order:

```
10 43 54 74 122 170 173 214 263 319 321 328 340 342 353 364
375 377 386 400 411 422 447 468 471 478 480 490 493 501 503 524
525 527 536 547 549 551 573 583 585 594 595 606 616 619
```

It has zero X syndrome and split $(9,37)$, hence is outside
the hyperplane. The translates of this word together with $D$
already have physical rank 317. To get thirteen 43s and one
46, choose the first independent rows modulo stabilizers from $C$,
then $D$, then add this word. Apply the verified sector exchange
for X. As a further check, the overlap matrix of the two resulting
bases has binary rank 14. These need not be mutually dual bases.
`short.py` verifies the ranks by elimination in both pivot
orders. A search for the extra support was heuristic; the certificate
does not rely on it or on optimality of that support.
