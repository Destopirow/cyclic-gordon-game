# Terminal spectra, affine replies and small endgames of the cyclic Gordon game

Research note, 14 December 2026. This does **not** solve
Isbell's winning-player conjecture for primes.

## 1. Rules, source and three results

As in [J. Isbell, *The Gordon Game of a Finite Group*, 1992](https://doi.org/10.1080/00029890.1992.11995894)
and [T. Niu, arXiv:2612.15582v1, §§1 and 5](https://arxiv.org/pdf/2612.15582v1),
begin at 0. A legal move uses a nonzero, previously unused step
and goes to a vertex not yet visited. White plays first. A player
with no move loses. A *terminal* play is inextensible, not
necessarily a longest play or optimal play. Three statements:

1. The **exact terminal length spectrum** for even N≥2 is every
   length from N/2 to N−1. For odd N≥9 it is every length from
   (N−1)/2 to N−2. For N=1,3,5,7 it is respectively
   {0}, {1}, {3}, {4,5}.
2. For any prime p≥5, after fixing White's first step to 1,
   no rule `d↦ud+c` for Black's reply to the preceding White
   step can guarantee even a legal reply through move 4.
3. For fixed r, the counts of each Grundy value among **all
   abstract admissible normalized r-step endgames** are eventually
   polynomial in the prime p. We compute all these polynomials for
   r≤4, valid for p≥11; in particular the number of Grundy-3
   r=4 states is exactly (p−1)(8p−59).

Niu's recent census gives the start winner through p=23 and
tests affine rules in a finite range; we do not duplicate its
large searches or extrapolate its winner sequence. The terminal
spectrum concerns possible plays, not achievable outcomes against
adversarial replies. Both winning parities occur in these spectra
in all sufficiently large cyclic groups. The endgame polynomial
counts allow states that may not arise from a play from the
empty position. Searches on Dec. 14 did not locate the stated
all-size refinements; no exhaustive priority claim is made.

## 2. Complete terminal spectrum

Write G=Z/NZ, G*=G\{0}. After ell moves the r=N−1−ell unused
steps and the r unvisited vertices relative to the current
position are subsets of G*. At a terminal state they are
disjoint, so 2r≤N−1 and ell≥ceil((N−1)/2). Also ell≤N−1
always; for N odd >1 a play of length N−1 would have used every
nonzero step and returned to 0, impossible because the sum of
those steps is zero.

**Reverse criterion.** It is convenient to write a reverse walk
(0,y_1,…,y_ell) with nonzero distinct vertices and distinct
nonzero increments T. Put V={y_1,…,y_ell}. Reverse that list
and subtract y_ell, so the forward play starts at 0. Its used
increments are −T. After normalizing the end of the forward
play to 0, its noncurrent visited vertices are precisely V.
It is terminal if and only if `−(G*\V)⊆T`.

**Common construction.** We use the classical prescribed-first
graceful-path theorem of [Cattell, *Discrete Math.* 307 (2007),
3161–3176](https://www.sciencedirect.com/science/article/pii/S0012365X07001215), independently
obtained by Flandrin, Fournier and Germa (1983) and Gvozdjak
(2004); see the exact endpoint statement and citations in
[Hicks–Ollis–Schmitt, §4, before Lemma 4.5](https://community.middlebury.edu/~jschmitt/papers/HicksOllisSchmitt2018.pdf#page=14).
It says that for every m≥1 and s∈{0,…,m−1}, there is an
ordering P of {0,…,m−1} beginning with s whose consecutive
absolute differences are precisely 1,…,m−1. We use only
an **endpoint** of a path, not a prescribed internal label
or prescribed pair of endpoints. This is a classical proven
upstream result; no modern conjecture or paper-only AI claim
is used for it.

Use a lower block a+P followed by an upper block b+reverse(P).
Both have size m, and their internal signed increments together
are all ±1,…,±(m−1), once each. The bridge is b−a. The first
block begins at a+s and the second ends at b+s. Optional
singleton z before or after the blocks gives one extra lump.
For terminality it suffices to examine unvisited vertices in
the central interval `I=[m,N−m]`: those outside I have
negatives among the small internal increments. In all cases
below the blocks and optional vertex are disjoint and in G*,
the listed large increments are distinct members of I, and
they include the negatives of I\V.

**Even desired length ell=2m.** In the target range we have
2m+2≤N≤4m+1. For m≥2 set
    a=min(m,max(2,N−3m+1)),     b=a+m,     s=m+1−a.
These are legal block parameters and 1≤s≤m−1.
The two blocks fill V=[a,a+2m−1]; the large increments
are m+1 (from 0) and m (bridge). If N≤4m−1 the two
blocks cover I. If N=4m, only N−m is missing; if
N=4m+1, only N−m−1 and N−m are missing. Their negatives
are indeed covered. Notice that N need not be prime.

**Odd desired length ell=2m+1, N≥2m+3.** In the target range
we have N≤4m+3. For m≥2 the constructions are:

| Range | a,b,s | extra vertex | large increments modulo N |
|---|---|---|---|
| N≤4m | a=max(2,N−3m), b=a+m+1, s=0 | z=a+m before blocks | a+m, −m, m+1 |
| N=4m+1 | a=m, b=2m, s=1 | z=1 after blocks | m+1, m, −2m |
| N=4m+2 | a=m+1, b=2m+1, s=0 | z=m after blocks | m+1, m, −(m+1) |
| N=4m+3 | a=m+1, b=2m+2, s=1 | z=3m+3 before blocks | 3m+3, 2m+2, m+1 |

In the first row a≤m and a≤N−2m−1, so V is
[a,a+2m], covering I; the first inequality puts a+m
in I, and the latter prevents a+m=−m. In the second row
the central omissions are 3m and 3m+1. In the third they
are 3m+1 and 3m+2. In the fourth they are m, 2m+1,
and 3m+2. Negating these lists gives respectively
subsets of the displayed large increments. Thus all rows
satisfy the reverse criterion.

For even N and ell=N−1 (the omitted case N=2m+2 of
odd ell), use the ordinary Walecki order
`0,N−1,1,N−2,2,…,N/2`. Its odd-numbered steps are the
negatives of the distinct odd integers and its even
steps the distinct positive even integers, so all are
distinct modulo even N. Small orders up to 8 are
enumerated by `verify_plays.py` directly from the rules,
including the exceptional odd spectra and the full
even spectra. A cooperative witness from the theorem
can be scaled to begin with any prescribed nonzero
first move when N is prime; this does not give a
winning reply.

## 3. Prime-order affine reply obstruction in four moves

Work in the field F_p with p≥5. Put b=u+c. After White's
step 1, Black's proposed step b must be outside {0,1,−1}.
Assume it is. A White third-step t is legal precisely when
    t ∉ S={0,1,b,−b,−1−b}.
At least one such t exists (for p=5 b is 2 or 3, each
giving |S|=4; for p≥7 it is immediate). Constant u=0
would repeat Black's own step. If u=−1, take t=b+1
to force the zero reply; it is legal except when
b=−1/2, in which case Black's proposed total displacement
ends at the already visited vertex 1 regardless of t.
If u=1, Black gives step zero at t=1−b. For this t
to be in S requires b=1/2, but then t=3/2 is legal
and gets the already used step 1.

Hence assume u∉{0,1,−1}. If Black can always reply
legally in move 4, each White step causing any particular
illegal reply must lie in S. The following forced-in-S
roots suffice:
    r_0=−c/u=1−b/u          (reply step 0),
    r_1=(1−c)/u             (reply step 1),
    r_s=c/(1−u)             (reply repeats t),
    r_v=−c/(1+u)           (return to vertex 1+b).
The earlier-vertex roots are also forced in S where
their denominators are nonzero. In particular r_0≠1.
Consider its other four allowable values.

- **r_0=0.** Then u=b,c=0. White t=−1 is legal and
  the reply ends at vertex 0 since the final position
  is 1+b+(1+b)t.
- **r_0=−b−1.** Then u=b/(2+b) and
  r_v=−b/2. None of its possible equalities with S
  is allowed: in characteristic p≥5 they force
  b=0 or b=−2, the latter making r_0=1.
- **r_0=−b.** Then u=b/(1+b), r_s=b².
  Here b²∈S implies `b²+b+1=0` because b=0,±1
  are already excluded. Then r_1=−2b, which
  cannot belong to S in characteristic p≥5:
  equality with 1 would force b=−1/2 and hence
  3/4=0, with b would force 3b=0, with −b−1
  would force b=1, and the other equalities
  force b=0 or characteristic 2.
- **r_0=b.** Then u=b/(1−b), r_v=b², again giving
  `b²+b+1=0`. Now r_1=−2. Of its possible
  equalities with S, the only admissible one is
  b=2 in p=7: the cases b=−2 or r_1=1
  give characteristic 3, and the others are
  immediately excluded. In p=7,b=2 the rule is
  u=5,c=4, and White t=6 is legal and gets t
  itself as the proposed reply, impossible.

Thus every possible rule fails by move 4 (or already
on its first reply). Isbell's prime normalization
implies the same conclusion for any nonzero White
first step by scaling, since affine maps form a
class closed under conjugation by such a scaling.
No statement about more adaptive rules follows.

## 4. Exact abstract endgame census

For an odd prime p, write D for the remaining step set and
A for the unvisited positions relative to the current
counter. Their common size is r. They avoid 0; in
addition `sum(D)∉A` because the current position is
`−sum(D)` and the initially visited 0 cannot be
unvisited. We call any such pair (D,A) *admissible
abstract*, without imposing reachability. The exact
transition, for d∈D∩A, is
    (D,A) ↦ (D\{d}, (A\{d})−d).
For a sequence of removed step indices I, the displacement
is its subset sum. An option is legal exactly when its
new subset sum is an A-label not previously used.
By remembering the set of indices and the available
labels, ordinary mex computes the SG value. The
distinct labels of A not among subset sums do not
affect the outcome, only the count of states.

Order the r step variables for the calculation; divide
by r! at the end. The equality pattern of subset sums,
including 0 and sum(D), is determined by which
homogeneous linear normals in `{−1,0,1}^r\{0}` (up to
sign) vanish on the step vector. Their rational spans
form a finite lattice of flats F, represented by the
sets of normals they contain. For all sufficiently
large primes the ranks of all row submatrices are the
same as over Q (any deterioration must divide some
nonzero minor). Consequently the incidence of the
finite lattice is unchanged. Exact-zero-locus counts
`P_F(p)` are the polynomials determined downwards by
    P_F(p)=p^(r−rank F)−sum_{F' strictly containing F}P_{F'}(p).
Discard flats which contain an axis (step zero) or
difference of two unit vectors (steps equal).
In F let c=1 if sum(D)=0 and c=2 otherwise, and let m
be the number of distinct allowed subset-sum labels
excluding both 0 and sum(D). For a chosen subset
T of these labels, |T|≤r, the number of A's realizing
exactly T is `binom(p−c−m,r−|T|)`. The SG computation
above uses exactly T. Thus for each Grundy value,
summing these terms against P_F(p) and dividing by r!
proves polynomiality as claimed. This is an all-r result
for sufficiently large p at each r, not a bound uniform
in r.

At r=4 the normal set has 40 elements, and the distinct
nonzero absolute minors of orders 2, 3 and 4 are
    {1,2}, {1,2,3,4}, {1,2,3,4,5,6,7,8,9,10,12,16}.
Hence p≥11 already works. The strata with too few field
elements for their distinct labels have count zero, so
setting corresponding choices of A to zero agrees
with the polynomial evaluation. More explicitly, if
p−c<m then that F cannot have an exact D tuple
because its m distinct labels must all occur in the
p−c allowed positions, and P_F(p)=0.
We record all counts as (p−1) times the entry below.
Omitted values are zero.

| r | SG | count divided by p−1 |
|---|---:|---|
| 1 | 0 | p−2 |
| 2 | 0 | (p−4)²(p−3)/4 |
| 2 | 1 | (2p²−11p+16)/2 |
| 3 | 0 | (p⁵−23p⁴+251p³−1531p²+4944p−6534)/36 |
| 3 | 1 | (p−5)(3p³−42p²+197p−306)/12 |
| 3 | 2 | (p−5)(4p−19)/2 |
| 4 | 0 | (p⁷−39p⁶+795p⁵−10965p⁴+105660p³−676140p²+2566976p−4361856)/576 |
| 4 | 1 | (2p⁶−71p⁵+1106p⁴−9548p³+47171p²−122762p+126024)/72 |
| 4 | 2 | (3p⁴−87p³+1007p²−5483p+11744)/2 |
| 4 | 3 | 8p−59 |

The rational flat certificate has ranks 0 through 4 with
1,40,362,680,1 flats; 598 survive the admissibility
filter. `endgames.py` computes the incidence by integer
minors (including the set of good primes), exact
label quotients, Grundy counts and coefficient polynomials.
A separate C++ replay enumerates actual abstract pairs and
uses literal relative moves, without any subset-sum
strata: `verify_endgames.cpp` agrees at p=11,17,
and gives the exceptional p=7,r=4 row (30,45,18,12)
where the characteristic-zero polynomials do not apply.

A structural observation explaining the rare values:
if all subset sums of D are distinct, an SG value at
least k requires k(k+1)/2 distinct labels in A.
Choose a child of value k−1 and iterate at each level.
There are at least k legal children at the root,
k−1 at the chosen child, etc.; children at different
depths have sums of different subset sizes, hence
distinct labels. In particular SG-3 r=4 states require
a subset-sum collision; the exact computation shows
their step vector lies in a flat of rank at least 2.

## 5. Independent replay and limitations

`verify_plays.py` uses the literal rules for the exact
small spectra and checks 213 construction witnesses
through order 30. It also rejects every locally legal
affine-rule opening for each of 14 small primes,
whereas §3 itself proves all sizes. `endgames.py` and
`verify_endgames.cpp` replay §4.
A preliminary Bézout derivation of the affine obstruction
and random shortest-terminal search were replaced by the
short proofs given here. No large winner search or
state-coverage claim is made. The next genuinely distinct
questions would be to control which near-terminal strata
can be forced from the start, or to prove/divert a more
adaptive response class. Counting abstract states alone
cannot choose the winner.

