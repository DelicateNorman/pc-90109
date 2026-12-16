# Product-state bunching for three arbitrary qubit bases

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
software, verification and writing.

## 1. Results

Fix a complex spatial Gram matrix $H$ and let $S$ be any complex
positive semidefinite matrix with diagonal one. These are two
different spaces: only the **spatial** vectors in the next theorem
are restricted to a plane. Internal vectors can have any dimension.
The question [PC-90109](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90109)
asks whether
$$
 \operatorname{per}(H\circ S)\le \operatorname{per}H
\tag{1}
$$
can fail for five or six photons. For a physical contraction these are
the all-in-a-subset probabilities with product internal states, versus
identical photons [1]. A common positive rescaling of $H$ is harmless.

**Theorem (computer-assisted).** Inequality (1) holds in both families:

1. $H$ is the Gram matrix of **three arbitrary orthonormal bases**
   of $\mathbb C^2$, concatenated ($n=6$).
2. $H$ is the Gram matrix of **two arbitrary orthonormal bases and
   any fifth unit vector** in $\mathbb C^2$. In this case the stronger
   permanent-on-top property holds.

For these normalized families equality holds exactly when the
internal rays agree on each connected component of the graph
$i\sim j$ for $H_{ij}\ne0$, $i\ne j$. In either family (1) continues
to hold under relabelling, diagonal congruence and addition of any
nonnegative diagonal matrix. Thus there are also full-rank examples
of the exclusion, not just rank-two ones. We give a quantitative
neighborhood in Section 7.

The six-site assertion includes the octahedral example in Schubr
[2, Theorem 1.9]: the three Pauli eigenbases have permanent 15 and
Schur power norm 21. Thus the operator bound used at five sites
**fails** at six, even for the most symmetric example here. Our
certificate subtracts noncentral contraction squares which are
nonnegative on product tensors. We use exact Bernstein inequalities
away from coincident bases and a separate analytic estimate near them.

This is a partial result. We do not cover general rank-two frames,
arbitrary spatial Gram matrices or arbitrary entangled internal states.
The seven-photon enhancement [3] and the five-photon entangled
enhancement [4] concern different regimes. We do not determine the
minimum photon number.

## 2. Conventions and reductions

Put $h_\pi=\prod_i H_{i,\pi(i)}$, $p=\sum_\pi h_\pi$, and define
$s_\pi$ similarly for $S$. Write $P_\pi$ for reordering tensor
factors so that output slot $i$ takes input slot $\pi(i)$.
This is a unitary anti-representation, equivalently a representation
of the opposite group. For $s=\bigotimes_i v_i$ and
$S_{ij}=\langle v_i,v_j\rangle$ (conjugate-linear first slot),
$$
 s_\pi=\langle s,P_\pi s\rangle,\qquad
 \operatorname{per}(H\circ S)=\langle s,T(h)s\rangle,\quad
 T(c)=\sum_\pi c_\pi P_\pi .
\tag{2}
$$
Hermitian coefficients mean $c_{\pi^{-1}}=\overline{c_\pi}$.
Let $E$ be the average of $P_\pi$, the symmetric projector.
Then $\langle s,Es\rangle=\operatorname{per}(S)/n!$.
A product of unit vectors is symmetric exactly when all rays agree:
test every transposition. The bound $T(h)\preceq pI$ on **every**
unitary module is the permanent-on-top (POT) condition [2, Lemma 2.1].
Its use is unchanged by taking the opposite group.

We recall two standard representation facts used below. On $j$-subsets
the matrices $R_\pi$ have a one at $(J,\pi J)$ for each $J$.
For $j\le n/2$ the constituents are $(n-r,r)$, $0\le r\le j$,
each once (Young's rule; see [2, Section 11.1]).
If $H$ has rank at most two, $T(h)$ vanishes outside the two-row
shapes, and on $(n-r,r)$ has rank at most $n-2r+1$. Indeed $h_\pi$
is a matrix coefficient of $(\mathbb C^2)^{\otimes n}$. Under
Schur–Weyl duality the multiplicity is the dimension of the
$\mathrm{GL}_2$ module $\det^r\otimes\operatorname{Sym}^{n-2r}$,
namely $n-2r+1$. Orthogonality of matrix coefficients, using real
orthogonal models of the irreducibles, gives a sum of at most this
many rank-one matrices on the corresponding block. The same
vanishing statement is preserved under linear combinations of
coefficient lists; the rank bound need not be.

Thus at five and four sites it suffices to check the pair module.
At six sites the triple module detects every possibly nonzero
block of $T(h)$, but the contraction squares below can act outside
it as well. We give two ways of checking **all** blocks.

## 3. Three bases: coordinates and contraction squares

Write the six columns in three consecutive pairs. Ignore individual
nonzero scalings for (1), since all $h_\pi$ acquire the same positive
factor. Choose the first two bases to maximize, over pairs of bases,
the smaller of the two squared overlaps between a ray in one and
the two rays in the other. Swapping the rays of an orthogonal pair
does not change this number. By a unitary, rephasing and ordering,
the columns may be written as the pairs
$$
  (1,t z_j)^{\mathsf T},\quad(-t\bar z_j,1)^{\mathsf T},
 \qquad (z_0,z_1,z_2)=(0,1,a+ib),\qquad u=t^2,\quad 0\le t\le1 .
\tag{3}
$$
Indeed the first pair is the standard basis. Select the ray closer
to the first coordinate in each remaining pair, and make the second
pair real. The maximality choice implies $a^2+b^2\le1$ when $t>0$,
because $u/(1+u)$ is the selected smaller squared overlap.
Complex conjugation of both Gram matrices permits $b\ge0$. At
$t=0$ all bases coincide and we may use $a=b=0$.

For $a<0$ and $t>0$, the squared overlap of the first ray of the
second basis with the second ray of the last is
$$
 \frac{u|1-z_2|^2}{(1+u)(1+u|z_2|^2)}>\frac{u}{1+u}.
$$
Its complement is therefore at most $u/(1+u)$, or
$u(1-2a)\ge1$. This forces $u\ge1/3$. The two boxes
$$
 [1/128,1]\times[0,1]^2,\qquad
 [1/4,1]\times[-1,0]\times[0,1]
\tag{4}
$$
suffice for $u\ge1/128$. We deliberately allow surplus points in
these boxes. For the unnormalized columns (3), $h_\pi$ is a
polynomial of degree at most four in each of $u,a,b$. Each
nonconstant column occurs twice, and the number of crossings
between even and odd slots is even. Thus the degree in $t$ is
at most eight and only even powers occur.

**A noncentral product test.** Number sites from zero. For each
two-subset $A$ of the six slots, use the 48 pairs of orderings
$(l,r)$ of $A$ and its complement. Define
$$
 Z_{lr}=\langle v_{l_0},v_{r_0}\rangle
     \bar v_{l_1}\otimes v_{r_1}\otimes v_{r_2}\otimes v_{r_3}.
$$
The bar denotes the conjugate vector in a fixed orthonormal basis.
For each cut take 48 complex numbers $c_{A,lr}$ summing to zero.
Define $w_\pi$ by adding $c_{A,lr}\overline{c_{A,l'r'}}$ to the
coefficient of the following permutation, for every cut and every
ordered pair of rows:
$$
 \begin{array}{c|cccccc}
 i& l'_0& l'_1& r_0& r_1& r_2& r_3\\ \hline
 \pi(i)& r'_0& l_1& l_0& r'_1& r'_2& r'_3 .
 \end{array}
$$
Expanding the norm, with the conjugations as shown, gives
$$
 \sum_\pi w_\pi s_\pi
   =\sum_A\left\|\sum_{l,r}\overline{c_{A,lr}}Z_{lr}\right\|^2
   \ge0,\qquad \sum_\pi w_\pi=0 .
\tag{5}
$$
In fact $\langle Z_{lr},Z_{l'r'}\rangle=s_\pi$.
This uses the partial-contraction idea behind Pate-type
partial-swap inequalities [5, Section 4], retaining labelled
coefficients rather than averaging to characters. Positivity is
required only on product tensors. We do not assume $T(w)$ is PSD.

## 4. The six-site computation

On each of 52 closed boxes write $h$ in the tensor Bernstein basis
of multidegree $(4,4,4)$ in local coordinates on the unit cube.
For each of the 125 coefficient lists $h'$ put $p'=\sum_\pi h'_\pi$.
The files in `certificates/` give a different choice in (5) for each
list. For $\delta=2^{-34}$ the checks establish $p'>0$ and
$$
 20 I-\frac{20}{p'}T(h')-T(w)-20\delta(I-E)\succeq0 .
\tag{6}
$$
Multiply (6) by $p'/20$, evaluate on the unit product $s$ and
use (5). Bernstein weights are nonnegative and sum to one, so
summing gives
$$
 p-\operatorname{per}(H\circ S)\ \ge\
    \delta p\left(1-\frac{\operatorname{per}S}{720}\right).
\tag{7}
$$
This interpolation uses $h'$ and $p'$ linearly **after** undoing
the scale in (6). In particular no interpolation of eigenvalues or
of normalized $h'/p'$ is involved.

**Data and coordinates.** Each decompressed file consists of signed
little-endian 32-bit integers. First come three lower/upper pairs
in units of $1/128$ in order $u,a,b$. Then for each control in
lexicographic order (last index fastest) come the 15 cuts ordered
by increasing pairs, the 48 rows ordered lexicographically by
$(l,r)$, and real then imaginary parts, in units of $2^{-21}$.
Closed grid coverage and the coefficient sums are checked.
The proof only needs the listed data, not the method used to find them.

**First verification.** `verify.py` uses Lagrange interpolation at
$-2,-1,0,1,2$ on each axis, treating $u$ formally by putting a
factor $u$ on even-to-odd transitions and none on the reverse ones
in place of two factors $t$. In the local Bernstein expansion of
degree $m$, $x^j$ has coefficient $\binom{i}{j}/\binom{m}{j}$
at position $i$. Denominators are cleared by a common positive
factor on each box. $R(w)=\sum w_\pi R_\pi$ and $R(h')$ are
formed on the 20 triples. For (6) it suffices there to delete
one row and column, since the all-ones vector is in the kernel.
Realify the remaining Hermitian matrix $K$ and require positive
coefficients of $\det(xI+K_{\rm real})$. Eigenvalues are real, so
this excludes both negative and zero eigenvalues.

For clarity, on triples the four constituents have dimensions
$1,5,9,5$. Complementation $J$ of the triples is $+1$ on the
first and third and $-1$ on the other two. Indeed the constant,
single-site, pair and triple inclusion functions span a nested
filtration of these modules; modulo the preceding space, complement
acts by $(-1)^j$ at level $j$ by inclusion-exclusion.
The trivial block of $T(w)$ is zero. By finite-group Plancherel
the remaining squared Fourier mass outside these four blocks equals
$$
 B=720\sum_\pi |w_\pi|^2
   -5\|R(w)\|_F^2-\|R(w)+J R(w)\|_F^2.
$$
Each omitted irreducible block of dimension $f$ contributes $f$
times its squared Frobenius norm. The sign block is tested directly,
and all other omitted dimensions are at least 5. Thus
$B<5[20(1-\delta)]^2$ and the sign test suffice since $T(h')$
vanishes there. The code uses bounded signed 64-bit integers for
the contraction sums: before scaling, 96 times the sum of squared
integer moduli bounds the absolute sum including intermediate
real products, by Cauchy on 48 rows per cut. Subsequent polynomial
operations and squared norms use arbitrary precision.

**Independent verification.** `replay.py` does not need the omitted-block
bound. It samples actual columns with $t,a,b=0,\ldots,4$ and uses
a Vandermonde inverse with $u=0,1,4,9,16$. It checks all ten
nontrivial blocks for every control, by complex fraction-free
elimination with positive leading pivots and exact divisions.

Here is a way to verify the completeness of this second check without
a character table. For each shape $(6),(5,1),(4,2),(4,1,1),(3,3),(3,2,1)$,
take the space of words with the prescribed symbol counts. For each
ballot word, place the sites in their symbol rows in increasing order,
and antisymmetrize over permutations within the resulting columns.
The program checks independence and stability of their span under
every transposition by exact ranks. Include also the sign twists
except for $(3,2,1)$. The matrices $B^\ast P_\pi B$ in these bases
are forms (the basis columns $B$ need not be orthonormal).
Their concatenated entries, one row per permutation, give a
$720\times720$ matrix of rank 720 even modulo 1000003.
Thus the joint action is faithful. Positivity of a Hermitian group
element in this action implies positivity in every unitary action:
interpolate a real polynomial square root on its finite spectrum
and use faithfulness to lift the square identity. This proves (6)
in particular for every internal dimension.

## 5. Nearly coincident bases

For $u\le1/128$ return to **unit** columns in (3) with
$|z_j|\le1$. Split the even and odd columns into two triples,
the two sides. Every squared overlap between sides is at most
$q=4u\le1/32$, because the numerator of an overlap in modulus is
$t|z_i-z_j|$. Within either side, every squared overlap is at least
$1-q$ by orthogonality of the pairs.

For a list of six unit vectors let $x,y$ be the tensors of the
two triples, independently and uniformly reordered within each
side. For $0\le k\le3$ use the partial contraction
$$
 T_k(x,y)_{R,S}=\sum_I\overline{x_{I,R}}y_{I,S}
$$
over the first $k$ slots, with empty tuples when needed. It has
norm at most $\|x\|\|y\|$. For the Gram matrix $G$ of the list put
$U_k(G)=\|\mathbb E T_k(x,y)\|^2$. Then
$$
 \frac{\operatorname{per}G}{36}=\sum_{k=0}^3\binom3k^2 U_k(G).
\tag{8}
$$
Indeed the inner product of two contractions matches $k$ positions
in each direction across the cut and the remaining positions within
each side. Each such matching occurs equally often by relabelling
the two ordered copies of each side. There are $36\binom3k^2$
such permutations: choose the images of the first side and the
two bijections to the resulting sets.

Use the **same** random orderings for spatial and internal tensors.
Let $a,b$ now denote the randomly reordered internal tensors, with
means $a_0,b_0$ and squared mean norms $A,B$. Write $L=1-AB$.
Reordering averages are orthogonal projections onto the symmetric
subspaces, so $a-a_0\perp a_0$, $b-b_0\perp b_0$ pointwise,
with squared norms $1-A,1-B$.

At $k=0$, $U_0(H)=\rho^2$, where $\rho$ is the squared norm of
the symmetric projection on either spatial triple. The two projections
have equal squared norms: for three plane vectors the zero Gram
determinant gives permanent equal to twice the sum of the three
squared overlaps. Thus $\rho$ is their mean, at least $1-q$.
On the first side, averaging the joint tensor gives the tensor of
the means plus an orthogonal term, the mean of the tensor of the
two deviations. Its squared norm is therefore at most
$\rho A+(1-\rho)(1-A)$ by Cauchy. Similarly for the second side.
Multiplying and using $0\le2\rho-1\le\rho$ gives
$$
 U_0(H)-U_0(H\circ S)\ge \rho(2\rho-1)L .
\tag{9}
$$

For $k\ge1$ let $X=T_k(x,y)$ for the spatial tensors and
$Y=T_k(a,b)$ for the internal ones. We have $\|X\|^2\le q^k$
and the joint contraction is $X\otimes Y$ up to a fixed reshuffling.
Put $Y_0=T_k(a_0,b_0)=\mathbb E Y$, $r=\|Y_0\|^2\le AB$.
We need the two bounds
$$
 \mathbb E\|Y-Y_0\|^2\le L,\qquad
 \mathbb E|\langle Y_0,Y-Y_0\rangle|^2\le2L(1-r).
\tag{10}
$$
Expand $Y-Y_0$ into the two singly centered terms and the doubly
centered term. They are pairwise orthogonal in mean square, also
after applying the functional $\langle Y_0,\cdot\rangle$, by
independence and centering. The squared norm bounds are respectively
$(1-A)B,A(1-B),(1-A)(1-B)$, summing to $L$.

For the first singly centered term take the linear map
$R:\bar a\mapsto T_k(a,b_0)$, of norm at most $\sqrt B$.
If $A>0$, the component of $R^\ast Y_0$ perpendicular to
$\bar a_0$ has squared norm at most $Br-r^2/A$: the parallel
component has squared norm $r^2/A$. Since $AB\le1$, this is at
most $B(1-r)$. Thus the scalar variance contribution is at most
$(1-A)B(1-r)$, and similarly $A(1-B)(1-r)$ for the other term.
Zero mean norm makes the scalar bound immediate. The double term
contributes at most $r(1-A)(1-B)\le L(1-r)$ since both factors
$1-A,1-B$ are at most $L\le1-r$. This proves (10).

With $X_0=\mathbb E X$, $U=\|X_0\|^2$, write the joint mean as
$X_0\otimes Y_0+\mathbb E[X\otimes(Y-Y_0)]$.
By (10) the error term has squared norm at most $q^k L$, and
its inner product with the first term has modulus at most
$\sqrt{2U q^k L(1-r)}$. Consequently
$$
 U_k(H\circ S)\le rU+2\sqrt{2U q^k L(1-r)}+q^k L
          \le U+3q^k L .
$$
Combining with (8) and (9) yields
$$
 \frac{p-\operatorname{per}(H\circ S)}{36}
 \ge L[(1-q)(1-2q)-3(9q+9q^2+q^3)]
 \ge \frac{1245}{32768}L .
\tag{11}
$$
This completes the six-site proof of (1).

If $L=0$, the internal vectors on each side are proportional,
say to rays $v,w$. Then $U_k(H\circ S)=U_k(H)|\langle v,w\rangle|^{2k}$.
Unless all spatial bases coincide, $U_1(H)>0$. Indeed this is the
trace product of the one-site reductions of the two symmetrized
spatial tensors, by expansion of $T_1$. Both reductions have full
rank: a missing one-site direction in a nonzero symmetric tensor on
a plane forces a pure power of the orthogonal direction. The
symmetrized product is a pure power only for proportional factors,
by uniqueness of factorization of the product of linear forms.
Hence equality requires identical internal rays across the two sides
as well. When the bases coincide the two sides are disconnected
and cross terms vanish. In the other parameter region use (7).
In all cases, agreement within each connected component suffices,
as the phases cancel on each permutation of nonzero weight.

## 6. Five and four sites

Use the singleton and pair modules of Section 2. Let
$D_j=pI-R_j(h)$ on $j$-subsets. The singleton module has a trivial
zero and the $(n-1,1)$ block. The pair module adds $(n-2,2)$
of dimension $n(n-3)/2$, where $R_2(h)$ has rank at most $n-3$.
Thus for $n=5$ remove three eigenvalues $p$ from this last deficit
block and test the two remaining eigenvalues; for $n=4$ remove one
and test one. The scalar tests are the elementary symmetric functions
of orders 1 through $n-1$ of the first nontrivial deficit block,
and 1 through $n-3$ of the reduced second block. Nonnegativity
suffices by the real-root test of Section 4, allowing zeros.

**Five.** After coordinate and phase choices the two bases are
the first four columns here:
$$
 \begin{pmatrix}
 1&-t&1&t&1\\
 t&1&-t&1&a+ib
 \end{pmatrix},\qquad
 0\le t\le\tan(\pi/8),\qquad |a+ib|\le1 .
$$
Choose one ray from each basis with overlap modulus at least
$1/\sqrt2$, and make the overlap real positive. Their normalized
sum and difference are the two bisector axes; this gives the
chart with half-angle at most $\pi/8$. For identical rays pick
a free perpendicular axis. Interchanging the axes and reordering
the pairs if needed makes the last ray's first component dominant.
Ignoring scales is valid since a diagonal congruence multiplies
every permutation coefficient by the same nonnegative number.

The order-$m$ scalar test has degree at most $(8m,2m,2m)$ in
$t,a,b$. It is even in $t$ by exchanging bases, in $b$ by
conjugation, and in $a$ by also negating the second coordinate
and using the other symmetries. Check the box
$(5t^2,a^2,b^2)\in[0,1]^3$ (indeed $5\tan^2(\pi/8)<1$)
at degrees $(4m,m,m)$. Of the 835 coefficients all are positive
except indices $(0,0,0),(1,0,0)$ in each of the two final
determinants. Thus away from the origin both determinants are
positive: if $a$ or $b$ is nonzero use positive mass on a
nonzero corresponding index; otherwise $t>0$ gives positive
mass on indices at least two in the first coordinate. Only the
symmetric sector can give equality in (1) there. At the origin
the spatial rays form two orthogonal groups of identical rays.
Within each group every permutation must have real internal
monomial equal to one for equality; transpositions suffice to
give the stated criterion.

**Four.** Every four-site sublist of either family contains an
orthogonal pair. The POT result here is also implied by the general
order-four theorem of Lavi [6, Theorem 3.1]. We include a direct
check of the required case. Put the orthogonal pair on the coordinate
axes. Order the remaining rays by decreasing ratio of smaller to
larger coordinate modulus. Choose the dominant coordinate of the
first of these to be the first coordinate, and fix the phase so this
ray is $(1,t)$ with $0\le t\le1$. The last ray has form
$(1,t(a+ib))$ or $(t(a+ib),1)$ with $|a+ib|\le1$. This includes
$t=0$. Simultaneous sign reversal of the second spatial coordinate
and rephasing makes the tests even in $t$; conjugation gives evenness
in $b$. At order $m$ use degrees $(2m,2m,m)$ in $t^2,a,b^2$ on
$[0,1]\times[-1,1]\times[0,1]$, splitting the middle interval at
zero. All 1,228 Bernstein coefficients are nonnegative.

**Checks.** `five.py` and `four.py` use exact characteristic
polynomials on integer interpolation grids. Realification squares
the characteristic polynomial, whose monic square root is recovered
and checked. Subtract the singleton spectrum and the known copies
of $p$ by polynomial division or comparison of leading coefficients.
`symbolic.py` instead forms the entries in a polynomial ring with
$i^2=-1$ and computes the tests by Newton identities from traces
of powers. It checks degrees and parities and compares all 2,063
Bernstein coefficients exactly.

## 7. Extensions and scope

All smaller sublists of orders one to three satisfy POT by the
classical small-order result (also [2, Theorem 1.4], since two
vertices cover every edge). Deleting one vector in the six-site
case gives exactly the five-site family. For any nonnegative
diagonal $D$, expand the permanent:
$$
 \operatorname{per}((H+D)\circ S)=
 \sum_J\Big(\prod_{i\notin J}D_{ii}\Big)
            \operatorname{per}(H[J]\circ S[J]).
$$
Here $J$ runs through all subsets with empty permanent one.
The corresponding expansion with identical internal states
and the sublist results prove (1) with the diagonal added.
Diagonal congruence, even singular, and relabelling preserve (1).

There are also perturbations not restricted to diagonal changes.
For a six-site $H$ in (4), let $H'$ be any Hermitian PSD matrix
with permutation coefficients $h'$. If
$$
 \sum_\pi|h'_\pi-h_\pi| < 2^{-35}\operatorname{per}H,
$$
then (1) still holds, strictly unless all internal rays agree.
Indeed the change in the deficit operator $pI-T(h)$ has norm at
most twice the left side, and annihilates the symmetric subspace.
Consequently its effect on the quadratic form is bounded by this
norm times $\|(I-E)s\|^2$. Apply (7). This gives a full-dimensional
neighborhood relative to the PSD cone, for example around the Pauli
case. Uniformly scale to a contraction as needed for the optics problem.

The conclusion does not follow from a POT exclusion at six sites:
one of the certified matrices violates POT. Nor does exclusion on
these families exclude an anomaly elsewhere. In particular,
the five-site chart requires two orthogonal pairs and the six-site
one requires three. A single missing edge in a spatial support
graph is not sufficient for either hypothesis.

## References

1. L. Pioge, L. Novo and N. J. Cerf, [Limits of multimode bunching for boson sampling validation](https://arxiv.org/pdf/2601.13792), Eq. (2). [Physics Commons proposal #1237](https://github.com/OpenRSI-Foundation/physics-commons/issues/1237) by C. Li.
2. S. Schubr, [Permanent-on-top: a sharp vertex-cover threshold, cycles, long paths, high girth, bases and circulants](https://research.luminaryoddities.org/LO-2026-0216/v/1/files/Permanent_On_Top_Vertex_Cover_Cycles_Girth_Circulants.pdf), Theorems 1.4 and 1.9, Lemma 2.1 and Sections 8, 9, 11.
3. B. Seron, L. Novo and N. J. Cerf, [Boson bunching is not maximized by indistinguishable particles](https://arxiv.org/pdf/2203.01306), Eqs. (9)–(10).
4. L. Pioge, N. J. Cerf and L. Novo, [Entanglement-enhanced multimode boson bunching](https://arxiv.org/pdf/2612.04308).
5. Y. Li, [Lieb's Permanental Dominance Conjecture for Ordinary Immanants through Order Fifteen](https://arxiv.org/pdf/2609.13412), Section 4, Proposition 4.1.
6. Y. Lavi, [A Conjecture on the Permanent of Positive Semidefinite Matrices](https://hexagonmath.org/pdf/2611.00429v1), Theorem 3.1 and the characteristic-sign method.
