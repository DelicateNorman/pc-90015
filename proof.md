# IQP parity matching on graphs and with random masks

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / Partial result for [Physics Commons PC-90015](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90015)

Use the circuit in [#10](https://github.com/OpenRSI-Foundation/physics-commons/issues/10):
Hadamards on $|0^n\rangle$, diagonal parity phases, Hadamards, then
computational basis measurement. Let $Q_0$ be the output law of
**any fixed** base circuit. Within the diagonal stage append $m$
gates with fixed angles $\theta_j$ and independent uniform masks
$g_j\in\mathbb F_2^n$ (including zero). Their phases on $x$ are
$\exp(i\theta_j(-1)^{g_j\cdot x})$. Denote the new law by $Q_G$.
All angles and the base are fixed before drawing the masks.

For a distribution $P$, write $\mu_P(s)=\mathbb E_{y\sim P}(-1)^{s\cdot y}$
and $d(P,Q)=\max_s|\mu_P(s)-\mu_Q(s)|$. Let $P_G$ be the law of
$\sum_j b_j g_j$ with independent bits of means $\sin^2\theta_j$.
This is the **existing** incoherent sampler of
[Recio-Armengol, Ahmed and Bowles](https://arxiv.org/pdf/2503.02934v2),
Eqs. (27), (29), (32); see also [Ptáček et al.](https://arxiv.org/pdf/2612.02387v1),
Appendix A.1 for small masks, and [#400](https://github.com/OpenRSI-Foundation/physics-commons/issues/400)
for deterministic guarantees via mask relations.

**Theorem 1 (transfer).** Put $M=2^{n-1}$, $c_j=\cos(2\theta_j)$,
$b'_j=\sin(2\theta_j)$ and let $*$ denote XOR convolution. Then
$$
 \mathbb E_G d(Q_G,Q_0*P_G)^4\le
 \frac{3072}{M}+2\left[
 \prod_j (1-c_j^2 {b'_j}^2)-\prod_j\frac{1+c_j^4}{2}\right].       \tag{1}
$$
In particular the second term is at most $2(3/4)^m$ for angles
that are odd multiples of $\pi/8$. No small-nullity condition
is needed. The maximum is **inside** the expectation.

Consequences for these odd multiples:

* With empty base, one classical algorithm works with exponentially
  high probability over the masks, for **every** layer size.
* With arbitrary base and polynomial collision mass, logarithmically
  many additional random gates suffice at inverse-polynomial accuracy.
  Even without that promise, $(1+\varepsilon)n$ random gates suffice
  for any fixed $\varepsilon>0$.
* With empty base, near $m=n$, we give the limiting success
  probability for uniform sampling, including the critical window.

**Deterministic result (Theorem 5).** For graph masks the same
sampler has error at most $3\cdot2^{-g/2}$ if the **merged**
angles are odd multiples of $\pi/8$, where $g$ is the shortest even cycle length (including
an anchor for singletons). Section 5 gives an unequal-angle version.
We do not settle arbitrary circuits or claim efficient certification.

\newpage

## 1. Centering before averaging over directions

Fix $s\ne0$. Let $A=\{j:g_j\cdot s=1\}$ and $C=\prod_{j\in A}c_j$.
Then $\mu_{Q_0*P_G}(s)=\mu_{Q_0}(s) C$. For the quantum moment,
conjugating the parity through the last Hadamards gives translation
by $s$, so the moment is the mean of the phase at $x$ times the
conjugate phase at $x+s$. Write $f(x)$ for this product for the base,
with $|f(x)|=1$.

Choose a vector space complement $V$ to $\langle s\rangle$. Pair
$x\in V$ with $x+s$, whose integrand is conjugate. The signed
discrepancy for this direction is $\operatorname{Re}Z$, with
$$
 Z=M^{-1}\sum_{x\in V} f(x)(F_x-C),\qquad
 F_x=\prod_{j\in A}(c_j+i b'_j(-1)^{g_j\cdot x}).              \tag{2}
$$
Condition on $A$. The restrictions of the active linear forms
to $V$ are still independent uniform linear forms. In particular
$\mathbb E F_x=C$ for $x\ne0$. If one of four points lies outside
the span of the other three, its sign vector is independent of
theirs and uniform. The corresponding term in $Z^4$ thus averages
to zero; the same holds with any subset of factors conjugated.
The exceptional point zero need not be centered in expectation.

Expand $\mathbb E[|Z|^4\mid A]$ with two conjugated factors.
For tuples of binary rank at most two, choose two of the four
positions whose points span the tuple (padding if needed). There
are at most $6M^2\cdot4^2$ tuples, each bounded by $16$ before
normalization. Rank four contributes nothing. At rank three, the
only possible contribution comes from a unique relation using
**all four** positions, so the points are distinct, nonzero, with
sum zero. At most $M^3$ tuples qualify.

On each such tuple all proper subsets are independent. For each
active mask, the four signs are uniform subject to product one.
In the product of the four gate factors, only the constant and
the product of all four signs survive. The two conjugations
give $i^2(-i)^2=1$. Thus after centering, the expectation of
the four random factors is exactly
$$
 D_A-C^4,\qquad D_A=\prod_{j\in A}(c_j^4+{b'_j}^4).
$$
This is nonnegative. The fixed base factors have modulus one.

\newpage

Consequently
$$
 \mathbb E[|Z|^4\mid A]\le1536/M^2+(D_A-C^4)/M .
$$
Sum over fewer than $2M$ nonzero directions to bound the fourth
power of the maximum. Each gate belongs to a fixed direction's
active set independently with probability $1/2$. Averaging both
products now gives (1), since
$(1+c_j^4+{b'_j}^4)/2=1-c_j^2{b'_j}^2$.

## 2. Algorithms and scope

In Sections 2–4 the new angles are odd multiples of $\pi/8$.
In particular $|\mu_{P_G}(s)|=2^{-|G^Ts|/2}$, with masks the
columns of $G$ and $|\cdot|$ Hamming weight. Set
$$
 R=3072/M+2(3/4)^m,\qquad
 \Pr\{d(Q_G,Q_0*P_G)>u\}\le R/u^4.                             \tag{3}
$$
Probability here is over input lists. The constructor is deterministic;
fresh draws do not resample $G$.

**Theorem 2 (empty base).** For every $m$ and unary $K\ge2$,
a single polynomial-time classical algorithm achieves $d\le1/K$
except on a fraction at most $2^{-\Omega(n)}$ of mask lists,
uniformly in $m,K$.

First suppose $K\le2^{n/40}$. Use $P_G$ up to rounding. If
$m<n/2$, a union bound over nonzero binary relations gives
probability at most $(2^m-1)2^{-n}$ of any dependence. When
independent, the active signs on a uniform input are independent
for each parity, giving exact agreement before rounding, as in
[#400](https://github.com/misterjac/physics-commons-pc90015/blob/86a3496ef27ba145ac3332e85e55abe3a3511b12/proof.md).
For $m\ge n/2$, (3) at $u=1/(2K)$ gives an exponentially small
failure bound since $\tfrac12\log_2(4/3)>1/10$.

Round each independent bit probability $(1-c_j)/2$ to within
$1/(4K\max(1,m))$ by a dyadic, using integer square-root bisection.
The bits then take $O(\log(2Km))$ fair bits each for $m>0$.
Coupling separately bounds the change in every moment by twice
the total rounding error, at most $1/(2K)$.

\newpage

If $K>2^{n/40}$, then $2^n<K^{40}$ and one can use a full output
table. For completeness, up to global phase each input phase is
an eighth root of unity, since the angle on a set parity bit
contributes $e^{-2i\theta_j}$ relative to zero. Evaluate the
Hadamard sums exactly in $\mathbb Q(i,\sqrt2)$, with denominator
$2^{n+1}$ sufficient for the amplitudes. Squaring gives probabilities
with $O(n+1)$-bit coefficients up to that squared denominator.
Round the cumulative probabilities down to a grid of step
$2^{-b}\le 1/(4K2^n)$, comparing to rationals exactly by signs
and squaring. The resulting nonnegative table sums to one and
has $\ell^1$ error at most $2\cdot2^n 2^{-b}$. Drawing from
it takes $b$ fresh fair bits. Construction and per-draw costs
are polynomial in description length, $n,K$, even in the worst
case over inputs and random bits.

**Comparison with #400.** Consider $m=n^2$. With high probability
the sum of even-circuit weights in #400, Eq. (2), diverges.
Indeed let $\ell$ be the largest even integer at most $n/4$.
The number of length-$\ell$ column subsets summing to zero has
mean $E=\binom m\ell 2^{-n}$ and variance at most $E$ because
distinct subsets give independent tests. Conditional on a given
sum being zero, a nonempty proper sub-sum vanishes with probability
$2^{-n}$, so the expected number of nonminimal subsets among
these is at most $2^{\ell-n}E$. Thus with high probability at
least $E/2$ are circuits; each has weight $2^{-\ell/2}$.
Here $E 2^{-\ell/2}\to\infty$ by $\binom m\ell\ge(m/\ell)^\ell$.
Nor can the nonzero columns split as a direct sum of blocks all
of logarithmic nullity: at most $n$ nonempty blocks are possible
and the total nullity is at least $n^2-n$ when no column is zero,
an event of probability at least $1-n^2 2^{-n}$.
Theorem 2 does not require either condition.

A different limitation is intrinsic to the ensemble statement.
After seeing the masks one can choose the inverse phase as the
base, giving point mass at zero regardless of $m$. The fixed-base
quantifier in Theorem 1 matters.

\newpage

## 3. Uniform sampling after a random layer

**Theorem 3.** Let $U$ be uniform on $n$ bits and set
$A_0=2^n\sum_y Q_0(y)^2$. For arbitrary fixed base,
$$
 \Pr\{d(Q_G,U)>1/K\}
 \le 16K^4R+
 \min\left\{4K^2(A_0-1)(3/4)^m,\;
 (2^n-1)2^{-m}\sum_{j=0}^{t_+}\binom mj\right\},              \tag{4}
$$
where $t_+=\lceil2\log_2(2K)\rceil-1$, and out-of-range binomial
coefficients are zero.

Indeed (3) leaves a budget $1/(2K)$ for $Q_0*P_G$ versus $U$.
For each $s\ne0$, $G^Ts$ is uniform, so the expected square of
the convolution moment is $\mu_{Q_0}(s)^2(3/4)^m$. Parseval
sums the squared base moments to $A_0$, including one for the
trivial parity. Markov on the sum for nonzero $s$ gives the first
option. Alternatively all nonzero moments are small enough unless
some $|G^Ts|\le t_+$; use a union bound.

For polynomial $K=K(n)$ the failure probability tends to zero:

* if $A_0$ is polynomial and $m\ge 20\log_2(nKA_0)$;
* for **every** fixed base if $m\ge(1+\varepsilon)n$, for fixed
  $\varepsilon>0$. Indeed at the smallest such integer $m$, the
  sum costs $2^{O(\log^2 n)}$, and adding gates can only decrease
  the binomial lower tail.

The algorithm for these promises simply returns a sampler using
$n$ independent fair bits. No collision estimate, sample from
the base, or list of parities is needed as input. The collision
promise is that of [Kurkin, Molteni and Dunjko](https://arxiv.org/pdf/2612.02404v1),
Eq. (20). Their Theorem 4 treats a supplied list at fixed accuracy
without our random layer. We obtain a simultaneous inverse-polynomial
guarantee for the **augmented** circuits. Our estimate concerns
the maximum, distinct from the expected Fourier mass for random
two-local models in [Crognaletti et al.](https://arxiv.org/pdf/2612.00529v1),
Appendix B, Theorem 3.

\newpage

## 4. The threshold for the uniform sampler

**Theorem 4.** Suppose the base is empty and $m=n+o(n)$.
Write $d_*=\min_{s\ne0}|G^Ts|$, including zero if the map has
a kernel. With probability $1-o(1)$,
$$
                     d(Q_G,U)=2^{-d_*/2}.                     \tag{5}
$$
In fact this holds simultaneously for all assignments of odd
multiples of $\pi/8$ on the given columns. For $K\ge2$ with
$\log K=o(n)$ put
$$
 t=\lceil2\log_2 K\rceil-1,\qquad
 \Lambda=(2^n-1)2^{-m}\sum_{j=0}^t\binom mj .
$$
The probability that the uniform sampler meets $1/K$ is
$e^{-\Lambda}+o(1)$. This describes **uniform sampling only**;
the incoherent sampler of Theorem 2 succeeds on both sides.

To prove (5), with high probability no nonempty relation among
the columns has length at most $m/8$: the union bound is
$2^{-n}\sum_{j\le m/8}\binom mj$, exponentially small by the
binomial theorem with weight $1/7$. Also the nullity $h$ of $G$
is $o(n)$ with high probability. Indeed the first
$\min(m,n)-\lceil\sqrt n\rceil$ columns are independent except
with probability at most $2^{-\sqrt n}$. Deterministically
$d_*\le\max(0,m-n+1)$ by annihilating up to $n-1$ columns.

For $s\ne0$ and $k=|G^Ts|$, expand the $k$ active factors and average over
all inputs. Only subcollections summing to zero contribute.
Each has coefficient of modulus $2^{-k/2}$, so the moment
has modulus at most $2^{h-k/2}$. For $k\le m/8$ only the empty
subcollection contributes and the modulus is exactly $2^{-k/2}$.
Thus the large weights cannot attain the maximum, proving (5).

The strict inequality $k<2\log_2 K$ is failure, explaining the
ceiling minus one. We give the needed code count directly because
the dimension-to-length ratio tends to one; for related results
at rates bounded away from the endpoints see [Hao et al.](https://arxiv.org/pdf/1912.12833v2),
Theorem 1.1.

\newpage

Count nonzero messages $s$ with $G^Ts$ in the ball $B$ of
radius $t$. Their count $X$ has mean $\Lambda$ and variance
at most $\Lambda$, since distinct nonzero messages give
independent words. This proves the assertion when $\Lambda$
tends to zero or infinity.

Along a subsequence with $\Lambda\to\lambda\in(0,\infty)$,
consider each fixed factorial moment of order $r$. Put
$p=|B|/2^m$. Independent ordered message tuples contribute
$$
              p^r\prod_{j=0}^{r-1}(2^n-2^j)\to\lambda^r .
$$
For rank $l<r$, there are at most $O_r(2^{nl})$ ordered tuples,
by choosing basis positions, basis vectors and coefficient lists.
Conditional on the $l$ basis words belonging to $B$, an event
of probability $p^l$, they are independent uniform points of
$B$. At least one other word is a sum of two or more of these
since the messages are distinct and nonzero.

For any fixed number $j\ge2$ of independent uniform points
of $B$, their sum belongs to $B$ with probability $o(1)$.
Indeed $1\le t=o(m)$, so each weight equals $t$ with probability
$1-o(1)$ by the ratio of successive binomial coefficients.
Conditional on all weights $t$, the expected total pairwise
overlap is $\binom j2t^2/m=o(t)$. The weight of the sum
is at least $jt$ minus twice the total overlap. Apply Markov.
Thus each deficient rank contributes $O_r((2^n p)^l)o(1)=o(1)$.

The alternating inclusion-exclusion bounds for $\Pr(X=0)$
truncated at even and odd orders now converge, as the truncation
orders increase after the size limit, to $e^{-\lambda}$.
This proves the claim on every convergent subsequence of the
extended means, hence for the full sequence, including possible
lattice oscillations.

For example at $K=2$ the obstruction consists of weights zero
and one. If $m=n+\log_2 n+b+o(1)$ along an integer subsequence
then the success probability tends to $\exp(-2^{-b})$.
Weight two gives **equality** at the tolerance.

\newpage

## 5. A worst-case result for graph masks

This result needs **no random input**. Consider a circuit with only
one- and two-bit masks. Merge equal masks by adding angles; use
$G,m$ for the resulting mask list and its length.
Represent pairs by edges of a simple graph, using one extra common
vertex $0$ as the other endpoint for all singleton masks. Omit
zero angles. Apply the incoherent sampler to these merged gates;
there is no additional base circuit in this section.

**Theorem 5.** For each edge put
$\lambda_e=\max(|\cos 2\theta_e|,|\sin 2\theta_e|)$.
Then for every such circuit
$$
 d(Q_G,P_G)\le
 3\max_{D\ \mathrm{simple\ even\ cycle}}\ \prod_{e\in D}\lambda_e, \tag{6}
$$
taking zero for the empty maximum. In particular, for odd multiples
of $\pi/8$ and shortest even cycle length $g$, the bound is
$3\cdot2^{-g/2}$, **independent of degree and graph size**.
This complements the cycle sum in [#400](https://github.com/OpenRSI-Foundation/physics-commons/issues/400),
Eqs. (2)–(3). The exponent is sharp: on a single even cycle with
angle $\pi/8$, an alternating cut activates every edge and the
only nonempty relation has modulus $2^{-g/2}$.

For a parity $s$, put the extra vertex outside its support.
The active edges form a bipartite cut graph. Its quantum moment
is the independent uniform spin average of
$$
              \prod_{uv\ \mathrm{active}}\exp(2i\theta_{uv}z_u z_v),
              \qquad z_u\in\{-1,1\}.
$$
Indeed a fixed anchor spin $z_0=1$ gives the phase difference;
randomizing it does not change the average by global sign symmetry.
The classical moment is the product of the edge cosines. They
agree on a forest by removing leaves, one at a time.

Otherwise take a shortest cycle in the **active** graph. It is
even and chordless there. Freeze every outside spin. The remaining
edges off the cycle give a constant of modulus one and unit-modulus
one-spin factors on its vertices. Hence, up to that constant, the
conditional average is the trace of the cyclic product of diagonal
unitaries for those factors and matrices
$$
      T_e(u,v)=\tfrac12 e^{2i\theta_e uv},\qquad u,v=\pm1 .
$$
The factors $1/2$ supply exactly the spin averaging normalization.
The common symmetric and antisymmetric basis diagonalizes $T_e$
with entries $\cos 2\theta_e,i\sin 2\theta_e$.

\newpage

The trace is bounded by twice the product of the cycle's
$\lambda_e$. The bound persists under averaging outside spins.
The incoherent product costs at most one more copy of that product,
proving (6). In the presence of chords of an arbitrary cycle,
the conditional trace reduction need not hold; choosing the
shortest active cycle avoids this.

**Implementation.** If the right side of (6) is at most $1/(2K)$
the remaining $1/(2K)$ suffices for bit rounding as in Section 2.
This is a promise on the input; the sampler need not find any
cycles. For general dyadic multiples of $\pi$, the coin probabilities
can also be approximated with rigorous dyadic error. Reduce angles
modulo $\pi$ and approximate $(1-\cos 2\theta)/2$ to error at most
$2^{-b}$ with $b=\lceil\log_2(8K\max(1,m))\rceil$, where $m$
counts merged gates. For example, use
$\pi/4=4\arctan(1/5)-\arctan(1/239)$ (by tangent addition) with
the alternating-series remainder, then Taylor on a bounded
interval with the factorial remainder. $O(b+1)$ terms and
polynomial-bit rational arithmetic suffice; errors in the argument
change cosine by at most their magnitude. Clamp and round to the
$b$-bit grid, costing at most another $2^{-b}$.

**Separation of sufficient conditions.** Subdivide each edge of
the complete graph on $r=2^L$ vertices into a path of even
length $L$, with disjoint internal vertices, and take angle $\pi/8$
everywhere. Then $g=3L$, so (6) suffices for $K=2^L$ for all
even $L\ge6$. Just the subdivided triangles already give circuit
weight sum at least
$\binom r3 2^{-3L/2}\to\infty$. All edges lie in one relation
block: any two underlying edges belong to a common simple cycle
whose subdivision is a minimal relation, which cannot split
across direct summands. The nullity is $\binom r2-r+1$
(the incidence matrix of a connected graph has rank one less
than the vertex count, as is seen on a spanning tree).
It is not logarithmic in the instance size.

This deterministic family illustrates why it helps to bound one
active cycle **with all other active couplings present**, instead
of paying for each possible interfering subset.
