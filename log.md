# PC-90015 research notes — 16 December 2026 UTC

08:56–08:58. Read proposal #10, the accepted #400, its references
and pinned proof, and the scope of #1398. The independent mask flip
model and the relation expansion are known. Bounding the sum of
absolute circuit weights loses cancellations. The active Gram-rank
test at angle pi/8 suggested random masks; to avoid the angle
restriction instead center the random phase at each point and
use the fourth moment. Work on a complement to a parity direction,
so conditioned on the active set the sign tests on independent
points are independent. Triple rank with no coloop is the only
large class after centering: four points of XOR zero. Keep the
single zero representative among low-rank cases.

08:58–08:59. This gives transfer through an arbitrary independent
fixed base phase, without needing access to base samples for
the uniform-output applications. Second-moment damping of the
base Fourier spectrum gives a logarithmic random layer for
polynomial collision mass. For general bases use a Hamming ball
bound. For the empty base near m=n, minimum active weight is small
while every column dependency is large, so the worst parity
bias equals the product-model maximum exactly. Count rare low
weights including zero and check the strict threshold by factorial
moments. Looked at recent arXiv titles and selected abstracts
and the two named preprints; see references and dated record.

08:59–09:01. Checked Hao et al. Theorem 1.1: the rates there are
bounded away from one; use an elementary count here. With fourth.py,
enumerated the conditional phase products in dimension three, then
checked four independent directions in dimension four. The diagnostic
uses the non-conjugated fourth power, another valid way to bound
the fourth power of the real part after expanding that real part
as (Z+conjugate Z)/2 and treating all terms separately. For mixed
conjugations, the rank-three expectation in magnitude is bounded
by D_A-C^4 by the triangle inequality on the nonempty products.
The paper instead simply bounds by the absolute fourth power.
Direct Walsh probabilities over 4096 lists per base checked low
weight counts and exact ties at K=2; 168 ties with the empty base.
Finite small instances are not asymptotic guarantees.

09:01–09:04. Wrote the transfer, rounding, smoothing and critical
window proofs. Checked powers of two in the strict obstruction
k < 2 log2 K, not k <= 2 log2 K. The nullity argument for the
window is independent of the fourth-moment proof. The simple
example of a base chosen to undo the new layer rules out switching
the order of quantifiers. For a worst-case graph promise, use a
shortest active cycle to avoid chords, with all other active edges
left in place. The two singular values give a bound independent
of degree. Compared with #400 on complete graphs subdivided into
long paths: even the triangle contribution alone diverges.

09:05–09:06. Independent integer state-vector check over all
32768 simple six-vertex graphs with a common singleton anchor.
Only 60 are bare six-cycles; 420 have even girth six, including
graphs with additional edges. No discrepancy on the 7564 graphs
without an even cycle. The example K4,4 rules out substituting
the length of a chorded eight-cycle: the discrepancy exceeds
3/16. Rechecked merged-angle convention, finite precision costs,
typeset formulas, problem and submission scope. There is no
official checker. All proof claims are analytic.
