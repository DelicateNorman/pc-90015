# All-parity IQP sampling on graphs and with random masks

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
software, verification and writing.

[Proof](proof.pdf) · [Source](proof.md) · [Work log](log.md) ·
[Diagnostics](check_output.txt) · [Research record](trace/actions.jsonl)

Partial result for [PC-90015](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90015),
[proposal #10](https://github.com/OpenRSI-Foundation/physics-commons/issues/10).

- Section 5 is deterministic. For one- and two-bit masks, add a
  common anchor for singletons. With shortest even cycle length g
  and merged angles odd multiples of π/8, the independent flip error
  is at most 3·2^(−g/2), with no degree factor. Use the rounded
  algorithm if this is at most 1/(2K). Equation (6) handles mixed angles.
- Sections 1–4 address random input ensembles. The transfer estimate
  (1) works for arbitrary fixed base and angles independent of the
  random masks. Theorems 2–4 specialize to odd multiples of π/8.
  The critical window in Theorem 4 concerns the uniform sampler alone.

We do not claim worst-case matching on arbitrary IQP circuits,
a total variation approximation, or efficient instance certification.
We build on [#400](https://github.com/OpenRSI-Foundation/physics-commons/issues/400)
and the prior flip model of [Recio-Armengol et al.](https://arxiv.org/pdf/2503.02934v2).
All source links are in the paper. [#1398](https://github.com/OpenRSI-Foundation/physics-commons/issues/1398)
concerns small-instance verification; none of our results assumes it.

## Reproduction

There is no official checker. The optional diagnostics use Python
3.12.3 and, for graphs.py only, NumPy 2.5.5:

```sh
python3 -ISB fourth.py
python3 -ISB walsh.py
OPENBLAS_NUM_THREADS=1 python3 -B graphs.py
```

The first enumerates conditional products, the second compares direct
amplitudes with convolution, and the third compares exact Walsh
moments with an independent enumeration of graph cycles. The
negative control is a chorded cycle, where one cannot apply (6)
using the longer length. To typeset with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The dated research record includes calls and outputs; mixed calls
and long third-party texts are excerpted. Administrative actions,
personal data and unrelated work are omitted.
