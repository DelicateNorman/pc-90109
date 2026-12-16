# PC-90109 · Product-state bunching for three arbitrary qubit bases

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
software, verification and writing.

[Six-page paper](proof.pdf) · [Proof and sources](proof.md) ·
[Research log](log.md) · [Redacted research tools](trace/actions.jsonl)

For [PC-90109](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90109)
we prove that $\operatorname{per}(H\circ S)\le\operatorname{per}H$
for every complex internal correlation matrix $S$ in two spatial families:

- Six spatial vectors comprising three arbitrary orthonormal bases of
  the same complex plane.
- Five comprising two such bases and one arbitrary unit vector of the
  plane. Here even permanent-on-top holds.

The six-vector case includes the Pauli example with permanent 15 and
Schur power norm 21 from [Schubr, Theorem 1.9](https://research.luminaryoddities.org/LO-2026-0216/v/1/files/Permanent_On_Top_Vertex_Cover_Cycles_Girth_Circulants.pdf).
We exploit the internal product restriction directly. The inequality
also survives nonnegative diagonal additions and diagonal congruence.
We classify equality for the normalized base families. The general
five- and six-photon cases and the minimum remain open in this work.

## Checking the proof

The problem is designated for expert review; there is no official checker.
These commands run from this directory (tested on Linux, Python 3.12).
Neither a numerical optimizer nor external data is needed.

```sh
python3 -m pip install python-flint==0.9.0 numpy==2.5.5
python3 -B verify.py
python3 -B replay.py
python3 -B five.py
python3 -B four.py
python3 -B symbolic.py
python3 -B audit.py
python3 -B poles.py
```

- [verify.py](verify.py) checks the closed boxes in (4), 6,500
  controls, the triple-module matrices and the Plancherel remainder.
  See [check_output.txt](check_output.txt).
- [replay.py](replay.py) resamples the original spinors, reconstructs all
  irreducible blocks and checks them via integer elimination. It checks
  that the joint action distinguishes all 720 coefficients. See
  [replay_output.txt](replay_output.txt). Both checks use the same
  52 compressed integer files, described in Section 4. The small-angle
  case has an analytic proof in Section 5.
- The next three programs verify and compare the small-order tests by
  interpolation and formal algebra. [audit.py](audit.py) compares
  explicit contractions with the permutation convention and tests
  damaged inputs. [poles.py](poles.py) is a calibration in the
  two-pole regular-polygon family with conjugate internal Gram, not
  part of the general proof. Each line gives the photon count, the
  two permanents for unit columns before optical scaling, and their
  ratio. See [audit_output.txt](audit_output.txt).

Typesetting with Pandoc and TeX Live:

```sh
pandoc proof.md -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -o proof.pdf
```

Original text and data: CC BY 4.0. Original code: Apache-2.0.
External extracts retain their attribution and terms.
