# Tao 55a certificate for 3.047766084

Kairui Feng (SII & Tongji), 8 Dec 2026.

The upper bound for the acyclic chromatic index coefficient improves the 3.048 registry value by 0.000233916. It uses the weighted unordered witness-forest argument of Rex2026, which inherits the first probability estimate in KLS v1, Lemma 7. The new step is a sharper rational supersolution and its verification. The same palette and termination argument give an upper bound of ceil(3.047766084 (Delta − 1)) + 1 for graphs of positive maximum degree Delta.

The certificate uses gamma = 1.047766084, A = 3103972423548368043943413/2000000000000000000000000, z = 768701658618385077578857/1250000000000000000000000 and y = 1.2390251 with N = 89 and J = 60. Arb encloses the supersolution slack around 3.59938927124847e-10. Both z > q and A > 1/(gamma q) are strict, where q = 1 − exp(−1/gamma). The tree series converges at (z,A), so the probability sum for a finite number of roots decreases exponentially by the weighted counting argument.

The proof status inherits the asterisk on the public Rex bound. The computation verifies the generating function and its transfer given the original witness-forest probability estimate. OpenAI Codex assisted with derivation, implementation, independent recomputation and drafting.

## Reproduce

```sh
python -m pip install python-flint==0.8.0
python verify.py 1.047766084 3103972423548368043943413/2000000000000000000000000 768701658618385077578857/1250000000000000000000000 1.2390251 --n 89 --j 60
python -m unittest -v
python audit_55a.py --bits 256 --public-benchmark
```

The independent checker uses a different integer generating-function recurrence and includes the failed stronger threshold 3.047766083 as a control. The archived receipts use python-flint 0.6.0.

[Rex2026 proof and original numerical parameters](https://github.com/rexmhall09/acyclic-chromatic-index-bound/tree/ef9e2301be6460972904ac895094855d99619411) · [KLS v1](https://arxiv.org/abs/2602.14859v1) · [Registry problem](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/constants/55a.md)
