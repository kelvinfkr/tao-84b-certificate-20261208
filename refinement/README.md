# Refined rational parameters for Tao 84b

This uses the same mod-four lattice proof and the same HMR and FireflySentinel tower inputs as the first report. The HMR upper bound is 1.99911002956. The FireflySentinel upper bound is 1.99909247608, with the inherited asterisk. The CPU grid generated the parameter proposals. The accepted finite inequalities are checked in Arb.

| Tower | D | s | R | Y | log X before rounding | q | c |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HMR | 857.57 | 1.37197 | 101.95608 | 1123.499755859375 | 1130.9534032323565 | 0.362994578214 | 0.00088997044 |
| FireflySentinel | 833.243646812032 | 1.37382 | 99.96184 | 1101.899658203125 | 1109.3241881841736 | 0.362870935684 | 0.00090752392 |

Take the integer X as the floor of the exponential of the indicated parameter. The definition and transfer are in the [first certificate](https://github.com/kelvinfkr/tao-84b-certificate-20261208).

Kairui Feng (SII & Tongji), 8 Dec 2026. OpenAI Codex assisted with the search, verifier, independent recomputation and writing.

A fresh independent audit certified both integer floors, strict margins, and rejection at the adjacent Euler parameter with saving increased by 10⁻¹¹. Run python verify_tighter.py with python-flint 0.8.0. The exported parameter input carries the same mathematical tuples as the audit input.
