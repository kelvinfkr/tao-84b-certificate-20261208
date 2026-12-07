# Tao 84b upper bounds 1.99911004 and 1.99909249

Kairui Feng (SII & Tongji), 8 Dec 2026.

The lattice argument below improves Althoefer's 1.9993 upper bound for the real sum–product exponent. The HMR tower gives 1.99911004. The FireflySentinel tower gives 1.99909249 with the asterisk inherited from that public construction. The exact improvements over 1.9993 are 0.00018996 and 0.00020751.

## Lattice estimate

Let Λ be the logarithmic image of the unit group of a totally real field of degree d. It is a rank d − 1 lattice, with exactly two units above each logarithmic vector. Write S(Y) for its intersection with the closed sup-norm ball of radius Y. For each occupied coset of 4Λ in S(2Y), fix one point t of the intersection. The map x ↦ (x − t)/4 injects that intersection into S(Y). Consequently |S(2Y)| ≤ 4^(d − 1)|S(Y)|. If G consists of the units in the logarithmic ball of radius Y, the log map sends GG into S(2Y) with fibers of size at most two. Therefore |GG| ≤ 4^(d − 1)|G|.

## Explicit exponents

Use Althoefer's A = GP with P the additive box of radius εX centered at the positive integer X. Choose ε = 0.2360679774, strictly below √5 − 2. Every quotient of two elements of P that is a unit lies inside the strict separation interval in BSSZ Lemma 3.4 at all embeddings. It follows that multiplication from G × P is injective.

Let D bound the root discriminant of the tower and choose a strict upper base R for the regulator estimate in BSSZ Lemma 3.1 at s > 1. Set M₂ = R²D/ε² and M₁ = 4(1+ε)M₂. Althoefer's bounds and the lattice estimate above bound the exponential density bases for products and sums by 4R/Y and (M₁exp(Y)/X + M₂/X²)/Y², respectively. BSSZ Lemma 3.5 and §5 give the growth exponent L = log(4.16Y + 1) + log(2εX + 1). The fixed prefactors in the unit and integer counts contribute (1+o(1))^d along the tower. The strict inequalities verified by the certificate, including −log(q) > cL, absorb these factors. Here q bounds both density bases. Multiplication is injective and the lower bound for |A| grows exponentially for the chosen parameters, so this yields arbitrarily large real sets and the exponent 2 − c.

| Tower | D | s | R | Y | ℓ | q | c |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HMR | 857.57 | 1.37197 | 101.95608 | 1124 | 1131.455 | 0.36283303 | 0.00088996 |
| FireflySentinel | 833.243646812032 | 1.37382 | 99.96184 | 1102 | 1109.426 | 0.36283790 | 0.00090751 |

Take X = floor(exp(ℓ)). The main verifier uses exp(ℓ) − 1 ≤ X ≤ exp(ℓ) with outward rounding. The independent verifier also obtains the exact integer floors. The independent PARI/GP replay checks the field and relative discriminants for the second row. The public FireflySentinel tower argument supplies the unbounded degrees and the constant root discriminant.

OpenAI Codex assisted with derivation, implementation, independent recomputation, and drafting.

## Reproduce

~~~sh
python -m pip install python-flint==0.8.0
python verify.py 857.57 1.37197 101.95608 1124 1131.455 .36283303 .00088996
python verify.py 833.243646812032 1.37382 99.96184 1102 1109.426 .36283790 .00090751
python -m unittest -v
python audit_numerics.py
python audit_local.py
gp -fq -s 128M audit_fields.gp
~~~

[BSSZ preprint](https://arxiv.org/abs/2605.28781v1) · [Althoefer's numerical note](https://althofer.de/improved_constant_052.pdf) · [HMR §3.3.3](https://arxiv.org/abs/1901.04354) · [FireflySentinel tower and PARI certificate](https://github.com/FireflySentinel/optimization-constants-llm-experiment/tree/43663d0b4eba254c3414e62a705dbf756ddd1b34/c87-upper)

The [parameter refinement](refinement/README.md) provides the stronger numerical certificates 1.99911002956 and 1.99909247608, using the same analytic transfer.
