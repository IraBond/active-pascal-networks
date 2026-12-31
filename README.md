# Resistance scaling in active Pascal graphs

**Marley Savage** · 31 December 2026 · Research note and verification materials

What happens to the resistance of Pascal’s triangle as its depth grows? Build a circuit from the binomial coefficients that survive modulo a prime and put a one-ohm resistor on each surviving link to a parent. Every finite circuit has rational resistance. For primes 5 and 7 the limiting ratios between successive depths have nonsolvable Galois groups, so neither ratio can be written in radicals over the rationals. The three-page [research note](Pascal-Networks-Marley-Savage.pdf) gives the argument for all depths. This is a computer-assisted proof with checkable polynomial witnesses. It has not been certified by a proof assistant. No novelty or priority is claimed.

[Download the complete verification kit](Pascal-Networks-Marley-Savage.zip) · [Three-row data table](ratios.csv) · [Browse on Hugging Face](https://huggingface.co/datasets/nachenberg/active-pascal-networks)

## Reading the data

Each row of `ratios.csv` gives the prime, the approximate limiting resistance ratio, its algebraic degree and the Galois group of its minimal polynomial. Multiply each integer bound by 10 raised to `scale_exponent` to recover the exact interval. Read the bound columns as strings or arbitrary-precision integers to preserve every digit. The ZIP contains the original note, scripts, witnesses and reference outputs. The CSV summarizes those outputs separately.

## Reuse

You may use, copy, modify and share the note, code and data for any purpose. No attribution is required.

## Verify without a computer algebra system

Extract all files to one directory. Use Python 3.9 or later with assertions enabled.

    python verify.py
    python direct.py

The first checker uses only the Python standard library. It never calls the symbolic generator. The second checks the two smallest positive depths independently with exact fractions by eliminating the original graph, without using the symbolic block system. Reference outputs are in verification.txt and direct.txt. polynomials.txt lists the fixed-point and multiplier polynomials in descending order. Reported brackets multiply each endpoint by 10^−24.

## Inspect the witnesses

Each `p*.json` contains integer coefficient arrays in ascending order, including any constant term. The two-column polynomial matrix V is divided by den to obtain potentials. Both columns have C grounded. The first uses unit current from A to C, the second from B to C. Rows are A, B, the hubs in row-major order, then the entrances in row-major order excluding the top entrance A. The lower terminals B and C include unit leads before normalization. The checker computes all edge currents in both directions and enforces charge conservation at every vertex including the ground. All tests use exact arithmetic.

The arrays apex, base and projective store numerator and denominator pairs for h, g and F. fixed stores f, multiplier stores q. For a square-free reduction of a polynomial over the field of l elements, its gcd with X^(l^j)−X counts by degree all factors with degree dividing j. Subtraction of factors already counted recovers each degree pattern in the note. For nonmonic input the leading coefficient must be invertible modulo l. The checker verifies this. The irreducible reduction and the exact composition checks avoid reliance on trusting a resultant implementation.

To regenerate the witnesses, use a copy of the folder. Running solve.py replaces its three JSON files. The generator was tested with SymPy 1.14.0.

    python -m pip install sympy==1.14.0
    python solve.py
    python verify.py

## Method and scope

Marley Savage is a project pen name. Several AI models contributed to the derivation, code, exposition and review. We’re sharing this because we enjoyed exploring it. The proof and computational witnesses are supplied for independent review. The two verification scripts use different methods. The degree-seven coefficient list inside verify.py checks agreement with the polynomial printed on page 3. The independent divisibility and modular checks establish the mathematical claims.

The conclusions concern only the graph in the note, with no horizontal links. Spectral exponents require a separate argument. Earlier related work on Pascal–Sierpiński resistance networks includes S. D. Bedrosian and X. Sun, [1989](https://doi.org/10.1016/0016-0032(89)90047-1) and [1990](https://doi.org/10.1007/BF01236448). Equivalence of their constructions with this one remains unverified. References to related results or corrections are welcome.
