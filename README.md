# Canonical thresholds and the distribution of common prime divisors

Robin Gounder (Vaionex Corporation) and Samuel Schmidt (Vaionex Corporation and Cornell University). Correspondence to robin@vaionex.com.

[Paper](Canonical-Thresholds.pdf) · [LaTeX source](Canonical-Thresholds.tex) · [Release and checksums](https://github.com/Kohze/canonical-thresholds-common-prime-divisors/releases/tag/v1.4.0) · [BibTeX](CITATION.bib)

Given several polynomial gcds at the same integer point, how accurately can independent local data reproduce the gcds and a residue of that point? The proposed theorems identify an exponent and a logarithmic multiplicity from a simultaneous log resolution. For one gcd at natural precision the exponent before truncation is the canonical threshold. For a cube the paper gives periodic corrections to the law. With one additional digit at each selected prime it gives an equivalent for the remaining error, including an additional logarithm at integral thresholds. It also treats smooth sampling. At the first integral threshold in codimension at least three the paper also treats the gcd at natural precision. It characterizes equality in a lower bound for the normalized coefficient. Already for squared gcds of three affine linear forms its proposed closed range is the full half-line from that bound to infinity. A normal limit for reduced residues with a random modulus leads to a growth law for the coefficient along primorials.

For the squared gcd of three coordinates, the paper gives a proposed asymptotic proportional to log(X)/X. The reported interval for the limiting coefficient comes from a finite average and a bound on the remaining variance. The finite cube counts are a separate comparison. They show appreciable error even at the largest tabulated side.

## Recent results

Section 20 gives a joint normal approximation for reduced-residue counts with any fixed number of prescribed lengths growing to infinity up to a polynomial bound. The variance for most moduli is asymptotic to the coprime density times the number of squarefree divisors up to the length, divided by six. A second normal law describes fluctuations of the logarithmic variance across moduli. Sections 17–19 cover relative tails, the Brownian path limit and fixed powers of the individual modulus.

## Review status

This research preprint includes an AI disclosure. OpenAI Codex prepared the proposed deductions, manuscript and checks. The arguments and claims to novelty require independent review. The tests cover selected examples and finite steps. They do not prove the main theorems.

## Reproduction

Build the TeX file with XeLaTeX three times for settled references. The build uses Times New Roman and newtxmath. The checks were run with Python 3.11.5 with NumPy 1.26.4 and Lean 4.37.1 through Elan. Run the following from the repository root.

```shell
python checks/run_checks.py --quick --lean
python checks/run_checks.py --lean
```

Omit `--lean` to run the Python checks alone. Use `--jobs 1` for lower peak memory. The first command compares reduced tables against the corresponding parts of the stored reports. The second runs the full checks in fresh temporary directories and compares the output to the JSON files in [checks](checks/). Some tables include rounded floating-point diagnostics alongside the exact counts or bounds. The manuscript explains the scope of each check.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). See [LICENSE.md](LICENSE.md).
