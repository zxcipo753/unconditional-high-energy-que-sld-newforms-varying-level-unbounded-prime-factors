# Unconditional high-energy arithmetic quantum unique ergodicity for SL(d) newforms of varying squarefree level and of d-th-power-free level in prime dimension

Qian Peng and Peiwei Wu · January 1, 2027 · v1.0.1

[Zenodo archive](https://doi.org/10.5281/zenodo.25870774) · [GitHub repository](https://github.com/zxcipo753/unconditional-high-energy-que-sld-newforms-varying-level-unbounded-prime-factors) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Results

The preprint studies spherical cuspidal newforms of exact conductor and trivial central character on congruence quotients of SL(d, R) for d ≥ 4. It proves uniform tightness of the projected squared masses and convergence to Haar probability at high energy for all squarefree levels. In prime dimension both conclusions hold for every d-th-power-free level. The number of prime factors can grow without bound, and every fixed prime can eventually divide the level.

- **Theorem 1** gives a uniform power bound for the probability that the first minimum is small. Condition (S) requires each parabolic rank to have a supply of unramified primes or nonresonant primes of bounded conductor exponent.
- **Theorem 2** gives convergence to Haar probability at high energy under (S) and (B). Both conditions allow arbitrarily large exponents at a sparse set of primes.
- **Theorem 3** assumes only (B), which bounds the number of primes whose exponents exceed a fixed threshold. Every vague limit at high energy is a multiple of Haar probability, with coefficient equal to the surviving mass.

**Section 15** shows that a rank k admits a zero height shift at a ramified prime p exactly when d divides k times the exponent of p in the level. The escaping examples satisfy the ramified identities and have nonzero constant terms.

It remains open whether tightness holds with the fixed bound in (S) replaced by $(\log P)^a$ for $a>0$. General nonescape at resonant cuts in composite dimension and at arbitrary depth also remains open.

## Files

| File | Contents |
| --- | --- |
| [main.tex](main.tex) | Standalone LaTeX source, including references and the resonance constructions |
| [verify.py](verify.py) | Exact finite checks in Python |
| [CITATION.cff](CITATION.cff) | Citation metadata for the verification code |
| [.zenodo.json](.zenodo.json) | Archival metadata for the preprint |
| [README.md](README.md) | Overview and instructions |
| [LICENSE](LICENSE) | MIT License for the code |

## Finite checks

Run the following command from the directory containing the files with Python 3.8 or later. Only the standard library is required.

```sh
python3 -I -B -W error verify.py
```

The 20 groups test finite examples of the arithmetic identities, counts, radial weights, and escaping constructions. A successful run exits with status 0 and ends with `PASS. Finite checks only. No analytic or QUE certification.` The checks do not certify analytic estimates, limiting arguments, or measure classification.

## Licenses

The manuscript is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The verification code is licensed under the [MIT License](LICENSE).
