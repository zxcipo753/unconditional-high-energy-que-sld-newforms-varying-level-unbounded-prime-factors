# Unconditional high-energy arithmetic quantum unique ergodicity for SL(d) newforms of varying squarefree level and of d-th-power-free level in prime dimension

Qian Peng and Peiwei Wu · January 1, 2027 · v1.0.0

[GitHub repository](https://github.com/zxcipo753/unconditional-high-energy-que-sld-newforms-varying-level-unbounded-prime-factors) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Results

The preprint studies spherical cuspidal newforms of exact conductor and trivial central character on congruence quotients of SL(d, R) for d ≥ 4. It proves uniform tightness of the projected squared masses and convergence to Haar probability at high energy for all squarefree levels. In prime dimension both conclusions hold for every d-th-power-free level. The number of prime factors can grow without bound, and every fixed prime can eventually divide the level.

Theorems 1 and 1a give quantitative cusp estimates. Theorem 2 combines tightness and identification. Theorem 3 identifies surviving mass for arbitrary bounded local exponents, allowing sparse exceptions. Section 15 classifies zero height shifts by the condition that d divides k times the local conductor exponent. Its escaping examples satisfy the ramified identities and have nonzero constant terms. General nonescape at resonant cuts in composite dimension and at unbounded depth remains open.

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

A successful run exits with status 0 and ends with `PASS. Finite checks only. No analytic or QUE certification.` The program tests finite examples of the arithmetic identities, counts, radial weights, and escaping constructions. It does not certify analytic estimates, limiting arguments, or measure classification.

## Licenses

The manuscript is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The verification code is licensed under the [MIT License](LICENSE).
