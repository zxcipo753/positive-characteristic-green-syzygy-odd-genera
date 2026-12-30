# The arithmetic of the middle canonical syzygy in odd genus

Peiwei Wu and Qian Peng · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

## Source revision

The source candidate **1.2.0** revises [v1.1.0](https://doi.org/10.5281/zenodo.25789113). The included `main.pdf` is the published v1.1.0 paper. Use [main.tex](main.tex) for the revised statements and proofs.

Theorem 1 now includes integral stable curves. The horizontal component is $k$ times the reduced closure of the characteristic-zero Hurwitz divisor. After removing the vertical multiplicity, the determinant detects pencils on partial normalizations, with one degree charged per normalized node. Off this horizontal divisor the vertical multiplicity bounds the nullity at every point of the special fiber. Section 5.3 characterizes equality on the general curve.

Section 2 bounds the elementary divisors and gives the nullity when the prime-to-$p$ part of $k$ is smaller than $p^2$. This nullity formula concerns base-point-free Grassmannian systems. Section 7 exhibits systems with different nullities at the same determinant length. For degrees below the order of the multiplier, Section 4 gives the dimension and existence criterion for linear series on the dilation curve and its partial normalizations.

## Version history

**v1.1.0 · 2026-12-30** updates v1.0.1. The first release is dated December 28, 2026.

In v1.1.0, Section 4 proves the numerical bound for linear series in every characteristic. For $a$ sections, each retained node contributes $a-1$ zeros to a determinant on the normalization. Releasing a node lowers the degree bound by $a$. This gives $h^0(L)h^0(\omega_C L^{-1})\le g$ for contributing bundles on a general smooth curve. Smoothing a pencil on the same nodal curve gives the opposite Clifford bound. Fedorchuk's work remains cited for the construction and for comparison.

## The support criterion

Let $C$ be a smooth curve of genus $g=2k+1\ge 3$ over an algebraically closed field of characteristic $p>0$. Remove all factors of $p$ from $k$, leaving $b=k/p^{v_p(k)}$.

| Arithmetic condition | Curves with nonzero $K_{k,1}(C,\omega_C)$ |
| --- | --- |
| $b<p$ | Exactly those admitting a pencil of degree at most $k+1$ |
| $b\ge p$ | Every smooth curve of genus $g$ |

Equivalently, the generic vanishing holds exactly when every binomial coefficient in row $k-1$ is nonzero modulo $p$. The first genus of generic failure is $2p+3$. For example, in genus nine the general curve has vanishing in characteristic two and nonvanishing in characteristic three.

Sections 2–5 compute the integral determinant, identify its kernel on a nodal curve and exclude horizontal components through that curve. Section 6 gives sufficient conditions in even genus and a linear growth criterion for special curves. Sections 7–9 describe finite calculations. The criterion does not determine all generic dimensions at exceptional primes or classify every even genus.

## Reproduce the calculations

Run from this directory with Python 3.8 or later. The program uses only the standard library and has no external inputs. Keep assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The default run checks the integer identities through $q=80$ and the binomial criterion at primes through 83. It checks the binary example in Section 7.1, with 45,045 columns, rank 44,756 and nullity 289. It also checks eight lifted matrices modulo $p^5$, including five comparisons with the uncompressed surface differential. The field calculations cover all 132 entries for genera 5–15, the genus-16 dilation entries, the genus-17 dilation entry at 7 and the five additional nodal examples in Section 8.

| Option | Additional calculations |
| --- | --- |
| `--full-direct` | Extends the direct surface product checks from all three models through genus 11 and the tangent and ribbon models through genus 13 to the full 132-entry table. |
| `--extended` | Adds the genus-17 dilation calculations at 2, 3 and 5 and both genus-16 polynomial limits. |

To reproduce the complete set of calculations, run

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py --extended --full-direct
```

Each field row lists genus, characteristic, model, column count, rank and nullity. The model codes are N for the dilation curve, T for the reduced tangent surface and R for the ribbon. The last line of a successful run is `PASS` and the exit status is zero.

For the lift at $(q,p)=(4,2)$, the successive nonzero layer counts are 28 and 18. The determinant valuation is their sum, 46. The first count alone gives the nodal nullity. A positive nullity on a special model gives an upper bound for the general curve. The argument that forces nonvanishing on the whole fiber is in Section 5 and is outside the scope of the program.

## Source and integrity

The source contains an embedded bibliography. The checksum list covers the source, program, README and both metadata files. It excludes the earlier PDF. Run the following command from this directory.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

## Earlier Lean 4 companion

The separate [v1.0.1 companion](https://github.com/zxcipo753/positive-characteristic-green-syzygy-odd-genera/releases/tag/v1.0.1) covers selected algebraic and arithmetic steps of an earlier manuscript. For example, `flag_split` is an identity for arbitrary families, while `evaluate_flag` assumes `FlagEuler`. The geometric comparison, specialization argument and current results on linear series are outside that formalization. This source tree contains no Lean archive.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
