# The arithmetic of the middle canonical syzygy in odd genus

Peiwei Wu and Qian Peng · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

## Version history

**v1.1.0 · 2026-12-30** updates v1.0.1, released on 2026-12-28. The paper retains its original date.

Section 4 now proves the numerical bound for linear series in every characteristic. For $a$ sections, each retained node contributes $a-1$ zeros to a determinant on the normalization. Releasing a node lowers the degree bound by $a$. This gives $h^0(L)h^0(\omega_C L^{-1})\le g$ for contributing bundles on a general smooth curve. Smoothing a pencil on the same nodal curve gives the opposite Clifford bound. Fedorchuk's work remains cited for the construction and for comparison.

## The support criterion

Let $C$ be a smooth curve of genus $g=2k+1\ge 5$ over an algebraically closed field of characteristic $p>0$. Remove all factors of $p$ from $k$, leaving $b=k/p^{v_p(k)}$.

| Arithmetic condition | Curves with nonzero $K_{k,1}(C,\omega_C)$ |
| --- | --- |
| $b<p$ | Exactly those admitting a pencil of degree at most $k+1$ |
| $b\ge p$ | Every smooth curve of genus $g$ |

Equivalently, the generic vanishing holds when every binomial coefficient in row $k-1$ is nonzero modulo $p$. The first genus of generic failure is $2p+3$. For example, in genus nine the general curve has vanishing in characteristic two and nonvanishing in characteristic three.

Sections 2–5 compute the integral determinant, identify its kernel on a nodal curve and exclude horizontal components through that curve. Section 6 gives sufficient conditions in even genus and a linear growth criterion for special curves. Sections 7–9 describe finite calculations. The support criterion leaves the general nullity at exceptional primes and the full even-genus classification open.

## Reproduce the calculations

Run from this directory with Python 3.8 or later. The program uses only the standard library and has no external inputs. Keep assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The default run checks the integer identities through $q=80$ and the binomial criterion at primes through 83. It also checks eight lifted matrices modulo $p^5$, including five comparisons with the uncompressed surface differential. The field calculations cover all 132 entries for genera 5–15, the genus-16 dilation entries, the genus-17 dilation entry at 7 and the five additional nodal examples in Section 8.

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

This release contains the LaTeX source with an embedded bibliography. The checksum list covers the five other files, including the hidden Zenodo metadata file. Run the following command from this directory.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

## Earlier Lean 4 companion

The v1.0.1 release notes describe a separate partial Lean 4 archive, `gm039-syzygy-lean4-v101.tar.gz`. They report 88 unconditional declarations covering arithmetic, Smith forms, Koszul maps, nodes, chains, ribbons, strands and limits of pencils, checked across four independent kernel gates without custom axioms. The result `flag_split` holds for arbitrary families, while `evaluate_flag` assumes `FlagEuler`. The geometric transfer lies outside that formalization. This source distribution omits the archive and makes no formal verification claim for the new argument.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
