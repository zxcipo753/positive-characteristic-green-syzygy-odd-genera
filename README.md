# The arithmetic of the middle canonical syzygy in odd genus

Peiwei Wu and Qian Peng · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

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
OMP_NUM_THREADS=1 python3 -B verify.py
```

The default run checks the integer identities through $q=80$ and the binomial criterion at primes through 83. It also checks eight lifted matrices modulo $p^5$, including five comparisons with the uncompressed surface differential. The field calculations cover all 132 entries for genera 5–15, the genus-16 dilation entries, the genus-17 dilation entry at 7 and the five additional nodal examples in Section 8.

| Option | Additional calculations |
| --- | --- |
| `--full-direct` | Extends the direct surface product checks from all three models through genus 11 and the tangent and ribbon models through genus 13 to the full 132-entry table. |
| `--extended` | Adds the genus-17 dilation calculations at 2, 3 and 5 and both genus-16 polynomial limits. |

To reproduce the complete set of calculations, run

```sh
OMP_NUM_THREADS=1 python3 -B verify.py --extended --full-direct
```

Each field row lists genus, characteristic, model, column count, rank and nullity. The model codes are N for the dilation curve, T for the reduced tangent surface and R for the ribbon. The last line of a successful run is `PASS` and the exit status is zero.

For the lift at $(q,p)=(4,2)$, the successive nonzero layer counts are 28 and 18. The determinant valuation is their sum, 46. The first count alone gives the nodal nullity. A positive nullity on a special model gives an upper bound for the general curve. The argument that forces nonvanishing on the whole fiber is in Section 5 and is outside the scope of the program.

## Build and integrity

Check the supplied files before rebuilding, since a new PDF may have different embedded timestamps.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
```

The checksum list covers the six other files, including the hidden Zenodo metadata file. The bibliography is part of the LaTeX source.

## Lean 4 companion archive (partial formalization)

Version `1.0.1` adds the Stage-1 Lean 4 companion archive `gm039-syzygy-lean4-v101.tar.gz`, verified across four independent kernel gates without custom axioms (88 audited unconditional arithmetic, Smith, Koszul, nodal, chain, ribbon, strand, and no-limit root declarations; see `SCOPE.md` inside the archive). Note that `flag_split` holds for arbitrary families while `evaluate_flag` assumes `FlagEuler`, and the algebraic-geometric transfer remains outside the Lean kernel.
