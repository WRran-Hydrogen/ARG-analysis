# DIVERGE 4.1 environment

`scripts/local_analysis/73_gu_functional_divergence_2026.py` needs the `diverge` package, which is
not in the project pixi environment and should not be put there: it pulls in its own pinned
scikit-bio, pandas and matplotlib. It lives in a separate virtual environment.

## What it is

DIVERGE 4.0/4.1 is the authors' own Python reimplementation of the DIVERGE desktop program
(Gu, Zou, Su, Huang, Zhang and Zheng, "An Update of DIVERGE Software for Functional Divergence
Analysis of Protein Family", *Mol Biol Evol* 30:1713; the Python release is described in a 2025 MBE
paper). It wraps the original C++ implementations of Gu99, Gu2001, Type-II, RVS, FDR, the
asymmetric test and the effective-number-of-sites estimator through pybind11, so the statistics are
the published ones and not a reimplementation of them.

## Why it is built from the repository and not from PyPI

`pip install diverge` fails on any platform. The 4.0.4 source distribution on PyPI ships the C++
sources without their headers (`src/*/GZf2.h` and 97 others are absent), and its `setup.py` reads a
`requirements.txt` that is also absent, so the build dies before it reaches the compiler. The only
wheels published are `win_amd64`. The repository has the complete sources.

## How this one was built

```bash
python -m venv ~/.local/share/diverge4-venv
~/.local/share/diverge4-venv/bin/python -m pip install pybind11 setuptools wheel numpy
git clone --depth 1 https://github.com/zjupgx/diverge4.git
# built at commit 1b327f31ab06bb46289a3143df58e22b003abbef, 2026-09-16
~/.local/share/diverge4-venv/bin/python -m pip install --no-build-isolation ./diverge4
```

`pybind11` has to be installed into the environment *before* the build and the build has to run with
`--no-build-isolation`, because `setup.py` imports `pybind11.setup_helpers` at the top level. A C++
compiler is required; g++ 15 built it with no changes to the sources.

Verified against the package's own tutorial data (`Tutorial/test_data/CASP.aln` with `cl1.tree` and
`cl2.tree`) before being used: Gu99 returns θ_MFE = 0.1562, which is exactly
`1 − r_X/r_max = 1 − 0.59697/0.70747`, together with θ_ML = 0.1240 ± 0.0302 and an LRT of 16.82, and
Type-II returns θ_II = −0.0220 ± 0.0582. `Gu2001` raises `RuntimeError` on that dataset, which has
zero-length branches throughout; it is not used here.

## Running

```bash
~/.local/share/diverge4-venv/bin/python scripts/local_analysis/73_gu_functional_divergence_2026.py
.pixi/envs/default/bin/python scripts/local_analysis/74_map_gu_divergence_to_pocket_2026.py
```

Script 73 writes the DIVERGE summary and per-site posteriors; script 74 joins them to the structural
partition and runs the pocket tests. Script 74 also appends the estimability flags and the
boundary-corrected LRT p-values to the summary file, so run it after 73 and before reading anything.
