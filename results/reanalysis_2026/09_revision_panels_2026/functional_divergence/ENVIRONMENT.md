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

---

# tdg09

`scripts/local_analysis/75_tdg09_prepare_inputs_2026.py` and `76_map_tdg09_to_pocket_2026.py`
run and read tdg09, which covers the dimension Gu's type-II estimator could not be fitted
for on this cohort: whether the amino acid a site prefers differs between two groups.

## What it is

  Tamuri AU, dos Reis M, Hay AJ, Goldstein RA (2009) Identifying Changes in Selective
  Constraints: Host Shifts in Influenza.  PLoS Comput Biol 5(11): e1000564.
  doi:10.1371/journal.pcbi.1000564

Per site it fits WAG with one set of site-specific amino-acid frequencies across the whole
tree, then WAG with one frequency vector per group and a shared rate scaling factor, and
reports the likelihood-ratio test between them.  Java, no build step needed: the
repository ships `dist/tdg09.jar` with its dependencies in `lib/`.

## Where it came from

```bash
git clone https://github.com/tamuri/tdg09.git
java -cp dist/tdg09.jar tdg09.Analyse \
  -alignment aln.phy -tree tree_clade.nwk -groups Nc Ba -threads 8 > out_clade.yaml
```

Sequential PHYLIP alignment, Newick tree, groups named by a two-letter prefix on the
sequence names.  Output is YAML-ish on stdout, with a per-site progress log interleaved,
which is why script 76 parses the `FullResults` block directly instead of loading the file
as YAML.

## Three things read out of the source, not assumed

Each changed what the analysis could claim, so each is recorded with where it was found.

**Gaps are missing data, not deleted columns.**  `PhyloAlignment.loadAlignmentAtSite`
maps any state outside the twenty amino acids to state 20, which the likelihood treats as
missing.  All 316 columns are therefore scorable and all 21 pocket sites are in - the
occupancy ladder DIVERGE forced was not needed here.

**Groups are a property of the sequence, so the tip-only rule cannot be expressed.**
`Analyse.validate` checks every named group against the taxon names and drops any group no
tip carries, printing `WARNING: group(s) [Bg] unused and will be ignored`; internal nodes
labelled with a dropped group then match nothing and the run dies with a
NullPointerException in `printGroupChanges`.  Internal branches must inherit a tip group,
and `TreeNodeLabeller` assigns them by child unanimity, so the labelling is the
maximal-clade rule by construction.  The sensitivity analysis uses the shallow cohort
instead, as the Gu type-I panel did for the same reason.

**The FDR column is not a q-value.**  `Analyse.doLRT` computes `p * n / rank` with no
step-up enforcement and the comment in the source calls it the "naive method", so it is
not monotone in p.  Script 76 recomputes a proper Benjamini-Hochberg q from the same
p-values and thresholds on that, keeping tdg09's own column alongside.

The p-values themselves were checked rather than trusted: PAL's
`LikelihoodRatioTest.getSignificance` doubles the log-likelihood difference internally, so
the reported p equals `chi2.sf(2 * delta lnL, dof)`.  Verified on the package's own
example output - site 2, delta lnL 8.109321, dof 2, reported 0.0003007, and
`exp(-8.109321) = 3.006e-4` - and again on every site of every run here, where script 76
prints the largest discrepancy.

One behaviour is left alone and reported rather than changed: tdg09 runs with
`Constants.DELETE_SINGLES = true`, so a residue occurring exactly once at a site is
converted to missing before the models are fitted.  On 45 giant-virus sequences that
discards real observations, and it is the published behaviour.

## Branch lengths

tdg09 takes branch lengths as given.  The trees in `ncldv_pf00144/sets` carry HyPhy's
codon-model lengths, so each pruned topology is re-fitted under WAG+G4 with `optEdge` only
by `75b_tdg09_optimise_branch_lengths_2026.R`, leaving the topology and with it the clade
structure untouched.  This was not cosmetic: total tree length fell by 18 to 33 per cent
(for example 96.95 to 66.54 for the full giant-virus-versus-bacterial contrast), so codon
lengths would have inflated every transition probability.
