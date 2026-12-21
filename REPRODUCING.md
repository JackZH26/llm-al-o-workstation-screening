# Reproducing the release

## Scope

The workflow starts at the reduced data in `data/` and does not call Quantum ESPRESSO, a network service or a language model. It calculates the numerical tables, creates the figures and exports the coordinate sets. Only initial environment setup needs a package source. The primary records came from a single Apple M4 Pro desktop machine with 14 CPU cores and 48 GiB of unified memory. The 705 screening jobs used Quantum ESPRESSO 7.5 on four MPI ranks. No MPI installation is required here.

## Set up a clean working tree

Use a fresh directory. The plotting and analysis programs overwrite their own output files. Use a copy if you have edited the tables or figures.

```sh
git clone --branch v1.1.0 --depth 1 https://github.com/JackZH26/llm-al-o-workstation-screening.git
cd llm-al-o-workstation-screening
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
python code/verify.py --manifest
```

A downloaded release archive can be used in place of the clone. Start in its extracted root at the environment step. On Windows activate the environment with `.venv\Scripts\Activate.ps1`. The supplied Python code derives paths from the location of the script.

## Rebuild and check

```sh
export MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
python code/analyze.py
python code/crystals.py
python code/plots.py
python code/verify.py
```

The expected final line is `All scientific checks passed.` The scripts return a nonzero status on an assertion or comparison failure. The unmodified archive contains 32 input files, 35 generated tables, 69 CIFs and nine figure PDFs plus a preview. The analysis checks, among other quantities, 134 balanced energy comparisons, 35 paired controls, 190 direction–width records, 10 dynamical matrices and 24 harmonic sums.

To test regeneration without existing results, copy `data/` and `code/` alone to the same empty directory and run the four commands from there, using the prepared environment. The programs create `tables/`, `structures/` and `figures/` automatically. The manifest check applies only to the original distribution.

## Inspect the dependence on the comparison set

After rebuilding, the following example prints the leading direction for the contribution with the full denominator, then identifies the paired controls whose classification changes on restoring the electron count.

```python
import pandas as pd

order = pd.read_csv("tables/selection.csv").query("metric == 'C_S'")
print(order[["width_Ry", "criterion", "designs", "directions", "key", "lower", "upper"]])
pairs = pd.read_csv("tables/paired_refilling.csv")
print(pairs.loc[pairs.reversal_fixed != pairs.reversal_refilled, "id"].tolist())
```

The all-direction leader is `T723_02` at each width. With `R` applied the leaders are `T685_01` and `T713_01`. The two paired IDs are `T689` and `T711`. The meaning and limits of each comparison appear in [Methods](docs/methods.md).

## Environments

The reference build used Python 3.12.15, NumPy 2.5.3, SciPy 1.18.1, pandas 3.0.6, Matplotlib 3.11.2, ASE 3.29.0 and Pillow 12.3.0 on macOS arm64. A second environment uses NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Matplotlib 3.11.2, ASE 3.30.0 and Pillow 13.0.0. The version bounds in `requirements.txt` are installation guidance. The two named environments are the tested combinations.

Different versions of a renderer or numerical library can change byte representations. Degenerate eigenvectors may rotate and several optimal reference mixtures can share the same energy. The portable scientific checks compare observables with explicit tolerances. The maximum allowed discrepancy from the recorded direct mode frequencies in `verify.py` is 0.00016 cm⁻¹. The optical checks allow rounding at 0.000005 states eV⁻¹ per cell in the density of states and 0.0015 eV Å⁻² in the recombined numerator.

## What a successful run establishes

It establishes consistency with the released numerical evidence, including the underlying static tensors, signed eigenvalues and force matrices. It does not establish completeness of the reference pool, a unique band assignment, a converged continuous spectrum, synthesis, superconductivity or the comparative effectiveness of an LLM. Read [Methods and limitations](docs/methods.md) before using the estimates.
