# LLM-assisted Al–O materials screening on a personal workstation

**Numerical data, structures, figures and analysis code** · Version 1.1.0

[Archived version 1.1.0 · DOI 10.5281/zenodo.25549367](https://doi.org/10.5281/zenodo.25549367) · [GitHub release](https://github.com/JackZH26/llm-al-o-workstation-screening/releases/tag/v1.1.0)

[Jian Zhou](https://jzis.org/), JZ Institute of Science

This collection supports a retrospective analysis of first-principles screening for aluminum–oxygen superconductor candidates. It asks which decisions survive checks of the numerical settings and of the electronic states that contribute to a screening score.

The structures are computational proposals. The collection establishes neither synthesis nor experimental superconductivity. It includes no article draft, research conversations or solver executables.

[Reproduce the results](REPRODUCING.md) · [Data dictionary](docs/data-dictionary.md) · [Figure guide](docs/figures.md) · [Methods and limitations](docs/methods.md) · [How to cite](#citation-and-licenses)

![Three computational structures with B–C, Li–H and nickelate layers](figures/families-preview.png)

[View the full figure and its scale bars](figures/families.pdf)

## What can be examined

| Question | Observation in this sample | Entry point |
| --- | --- | --- |
| Which calculations advanced? | 67 designs, 55 reduced formulas, 39 initial advancements and three phonon follow-ups | [Design ledger](tables/decisions.csv) |
| What did the workstation run? | 705 four-rank solver attempts totaling 54.76 wall hours, including retries and controls | [Attempts](data/attempts.csv) |
| Was the energy comparison well relaxed? | 21 of the 39 initial advancements met both residual criteria in the matching static run | [Residual sensitivity](tables/residual_sensitivity.csv) |
| Does Al substitution improve the electronic response? | All 35 Al cells had a smaller basal length than the paired Ga cells. The density-of-states difference changed sign in 11 pairs on broadening. Only three pairs met both residual criteria in both cells. | [Coordinates and controls](tables/controls.csv) · [Electronic response](tables/control_DOS.csv) |
| Which states supplied the high optical response? | In T723 a sampled doublet below the Fermi level accounted for 99.96% of the leading narrow-width numerator. | [Band contributions](tables/band_support.csv) · [Axial splitting](tables/axial_sweep.csv) |
| Does the order survive a check of the original geometry? | T723/02 has the largest spanning-rank contribution in the complete set. Restricting the comparison to the 15 designs meeting the residual criteria changes the leader to T685/01 at 5 mRy and T713/01 at 15 mRy. | [Rank bounds](tables/rank_bounds.csv) · [Eligible comparisons](tables/selection.csv) |
| How close are the sampled energies to the Fermi level? | Six of 27 designs have no sampled value within 68.03 meV. The finite-width kernel still carries weight outside that interval. | [Coverage](tables/energy_sampling.csv) · [Figure](figures/sampling.pdf) |
| Does the treatment of electron count matter? | Holding each electron count fixed exchanges T689 and T711 in the set of sign reversals. Both conventions give 11 reversals among the same 33 Fermi–Dirac pairs. | [Refilling](tables/paired_refilling.csv) |
| How much work followed a flagged comparison? | Later runs on 18 designs account for 14.99 h. Some produced information used in later tests. This time cannot be assumed recoverable. | [Timeline](tables/post_comparison.csv) · [Sensitivity](tables/sensitivity_summary.json) |
| Did the material tests settle stability? | T670 and T674 had adverse boundary-mode tests. The T723 follow-up was incomplete. | [Direct modes](tables/direct_modes.csv) · [Mesh tests](tables/grid_checks.csv) |
| How sensitive were earlier pairing estimates? | Four archived grids were evaluated at six Gaussian widths with a common isotropic calculation. | [Mode sums](tables/harmonic_estimates.csv) |

The study selected an initial local Al–O environment. Relaxations could change bond lengths and cell vectors. The count of admissible element sets, reuse of references and matched substitutions are separately measurable. The archive has no equal-cost random search or matched model trial from which to infer a speedup.

## Quick start

Use a fresh Python environment. The scripts read only these files and write to the three derived directories. They launch no DFT jobs.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt

# Check the pristine release, including exact hashes.
python code/verify.py --manifest

# Recompute the numerical results and render the figures and structures.
python code/analyze.py
python code/crystals.py
python code/plots.py
python code/verify.py
```

Rendered PDFs may differ at the byte level across platforms. Run the manifest check before regenerating the figures. The numerical checks use explicit tolerances. See [reproduction details](REPRODUCING.md).

## Read the collection

- [data](data/) contains 32 reduced inputs, including energies, reciprocal weights, electronic spectra and dynamical matrices.
- [tables](tables/) contains 35 generated CSV and JSON files. The original decisions and the retrospective conditions have separate fields.
- [structures](structures/) contains 66 matched static cells and three earlier examples as CIFs. T656 has a starting structure in the numerical inputs but no matching accepted static calculation.
- [figures](figures/) contains [three active-layer examples](figures/families.pdf), [historical structures](figures/benchmarks.pdf) and seven quantitative plots. Each panel is generated from archived numbers or Cartesian positions.
- [code](code/) contains the portable analysis, rendering and verification scripts. [MANIFEST.sha256](MANIFEST.sha256) covers all release files except itself.

The numerical extracts allow reanalysis without access to the private working directory. The archive does not include every original plane-wave output, pseudopotential file or wavefunction. Full reconstruction of wavefunction matching, historical LLM choices and experimental verification lies outside its scope.

## Citation and licenses

For the calculations reported in this study, cite the version archived on 23 December 2026.

> Zhou, J. (2026). *Reproducibility materials for LLM-assisted screening of Al–O superconductor candidates on a personal workstation* (version 1.1.0) [Data set and software]. Zenodo. [https://doi.org/10.5281/zenodo.25549367](https://doi.org/10.5281/zenodo.25549367)

The [Zenodo ZIP](https://zenodo.org/records/25549367) contains the 165 files from [tag v1.1.0](https://github.com/JackZH26/llm-al-o-workstation-screening/tree/v1.1.0), [commit 3c22d49](https://github.com/JackZH26/llm-al-o-workstation-screening/commit/3c22d49a64e857cc6b3f45d7fe0640c3d6a2a3c3). Use the checksum manifest inside that snapshot. The default branch includes the citation information added after deposit.

The [all-versions DOI](https://doi.org/10.5281/zenodo.25549366) identifies the collection across releases. The [LiMgAlO₂B₂ benchmark](https://doi.org/10.5281/zenodo.24770793) is a separate dataset.

The software is under [MIT](LICENSES/MIT.txt). Data, figures, structures and documentation are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for attribution and file-level scope.
