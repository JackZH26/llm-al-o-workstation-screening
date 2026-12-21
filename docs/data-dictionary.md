# Data dictionary

## Conventions and keys

CSV files use a header and UTF-8 text. JSON arrays are in row order. A blank field denotes missing or inapplicable information. Times ending in `_utc` are UTC timestamps and durations ending in `_s` are wall seconds. Numerical data are given in their indicated file units. `Ha` denotes hartree, `Ry` rydberg, `eV` electronvolt and `A` in unit suffixes denotes ångström. The two energy conventions are defined in [Methods](methods.md).

Join design records on `id` (for example `T723`). `job`, `run` and `base` use the solver job identifier. Join directions to their band records on `key` (for example `T723_01`) plus the width. Band numbers and mode indices in the tables start at one. Python array indices start at zero. The chemical groups I, II and III represent covalent sheets, protected light-element layers and transition-metal oxide layers. A group numbered 1 to 6 instead denotes chronological order, in blocks of up to 12 designs.

## Primary inputs in data/

| File | Contents |
| --- | --- |
| `screen.csv` | One row per initial design. `passed_A` and `passed_B` are the archived decisions. `run` identifies the static energy match. `seed_run` is the first relaxation. `F_meV_atom` and `U_meV_atom` are energy excesses. Columns containing `end_pool` use the common reference pool. `force` and `stress` are in eV Å⁻¹ and GPa. Other columns give the attempt count and durations, nearest contacts, substitution and proposal timing. |
| `attempts.csv` | 705 solver attempts. Job status and SCF/BFGS fields have different meanings. `max_rss_GiB` is a sampled process metric and need not include every MPI rank. Input, output and optional XML hashes are provenance identifiers. The original job files are outside the distribution. |
| `design_cards.json` | Selected pre-run fields with times, formula, species and starting Cartesian sites. Maximum discrepancies are against the first input. `precard_sha256` in the ledger refers to the original record before reduction. |
| `coordinates.json` | Initial `seed` and available `static` cells. Three direct basis vectors appear as rows of `cell`. `xyz` contains Cartesian positions in Å and `symbols` gives the corresponding order. |
| `local_contacts.json` | Distances and per-Al counts of periodic O neighbors at 2.0, 2.1 and 2.2 Å. |
| `residuals.json` | Atomic force vectors in eV Å⁻¹ and 3-by-3 stress tensors in GPa for 66 static matches. |
| `settings.csv` | Electronic settings for 66 candidates, 35 chemical controls and 166 comparisons. Six mesh integers are divisions followed by shifts. `fd` denotes Fermi–Dirac occupations and `mv` cold smearing. Cutoffs, smearing and SCF error are in Ry. |
| `pseudopotentials.csv` | Element names, file names and MD5 identifiers as reported by the solver. No potential files are included. |
| `reference_pool.json` | 166 eligible reference entries with per-cell elemental counts, energy conventions, metadata and source digests. |
| `decompositions.json` | Elemental composition and recorded F and U solutions for each target. `active` gives nonnegative rational coefficients of reference cells. `candidate_Ha` and `mix_Ha` are whole-cell energies. `end_mix_Ha` is the common-pool reference optimum. |
| `ga_statics.json` | Matched Ga geometries, one per control ID, with the corresponding `run` in `settings.csv`. Lattice vectors and Cartesian positions are in Å, forces in eV Å⁻¹ and stresses in GPa. The matching Al cells and residuals are in `coordinates.json` and `residuals.json`. |
| `optical_sources.csv` | Map from each optical key to the SHA-256 digest of its original summary and the summary field containing the tracked record. `n005` and `n015` count reported ranks. Join `directions.csv` to `attempts.csv` for the three solver names and file digests. The original summaries and wavefunctions are outside the release. |
| `Al_Ga.csv` | Basal areas in Å² and matched settings, forces, stresses and geometric contrasts for the 35 accepted pairs. |
| `paired_spectra.npz` | Paired static electronic spectra. Key conventions appear below. |
| `directions.csv` | 95 explicitly evaluated signed directions. The suffixes 005 and 015 denote 0.005 and 0.015 Ry. `N` is two-spin DOS per eV per cell, `D` the archived RMS in eV Å⁻¹ and `eta` its recorded numerator in eV Å⁻². `scale` is 0.01 Å divided by the effective step. `cos2` is the recorded minimum near-Fermi squared principal cosine. |
| `band_weights.csv` | Selected energy-rank contributions to the two weighted scores for each direction, rounded in the source report. `width` is encoded as 005 or 015 (mRy). |
| `spectra.npz` | Expanded neutral and signed spectra, fractional reciprocal coordinates, integration weights and displacements. |
| `MgB2_anchors.json` | Three reference meshes for the recorded MgB₂ all-band response at 5 mRy. |
| `nickelate_examples.csv` | Selected Γ dimer splittings, M band-edge proxies and two powers of the scaled hopping. The two exchange columns are model estimates, in meV. |
| `direct_phonons.csv` | Ten individual spectra with labels, parent job names, wall durations, minimum signed wavenumber in cm⁻¹ and atom count. |
| `force_matrices.npz` | Raw complex force constants, masses in solver units, coordinates, wavevectors and signed comparison frequencies. |
| `followup_cells.json` | Static energies, settings, atoms and residuals for selected follow-up jobs including the doubled-cell displacements. Masses here are in atomic mass units. |
| `followup_spectra.npz` | Six neutral spectra for single-cell mesh checks on the tight T724 geometry. |
| `tight_energies.json` | Recorded refined T724 product mixtures and energy excesses, outside the 67 original decisions. |
| `historical_modes.csv` | Earlier grids. `iq` is the irreducible q-point index. `star` is its multiplicity. Frequencies are in cm⁻¹ and `lambda_mode` is a dimensionless unweighted branch contribution. `freq_cm` uses the crystal sum rule at Γ. `uncorrected_cm` retains the original frequency. |
| `historical_settings.csv` | Linked electronic settings and sampling methods for the four earlier harmonic sums. |
| `historical_labels.json` | Previously recorded labels, energy excesses and temperature estimates. They document previous choices and have no experimental status. |
| `example_cells.json` | Historical LiMg, NaMg and BC examples in the same cell and Cartesian format as `coordinates.json`. |
| `earlier_S2.json` | Separate S2 substitution series. DOS values here are per spin. |
| `legacy.csv` | 39 earlier records and mesh response diagnostics on the 15 positive labels. The legacy and alternative statistics use different definitions. |
| `compact_campaign.json` | Counts from a separate small-cell review. |
| `preflight.csv` | 113 preflight plans with launch flags, budgets, holds and original record digests. No computed property should be assigned to a design with no solver launch. |

## Binary arrays

Load the NumPy archives using `np.load(path, allow_pickle=False)`. They contain no serialized Python objects. All electronic energies except keys ending in `_mu` are referred to the Fermi energy of the corresponding run. All reciprocal weights sum to two. For electronic jobs the three reciprocal coordinates in the weight arrays are fractional.

- `spectra.npz` has three arrays per direction key. `_E` has shape (3, number of k representatives, number of ranks), with neutral, positive and negative spectra in that order and energies in eV. Neutral energies are expanded to the displaced mesh representatives. `_kw` has columns k1, k2, k3, weight. `_disp` is the positive Cartesian displacement in Å, shaped (atom count, 3).
- `paired_spectra.npz` uses a prefix such as `T674_Al` or `T674_Ga`. Suffixes `_en`, `_kw` and `_mu` give the electronic ranks, reciprocal weights and chemical potential in eV. The two individual members are aligned to their own chemical potentials.
- `followup_spectra.npz` uses each job name with suffixes `_ev` and `_kw`. These spectra differ from the original T723 screening geometry.
- `force_matrices.npz` uses the identifiers in `direct_phonons.csv`. `_K` is a complex 3N-by-3N raw matrix with consecutive Cartesian coordinates per site, `_mass` gives one solver mass per site and `_nu` gives printed signed wavenumbers. `_cell` and `_xyz` use Å. `_symbol` gives the ordered species. `_q` is fractional and `_qcart` is the stored Cartesian wavevector in units of 2π over the solver's lattice parameter. `T724_ASR` is the separate crystal sum-rule result.

## Generated outputs in tables/

| Group | Files and meaning |
| --- | --- |
| Decisions | `decisions.csv` adds residual flags, energy windows, changes and chronological groups. `census.json`, `arm_summary.csv` and `group_summary.csv` summarize the design records. `elements.csv` counts observed and combinatorial element sets. |
| Energies and forces | `end_mixtures.json` gives reoptimized product coefficients. `residual_sensitivity.csv` changes the force and pressure cutoffs conditional on the initial decisions. `contacts.csv` recomputes periodic neighbors. |
| Substitutions | `controls.csv` reports agreement of settings, areas and residuals. `control_DOS.csv` reports the two per-spin densities and their differences at both widths. `control_summary.json` counts signs in all 35 pairs and in the three matched residual pairs. |
| Electronic diagnostics | `responses.csv` contains the archived tracked scores alongside recomputed densities and energy-rank diagnostics. `band_support.csv` gives sampled extrema and recorded weights. `angles.csv` checks displacement collinearity. `reference_ratios.csv` changes the calibration mesh. `step_sizes.csv` gives lengths of the three reciprocal steps in Å⁻¹. |
| Maxima | `candidate_maxima.csv` records the maximizing direction at each width. `support_summary.csv` adds the fractional contribution of nonstraddling ranks and the absolute residual from omitted or rounded ranks. |
| Doublet | `doublet.json` gives rank-pair gaps, offsets and step size. `axial_sweep.csv` holds the chemical potential fixed. `refilling.csv` adjusts the chemical potential to restore the original electron count on the neutral spectrum. |
| Rank bounds | `rank_bounds.csv` records each key and width, the tracked score, the full two-spin denominator `N` and the recorded numerator `eta`. `fraction_S` is the weight fraction of spanning ranks. `eta_S`, `C_S` and `D_S` carry lower and upper suffixes `_min` and `_max`. Units are eV Å⁻² for the numerator and eV Å⁻¹ for the two scores. |
| Eligible comparisons | `selection.csv` reports the design and direction counts, leader, lower and upper score, and strongest alternative upper bound in each subset. `all` uses every probe, `R` applies the residual check, `R_FD` additionally requires Fermi–Dirac occupations and `one_index` retains only the direction numbered 01. |
| Energy coverage | `energy_sampling.csv` distinguishes 27 screening statics and six refined follow-up statics by `series` and `run`. `n_span` counts spanning ranks. Nearest distances and two radii are in meV. The fractional weights use the entire 5 mRy derivative sum. |
| Matched counts | `paired_refilling.csv` has 33 Fermi–Dirac controls. `delta5` and `delta15` retain the original chemical potentials. Each cell has an integer count, chemical-potential shift in eV and refilled DOS. `delta15_refilled` uses the shifted potentials. All differences are Al minus Ga per spin per cell per eV. Reversal flags compare with `delta5`. |
| Cost and size sensitivity | `post_comparison.csv` reports later attempts and seconds by static and variable-cell job for each of 39 advancements. `sensitivity_summary.json` gives hours, the fraction of time as a percentage, and sign changes across four minimum absolute DOS contrasts. The duration categories overlap. |
| Dynamics | `direct_modes.csv`, `mode_checks.json`, `grid_checks.csv` and `Z_projections.json` contain eigenvalues, projections, overlaps, mesh comparisons and the doubled-cell path. |
| Earlier series | `historical_counts.json` summarizes earlier labels and holds. `harmonic_estimates.csv` contains all 24 quadratures. `gamma_sensitivity.csv` gives the Γ fraction and a diagnostic with that point omitted without redistributing its weight. `basal_spacings.csv` gives geometric positions only. |

The directories `figures/` and `structures/` are generated. A CIF labeled by a design ID contains its matched static geometry, including cases with excessive residuals. A CIF is a coordinate record, not an experimental structure determination.
