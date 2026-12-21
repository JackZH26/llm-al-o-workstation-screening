# Figure guide

The complete figures are vector PDFs with embedded fonts. The structure plates contain depth-buffered raster views computed from the simulated Cartesian coordinates with vector labels and scale bars. All are distributed under CC BY 4.0.

| Graphic | How to read it | Source files |
| --- | --- | --- |
| [Active-layer examples](../figures/families.pdf) | T723 has one isolated B–C sheet and a B–C bilayer. T722 includes a Li–H slab. T674 has a Ni–O bilayer beside an oxyfluoride layer. | `coordinates.json` |
| [Screening records](../figures/screen.pdf) | The 15 earlier positive labels, 89 plans without candidate launches, 66 matched static comparisons and 67 time totals are four different denominators. Orange markers denote the furthest advancement in the latter two panels. | `legacy.csv`, `historical_counts.json`, `decisions.csv` |
| [Substitution](../figures/controls.pdf) | The horizontal coordinate in panel a changes the cation from Ga to Al. In panel b the two axes are the Al-minus-Ga DOS difference at two derivative widths. Shading denotes a change of sign. | `control_DOS.csv` |
| [Electronic weighting](../figures/smearing.pdf) | Panel a shows a maximum over the tested directions. Panel b uses the zone-center point. Panel c follows the contribution of the axial doublet to one stretch while keeping its spectrum fixed. | `candidate_maxima.csv`, `spectra.npz`, `axial_sweep.csv` |
| [Direct phonon tests](../figures/phonons.pdf) | The first panel follows an eigenvector across settings. The remaining panels concern a different structure and distinguish mesh-dependent stress from a projected energy path. | `mode_checks.json`, `grid_checks.csv`, `Z_projections.json` |
| [Earlier examples](../figures/benchmarks.pdf) | Historical LiMg S2, NaMg O3 and BC structures. They are outside the 67-design sample. | `example_cells.json` |
| [Pairing estimates](../figures/temperature.pdf) | Optical Γ and nonzero-q modes enter direct sums. Shading varies the Coulomb pseudopotential between 0.10 and 0.13. The center line uses 0.12. Lines connect recorded widths only. | `harmonic_estimates.csv` |
| [Chronology and residuals](../figures/residuals.pdf) | Heights are nested counts. Five chronological groups contain 12 proposals each. The last contains seven. The second panel varies the force and stress limits conditional on recorded initial advancement. | `group_summary.csv`, `residual_sensitivity.csv` |
| [Energy support and occupations](../figures/sampling.pdf) | Left, number of spectra with no sample within the indicated distance. Right, per-spin Al minus Ga DOS differences at 15 mRy, with orange diamonds for changes of sign between fixed chemical potential and fixed electron count. | `energy_sampling.csv`, `paired_refilling.csv` |

## Rendering choices

The crystal script repeats each cell in real space, clips to a viewing slab and projects orthographically. It transforms the rhombohedral NaMg basis to show the layers. The bars represent 2 Å in the image plane. Distinct panels can have different magnifications. The ball radii and translucent face colors serve only to identify species and coordination. No photographic material or generative image is used.

Distance limits for drawing contacts are 2.20 Å for Al–O, 2.15 Å for Al–F, 2.52 Å for Ni–O and Ni–F, 1.86 Å for B–B and B–C, and 2.11 Å for Li–H. The renderer draws the convex hull around an Al or Ni center when it has four or six noncoplanar displayed neighbors. A cropped surface may show partial coordination. These visual rules are separate from the neighbor-count checks in the analysis.
