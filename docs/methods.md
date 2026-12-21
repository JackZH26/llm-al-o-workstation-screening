# Methods and limitations

## Units and selection

The primary data contain 67 initial structural proposals from the final staged protocol. T655 through T723 are included except T671 and T675, which continue T670 and T674. T724 is an incomplete continuation of T723. The earlier cases and calibration records have their own denominators. A launch is one proposed structure. Multiple solver invocations can belong to one launch. Related variants and chronological changes prevent treating the sample as independent draws.

Stage A recorded structural, carrier and competing-product screening. Stage B recorded advancement to phonon follow-up after magnetic, substitution and electronic checks. The archive also specifies prospective conditions that were incompletely implemented. We keep the original labels and derive new diagnostics in separate fields. A residual pass requires largest force norm below 0.03 eV Å⁻¹ and largest absolute principal stress below 0.30 GPa in the matched static. Those two numbers do not establish dynamical stability.

The initial screen considered 120 meV per atom as a lower excess criterion and 180 meV per atom with a nominal substrate mismatch below 1.5% as a wider criterion. The archive does not establish an interface energy, a kinetic pathway or successful growth. For 66 designs a static electronic calculation matched the comparison energy to within 10⁻⁸ hartree per cell. T656 produced only a partial record. Its arithmetic can be replayed, but it has no accepted static structure.

## Why Al and O

The design required an initial local oxygen environment around Al. The seed need not retain fixed bonds during relaxation. One hypothesis places mobile carriers on states associated with Al–O bonds. Another treats an aluminate block as a spacer that changes the geometry and filling of a neighboring layer. Al and Ga offer an isovalent test. Replacing one with the other also changes the chemical potential, orbital energies and relaxed geometry. The test cannot isolate a pure pressure effect.

The observed set of 15 elements has 5,005 different six-element subsets. Requiring any fixed pair leaves 715. Eight of those sets occur here. These are combinatorial counts. Conditional random structure generation could use the same restriction. The data lack an equal-time unrestrained baseline.

The T674 proposal relocated F after an F-dominated instability in the T671 study of T670. A second negative mode in T675 was dominated by oxygen. T723 combined ideas from the Na environment in T718 and the three-sheet structure in T722. Its optical signal had strong energy-window dependence. These are examples of related sequential proposals, with no inference about which language model was responsible for an outcome.

## Energies and substitutions

For each target cell, product coefficients are constrained to be nonnegative and to reproduce every element count. The optimum is the minimum total energy of the balanced products. The excess subtracts this optimum from the target energy and divides by the number of atoms. The release supplies the individual stored mixture coefficients and a common final set of 166 eligible entries, including nine gas entries. The code verifies rational balances and solves both final-pool optimizations with SciPy HiGHS. It uses 27.211386245988 eV per hartree.

F denotes the electronic total with smearing. U removes the program's smearing term. These definitions retain the historical conventions. The comparison is conditional on supplied structures, charge states, pseudopotentials, electronic meshes and the set of phases. A static mixture difference cannot determine equilibrium at a synthesis temperature.

The Al/Ga comparison uses the square root of the area spanned by the first two lattice vectors. The fractional change is 100 times the Al-to-Ga ratio of that length minus 100. Paired density-of-states differences are per spin and cell, aligned to each member's own chemical potential. The 35 pairs have matched grids and occupation settings within each pair. Only three meet both residual checks for both members. No uniform set of four crossed calculations at both geometries is included.

## Electronic spectra and optical tests

Energy arrays use eV relative to each calculation's own electronic chemical potential. For the nonmagnetic spectra, reciprocal integration weights add to two. At each point and energy rank the static kernel is the Fermi derivative, `w f(1-f)/δ`, where `δ` is converted from Ry to eV. Holding the original spectra fixed separates changes in weights from a new electronic calculation. The 0.005 and 0.015 Ry reweightings are diagnostic.

The archived response uses wavefunction tracking under opposite displacements. The denominator of its centered difference is twice the Cartesian displacement norm divided by √2. The static numerator η is the sum of the weights times the squared slopes. D is the square root of η divided by the integrated weight, with the division inside the square root. Neither proxy is an electron–phonon coupling constant. The all-band branch used a reference η ratio of at least 1.5 and a D ratio of at least 1.35 with an absolute D floor of 7 eV Å⁻¹. A separate active-channel branch was allowed. The supplied reference meshes test calibration sensitivity.

The release includes the archived tracked responses, selected rank contributions, overlap summaries and displaced spectra. It allows calculation of independent rank-based diagnostics. It cannot recover every discarded wavefunction. In T723 the axial pair gives an additional assignment-invariant test. For each displacement sign measure the gap of ranks 21 and 22. Sum the two gaps and divide by four times the effective step. The RMS contribution uses the weight of the pair on the line with first two reduced coordinates zero, divided by the full weight. This is a finite-step diagnostic. A rank range away from zero on a finite mesh cannot exclude crossings elsewhere.

In contrast, the older Γ statistic measured a change of group variance at one point. Its mesh comparator used a single computed displacement sign. The older 15 positive labels, the 113 preflight plans and the 67 staged decisions are separate samples and must not be added to infer a total unique-material yield.

## Energy coverage and the choice of comparison

Let S contain the energy ranks that reach both sides of zero on the neutral mesh, including equality. Sorting energies by value at each point does not identify connected bands. A rank can span zero without a point near zero. For the 5 mRy derivative, we report the nearest sampled distance, the scale δ = 68.0285 meV and the half-maximum radius 2 arcosh(√2) δ = 119.9170 meV. The two fractional weights include both spins and both sides of zero. These radii illustrate sensitivity to sampling. A zero count inside one radius cannot establish an electronic gap.

For a listed rank n the lower contribution is max(0, ηₙ − 0.00005) in eV Å⁻², reflecting the four-decimal precision. Summing these terms in S gives a lower bound on η_S. Subtract the listed lower contributions outside S from the rounded total plus 0.00005 to obtain an upper bound. This conservative enclosure permits omitted nonnegative contributions. It does not bound errors from branch assignment, mesh resolution or the physical model.

The two scores are C_S = √(η_S / N) and D_S = √(η_S / N_S). The first keeps the whole denominator and measures a contribution in quadrature. The second changes the normalization. The historical all-rank floor has no calibration for D_S. The selection table requires a leader's lower bound to exceed every competing upper bound. R uses the neutral job that generated the displacements. A later refinement cannot qualify an earlier probe. Keeping index 01 tests availability, with no assumption that the first index is an unbiased physical choice.

## Refilling and time attribution

For each of 33 pairs initialized with Fermi–Dirac occupations, the neutral weighted occupation at 5 mRy gives an integer count within 10⁻⁶. At 15 mRy the solver for the chemical-potential shift maintains that count separately in each cell using its frozen eigenvalues. The two cold-smearing pairs are omitted. The highest stored rank remains more than 5 eV above the shifted potential at every representative. A change in electronic occupation in this diagnostic does not update the self-consistent potential. Sign changes in the two summaries refer to different comparisons. The primary comparison varies derivative width at fixed chemical potentials across 35 pairs. The additional test changes the chemical potentials at 15 mRy in the 33-pair subset.

A later attempt must have the same design ID and a start time after the start of the matched static comparison. This counts work carried out after a flag, including useful tests and incomplete attempts. Adding the flagged time to all incomplete time would count some jobs twice. The ledger measures elapsed solver time and supports no estimate of the cost of an alternative search.

## Phonon and pairing calculations

Force constants and masses retain the dynamical-file units of Quantum ESPRESSO. The code symmetrizes the mass-weighted matrix with its Hermitian conjugate. Signed wavenumbers are the sign of the eigenvalue times the square root of its absolute value times 109737.31568 cm⁻¹. Negative values represent imaginary modes. A projection perpendicular to mass-scaled translations is compared with the code's crystal acoustic sum rule for T724.

The T724 projected Z test uses two opposite halves of a doubled cell. The two nonzero displacements follow one direction. Positive increments on that path do not certify any full spectrum or remove the need for further electronic convergence tests.

In the earlier mode sums, the multiplicity of each q star is divided by the full number of q points. At Γ the first three translations are removed. Frequencies after the acoustic sum rule are associated by rank with the original modal coupling contributions. Projecting a matrix can mix eigenvectors, which limits this approximation. The code calculates logarithmic and second frequency moments, both Allen–Dynes correction factors and six values of the Coulomb pseudopotential from 0.10 to 0.15. The six Gaussian widths in these electron–phonon sums differ from the static response kernel. Plane-restricted q grids, broadening and large Γ fractions make the temperatures conditional sensitivity estimates. The older registry intervals used separate modelling assumptions.

## Selected methodological references

- [Quantum ESPRESSO](https://doi.org/10.1088/0953-8984/21/39/395502) and [density-functional perturbation theory](https://doi.org/10.1103/RevModPhys.73.515)
- [DFT verification](https://doi.org/10.1038/s42254-023-00655-3) and [interpretation of imaginary modes](https://doi.org/10.1088/2516-1075/ac78b3)
- [Electron–phonon interactions](https://doi.org/10.1103/RevModPhys.89.015003) and the [Allen–Dynes expression](https://doi.org/10.1103/PhysRevB.12.905)
- [Atomic Simulation Environment](https://doi.org/10.1088/1361-648X/aa680e) and [SciPy](https://doi.org/10.1038/s41592-019-0686-2)
