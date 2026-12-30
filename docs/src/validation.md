# Validation

Every feature in this package is anchored to an oracle. This page explains the methodology
and records the headline results; the exact reference numbers are in the
test files.

## Methodology

**Only gauge-invariant quantities are compared.** Band energies, spread components
(Ω, Ω_I, Ω_OD, Ω_D), Wannier centres, and physical response tensors are well-defined;
individual U(k) or H(R) matrix elements are gauge-dependent and are never used as validation
targets (except where the `:w90` optimiser, with the same iterates as `wannier90.x`, makes the gauge
reproducible, e.g. for byte-identical file comparisons).

Three classes of oracle, in decreasing order of strength:

1. **Shipped reference benchmarks** — the golden outputs of the Wannier90 test suite. Where a
   benchmark pins a *trajectory* (e.g. exactly 10 disentanglement iterations), the trajectory
   is matched iteration by iteration, not just the fixed point.
2. **Self-generated oracles** — for features without shipped tests (converged spreads,
   ballistic transport, `-pp` for new modes), a locally built `wannier90.x`/`postw90.x` is run
   on controlled inputs and its outputs compared byte-for-byte or at file precision.
3. **Cross-package validation** — where Wannier90 has no such feature (injection
   current, real part), the same tight-binding model is evaluated by an independent code (WannierBerri)
   and the results compared, with the agreement level and its limiting factor stated.

The suite has 2385 tests in twelve files (count of 30 December 2026; one more is marked as skipped).
Tests degrade gracefully: cases needing the reference clone or optional tools skip rather
than fail.

## Core pipeline

Spread components reproduce the reference to print precision (≤ 5·10⁻¹⁰), far inside the
test-suite tolerances:

| Case | System | Bands → WF | Disentangle | Final Ω (this / reference) |
|------|--------|-----------|-------------|----------------------------|
| example01 | GaAs | 4 → 4 | no | 4.466880976 / 4.466880976 |
| example05 | diamond | 4 → 4 | no | 2.320904915 / 2.320904915 |
| example03 | silicon | 12 → 8 | frozen window | 14.499574503 / 14.499574503 |
| example04 | copper (metal) | 12 → 7 | frozen window | 4.028040058 / 4.028040058 |

For silicon the Ω_I convergence trace matches the reference **iteration by iteration**.
Against a locally built `wannier90.x`: interpolated bands to ~10⁻⁵ eV (file precision),
`_hr.dat` byte-identical, `.nnkp` byte-identical, `.chk` interchange working in both
directions (its `restart=plot` reproduces its own bands from our checkpoint).

## postw90 physics

Each module is validated against the corresponding test-suite oracle (representative
anchors; all in the suite):

| Module | Anchor |
|--------|--------|
| AHC (adaptive + Fermi scan) | Fe: (0.0334, 0.0572, 1222.1510) S/cm digit-exact; 33/33 scan values ≤ 5·10⁻⁷ |
| Kubo σ(ω) + JDOS | Fe: `kubo_S/A`/`jdos` files byte-identical (E16.8) |
| Orbital magnetisation | Fe: 0.0431 μ_B/cell = benchmark; `transl_inv_full` variant 0.0415 |
| Spin Hall (Qiao/Ryoo/tetrahedron) | Pt, Qiao: benchmark Fermi scan at spot levels to 10⁻⁵; Ryoo: benchmark frequency scan to 10⁻⁵ (ω = 0) and 10⁻⁴; tetrahedron: own values, 0.6–4 % from the benchmark (see [compatibility](wannier90-compat.md)) |
| Shift current | GaAs: five oracles ≤ 2·10⁻⁷ abs (harness tolerance 10⁻⁶) |
| k·p | GaAs: order-0 byte-identical |
| Gyrotropic | Te: five of six oracle files byte-identical |
| DOS / pDOS / spin DOS | copper 5·10⁻⁸; example04 pdos oracle |
| BoltzWann | silicon: σ/S/κ/TDF vs oracle (see caveat in [compatibility](wannier90-compat.md)) |
| kpath / kslice | Fe/Pt: `path.kpt`, `bands.dat` and task files **byte-identical** |
| geninterp | silicon: file rows identical (Fortran G-format emulation) |
| spin moment | Fe: 3.090787 μ_B digit-exact |

The `bin/postw90.jl` driver as a whole was validated by running complete `.win`-driven jobs
and byte-comparing every output file against local `postw90.x` runs across eleven task
families.

## Advanced wannierisation

| Feature | Oracle and result |
|---------|-------------------|
| SLWF+C | Ω_C = 1.634087566 vs oracle 1.634087565; reference gradient vanishes at their optimum |
| Symmetry-adapted WFs | GaAs Ω = 10.136492662 exact; gauge symmetry-adapted to 7·10⁻¹² |
| SAWF + disentanglement | H3S: 10-iteration Ω_I trajectory exact to every printed digit; converged Ω 6.301957278 vs self-generated 6.301957261 |
| PDWF | graphene Ω = 15.803350 (3·10⁻⁷) |
| dis_spheres | LaVO₃ Ω = 7.508128 (2·10⁻¹¹) |
| Γ-only (real-orthogonal) | all four gamma oracles to every printed digit; gauges exactly real |
| Higher-order finite differences | KNbO₃ spread to 9 digits; Fe morb higher-order oracle exact, Pt SHC higher-order benchmark to 10⁻⁵ (depends on the degeneracy threshold, see [compatibility](wannier90-compat.md)); `-pp` byte-identical |
| Stengel–Spaldin | state-function parity to 9–10 digits (see [compatibility](wannier90-compat.md) for why stopping points are not comparable) |
| Guiding centres / precond / select_projections | silicon/GaAs oracles |

## Checks independent of Wannier90

Agreement with another program does not exclude a shared mistake. The files `test/physics_*.jl`
therefore compare with exact results, identities and separately written brute-force sums, on models
built in memory (they also run in CI, without the reference files). Deliberate errors in the source
(sign, factor of two, dropped term) were used to confirm that the checks can fail.

| Area | Checked against |
|------|-----------------|
| Localisation | closed-form spread and Zak-phase centres of the SSH chain; gradients by finite differences; exact subspaces; Γ-only supercell = k-mesh |
| Hall responses | Streda counting on a magnetic supercell (sign and e²/h); spin Hall of a model with conserved s_z; all components by sums over states |
| Orbital magnetisation | field derivative of the grand potential; dM/dμ = −σ_xy/e |
| Optical conductivity | f-sum rule, Kramers–Kronig relations, σ_A(0) = anomalous Hall |
| Gyrotropic, shift and injection currents | sums over states; finite differences of eigenvectors; golden rule for two localised orbitals; quantised circular photogalvanic effect of Weyl points |
| Boltzmann transport, DOS | closed forms of the tight-binding chain; Sommerfeld expansion, Mott formula, Wiedemann–Franz law |
| Natural optical activity, orbital and spin part | Kubo response at finite wave vector (sign, prefactor, all nine components) |
| Operators from `.mmn`, `.spn`, `.uHu`, `.sHu`, `.sIu` files | files of a model whose bands span the full space: spin Hall conductivity (Qiao, Ryoo, all spin directions) and orbital magnetisation converge to the exact values as the square of the mesh spacing |
| Symmetry-adapted functions | inversion, cubic rotation group with p orbitals, and a group with a screw axis, with disentanglement; spreads of the last two equal to `wannier90.x` to 10⁻⁶ Å² |
| k·p, velocities | exact bands and finite differences |
| Tetrahedron weights | quadrature and closed forms |
| Ballistic transport | recursive Green functions; number of open channels |

Some terms vanish in every model with a known answer (the leak term of the Qiao spin Hall formula) or
exist only for a disentangled subspace. For these, `postw90.x` 4.0.4 was run on synthetic input files of
a spin-orbit model (six bands, four Wannier functions), and its numbers are stored in the tests.

## Beyond-parity features

| Feature | Validation |
|---------|-----------|
| Ballistic transport (`tran_bulk`) | self-generated `wannier90.x` oracle on Te: T(E) of the reference blocks; H00/H01 at file precision apart from a corrected double count (see [compatibility](wannier90-compat.md)); T(E) = number of open channels |
| Irreducible-BZ integration | wedge AHC = full-BZ to 8·10⁻⁶; Fe morb to 2·10⁻⁶ with 78/512 k-points; DOS exact; k-reduction eigenvalue multiset exact |
| Injection current | WannierBerri cross-validation on a shared TB model, ~10⁻⁴ agreement (degeneracy-regularisation limited) |
| TB-model input | H(R)/r(R) file round-trip exact; Fe AHC reproduced from `_tb.dat` alone |
| DFTK bridge | live silicon SCF: interpolated bands reproduce SCF eigenvalues to 10⁻¹² eV; SCDM and explicit projections reach the identical minimum. Symmetry-reduced k-points, both channels of a collinear run and (twice) the spinor run give the same spread to 10⁻⁶ Ų. See [below](#dftk-ultrasoft-paw-magnetism-and-spinorbit-coupling) for ultrasoft, PAW, magnetic and spin–orbit cases |

### DFTK: ultrasoft, PAW, magnetism and spin–orbit coupling

Checked on 30 December 2026 with a development version of DFTK. DFTK 0.7.26 has neither ultrasoft, PAW
nor spinors; with it, the symmetry-reduced and collinear silicon cases pass. "Band error" is the largest difference between interpolated bands and bands that
DFTK computes directly at three or four k-points between the mesh points.

| System | Result |
|--------|--------|
| Si, ultrasoft against norm-conserving, 4×4×4 | Ω 6.506 and 6.474 Ų; band error 0.2 eV for both, set by the mesh |
| Diamond, PAW against norm-conserving, 4×4×4 | Ω 2.660 and 2.637 Ų; band errors equal within 0.001 eV |
| GaAs with spin–orbit coupling, 28 valence bands with Ga 3d, norm-conserving | band error 0.27 eV on 4×4×4 and 0.13 eV on 6×6×6 |
| bcc Fe, PAW, 13 functions per spin (3s, 3p, s–d) | reversing the moment swaps the two channels (Ω_I to 10⁻⁴ Ų); on 6×6×6 the bands up to 0.5 eV above the Fermi level agree within 0.02 eV for both spins |

Entangled bands of a magnetic metal have several spread minima. For Fe the band error between mesh
points rises to 0.2 eV in a poorer minimum, so compare a few settings of `scdm_mu` and `scdm_sigma` and
take the lowest Ω. Spinor wavefunctions together with ultrasoft or PAW have not been tested.

