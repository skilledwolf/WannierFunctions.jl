# Wannier90 compatibility

This page is the contract: which binaries and keywords are covered, which conventions are
followed, and every known behavioural difference from the reference implementation.

## Binaries

| Reference | Here | Notes |
|-----------|------|-------|
| `wannier90.x -pp` | `bin/wannier90.jl -pp` | `.nnkp` byte-identical (incl. spinor projections and `higher_order_n` blocks) |
| `wannier90.x` | `bin/wannier90.jl` | `.wout`, `.chk`, `_hr.dat`, `_tb.dat`, band files, cube/xsf/`_r.dat`/`.bxsf`/xyz writers, transport |
| `postw90.x` | `bin/postw90.jl` | all modules; reference-named `.dat` outputs in the reference formats (validated byte-identical per module) |
| `w90chk2chk.x` | `bin/w90chk2chk.jl` | `-export`/`-import`; data-exact (the header date is restamped) |
| — (library mode / C API) | the Julia package itself | a `wannier90` v4-API → Julia-API mapping is the intended equivalent |

## Keyword policy

The `.win` parser is **strict**: unknown keywords are an error with a did-you-mean
suggestion, checked against the keywords documented in the Wannier90 user guide.
Keywords fall into three classes:

- **Supported** — consumed with reference semantics (the large majority: the wannierise,
  disentanglement, plotting, transport and all postw90 module keywords).
- **Ignored** — cosmetic/reporting controls (`num_print_cycles`, `iprint`, `timing_level`, …):
  accepted silently.
- **Recognised but unsupported** — valid wannier90 keywords whose feature is not implemented
  here; these warn once and are ignored, so reference input decks still run.

Keyword semantics that the user guide does not spell out:

- `berry_task`/`gyrotropic_task` match by **substring** (`eval_shc` enables shc; glued
  `-C-dos-D0` works); task lists split on `+`.
- The global interpolation mesh keyword is `kmesh`; module-specific `*_kmesh` override it.
- `kubo_eigval_max` defaults to `dis_froz_max + 2/3` when a frozen window exists, else
  `max(ε) + 2/3`; `gyrotropic_eigval_max` has the same default.
- BoltzWann's TDF energy window is the **disentanglement window** ± 0.2 eV; its DOS range
  defaults to the eigenvalue range ± 0.6667 eV.
- `dis_proj_min/dis_proj_max` (PDWF): `proj_min` is the *pool* threshold (discard below),
  `proj_max` the *freeze* threshold.
- Projection blocks accept both `;` and `,` as orbital separators (`O:s,p` ≡ `O:s;p`).

## Conventions

- **Bohr radius**: CODATA2006 (0.52917720859 Å) — the reference default. With it, validated
  spreads match reference prints to ≤ 5·10⁻¹⁰.
- `use_ws_distance` defaults to **true** (as in postw90) — an ~11% effect on transport
  coefficients in the validation set; disable explicitly to compare with older runs.
- `transl_inv_full` phases and corrections act on the *expanded* minimal-image R-set of
  each pair of Wannier functions.
- Γ-only mode runs the Jacobi rotations of a real gauge and returns
  exactly real gauges; the model-level API can optionally minimise over the full unitary
  group instead (marginally lower Ω, complex gauge).

## Known differences and caveats

Everything on this list is deliberate and documented; nothing else is known to differ.

- **`tran_lcr` (lead–conductor–lead transport) is not implemented** — the one reference
  feature that is out of scope (no shipped oracle; dedicated NEGF codes serve this use case).
  `transport_mode = bulk` is fully supported and validated.
- **Transport from `_htB.dat` files (`tran_read_ht`)** — the development version of
  `wannier90.x` we compared with crashes on such inputs; `read_ht`/`transport_bulk` was validated
  against its full pipeline instead.
- **Layer blocks for transport** — an element between functions exactly half a supercell apart
  (even k-mesh along the chain) is shared by its two images, and the imaginary part of H(R) is
  kept. `wannier90.x` counts the element fully at both images and drops the imaginary part, which
  changes the bands of the chain, so `_htB.dat`, `_qc.dat` and `_dos.dat` can differ.
- **Ryoo SHC with `shc_gamma = 2, 3`** — the results of `postw90.x` 4.0.4 differ. On a tight-binding
  model whose spin Hall conductivity is known exactly, our values converge to the exact ones
  with the ab-initio mesh for all three spin directions; those of `postw90.x` do so for
  `shc_gamma = 1` only (example for `shc_gamma = 3`: exact 14.85, here 14.85, `postw90.x` −15.0).
- **Orbital magnetisation with `transl_inv_full`** — on the same kind of model our value converges
  to the exact one, and that of `postw90.x` 4.0.4 (with `use_ws_distance`) keeps a small constant
  offset (2·10⁻³ μ_B). The default scheme agrees.
- **Spin part of the natural optical activity** (`gyrotropic_task = -NOA-spin`) — `postw90.x` 4.0.4
  prints zero for the components yzz, xyy and zxx, and other components differ. Our tensor agrees
  with the optical response calculated at finite wave vector. The orbital part agrees.
- **Energy and frequency grids** — the step from the input is kept, and the grid ends at the last point
  below the maximum. `postw90.x` stretches the step so that the last point is the maximum. The two are
  the same if the range is a multiple of the step.
- **`spin_decomp`** works for the density of states. The spin-resolved columns of the Kubo and BoltzWann
  files are not written; the driver prints a warning.
- **Stengel–Spaldin functional**: the SS objective surface is a near-flat valley, so the
  *stopping point* depends on the convergence criterion even between two `wannier90.x` runs
  (13.845 vs 13.312 Å² on the reference test with different `conv_tol`). We validate state
  functions (objective and gradient at shared gauges, to 9–10 digits) rather than the
  stopping point, and use the same iteration rules, so the trajectories track.
- **Injection current** does not exist in postw90; it is cross-validated against WannierBerri
  on a shared tight-binding model. Agreement is at the ~10⁻⁴ level, limited by the two codes'
  degenerate-state regularisation conventions.
- **Tetrahedron spin Hall conductivity** is not the number that `postw90.x` gives. On the Pt
  10×10×10 test mesh the Fermi-energy scan differs by 0.6 to 4 % and the frequency scan by
  up to 5 % for ω > 0; the ω = 0 point of the benchmark frequency scan (910) is not reproduced
  (we get 1474). The mesh cell is divided into six tetrahedra around its shortest diagonal,
  which is our own choice, and the result depends on such choices at the level of 1 % on this
  mesh (another corner order of the same tetrahedra: up to 1.3 %; a longer diagonal: 10 to
  25 %). The mesh itself is far from converged: the static value 1474 becomes 1583 on 14³ and 1606
  on 20³ points, and a direct sum over the interpolated bands (effective mesh 48³ to 70³) gives
  1400 to 1716, so 910 is excluded, but a 10³ mesh is 10 to 15 % off. Weights and cuts are checked by direct sampling of the same linear interpolants (see
  `test/postw90_responses.jl`). `kubo_eigval_max` is not applied by the tetrahedron method.
- **Spin Hall conductivity, Qiao method, near degeneracies**: the spin current contains a term
  proportional to 1/(E_m − E_p) whose prefactor does not vanish when two interpolated bands
  meet. Pairs closer than 10⁻⁷ eV are left out of it. Where the bands of a Kramers pair are split
  by about that much (at the k-points of the ab-initio grid, hence on meshes that contain
  them), the result depends on this threshold: the Pt benchmark with higher-order finite
  differences on a 15³ mesh gives 1633.05 at 17.9 eV with 10⁻⁷ eV, as `postw90.x` does, and 628
  with 10⁻⁶ eV. The Ryoo method has no such term.
- **BoltzWann TDF** shows ≤ 10⁻⁴-relative deviations at isolated band-crossing energies
  (degenerate-band velocity conventions); all other BoltzWann outputs are identical to the
  last printed digit.
- **kdotp orders 1–2 are gauge-dependent** (the reference's own test checks only order 0,
  which matches byte-identically); magnitudes agree to ~10⁻⁶ relative.
- `.wout`/stdout text: the CLI writes a faithful `.wout` for the wannierise stage;
  `postw90.jl` prints a compact log rather than replicating the `.wpout` prose (its `.dat`
  files are the validated deliverables).

## Validation

What was validated against which reference, with numbers, is in [Validation](validation.md).

- **Shift current, sign**: like the `-sc_*.dat` files of `postw90.x`, `shift_current` returns the
  published formula evaluated with a positive charge. The photocurrent of electrons is minus this
  tensor. `injection_current` has the sign for electrons. Neither has a spin factor.

## Origin of the code

WannierFunctions.jl is a clean reimplementation from the primary literature. The physics and the
algorithms are written from the papers cited in the code. Input keywords, file formats and the
sampling and stopping rules follow the Wannier90 user guide and output files, so that the two
programs can replace each other.

The history, for the record: in December 2026 we found that parts of the first versions (July 2026,
about 2900 lines) followed the Fortran source of Wannier90. That source is under the LGPL (the GPL
up to version 3.1), which does not fit the MIT licence of this package. We removed all these parts
and wrote them again as a clean-room reimplementation:

- The new code was written from the papers and from specifications of the required behaviour, by
  authors (AI agents) who had access neither to the Fortran source nor to the removed code.
- The specifications were prepared separately, by agents who had read the old code and the Fortran
  source. They state formulas, conventions and file layouts.
- A separate comparison with the Fortran source found no copied function in the result.

The removed versions are still in the git history before commit `201c021`. They are not part of the
package.
