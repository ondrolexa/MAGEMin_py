# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.2.0] - 2026-12-11

### Added

- `Pseudosection` P-T, P-X and T-X sections with solved boundaries and field polygons:
  `plot()`, `save()` (PDF, SVG, PNG or interactive HTML), `show(interactive=...)`, `field_at()`,
  `fields_with()`, `compute()`, `rebuild()`, `quality` presets and `merge`.
- `Isopleth` overlays on pseudosections: contours or shaded ranges of phase amounts, phase
  compositions and whole-rock properties, via `isopleths=` of `plot()`, `save()`, `show()` and
  `to_plotly()`, or `Pseudosection.contours()`.
- `check_solvus=True` option of pseudosections, which restores coexisting compositions of one
  solution model that MAGEMin misses.
- `Field`, `Boundary`, `Quality`, `Style`, `Contours` and `ContourLine`.

### Changed

- `Pseudosection` is rebuilt: `initial_resolution`, `refine`, `refine_all`, `seed`,
  `lloyd_iterations`, `min_distance`, `light`, `name_solvus` and `refine()` are gone; use
  `quality` and `rebuild()`.
- The `plot` extra now also installs NumPy, SciPy, Shapely and Plotly.
- The documentation is built with MkDocs NG, with tabbed navigation, a usage guide in several
  pages and API members listed alphabetically.

### Removed

- `PhaseDiagram`, `DiagramPoint` and `DiagramCell` (use `Pseudosection`), `MeshPoint`, the
  `mesh` extra and `MAGEMinMeshError`.

## [0.1.4] - 2026-12-04

### Added

- `MAGEMin.max_driving_force`, `minimize_solution_phase`, `evaluate_solution_phase` and
  `solution_phase_info` (with `SolutionPhaseMinimum`, `SolutionPhaseEvaluation`,
  `SolutionPhaseInfo`): Gibbs energy and maximum driving force of a single solution phase, e.g.
  the nucleation affinity of a suppressed phase.
- `model_variants` option of `MAGEMin`, `multi_point_minimization`, `PhaseDiagram` and
  `Pseudosection`: fixes which variant of the `mb`/`mp` ilm/ilmm, sp/mt and dio/aug model pairs is
  used, so suppressing a phase no longer switches them.

### Changed

- Requires MAGEMin 2.1.1 or newer; its `"all"` database adds the `liq_W24d` model.

## [0.1.3] - 2026-11-04

### Added

- `EquilibriumResult.status == 5` documented: bulk outside the composition space (MAGEMin 2.1.0,
  `solver=0` with `optimizer` 1 or 2).
- Solvus naming for the `"all"` database's `cpx_T21` clinopyroxene model.

### Changed

- Tested against MAGEMin 2.1.0, whose `"all"` database adds the `liq_H26`, `bi_H26`, `amp_H26` and
  `fl_H26` models; 2.0.9 remains the minimum.
- Solvus naming follows MAGEMin 2.1.0: the clinopyroxene/pigeonite (`cpx`/`pig`) threshold is
  raised from 0.6 to 0.85.

## [0.1.2] - 2026-10-25

### Added

- `SolutionPhase.v_fu`/`PurePhase.v_fu`: phase volume per formula unit.

### Changed

- Requires MAGEMin 2.0.9 or newer; an older library is rejected on the first `compute()`.
- Solvus naming follows MAGEMin 2.0.9's `oamp_D12` model in the `"all"` database.
- Per MAGEMin 2.0.9, phase `v`, `cp`, `entropy` and `enthalpy` are per mol of the phase's oxides,
  and `beta` is in 1/GPa; densities and volumes use a revised finite-difference step.

## [0.1.1] - 2026-10-13

### Added

- Fixed chemical potentials: `MAGEMin(mu_fix=[...])` + `compute(..., mu_fix_values=[...])`.
- Seismic averaging scheme: `MAGEMin(seismic_scheme="VRH"|"HS", seismic_weight=...)`.
- `compute()` warns when a buffer or fixed chemical potential is not actually reached.
- All functions exported by the MAGEMin 2.0.8 C API are now wrapped.

### Fixed

- `PhaseDiagram` no longer turns failed points (`status != 0`) into fields.
- Docs: phase `f` is a normalization factor, not a proportion; compositions are fractions.
- Docs: status codes, repeated phase names, and the excess-component requirement for buffers.

## [0.1.0] - 2026-10-12

First public release.

### Added

- `MAGEMin`/`Point`/`multi_point_minimization`: `ctypes` wrapper of MAGEMin's C API.
- Oxygen buffers, fixed activities, phase suppression (`suppress_phases`/`use_phases`).
- `solver`, `optimizer` and `final_newton_step` options; `store_kkt` final Newton system.
- Solvus-disambiguated phase names (`name_solvus`), `light` output mode.
- `PhaseDiagram` (adaptive quadtree) and `Pseudosection` (adaptive Delaunay mesh).
- Optional `plot` and `mesh` extras.
- `magemin-install`: prebuilt MAGEMin binaries, or source builds of unreleased versions.
- Requires MAGEMin 2.0.8 or newer.

[Unreleased]: https://github.com/ondrolexa/MAGEMin_py/compare/v0.1.4...HEAD
[0.1.4]: https://github.com/ondrolexa/MAGEMin_py/compare/v0.1.3...v0.1.4
[0.1.3]: https://github.com/ondrolexa/MAGEMin_py/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/ondrolexa/MAGEMin_py/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/ondrolexa/MAGEMin_py/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/ondrolexa/MAGEMin_py/releases/tag/v0.1.0
