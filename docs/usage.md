# Usage

## Predefined bulk-rock composition

```python
from magemin import MAGEMin, bulk_rocks

with MAGEMin("ig") as mg:
    result = mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG)
    print(result)
    print(result.ph, result.ph_frac)  # phase names / mol fractions
    print(result.rho, result.vp, result.vs)  # density, seismic velocities
```

`MAGEMin(database)` initializes one thermodynamic-database handle, which can be reused across many
[`compute()`][magemin.core.MAGEMin.compute] calls -- there's no need to re-create it per point. Using
it as a context manager (`with MAGEMin(...) as mg:`) closes the underlying C handle automatically;
without one, call [`mg.close()`][magemin.core.MAGEMin.close] explicitly when you're done.

See [Predefined bulk rocks](api/bulk_rocks.md) for the full list of predefined compositions, and
[`BulkRock`][magemin.bulk_rocks.BulkRock] for what each one holds.

## Custom bulk composition

A plain sequence of values, in the database's own oxide order, works too. Discover that order with
[`oxide_names`][magemin.core.MAGEMin.oxide_names]:

```python
with MAGEMin("ig") as mg:
    print(mg.oxide_names)
    #  ('SiO2', 'Al2O3', 'CaO', 'MgO', 'FeO', 'K2O', 'Na2O', 'TiO2', 'O', 'Cr2O3', 'H2O')

    bulk = [50.0, 15.0, 10.0, 8.0, 9.0, 0.5, 3.0, 1.5, 0.0, 0.0, 2.0]
    result = mg.compute(P=10, T=1100, bulk=bulk, sys_in="wt")
    print(result.ph, result.ph_frac)
```

`sys_in` (`"mol"` or `"wt"`) is required for a plain sequence; it's optional -- and defaults to
`bulk.sys_in` -- when `bulk` is a [`BulkRock`][magemin.bulk_rocks.BulkRock].

## Inspecting a result in detail

[`compute()`][magemin.core.MAGEMin.compute] returns an
[`EquilibriumResult`][magemin.results.EquilibriumResult]. System-level thermodynamic and elastic
properties are plain attributes; per-phase detail lives in three tuples of nested dataclasses:

```python
result = mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG)

for phase in result.solution_phases:  # magemin.results.SolutionPhase
    print(phase.em_names, phase.em_frac)  # endmember names / mol fractions

for phase in result.pure_phases:  # magemin.results.PurePhase
    print(phase.g, phase.rho)

for phase in result.metastable_phases:  # magemin.results.MetastableSolutionPhase
    print(phase.ph_name, phase.g_ppc)
```

`result.ph[i]`'s detail object is `result.solution_phases[result.ph_id[i]]` when
`result.ph_type[i] == 1`, else `result.pure_phases[result.ph_id[i]]` -- the detail tuples are not in
`ph` order. Phase proportions are `result.ph_frac`/`ph_frac_wt`/`ph_frac_vol` (indexed like `ph`);
the per-phase `f` attribute is a formula-normalization factor, not a proportion. All compositions
(`comp`, `comp_wt`, `bulk`, `bulk_m`, ...) are fractions summing to 1, not percentages:

```python
for name, kind, idx, frac in zip(result.ph, result.ph_type, result.ph_id, result.ph_frac_wt):
    phase = result.solution_phases[idx] if kind == 1 else result.pure_phases[idx]
    print(name, frac, dict(zip(result.oxides, phase.comp_wt)))
```

See the [Results API reference](api/results.md) for every attribute on
[`EquilibriumResult`][magemin.results.EquilibriumResult],
[`SolutionPhase`][magemin.results.SolutionPhase],
[`MetastableSolutionPhase`][magemin.results.MetastableSolutionPhase], and
[`PurePhase`][magemin.results.PurePhase].

!!! note "Temperature is reported back in Kelvin"
    `compute()` takes `T` in Celsius, but `EquilibriumResult.t` reports it back in **Kelvin**
    (`t == T_celsius + 273.15`); `EquilibriumResult.p` stays in kbar, matching the input. The
    `str(result)` summary already converts back to Celsius for display.

## Convergence status and repeated phase names

Check [`result.status`][magemin.results.EquilibriumResult] before trusting a result, especially in
sweeps. `0` means converged; `1`-`4` mean the solver stopped at its iteration limit with an
increasingly large residual; `-1` means it failed (mass balance not satisfied, or a non-negative
chemical potential); `5` (MAGEMin 2.1.0 or newer, only with `solver=0` and `optimizer=1` or `2`)
means the bulk composition lies outside the database's composition space -- no mix of its
endmembers can reproduce it. A failed result's phases, fractions and compositions are meaningless --
it can even list the same phase name several times.

The usual cause of `-1` is an infeasible bulk composition. For example, without a buffer the `O`
entry can only be accommodated as Fe2O3, so `O` above roughly half the moles of `FeO` cannot be
balanced:

```python
bulk = list(bulk_rocks.KLB1_IG.values)  # FeO = 5.886 mol
bulk[mg.oxide_names.index("O")] = 3.5  # > 5.886 / 2
result = mg.compute(P=8, T=800, bulk=bulk, sys_in="mol")
print(result.status, result.bulk_res_norm)  # -1, ~0.16
```

In a converged result a repeated name is real: two coexisting compositions of the same solution
model (immiscibility). Solvus naming (see below) renames most of these (`mu`/`pat`, `pl`/`afs`,
...), but not all -- e.g. `mp`'s ordered and disordered ilmenite are both reported as `"ilm"`.
[`PhaseDiagram`][magemin.diagrams.PhaseDiagram] and
[`Pseudosection`][magemin.pseudosection.Pseudosection] treat points with a non-zero `status` as
failed: they never form a field of their own.

## Oxygen buffers and fixed activities

Pass `buffer` and `buffer_value` to `compute()` to fix an oxygen buffer or an oxide activity for that
point. This is re-applied (or explicitly cleared) on **every** `compute()` call, so it never silently
carries over from a previous call on the same `MAGEMin` instance:

```python
# Redox buffer: buffer_value is an additive log-unit offset (e.g. dQFM-style)
result = mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG, buffer="cco", buffer_value=-1.0)
print(result.buffer, result.buffer_n, result.f_o2)

# Fixed activity: buffer_value IS the activity value itself, in (0, 1)
bulk = list(bulk_rocks.KLB1_IG.values)
bulk[mg.oxide_names.index("H2O")] = 5.0  # excess H2O, see below
result = mg.compute(P=8, T=800, bulk=bulk, sys_in="mol", buffer="aH2O", buffer_value=0.5)
print(result.ph, result.a_h2o)  # (..., 'aH2O') 0.5
```

Redox buffers: `O2`, `qfm`, `mw`, `qif`, `nno`, `hm`, `iw`, `cco`. Fixed-activity constraints: `aH2O`,
`aO2`, `aMgO`, `aFeO`, `aAl2O3`, `aTiO2`. Not every name is available for every database -- an
unavailable-but-recognized name raises [`MAGEMinComputeError`][magemin.errors.MAGEMinComputeError].
`O2` is special: it is pure O2 at 1 bar, and its `buffer_value` is ignored.

!!! warning "The bulk needs an excess of the buffered component"
    A buffer is an extra pure phase that exchanges the buffered component with the system -- O for
    redox buffers, H2O for `aH2O`, MgO for `aMgO`, and so on. It only holds while that phase is
    part of the stable assemblage, so the bulk must contain *more* of the component than the
    buffered rock needs (e.g. raise `O` to reach an oxidizing buffer such as `hm` or `nno`, or add
    H2O for `aH2O`). When it holds, the buffer appears in `result.ph` with a near-zero fraction
    (drop it before reporting the assemblage). When it doesn't, the result is simply the
    unbuffered equilibrium, and `compute()` issues a `UserWarning`.

## Fixing chemical potentials

`MAGEMin(database, mu_fix=[...])` fixes the chemical potential of the named oxides directly,
instead of solving for it from the bulk composition. The set of fixed oxides belongs to the
handle; the target values are passed to every `compute()` call as `mu_fix_values`, in the same
order and the same units as [`result.gamma`][magemin.results.EquilibriumResult]:

```python
with MAGEMin("ig") as mg:
    reference = mg.compute(P=10, T=1100, bulk=bulk_rocks.RE46_IG)
    mu_mgo = reference.gamma[mg.oxide_names.index("MgO")]

with MAGEMin("ig", mu_fix=["MgO"]) as mg:
    bulk = list(bulk_rocks.RE46_IG.values)
    bulk[mg.oxide_names.index("MgO")] = 60.0  # generous excess, see below
    result = mg.compute(P=10, T=1100, bulk=bulk, sys_in="mol", mu_fix_values=[mu_mgo - 20.0])
    print(result.gamma[mg.oxide_names.index("MgO")])  # mu_mgo - 20.0
    print(result.ph)  # (..., 'mMgO')
```

Like a buffer, each fixed oxide works through an extra fictive pure phase, `"m<oxide>"` (listed at
the end of `pure_phase_names`). It only holds while that phase is stable, so the bulk must contain
a generous excess of the oxide. When the target holds, `"m<oxide>"` appears in `result.ph` with
zero fraction; its reported composition is that oxide alone and its physical properties are NaN.
When the target can't be reached (too little of the oxide, or a target beyond what any phase
supports at that P-T), the phase is missing, the oxide's chemical potential misses the target, and
`compute()` issues a `UserWarning`. The fictive phases cannot be suppressed, and the final Newton
step is skipped while any chemical potential is fixed. Use
[`multi_point_minimization`][magemin.core.multi_point_minimization]`(..., mu_fix=[...])` with
`Point(..., mu_fix_values=[...])` for many points.

## Suppressing phases

Pass `suppress_phases` to exclude specific solution or pure phases from a point's minimization.
Discover valid names for the current database with
[`solution_phase_names`][magemin.core.MAGEMin.solution_phase_names]/
[`pure_phase_names`][magemin.core.MAGEMin.pure_phase_names]:

```python
print(mg.solution_phase_names)  # e.g. ('spl', 'bi', 'cd', 'cpx', ..., 'liq', ...)

result = mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG, suppress_phases=["spl"])
assert "spl" not in result.ph
```

A few databases hard-code a single default variant for a near-degenerate phase-model pair (e.g.
`mp`'s two ilmenite-group models, `"ilm"` and `"ilmm"`) -- without `suppress_phases`, only the
default variant's pseudocompounds are ever generated at all, so the other one can never appear
regardless of P/T/bulk. Passing any `suppress_phases` (not necessarily naming that pair) makes
`compute()` generate both variants before applying the suppression, so suppressing the default one
correctly lets the other take its place:

```python
result = mg.compute(P=6, T=660, bulk=bulk, sys_in="mol", suppress_phases=["ilm"])
assert "ilmm" in result.ph  # only reachable now that ilm has been suppressed
```

This automatic switch applies to any suppression, so it can move phase boundaries even when the
suppressed phase is not stable anyway: for a metapelite at 6 kbar, suppressing only `liq` moves
garnet-in from about 510 to 554 °C, because `ilm`/`ilmm` and `sp`/`mt` change with it. Whenever
results with and without suppression are compared, fix the variants with `model_variants` (also
accepted by `multi_point_minimization`, `PhaseDiagram` and `Pseudosection`). The switches are
`"mbCpx"` (`mb`: `0` = `dio`, `1` = `aug`), `"mbIlm"` (`mb`: `0` = `ilm`, `1` = `ilmm`), `"mpSp"`
(`mp`: `0` = `sp`, `1` = `mt`) and `"mpIlm"` (`mp`: `0` = `ilm`, `1` = `ilmm`); `2` generates both
variants, and a single int sets all four:

```python
with MAGEMin("mp", model_variants=0) as mg:  # always the default variants
    ...
with MAGEMin("mp", model_variants={"mpIlm": 2}) as mg:  # both ilm models; others automatic
    ...
```

## Driving force of a suppressed phase

[`max_driving_force`][magemin.core.MAGEMin.max_driving_force] minimises one solution phase against
the chemical potentials (`gamma`) of the last `compute()`, from a grid of starting compositions,
and returns its parallel-tangent composition. With the phase suppressed, `-df` is its maximum
driving force -- e.g. the nucleation affinity of garnet in an overstepped rock:

```python
bulk = [70.999, 12.8065, 0.771, 3.978, 6.342, 2.7895, 1.481, 0.758, 0.72933, 0.075, 30.0]

with MAGEMin("mp", model_variants=2) as mg:  # same models with and without suppression
    mg.compute(P=6, T=570, bulk=bulk, sys_in="mol", suppress_phases=["g"])
    nucleus = mg.max_driving_force("g")
    info = mg.solution_phase_info("g")

print(nucleus.driving_force * 1000 / 12)  # ~119 J/mol O (garnet has 12 O)
print(dict(zip(info.endmember_names, nucleus.p)))  # nucleus end-member fractions
```

`df` and `G` are in kJ per mole of the phase formula unit, and `comp` in moles of oxides per
formula unit. With the `gamma` of an equilibrium in which the phase is stable, the minimum is
`df ≈ 0` at its stable composition. The lower-level
[`minimize_solution_phase`][magemin.core.MAGEMin.minimize_solution_phase] runs a single start (check
its `status`), and [`evaluate_solution_phase`][magemin.core.MAGEMin.evaluate_solution_phase] gives
the Gibbs energy at given end-member fractions. All of them use the P, T of the last `compute()` on
the same instance and need a THERMOCALC-type database (not the `sb` family). Phase names are raw
model names, as for `suppress_phases`.

## Solvus disambiguation

Some solution-phase models split into mineralogically distinct end-members across a solvus (e.g.
`fsp` into plagioclase `pl` / alkali feldspar `afs`, `spl` into spinel/chromite/magnetite/ulvospinel).
`name_solvus` defaults to `True`, renaming such phases in the result's `ph` from the raw
solution-model name to the disambiguated mineral name, based on each phase's converged
compositional variables. This works independently of `light`:

```python
result = mg.compute(P=10, T=1100, bulk=bulk, sys_in="wt")
print(result.ph)  # (..., 'pl', ...) instead of (..., 'fsp', ...)
```

Pass `name_solvus=False` to get the raw solution-model names instead -- needed e.g. to match
`solution_phase_names`/`pure_phase_names` for `suppress_phases`, which always expects raw names:

```python
result = mg.compute(P=10, T=1100, bulk=bulk, sys_in="wt", name_solvus=False)
print(result.ph)  # (..., 'fsp', ...) -- raw solution-model name, undisambiguated
```

[`solvus_name`][magemin._solvus.solvus_name]/[`base_phase_name`][magemin._solvus.base_phase_name] are the underlying
functions, usable directly on a `database` string, a phase name, and compositional variables (or a
mineral name for the reverse direction) without a `MAGEMin` instance. `base_phase_name` is useful to
convert a disambiguated name back to its raw solution-model name before passing it to
`suppress_phases`:

```python
from magemin import base_phase_name

raw_name = base_phase_name(result.database, "pl")  # "fsp"
mg.compute(P=10, T=1100, bulk=bulk, sys_in="wt", suppress_phases=[raw_name])
```

## Choosing a solver

`MAGEMin(database, solver=...)` selects which local-minimizer algorithm the underlying C library
uses: `0` (legacy), `1` (PGE + legacy hybrid), or `2` (hybrid PGE/LP -- the library's own default,
and this package's default). `multi_point_minimization` and `PhaseDiagram.pt`/`.px`/`.tx` accept
the same kwarg, threaded through to every worker's handle.

`solver=0` and `solver=2` normally converge to the same equilibrium. Keep the default unless
you're specifically comparing solvers:

```python
with MAGEMin("mp", solver=0) as mg:
    result = mg.compute(P=10, T=790, bulk=bulk, sys_in="mol")
```

`solver` is forced to `0` by the underlying library for `sb`/`gh`-family databases regardless of
what's requested -- those only support the legacy solver upstream. Avoid `solver=3`: it's a
"metastable calculation, no minimization" diagnostic mode, not a normal alternate equilibrium
solver, and can return duplicate phase-name entries in `ph` rather than a single converged answer.

### Solution-phase optimizer and final Newton step

Two more per-handle options, accepted wherever `solver` is:

- `optimizer` picks the local minimizer of the solution phases used by the legacy solver
  (`solver=0`) for the `tc`- and `sb`-family databases: `0` (NLopt, the default), `1` (nullspace
  minimizer with NLopt fallback) or `2` (both, keeping the lower Gibbs energy). With `1`/`2`, oxides
  set exactly to zero are removed from the system, so systems below FMAS can be computed directly:

  ```python
  with MAGEMin("ig", solver=0, optimizer=1) as mg:
      bulk = {"SiO2": 45.0, "Al2O3": 10.0, "CaO": 8.0, "MgO": 35.0}  # CMAS
      result = mg.compute(10, 1200, [bulk.get(ox, 0.0) for ox in mg.oxide_names], "mol")
  ```

- `final_newton_step` (default `True`) polishes the converged assemblage with a Newton step that
  solves its equilibrium conditions to machine precision; the solver result is kept whenever it
  does not converge. Pass `False` to get the raw solver result.

`compute(..., store_kkt=True)` additionally returns that final Newton system -- Jacobian, residual,
chemical potentials and phase amounts at the converged state -- as
[`result.final_newton_system`][magemin.results.FinalNewtonSystem] (`None` if the polish was not
accepted), e.g. for sensitivity analysis.

### Seismic averaging scheme

The system's seismic properties (`vp`, `vs`, `bulk_mod`, `shear_mod`, ...) average the phases'
elastic moduli. `MAGEMin(database, seismic_scheme=..., seismic_weight=...)` selects how:
`"VRH"` (Voigt-Reuss-Hill, the default) or `"HS"` (Hashin-Shtrikman), and where between the soft
and the stiff bound of that scheme the result lies (`0` = Reuss / HS-, `0.5` = the classic average,
the default, `1` = Voigt / HS+). Like `solver`, it is set once per handle and accepted by
`multi_point_minimization`; the equilibrium itself is unaffected:

```python
with MAGEMin("ig", seismic_scheme="HS", seismic_weight=0.0) as mg:  # Hashin-Shtrikman lower bound
    result = mg.compute(P=10, T=900, bulk=bulk_rocks.RE46_IG)
    print(result.vp, result.vs)
```

## Light mode for bulk sweeps

Pass `light=True` to skip building `solution_phases`/`metastable_phases`/`pure_phases` on the
result -- deep-copying each phase's endmember/composition arrays is the expensive part of building a
result, so this is meaningfully faster for large sweeps that only need the phase-summary arrays
(`ph`, `ph_frac`, ...):

```python
result = mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG, light=True)
assert result.solution_phases == ()
print(result.ph, result.ph_frac)  # still populated
```

## sb database family

Alongside the `tc`-family databases (`ig`, `mp`, `mb`, ...), `MAGEMin` also accepts the `sb`
(Stixrude & Lithgow-Bertelloni: `sb11`, `sb21`, `sb24`) family -- the research group is inferred
from the acronym automatically:

```python
with MAGEMin("sb11") as mg:
    result = mg.compute(P=10, T=800, bulk=bulk_rocks.KLB1_SB)
```

## Many points in parallel

[`multi_point_minimization()`][magemin.core.multi_point_minimization] spreads a list of
[`Point`][magemin.core.Point]s across a thread pool, one `MAGEMin` handle per worker thread.
`Point` carries the same `buffer`/`buffer_value`/`suppress_phases`/`light`/`name_solvus` options as
`compute()`:

```python
from magemin import Point, bulk_rocks, multi_point_minimization

points = [
    Point(P=p, T=t, bulk=bulk_rocks.KLB1_IG, light=True)
    for p, t in [(5, 700), (10, 900), (15, 1100), (20, 1300)]
]
results = multi_point_minimization("ig", points, max_workers=4)
# results[i] corresponds to points[i], regardless of completion order
```

## Phase diagrams

[`PhaseDiagram`][magemin.diagrams.PhaseDiagram] builds an adaptively refined PT, PX, or TX
stable-phase-assemblage diagram on top of `multi_point_minimization`: a 2D grid is refined by
subdividing cells whose 4 corners disagree on the stable phase assemblage, so resolution
concentrates near phase boundaries rather than being spent uniformly everywhere.

```python
from magemin import PhaseDiagram, bulk_rocks

diagram = PhaseDiagram.pt(
    "ig",
    P=(2, 20),
    T=(700, 1300),
    bulk=bulk_rocks.KLB1_IG,
    initial_resolution=4,
    refine=3,
)
print(len(diagram.cells), "cells")
```

`refine` (number of quadtree refinement steps beyond `initial_resolution`) defaults to `0` -- a
plain uniform grid with no adaptive refinement at all -- so pass a positive `refine` (as above) to
actually get one.

`PX`/`TX` diagrams vary pressure/temperature against `X`, a bulk-composition interpolation
fraction in `[0, 1]` between two end-member compositions:

```python
diagram = PhaseDiagram.px(
    "ig",
    P=(2, 20),
    T=800,
    bulk_a=bulk_rocks.KLB1_IG,
    bulk_b=bulk_rocks.RE46_IG,
    initial_resolution=4,
    refine=3,
)
```

Unlike `compute()`, `PhaseDiagram` construction defaults to `light=True` (the refiner only ever
reads a point's stable-phase names). It also relies on `name_solvus=True` (`compute()`'s own
default too) -- solvus disambiguation is exactly what lets the refiner tell a real solvus boundary
apart from a shared raw phase name like `"fsp"`.

Rendering requires the optional `matplotlib` extra (`pip install magemin[plot]`). Pressure plots
vertical and temperature horizontal by convention; each field is numbered and colored by its
assemblage's Gibbs-phase-rule variance, with a numbered (color-swatch-free) legend and a variance
colorbar -- every part of that styling is a `plot()` keyword argument. See the [pseudosection
tutorial](tutorial_pseudosection.md) for a full walkthrough of reading one:

```python
diagram.plot()
```

[`PhaseDiagram.show()`][magemin.diagrams.PhaseDiagram.show] is a shortcut for interactive use:
it creates a figure, calls `plot()` with whatever keyword arguments you pass it, and calls
`plt.show()`.

[`PhaseDiagram.plot_grid()`][magemin.diagrams.PhaseDiagram.plot_grid] renders the raw quadtree
mesh instead -- every cell's outline colored by refinement depth, regardless of resolved status
or assemblage. Useful for seeing where adaptive refinement actually concentrated. Pass
`unresolved=True` to additionally hatch cells that never resolved by the diagram's `max_depth`:

```python
diagram.plot_grid()
diagram.plot_grid(unresolved=True)
```

[`PhaseDiagram.show_grid()`][magemin.diagrams.PhaseDiagram.show_grid] is `show()`'s counterpart
for `plot_grid()`.

## Validating a diagram

[`PhaseDiagram.validate()`][magemin.diagrams.PhaseDiagram.validate] checks that every pair of
*nearby* resolved cells with different stable-phase assemblages forms a legitimate field
boundary: a true field boundary is a zero-phase-fraction line, so crossing it must change the
Gibbs-phase-rule variance by exactly one (the assemblages differ by exactly one phase) -- or, for
a polymorph swap, leave the phase count/variance unchanged because the one differing phase on
each side is a polymorph of the other (e.g. `and`/`sill`). "Nearby" means
directly adjacent, or adjacent through exactly one shared unresolved buffer cell -- a real
boundary between two different resolved fields almost always leaves at least one still-unresolved
cell straddling it, so bridging one such cell is what lets this reach the diagram's real
reaction-line network. Pairs sharing the same assemblage, and any gap wider than one unresolved
cell, are skipped rather than checked:

```python
diagram.validate()  # True or False
```

This checks mesh structure only where the mesh actually reached a decision on both sides of a
boundary -- it is not full invariant-point analysis (no angular-ordering check across three or
more meeting fields).
`False` commonly just means the mesh needs deeper refinement to pull nearby reactions apart:
[`PhaseDiagram.refine()`][magemin.diagrams.PhaseDiagram.refine] returns a new, more deeply refined
diagram, reusing every already-computed point -- only the genuinely new, deeper corners get
recomputed:

```python
diagram = diagram.refine()  # one further refinement step
diagram = diagram.refine(refine=3)  # or several more steps at once
```

There is no automatic refine-and-retry loop yet; `validate()` returning `False` is meant to make
one straightforward to add later.

See the [pseudosection tutorial](tutorial_pseudosection.md#6-validating-the-pseudosection) for a
full example next to the diagram it validates.

## Delaunay-mesh pseudosections

[`Pseudosection`][magemin.pseudosection.Pseudosection] is an alternative to `PhaseDiagram`:
instead of a quadtree grid, points are sampled on a
perturbed hexagonal lattice, Delaunay-triangulated, and densified wherever two triangle-adjacent
points disagree in a way that isn't a legitimate boundary. Requires the optional `mesh` extra
(`pip install magemin[mesh]`) to build or refine one -- `.validate()`/`.plot()`/`.show()` don't
need it (the latter two need the `plot` extra instead).

```python
from magemin import Pseudosection, bulk_rocks

mesh = Pseudosection.pt(
    "ig", P=(2, 20), T=(700, 1300), bulk=bulk_rocks.KLB1_IG, initial_resolution=5, refine=3
)
print(mesh.converged, mesh.unresolved_boundaries)
```

`.px`/`.tx` mirror `PhaseDiagram.px`/`.tx`'s two-bulk-endmember interpolation. `refine` here is
the maximum number of densification rounds (not a quadtree depth, unlike `PhaseDiagram`'s own
`refine`), and `refine_all=True` keeps densifying already-clean boundaries too, for uniformly
denser sampling.

`.validate()` checks the same clean-boundary-or-polymorph-swap criterion as
`PhaseDiagram.validate()`, but pairwise over the mesh's Delaunay edges directly -- every point
already has a determinate assemblage (or `None`, on a failed computation), so there's no
"unresolved cell" concept to bridge:

```python
mesh.validate()  # True or False
```

[`Pseudosection.refine()`][magemin.pseudosection.Pseudosection.refine] returns a new, further
densified mesh, reusing every already-computed point (retrying any that previously failed) --
calling it on an already-`converged` mesh is cheap:

```python
mesh = mesh.refine(refine=8)
```

[`Pseudosection.plot()`][magemin.pseudosection.Pseudosection.plot] renders a scatter plot instead
of `PhaseDiagram.plot()`'s filled regions: one field per color/marker-shape combination (colors
cycle through 10 qualitative hues, then marker shape cycles every 10 fields), points with no
assemblage omitted. [`Pseudosection.show()`][magemin.pseudosection.Pseudosection.show] is the same
`plot()` + `plt.show()` shortcut as `PhaseDiagram.show()`.

## Error handling

All exceptions this package raises derive from
[`MAGEMinError`][magemin.errors.MAGEMinError]:

```python
from magemin import MAGEMin, BulkCompositionError, MAGEMinComputeError, bulk_rocks

with MAGEMin("ig") as mg:
    try:
        mg.compute(P=8, T=800, bulk=[1.0, 2.0], sys_in="mol")  # wrong length
    except BulkCompositionError as exc:
        print(exc)

    try:
        mg.compute(P=8, T=800, bulk=bulk_rocks.KLB1_IG, sys_in="bogus")
    except MAGEMinComputeError as exc:
        print(exc)
```

See the [Errors API reference](api/errors.md) for the full exception hierarchy and when each is
raised.
