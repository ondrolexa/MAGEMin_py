# Computing an equilibrium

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

See [Predefined bulk rocks](../api/bulk_rocks.md) for the full list of predefined compositions, and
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

See the [Results API reference](../api/results.md) for every attribute on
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
[`Pseudosection`][magemin.pseudosection.Pseudosection] treats points with a non-zero `status` as
failed: they never form a field of their own.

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

See the [Errors API reference](../api/errors.md) for the full exception hierarchy and when each is
raised.
