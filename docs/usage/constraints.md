# Constraining a computation

The examples on this page start from these imports and an `ig` handle:

```python
from magemin import MAGEMin, bulk_rocks

mg = MAGEMin("ig")
```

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
with MAGEMin("mp") as mp:
    result = mp.compute(P=8, T=650, bulk=bulk_rocks.FPWM_PELITE_MP, suppress_phases=["ilm"])
    assert "ilmm" in result.ph  # only reachable now that ilm has been suppressed
```

This automatic switch applies to any suppression, so it can move phase boundaries even when the
suppressed phase is not stable anyway: for a metapelite at 6 kbar, suppressing only `liq` moves
garnet-in from about 510 to 554 °C, because `ilm`/`ilmm` and `sp`/`mt` change with it. Whenever
results with and without suppression are compared, fix the variants with `model_variants` (also
accepted by `multi_point_minimization` and `Pseudosection`). The switches are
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
