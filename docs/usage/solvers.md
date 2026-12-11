# Solvers and performance

The examples on this page start from these imports, a handle and a metapelite composition:

```python
from magemin import MAGEMin, bulk_rocks

mg = MAGEMin("ig")
bulk = bulk_rocks.FPWM_PELITE_MP.values
```

## Choosing a solver

`MAGEMin(database, solver=...)` selects which local-minimizer algorithm the underlying C library
uses: `0` (legacy), `1` (PGE + legacy hybrid), or `2` (hybrid PGE/LP -- the library's own default,
and this package's default). `multi_point_minimization` and `Pseudosection.pt`/`.px`/`.tx` accept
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
