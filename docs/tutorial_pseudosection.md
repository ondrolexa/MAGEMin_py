---
hide:
  - navigation
---

# Tutorial: building a metapelite pseudosection

This walks through building a real P-T pseudosection step by step, using the `mp` (metapelite,
White et al. 2014) database, a specific bulk composition, and one solution phase suppressed. By
the end you'll have reproduced the figure at the bottom of this page.

Pseudosections need the optional `plot` extra:

```sh
pip install magemin[plot]
```

## 1. Pick a database and inspect what it offers

```python
from magemin import MAGEMin

with MAGEMin("mp") as mg:
    print(mg.oxide_names)
    print(mg.solution_phase_names)
```

```
('SiO2', 'Al2O3', 'CaO', 'MgO', 'FeO', 'K2O', 'Na2O', 'TiO2', 'O', 'MnO', 'H2O')
('liq', 'fsp', 'bi', 'g', 'ep', 'ma', 'mu', 'opx', 'sa', 'cd', 'st', 'chl', 'ctd', 'sp', 'mt', 'ilm', 'ilmm')
```

`oxide_names` is the order any bulk composition array must follow. `solution_phase_names` shows
the `mp` database actually has **two** ilmenite-group solution models: `ilm` and `ilmm`. This
tutorial suppresses `ilm`, keeping the newer `ilmm` model available -- see step 3 for why that
matters.

## 2. Define the bulk composition

Values below are in mol, in the exact order `oxide_names` reported above:

```python
bulk = [
    61.5428,  # SiO2
    10.7347,  # Al2O3
    1.2660,  # CaO
    3.2294,  # MgO
    5.3527,  # FeO
    2.1983,  # K2O
    1.5273,  # Na2O
    0.6297,  # TiO2
    0.1500,  # O
    0.1001,  # MnO
    13.2691,  # H2O
]
```

A plain list like this works with `compute()`/`Pseudosection` as long as you also pass
`sys_in="mol"` -- there's no need to wrap it in a `BulkRock` (that's just a convenience for
predefined, named compositions; see [Predefined bulk rocks](api/bulk_rocks.md)).

## 3. Suppress the `ilm` solution model

`suppress_phases` excludes named solution/pure phases from the minimization entirely -- useful
when you want to compare a pseudosection with and without a particular phase, or (as here) when a
database offers more than one model for essentially the same mineral group and you want to commit
to one of them (here, the newer `ilmm` model over the older `ilm` model). A quick single-point
check confirms it works and shows what's left stable:

```python
with MAGEMin("mp") as mg:
    result = mg.compute(
        P=8,
        T=650,
        bulk=bulk,
        sys_in="mol",
        suppress_phases=["ilm"],
        name_solvus=True,
    )
    print(result.ph)
```

```
('bi', 'g', 'ilmm', 'st', 'pl', 'mu', 'q', 'H2O')
```

With `ilm` suppressed, `ilmm` (the other ilmenite-group model) takes its place -- some databases
hard-code a single default variant for a near-degenerate phase-model pair like this one, so
`ilmm`'s pseudocompounds are only ever generated once something is being suppressed at all (see
[Suppressing phases](usage/constraints.md#suppressing-phases) for the mechanism). Without any
`suppress_phases`, `ilmm` can never appear regardless of P/T/bulk.

## 4. Build the pseudosection

[`Pseudosection.pt`][magemin.pseudosection.Pseudosection.pt] takes it from here: a pressure range,
a temperature range, and the same bulk, `sys_in` and `suppress_phases` arguments as `compute()`:

```python
from magemin import Pseudosection

ps = Pseudosection.pt(
    "mp",
    P=(5, 12),
    T=(600, 720),
    bulk=bulk,
    sys_in="mol",
    suppress_phases=["ilm"],
)
print(ps)
```

```
P-T pseudosection (mp)
  Temperature (°C)     : 600 - 720
  Pressure (kbar)      : 5 - 12
  Fields               : 33
  Distinct assemblages : 33
  Points computed      : 18584
  Unexplained breaks   : 0
```

This takes about 20 seconds on a 28-core machine, with up to 8 threads. For a first look pass
`quality="draft"`; see [Quality and cost](usage/pseudosections.md#quality-and-cost).

## 5. Plot it

```python
ps.save("mp_pseudosection.png")  # or .pdf, .svg
ps.show()  # the same figure in a window
```

![Metapelite P-T pseudosection](assets/tutorial_mp_pseudosection.png)

Each number is one stable phase assemblage, listed below the section; phases present everywhere
are stated once. Darker fields hold more phases. Fields too small for their number get it beside
them, on a short line.

Reading the diagram: garnet (`g`) and biotite (`bi`) are stable throughout this window. Melt
(`liq`) appears from about 670 °C on the wet solidus. Staurolite (`st`) occurs at lower
temperatures, up to about 678 °C and 9.9 kbar. Kyanite (`ky`) is restricted to the high-
temperature part above about 7.2 kbar, sillimanite (`sill`) to pressures up to about 8.1 kbar.
With `ilm` suppressed, `ilmm` is stable up to about 9.4 kbar.

## 6. Explore it interactively

```python
ps.show(interactive=True)  # opens the page in your web browser
ps.save("mp_pseudosection.html")  # or keep it, to share
```

The page is a single file that needs no server. Hovering a field shows its assemblage, and the
phase buttons beside the plot highlight the fields that contain all selected phases.

## 7. Query it from code

```python
print(ps.field_at(T=650, P=8).assemblage)
print([field.number for field in ps.fields_with("g", "sill")])
result = ps.compute(T=650, P=8)  # the full EquilibriumResult at that point
print(f"{result.rho:.0f} kg/m3")
```

```
('H2O', 'bi', 'g', 'ilmm', 'mu', 'pl', 'q', 'st')
[3, 7, 8, 11, 21, 23]
2700 kg/m3
```

## 8. Overlay isopleths

An [`Isopleth`][magemin.isopleth.Isopleth] is a definition that any section can draw:

```python
from magemin import Isopleth

isopleths = [
    Isopleth("g", "mode_vol", n=5),  # garnet volume fraction
    Isopleth("g", "em:gr", value=[0.04, 0.08], linestyle="--"),  # grossular content
    Isopleth("mu", "apfu:Si", between=(3.1, 3.15)),  # a range of Si in white mica
]
ps.save("mp_isopleths.png", isopleths=isopleths)
```

![Metapelite P-T pseudosection with isopleths](assets/tutorial_mp_isopleths.png)

`n` asks for about that many contours at round values, `value` for the given ones, and `between`
shades a range. See [Isopleths](usage/isopleths.md) for all quantities.

## 9. Check it

[`validate()`][magemin.pseudosection.Pseudosection.validate] is `True` when every pair of
neighbouring fields differs by one phase or a polymorph (or the model itself jumps there):

```python
print(ps.validate())
```

```
True
```

If it is `False`, `ps.report` says why; see
[How far to trust it](usage/pseudosections.md#how-far-to-trust-it).

## 10. A T-X section between two bulk compositions

[`Pseudosection.tx`][magemin.pseudosection.Pseudosection.tx] varies temperature against `X`, a
bulk-composition interpolation fraction between two end-members, at a fixed pressure -- useful
for seeing how the mineralogy of a rock changes along a compositional trend. Two new bulk
compositions, again in mol and `mp`'s oxide order:

```python
bulk_a = [68.5281, 11.9531, 1.4097, 3.5960, 5.9602, 2.4478, 1.7007, 0.7011, 0.0100, 0.1114, 3.5819]
bulk_b = [59.4335, 10.3668, 1.2226, 3.1187, 5.1692, 2.1230, 1.4750, 0.6081, 0.2000, 0.0967, 16.1865]

tx = Pseudosection.tx(
    "mp",
    P=9,
    T=(600, 720),
    bulk_a=bulk_a,
    bulk_b=bulk_b,
    sys_in="mol",
    suppress_phases=["ilm"],
)
tx.show()
```

![Metapelite T-X section at 9 kbar](assets/tutorial_mp_tx.png)

`X=0` is `bulk_a` (silica-rich, water-poor), `X=1` is `bulk_b` (markedly more hydrous). Melt
appears only above about 688 °C, over nearly the whole range of `X` except the water-poorest
compositions. `ilmm` is confined to the water-richer part (`X` above about 0.65) and alkali
feldspar (`afs`) to a sliver at the water-poor end.

## 11. A P-X section between the same two compositions

[`Pseudosection.px`][magemin.pseudosection.Pseudosection.px] varies pressure instead, at a fixed
`T=700` °C:

```python
px = Pseudosection.px(
    "mp",
    P=(5, 12),
    T=700,
    bulk_a=bulk_a,
    bulk_b=bulk_b,
    sys_in="mol",
    suppress_phases=["ilm"],
)
px.show()
```

![Metapelite P-X section at 700 °C](assets/tutorial_mp_px.png)

Melt is present across the entire pressure and composition range at this temperature. Kyanite
and sillimanite split the diagram at about 7.7 kbar. Alkali feldspar stabilizes only on the
water-poorer side, `X` up to about 0.32.
