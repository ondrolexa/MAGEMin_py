# Pseudosections

[`Pseudosection`][magemin.pseudosection.Pseudosection] computes a P-T, P-X or T-X section. Every
field boundary is the line where the amount of one phase is zero, solved point by point; the
fields are the polygons these lines enclose. It needs the optional `plot` extra
(`pip install magemin[plot]`).

```python
from magemin import Pseudosection, bulk_rocks

ps = Pseudosection.pt("mp", P=(6, 12), T=(450, 700), bulk=bulk_rocks.FPWM_PELITE_MP)
ps.show()  # numbered fields and a legend, with matplotlib
ps.show(interactive=True)  # a page in your web browser: hover, highlight phases
ps.save("pelite.pdf")  # .pdf, .svg, .png, or .html for the interactive page
```

`.px` and `.tx` take two bulk compositions; `X` runs from the first (0) to the second (1):

```python
from magemin import MAGEMin

with MAGEMin("mp") as mg:
    names = mg.oxide_names
wet = bulk_rocks.FPWM_PELITE_MP.values
dry = [x * 0.2 if name == "H2O" else x for name, x in zip(names, wet)]

tx = Pseudosection.tx("mp", P=6, T=(450, 700), bulk_a=dry, bulk_b=wet, sys_in="mol")
px = Pseudosection.px("mp", P=(4, 10), T=580, bulk_a=dry, bulk_b=wet, sys_in="mol")
```

Temperature is always horizontal and pressure vertical when they are present, so P-X has `X`
horizontal and T-X has `X` vertical.

## Quality and cost

`quality` sets how much work goes into the geometry:

| Preset | For | A pelite P-T section on 28 cores |
| --- | --- | --- |
| `"draft"` | a quick first look; curves are visibly faceted | about 6 s |
| `"normal"` (default) | everyday use | about 30 s |
| `"publication"` | finer geometry | about 65 s |

Pass a [`Quality`][magemin.pseudosection.Quality] to set the numbers yourself.
`ps.rebuild(quality="publication")` builds again and reuses the points already computed.

## Reading a section from code

```python
field = ps.field_at(T=600, P=8)  # the field at a point
field.assemblage  # ('H2O', 'bi', ...)
ps.fields_with("g", "st")  # all fields containing both
result = ps.compute(T=600, P=8)  # the full EquilibriumResult there
```

`ps.fields` and `ps.boundaries` hold the geometry as plain tuples in physical units. The axes of
`ps.plot()` are in physical units too, so you can add to the figure, for instance a P-T path:

```python
figure = ps.plot()
figure.axes[0].plot([480, 560, 640], [7, 9, 10], "k--")
figure.savefig("with_path.png", dpi=300)
```

[`Style`][magemin.pseudosection.Style] changes colours, line widths and font size (`fill=` takes
a function of a field), and `ps.to_plotly()` returns the plotly figure to customize.

## Merging a solution model

Two compositions of one solution model can coexist and are then two phases, e.g. the ilmenite-
and hematite-rich `ilm` of `mp`. `merge=["ilm"]` shows them as one, which can simplify a section
a lot. The result is no longer a strict phase-rule diagram, and the plots say so in a note.

## How far to trust it

`ps.report` holds quality figures and `ps.validate()` summarizes them: it is `True` when every
pair of neighbouring fields differs by one phase (or a polymorph), or the model accounts for the
jump. Look at the picture as well. Known limits:

- Where many curves crowd together a few short boundaries can break the phase rule
  (`report["of_which_unexplained"]`).
- Points where boundaries meet are less accurate than the boundaries themselves.
- A very thin field that no boundary solve runs into can be missed. A finer `quality` helps.
- The smallest fields get no number in static figures; the interactive page lists them all.
- Where two compositions of one solution model coexist (muscovite and paragonite, two feldspars),
  MAGEMin sometimes returns only one of them. The section then has ragged boundaries or small
  false fields. See below.

### Missed coexisting compositions

```python
ps = Pseudosection.pt(
    "mp", P=(6, 12), T=(450, 700), bulk=bulk_rocks.FPWM_PELITE_MP, check_solvus=True
)
ps.report["solvus_corrections"]  # the number of points that were corrected
```

`check_solvus=True` searches the driving force of such a model at every point holding one
composition of it, and counts the other one as stable where it is positive. It is off by default,
as it makes a build slower, in some cases about twice as slow. `ps.rebuild(check_solvus=True)`
adds it to a section you already have. It works with the THERMOCALC databases (not `sb`), and only
corrects the boundaries and fields: `ps.compute()` and isopleths still show what MAGEMin returns
at those points.

[Isopleths](isopleths.md) can be drawn over any section.

See the [pseudosection tutorial](../tutorial_pseudosection.md) for a full walkthrough.
