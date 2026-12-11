# Isopleths

Contours and shaded ranges of phase amounts, phase compositions and whole-rock properties,
drawn over a [pseudosection](pseudosections.md).

An [`Isopleth`][magemin.isopleth.Isopleth] says what to contour and how to draw it. It belongs to
no section, so one list can be drawn on several (here `ps` and `tx` are sections built as in
[Pseudosections](pseudosections.md)):

```python
from magemin import Isopleth

isopleths = [
    Isopleth("g", "mode_vol", n=5),  # about 5 contours at round values
    Isopleth("g", "em:gr", value=0.1),  # one contour; a list gives several
    Isopleth("mu", "apfu:Si", between=(3.1, 3.2)),  # a shaded range
    Isopleth(quantity="rho", n=6),  # a whole-rock property, no phase
]
ps.save("pelite.pdf", isopleths=isopleths)  # also plot(), show() and to_plotly()
tx.show(interactive=True, isopleths=isopleths)  # each can be switched off in the legend
```

The first argument is a mineral name as in the assemblages (`"pl"`), or a solution model
(`"fsp"`, here both feldspars).

| `quantity` | With a phase |
| --- | --- |
| `"mode"` (default), `"mode_wt"`, `"mode_vol"` | amount, as a molar, weight or volume fraction |
| `"em:gr"` | molar fraction of an end-member |
| `"sf:xCaX"` | a site fraction |
| `"var:x"` | a compositional variable of the solution model |
| `"apfu:Si"` | atoms of an element per formula unit |
| `"mg#"` | Mg / (Mg + Fe), in atoms per formula unit |

Without a phase, `quantity` is any numeric attribute of
[`EquilibriumResult`][magemin.results.EquilibriumResult], such as `"rho"`, `"vp"` or
`"frac_m_vol"`. It can also be a function returning a number: of the phase and the result when
there is a phase, of the result otherwise.

```python
def xfe(garnet, result):
    mg, fe = (garnet.comp_apfu[result.elements.index(e)] for e in ("Mg", "Fe"))
    return fe / (mg + fe)


Isopleth("g", xfe, n=4, label="garnet XFe")
```

Amounts are fractions of 1. With `n`, levels are round values inside the range found in the
section, and zero is left out, as it is the field boundary. A phase's isopleths are drawn only in
the fields that hold it, and every field is contoured on its own.

The first isopleth of a section computes the points it needs, which takes a few seconds; further
ones reuse them. [`ps.contours(isopleth)`][magemin.pseudosection.Pseudosection.contours] returns
the [`Contours`][magemin.isopleth.Contours] themselves, as lines and areas in physical units.
Contours are linear between the computed points, so they are least accurate in very thin fields.
