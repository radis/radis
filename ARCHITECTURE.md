# Architecture

The full page is in the documentation: [docs/dev/_architecture.rst](docs/dev/_architecture.rst)
([online](https://radis.readthedocs.io/en/latest/dev/developer.html#architecture)). It has the flow chart, the methods of
each step, where things live, which broadening code runs by default, and how to add a line database.

In short:

```
calc_spectrum                        radis/lbl/calc.py       one SpectrumFactory per molecule, then MergeSlabs
  SpectrumFactory                    radis/lbl/factory.py
    fetch_databank / load_databank   radis/lbl/loader.py     lines, from radis/io (fetch) and radis/api (parse, cache)
    eq_spectrum / non_eq_spectrum    radis/lbl/factory.py
      populations, line strengths    radis/lbl/base.py       partition functions from radis/levels
      line widths and broadening     radis/lbl/broadening.py
  -> Spectrum                        radis/spectrum/spectrum.py   units, slit, plot, compare, save
```
