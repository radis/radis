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

## Which package imports which

Imports at the top of the files, without the tests:

| Package | Imports | Role |
|---|---|---|
| `misc`, `phys` | nothing else in RADIS | helpers, units, constants |
| `db` | `levels`, `misc`, `phys` | molecules, isotopes, molecular constants |
| `api` | `db`, `misc`, `phys`, `tools` | parse and cache the line databases |
| `io` | `api`, `db`, `misc` | `fetch_*` functions |
| `levels` | `api`, `db`, `lbl`, `misc`, `phys` | energies, partition functions |
| `spectrum` | `db`, `misc`, `phys` | the `Spectrum` class |
| `tools` | `api`, `db`, `misc`, `phys`, `spectrum` | slit, fit, line survey |
| `gpu` | `misc` | GPU broadening, loaded only by `eq_spectrum_gpu` |
| `lbl` | all of the above except `gpu` | the calculation |
| `los` | `misc`, `spectrum` | several slabs |

The classes with the most links to the rest of the code, so the riskiest to change: `Spectrum` (by far), `BaseFactory`,
`DatabankLoader`, `DatabaseManager` (`api/dbmanager.py`) and `DataFileManager` (`api/hdf5.py`).

## Import traps

- **`import radis` loads almost nothing.** `radis/__init__.py` loads a submodule when one of its names is first used. A new
  public name goes in both `__all__` and `_EXPORT_TO_MODULE`.
- **`db` and `levels` need each other, and so do `levels` and `lbl`.** So `radis.levels.energies_co2`,
  `radis.levels.vibrating_rotor` and `radis.levels.partfunc_cdsd` raise a circular `ImportError` when they are the first
  thing imported. Import `radis.db` first (`radis.lbl` for `partfunc_cdsd`).
- **Many imports are inside functions on purpose**, to avoid such a cycle or to start faster. Before you move one to the top
  of a file, check that the module can still be imported alone: `python -c "import radis.<package>.<module>"`.
