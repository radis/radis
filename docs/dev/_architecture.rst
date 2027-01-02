.. _label_dev_architecture:

The RADIS modules are organized with the following flow chart

.. image:: RADIS_flow_chart.*
    :alt: https://radis.readthedocs.io/en/latest/_images/RADIS_flow_chart.svg
    :scale: 100 %
    :height: 500px

-------------------------------------------------------------------------

The upper part shows the successive calculation steps of the Line-by-Line module.
These steps appear clearly in the source code of the
:py:meth:`~radis.lbl.factory.SpectrumFactory.eq_spectrum` and
:py:meth:`~radis.lbl.factory.SpectrumFactory.non_eq_spectrum` methods of the
:py:class:`~radis.lbl.factory.SpectrumFactory`.
See details at the end of this file.

Methods are written in Factory objects inherited with the following scheme:

:py:class:`~radis.lbl.loader.DatabankLoader` > :py:class:`~radis.lbl.base.BaseFactory` >
:py:class:`~radis.lbl.broadening.BroadenFactory` > :py:class:`~radis.lbl.bands.BandFactory` >
:py:class:`~radis.lbl.factory.SpectrumFactory`


-------------------------------------------------------------------------

The Input Conditions in the left part, and the Computation Parameters on the right part,
are the input parameters of the different RADIS front-ends:

- :py:func:`~radis.lbl.calc.calc_spectrum` for the simple cases.
- :py:class:`~radis.lbl.factory.SpectrumFactory` with :py:meth:`~radis.lbl.factory.SpectrumFactory.eq_spectrum`
  and :py:meth:`~radis.lbl.factory.SpectrumFactory.non_eq_spectrum` for the other cases.
  GPU calculation can be done with :py:meth:`~radis.lbl.factory.SpectrumFactory.eq_spectrum_gpu`


-------------------------------------------------------------------------

The Input databases are either automatically downloaded from [HITRAN-2020]_, or defined
locally in a :ref:`Configuration file <label_lbl_config_file>`

-------------------------------------------------------------------------


The bottom part includes the post-processing modules of RADIS, in particular:

- The various methods associated with the :py:class:`~radis.spectrum.spectrum.Spectrum` class.

- The :ref:`Line-of-Sight module <label_los_index>` module

- The :py:class:`~radis.tools.line_survey.LineSurvey` tool.

- The :py:class:`~radis.tools.database.SpecDatabase` tool.



-------------------------------------------------------------------------

Methods from the Flow Chart: this methods are called successively from the
:py:meth:`radis.lbl.factory.SpectrumFactory.eq_spectrum` and
:py:meth:`radis.lbl.factory.SpectrumFactory.non_eq_spectrum` methods.

- Line Database: methods of :py:class:`~radis.lbl.loader.DatabankLoader` :

    - :py:meth:`radis.lbl.loader.DatabankLoader.load_databank`
    - :py:meth:`radis.lbl.loader.DatabankLoader.init_databank`
    - :py:meth:`radis.lbl.loader.DatabankLoader.fetch_databank`

- Partition functions: methods of :py:class:`~radis.levels.partfunc.RovibParFuncTabulator`
  and :py:class:`~radis.levels.partfunc.RovibParFuncCalculator` :

    - :py:meth:`radis.levels.partfunc.RovibParFuncTabulator.at`
    - :py:meth:`radis.levels.partfunc.RovibParFuncCalculator.at`
    - :py:meth:`radis.levels.partfunc.RovibParFuncCalculator.at_noneq`
    - :py:meth:`radis.levels.partfunc.RovibParFuncCalculator.at_noneq_3Tvib`

- Populations: methods of :py:class:`~radis.lbl.base.BaseFactory` :

    - :py:meth:`radis.lbl.base.BaseFactory.calc_populations_eq`
    - :py:meth:`radis.lbl.base.BaseFactory.calc_populations_noneq`

- Line Intensities: methods of :py:class:`~radis.lbl.base.BaseFactory` :

    - :py:meth:`radis.lbl.base.BaseFactory.calc_linestrength_eq`
    - :py:meth:`radis.lbl.base.BaseFactory._calc_linestrength_noneq`
    - :py:meth:`radis.lbl.base.BaseFactory._calc_emission_integral`

- Line Positions:  methods of :py:class:`~radis.lbl.base.BaseFactory` :

    - :py:meth:`radis.lbl.base.BaseFactory.calc_lineshift`

- Reduced line set: methods of :py:class:`~radis.lbl.base.BaseFactory` :

    - :py:meth:`radis.lbl.base.BaseFactory._cutoff_linestrength`

- Voigt Broadening: methods of :py:class:`~radis.lbl.broadening.BroadenFactory` :

    - :py:func:`radis.lbl.broadening.voigt_lineshape`
    - :py:func:`radis.lbl.broadening._whiting`
    - :py:func:`radis.lbl.broadening._whiting_jit`
    - :py:meth:`radis.lbl.broadening.BroadenFactory._calc_broadening_FWHM`

- Pseudo-continuum: methods of :py:class:`~radis.lbl.broadening.BroadenFactory` :

    - :py:meth:`radis.lbl.broadening.BroadenFactory._find_weak_lines`
    - :py:meth:`radis.lbl.broadening.BroadenFactory._calculate_pseudo_continuum`
    - :py:meth:`radis.lbl.broadening.BroadenFactory._add_pseudo_continuum`

- Spectral densities k, j: methods of :py:class:`~radis.lbl.factory.SpectrumFactory` :

    - :py:meth:`radis.lbl.factory.SpectrumFactory.eq_spectrum`
    - :py:meth:`radis.lbl.factory.SpectrumFactory.non_eq_spectrum`

- RTE (1 slab): methods of :py:class:`~radis.lbl.factory.SpectrumFactory` :

    - :py:meth:`radis.lbl.factory.SpectrumFactory.eq_spectrum`
    - :py:meth:`radis.lbl.factory.SpectrumFactory.non_eq_spectrum`


-------------------------------------------------------------------------

Where things live:

- ``radis/lbl``: the line-by-line calculation (``calc.py``, ``factory.py``, ``loader.py``, ``base.py``, ``broadening.py``)
- ``radis/api``: parsers and cache files of the line databases, one ``*api.py`` per database
- ``radis/io``: the ``fetch_*`` functions, which download once, then load the lines in the requested range
- ``radis/levels``: energy levels and partition functions
- ``radis/spectrum``: the :py:class:`~radis.spectrum.spectrum.Spectrum` class, comparison and rescaling
- ``radis/los``: several slabs along a line of sight (``SerialSlabs``, ``MergeSlabs``)
- ``radis/tools``: slit functions, fitting (``new_fitting.py``, ``fitting.py``), line survey, spectrum database
- ``radis/gpu``: GPU version of the broadening step, with its own shaders. A change in ``broadening.py`` does not reach it
- ``radis/db``: molecular constants shipped with RADIS
- ``radis/default_radis.json``: default configuration, overridden by ``~/radis.json``

-------------------------------------------------------------------------

Which broadening code runs by default:

The defaults are ``optimization="simple"`` and ``broadening_method="voigt_poly"``. At equilibrium the calls are:

- ``_calc_broadening``, then ``_broaden_lines``
- ``_calc_lineshape_LDM``: one line profile per pair of Gaussian and Lorentzian widths, from ``olivero_1977``
  (Voigt width) and ``voigt_lineshape(jit=False)``, which calls ``whiting1968``
- ``_apply_lineshape_LDM``: adds the lines to the grid and convolves them with these profiles

At nonequilibrium, ``_calc_broadening_noneq`` and ``_broaden_lines_noneq`` use the same profiles.
``_calc_lineshape``, ``_voigt_broadening`` and ``_whiting_jit`` run only with ``optimization=None``: a change made
only there has no effect on a default calculation. Some tests compare the two modes, so change both.

-------------------------------------------------------------------------

Add a line database:

GEISA is a good example to copy. To add ``databank="mydb"``:

1. ``radis/api/mydbapi.py``: a parser that returns a DataFrame with the RADIS column names, and a subclass of
   :py:class:`~radis.api.dbmanager.DatabaseManager` that defines ``fetch_urlnames``, ``parse_to_local_file`` and
   ``register``.
2. ``radis/io/mydb.py``: ``fetch_mydb``. Export it in ``radis/io/__init__.py`` (``__all__`` and ``_lazy_imports``) and in
   ``radis/__init__.py`` (``__all__`` and ``_EXPORT_TO_MODULE``).
3. ``radis/lbl/loader.py``, ``fetch_databank``: add the name to the list of sources, set its ``dbformat``, and add the
   branch that calls ``fetch_mydb``. Add a new format to both ``KNOWN_DBFORMAT`` and
   ``drop_auto_columns_for_dbformat``: an ``assert`` at import checks that they match.
4. ``radis/lbl/calc.py``, ``_calc_spectrum_one_molecule``: add the name to the list of databases, and add its ``elif``.
5. ``radis/lbl/base.py``, ``_calc_degeneracies``: add the format, unless the parser supplies every degeneracy column
   required by the supported calculations (for molecular nonequilibrium: ``gju``, ``gjl``, ``gvibu``, ``gvibl``, ``gu``, ``gl``).
6. ``radis/db/references.py``: the DOI to cite. ``radis/tools/line_survey.py``: the format, for the line labels.
7. A small extract of the database in ``radis/test/files`` and a test in ``radis/test/io``.
8. The name in the docstrings of ``calc_spectrum`` and ``fetch_databank``, and in ``docs/lbl/_databases.rst``.

Partition functions come from HAPI (TIPS) by default, so use the HITRAN numbers for molecules and isotopes.
