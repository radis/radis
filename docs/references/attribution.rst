.. _label_attribution:

=======================================
Scientific attribution and citing RADIS
=======================================

RADIS combines published algorithms and databases. Whichever way you build on it, keep the
scientific provenance of the underlying work visible.

Using RADIS directly
--------------------

Compute a spectrum, then call :py:meth:`~radis.spectrum.spectrum.Spectrum.cite` on it::

    s.cite()

This prints the BibTeX entries of the publications and databases that contributed to the
calculation — the line-by-line algorithm, the line database, the partition functions and the
data-retrieval tools. The set of references depends on the algorithms, databases and methods
used for that spectrum. Include the printed references in any scientific publication that
uses the spectrum, and mention the RADIS version, obtained with :py:func:`radis.get_version`.

See also the :ref:`How to cite? <label_cite>` section and the
:ref:`citation example <example_cite>`.

Reusing or adapting a RADIS algorithm
-------------------------------------

If you extract, adapt or reimplement a RADIS algorithm for another software package — even
without redistributing RADIS code — acknowledge RADIS and cite the scientific publications
the algorithm is based on:

- the relevant RADIS publication(s) listed below, and
- the original publication describing the algorithm itself, where applicable (it is
  referenced in the RADIS source code and docstrings).

Attribution here is a scientific matter, not a licensing one: the RADIS licence (LGPLv3)
does not itself require academic citation.

Use of downstream software
--------------------------

If your software reuses a RADIS algorithm (or an algorithm adapted from RADIS), cite your own
downstream software as well as the original scientific publications underlying the reused
algorithms, so that the provenance stays visible end to end.

RADIS scientific publications
-----------------------------

- E. Pannier, C. O. Laux, "RADIS: A nonequilibrium line-by-line radiative code for CO2 and
  HITRAN-like database species", *Journal of Quantitative Spectroscopy and Radiative
  Transfer* 222-223 (2019) 12-25,
  `doi:10.1016/j.jqsrt.2018.09.027 <https://doi.org/10.1016/j.jqsrt.2018.09.027>`__
- D. C. M. van den Bekerom, E. Pannier, "A discrete integral transform for rapid spectral
  synthesis", *Journal of Quantitative Spectroscopy and Radiative Transfer* 261 (2021) 107476,
  `doi:10.1016/j.jqsrt.2020.107476 <https://doi.org/10.1016/j.jqsrt.2020.107476>`__
