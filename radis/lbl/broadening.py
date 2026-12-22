# -*- coding: utf-8 -*-
"""

Summary
-------

A class to handle all broadening related functions (and unload factory.py)

BroadenFactory is inherited by SpectrumFactory eventually

Routine Listing
---------------

Most methods are written in inherited class with the following inheritance scheme:

:py:class:`~radis.lbl.loader.DatabankLoader` > :py:class:`~radis.lbl.base.BaseFactory` >
:py:class:`~radis.lbl.broadening.BroadenFactory` > :py:class:`~radis.lbl.bands.BandFactory` >
:py:class:`~radis.lbl.factory.SpectrumFactory`

.. inheritance-diagram:: radis.lbl.factory.SpectrumFactory
   :parts: 1

PUBLIC FUNCTIONS - BROADENING

- :py:func:`radis.lbl.broadening.doppler_broadening_HWHM`
- :py:func:`radis.lbl.broadening.gaussian_lineshape`
- :py:func:`radis.lbl.broadening.pressure_broadening_HWHM`
- :py:func:`radis.lbl.broadening.gamma_vald3`
- :py:func:`radis.lbl.broadening.lorentzian_lineshape`
- :py:func:`radis.lbl.broadening.voigt_broadening_HWHM`
- :py:func:`radis.lbl.broadening.voigt_lineshape`

PRIVATE METHODS - BROADENING
(all computational-heavy functions: calculates all lines broadening,
convolve them, apply them on all calculated range)

- :py:func:`radis.lbl.broadening.whiting`
- :py:func:`radis.lbl.broadening._whiting_jit` : precompiled version
- :py:meth:`radis.lbl.broadening.BroadenFactory._calc_broadening_HWHM`
- :py:meth:`radis.lbl.broadening.BroadenFactory._voigt_broadening`
- :py:meth:`radis.lbl.broadening.BroadenFactory._calc_lineshape`
- :py:meth:`radis.lbl.broadening.BroadenFactory._calc_lineshape_LDM`
- :py:meth:`radis.lbl.broadening.BroadenFactory._apply_lineshape`
- :py:meth:`radis.lbl.broadening.BroadenFactory._apply_lineshape_LDM`
- :py:meth:`radis.lbl.broadening.BroadenFactory._calc_broadening`
- :py:meth:`radis.lbl.broadening.BroadenFactory._calc_broadening_noneq`
- :py:meth:`radis.lbl.broadening.BroadenFactory._find_weak_lines`
- :py:meth:`radis.lbl.broadening.BroadenFactory.calculate_pseudo_continuum`
- :py:meth:`radis.lbl.broadening.BroadenFactory._add_pseudo_continuum`


Notes
-----

Formula in docstrings generated with :py:func:`~pytexit.pytexit.py2tex` ::

    from pytexit import py2tex
    py2tex('...')


"""

from warnings import warn

import numpy as np
from numba import float64, jit
from numpy import arange, exp
from numpy import log as ln
from numpy import pi, sin, sqrt, zeros, zeros_like

import radis
from radis.db.references import doi
from radis.lbl.base import BaseFactory
from radis.misc.arrays import (  # add_at, #cython
    arange_len,
    boolean_array_from_ranges,
    non_zero_ranges_in_array,
    numpy_add_at,
    sparse_add_at,
)

from ..misc.basics import as_1d_numpy, is_float
from ..misc.debug import printdbg
from ..misc.plot import fix_style, set_style
from ..misc.progress_bar import ProgressBar
from ..misc.utils import NotInstalled, not_installed_vaex_args
from ..misc.warning import reset_warnings
from ..phys.constants import Na, c_CGS, eV2wn, k_b_CGS

try:
    import vaex
except ImportError:
    vaex = NotInstalled(*not_installed_vaex_args)


# %% Broadening functions

atomic_broadening_coeff = {"H": 1.0, "He": 0.41336, "H2": 0.85}


_as_1d_numpy = as_1d_numpy  # local alias used throughout this module


def _interp_block(w_target, w_block, y_block):
    """Interpolate one (wavenumber, abscoeff) block onto target points.

    Uses PCHIP (shape-preserving cubic) when the block has 3+ points: much
    more accurate than linear interpolation when the block was calculated on
    a coarse grid, and without the overshoot of a plain cubic spline.
    Falls back to linear interpolation for 1-2 point blocks.
    Returns 0 outside the block range.
    """
    if len(w_block) > 2:
        from scipy.interpolate import PchipInterpolator

        y = PchipInterpolator(w_block, y_block, extrapolate=False)(w_target)
        return np.nan_to_num(y, nan=0.0)
    return np.interp(w_target, w_block, y_block, left=0, right=0)


def doppler_broadening_HWHM(wav, molar_mass, Tgas):
    r"""Computes Gaussian (Doppler) broadening HWHM over all lines with [1]_,
    [2]_

    .. math::

        \\frac{w}{c} \\sqrt{\\frac{2N_a k_b T_{gas} \\ln 2}{M}}

    with ``k`` and ``c`` in CGS

    Parameters
    ----------
    wav: array like (nm / cm-1)
        transition waverange  [length N = number of lines]
    molar_mass: array like (g/mol)
        molar mass for isotope of given transition, in ``g/mol``   [length N]
    Tgas: float (K)
        (translational) gas temperature

    Returns
    -------
    array : (nm / cm-1)    [shape N]
        gaussian HWHM for all lines

    References
    ----------
    .. math::

        f_{G} = \\frac{1}{\\alpha} \\sqrt{\\frac{\\ln 2}{\\pi}} exp\\left(- \\ln 2 \\left(\\frac{w - w_0}{\\alpha}\\right)^2 \\right)

    with α the full-width half maximum (HWHM) calculated in ``cm-1``, ``nm``
    or ``Hz``:

    .. [1] `HITRAN.org <https://hitran.org/docs/definitions-and-units/>`_
           Eqn. (5)  [in cm-1]. ``c`` in CGS, HWHM \\alpha in ``nm``, M in ``g/mol``:

        .. math::

            \\alpha w_G= \\frac{w}{c_{CGS}} \\sqrt{\\frac{2N_a k_b T \\ln 2}{M}}

    .. [2] `Laux et al, 2003, "Optical diagnostics of atmospheric pressure air plasmas" <http://iopscience.iop.org/article/10.1088/0963-0252/12/2/301/meta>`_
           Eqn. (6)  [in nm]. FWHM \\Delta in ``nm``, M in ``g/mol``:

        .. math::

            \\alpha \\lambda_G=3.58\\times 10^{-07}  \\lambda \\sqrt{\\frac{T}{M}}

    .. [3] `Wikipedia <https://en.wikipedia.org/wiki/Doppler_broadening>`_ [in Hz]

        .. math::

            \\alpha f_G=\\frac{1}{2} \\sqrt{\\frac{8 k T \\ln 2}{m c^2}} f_0

    Here we work in ``cm-1`` with the CGS nomenclature (molar mass M in ``g/mol``)

    Notes
    -----
    *equation generated from the Python formula with* :py:func:`~pytexit.pytexit.py2tex`

    See Also
    --------
    :py:func:`~radis.lbl.broadening.gaussian_lineshape`
    """

    # Broadening parameter:
    # ... Doppler broadened half-width:
    # ... Reference: either Wikipedia (in cm-1), or former Sean's code (HITRAN based)
    # ... in CGS, or Laux 2003 (in nm). Both give the same results. Here we
    # ... use the CGS nomenclature (reminder: dg.molar_mass in g/mol)
    hwhm_gauss = (wav / c_CGS) * sqrt(
        (2 * Na * k_b_CGS * Tgas * ln(2)) / molar_mass
    )  # HWHM (cm-1)

    return hwhm_gauss  # HWHM (in wav unit)


def gaussian_lineshape(w_centered, hwhm):
    r"""Computes Doppler (Gaussian) lineshape over all lines with [1]_, [2]_

    .. math::

        \frac{1}{\alpha_g} \sqrt{\frac{\ln 2}{\pi}}
        \operatorname{exp}\left(-\ln 2 {\left(\frac{w_{centered}}{\alpha_g}\right)}^2\right)

    with :math:`\alpha_g` half-width at half maximum (HWHM)

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0, size W = broadening width size)
    hwhm:  array   [shape N = number of lines]
        Half-width at half-maximum (HWHM) of Gaussian
    Tgas: K
        (translational) gas temperature

    Returns
    -------
    array :  [shape N x W]
        line profile

    References
    ----------
    .. [1] `Wikipedia <https://en.wikipedia.org/wiki/Doppler_broadening>`_ (in :math:`cm^{-1}`)

    .. [2] `Laux et al, 2003, "Optical diagnostics of atmospheric pressure air plasmas" <http://iopscience.iop.org/article/10.1088/0963-0252/12/2/301/meta>`_
           (in nm)

    Both give the same results.

    Notes
    -----
    *formula generated from the Python equation with* :py:func:`~pytexit.pytexit.py2tex`

    See Also
    --------
    :py:func:`~radis.lbl.broadening.doppler_broadening_HWHM`,
    :py:func:`~radis.lbl.broadening.lorentzian_lineshape`,
    :py:func:`~radis.lbl.broadening.voigt_lineshape`,
    :py:func:`~radis.lbl.broadening.gaussian_FT`
    """

    # Calculate broadening
    # ------
    lineshape = 1 / hwhm * sqrt(ln(2) / pi) * exp(-ln(2) * (w_centered / hwhm) ** 2)

    return lineshape


def gaussian_FT(w_centered, hwhm):
    r"""Fourier Transform of a Gaussian lineshape.

    .. math::
        \operatorname{exp}\left(\frac{-\left({\left(2\pi w_{centered} hwhm\right)}^2\right)}{4\ln2}\right)

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0)
    hwhm:  array   [shape N = number of lines]
        Half-width at half-maximum (HWHM) of Gaussian

    Returns
    -------
    numpy array or vaex expression.
    Depends upon the type of hwhm parameter, if it of vaex expression type then,returned value is vaex expression

    See Also
    --------
    :py:func:`~radis.lbl.broadening.gaussian_lineshape`
    """

    I = np.exp(-((2 * np.pi * w_centered * hwhm) ** 2) / (4 * np.log(2)))
    return I


def pressure_broadening_HWHM(
    airbrd,
    selbrd,
    Tdpair,
    Tdpsel,
    pressure_atm,
    mole_fraction,
    Tgas,
    Tref,
    diluent,
    diluent_broadening_coeff,
):
    """Calculates collisional broadening HWHM over all lines by scaling
    tabulated HWHM for new pressure and mole fractions conditions [1]_

    Note that collisional broadening is computed with a different coefficient
    for air broadening and self broadening. In the case of non-air mixtures,
    then the results should be used with caution, or better, the air broadening
    coefficient be replaced with the gas broadening coefficient

    Parameters
    ----------
    airbrd: array like    [length N]
        half-width half max coefficient (HWHM ) for collisional broadening with air
    selbrd: array like    [length N]
        half-width half max coefficient (HWHM ) for resonant (self) broadening with air
    Tdpair: array like     [length N]
        temperature dependance coefficient for collisional broadening with air
    Tdpsel: array like, optional    [length N]
        temperature dependance coefficient for resonant (self) broadening.
        If ``None``, use ``Tdpair``.
    pressure_atm: float  [atm]
        pressure in atmosphere (warning, not bar!)
    mole_fraction: float    [0-1]
        mole fraction
    Tgas: float [K]
        (translational) gas temperature
    Tref: float [K]
        reference temperature at which tabulated HWHM pressure
        broadening coefficients were tabulated
    diluent: dictionary
        contains diluent and their mole fraction
    diluent_broadening_coeff: dictionary
        contains all non air diluents broadening coefficients


    Returns
    -------
    pandas Series or Vaex Expression        [shape N]
        Depends on the engine used . Vaex Expression are memory efficient
        Lorentzian half-width at half-maximum (HWHM) for each line profile

    References
    ----------

    For self (resonant) and air broadening :

    .. math::

        \\gamma_{lb}={\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{air}} \\gamma_{air} P \\left(1-x\\right)+{\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{self}} \\gamma_{self} P x

    With :math:`n_{air}, n_{self}` the temperature dependance coefficients
    ``Tdpair, Tdpsel`` ; :math:`\\gamma_{air}, \\gamma_{self}` the air and resonant
    HWHM broadening tabulated at :math:`T_{ref}`, :math:`x` the ``mole_fraction``.

    .. [1] `Rothman 1998 (HITRAN 1996) eq (A.14) <https://www.sciencedirect.com/science/article/pii/S0022407398000788>`_




    For multiple diluents with respective mole fractions ```x_{air}```, ```x_i``` , ```x_j```, etc. :

    .. math::

        \\gamma_{lb}={\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{air}} \\gamma_{air} P x_{air} +{\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{self}} \\gamma_{self} P x + {\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{i}} \\gamma_{i} P x_{i} + {\\left(\\frac{T_{ref}}{T_{gas}}\\right)}^{n_{i}} \\gamma_{j} P x_{j} + ...



    See Also
    --------
    :py:func:`~radis.lbl.broadening.lorentzian_lineshape`
    """

    # Prepare coefficients, vectorize
    # --------

    # Temperature and pressure dependent half width
    # ... Reference: Rothman 1998 (HITRAN 1996) eq (A.12)
    # ... Hypothesis: we consider self broadening, air broadening, and include the effect
    # ... of other collisioners in the 'diluent' dictionary, weighted with mole fractions

    # check if gamma_diluent and n_diluent exists or not and in case they are not present use broadening coefficient of air instead
    gamma_lb = 0
    for diluent_molecule, diluent_mole_fraction in diluent.items():
        diluent_name = diluent_molecule.lower()

        ## Temperature coefficient - n_i ##
        if "n_" + diluent_name in diluent_broadening_coeff:
            n_i = diluent_broadening_coeff["n_" + diluent_name]
        else:
            ## A warning is normally raised already in '_calc_broadening_HWHM' when constructing the dict diluent_broadening_coef
            n_i = Tdpair
        # @dev: if n_air is not defined, then add another default. #TODO

        ## Broadening coefficient - gamma_i ##
        if "gamma_" + diluent_name in diluent_broadening_coeff:
            gamma_i = diluent_broadening_coeff["gamma_" + diluent_name]
        else:
            ## A warning is normally raised already in '_calc_broadening_HWHM' when constructing the dict diluent_broadening_coef
            gamma_i = airbrd
        # @dev: if gamma_air is not defined, then add another default. #TODO

        gamma_lb += (
            (Tref / Tgas) ** n_i * gamma_i * pressure_atm * diluent_mole_fraction
        )
    total_mole_fraction = mole_fraction + sum(diluent.values())
    assert np.isclose(total_mole_fraction, 1)

    # Adding self (resonant) broadening and temperature dependance self coefficient
    # ... if Tdpsel is not in `dg` then Tdpair is used.
    if Tdpsel is None:  # use Tdpair instead
        gamma_lb += ((Tref / Tgas) ** Tdpair) * (
            (selbrd * pressure_atm * mole_fraction)
        )
    else:
        gamma_lb += ((Tref / Tgas) ** Tdpsel) * (selbrd * pressure_atm * mole_fraction)

    return gamma_lb


def gamma_vald3(
    T,
    P,
    nu_lines,
    elower,
    ionE,
    gamRad,
    gamSta,
    gamVdW,
    diluent,
    is_neutral,
    enh_damp=1.0,
):  # , vdW_meth="V"):
    r"""(This function is derived from exojax.spec.atomll.gamma_vald3)

    HWHM of Lorentzian (cm-1) caluculated as gamma/(4*pi*c) [cm-1] for lines
    with the van der Waals gamma in the line list (such as VALD or Kurucz), otherwise
    estimated according to the [Unsöld-1955]_

    Parameters
    ----------
    T: float [K]
        (translational) gas temperature
    P: float  [bar]
        pressure in bar
    nu_lines: array or Vaex expression   (cm-1)        [length N]
        transition wavenumber
    elower: array or Vaex expression   (cm-1)        [length N]
        excitation potential (lower level)
    ionE: array or Vaex expression   (eV)        [length N]
        ionization potential
    gamRad: array or Vaex expression   (s-1)        [length N]
        log of the half-width half maximum coefficient (HWHM) for radiative broadening
    gamSta: array or Vaex expression   (s-1 * cm-3)         [length N]
        log of the half-width half maximum coefficient (HWHM) per electron density for Stark broadening, at 10000 K
    gamVdW: array or Vaex expression   (s-1 * cm-3)        [length N]
        log of the half-width half maximum coefficient (HWHM) per atomic hydrogen density for Van der Waals broadening, at 10000 K
    diluent: dictionary
        contains diluent and their mole fraction
    is_neutral: bool
        True if the radiating species is neutral, False if it's ionised
    enh_damp: float
        empirical "enhancement factor" for classical Unsoeld's damping constant

    Returns
    -------
    gammma_rad, gamma_stark, gamma_vdw: (cm-1) numpy array or Vaex expression (depending on input type) [length N]
        Radiation, Stark, and Van der Waals HWHM

    Notes
    -----
    ``gamVdW`` given in the Kurucz linelists is, as [Kurucz-\&-Avrett-1981]_ state, ":math:`\\frac{\\Gamma_{W}}{N_{H}}` at 10000 K for pure hydrogen"

    ``gamSta`` given in the Kurucz linelists can be recovered with a small error for a large proportion of lines from the values of :math:`C_4` given in the associated .gam files using an equation of the form:

    .. math::

        \\gamma_{4} = 40 {\\left(\\frac{8kT}{\pi m_e}\\right)}^{\\frac{1}{6}} C_4^2 N_e

    See e.g. [Aller-1963]_ p318 and [Gray-2005]_ p244 for the background. See [Rivière-et-al-2002]_ for a treatment distinguishing between neutral and ionised radiators.

    References
    ----------

    .. [Unsöld-1955] `"Physik der Sternatmospharen, MIT besonderer Berucksichtigung der Sonne." <https://ui.adsabs.harvard.edu/abs/1955psmb.book.....U>`_
    .. [Aller-1963] `" Astrophysics The atmospheres of the sun and stars" <https://ui.adsabs.harvard.edu/abs/1963aass.book.....A>`_
    .. [Gray-2005] `"The Observation and Analysis of Stellar Photospheres" <https://ui.adsabs.harvard.edu/abs/2005oasp.book.....G>`_
    .. [Kurucz-\&-Avrett-1981] `"Solar Spectrum Synthesis. I. A Sample Atlas from 224 to 300 nm" <https://ui.adsabs.harvard.edu/abs/1981SAOSR.391.....K>`_
    .. [Barklem-et-al-2000] `"A list of data for the broadening of metallic lines by neutral hydrogen collisions" <https://ui.adsabs.harvard.edu/abs/2000A%2526AS..142..467B>`_
    .. [Rivière-et-al-2002] `"Systematic semi-classical calculations of Stark broadening parameters of NI, OI, NII, OII multiplets for modelling the radiative transfer in atmospheric air mixture plasmas" <https://ui.adsabs.harvard.edu/abs/2002JQSRT..73...91R>`_

    See Also
    --------

    :py:func:`~radis.lbl.broadening.doppler_broadening_HWHM`,
    """
    # based on: https://github.com/HajimeKawahara/exojax/blob/78466cef0170ee1a2768b6a6f7b7c911d715c1bd/src/exojax/spec/atomll.py#L40
    try:  # using this syntax to account for the case where vaex isn't installed
        assert isinstance(gamRad, vaex.expression.Expression)
    except Exception:
        gamRad = np.where(gamRad == 0.0, -99, gamRad)
    else:
        gamRad = (gamRad == 0.0).where(-99, gamRad)
    try:
        assert isinstance(gamRad, vaex.expression.Expression)
    except Exception:
        gamRad = np.where(gamRad == 0.0, -99, gamRad)
    else:
        gamRad = (gamRad == 0.0).where(-99, gamRad)
    chi_lam = nu_lines / eV2wn  # [cm-1] -> [eV]
    chi = elower / eV2wn  # [cm-1] -> [eV]

    C6 = 0.3e-30 * ((1 / (ionE - chi - chi_lam) ** 2) - (1 / (ionE - chi) ** 2))
    C6 = np.abs(C6)

    weighted_coeff = {}
    # assuming diluent is dictionary
    for key in diluent:
        if key != "e-" and key in atomic_broadening_coeff:
            weighted_coeff[key] = diluent[key] * atomic_broadening_coeff[key]
    gamma6 = 0
    for key in weighted_coeff:
        gamma6 += 1e20 * C6**0.4 * P * 1e6 * weighted_coeff[key] / T**0.7
    gamma6 *= enh_damp
    gamma_case1 = gamma6 / (4 * np.pi * c_CGS)
    # gamma_case1 = np.nan_to_num(gamma_case1) #revisit if NaN or NA ever does appear
    try:
        if gamma_case1.countna():
            raise Exception(
                "NA values were encountered in the estimated van der Waals gamma"
            )
    except Exception:
        if np.isnan(gamma_case1).any():
            raise Exception(
                "NaN values were encountered in the estimated van der Waals gamma"
            )

    Texp = 0.38  # Barklem+2000
    gamma6 = 0
    for key in weighted_coeff:
        gamma6 += (
            10**gamVdW
            * (T / 10000.0) ** Texp
            * P
            * 1e6
            * weighted_coeff[key]
            / (k_b_CGS * T)
        )
    gamma_case2 = gamma6 / (4 * np.pi * c_CGS)

    try:
        assert isinstance(gamVdW, vaex.expression.Expression)
    except Exception:
        gamma_vdw = np.where(gamVdW >= 0.0, gamma_case1, gamma_case2)
    else:
        gamma_vdw = (gamVdW >= 0.0).where(gamma_case1, gamma_case2)

    if "e-" in diluent:
        gamma_stark = (
            (10**gamSta) * P * 1e6 * diluent["e-"] / (k_b_CGS * T) / (4 * np.pi * c_CGS)
        )  # see e.g. Gray p244 for temperature scaling
        if is_neutral:
            gamma_stark *= (T / 10000) ** (1.0 / 6.0)  # see e.g. Gray 2005 p244
        else:
            gamma_stark *= (T / 10000) ** (
                -1.0 / 2.0
            )  # see e.g. Rivière et al 2002 §2.2, v ∝ T^1/2
    else:
        gamma_stark = 0

    gammma_rad = 10**gamRad / (4 * np.pi * c_CGS)

    return gammma_rad, gamma_stark, gamma_vdw


def lorentzian_lineshape(w_centered, gamma_lb):
    r"""Computes collisional broadening over all lines [1]_

    .. math::

        \frac{1}{\pi} \frac{\gamma_{lb}}{\gamma_{lb}^2+w_{centered}^2}

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0)
    gamma_lb: array   (cm-1)        [length N]
        half-width half maximum coefficient (HWHM) for pressure broadening
        calculation

    Returns
    -------
    array :  [shape N x W]
        line profile

    References
    ----------
    .. [1] `Rothman 1998 (HITRAN 1996) eq (A.14) <https://www.sciencedirect.com/science/article/pii/S0022407398000788>`_

    Notes
    -----
    *formula generated from the Python equation with* :py:func:`~pytexit.pytexit.py2tex`

    See Also
    --------
    :py:func:`~radis.lbl.broadening.pressure_broadening_HWHM`,
    :py:func:`~radis.lbl.broadening.gaussian_lineshape`,
    :py:func:`~radis.lbl.broadening.voigt_lineshape`,
    :py:func:`~radis.lbl.broadening.lorentzian_FT`
    """

    # Calculate broadening
    # -------
    lineshape = 1 / pi * gamma_lb / ((gamma_lb**2) + (w_centered**2))

    return lineshape


def lorentzian_FT(w_centered, gamma_lb):
    r"""Fourier Transform of a Lorentzian lineshape.

    .. math::
        \operatorname{exp}\left(-2\pi w_{centered} \gamma_{lb}\right)

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0)
    gamma_lb: array   (cm-1)        [length N]
        half-width half maximum coefficient (HWHM) for pressure broadening
        calculation

    Returns
    -------
    array

    See Also
    --------
    :py:func:`~radis.lbl.broadening.lorentzian_lineshape`
    """

    I = np.exp(-2 * np.pi * w_centered * gamma_lb)
    return I


def voigt_broadening_HWHM(
    airbrd,
    selbrd,
    Tdpair,
    Tdpsel,
    wav,
    molar_mass,
    pressure_atm,
    mole_fraction,
    Tgas,
    Tref,
    diluent,
    diluent_broadening_coeff,
):
    """Calculate Voigt profile half-width at half-maximum (HWHM) from the
    Gaussian and Collisional broadening with the empirical formula of [Olivero-1977]_

    Gaussian broadening is calculated with [2]_, Collisional broadening with [3]_

    Exact for a pure Gaussian and pure Lorentzian

    Parameters
    ----------
    Line parameters   [length N] :

    airbrd: np.array  [length N]  (cm-1/atm)
        air broadening half-width half maximum (HWHM)
    selbrd:   np.array  [length N]  (cm-1/atm)
        self broadening half-width half maximum (HWHM)
    Tdpair:   np.array  [length N]
        temperature dependance of collisional broadening
        by air
    Tdpsel:   np.array  [length N]
        temperature dependance of collisional self-broadening
    wav:   np.array  [length N]    (cm-1)
        transition wavenumber
    molar_mass:   np.array  [length N]   (g/mol)
        molar mass for isotope of given transition

    Environment parameters:

    pressure_atm: float  [atm]
        pressure
    mole_fraction: float [0-1]
        mole fraction
    Tgas: K
        (translational) gas temperature
    Tref: K
        reference temperature at which tabulated HWHM pressure
        broadening coefficients were tabulated

    Returns
    -------
    gamma_voigt, gamma_lb, gamma_db: numpy array
        Voigt, Lorentz, and Gaussian HWHM

    References
    ----------

    Notes: [Olivero-1977]_ uses FWHM.

    .. [Olivero-1977] `Olivero 1977 "Empirical fits to the Voigt line width: A brief review" <https://www.sciencedirect.com/science/article/pii/0022407377901613>`_
           Also found in NEQAIR96 Manual.

    .. [2] `Wikipedia <https://en.wikipedia.org/wiki/Doppler_broadening>`_ (in cm-1)

    .. [3] Eq. (A.12) in [Rothman-1998]_

    See Also
    --------

    :py:func:`~radis.lbl.broadening.olivero_1977`,
    :py:func:`~radis.lbl.broadening.pressure_broadening_HWHM`,
    :py:func:`~radis.lbl.broadening.doppler_broadening_HWHM`,
    :py:func:`~radis.lbl.broadening.voigt_lineshape`
    """

    # Collisional broadening HWHM
    gamma_lb = pressure_broadening_HWHM(
        airbrd,
        selbrd,
        Tdpair,
        Tdpsel,
        pressure_atm,
        mole_fraction,
        Tgas,
        Tref,
        diluent,
        diluent_broadening_coeff,
    )

    # Doppler Broadening HWHM:
    gamma_db = doppler_broadening_HWHM(wav, molar_mass, Tgas)

    # Calculate broadening
    # -------
    # ... Reference Olivero 1977, also in NEQAIR 96 manual Eqn. (D2)
    # ... note that formula is given in wavelength (nm) [doesnt change anything]
    # ... and uses full width half maximum (FWHM)
    wg = 2 * gamma_db  # HWHM > FWHM
    wl = 2 * gamma_lb  # HWHM > FWHM

    return olivero_1977(wg, wl) / 2, gamma_lb, gamma_db  # FWHM > HWHM


def olivero_1977(wg, wl):
    r"""Calculate approximate Voigt FWHM with [Olivero-1977]_.

    also in NEQAIR 96 manual Eqn. (D2) Note that formula is given in wavelength (nm) [doesnt
    change anything] and uses full width half maximum (FWHM) of Gaussian and
    Lorentzian profiles.

    For use with the Whiting formula of :py:func:`~radis.lbl.broadening.voigt_lineshape`.

    Parameters
    ----------
    wg: numpy array
        Gaussian profile FWHM
    wl: numpy array
        Lorentzian profile FWHM

    Returns
    -------
    gamma_voigt: numpy array
        Voigt FWHM

    References
    ----------
    [Olivero-1977]_ uses FWHM.

    .. math::
        s_d=\frac{w_l-w_g}{w_l+w_g}

        w_v=\left(1-0.18121\left(1-{s_d}^2\right)-\left(0.023665\operatorname{exp}\left(0.6s_d\right)+0.00418\operatorname{exp}\left(-1.9s_d\right)\right) sin\left(\pi s_d\right)\right) \left(w_l+w_g\right)

    See Also
    --------

    :py:func:`~radis.lbl.broadening.voigt_broadening_HWHM`,
    :py:func:`~radis.lbl.broadening.voigt_lineshape`
    """
    #    wv = wl/2 + sqrt((1/4*wl**2+wg**2))
    sd = (wl - wg) / (wl + wg)
    wv = (
        1
        - 0.18121 * (1 - sd**2)
        - (0.023665 * exp(0.6 * sd) + 0.00418 * exp(-1.9 * sd)) * sin(pi * sd)
    ) * (wl + wg)
    return wv


def voigt_lineshape(
    w_centered, hwhm_lorentz, hwhm_voigt, jit=True, exact_normalize=True
):
    """Calculates Voigt lineshape using the approximation of the Voigt profile
    of [NEQAIR-1996]_, [Whiting-1968]_ that maintains a good accuracy in the far wings.
    Exact for a pure Gaussian and pure Lorentzian.

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0)
    hwhm_lorentz: array   (cm-1)        [length N]
        half-width half maximum coefficient (HWHM) for Lorentzian broadening
    hwhm_voigt: array   (cm-1)        [length N]
        half-width half maximum coefficient (HWHM) for Voigt broadening,
        calculated by :py:func:`~radis.lbl.broadening.voigt_broadening_HWHM`

    Other Parameters
    ----------------
    jit: boolean
        if ``True``, use just in time compiler. Usually faster when > 10k lines.
        Default ``True``.
    exact_normalize: boolean
        if ``True``, normalize the lineshape to 1. This ensures energy conservation
        even if the grid resolution is not good enough. Else, use an analytical
        expression to normalize. Default ``True``.

    Returns
    -------
    lineshape: pandas Series        [shape N x W]
        line profile

    References
    ----------
    .. [NEQAIR-1996] `NEQAIR 1996 User Manual, Appendix D <https://ntrs.nasa.gov/search.jsp?R=19970004690>`_

    See Also
    --------
    :py:func:`~radis.lbl.broadening.voigt_broadening_HWHM`
    :py:func:`~radis.lbl.broadening.whiting1968`
    """

    from scipy.integrate import trapezoid

    # Note: Whiting and Olivero use FWHM. Here we keep HWHM in all public function
    # arguments for consistency.
    wl = 2 * hwhm_lorentz  # HWHM > FWHM
    wv = 2 * hwhm_voigt  # HWHM > FWHM

    if jit:
        lineshape = _whiting_jit(w_centered, wl, wv)
    else:
        lineshape = whiting1968(w_centered, wl, wv)

    # Normalization
    if exact_normalize:
        integral = trapezoid(lineshape, w_centered, axis=0)
    else:
        integral = wv * (1.065 + 0.447 * (wl / wv) + 0.058 * (wl / wv) ** 2)
    # ... approximation used by Whiting, equation (7)
    # ... performance: ~ 6µs vs ~84µs for trapezoid(lineshape, w_centered) ):
    # ... But not used because:
    # ... - it may yield wrong results when the broadening range is not refined enough
    # ... - it is defined for wavelengths only. Here we may have wavenumbers as well

    # Normalize
    lineshape /= integral

    # assert not anynan(lineshape).any()

    return lineshape


def voigt_FT(w_lineshape_ft, hwhmG, hwhmL):
    """Fourier Transform of a Voigt lineshape

    Parameters
    ----------
    w_centered: 2D array       [one per line: shape W x N]
        waverange (nm / cm-1) (centered on 0)
    hwhmG:  array   [shape N = number of lines]
        Half-width at half-maximum (HWHM) of Gaussian
    hwhmL: array   (cm-1)        [length N]
        Half-width at half-maximum (HWHM) of Lorentzian

    See Also
    --------

    :py:func:`~radis.lbl.broadening.gaussian_FT`
    :py:func:`~radis.lbl.broadening.lorentzian_FT`
    """

    IG_FT = gaussian_FT(w_lineshape_ft, hwhmG)
    IL_FT = lorentzian_FT(w_lineshape_ft, hwhmL)
    return IG_FT * IL_FT


# Pseudo-voigts approximations:


def whiting1968(w_centered, wl, wv):
    r"""A pseudo-voigt analytical approximation.

    .. math::
        \Phi(w)=\left(1-\frac{w_l}{w_v}\right) \operatorname{exp}\left(-2.772{\left(\frac{w}{w_v}\right)}^{2.25}\right)+\frac{1\frac{w_l}{w_v}}{1+4{\left(\frac{w}{w_v}\right)}^{2.25}}+0.016\left(1-\frac{w_l}{w_v}\right) \frac{w_l}{w_v} \left(\operatorname{exp}\left(-0.4w_{wv,225}\right)-\frac{10}{10+{\left(\frac{w}{w_v}\right)}^{2.25}}\right)

    Parameters
    ----------
    w_centered: 2D array
        broadening spectral range for all lines
    wl: array
        Lorentzian FWHM
    wv: array
        Voigt FWHM

    References
    ----------
    .. [Whiting-1968] `Whiting 1968 "An empirical approximation to the Voigt profile", JQSRT <https://www.sciencedirect.com/science/article/pii/0022407368900812>`_

    Used in the expression of [Olivero-1977]_

    Notes
    -----
    Performances:

    using @jit yield a performance increase from 8.9s down to 5.1s
    on a 50k lines, 250k wavegrid case (performances.py)

    See Also
    --------
    :py:func:`~radis.lbl.broadening.olivero_1977`

    """
    # Calculate some temporary arrays
    # ... fasten up the calculation by 25% (ex: test on 20 cm-1, ~6000 lines:
    # ... 20.5.s > 16.5s) on the total eq_spectrum calculation
    # ... w_wv is typically a (10.001, 1997) array
    w_wv = w_centered / wv  # w_centered can be ~500 Mb
    w_wv_2 = w_wv**2
    wl_wv = wl / wv
    w_wv_225 = np.abs(w_wv) ** 2.25

    # Calculate!  (>>> this is the performance bottleneck <<< : ~ 2/3 of the time spent
    #              on lineshape equation below + temp array calculation above
    #              In particular exp(...) and ()**2.25 are very expensive <<< )
    # ... Voigt 1st order approximation
    lineshape = (
        (1 - wl_wv) * exp(-2.772 * w_wv_2)
        + wl_wv * 1 / (1 + 4 * w_wv_2)
        # ... 2nd order correction
        + 0.016 * (1 - wl_wv) * wl_wv * (exp(-0.4 * w_wv_225) - 10 / (10 + w_wv_225))
    )
    return lineshape


@jit(
    float64[:, :](float64[:, :], float64[:, :], float64[:, :]),
    nopython=True,
    cache=True,
)
def _whiting_jit(w_centered, wl, wv):
    """
    Parameters
    ----------
    wl: array
        Lorentzian FWHM
    wv: array
        Voigt FWHM
    w_centered: 2D array
        broadening spectral range for all lines

    Notes
    -----
    Performances:

    using @jit yield a performance increase from 8.9s down to 5.1s
    on a 50k lines, 250k wavegrid case (performances.py)
    """
    # Calculate some temporary arrays
    # ... fasten up the calculation by 25% (ex: test on 20 cm-1, ~6000 lines:
    # ... 20.5.s > 16.5s) on the total eq_spectrum calculation
    # ... w_wv is typically a (10.001, 1997) array

    w_wv = w_centered / wv  # w_centered can be ~500 Mb
    w_wv_2 = w_wv**2
    wl_wv = wl / wv
    w_wv_225 = np.abs(w_wv) ** 2.25

    # Calculate!  (>>> this is the performance bottleneck <<< : ~ 2/3 of the time spent
    #              on lineshape equation below + temp array calculation above
    #              In particular exp(...) and ()**2.25 are very expensive <<< )
    # ... Voigt 1st order approximation

    lineshape = (
        (1 - wl_wv) * exp(-2.772 * w_wv_2)
        + wl_wv * 1 / (1 + 4 * w_wv_2)
        # ... 2nd order correction
        + 0.016 * (1 - wl_wv) * wl_wv * (exp(-0.4 * w_wv_225) - 10 / (10 + w_wv_225))
    )
    return lineshape


# %% Tools


class BroadenFactory(BaseFactory):
    """A class that holds all broadening methods.

    Eventually inherited by :class:`~radis.lbl.factory.SpectrumFactory`

    .. inheritance-diagram:: radis.lbl.factory.SpectrumFactory
       :parts: 1

    See Also
    --------
    :class:`~radis.lbl.factory.SpectrumFactory`
    """

    __slots__ = BaseFactory.__slots__

    def __init__(self):

        super(BroadenFactory, self).__init__()

        # Name variables (initialized later in SpectrumFactory)
        self.wbroad_centered = None

        self.wavenumber = None
        self.wavenumber_calc = None
        self.woutrange = (None, None)

        self.params.broadening_method = ""
        """ See :py:meth:`~radis.lbl.factory.SpectrumFactory`
        """

        # # Try to use Cython ?
        # self.use_cython = radis.config[
        #     "USE_CYTHON"
        # ]  # default value (read from config file)
        # # ... Note: whether Cython will be used eventually depends whether it was installed,
        # # ... else it default to the non-cython version. What was used eventually
        # # ... is stored in self.params.use_cython

        # Predict broadening times (helps trigger warnings for optimization)
        self._broadening_time_ruleofthumb = 1e-7  # s / lines / point
        # Ex: broadening width of 10 cm-1  with resolution 0.01 cm-1:  1000 points
        # Ex: 250k lines: 1e-7 (s/lines/point) * 250k (lines) * 1000 (points) = 25s

    # %% ======================================================================
    # PRIVATE METHODS - BROADENING
    # (all computational-heavy functions: calculates all lines broadening,
    # convolve them, apply them on all calculated range)
    # ---------------------------------
    # _collisional_lineshape
    # _gaussian_lineshape
    # _calc_lineshape
    # plot_broadening  (public, debugging function)
    # _apply_lineshape
    # _broaden_lines
    # _broaden_lines_noneq
    # _calc_broadening
    # _calc_broadening_noneq
    #
    # XXX =====================================================================

    # %% Factory Broadenings methods:
    # Only collisional & gaussian at the moment, but it is fairly easy to add
    # new ones if needed (e.g: Stark...)

    # %% Functions to calculate broadening HWHM

    def _calc_broadening_HWHM(self):
        """Calculate broadening HWHM and store in line dataframe (df1).

        Parameters
        ----------
        df: pandas Dataframe
            lines dataframe

        Returns
        -------
        None:
            Dataframe self.df1 is updated

        Notes
        -----
        Called in :py:meth:`radis.lbl.factory.eq_spectrum`, :py:meth:`radis.lbl.factory.non_eq_spectrum`

        Run this method before using `_calc_lineshape`
        """

        # Init variables
        df = self.df1
        diluent = self._diluent

        if len(df) == 0:
            return  # no lines

        self.profiler.start("calc_hwhm", 2)

        if self.input.Tgas is None:
            raise AttributeError(
                "Tgas not defined. Make sure the parent function creates it"
            )
        Tgas = self.input.Tgas
        pressure = self.input.pressure
        mole_fraction = self.input.mole_fraction
        # convert from bar to atm for linebroadening calculation
        pressure_atm = pressure / 1.01325
        # coefficients tabulation temperature
        Tref = self.input.Tref
        broadening_method = (
            self.params.broadening_method
        )  # Lineshape broadening algorithm
        isneutral = self.input.isneutral

        # diluent and their broadening coeff dictionary
        diluent_broadening_coeff = {}

        ###### Atoms ######
        new_diluent = diluent.copy()
        if self.input.isatom:
            for key in diluent:
                if key != "e-" and key not in atomic_broadening_coeff:
                    raise ValueError(
                        f"Broadening Coefficient of {key} not available. Broadening coefficients are only available for: {list(atomic_broadening_coeff.keys()) + ['e-']}."
                    )
                    # self.warn(
                    #     message="Broadening Coefficient of "
                    #     + key
                    #     + " not available. You can silence this error by using `warnings['MissingDiluentBroadeningWarning']='ignore'`.\nThe broadening coefficient of atomic hydrogen is used instead.",
                    #     category="MissingDiluentBroadeningWarning",
                    # )
                    # new_diluent['H'] = new_diluent.get('H', 0) + new_diluent[key]
                    # del new_diluent[key]
            diluent = new_diluent
        ###### Molecules ######
        else:
            if not radis.config["MISSING_BROAD_COEF"] in ["air", False]:
                raise ValueError(
                    f"radis.config is set to '{radis.config['MISSING_BROAD_COEF']}'. Only 'air' or {False} is allowed."
                )
            for key in diluent:
                msg_missing = f"Broadening Coefficient of {self.get_conditions()['species']} by {key} not present in database."
                msg_miss_Tdep = f"Temperature dependance of Broadening Coefficient of {self.get_conditions()['species']} by {key} not present in database."
                solution1 = "If the database should include these coefficients, update the database once with `use_cached='regen'` in `calc_spectrum(...)` or `db_use_cached='regen'` in `fetch_databank(...)`."
                solution2 = (
                    f"Replace manually '{key}' by 'air' in the `diluent=` parameter."
                )
                solution3 = (
                    "Set radis.config['MISSING_BROAD_COEF'] = 'air'"
                    + f" This will assume {self.get_conditions()['species']} is broadened by 'air' instead of {key}."
                )
                list_solutions = f"\n*** Solution1 ***\n==> {solution1}\n*** Solution2 ***\n==> {solution2}\n*** Solution3 ***\n==> {solution3}"
                if key == "air":
                    # no need to add broadening dictionary with air, as "airbrd" and "Tdpair" is already in the dataframe
                    continue
                diluent_name = key.lower()
                if "gamma_" + diluent_name in df.columns:
                    diluent_broadening_coeff["gamma_" + diluent_name] = df[
                        "gamma_" + diluent_name
                    ]
                    # Check if there are Nans in the gamma column
                    num_nans = (
                        diluent_broadening_coeff["gamma_" + diluent_name].isna().sum()
                    )
                    msg_Nan = f"""
                    Broadening Coefficient by {key} has Nan values in the database.
                    We found {num_nans} nans out of
                    {diluent_broadening_coeff['gamma_' + diluent_name].shape[0]} elements
                    in the columns {'gamma_' + diluent_name}.
                    """
                    if num_nans > 0 and not radis.config["MISSING_BROAD_COEF"]:
                        raise ValueError(f"""{msg_Nan}{list_solutions}""")
                    elif num_nans > 0:  # radis.config['MISSING_BROAD_COEF'] == 'air':
                        self.warn(
                            message=f"""{msg_Nan}\nYou set radis.config['MISSING_BROAD_COEF'] = 'air' and the broadening coefficients of air is used instead of {key}.\nYou can silence this warning by using `warnings['MissingDiluentBroadeningWarning']='ignore'`.""",
                            category="MissingDiluentBroadeningWarning",
                        )
                        diluent_broadening_coeff["gamma_" + diluent_name] = df[
                            "airbrd"
                        ]  # note @dev : check it doesn't create a new memory object

                else:
                    if not radis.config["MISSING_BROAD_COEF"]:
                        raise ValueError(f"""{msg_missing}{list_solutions}""")
                    else:  # radis.config['MISSING_BROAD_COEF'] == 'air'
                        self.warn(
                            message=f"""{msg_missing}.\nYou set radis.config['MISSING_BROAD_COEF'] = 'air' and the broadening coefficients of air is used instead of {key}.\nYou can silence this warning by using `warnings['MissingDiluentBroadeningWarning']='ignore'`.""",
                            category="MissingDiluentBroadeningWarning",
                        )
                        diluent_broadening_coeff["n_" + diluent_name] = df[
                            "Tdpair"
                        ]  # note @dev : check it doesn't create a new memory object

                if "n_" + diluent_name in df.columns:
                    diluent_broadening_coeff["n_" + diluent_name] = df[
                        "n_" + diluent_name
                    ]
                    # Check if there are Nans in the gamma column
                    num_nans = (
                        diluent_broadening_coeff["n_" + diluent_name].isna().sum()
                    )
                    msg_Nan_Tdep = """
                    Temperature dependance of Broadening Coefficient of
                    {self.get_conditions()['species']} by {key} has Nan values in the database.
                    \nWe found {num_nans} nans out of
                    {diluent_broadening_coeff['gamma_' + diluent_name].shape[0]}
                    elements in the columns {'gamma_' + diluent_name}.
                    """
                    if num_nans > 0 and not radis.config["MISSING_BROAD_COEF"]:
                        raise ValueError(f"{msg_Nan_Tdep}{list_solutions}")
                    elif num_nans > 0:  # radis.config['MISSING_BROAD_COEF'] == 'air':
                        self.warn(
                            message=f"{msg_Nan_Tdep}\nYou set radis.config['MISSING_BROAD_COEF'] = 'air' and the broadening coefficients of air is used instead of {key}.\nYou can silence this warning by using `warnings['MissingDiluentBroadeningWarning']='ignore'`.",
                            category="MissingDiluentBroadeningTdepWarning",
                        )
                        diluent_broadening_coeff["n_" + diluent_name] = df[
                            "Tdpair"
                        ]  # note @dev : check it doesn't create a new memory object
                else:
                    if not radis.config["MISSING_BROAD_COEF"]:
                        raise ValueError(f"{msg_miss_Tdep}{list_solutions}")
                    else:  # radis.config['MISSING_BROAD_COEF'] == 'air'
                        self.warn(
                            message=f"{msg_miss_Tdep}\nYou set radis.config['MISSING_BROAD_COEF'] = 'air' and the broadening coefficients of air is used instead of {key}.\nYou can silence this warning by using `warnings['MissingDiluentBroadeningWarning']='ignore'`.",
                            category="MissingDiluentBroadeningTdepWarning",
                        )
                        diluent_broadening_coeff["n_" + diluent_name] = df[
                            "Tdpair"
                        ]  # note @dev : check it doesn't create a new memory object

        # Get broadenings
        # Adds hwhm_lorentz:
        self._add_Lorentzian_broadening_HWHM(
            df,
            pressure_atm,
            mole_fraction,
            Tgas,
            Tref,
            diluent,
            diluent_broadening_coeff,
            isneutral,
        )
        # Add hwhm_gauss:
        self._add_doppler_broadening_HWHM(df, Tgas)
        if broadening_method == "voigt_poly":
            # Adds hwhm_voigt:
            df["hwhm_voigt"] = (
                olivero_1977(2 * df["hwhm_gauss"], 2 * df["hwhm_lorentz"]) / 2
            )
        elif broadening_method not in ["convolve", "fft"]:
            raise ValueError(
                f"Unexpected lineshape broadening algorithm : broadening_method={broadening_method}"
            )

        self.profiler.stop("calc_hwhm", "Calculate broadening HWHM")

    def _calc_min_width(self, df):
        """Calculates the minimum FWHM of the lines
        and stores in self._min_width
        """
        if "hwhm_voigt" in df:
            min_width = 2 * df.hwhm_voigt.min()
        else:
            min_lorentz_fwhm = 2 * df.hwhm_lorentz.min()
            min_gauss_fwhm = 2 * df.hwhm_gauss.min()
            # We take the max of both. Note: could also have used
            # Olivero1977 to get the Voigt-equivalent width of all lines,
            # but it's quite expensive to compute
            min_width = max(min_lorentz_fwhm, min_gauss_fwhm)

        self._min_width = min_width

        return

    def _check_accuracy(self, wstep):
        """Check there are enough gridpoints per line.

        Raises
        ------
        AccuracyWarning:
            if less than `3` grid points per spectral line
        AccuracyError:
            if less than `1` grid point per spectral line

        .. note::
            Warning and Error threshold reduced from `5, 2`  to `3, 1` in 0.9.29,
            because some outlier lines with very small lineshapes would systematically
            raise an error. Suggestion : ignore outlier lines (1% smallest?) in normal/performance
            mode.

        Examples
        --------
        (with thresholds of `5,2`):

        ::

            AccuracyError: Some lines are too narrow (FWHM ~ 0.0011 cm⁻¹) for the
            current spectral grid (wstep=0.01). Please reduce wstep to (at least)
            below 0.00055 cm⁻¹ or (suggested) 0.00022 cm⁻¹

        """
        # TODO : make it a Method of a PhysicalHypothesis class, with a
        # WarningThreshold and an ErrorThreshold ?

        # TODO: thresholds depend whether we're computing Transmittance/optically thin emission,
        # for a homogeneous slab, or self-absorbed radiance combined with other slabs.

        min_width = self._min_width

        gridpoints_per_linewidth_error_threshold = radis.config[
            "GRIDPOINTS_PER_LINEWIDTH_ERROR_THRESHOLD"
        ]
        gridpoints_per_linewidth_warn_threshold = radis.config[
            "GRIDPOINTS_PER_LINEWIDTH_WARN_THRESHOLD"
        ]

        if wstep > min_width / gridpoints_per_linewidth_error_threshold:
            self.warn(
                f"Some lines are too narrow (FWHM ~ {min_width:.2g} cm⁻¹) for "
                + f"the current spectral grid (wstep={wstep}). Please reduce "
                + f"wstep to (at least) below {min_width/gridpoints_per_linewidth_error_threshold:.2g} cm⁻¹ "
                + f"or (suggested) {min_width/gridpoints_per_linewidth_error_threshold:.2g} cm⁻¹. "
                + "You can use wstep='auto' to get the optimal spectral grid value. "
                + "You can also ignore by setting `warnings={'AccuracyError':'ignore'}` "
                + "or change the 'GRIDPOINTS_PER_LINEWIDTH_ERROR_THRESHOLD' key of radis.config / your ~/radis.json "
                + "(if you know what you're doing!)",
                "AccuracyError",
            )
        elif wstep > min_width / gridpoints_per_linewidth_warn_threshold:
            self.warn(
                f"Some lines are too narrow (FWHM ~ {min_width:.2g} cm⁻¹) for "
                + f"the current spectral grid (wstep={wstep}). Please reduce "
                + f"wstep to below {min_width/gridpoints_per_linewidth_warn_threshold:.2g} cm⁻¹. "
                + "You can use wstep='auto' to get the optimal spectral grid value. "
                + "You can also ignore by setting `warnings={'AccuracyWarning':'ignore'}` "
                + "or change the 'GRIDPOINTS_PER_LINEWIDTH_WARN_THRESHOLD' key of radis.config / your ~/radis.json "
                + "(if you know what you're doing!)",
                "AccuracyWarning",
            )
        else:
            pass

        return

    def _add_Lorentzian_broadening_HWHM(
        self,
        df,
        pressure_atm,
        mole_fraction,
        Tgas,
        Tref,
        diluent,
        diluent_broadening_coeff,
        isneutral,
    ):
        """Update dataframe with Lorentzian HWHM [1]_

        Returns
        -------
        Input pandas Dataframe ``df`` is updated with keys:

            - hwhm_lorentz

        Notes
        -----
        Temperature and pressure dependent half width

        Hypothesis: For molecules, we only consider self broadening, and air broadening,
        weighted with mole fractions

        If not ``Tdpsel``, ``Tdpair`` is used

        References
        ----------
        .. [1] `Rothman 1998 (HITRAN 1996) eq (A.12) <https://www.sciencedirect.com/science/article/pii/S0022407398000788>`_
        """

        if self.params.lbfunc:
            wl, shift = self.params.lbfunc(
                df=df,
                pressure_atm=pressure_atm,
                mole_fraction=mole_fraction,
                Tgas=Tgas,
                Tref=Tref,
                diluent=diluent,
                diluent_broadening_coeff=diluent_broadening_coeff,
                isneutral=isneutral,
            )
            if shift is not None:
                # convoluted solution for vaex, account for case where wl is e.g. int or float, and for case where it's e.g. list
                if self.dataframe_type == "vaex" and not isinstance(
                    shift, vaex.expression.Expression
                ):
                    try:
                        df["shft"] = np.asarray(shift)
                    except Exception:
                        df["shft"] = np.asarray(shift) + df["wav"] * 0
                else:
                    df["shft"] = shift
        else:
            if self.input.isatom and self.get_conditions()["dbformat"] == "kurucz":
                gammma_rad, gamma_stark, gamma_vdw = gamma_vald3(
                    Tgas,
                    pressure_atm * 1.01325,
                    df["wav"],
                    df["El"],
                    df["ionE"],
                    df["gamRad"],
                    df["gamSta"],
                    df["gamvdW"],
                    diluent,
                    isneutral,
                )
                df["shft"] = (
                    (1.0 / 3.0) * 2 * gamma_vdw
                )  # Konjević et al. 2012 §4.1.3.2, neglect stark shift by default
                wl = gammma_rad + gamma_stark + gamma_vdw
            elif self.input.isatom and self.get_conditions()["dbformat"] == "nist":
                raise Exception(
                    "The NIST database does not have Lorentzian broadening parameters. You must use the argument `lbfunc` in `SpectrumFactory` to specify the Lorentizian HWHM and a shift. See the help of `SpectrumFactory` or the examples for atomic spectra in https://radis.readthedocs.io/en/latest/auto_examples/index.html . \n\nSuggestion:\ndef broad_arbitrary(**kwargs):\n\treturn 1 * (296 / kwargs['Tgas']) ** 0.7, None"
                )
            else:  # for molecules
                # Check self broadening temperature-dependance coefficient is here
                if self.dataframe_type == "pandas":
                    columns = list(df.keys())
                elif self.dataframe_type == "vaex":
                    columns = df.column_names
                if not "Tdpsel" in columns:
                    self.warn(
                        "Self-broadening temperature coefficient `Tdpsel` not given in database: used `Tdpair` instead",
                        "MissingSelfBroadeningTdepWarning",
                        level=2,  # only appear if verbose>=2
                    )
                    Tdpsel = None  # will be corrected in pressure_broadening_HWHM()
                else:
                    Tdpsel = df.Tdpsel

                # Check self broadening is here
                if not "selbrd" in columns:
                    self.warn(
                        "Self-broadening reference width `selbrd` not given in database: used air broadening reference width `airbrd` instead",
                        "MissingSelfBroadeningWarning",
                        level=2,  # only appear if verbose>=2
                    )
                    selbrd = df.airbrd
                else:
                    selbrd = df.selbrd

                # Calculate broadening HWHM
                wl = pressure_broadening_HWHM(
                    df.airbrd,
                    selbrd,
                    df.Tdpair,
                    Tdpsel,
                    pressure_atm,
                    mole_fraction,
                    Tgas,
                    Tref,
                    diluent,
                    diluent_broadening_coeff,
                )

        # Update dataframe
        # convoluted solution for vaex, account for case where wl is e.g. int or float, and for case where it's e.g. list
        if self.dataframe_type == "vaex" and not isinstance(
            wl, vaex.expression.Expression
        ):
            try:
                df["hwhm_lorentz"] = np.asarray(wl)
            except Exception:
                df["hwhm_lorentz"] = np.asarray(wl) + df["wav"] * 0
        else:
            df["hwhm_lorentz"] = wl

        #####

        return

    def _add_doppler_broadening_HWHM(self, df, Tgas):
        """Update dataframe with Gaussian HWHM.

        Returns
        -------

        None: input pandas Dataframe 'df' is updated with keys:

            - ``hwhm_gauss``
        """

        molar_mass = self.get_molar_mass(df)

        # Calculate broadening HWHM
        wg = doppler_broadening_HWHM(df.wav, molar_mass, Tgas)
        # Note @EP: should we use the pressure-shifted wavenumber instead of df.wav?

        # Update dataframe
        df["hwhm_gauss"] = wg

        return

    def _collisional_lineshape(self, dg, wbroad_centered):
        """Computes collisional broadening over all lines + normalize and raise
        warnings if an error is detected.

        Note that collisional broadening is computed with a different coefficient
        for air broadening and self broadening. In the case of non-air mixtures,
        then the results should be used with caution, or better, the air broadening
        coefficient be replaced with the gas broadening coefficient

        Parameters
        ----------
        dg: pandas Dataframe  (shape N)
            list of lines  (includes `gamma_lb` for broadening calculation)
        wbroad: array       [one per line: shape ``W`` x ``N``]
            wavenumbers (centered on 0)

        Returns
        -------
        pandas Series
            line profile normalized with area = 1
        """

        from scipy.integrate import trapezoid

        # Get collisional broadening HWHM
        gamma_lb = dg.hwhm_lorentz

        # Prepare vectorized operations: make it a (1, N) row vector
        # (a scalar, e.g. from a single-line dataframe row, becomes (1, 1))
        gamma_lb = _as_1d_numpy(gamma_lb).reshape((1, -1))

        # Calculate broadening for all lines
        # -------
        lineshape = lorentzian_lineshape(wbroad_centered, gamma_lb)

        # Normalize
        # ---------
        # ... 'wbroad_centered' is w_array-(w_shifted_line_center)
        # ... Normalization should not be needed as Lorentzian is normalized already
        # ... but that's only with a good enough wavestep
        # ... Here we compute the integral to check the error that is made
        area = trapezoid(lineshape.T, x=wbroad_centered.T)
        err = abs((area - 1))
        if self.warnings and self.warnings["CollisionalBroadeningWarning"] != "ignore":
            if (err > self.misc.warning_broadening_threshold).any():
                self.warn(
                    f"Large error ({err.max() * 100:.1f}%) "
                    + "in pressure broadening. Increase broadening width / reduce wstep. "
                    + "Use .plot_broadening() to visualize each line broadening",
                    "CollisionalBroadeningWarning",
                )
            # Note that although there may be an error here the total broadening
            # is normalized anyway, so the energy is conserved. If we're only
            # looking at a slit-function broadened spectrum (slit>>FWHM) it
            # wont change much. However it does impact multi-slabs calculations
        # ... Renormalize to dampen numeric errors impact
        lineshape /= area

        return lineshape

    def _gaussian_lineshape(self, dg, wbroad_centered):
        """Computes Doppler (Gaussian) broadening over all lines + normalize
        and raise warnings if an error is detected.

        Parameters
        ----------
        dg: pandas Dataframe
            list of lines   (includes `gamma_db` for broadening calculation)
        wbroad_centered: array       [one per line: shape ``N`` x ``N``]
            wavenumber array (centered on 0, broadening width size)

        Returns
        -------
        pandas Series
            line profile normalized with area = 1
        """

        # Prepare coefficients, vectorize
        # --------

        from scipy.integrate import trapezoid

        # Broadening parameter:
        # ... Doppler broadened half-width:
        # ... Reference: either Wikipedia (in cm-1), or former Sean's code (HITRAN based)
        # ... in CGS, or Laux 2003 (in nm). Both give the same results. Here we
        # ... use the CGS nomenclature (reminder: dg.molar_mass in g/mol)
        gamma_db = dg.hwhm_gauss

        # Prepare vectorized operations: make it a (1,N) row vector
        # (a scalar, e.g. from a single-line dataframe row, becomes (1, 1))
        gamma_db = _as_1d_numpy(gamma_db).reshape((1, -1))

        # Calculate broadening for all lines
        # -------
        lineshape = gaussian_lineshape(wbroad_centered, gamma_db)

        # Normalize
        # ---------
        # ... normalisation not really needed as the analytical function is normalized
        # ... but that's only with a good enough wavestep
        # ... Here we compute the integral to check the error that is made
        area = trapezoid(lineshape.T, x=wbroad_centered.T)
        err = abs((area - 1))
        if self.warnings and self.warnings["GaussianBroadeningWarning"] != "ignore":
            # In a "performance" mode (vs "safe" mode), these warnings would be disabled
            if (err > self.misc.warning_broadening_threshold).any():
                self.warn(
                    f"Large error ({err.max() * 100:.1f}%) "
                    + "in Doppler broadening. Increase broadening width / reduce wstep. "
                    + "Use .plot_broadening() to visualize each line broadening",
                    "GaussianBroadeningWarning",
                )
                # Note that although there may be an error here the total broadening
                # is normalized anyway, so the energy is conserved. If we're only
                # looking at a slit-function broadened spectrum (slit>>FWHM) it
                # wont change much. However it does impact multi-slabs calculations
        lineshape /= area

        return lineshape

    def _voigt_broadening(self, dg, wbroad_centered, jit=True, exact_normalize=True):
        """Computes voigt broadening over all lines + normalize.

        Uses an approximation of the Voigt profile [1]_, [2]_ that maintains a
        better accuracy in the far wings.

        Exact for a pure Gaussian and pure Lorentzian

        Parameters
        ----------
        dg: pandas Dataframe    [length ``N``]
            list of lines  (keys includes HWHM half-width half max coefficient
            `gamma_lb` for broadening calculation)
        w_centered: array      [length ``W``]
            wavenumbers (centered on 0)

        Other Parameters
        ----------------
        jit: boolean
            if ``True``, use just in time compiler. Usually faster when > 10k lines

        Returns
        -------
        lineshape: pandas Series        [shape ``N`` x ``W``]
            line profile

        References
        --------
        .. [1] `NEQAIR 1996 User Manual, Appendix D <https://ntrs.nasa.gov/search.jsp?R=19970004690>`_
        .. [2] `Whiting 1968 "An empirical approximation to the Voigt profile", JQSRT <https://www.sciencedirect.com/science/article/pii/0022407368900812>`_
        """

        # Prepare coefficients, vectorize
        # ... get Voigt HWHM
        if self.dataframe_type == "vaex":
            columns = dg.column_names
        elif self.dataframe_type == "pandas":
            columns = list(dg.keys())

        if not "hwhm_voigt" in columns:
            raise KeyError("hwhm_voigt: Calculate broadening first")
        if not "hwhm_lorentz" in columns:
            raise KeyError("hwhm_lorentz: Calculate broadening first")

        hwhm_lorentz = dg.hwhm_lorentz
        hwhm_voigt = dg.hwhm_voigt

        # Prepare vectorized operations: make (1, N) row vectors
        # (a scalar, e.g. from a single-line dataframe row, becomes (1, 1))
        hwhm_lorentz = _as_1d_numpy(hwhm_lorentz).reshape((1, -1))
        hwhm_voigt = _as_1d_numpy(hwhm_voigt).reshape((1, -1))

        # Calculate broadening for all lines
        # ----------------------------------
        lineshape = voigt_lineshape(
            wbroad_centered,
            hwhm_lorentz,
            hwhm_voigt,
            jit=jit,
            exact_normalize=exact_normalize,
        )

        return lineshape

    # %% Function to calculate lineshapes from HWHM

    def _calc_lineshape(self, dg, wavenumber_group=None):
        """Sum over each line (trying to use vectorize operations to be faster)

        Parameters
        ----------
        dg: pandas Dataframe    [length ``N``]
            list of lines  (keys includes HWHM half-width half max coefficient
            `gamma_lb` for broadening calculation)

        Other Parameters
        ----------------
        wavenumber_group: (int, int) or None
            used for multisparsegrids : if not None, use the lineshape grid
            corresponding to the specific wavenumber grid (i.e. : only the
            center for the most resolved grid, only the wings for the coarser grid)

        Returns
        -------
        line_profile:   (1/cm-1)
            2D array of lineshapes (size B * N, B = lineshape width)

        Notes
        -----
        Implementation:

        - A broadening profile is calculated for each line, using the same
          wavenumber spacing as the calculated data. It is then applied to
          each line.

        - The broadening uses a `nearest` interpolation. It can induce an error
          if the wavenumber spacing is not small enough (I'd recommend ~ 10 wsteps
          per line FWHM). So far there is no automatic check that this criteria
          is applied.

        Sizes of elements:

        - ``N``: number of lines in database part 'dg'  (only depends on the database)
            (typically: ~ 200 )
        - ``W``: size of wavelength array (the more the more accurate)
            (typically: ~ 10.000)
        - ``B``: restrained window over which we apply the convolution
            (typically: ~ 1000)

        See Also
        --------

        :py:meth:`~radis.lbl.broadening.BroadenFactory._apply_lineshape`
        """
        # TODO automatic wavenumber spacing: ~10 wsteps / FWHM

        self.profiler.start(key="init_vectors", verbose_level=3)

        from scipy.integrate import trapezoid

        # Init variables
        if self.input.Tgas is None:
            raise AttributeError(
                "Tgas not defined. Make sure the parent function creates it"
            )

        # Generate broadening array (so that it is as large as `truncation`
        # in cm-1, and keeps the same spacing as the final output wavelength vector)
        if wavenumber_group is None:
            wbroad_centered_oneline = self.wbroad_centered  # size (B,)
        else:
            gridnb = wavenumber_group[0]
            wbroad_centered_oneline = self.wbroad_centered[gridnb]  # size (<B,)

        shifted_wavenum = dg.shiftwav

        # make it a (1, N) row vector (a scalar, e.g. from a single-line
        # dataframe row, becomes (1, 1) and N = 1)
        shifted_wavenum = _as_1d_numpy(shifted_wavenum).reshape((1, -1))
        N = shifted_wavenum.shape[1]

        # matrix of absorption (shape W * N)
        # ... @dev : this is a memory bottleneck
        wbroad_centered = np.outer(wbroad_centered_oneline, np.ones(N))
        wbroad = wbroad_centered + shifted_wavenum

        self.profiler.stop("init_vectors", details="Initialized vectors")

        # Calculate lineshape (using precomputed HWHM)
        broadening_method = (
            self.params.broadening_method
        )  # Lineshape broadening algorithm
        if broadening_method == "voigt_poly":
            jit = True
            self.profiler.start("voigt_broadening", 3)
            # we normalize numerically only if using a single grid (else, we use an analytical expression)
            line_profile = self._voigt_broadening(
                dg, wbroad_centered, jit=jit, exact_normalize=(wavenumber_group is None)
            )
            self.profiler.stop(
                "voigt_broadening", f"Calculated Voigt profile (jit={jit})"
            )
        elif broadening_method == "convolve":
            self.profiler.start("lorentzian_broadening", 3)
            # Get pressure and gaussian profiles
            pressure_profile = self._collisional_lineshape(dg, wbroad_centered)
            self.profiler.stop("lorentzian_broadening", "Calculated Lorentzian profile")

            self.profiler.start("gaussian_broadening", 3)
            gaussian_profile = self._gaussian_lineshape(dg, wbroad_centered)
            self.profiler.stop("gaussian_broadening", "Calculated Gaussian profile")

            self.profiler.start("convolve_l_g", 3)
            # Convolve and get final line profile:
            line_profile = np.empty_like(pressure_profile)  # size (B, N)
            for i, (x, y) in enumerate(zip(pressure_profile.T, gaussian_profile.T)):
                line_profile[:, i] = np.convolve(x, y, "same")
            line_profile = line_profile / trapezoid(
                line_profile.T, x=wbroad.T
            )  # normalize
            self.profiler.stop("convolve_l_g", "Convolved both profiles")
            # ... Note that normalization should not be needed as broadening profiles
            # ... are created normalized already. However, we do normalize to reduce
            # ... the impact of any error in line_profiles (due to wstep too big or
            # ... broadening_width too small): at least the energy is conserved, even
            # ... if not perfectly distributed (spectrally). A warning is raised by the
            # ... broadening functions.
        elif broadening_method == "fft":
            raise NotImplementedError(
                "FFT not implemented with `optimization=None`. Try using LDM method with `optimization='simple'`"
            )
        else:
            raise ValueError(
                f"Unexpected lineshape broadening algorithm: broadening_method={broadening_method}"
            )

        return line_profile

    def _calc_lineshape_LDM(self, df, wavenumber_group):
        """Generate the lineshape database using the steps defined by the
        parameters :py:attr:`~radis.lbl.loader.Parameters.dxL` and
        :py:attr:`~radis.lbl.loader.Parameters.dxG`.

        Parameters
        ----------
        df: pandas DataFrame
            line database
        wavenumber_group: (int, int), or ``None``
            in sparse wavenumber mode; wavenumber grid & group to apply these lines on.
            If ``None``, use full range.

        Returns
        -------
        line_profile_LDM: dict
            dictionary of Voigt profile template.
            If ``self.params.broadening_method == 'fft'``, templates are calculated
            in Fourier space.
        wL, wG: array
            Lorentzian and Gaussian FWHM in LDM
        wL_dat, wG_dat: array
            Lorentzian and Gaussian FWHM of data lines.

        Reference
        ---------
        LDM implemented based on a code snippet from D.v.d.Bekerom.
        See: https://github.com/radis/radis/issues/37

        See Also
        --------
        :py:meth:`~radis.lbl.broadening.BroadenFactory._apply_lineshape_LDM`

        """
        self.profiler.start("precompute_LDM_lineshapes", 3)

        # Prepare steps for Lineshape database
        # ------------------------------------

        def _init_w_axis(w_dat, log_p):
            w_min = w_dat.min()
            if w_min.min() < 0:
                self.warn(
                    "Some line(s) had a calculated broadening < 0 cm-1. Check the database. At least this line is faulty: \n\n"
                    + f"{self.df1.iloc[(w_min <= 0).argmax()]}"
                    + "\n\nIf you want to ignore, use `warnings['ZeroBroadeningWarning'] = 'ignore'`",
                    category="ZeroBroadeningWarning",
                )
                w_min = w_dat[w_dat > 0].min()
            w_max = (
                w_dat.max() + 1e-4
            )  # Add small number to prevent w_max falling outside of the grid
            N = np.ceil((np.log(w_max) - np.log(w_min)) / log_p) + 1
            return w_min * np.exp(log_p * np.arange(N))

        log_pL = self.params.dxL  # LDM user params
        log_pG = self.params.dxG  # LDM user params

        # FWHM of each line (numpy array; works for both pandas and vaex)
        wL_dat = _as_1d_numpy(df.hwhm_lorentz) * 2.000
        wG_dat = _as_1d_numpy(df.hwhm_gauss) * 2.000

        wL = _init_w_axis(wL_dat, log_pL)  # FWHM
        self.NwL = len(wL)
        wG = _init_w_axis(wG_dat, log_pG)  # FWHM
        self.NwG = len(wG)

        # Calculate the Lineshape
        # -----------------------

        from scipy.integrate import trapezoid

        line_profile_LDM = {}
        broadening_method = self.params.broadening_method
        if broadening_method == "voigt_poly":
            jit = False  # not enough lines to make the just-in-time FORTRAN compilation useful
            if wavenumber_group is None:
                wbroad_centered = self.wbroad_centered
            else:
                gridnb = wavenumber_group[0]
                wbroad_centered = self.wbroad_centered[gridnb]

            # Non vectorized loop. Probably slightly slower, but this is not the bottleneck anyway.
            # see commit 6474cb7e on 15/08/2019 for a vectorized version
            for l in range(len(wG)):
                line_profile_LDM[l] = {}
                for m in range(len(wL)):
                    wV_ij = olivero_1977(wG[l], wL[m])  # FWHM
                    # we normalize numerically only if using a single grid (else, we use an analytical expression)
                    lineshape = voigt_lineshape(
                        wbroad_centered,
                        wL[m] / 2,
                        wV_ij / 2,
                        jit=jit,
                        exact_normalize=wavenumber_group is None,
                    )  # FWHM > HWHM
                    line_profile_LDM[l][m] = lineshape

        elif broadening_method == "convolve":
            if wavenumber_group is None:
                wbroad_centered = self.wbroad_centered
            else:
                gridnb = wavenumber_group[0]
                wbroad_centered = self.wbroad_centered[gridnb]
                raise NotImplementedError(
                    "broadening_method == 'convolve'. Only broadening_method='voigt' is implemented with Multigrids"
                )  # @dev in particular, exact normalization (/np.trapz() won't work if full lineshape is not given

            IG = [
                gaussian_lineshape(wbroad_centered, wG[l] / 2) for l in range(len(wG))
            ]  # FWHM>HWHM
            IL = [
                lorentzian_lineshape(wbroad_centered, wL[m] / 2) for m in range(len(wL))
            ]  # FWHM>HWHM
            # Non vectorized. See Voigt for vectorized.

            # Get all combinations of Voigt lineshapes
            for l in range(len(wG)):
                line_profile_LDM[l] = {}
                for m in range(len(wL)):
                    lineshape = np.convolve(IL[m], IG[l], mode="same")
                    lineshape /= trapezoid(lineshape, x=wbroad_centered)
                    line_profile_LDM[l][m] = lineshape

        elif broadening_method == "fft":
            # Unlike real space methods ('convolve', 'voigt'), here we calculate
            # the lineshape on the full spectral range.

            ### ============> Initial sparse by @erwan
            # if wavenumber_group is not None:
            #     w = self.wavenumber_calc[wavenumber_group]
            #     wstep = self.params.wstep
            # else:
            #     gridnb = wavenumber_group[0]
            #     w = self.wavenumber_calc[gridnb]
            #     wstep = self._wstep_multigrid[gridnb]
            #     raise NotImplementedError(
            #         "broadening_method == 'fft'. Only broadening_method='voigt' is implemented with Multigrids"
            #     )
            ### ============> Initial sparse by @erwan

            ### ============> Replacement by Nicolas
            if wavenumber_group is not None:  # i.e. if sparse
                raise NotImplementedError(
                    "broadening_method == 'fft'. Only broadening_method='voigt' is implemented with Multigrids"
                )
            else:  # normal, like before
                w = self.wavenumber_calc
                wstep = self.params.wstep
            ### ============> Replacement by Nicolas

            w_lineshape_ft = np.fft.rfftfreq(
                2 * len(w), wstep
            )  # TO-DO: add  + self.misc.zero_padding

            w_fold = (w_lineshape_ft, w_lineshape_ft[::-1])

            # Get all combinations of Voigt lineshapes (in Fourier space)
            for l in range(len(wG)):
                line_profile_LDM[l] = {}
                for m in range(len(wL)):

                    line_profile_LDM[l][m] = voigt_FT(
                        w_lineshape_ft, wG[l] / 2, wL[m] / 2
                    )

                    # Add folding until threshold is reached:
                    n = 1
                    while (
                        voigt_FT(n / (2 * wstep), wG[l] / 2, wL[m] / 2)
                        >= self.params.folding_thresh
                    ):
                        line_profile_LDM[l][m] += voigt_FT(
                            n / (2 * wstep) + w_fold[n & 1], wG[l] / 2, wL[m] / 2
                        )
                        n += 1

                    line_profile_LDM[l][m] /= line_profile_LDM[l][m][0]

        else:
            raise NotImplementedError(
                f"Broadening method with LDM: {broadening_method}"
            )

        self.profiler.stop(
            "precompute_LDM_lineshapes",
            f"Precomputed LDM lineshapes ({len(wL) * len(wG)})",
        )

        return line_profile_LDM, wL, wG, wL_dat, wG_dat

    def plot_broadening(self, i=0, pressure_atm=None, mole_fraction=None, Tgas=None):
        """Recalculate and plot broadening for line of index ``i``.

        Used mainly for testing.

        Parameters
        ----------
        i: int
            line index
        pressure_atm: atm
            if None, defaults to model pressure
        mole_fraction: [0-1]
            if None, defaults to model mole fraction
        Tgas: K
            if None, defaults to model translational temperature

        Examples
        --------
        ::

            from radis import SpectrumFactory
            sf=SpectrumFactory(...)
            sf.eq_spectrum(...)
            sf.plot_broadening(i=500)   # plot line number 500
        """
        # TODO #clean: make it a standalone function.

        import matplotlib.pyplot as plt
        from scipy.integrate import trapezoid

        if pressure_atm is None:
            pressure_atm = self.input.pressure / 1.01325
        if mole_fraction is None:
            mole_fraction = self.input.mole_fraction
        if Tgas is None:
            Tgas = self.input.Tgas

        # Plot!
        set_style()
        plt.figure()

        # Get one line only:
        dg = self.df1.iloc[i]
        wbroad_centered = self.wbroad_centered
        wbroad = wbroad_centered + dg.shiftwav
        #        convolve_profile = self._calc_lineshape(dg)
        # Get Voigt from empirical approximation
        if self.sparse_waverange != "multi_sparse_grid":
            if "hwhm_voigt" in dg:
                voigt_profile = self._voigt_broadening(dg, wbroad_centered, jit=False)
            # Get Voigt from convolution
            pressure_profile = self._collisional_lineshape(dg, wbroad_centered)
            gaussian_profile = self._gaussian_lineshape(dg, wbroad_centered)
            line_profile = np.convolve(pressure_profile, gaussian_profile, "same")
            line_profile /= trapezoid(line_profile.T, x=wbroad.T)  # normalize

            plt.plot(wbroad, pressure_profile, label="Pressure")
            plt.plot(wbroad, gaussian_profile, label="Doppler")
            plt.plot(wbroad, line_profile, label="Voigt (convolved)", lw=3)
            if "hwhm_voigt" in dg:
                plt.plot(wbroad, voigt_profile, label="Voigt (approximation)")
        else:
            for gridnb in len(range(self.wbroad_centered)):
                if "hwhm_voigt" in dg:
                    voigt_profile = self._voigt_broadening(
                        dg, wbroad_centered[gridnb], jit=False
                    )
                # Get Voigt from convolution
                pressure_profile = self._collisional_lineshape(
                    dg, wbroad_centered[gridnb]
                )
                gaussian_profile = self._gaussian_lineshape(dg, wbroad_centered[gridnb])
                line_profile = np.convolve(pressure_profile, gaussian_profile, "same")
                line_profile /= trapezoid(line_profile.T, x=wbroad.T)  # normalize

                plt.plot(wbroad[gridnb], pressure_profile, label="Pressure")
                plt.plot(wbroad[gridnb], gaussian_profile, label="Doppler")
                plt.plot(wbroad[gridnb], line_profile, label="Voigt (convolved)", lw=3)
                if "hwhm_voigt" in dg:
                    plt.plot(
                        wbroad[gridnb], voigt_profile, label="Voigt (approximation)"
                    )
                # Must be unreadable, TODO update with fewer graphs

        plt.xlabel("Wavenumber (cm-1)")
        plt.ylabel("Broadening coefficient")
        plt.title(f"Line {i}, T={Tgas:.1f}K, P={pressure_atm:.2f}atm")
        plt.legend()
        fix_style()

        return

    def _apply_lineshape(self, broadened_param, line_profile, shifted_wavenum):
        """Multiply `broadened_param` by `line_profile` and project it on the
        correct wavelength given by `shifted_wavenum`

        Parameters
        ----------
        broadened_param: pandas Series (or numpy array)   [size N = number of lines]
            Series to apply lineshape to. Typically linestrength `S` for absorption,
            or `nu * A / 4pi * DeltaE` for emission, where A [s-1] is the Einstein
            coeffient
        line_profile:   (1/cm-1)        2D array of lines_profiles for all lines
                (size B * N, B = width of lineshape)
        shifted_wavenum: (cm-1)     pandas Series (size N = number of lines)
            center wavelength (used to project broadened lineshapes )

        Returns
        -------
        sumoflines: array (size W  = size of output wavenumbers)
            sum of (broadened_param x line_profile)

        Notes
        -----
        Units change during convolution::

            [sumoflines] = [broadened_param] * cm

        See Also
        --------
        :py:meth:`~radis.lbl.broadening.BroadenFactory._calc_lineshape`,
        :py:meth:`~radis.lbl.broadening.BroadenFactory._apply_lineshape_multigrid`
        """

        self.profiler.start("init_vectors_apply", 3)

        # Get spectrum range
        wavenumber = self.wavenumber  # final vector of wavenumbers (shape W)
        wavenumber_calc = (
            self.wavenumber_calc
        )  # calculation vector (shape W + space B on sides)
        woutrange = self.woutrange

        # Vectorize the chunk of lines (make (1, N) row vectors)
        S = _as_1d_numpy(broadened_param).reshape((1, -1))

        shifted_wavenum = _as_1d_numpy(shifted_wavenum).reshape(
            (1, -1)
        )  # make it a row vector

        # Get truncation array
        wbroad_centered = self.wbroad_centered  # size (B,)

        # index of truncation half width
        iwbroad_half = len(wbroad_centered) // 2
        ineighbour = arange_len(0, self.params.neighbour_lines, self.params.wstep)
        itruncation = arange_len(0, self.truncation, self.params.wstep)

        # Calculate matrix of broadened parameter (for all lines)
        # ... Note @dev : this is the memory bottleneck !
        profile_S = line_profile * S

        # ---------------------------
        # Apply line profile

        self.profiler.stop("init_vectors_apply", "Initialized vectors")
        self.profiler.start("get_matching_line", 3)
        # ... First get closest matching line (on the left, and on the right)
        # ... note @dev: wavenumber_calc must be sorted, which it is by construction.
        idcenter_left = (
            np.searchsorted(wavenumber_calc, shifted_wavenum.T, side="left").ravel() - 1
        )
        idcenter_right = np.minimum(idcenter_left + 1, len(wavenumber_calc) - 1)

        # ... Get the fraction of each line distributed to the left and to the right.
        frac_left = (
            shifted_wavenum - wavenumber_calc[idcenter_left]
        ).flatten()  # distance to left grid point
        frac_right = (
            wavenumber_calc[idcenter_right] - shifted_wavenum
        ).flatten()  # distance to right grid point
        dv = frac_left + frac_right
        # fraction of intensity on each side:
        frac_left, frac_right = frac_right / dv, frac_left / dv

        # offset to account for out-of-bound truncation
        ioffset = itruncation + 1

        # ... Initialize array on which to distribute the lineshapes
        sumoflines_calc = zeros(len(wavenumber_calc) + 2 * ioffset)

        # Note on performance: it isn't straightforward to vectorize the summation
        # of all lineshapes on the spectral range as some lines may be parly outside
        # the spectral range.
        # to avoid an If / Else condition in the loop, we do a vectorized
        # comparison beforehand and run 3 different loops

        # reminder: wavenumber_calc has size [neighbour_lines/wstep+vec_length+neighbour_lines/wstep]
        vec_length = len(wavenumber)
        assert (
            len(wavenumber_calc) == vec_length + 2 * ineighbour
        )  # self.params.neighbour_lines/self.params.wstep

        self.profiler.stop("get_matching_line", "Get closest matching line & fraction")
        self.profiler.start("aggregate__lines", 3)

        #        # Performance for lines below
        #        # ----------
        #        #
        #        # on test case: 6.5k lines x 18.6k grid length
        #        # normal: ~ 36 ms  called 9 times
        #        # with @jit : ~ 200 ms called 9 times (worse!)

        # sum all lines :

        # Indices : (e.g. with examples for a line centered on 2325 cm-1, HWHM = 25cm-1)
        # I_low_in_left: lower wavenumber limit of the line, left grid point (e.g 2300 cm-1)
        # I_low_in_right: lower wavenumber limit of the line, right grid point (e.g 2300.01 cm-1)
        # I_high_in_left: higher wavenumber limit of the line, left grid point (e.g. 2350 cm-1)
        # I_high_in_right: higher wavenumber limit of the line, right grid point (e.g. 2350.01 cm-1)
        I_low_in_left = idcenter_left - iwbroad_half + ioffset
        I_low_in_right = idcenter_right - iwbroad_half + ioffset
        I_high_in_left = I_low_in_left + 2 * iwbroad_half
        I_high_in_right = I_low_in_right + 2 * iwbroad_half

        from radis.misc.arrays import aggregate_at_indices

        sumoflines_calc = aggregate_at_indices(
            sumoflines_calc,
            I_low_in_left,
            I_low_in_right,
            I_high_in_left,
            I_high_in_right,
            profile_S.T,
            frac_left,
            frac_right,
        )

        self.profiler.stop("aggregate__lines", "Aggregate lines")

        # Get valid range (discard wings of line profiles)
        sumoflines_calc = sumoflines_calc[ioffset:-ioffset]
        assert len(sumoflines_calc) == len(wavenumber_calc)
        # Get valid range (discard neighbour lines)
        sumoflines = sumoflines_calc[woutrange[0] : woutrange[1]]

        assert len(wavenumber) == len(sumoflines)
        return wavenumber, sumoflines

    def _apply_lineshape_multigrid(
        self, broadened_param, line_profile, shifted_wavenum, wavenumber_group
    ):
        """Multiply `broadened_param` by `line_profile` and project it on the
        correct wavelength given by `shifted_wavenum`

        Parameters
        ----------
        broadened_param: pandas Series (or numpy array)   [size N = number of lines]
            Series to apply lineshape to. Typically linestrength `S` for absorption,
            or `nu * Aul / 4pi * DeltaE` for emission
        line_profile:   (1/cm-1)        2D array of lines_profiles for all lines
                (size B * N, B = width of lineshape)
        shifted_wavenum: (cm-1)     pandas Series (size N = number of lines)
            center wavelength (used to project broaded lineshapes )

        Other Parameters
        ----------------
        wavenumber_group: (int, int), or ``None``
            in sparse wavenumber mode; wavenumber grid & group to apply these lines on.
            If ``None``, use full range.


        Returns
        -------
        sumoflines: array (size W  = size of output wavenumbers)
            sum of (broadened_param x line_profile)

        Notes
        -----
        Units change during convolution::

            [sumoflines] = [broadened_param] * cm

        See Also
        --------
        :py:meth:`~radis.lbl.broadening.BroadenFactory._calc_lineshape`
        """

        self.profiler.start("init_vectors_apply_multigrid", 3)

        # Get spectrum range
        wavenumber = self.wavenumber  # final vector of wavenumbers (shape W)
        wavenumber_calc = (
            self.wavenumber_calc
        )  # calculation vector (shape W + space B on sides)
        woutrange = self.woutrange
        if wavenumber_group is not None:  # multiple, discontinued grids
            gridnb, groupnb = wavenumber_group
            wavenumber = wavenumber[gridnb][groupnb]
            wavenumber_calc = wavenumber_calc[gridnb][groupnb]
            woutrange = woutrange[gridnb][groupnb]

        # Vectorize the chunk of lines
        S = _as_1d_numpy(broadened_param).reshape((1, -1))
        shifted_wavenum = _as_1d_numpy(shifted_wavenum).reshape(
            (1, -1)
        )  # make it a row vector

        # Get truncation array
        gridnb = wavenumber_group[0]
        wbroad_centered = self.wbroad_centered[gridnb]  # size (<B,)

        # index of truncation half width
        wstep = self._wstep_multigrid[gridnb]
        truncation = self._truncation_multigrid[gridnb]
        if wavenumber_group is not None:
            nearest = (
                0
                if gridnb == 0
                else self._truncation_multigrid[gridnb - 1]
                - self._wstep_multigrid[gridnb - 1]
            )  # should be consistent with definitions of hollow wavenumber ranges in radis.lbl.factory.SpectrumFactory._generate_broadening_range_multigrid
        iwbroad_half = len(wbroad_centered) // 2
        ineighbour = arange_len(
            0, self.params.neighbour_lines, wstep
        )  # TODO update; doesn't work with multigrid
        if self.params.neighbour_lines > 0:
            raise NotImplementedError("Neighbour lines with multigrid")
        itruncation = arange_len(
            0, truncation, wstep
        )  # index of lineshape end in this grid
        # ihollow_center = arange_len(0, nearest, wstep)           # index of the end of the lineshape hollow zone in this grid (starting from the center)
        ihollow_center = int(
            nearest // wstep
        )  # index of the end of the lineshape hollow zone in this grid (starting from the center)

        # Calculate matrix of broadened parameter (for all lines)
        # ... Note @dev : this is the memory bottleneck !
        profile_S = line_profile * S

        # ---------------------------
        # Apply line profile

        self.profiler.stop("init_vectors_apply_multigrid", "Initialized vectors")
        self.profiler.start("get_matching_line_multigrid", 3)
        # ... First get closest matching line (on the left, and on the right)
        # ... note @dev: wavenumber_calc must be sorted, which it is by construction.
        idcenter_left = (
            np.searchsorted(wavenumber_calc, shifted_wavenum.T, side="left").ravel() - 1
        )
        idcenter_right = np.minimum(idcenter_left + 1, len(wavenumber_calc) - 1)

        # ... Get the fraction of each line distributed to the left and to the right.
        frac_left = (
            shifted_wavenum - wavenumber_calc[idcenter_left]
        ).flatten()  # distance to left grid point
        frac_right = (
            wavenumber_calc[idcenter_right] - shifted_wavenum
        ).flatten()  # distance to right grid point
        dv = frac_left + frac_right
        # fraction of intensity on each side:
        frac_left, frac_right = frac_right / dv, frac_left / dv

        # offset to account for out-of-bound truncation
        ioffset = itruncation + 1

        # ... Initialize array on which to distribute the lineshapes
        sumoflines_calc = zeros(len(wavenumber_calc) + 2 * ioffset)

        # Note on performance: it isn't straightforward to vectorize the summation
        # of all lineshapes on the spectral range as some lines may be parly outside
        # the spectral range.
        # to avoid an If / Else condition in the loop, we do a vectorized
        # comparison beforehand and run 3 different loops

        # reminder: wavenumber_calc has size [neighbour_lines/wstep+vec_length+neighbour_lines/wstep]
        vec_length = len(wavenumber)
        assert (
            len(wavenumber_calc) == vec_length + 2 * ineighbour
        )  # self.params.neighbour_lines/self.params.wstep

        self.profiler.stop(
            "get_matching_line_multigrid", "Get closest matching line & fraction"
        )
        self.profiler.start("aggregate__lines_multigrid", 3)

        #        # Performance for lines below
        #        # ----------
        #        #
        #        # on test case: 6.5k lines x 18.6k grid length
        #        # normal: ~ 36 ms  called 9 times
        #        # with @jit : ~ 200 ms called 9 times (worse!)

        # sum all lines :

        # Indices : (e.g. with examples for a line centered on 2325 cm-1, HWHM = 25cm-1)
        # I_low_in_left: lower wavenumber limit of the line, left grid point (e.g 2300 cm-1)
        # I_low_in_right: lower wavenumber limit of the line, right grid point (e.g 2300.01 cm-1)
        # I_high_in_left: higher wavenumber limit of the line, left grid point (e.g. 2350 cm-1)
        # I_high_in_right: higher wavenumber limit of the line, right grid point (e.g. 2350.01 cm-1)
        I_low_in_left = idcenter_left - iwbroad_half + ioffset
        I_low_in_right = idcenter_right - iwbroad_half + ioffset
        I_high_in_left = I_low_in_left + 2 * iwbroad_half
        I_high_in_right = I_low_in_right + 2 * iwbroad_half
        # Indices specific for multigrids with hollow-lineshapes (e.g. 10 cm-1 hollow zone centered around 25 cm-1):
        # I_low_nearest_left: start on the hollow zone on the lower wavenumber limit of the line, left grid point (e.g 2315 cm-1)
        # I_low_nearest_right: start on the hollow zone on the lower wavenumber limit of the line, right grid point (e.g 2315.01 cm-1)
        # I_high_nearest_left : end of the hollow zone on the higher wavenumber limit of the line, left grid point (e.g 2335 cm-1)
        # I_high_nearest_right : end of the hollow zone on the higher wavenumber limit of the line, right grid point (e.g 2335.01 cm-1)
        I_low_nearest_left = idcenter_left - ihollow_center + ioffset
        I_high_nearest_left = I_low_nearest_left + 2 * ihollow_center
        I_low_nearest_right = idcenter_right - ihollow_center + ioffset
        I_high_nearest_right = I_low_nearest_right + 2 * ihollow_center
        if gridnb == 0:  # prevent center point from being counted twice :
            I_low_nearest_left -= 1
            I_low_nearest_right -= 1

        from radis.misc.arrays import aggregate_at_indices_hollow

        sumoflines_calc = aggregate_at_indices_hollow(
            sumoflines_calc,
            I_low_in_left,
            I_low_in_right,
            I_high_in_left,
            I_high_in_right,
            I_low_nearest_left,
            I_high_nearest_left,
            I_low_nearest_right,
            I_high_nearest_right,
            profile_S.T,
            frac_left,
            frac_right,
        )

        def fix_boundary_effects(
            sumoflines_calc, profile_S_T, frac_left, frac_right, wstep_correction
        ):
            """
            Fix boundary effects for hollow ranges :
            Fix linear interpolation effect, and add all of the linestrength
            to the boundary
            Model used : rather than distribute linearly over W, W+wstep with fractions fr_left, fr_right,
            we distribute over W, W+"wstep_narrower_grid" with fractions fr_left', fr_right'
            ::

                fr_left' = fr_left  * "wstep_narrower_grid"/wstep
                fr_right' = fr_right * "wstep_narrower_grid"/wstep

            Vectorized with np.add.at (same result as the previous per-line loop,
            but ~100x faster for large line lists).
            """
            B = profile_S_T.shape[1]
            center = B // 2
            c_minus = profile_S_T[:, max(center - 1, 0)]
            c_0 = profile_S_T[:, center]
            # guard tiny kernels (B < 3): the center+1 term does not exist
            c_plus = (
                profile_S_T[:, center + 1]
                if center + 1 < B
                else np.zeros(len(profile_S_T))
            )
            np.add.at(
                sumoflines_calc,
                I_low_nearest_left + 1,
                -(frac_right * c_minus * wstep_correction),
            )
            np.add.at(
                sumoflines_calc,
                I_low_nearest_left,
                frac_right * c_minus * wstep_correction,
            )
            np.add.at(
                sumoflines_calc,
                I_high_nearest_left + 1,
                -(frac_right * c_0 + frac_left * c_plus * wstep_correction),
            )
            np.add.at(
                sumoflines_calc,
                I_high_nearest_left + 2,
                frac_right * c_0 + frac_left * c_plus * wstep_correction,
            )
            return sumoflines_calc

        if gridnb > 0:
            wstep_correction = (wstep - self._wstep_multigrid[gridnb - 1]) / wstep
            sumoflines_calc = fix_boundary_effects(
                sumoflines_calc, profile_S.T, frac_left, frac_right, wstep_correction
            )

        self.profiler.stop("aggregate__lines_multigrid", "Aggregate lines")

        # Get valid range (discard wings of line profiles)
        sumoflines_calc = sumoflines_calc[ioffset:-ioffset]
        assert len(sumoflines_calc) == len(wavenumber_calc)
        # Get valid range (discard neighbour lines)
        sumoflines = sumoflines_calc[woutrange[0] : woutrange[1]]

        assert len(wavenumber) == len(sumoflines)
        return wavenumber, sumoflines

    def _get_indices(self, arr_i, axis):
        pos = np.interp(arr_i, axis, np.arange(axis.size))
        index = pos.astype(np.int32)
        return index, index + 1, pos - index

    def _apply_lineshape_LDM(
        self,
        broadened_param,
        line_profile_LDM,
        shifted_wavenum,
        wL,
        wG,
        wL_dat,
        wG_dat,
        optimization,
        wavenumber_group=None,
    ):
        """Multiply `broadened_param` by `line_profile` and project it on the
        correct wavelength given by `shifted_wavenum`

        Parameters
        ----------
        broadened_param: pandas Series (or numpy array)   [size N = number of lines]
            Series to apply lineshape to. Typically linestrength `S` for absorption,
            or `nu * A / 4pi * DeltaE` for emission
        line_profile_LDM:  dict
            dict of line profiles ::

                lineshape = line_profile_LDM[gaussian_index][lorentzian_index]

            If ``self.params.broadening_method == 'fft'``, templates are given
            in Fourier space.
        shifted_wavenum: (cm-1)     pandas Series (size N = number of lines)
            center wavelength (used to project broadened lineshapes )
        wL: array       (size DL)
            array of all Lorentzian widths in LDM
        wG: array       (size DG)
            array of all Gaussian widths in LDM
        wL_dat: array    (size N)
            FWHM of all lines. Used to lookup the LDM
        wG_dat: array    (size N)
            FWHM of all lines. Used to lookup the LDM
        optimization :
            if ``"min-RMS"`` weights optimized by analytical minimization of the RMS-error.
            Otherwise, weights equal to their relative position in the grid.

        Other Parameters
        ----------------
        wavenumber_group: (int, int), or ``None``
            in sparse wavenumber mode; wavenumber grid & group to apply these lines on.
            If ``None``, use full range.


        Returns
        -------
        sumoflines: array (size W  = size of output wavenumbers)
            sum of (broadened_param x line_profile)

        Notes
        -----
        Units change during convolution::

            [sumoflines] = [broadened_param] * cm

        Reference
        ---------
        LDM implemented based on a code snippet from D.v.d.Bekerom.
        See: https://github.com/radis/radis/issues/37

        See Also
        --------
        :py:meth:`~radis.lbl.broadening.BroadenFactory._calc_lineshape_LDM`
        """

        self.profiler.start("LDM_Initialized_vectors", 3)
        # Get spectrum range
        wavenumber = self.wavenumber  # get vector of wavenumbers (shape W)
        wavenumber_calc = self.wavenumber_calc
        woutrange = self.woutrange
        wstep = self.params.wstep
        truncation = self.params.truncation
        if wavenumber_group is not None:
            # select wavenumber grid and group
            gridnb, groupnb = wavenumber_group
            if groupnb == "all":  # deal with all discontinued groups together
                wavenumber = np.hstack(wavenumber[gridnb])
                wavenumber_calc = np.hstack(
                    wavenumber_calc[gridnb]
                )  # TODO : Check it's ok when using neighbour_lines
                if self.params.neighbour_lines != 0:
                    raise NotImplementedError
                # woutrange = (woutrange[gridnb][0], sum(woutrange[gridnb]))  # TODO : Check it's ok when using neighbour_lines
            else:
                wavenumber = wavenumber[gridnb][groupnb]
                wavenumber_calc = wavenumber_calc[gridnb][groupnb]
                woutrange = woutrange[gridnb][groupnb]
            wstep = self._wstep_multigrid[gridnb]
            truncation = self._truncation_multigrid[gridnb]

        broadening_method = self.params.broadening_method

        # Get add-at method

        # before v0.15 with Cython
        # ... 1. allow user to use non-cython method (useful for tests ?)
        # ... 2. write in the Spectrum object whether Cython was used or not
        # ...    (either because deactivated, or because not installed)
        # if self.use_cython and add_at != numpy_add_at:
        #     _add_at = add_at
        #     self.misc.add_at_used = "cython"
        # else:
        #     _add_at = numpy_add_at
        #     self.misc.add_at_used = "numpy"

        # after v0.15 without Cython
        _add_at = numpy_add_at
        self.misc.add_at_used = "numpy"

        # Vectorize the chunk of lines
        S = broadened_param

        # ---------------------------
        # Apply line profile

        self.profiler.stop("LDM_Initialized_vectors", "Initialized vectors")
        self.profiler.start("LDM_closest_matching_line", 3)
        # ... First get closest matching spectral point  (on the left, and on the right)
        #         ... @dev: np.interp about 30% - 50% faster than np.searchsorted

        # LDM : Next calculate how the line is distributed over the 2x2x2 bins.
        ki0, ki1, tvi = self._get_indices(shifted_wavenum, wavenumber_calc)

        # wG_dat / wL_dat are already numpy arrays (see above)
        li0, li1, tGi = self._get_indices(np.log(wG_dat), np.log(wG))
        mi0, mi1, tLi = self._get_indices(np.log(wL_dat), np.log(wL))
        # Next assign simple weights:
        if optimization == "min-RMS":

            dv = wstep
            dxvGi = dv / wG_dat
            dxG = self.params.dxG  # LDM user params
            dxL = self.params.dxL  # LDM user params

            C1_GG = ((6 * np.pi - 16) / (15 * np.pi - 32)) ** (1 / 1.50)
            C1_LG = ((6 * np.pi - 16) / 3 * (np.log(2) / (2 * np.pi)) ** 0.5) ** (
                1 / 2.25
            )
            C2_GG = (2 * np.log(2) / 15) ** (1 / 1.50)
            C2_LG = ((2 * np.log(2)) ** 2 / 15) ** (1 / 2.25)

            alpha_i = wL_dat / wG_dat

            R_Gv = 8 * np.log(2)
            R_GG = 2 - 1 / (C1_GG + C2_GG * alpha_i ** (2 / 1.50)) ** 1.50
            R_GL = -2 * np.log(2) * alpha_i**2

            R_LL = 1
            R_LG = (
                1
                / (C1_LG * alpha_i ** (1 / 2.25) + C2_LG * alpha_i ** (4 / 2.25))
                ** 2.25
            )

            # Add correction terms:
            avi = tvi

            aGi = tGi + (
                R_Gv * tvi * (tvi - 1) * dxvGi**2
                + R_GG * tGi * (tGi - 1) * dxG**2
                + R_GL * tLi * (tLi - 1) * dxL**2
            ) / (2 * dxG)

            aLi = tLi + (
                R_LG * tGi * (tGi - 1) * dxG**2 + R_LL * tLi * (tLi - 1) * dxL**2
            ) / (2 * dxL)

        else:
            # Simple weights:
            avi = tvi
            aGi = tGi
            aLi = tLi

        # ... fractions on LDM grid
        awV00 = (1 - aGi) * (1 - aLi)
        awV01 = (1 - aGi) * aLi
        awV10 = aGi * (1 - aLi)
        awV11 = aGi * aLi

        Iv0 = S * (1 - avi)
        Iv1 = S * avi

        self.profiler.stop(
            "LDM_closest_matching_line", "Get closest matching line & fraction"
        )
        self.profiler.start("LDM_Distribute_lines", 3)
        # ... Initialize array on which to distribute the lineshapes
        sparse_ldm_enabled = self._sparse_ldm_enabled()
        if broadening_method in ["voigt_poly", "convolve"]:
            if sparse_ldm_enabled:
                # LDM is constructed in a sparse-way later
                pass
            else:
                LDM = np.zeros((len(wavenumber_calc) + 2, len(wG), len(wL)))
                # +2 to allocate one empty grid point on each side : case where a line is on the boundary
                ki0 += 1
                ki1 += 1
        elif broadening_method == "fft":
            if sparse_ldm_enabled:
                if self.verbose >= 2:
                    print(
                        "SPARSE optimization not implemented with 'fft' mode. Use 'voigt_poly' for analytical voigt_poly, or radis.config['SPARSE_WAVERANGE'] = False"
                    )
            LDM = np.zeros(
                (
                    2 * len(wavenumber_calc),  # TO-DO: Add  + self.misc.zero_padding
                    len(wG),
                    len(wL),
                )
            )
        else:
            raise NotImplementedError(broadening_method)

        # Distribute all line intensities on the 2x2x2 bins.
        if broadening_method in ["voigt_poly", "convolve"] and sparse_ldm_enabled:

            import pandas as pd

            df = pd.DataFrame(
                {
                    "ki0": ki0,
                    "li0": li0,
                    "li1": li1,
                    "mi0": mi0,
                    "mi1": mi1,
                    "Iv0": Iv0,
                    "Iv1": Iv1,
                    "awV00": awV00,
                    "awV01": awV01,
                    "awV10": awV10,
                    "awV11": awV11,
                },
                copy=False,
            )

            def get_non_zero_wranges(groupby_parameters, max_range, intensity_weight):
                """Get coordinates of non-zero wave ranges for all lines
                that share the same ``groupby_parameters``

                Parameters
                ----------
                groupby_parameters: str
                max_range: int

                Examples
                --------
                ::
                    LDM_ranges_00 = get_non_zero_wranges(groupby_parameters=["li0", "mi0"], max_range=len(wavenumber_calc))
                """
                # EP 31/10/21: the for loop over df.groupby is the current bottleneck
                # (not even the sparse_add_at function !)
                dgb = df.groupby(groupby_parameters, sort=False)
                LDM_ranges = {}
                LDM_reduced = {}
                for groupby_param, group in dgb:
                    truncation_pts = int(truncation // wstep)
                    # note: truncation can be unique for each point of the LDM basis
                    # (allow to have line-dependant truncation, at least as all
                    # lines with same truncation are grouped together in the LDM basis)

                    ki0 = group.ki0.values
                    Iv0 = group.Iv0.values
                    Iv1 = group.Iv1.values
                    weight = group[intensity_weight].values

                    # build the list of non-empty ranges for all lines with this lineshape :
                    ranges, I = sparse_add_at(
                        ki0, Iv0, Iv1, weight, max_range, truncation_pts
                    )

                    LDM_ranges[groupby_param] = ranges

                    # generate reduced array:
                    b = boolean_array_from_ranges(ranges, len(I))
                    I_reduced = I[b]
                    LDM_reduced[groupby_param] = I_reduced

                return LDM_ranges, LDM_reduced

            w = wavenumber_calc

            LDM_ranges_00, LDM_reduced_00 = get_non_zero_wranges(
                groupby_parameters=["li0", "mi0"],
                max_range=len(w),
                intensity_weight="awV00",
            )
            LDM_ranges_01, LDM_reduced_01 = get_non_zero_wranges(
                groupby_parameters=["li0", "mi1"],
                max_range=len(w),
                intensity_weight="awV01",
            )
            LDM_ranges_10, LDM_reduced_10 = get_non_zero_wranges(
                groupby_parameters=["li1", "mi0"],
                max_range=len(w),
                intensity_weight="awV10",
            )
            LDM_ranges_11, LDM_reduced_11 = get_non_zero_wranges(
                groupby_parameters=["li1", "mi1"],
                max_range=len(w),
                intensity_weight="awV11",
            )

            # Combine all LDM ranges:
            all_keys = (
                set(LDM_ranges_00.keys())
                | set(LDM_ranges_01.keys())
                | set(LDM_ranges_10.keys())
                | set(LDM_ranges_11.keys())
            )
            LDM_ranges = {}
            LDM_reduced = {}
            #  (note : could be made faster by combining the ranges directly, rather than generating the boolean arrays?)
            for param in all_keys:
                b = np.zeros(len(w), dtype=bool)
                I = np.zeros(len(w))
                if param in LDM_ranges_00:
                    bi = boolean_array_from_ranges(LDM_ranges_00[param], len(w))
                    I[bi] += LDM_reduced_00[param]
                    b += bi
                if param in LDM_ranges_01:
                    bi = boolean_array_from_ranges(LDM_ranges_01[param], len(w))
                    I[bi] += LDM_reduced_01[param]
                    b += bi
                if param in LDM_ranges_10:
                    bi = boolean_array_from_ranges(LDM_ranges_10[param], len(w))
                    I[bi] += LDM_reduced_10[param]
                    b += bi
                if param in LDM_ranges_11:
                    bi = boolean_array_from_ranges(LDM_ranges_11[param], len(w))
                    I[bi] += LDM_reduced_11[param]
                    b += bi

                # Sparse storage (coordinates & non-zeros ranges) :
                if b.any():
                    LDM_ranges[param] = non_zero_ranges_in_array(b)
                    LDM_reduced[param] = I[b]

        else:
            _add_at(LDM, ki0, li0, mi0, Iv0 * awV00)
            _add_at(LDM, ki0, li0, mi1, Iv0 * awV01)
            _add_at(LDM, ki0, li1, mi0, Iv0 * awV10)
            _add_at(LDM, ki0, li1, mi1, Iv0 * awV11)
            _add_at(LDM, ki1, li0, mi0, Iv1 * awV00)
            _add_at(LDM, ki1, li0, mi1, Iv1 * awV01)
            _add_at(LDM, ki1, li1, mi0, Iv1 * awV10)
            _add_at(LDM, ki1, li1, mi1, Iv1 * awV11)

            if broadening_method in ["voigt_poly", "convolve"]:
                LDM = LDM[1:-1, :, :]
                # 1:-1 to remove the empty grid point on each side

        # All lines within each bins are convolved with the same lineshape.
        # Let's do it:

        self.profiler.stop("LDM_Distribute_lines", "Distribute lines over LDM")
        self.profiler.start("LDM_convolve", 3)

        # For each value from the LDM, retrieve the lineshape and convolve all
        # corresponding lines with it before summing.
        if broadening_method in ["voigt_poly", "convolve"]:

            from scipy.signal import oaconvolve

            # ... Initialize array on which to distribute the lineshapes
            sumoflines_calc = zeros_like(wavenumber_calc)

            for l in range(len(wG)):
                for m in range(len(wL)):
                    lineshape = line_profile_LDM[l][m]

                    if sparse_ldm_enabled:
                        if (l, m) in LDM_ranges.keys():
                            mask = boolean_array_from_ranges(
                                LDM_ranges[(l, m)], len(sumoflines_calc)
                            )
                            sumoflines_calc[mask] += oaconvolve(
                                LDM_reduced[(l, m)], lineshape, "same"
                            )
                    else:
                        sumoflines_calc += oaconvolve(LDM[:, l, m], lineshape, "same")

        elif broadening_method == "fft":
            # ... Initialize array in FT space
            Ildm_FT = 1j * np.zeros(len(line_profile_LDM[0][0]))
            for l in range(len(wG)):
                for m in range(len(wL)):
                    lineshape_FT = line_profile_LDM[l][m]
                    Ildm_FT += np.fft.rfft(LDM[:, l, m]) * lineshape_FT
            # Back in real space:
            sumoflines_calc = np.fft.irfft(Ildm_FT)[: len(wavenumber_calc)]
            sumoflines_calc /= wstep

        else:
            raise NotImplementedError(broadening_method)

        self.profiler.stop("LDM_convolve", "Convolve and sum on spectral range")
        # Get valid range (discard wings)
        if wavenumber_group is not None and wavenumber_group[1] == "all":
            if self.params.neighbour_lines != 0:
                raise NotImplementedError
            sumoflines = sumoflines_calc
        else:
            sumoflines = sumoflines_calc[woutrange[0] : woutrange[1]]

        assert len(wavenumber) == len(sumoflines)
        return wavenumber, sumoflines

    def _broaden_lines(self, df, wavenumber_group=None):
        """Divide over chunks not to process to many lines in memory at the
        same time (note that this is not where the parallelisation is done: all
        lines are processed on the same core. )

        Parameters
        ----------
        self: Factory
            contains the ``self.misc.chunksize`` parameter
            contains the ``self.params.optimization`` parameter
        df: DataFrame
            line dataframe
        wavenumber_group: (int, int), or ``None``
            in sparse wavenumber mode; wavenumber grid & group to apply these lines on.
            If ``None``, use full range.

        Examples
        ----------
        ::

            s = calc_spectrum(
                2135,
                2170,
                molecule="CO",
                isotope="1",
                pressure=3,
                Tgas=2000,
                mole_fraction=0.1,
                path_length=1,
                databank="hitemp",
                name="Chunksize=1e7",
                chunksize=1e7,
                optimization = "min-RMS",
            )

        Alternatively, you can also initialize a SpectrumFactory object and
        include chunksize, as follows::

            sf = SpectrumFactory(
                wavelength_min=4000,
                wavelength_max=4500,
                cutoff=1e-27,
                pressure=1,
                isotope="1,2",
                truncation=5,
                neighbour_lines=5,
                path_length=0.1,
                mole_fraction=1e-3,
                medium="vacuum",
                optimization=None,
                chunksize=1e7,
                wstep=0.001,
                verbose=False,
            )
            sf.load_databank("HITEMP-CO")

        To plot::

            s.plot("abscoeff")
            plt.show()

        To iterate over the entire dataframe at once (not recommended for large molecules
        unless you have large RAM), just pass chunksize = None

        """
        # --------------------------

        # Reactivate warnings
        reset_warnings(self.warnings)

        # Init arrays
        wavenumber = self.wavenumber
        wavenumber_calc = self.wavenumber_calc
        if wavenumber_group is not None:
            gridnb, groupnb = wavenumber_group
            if groupnb == "all":  # deal with all discontinued groups together
                wavenumber = np.hstack(wavenumber[gridnb])
                wavenumber_calc = np.hstack(
                    wavenumber_calc[gridnb]
                )  # TODO : Check it's ok
            else:
                wavenumber = wavenumber[gridnb][groupnb]
                wavenumber_calc = wavenumber_calc[gridnb][groupnb]

        # Get number of groups for memory splitting
        chunksize = self.misc.chunksize
        # Get which optimization method to use:
        optimization = self.params.optimization

        if self.misc.zero_padding < 0 or self.misc.zero_padding > len(wavenumber_calc):
            self.misc.zero_padding = len(wavenumber_calc)

        try:
            if chunksize is None:
                # Deal with all lines directly (usually faster)
                if optimization is None:

                    # printing estimated time
                    if (
                        self.verbose >= 2 and wavenumber_group is None
                    ):  # does not work if using an adaptative grid with wavenumber groups
                        estimated_time = self.predict_time()
                        print(
                            f"Estimated time for calculating broadening: {estimated_time:.2f}s on 1 CPU"
                        )

                    line_profile = self._calc_lineshape(
                        df, wavenumber_group=wavenumber_group
                    )
                    # usually the bottleneck :
                    if wavenumber_group is None:
                        wavenumber, abscoeff = self._apply_lineshape(
                            _as_1d_numpy(df.S), line_profile, _as_1d_numpy(df.shiftwav)
                        )
                    else:
                        wavenumber, abscoeff = self._apply_lineshape_multigrid(
                            _as_1d_numpy(df.S),
                            line_profile,
                            _as_1d_numpy(df.shiftwav),
                            wavenumber_group,
                        )
                elif optimization in ("simple", "min-RMS"):
                    self.reftracker.add(doi["DIT-2020"], "algorithm")
                    (
                        line_profile_LDM,
                        wL,
                        wG,
                        wL_dat,
                        wG_dat,
                    ) = self._calc_lineshape_LDM(df, wavenumber_group=wavenumber_group)

                    # printing estimated time
                    if self.verbose >= 2:
                        estimated_time = self.predict_time()
                        print(
                            f"Estimated time for calculating broadening: {estimated_time:.2f}s on 1 CPU"
                        )

                    wavenumber, abscoeff = self._apply_lineshape_LDM(
                        _as_1d_numpy(df.S),
                        line_profile_LDM,
                        _as_1d_numpy(df.shiftwav),
                        wL,
                        wG,
                        wL_dat,
                        wG_dat,
                        self.params.optimization,
                        wavenumber_group,
                    )
                else:
                    raise ValueError(
                        f"Unexpected value for optimization: {optimization}"
                    )

            elif is_float(chunksize):
                # Cut lines in smaller bits for better memory handling
                N = int(len(df) * len(wavenumber) / chunksize) + 1
                # Too big may be faster but overload memory.
                # See Performance for more information

                # Raise performance warning if the chunks are bigger
                # than the number of lines.
                if N >= len(df):
                    self.warn(
                        "We suggest increasing chunksize to"
                        + f" {10000 * len(wavenumber):.1e} - {100000 * len(wavenumber):.1e}"
                        + " to speed up calculations. Currently, there are more chunks"
                        + f" ({N:.3e}) than lines ({len(df):.3e})."
                        + " Hence, calculation times will be extremely slow, since broadening will be"
                        + " calculated using only one line per iteration. Ideally, 10,000 - 100,000"
                        + " lines per chunk are recommended.",
                        "PerformanceWarning",
                    )

                abscoeff = zeros_like(wavenumber)
                pb = ProgressBar(N, active=self.verbose)

                if optimization is None:

                    # printing estimated time
                    if self.verbose >= 2:
                        estimated_time = self.predict_time()
                        print(
                            f"Estimated time for calculating broadening: {estimated_time:.2f}s on 1 CPU"
                        )

                    # Cut lines in smaller bits for better memory handling
                    if self.dataframe_type == "pandas":
                        df = df.groupby(arange(len(df)) % N)
                    elif self.dataframe_type == "vaex":
                        # idx is added to as vaex don't have index column . Then df is divided into chunks
                        df["idx"] = vaex.vrange(0, len(df)) % N
                        df = df.groupby(df.idx)

                    for i, (_, dg) in enumerate(df):
                        line_profile = self._calc_lineshape(
                            dg, wavenumber_group=wavenumber_group
                        )
                        # usually the bottleneck :
                        if wavenumber_group is None:
                            wavenumber, absorption = self._apply_lineshape(
                                _as_1d_numpy(dg.S),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                            )
                        else:
                            wavenumber, absorption = self._apply_lineshape_multigrid(
                                _as_1d_numpy(dg.S),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                                wavenumber_group,
                            )
                        abscoeff += absorption
                        pb.update(i)
                    pb.done()

                elif optimization in ("simple", "min-RMS"):

                    self.reftracker.add(doi["DIT-2020"], "algorithm")
                    # Iterating over the chunks of the line database
                    # Using DIT Algorithm calculations for optimized loops

                    # Cut lines in smaller bits for better memory handlin
                    if self.dataframe_type == "pandas":
                        df = df.groupby(arange(len(df)) % N)
                    elif self.dataframe_type == "vaex":
                        # idx is added to as vaex don't have index column . Then df is divided into chunks
                        df["idx"] = vaex.vrange(0, len(df)) % N
                        df = df.groupby(df.idx)

                    for i, (_, dg) in enumerate(df):
                        (
                            line_profile_LDM,
                            wL_i,
                            wG_i,
                            wL_dat_i,
                            wG_dat_i,
                        ) = self._calc_lineshape_LDM(
                            dg, wavenumber_group=wavenumber_group
                        )
                        wavenumber, absorption = self._apply_lineshape_LDM(
                            _as_1d_numpy(dg.S),
                            line_profile_LDM,
                            _as_1d_numpy(dg.shiftwav),
                            wL_i,
                            wG_i,
                            wL_dat_i,
                            wG_dat_i,
                            self.params.optimization,
                            wavenumber_group,
                        )
                        abscoeff += absorption
                        pb.update(i)
                    pb.done()
                else:
                    raise ValueError(
                        f"Unexpected value for optimization: {optimization}"
                    )

            else:
                raise ValueError(f"Unexpected value for chunksize: {chunksize}")

        except MemoryError as err:
            raise MemoryError(
                f"Too many lines*wavepoints (see details above). Try to use or reduce the "
                f"chunksize parameter (current={chunksize}"
                f"{f' so chunksize={len(df) * len(wavenumber):.3e} lines*wavepoints was used. ' if chunksize is None else ''})"
            ) from err

        assert len(wavenumber) == len(abscoeff)
        return wavenumber, abscoeff

    def _broaden_lines_noneq(self, df, wavenumber_group=None):
        """Divide over chunks not to process to many lines in memory at the
        same time (note that this is not where the parallelisation is done: all
        lines are processed on the same core)

        Parameters
        ----------
        df: DataFrame
            line dataframe

        Other Parameters
        ----------------
        wavenumber_group: (int, int), or ``None``
            in sparse wavenumber mode; wavenumber grid & group to apply these lines on.
            If ``None``, use full range.


        See _calc_lineshape for more information
        """

        # Reactivate warnings
        reset_warnings(self.warnings)

        # --------------------------

        # Init arrays
        wavenumber = self.wavenumber
        wavenumber_calc = self.wavenumber_calc
        if wavenumber_group is not None:
            gridnb, groupnb = wavenumber_group
            wavenumber = wavenumber[gridnb][groupnb]
            wavenumber_calc = wavenumber_calc[gridnb][groupnb]

        # Get number of groups for memory splitting
        chunksize = self.misc.chunksize
        # Get which optimization method to use:
        optimization = self.params.optimization

        try:
            if optimization in ("simple", "min-RMS"):
                self.reftracker.add(doi["DIT-2020"], "algorithm")
                # Use LDM

                if self.misc.zero_padding < 0 or self.misc.zero_padding > len(
                    wavenumber_calc
                ):
                    self.misc.zero_padding = len(wavenumber_calc)

                line_profile_LDM, wL, wG, wL_dat, wG_dat = self._calc_lineshape_LDM(
                    df, wavenumber_group=wavenumber_group
                )
                # printing estimated time
                if self.verbose >= 2:
                    estimated_time = self.predict_time()
                    print(
                        f"Estimated time for calculating broadening: {estimated_time:.2f}s on 1 CPU"
                    )
                wavenumber, abscoeff = self._apply_lineshape_LDM(
                    _as_1d_numpy(df.S),
                    line_profile_LDM,
                    _as_1d_numpy(df.shiftwav),
                    wL,
                    wG,
                    wL_dat,
                    wG_dat,
                    optimization,
                    wavenumber_group,
                )
                _, emisscoeff = self._apply_lineshape_LDM(
                    _as_1d_numpy(df.Ei),
                    line_profile_LDM,
                    _as_1d_numpy(df.shiftwav),
                    wL,
                    wG,
                    wL_dat,
                    wG_dat,
                    optimization,
                    wavenumber_group,
                )
                # Note @dev: typical results is:
                # >>> abscoeff:
                # ... Precomputed LDM lineshapes in 0.0s
                # ... Initialized vectors in 0.0s
                # ... Get closest matching line & fraction in 0.3s
                # ... Distribute lines over LDM 2.1s
                # ... Convolve and sum on spectral range 0.4s
                # >>> emisscoeff
                # ... Initialized vectors in 0.0s
                # ... Get closest matching line & fraction in 0.2s
                # ... Distribute lines over LDM 2.1s
                # ... Convolve and sum on spectral range 0.3s
                # @EP: #performance.
                # unlike in the non LDM case, the nonequilibrium case here is ~2x
                # the equilibrium case: only the closest matching line is common to the
                # absorption & emission steps. The bottleneck is the distribution
                # of the line over the LDM, which has to be done for both abscoeff & emisscoeff.

            elif optimization is None:
                # printing estimated time
                if self.verbose >= 2:
                    estimated_time = self.predict_time()
                    print(
                        f"Estimated time for calculating broadening: {estimated_time:.2f}s on 1 CPU"
                    )
                if chunksize is None:
                    # Deal with all lines directly (usually faster)
                    line_profile = self._calc_lineshape(
                        df, wavenumber_group=wavenumber_group
                    )
                    # usually the bottleneck :
                    if wavenumber_group is None:
                        wavenumber, abscoeff = self._apply_lineshape(
                            _as_1d_numpy(df.S), line_profile, _as_1d_numpy(df.shiftwav)
                        )
                        _, emisscoeff = self._apply_lineshape(
                            _as_1d_numpy(df.Ei), line_profile, _as_1d_numpy(df.shiftwav)
                        )
                    else:
                        wavenumber, abscoeff = self._apply_lineshape_multigrid(
                            _as_1d_numpy(df.S),
                            line_profile,
                            _as_1d_numpy(df.shiftwav),
                            wavenumber_group,
                        )
                        _, emisscoeff = self._apply_lineshape_multigrid(
                            _as_1d_numpy(df.Ei),
                            line_profile,
                            _as_1d_numpy(df.shiftwav),
                            wavenumber_group,
                        )

                elif is_float(chunksize):
                    # Cut lines in smaller bits for better memory handling

                    # Get size of numpy array for vectorialization
                    N = int(len(df) * len(wavenumber) / chunksize) + 1
                    # Too big may be faster but overload memory.
                    # See Performance for more information

                    abscoeff = zeros_like(wavenumber)
                    emisscoeff = zeros_like(wavenumber)

                    pb = ProgressBar(N, active=self.verbose)
                    for i, (_, dg) in enumerate(df.groupby(arange(len(df)) % N)):
                        line_profile = self._calc_lineshape(dg, wavenumber_group)
                        if wavenumber_group is None:
                            wavenumber, absorption = self._apply_lineshape(
                                _as_1d_numpy(dg.S),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                            )
                            _, emission = self._apply_lineshape(
                                _as_1d_numpy(dg.Ei),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                            )
                        else:
                            wavenumber, absorption = self._apply_lineshape_multigrid(
                                _as_1d_numpy(dg.S),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                                wavenumber_group,
                            )
                            _, emission = self._apply_lineshape_multigrid(
                                _as_1d_numpy(dg.Ei),
                                line_profile,
                                _as_1d_numpy(dg.shiftwav),
                                wavenumber_group,
                            )
                        abscoeff += absorption  #
                        emisscoeff += emission
                        pb.update(i)
                    pb.done()

                else:
                    raise ValueError(f"Unexpected value for chunksize: {chunksize}")

            else:
                raise ValueError(f"Unexpected value for optimization: {optimization}")

        except MemoryError as err:
            raise MemoryError(
                f"Too many lines*wavepoints (see details above). Try to use or reduce the "
                f"chunksize parameter (current={chunksize}"
                f"{f' so {len(df) * len(wavenumber):.3e} lines*wavepoints was used' if chunksize is None else ''})"
            ) from err

        return wavenumber, abscoeff, emisscoeff

    # %% Generate absorption profile which includes linebroadening factors

    def _interpolate_and_sum_multisparsegrid(
        self, wavenumber, abscoeff, regular_output_grid=True
    ):
        """Interpolate abscoeff arrays to a common grid.

        Parameters
        ----------
        wavenumber : list of list of arrays
            List of wavenumber arrays for each group in each grid.
        abscoeff : list of list of arrays
            List of absorption coefficient arrays for each group in each grid.

        Other Parameters
        ----------------
        regular_output_grid: bool
            if ``True``, output grid is regularly spaced. Else, the output
            wavenumber grid is adaptative : the narrowest grid is used for each
            spectral range. An adaptative grid saves disk space and is recommended
            for very large spectral ranges, however a regular grid is required
            to apply an experimental slit function.
            Note that regularizing the grid is possible a posteriori
            using the Spectrum :py:meth:`~radis.spectrum.spectrum.Spectrum.resample`
            method.
            Default ``False``

        Returns
        -------
        tuple of arrays
            Tuple containing the common wavenumber grid and the interpolated
            absorption coefficient arrays for each grid.
        """

        if regular_output_grid:
            from radis.lbl.factory import _generate_wavenumber_range

            w_common, _, _ = _generate_wavenumber_range(
                self.input.wavenum_min,
                self.input.wavenum_max,
                self.params.wstep,
                self.params.neighbour_lines,
            )
            # snap to the wstep lattice: arange() accumulates floating-point
            # noise that depends on wavenum_min, so two calculations over
            # different ranges would otherwise produce grids that differ in
            # the last bits (breaking comparisons and block-edge masks)
            w_common = np.round(w_common / self.params.wstep) * self.params.wstep
            # Create a common grid by interpolating the absorption coefficient
            # arrays to a set of wavenumber values that are evenly spaced between the
            # minimum and maximum wavenumber values

            # Get index of wavenumber groups in the common wavenumber array (will be used as a mask below to accelerate performances)
            range_start_end = (
                []
            )  # (wavenumber_group_#1_start, wn#1_end, wn#2_start, wn#2_end, etc.)
            for i in range(len(wavenumber)):
                for j in range(len(wavenumber[i])):
                    range_start_end.append(wavenumber[i][j][0])
                    range_start_end.append(wavenumber[i][j][-1])
            id_start_end = np.searchsorted(
                w_common, range_start_end
            )  # @dev 1 single search is faster than many during the loop

            abscoeff_common = []
            k = 0
            # Loop over all grids :
            for i in range(len(wavenumber)):
                abscoeff_grid = np.zeros_like(w_common)
                # Loop over all groups:
                for j in range(len(wavenumber[i])):
                    imin, imax = id_start_end[k : k + 2]
                    # widen the mask by one grid point on each side: block edges
                    # and the common grid carry floating-point noise, so a
                    # common point sitting exactly on a block edge must not be
                    # missed (_interp_block gives 0 outside the block, so
                    # widening is safe - neighbouring blocks cover those points)
                    imin = max(0, imin - 1)
                    imax = min(len(w_common) - 1, imax + 1)
                    abscoeff_grid[imin : imax + 1] += _interp_block(
                        w_common[imin : imax + 1],
                        wavenumber[i][j],
                        abscoeff[i][j],
                    )
                    k += 2
                abscoeff_common.append(abscoeff_grid)

            # HACK STOP POINT For RADIS Community paper. Plot different abscoeff for all grids:
            if False:
                import matplotlib.pyplot as plt

                from radis.tools.plot_tools import add_ruler

                fig = plt.figure()
                add_ruler(fig)
                plt.xlabel("Wavenumber (cm-1")
                plt.ylabel("Abscoeff")
                for j, (wavenumber_j, abscoeff_j) in enumerate(
                    zip(wavenumber, abscoeff)
                ):
                    plt.plot(
                        np.hstack(wavenumber_j),
                        np.hstack(abscoeff_j),
                        "-o",
                        ms=4,
                        label=f"Grid {j}",
                    )
                # plt.legend()
                plt.yscale("log")
                plt.xlim((4179.499119875524, 4191.051825655655))
                plt.plot(
                    w_common,
                    np.sum(abscoeff_common, axis=0),
                    "-",
                    color="lightgrey",
                    lw=3,
                    zorder=-1,
                    label="Sum",
                )
                plt.legend()

            # Computed accuracy criterion for the multi-grid stitching, run
            # once per spectrum. Written by AI: multi-grid accuracy warning
            # (dedup via self._warned_multigrid_accuracy, reset in
            # _reinitialize). The junction/interpolation error of the
            # multi grid (PR #788) does not show up in the integrated flux
            # (it is conserved by construction), so we monitor three
            # orthogonal, cheap signals computed from the already-computed
            # arrays:
            #
            # 1. flux conservation between the per-grid native results and
            #    the summed common grid (the historical atomic-spectra check);
            # 2. the share of the peak carried by the coarser grids
            #    (grid >= 1): when a strong line is broader than the fine-grid
            #    kernel half-width (2*hwhm_max), part of its core is computed
            #    on a coarser grid and the pointwise error at the junction can
            #    reach ~10-20% of the peak (dense electronic bands, e.g. OH
            #    A-X at 1 bar) while the integrated value stays within ~1%;
            # 3. the grid compression ratio (n_common/n_computed): on small
            #    ranges (<~2) the multi grid has nothing to gain and is
            #    overhead-dominated (~0.7-1x of the single-grid time).
            warnings_to_issue = []
            n_common = len(w_common)
            n_computed = sum(
                len(w) for w_list, a_list in zip(wavenumber, abscoeff) for w in w_list
            )
            compression = n_common / max(n_computed, 1)

            int_native = 0.0
            peak_fine = 0.0  # max abscoeff on the finest grid (grid 0)
            peak_coarse = 0.0  # max abscoeff on the coarser grids (grid >= 1)
            for i, (w_list, a_list) in enumerate(zip(wavenumber, abscoeff)):
                # Vectorized over the (grid, group) chunks: one trapezoid and
                # one max per grid instead of one numpy call per chunk (the
                # call overhead dominated the check cost on ranges with many
                # chunks, measured at ~10-20% of the spectrum time). A
                # concatenated trapezoid is mathematically identical to the
                # per-chunk sum (ulp-level float reordering; the max is
                # order-exact); the cross-chunk intervals hstack introduces
                # are subtracted exactly. Single-chunk grids skip the hstack
                # copy. Written by AI.
                chunks = [(w, a) for w, a in zip(w_list, a_list) if len(w) > 1]
                if len(chunks) == 1:
                    int_native += float(np.trapezoid(chunks[0][1], chunks[0][0]))
                elif len(chunks) > 1:
                    w_all = np.hstack([w for w, _ in chunks])
                    a_all = np.hstack([a for _, a in chunks])
                    # hstack concatenates chunk ends, creating spurious
                    # trapezoid intervals between consecutive chunks; each
                    # contributes (w_next[0] - w_end[-1]) * (a_end[-1] +
                    # a_next[0]) / 2 and has to be subtracted
                    w_end = np.array([w[-1] for w, _ in chunks[:-1]])
                    w_next = np.array([w[0] for w, _ in chunks[1:]])
                    a_end = np.array([a[-1] for _, a in chunks[:-1]])
                    a_next = np.array([a[0] for _, a in chunks[1:]])
                    corr = float(np.sum((w_next - w_end) * (a_end + a_next) / 2.0))
                    int_native += float(np.trapezoid(a_all, w_all)) - corr
                peak_parts = [a for w, a in zip(w_list, a_list) if len(a) > 0]
                if len(peak_parts) == 1:
                    grid_peak = float(np.max(np.abs(peak_parts[0])))
                elif len(peak_parts) > 1:
                    grid_peak = float(np.max(np.abs(np.hstack(peak_parts))))
                else:
                    grid_peak = 0.0
                if i == 0:
                    peak_fine = grid_peak
                else:
                    peak_coarse = max(peak_coarse, grid_peak)

            # Sum over all grids
            wavenumber = w_common
            abscoeff = np.sum(abscoeff_common, axis=0)

            if int_native > 0:
                int_common = float(np.trapezoid(abscoeff, wavenumber))
                rel_flux = abs(int_common - int_native) / int_native
                if rel_flux > 0.01:
                    warnings_to_issue.append(
                        f"stitching loses ~{rel_flux:.1%} of the total flux when "
                        "interpolating blocks onto the common grid; integrated "
                        "intensities may deviate at the percent level"
                    )
            peak_max = max(peak_fine, peak_coarse)
            if peak_max > 0:
                coarse_peak_share = peak_coarse / peak_max
                if coarse_peak_share > 0.05:
                    warnings_to_issue.append(
                        f"~{coarse_peak_share:.0%} of the spectrum peak is computed "
                        "on the coarser grids: pointwise deviations at the grid "
                        "junctions can reach ~10-20% of the peak (measured 18% on "
                        "an OH A-X band at 1 bar), while integrated quantities stay "
                        "within ~1%. This trades accuracy for a ~10-20x speedup "
                        "typical of dense electronic bands"
                    )
            if compression < 2:
                warnings_to_issue.append(
                    f"the spectral range is too small for the multi grid to pay off "
                    f"(grid compression ~{compression:.1f}): expect ~0.7-1x of the "
                    "single-grid time with the same order of pointwise error (~1% "
                    "of the peak) - switch to a single grid for simplicity"
                )

            if warnings_to_issue and not getattr(
                self, "_warned_multigrid_accuracy", False
            ):
                self.warn(
                    "multi_sparse_grid: "
                    + "; ".join(warnings_to_issue)
                    + ". Set radis.config['SPARSE_WAVERANGE']='simple' "
                    "(legacy sparse grid) or False (full single grid) for the "
                    "reference calculation, or silence this warning with "
                    "sf.warnings['AccuracyWarning']='ignore'.",
                    "AccuracyWarning",
                )
                self._warned_multigrid_accuracy = True

        else:

            def define_common_irregular_grid(wavenumber):
                """
                wavenumber:
                    [0] = narrower
                    [1] = coarser
                    [2] = even coarser
                    # etc
                """

                w_common = []
                abscoeff_common = []

                next_event = {}  # next start or end of a wavenumber group in this grid
                grid_is_open = {}
                indexes = np.zeros(len(wavenumber), dtype=np.int)
                wavenumber_ranges = (
                    {}
                )  # (group1_start, group1_end), (group2_start, group2_end), etc. for each grid
                grid_is_open = np.zeros(len(wavenumber), dtype=bool)
                for i in range(len(wavenumber)):
                    grid_is_open[i] = False
                    wavenumber_ranges[i] = {}
                    for j in range(len(wavenumber[i])):
                        wavenumber_ranges[i][j] = (
                            wavenumber[i][j][0],
                            wavenumber[i][j][-1],
                        )
                    next_event[i] = wavenumber_ranges[i][0][
                        0
                    ]  # init next event with opening of first group

                # 1st batch of numbers
                # All grids are closed
                i = 0
                # j = 0

                current_grid = min(next_event, key=next_event.get)
                # min_current_group, max_current_group = wavenumber_ranges[current_grid].pop(indexes[current_grid])

                while any(wavenumber_ranges[i] for i in wavenumber_ranges):
                    i += 1
                    igroup = indexes[current_grid]

                    if grid_is_open[current_grid]:
                        # Add to common grid
                        w_common.append(wavenumber[current_grid][igroup])
                        abscoeff_common.append(
                            abscoeff[current_grid][igroup]
                        )  # WIP 13/06/23 # TODO interpolate if needed, etc.
                        # close grid :
                        grid_is_open[current_grid] = False
                        # print("==> BLA", i, "current grid", current_grid, "group", igroup, "IS now CLOSED")
                        # reinitialize with next group start:
                        if igroup + 1 in wavenumber_ranges[current_grid]:
                            next_event[current_grid] = wavenumber_ranges[current_grid][
                                igroup + 1
                            ][0]
                        else:
                            del next_event[current_grid]
                            # delete last group from ranges
                            del wavenumber_ranges[current_grid][igroup]
                            # print("==> BLA : finished next_event", current_grid)

                    else:
                        # open grid :
                        grid_is_open[current_grid] = True
                        # print("==> BLA", i, "current grid", current_grid, "group", igroup, "IS now OPEN")
                        # remove group :
                        min_current_group, max_current_group = wavenumber_ranges[
                            current_grid
                        ].pop(igroup)
                        indexes[current_grid] += 1
                        # reinitialize next event with end of group
                        next_event[current_grid] = max_current_group

                    for igrid in list(wavenumber_ranges.keys()):
                        if not wavenumber_ranges[igrid]:
                            del wavenumber_ranges[igrid]
                            # print("==> BLA : finished grid", igrid)

                    # Draw next grid event :
                    if next_event:
                        current_grid = min(next_event, key=next_event.get)

                return w_common, abscoeff_common

            w_common, abscoeff_common = define_common_irregular_grid(wavenumber)
            wavenumber = np.hstack(w_common)
            abscoeff = np.hstack(abscoeff_common)
            raise NotImplementedError

        return wavenumber, abscoeff

    def _interpolate_and_sum_multigrid(
        self, wavenumber, abscoeff, regular_output_grid=True
    ):
        """Interpolate abscoeff arrays to a common grid.
        (this version doesn't accept different groups')

        Parameters
        ----------
        wavenumber : list of list of arrays
            List of wavenumber arrays for each group in each grid.
        abscoeff : list of list of arrays
            List of absorption coefficient arrays for each group in each grid.

        Other Parameters
        ----------------
        regular_output_grid: bool
            if ``True``, output grid is regularly spaced. Else, the output
            wavenumber grid is adaptative : the narrowest grid is used for each
            spectral range. An adaptative grid saves disk space and is recommended
            for very large spectral ranges, however a regular grid is required
            to apply an experimental slit function.
            Note that regularizing the grid is possible a posteriori
            using the Spectrum :py:meth:`~radis.spectrum.spectrum.Spectrum.resample`
            method.
            Default ``False``

        Returns
        -------
        tuple of arrays
            Tuple containing the common wavenumber grid and the interpolated
            absorption coefficient arrays for each grid.
        """

        if regular_output_grid:
            from radis.lbl.factory import _generate_wavenumber_range

            w_common, _, _ = _generate_wavenumber_range(
                self.input.wavenum_min,
                self.input.wavenum_max,
                self.params.wstep,
                self.params.neighbour_lines,
            )
            # snap to the wstep lattice: arange() accumulates floating-point
            # noise that depends on wavenum_min, so two calculations over
            # different ranges would otherwise produce grids that differ in
            # the last bits (breaking comparisons and block-edge masks)
            w_common = np.round(w_common / self.params.wstep) * self.params.wstep
            # Create a common grid by linearly interpolating the absorption coefficient
            # arrays to a set of wavenumber values that are evenly spaced between the
            # minimum and maximum wavenumber values

            # Get index of wavenumber groups in the common wavenumber array (will be used as a mask below to accelerate performances)
            range_start_end = (
                []
            )  # (wavenumber_group_#1_start, wn#1_end, wn#2_start, wn#2_end, etc.)
            for i in range(len(wavenumber)):
                range_start_end.append(wavenumber[i][0])
                range_start_end.append(wavenumber[i][-1])

            abscoeff_common = []
            # Loop over all grids :
            for i in range(len(wavenumber)):
                abscoeff_grid = np.interp(
                    w_common,
                    wavenumber[i],
                    abscoeff[i],
                    left=0,
                    right=0,
                )
                abscoeff_common.append(abscoeff_grid)

            # HACK STOP POINT For RADIS Community paper. Plot different abscoeff for all grids:
            if False:
                import matplotlib.pyplot as plt

                from radis.tools.plot_tools import add_ruler

                fig = plt.figure()
                add_ruler(fig)
                plt.xlabel("Wavenumber (cm-1")
                plt.ylabel("Abscoeff")
                for j, (wavenumber_j, abscoeff_j) in enumerate(
                    zip(wavenumber, abscoeff)
                ):
                    plt.plot(
                        np.hstack(wavenumber_j),
                        np.hstack(abscoeff_j),
                        "-o",
                        ms=4,
                        label=f"Grid {j}",
                    )
                # plt.legend()
                plt.yscale("log")
                plt.xlim((4179.499119875524, 4191.051825655655))
                plt.plot(
                    w_common,
                    np.sum(abscoeff_common, axis=0),
                    "-",
                    color="lightgrey",
                    lw=3,
                    zorder=-1,
                    label="Sum",
                )
                plt.legend()

            # Sum over all grids
            wavenumber = w_common
            abscoeff = np.sum(abscoeff_common, axis=0)

        else:
            raise NotImplementedError

        return wavenumber, abscoeff

    def _calc_broadening(self):
        """Loop over all lines, calculate lineshape, and returns the sum of
        absorption coefficient k=S*f over all lines.

        For non-equilibrium, lineshape is calculated once and applied then
        to calculate absorption and emission coefficient.

        Returns
        -------
        abscoeff:  1/(#.cm-2)
            sum of all absorption coefficient k=1/(#.cm-2) for all lines in database
            `df` on the full calculation wavenumber range
        wavenumber: cm-1
            valid calculation wavenumber range

        Notes
        -----
        Units:

        - ``abscoeff`` and ``emisscoeff`` still have to be multiplied by the total
          number density (cm-3) to get (cm-1/#) unit.

        """
        df = self.df1

        self.profiler.start(
            "calc_line_broadening",
            2,
            f"... Calculating line broadening ({len(df)} lines)",
        )

        # Just some tests
        try:
            assert len(df.shape) == 2
        except AssertionError:
            warn(
                "Dataframe has only one line. Unexpected behaviour could occur"
                + " because Dataframes will be handled as Series and row/columns"
                + " may be inverted"
            )

        if self.sparse_waverange != "multi_sparse_grid":
            wavenumber, abscoeff = self._broaden_lines(df)
        elif (
            self.params.optimization in ["simple", "min-RMS"]
            and self._sparse_ldm_enabled()
        ):
            # spectrum is split over multiple, discontinued spectral grids.
            # To leverage the sparse LDM algorithm, treat all discontinued groups
            # of a same wavenumber grid together
            wavenumber, abscoeff = [], []
            assert len(self._ix_ranges) > 0
            # loop over all grids :
            for grid_number_j, grid_ranges in enumerate(self._ix_ranges):
                # loop over all grid-ranges:
                # Note : 1st grid is the most resolved, last grid is the coarsest
                wavenumber_j, abscoeff_j = self._broaden_lines(
                    df,  # all lines appear in every grid
                    (grid_number_j, "all"),
                )
                wavenumber.append(wavenumber_j)
                abscoeff.append(abscoeff_j)

            self.profiler.start("interpolate_multigrids", 3)

            # Interpolate abscoeff arrays to a common grid
            wavenumber, abscoeff = self._interpolate_and_sum_multigrid(
                wavenumber, abscoeff
            )
            self.profiler.stop(
                "interpolate_multigrids", "Interpolated multiple, discontinued grids"
            )

        else:
            # spectrum is split over multiple, discontinued spectral grids
            # Deal with all of them
            wavenumber, abscoeff = [], []
            assert len(self._ix_ranges) > 0
            # loop over all grids :
            for grid_number_j, grid_ranges in enumerate(self._ix_ranges):
                # loop over all grid-ranges:
                # Note : 1st grid is the most resolved, last grid is the coarsest
                wavenumber_j = []
                abscoeff_j = []
                for wavenumber_group_i, lines_range_i in enumerate(grid_ranges):
                    if self.dataframe_type == "vaex":
                        # vaex dataframes have no .iloc; use slicing instead
                        df_group = df[lines_range_i[0] : lines_range_i[-1] + 1]
                    else:
                        df_group = df.iloc[lines_range_i[0] : lines_range_i[-1] + 1]
                    wavenumber_i, abscoeff_i = self._broaden_lines(
                        df_group,
                        (grid_number_j, wavenumber_group_i),
                    )
                    wavenumber_j.append(wavenumber_i)
                    abscoeff_j.append(abscoeff_i)
                wavenumber.append(wavenumber_j)
                abscoeff.append(abscoeff_j)

            self.profiler.start("interpolate_multisparsegrids", 3)

            # Interpolate abscoeff arrays to a common grid
            wavenumber, abscoeff = self._interpolate_and_sum_multisparsegrid(
                wavenumber, abscoeff
            )
            self.profiler.stop(
                "interpolate_multisparsegrids",
                "Interpolated multiple, discontinued grids",
            )

        self.profiler.stop("calc_line_broadening", "Calculated line broadening")

        return wavenumber, abscoeff

    def _calc_broadening_noneq(self):
        """Loop over all lines, calculate lineshape, and returns the sum of
        absorption coefficient k=S*f over all lines.

        For non-equilibrium, lineshape is calculated once and applied then
        to calculate absorption and emission coefficient.

        Returns
        -------
        wavenumber: cm-1
            full calculation wavenumber range
        abscoeff:  1/(#.cm-2)
            sum of all absorption coefficient k=1/(#.cm-2) for all lines in database
            `df` on the full calculation wavenumber range
        emisscoeff:  W/sr.cm
            sum of all broadened emission coefficients

        Notes
        -----
        Units:

        - Both `abscoeff` and `emisscoeff` still have to be multiplied by the total
          number density (cm-3).
        """

        df = self.df1

        self.profiler.start(
            "calc_line_broadening",
            2,
            f"... Calculating line broadening ({len(df)} lines)",
        )

        # Just some tests
        try:
            assert len(df.shape) == 2
        except AssertionError:
            warn(
                "Dataframe has only one line. Unexpected behaviour could occur"
                + " because Dataframes will be handled as Series and row/columns"
                + " may be inverted"
            )

        if self.sparse_waverange == "multi_sparse_grid":
            # spectrum is split over multiple, discontinued spectral grids
            # Deal with all of them
            wavenumber, abscoeff, emisscoeff = [], [], []
            assert len(self._ix_ranges) > 0
            # loop over all grids :
            for grid_number_j, grid_ranges in enumerate(self._ix_ranges):
                # loop over all grid-ranges:
                # Note : 1st grid is the most resolved, last grid is the coarsest
                wavenumber_j = []
                abscoeff_j = []
                emisscoeff_j = []
                for wavenumber_group_i, lines_range_i in enumerate(grid_ranges):
                    if self.dataframe_type == "vaex":
                        # vaex dataframes have no .iloc; use slicing instead
                        df_group = df[lines_range_i[0] : lines_range_i[-1] + 1]
                    else:
                        df_group = df.iloc[lines_range_i[0] : lines_range_i[-1] + 1]
                    wavenumber_i, abscoeff_i, emisscoeff_i = self._broaden_lines_noneq(
                        df=df_group,
                        wavenumber_group=(grid_number_j, wavenumber_group_i),
                    )
                    wavenumber_j.append(wavenumber_i)
                    abscoeff_j.append(abscoeff_i)
                    emisscoeff_j.append(emisscoeff_i)
                wavenumber.append(wavenumber_j)
                abscoeff.append(abscoeff_j)
                emisscoeff.append(emisscoeff_j)

            self.profiler.start("interpolate_multisparsegrids", 3)

            # Interpolate abscoeff & emisscoeff arrays to a common grid
            wavenumber_common, abscoeff = self._interpolate_and_sum_multisparsegrid(
                wavenumber, abscoeff
            )
            _, emisscoeff = self._interpolate_and_sum_multisparsegrid(
                wavenumber, emisscoeff
            )
            wavenumber = wavenumber_common
            self.profiler.stop(
                "interpolate_multisparsegrids",
                "Interpolated multiple, discontinued grids",
            )
        else:
            wavenumber, abscoeff, emisscoeff = self._broaden_lines_noneq(
                df, wavenumber_group=None
            )

        self.profiler.stop("calc_line_broadening", "Calculated line broadening")
        return wavenumber, abscoeff, emisscoeff

    # %% Functions to calculate semi-continuum

    def _find_weak_lines(self, weak_rel_intensity_threshold):
        """Finds weak lines in current line dataframe.

        Lines are considered weak if recovered by a strong line nearby. These
        lines are later moved in a semi-continuum, and only strong lines are
        fully resolved with Voigt broadening (which is costly!)

        To find weak planes, we perform a fast broadening of all lines on a
        rectangle of same FWHM as the lines. Then, a rough spectrum of linestrengths
        is calculated, and lines linestrength are compared to the rough spectrum

        This procedure allows to discard many weak lines while preserving the
        spectrum main features in the less intense parts, what an absolute
        cutoff such as the linestrength 'cutoff' cannot do

        Weak line criteria: "average linestrength S much smaller (parameter alpha)
        than the approximate spectrum I without its own contribution":

        .. math::

            S_{avg} < \\alpha \\times (I - S_{avg})


        Returns
        -------
        None
            store weak line status in dataframe as ``self.df1.weak_line``
        """

        # Get inputs
        wavenumber_calc = self.wavenumber_calc  # size W
        wstep = self.params.wstep
        df = self.df1  # lines already scaled with current temperature, size N

        self.profiler.start("weak_lines", 2, "... classifying lines as weak or strong")
        # Get approximate spectral absorption coefficient
        rough_spectrum, S_density_on_grid, line2grid_proj_left = project_lines_on_grid(
            df, wavenumber_calc, wstep, self.dataframe_type
        )

        #     :
        # ~ 1/(#.cm-2)
        # Sizes:
        # - rough_spectrum:     size W
        # - S_density_on_grid:  size N
        # - line2grid_proj:     size N

        # Weak line criteria
        # ... Compare line density (in 1/(#.cm-2) to sum)
        line_is_weak = S_density_on_grid < (
            weak_rel_intensity_threshold
            * (rough_spectrum[line2grid_proj_left] - S_density_on_grid)
        )  # size N

        #        # DEBUG: plot weak lines and strong lines
        #        plt.figure()
        #        plt.plot(wavenumber_calc, rough_spectrum)
        #        for i, w in enumerate(df.shiftwav):
        #            ls = '--' if line_is_weak[i] else '-'
        #            plt.axvline(w, color='k', ls=ls)

        # ... Store weak line label in df
        df["weak_line"] = line_is_weak

        self.profiler.stop(
            "weak_lines",
            f"{line_is_weak.sum():,d} lines classified as weak lines ({line_is_weak.sum() / len(line_is_weak) * 100:.2f}%)",
        )

        return

    def calculate_pseudo_continuum(self, noneq=False):
        """Find weak lines, add them in pseudo-continuum  (note that pseudo-
        continuum by RADIS definition is actually more a sum of low-resolution
        lines)

        Parameters
        ----------
        noneq: bool
            if ``True``, also returns the emisscoeff pseudo continuum (for noneq
            cases). Default ``False``

        Returns
        -------
        k_continuum: numpy array    (1/(#.cm-2))
            abscoeff semi-continuum  on wavenumber space
        j_continuum: numpy array
            only returned if ``noneq=True`` : emisscoeff semi-continuum on
            wavenumber space

        Also:
            self.df1 is updated, lines are removed
            local variables self._Nlines_in_continuum and self._Nlines_calculated
            are created

        Notes
        -----
        continuum can be exported in Spectrum is using the ``self.export_continuum``
        boolean. This is not available as a User input but can be edited manually
        in the Factory.

        The Weak line characterization [1]_ is only based on abscoeff. For strong
        nonequilibrium cases there may be lines considered as weak in terms
        of absorption but not weak in emission, or the other way around. It should
        be negligible, though, so a dual conditioning (looking at both abscoeff
        and emisscoeff) was not implemented.
        See :func:`radis.lbl.broadening._find_weak_lines` if you want to change that

        Reference
        ---------
        .. [1] `RADIS User Guide, RADIS Paper`

        """
        # TODO: export continuum in Spectrum ? (under q['continuum'] ? )

        if self.params.pseudo_continuum_threshold > 0:

            warn(
                "Pseudo_continuum not needed anymore as RADIS is getting so fast🔥🔥🔥. This feature will be removed in future versions. This feature is not tested since 0.16.4.",
                DeprecationWarning,
            )

            if self.sparse_waverange == "multi_sparse_grid":
                raise NotImplementedError(
                    "Pseudo continuum not implemented with sparse wavenumber grid"
                )

            self.profiler.start(
                "calc_pseudo_continuum", 2, "... Calculating pseudo continuum"
            )

            # Check inputs
            from scipy.integrate import trapezoid

            wavenumber_calc = self.wavenumber_calc
            pseudo_continuum_threshold = self.params.pseudo_continuum_threshold
            wstep = self.params.wstep
            if self.params.optimization is not None:
                raise ValueError(
                    "pseudo-continuum not compatible with LDM. "
                    + "Choose either optimization=None either pseudo_continuum_threshold=0"
                )

            # Calculate rough spectrum, label weak lines
            # ... only guess based on abscoeff. See Notes for noneq case.
            self._find_weak_lines(pseudo_continuum_threshold)

            # Retrieve lines, separate weak from strong
            df = self.df1
            df_weak_lines = df[df.weak_line]
            df_strong_lines = df[~df.weak_line]

            if not len(df_strong_lines) > 0:
                raise ValueError(
                    "All lines qualified as weak: reduce weak_line_threshold"
                )

            # Calculate continuum
            if noneq:
                k_continuum, j_continuum, _, _, _ = project_lines_on_grid_noneq(
                    df_weak_lines, wavenumber_calc, wstep, self.dataframe_type
                )

                if __debug__:
                    printdbg(
                        f"Intensity of k continuum: {trapezoid(k_continuum, wavenumber_calc)}\n"
                        + f"Intensity of lines removed: {df_weak_lines.S.sum()}"
                    )
                    printdbg(
                        f"Intensity of j continuum: {trapezoid(j_continuum, wavenumber_calc)}\n"
                        + f"Intensity of lines removed: {df_weak_lines.Ei.sum()}"
                    )

            else:
                k_continuum, _, _ = project_lines_on_grid(
                    df_weak_lines, wavenumber_calc, wstep, self.dataframe_type
                )

                if __debug__:
                    printdbg(
                        f"Intensity of continuum: {trapezoid(k_continuum, wavenumber_calc)}\n"
                        + f"Intensity of lines removed: {df_weak_lines.S.sum()}"
                    )

            # Get valid range (discard wings)
            k_continuum = k_continuum[
                self.woutrange[0] : self.woutrange[1]
            ]  # 1/(#.cm-2)
            #            self.continuum_k = k_continuum

            if noneq:
                j_continuum = j_continuum[
                    self.woutrange[0] : self.woutrange[1]
                ]  # 1/(#.cm-2)

            # Reduce line dataset to strong lines only
            self.df1 = df_strong_lines

            # Update number of lines

            self._Nlines_in_continuum = len(df_weak_lines)
            self._Nlines_calculated = len(self.df1)

            # Check performances
            self.profiler.stop("calc_pseudo_continuum", "Calculated pseudo-continuum")
            # ... Expected broadening time gain (see Rule of Thumb)
            expected_broadening_time_gain = (
                self._broadening_time_ruleofthumb
                * self._Nlines_in_continuum
                * len(self.wbroad_centered)
            )

            if self.verbose >= 2:
                print(
                    f"... expected time saved: {expected_broadening_time_gain:.1f}s",
                )

            time_spent = self.profiler.final[list(self.profiler.final)[-1]][
                "calc_pseudo_continuum"
            ]
            # Add a warning if it looks like it wasnt worth it
            if time_spent > 3 * expected_broadening_time_gain:
                self.warn(
                    "Pseudo-continuum may not be adapted to this kind "
                    + "of spectrum. Time spent on continuum calculation "
                    + f"({time_spent:.1f}s) is much longer than expected gain ({expected_broadening_time_gain:.1f}s). "
                    + "If the calculation takes a lot of time, consider "
                    + "setting pseudo_continuum_threshold=0. If it is fast "
                    + "enough already, you can decrease the linestrength cutoff= "
                    + "parameter to add discarded weak lines to continuum "
                    + "and improve the calculation accuracy.",
                    "PerformanceWarning",
                )

        else:
            k_continuum = None
            self._Nlines_in_continuum = 0
            self._Nlines_calculated = len(self.df1)

            if noneq:
                j_continuum = None

        if noneq:
            return k_continuum, j_continuum
        else:
            return k_continuum

    def _add_pseudo_continuum(self, abscoeff_v, k_continuum):
        """
        Notes
        -----

        also used for adding emisscoeff continuum with::

            self._add_pseudo_continuum(emisscoeff_v, j_continuum):
        """
        if k_continuum is not None:
            abscoeff_v += k_continuum
        return abscoeff_v


def project_lines_on_grid(df, wavenumber, wstep, dataframe_type="pandas"):
    """Quickly sums all lines on wavespace grid as rectangles of HWHM
    corresponding to ``hwhm_voigt`` and a spectral absorption coefficient value so
    that linestrength is conserved.

    i.e. profiles are approximated as a rectangle of width :math:`\\alpha \\cdot FWHM_{Voigt}`,
    and with the same linestrength.

    Parameters
    ----------
    df: pandas Dataframe
        Contains ``shiftwav`` (wavenumbers) and ``S`` (linestrengths) and ``hwhm_voigt``
        (Voigt HWHM) size ``N`` (number of lines)
    wavenumber: np.array
        spectral grid. Size ``W``. Expected to be regular
    wstep: float  (cm-1)
        wavenumber step

    Returns
    -------
    k_rough_spectrum: np.array
        spectral absorption coefficient for the waverange ``wavenumber``,
        calculated by assuming a rectangular profile for each line. Size ``W``
    S_density_on_grid
        average spectral linestrength intensity of each line (abscoeff ~k), assuming
        rectangular profile. size ``N``
    line2grid_projection
        closest index of the center of each line in ``df`` on the spectral grid
        ``wavenumber``. Size ``N``
    """

    # _as_1d_numpy works for both pandas and vaex columns
    shiftwav = _as_1d_numpy(df.shiftwav)  # cm-1  ,   size N (number of lines)
    S = _as_1d_numpy(df.S)  # cm/#  ~   cm-1/(#.cm-2)  ,   size N
    wv = _as_1d_numpy(df.hwhm_voigt) * 2  # HWHM > FWHM

    # ... First get closest matching line (left, and right):
    iwav_on_grid_left = np.searchsorted(wavenumber, shiftwav.T, side="left").ravel() - 1
    iwav_on_grid_right = np.minimum(iwav_on_grid_left + 1, len(wavenumber) - 1)

    # ... Get the fraction of each line distributed to the left and to the right.
    frac_left = (shiftwav - wavenumber[iwav_on_grid_left]).flatten()  # distance to left
    frac_right = (
        wavenumber[iwav_on_grid_right] - shiftwav
    ).flatten()  # distance to right
    dv = frac_left + frac_right
    frac_left, frac_right = frac_right / dv, frac_left / dv

    # ... express FWHM (in nm) in index
    ALPHA = 2  # arbitrary.
    ihwhm_on_grid = np.asarray(ALPHA * wv / 2 // wstep, dtype=np.int64)
    ifwhm_on_grid = ihwhm_on_grid * 2 + 1  # make it odd (conserves center)
    # ... infer min and max index to project lines (sides may be out of range)
    imin_broadened_wav_on_grid_left = iwav_on_grid_left - ihwhm_on_grid
    imax_broadened_wav_on_grid_left = iwav_on_grid_left + ihwhm_on_grid
    imin_broadened_wav_on_grid_right = iwav_on_grid_right - ihwhm_on_grid
    imax_broadened_wav_on_grid_right = iwav_on_grid_right + ihwhm_on_grid

    # Get average intensity, assuming a rectangular profile of width FWHM
    S_density_on_grid = S / (ifwhm_on_grid * wstep)  # ~ 1/(#.cm-2)

    # Cut out of range points
    # ... @dev: you should see imin_broadened_wav_on_grid as a projection array, with
    # ... indexes where Intensity will be summed afterwards.
    # ... here we project the out of range intensities to index -1 and len_grid+1
    # ... (this is faster than )
    len_grid = len(wavenumber)
    imin_broadened_wav_offset_left = imin_broadened_wav_on_grid_left
    imax_broadened_wav_offset_left = imax_broadened_wav_on_grid_left
    imin_broadened_wav_offset_right = imin_broadened_wav_on_grid_right
    imax_broadened_wav_offset_right = imax_broadened_wav_on_grid_right
    imin_broadened_wav_offset_left[imin_broadened_wav_offset_left < 0] = -1
    imin_broadened_wav_offset_right[imin_broadened_wav_offset_right < 0] = -1
    imax_broadened_wav_offset_left[imax_broadened_wav_offset_left > len_grid] = len_grid
    imax_broadened_wav_offset_right[imax_broadened_wav_offset_right > len_grid] = (
        len_grid
    )
    imin_broadened_wav_offset_left += 1
    imax_broadened_wav_offset_left += 1
    imin_broadened_wav_offset_right += 1
    imax_broadened_wav_offset_right += 1

    line2grid_projection_left = iwav_on_grid_left  # size N (number of lines)
    line2grid_projection_right = iwav_on_grid_right  # size N (number of lines)
    # ... deal with case where a new point is created (we dont want that)
    # ... just offset it by one unit (we're working with wavenumber_calc anyway,
    # ... these boundary points will be cropped by RADIS at the end of the calculation)
    line2grid_projection_left[line2grid_projection_left == len(wavenumber)] = (
        len(wavenumber) - 1
    )
    line2grid_projection_right[line2grid_projection_right == len(wavenumber)] = (
        len(wavenumber) - 1
    )

    @jit(float64[:](), nopython=True)
    def rough_sum_on_grid():
        """Sum all lines linestrength density on a spectrum."""
        # Performance
        # ----------
        #
        # Test case:  6.5k lines, 18k grid points
        # - standard: 13.6 ms
        # - with @jit: 0.9 ms
        #
        # Array size
        # ----------
        # rough_spectrum has len_grid+2 because two points are used for out of
        # range intensities. We crop at the end
        rough_spectrum = np.zeros(len_grid + 2)
        for i, (fr_left, fr_right, Iline_density) in enumerate(
            zip(frac_left, frac_right, S_density_on_grid)
        ):
            imin_left = imin_broadened_wav_offset_left[i]
            imax_left = imax_broadened_wav_offset_left[i]
            imin_right = imin_broadened_wav_offset_right[i]
            imax_right = imax_broadened_wav_offset_right[i]
            rough_spectrum[imin_left : imax_left + 1] += fr_left * Iline_density
            rough_spectrum[imin_right : imax_right + 1] += fr_right * Iline_density

        # Nomenclature for lines above:
        # - min/max: start/end of a lineshape
        # - left/right: closest spectral grid point on the left/right

        # crop out of range points
        return rough_spectrum[1:-1]

    # TODO: @dev #performance
    # ... try with k_rough_spectrum.add.at()  ?
    # ... but it probably wont ever be comparable with LDM.

    k_rough_spectrum = rough_sum_on_grid()

    return k_rough_spectrum, S_density_on_grid, line2grid_projection_left


def project_lines_on_grid_noneq(df, wavenumber, wstep, dataframe_type="pandas"):
    """Quickly sums all lines on wavespace grid as rectangles of HWHM
    corresponding to ``hwhm_voigt`` and a spectral absorption coefficient value so
    that linestrength is conserved.

    i.e. profiles are approximated as a rectangle of width :math:`\\alpha \\cdot FWHM_{Voigt}`,
    and with the same linestrength.

    Parameters
    ----------
    df: pandas Dataframe
        Contains ``shiftwav`` (wavenumbers) and ``S`` (linestrengths) and ``hwhm_voigt``
        (Voigt HWHM) size ``N`` (number of lines)
    wavenumber: np.array
        spectral grid. Size ``W``. Expected to be regular
    wstep: float  (cm-1)
        wavenumber step
    quantity: 'S' or 'Ei'
        use 'S' for Linestrength, 'Ei' for emission integral. Default 'S'

    Returns
    -------
    k_rough_spectrum: np.array
        spectral absorption coefficient for the waverange ``wavenumber``,
        calculated by assuming a rectangular profile for each line. Size ``W``
    j_rough_spectrum: np.array
        spectral emission coefficient for the waverange ``wavenumber``,
        calculated by assuming a rectangular profile for each line. Size ``W``
    S_density_on_grid
        average spectral linestrength intensity of each line (abscoeff ~k), assuming
        rectangular profile. size ``N``
    Ei_density_on_grid
        average spectral emission intensity of each line (emisscoeff ~j), assuming
        rectangular profile. size ``N``
    line2grid_projection
        closest index of the center of each line in ``df`` on the spectral grid
        ``wavenumber``. Size ``N``

    Notes
    -----

    Similar to :py:func:`~radis.lbl.broadening.project_lines_on_grid` except
    that we also calculate the approximate emission intensity (noneq > it cannot
    be recomputed from the linestrength).
    """

    # _as_1d_numpy works for both pandas and vaex columns
    shiftwav = _as_1d_numpy(df.shiftwav)  # cm-1  ,   size N (number of lines)
    S = _as_1d_numpy(df.S)  # cm/#  ~   cm-1/(#.cm-2)  ,   size N
    Ei = _as_1d_numpy(df.Ei)  # mW/cm3/sr
    wv = _as_1d_numpy(df.hwhm_voigt) * 2  # HWHM > FWHM

    # ... First get closest matching line (left, and right):
    iwav_on_grid_left = np.searchsorted(wavenumber, shiftwav.T, side="left").ravel() - 1
    iwav_on_grid_right = np.minimum(iwav_on_grid_left + 1, len(wavenumber) - 1)

    # ... Get the fraction of each line distributed to the left and to the right.
    frac_left = (shiftwav - wavenumber[iwav_on_grid_left]).flatten()  # distance to left
    frac_right = (
        wavenumber[iwav_on_grid_right] - shiftwav
    ).flatten()  # distance to right
    dv = frac_left + frac_right
    frac_left, frac_right = frac_right / dv, frac_left / dv

    # ... express FWHM (in nm) in index
    ALPHA = 2  # arbitrary.
    ihwhm_on_grid = np.asarray(ALPHA * wv / 2 // wstep, dtype=np.int64)
    ifwhm_on_grid = ihwhm_on_grid * 2 + 1  # make it odd (conserves center)
    # ... infer min and max index to project lines (sides may be out of range)
    imin_broadened_wav_on_grid_left = iwav_on_grid_left - ihwhm_on_grid
    imax_broadened_wav_on_grid_left = iwav_on_grid_left + ihwhm_on_grid
    imin_broadened_wav_on_grid_right = iwav_on_grid_right - ihwhm_on_grid
    imax_broadened_wav_on_grid_right = iwav_on_grid_right + ihwhm_on_grid

    # Get average intensity, assuming a rectangular profile of width FWHM
    S_density_on_grid = S / (ifwhm_on_grid * wstep)  # ~ 1/(#.cm-2)
    Ei_density_on_grid = Ei / (ifwhm_on_grid * wstep)  # mW/cm3/sr/cm-1

    # Cut out of range points
    # ... @dev: you should see imin_broadened_wav_on_grid as a projection array, with
    # ... indexes where Intensity will be summed afterwards.
    # ... here we project the out of range intensities to index -1 and len_grid+1
    # ... (this is faster than )
    len_grid = len(wavenumber)
    imin_broadened_wav_offset_left = imin_broadened_wav_on_grid_left
    imax_broadened_wav_offset_left = imax_broadened_wav_on_grid_left
    imin_broadened_wav_offset_right = imin_broadened_wav_on_grid_right
    imax_broadened_wav_offset_right = imax_broadened_wav_on_grid_right
    imin_broadened_wav_offset_left[imin_broadened_wav_offset_left < 0] = -1
    imin_broadened_wav_offset_right[imin_broadened_wav_offset_right < 0] = -1
    imax_broadened_wav_offset_left[imax_broadened_wav_offset_left > len_grid] = len_grid
    imax_broadened_wav_offset_right[imax_broadened_wav_offset_right > len_grid] = (
        len_grid
    )
    imin_broadened_wav_offset_left += 1
    imax_broadened_wav_offset_left += 1
    imin_broadened_wav_offset_right += 1
    imax_broadened_wav_offset_right += 1

    line2grid_projection_left = iwav_on_grid_left  # size N (number of lines)
    line2grid_projection_right = iwav_on_grid_right  # size N (number of lines)
    # ... deal with case where a new point is created (we dont want that)
    # ... just offset it by one unit (we're working with wavenumber_calc anyway,
    # ... these boundary points will be cropped by RADIS at the end of the calculation)
    line2grid_projection_left[line2grid_projection_left == len(wavenumber)] = (
        len(wavenumber) - 1
    )
    line2grid_projection_right[line2grid_projection_right == len(wavenumber)] = (
        len(wavenumber) - 1
    )

    @jit(nopython=True)
    def rough_sum_on_grid():
        """Sum all lines linestrength density on a spectrum."""
        # Performance
        # ----------
        #
        # Test case:  6.5k lines, 18k grid points
        # - standard: 13.6 ms
        # - with @jit: 0.9 ms
        #
        # Array size
        # ----------
        # rough_spectrum has len_grid+2 because two points are used for out of
        # range intensities. We crop at the end
        k_rough_spectrum = np.zeros(len_grid + 2)
        j_rough_spectrum = np.zeros(len_grid + 2)
        for i in range(len(S_density_on_grid)):
            imin_left = imin_broadened_wav_offset_left[i]
            imax_left = imax_broadened_wav_offset_left[i]
            imin_right = imin_broadened_wav_offset_right[i]
            imax_right = imax_broadened_wav_offset_right[i]
            k_rough_spectrum[imin_left : imax_left + 1] += (
                frac_left[i] * S_density_on_grid[i]
            )
            k_rough_spectrum[imin_right : imax_right + 1] += (
                frac_right[i] * S_density_on_grid[i]
            )
            j_rough_spectrum[imin_left : imax_left + 1] += (
                frac_left[i] * Ei_density_on_grid[i]
            )
            j_rough_spectrum[imin_right : imax_right + 1] += (
                frac_right[i] * Ei_density_on_grid[i]
            )
        # crop out of range points
        return k_rough_spectrum[1:-1], j_rough_spectrum[1:-1]

    k_rough_spectrum, j_rough_spectrum = rough_sum_on_grid()

    return (
        k_rough_spectrum,
        j_rough_spectrum,
        S_density_on_grid,
        Ei_density_on_grid,
        line2grid_projection_left,
    )


if __name__ == "__main__":

    from radis.test.lbl.test_broadening import _run_testcases

    print("Testing broadening.py:", _run_testcases(verbose=True, plot=True))

# %%
