# -*- coding: utf-8 -*-
"""
Created on Tue Jan  9 17:14:01 2018

@author: erwan

Test broadening against HAPI and tabulated data

We're looking at CO(0->1) line 'R1' at 2150.86 cm-1

"""

from os.path import dirname, join

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from numpy import isclose

from radis import get_residual, get_residual_integral, plot_diff
from radis.lbl.factory import SpectrumFactory
from radis.misc.printer import printm
from radis.spectrum.spectrum import Spectrum
from radis.test.utils import setup_test_line_databases

# pytestmark = pytest.mark.random_order(disabled=True)


@pytest.mark.fast
@pytest.mark.needs_connection
def test_broadening_vs_hapi(rtol=1e-2, verbose=True, plot=False, *args, **kwargs):
    """
    Test broadening against HAPI and tabulated data

    We're looking at CO(0->1) line 'R1' at 2150.86 cm-1
    """
    from hapi import absorptionCoefficient_Voigt, db_begin, fetch, tableList

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO-TEST in ~/radis.json if not there

    # Conditions
    T = 3000
    p = 0.0001
    wstep = 0.001
    wmin = 2150  # cm-1
    wmax = 2152  # cm-1
    truncation = 5  # cm-1
    neighbour_lines = 5  # cm-1

    # %% HITRAN calculation
    # -----------

    # Generate HAPI database locally
    hapi_data_path = join(dirname(__file__), __file__.replace(".py", "_HAPIdata"))

    db_begin(hapi_data_path)
    if not "CO" in tableList():  # only if data not downloaded already
        fetch("CO", 5, 1, wmin - truncation / 2, wmax + truncation / 2)
        # HAPI doesnt correct for side effects

    # Calculate with HAPI
    nu, coef = absorptionCoefficient_Voigt(
        SourceTables="CO",
        Environment={
            "T": T,
            "p": p / 1.01325,
        },  # K  # atm
        WavenumberStep=wstep,
        HITRAN_units=False,
    )

    s_hapi = Spectrum.from_array(
        nu, coef, "abscoeff", "cm-1", "cm-1", conditions={"Tgas": T}, name="HAPI"
    )

    # %% Calculate with RADIS
    # ----------
    sf = SpectrumFactory(
        wavenum_min=wmin,
        wavenum_max=wmax,
        mole_fraction=1,
        path_length=1,  # doesnt change anything
        wstep=wstep,
        pressure=p,
        truncation=truncation,
        neighbour_lines=neighbour_lines,
        isotope=[1],
        warnings={
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "HighTemperatureWarning": "ignore",
            "GaussianBroadeningWarning": "ignore",
        },
    )
    sf.load_databank(path=join(hapi_data_path, "CO.data"), format="hitran")
    #    s = pl.non_eq_spectrum(Tvib=T, Trot=T, Ttrans=T)
    s = sf.eq_spectrum(Tgas=T, name="RADIS")

    if plot:  # plot broadening of line of largest linestrength
        sf.plot_broadening(i=sf.df1.S.idxmax())

    # Plot and compare
    res = abs(get_residual_integral(s, s_hapi, "abscoeff"))
    if plot:
        plot_diff(
            s,
            s_hapi,
            var="abscoeff",
            title=f"{p} bar, {T} K (residual {res * 100:.2g}%)",
            show_points=False,
        )
        plt.xlim((wmin, wmax))
    if verbose:
        printm("residual:", res)
    assert res < rtol


@pytest.mark.fast
def test_voigt_schreier2019(*args, **kwargs):
    """Compare the Voigt function with SciPy, and check the lineshape

    Written by AI [Claude Opus 5.6]
    """
    from scipy.special import voigt_profile, wofz

    from radis.lbl.broadening import voigt_lineshape_schreier2019, voigt_schreier2019

    x = np.concatenate([np.linspace(-20, 20, 4001), np.geomspace(20, 5000, 500)])
    for ratio in [1e-4, 1e-2, 1, 100]:
        y = ratio * np.sqrt(np.log(2))  # ratio: Lorentzian / Gaussian width
        exact = wofz(x + 1j * y).real
        assert np.allclose(voigt_schreier2019(x, y), exact, rtol=1e-4, atol=0)

    w = np.linspace(-1, 1, 20001)[:, None]  # 2 lines
    lorentz, gauss = np.array([[1e-4, 0.01]]), np.array([[0.01, 0.005]])
    lineshape = voigt_lineshape_schreier2019(w, lorentz, gauss)
    exact = voigt_profile(w, gauss / np.sqrt(2 * np.log(2)), lorentz)
    area = 1 - 2 * lorentz / np.pi  # without the wings outside of the grid
    assert np.allclose(lineshape, exact / area, rtol=2e-4, atol=0)


@pytest.mark.fast
def test_whiting1968(*args, **kwargs):
    """Compare whiting1968 with the same formula written with NumPy

    Written by AI [Claude Opus 5.6]
    """
    from radis.lbl.broadening import whiting1968

    x = np.linspace(0, 20, 500)  # distance to the line center / Voigt width
    for r in (0, 0.05, 0.5, 1):  # Lorentz / Voigt width
        ref = (1 - r) * np.exp(-2.772 * x**2) + r / (1 + 4 * x**2)
        ref += 0.016 * (1 - r) * r * (np.exp(-0.4 * x**2.25) - 10 / (10 + x**2.25))
        result = whiting1968(-0.1 * x, 0.1 * r, 0.1)
        assert np.allclose(result, ref, rtol=5e-5, atol=1e-17)


@pytest.mark.fast
def test_old_broadening_method_name(tmp_path, *args, **kwargs):
    """The old name "voigt_poly" is replaced, in a new calculation and in a saved file

    Written by AI [Claude Opus 5.6]
    """
    from radis import load_spec
    from radis.test.utils import getTestFile

    p = dict(wavenum_min=2000, wavenum_max=2100, molecule="CO", verbose=False)
    assert SpectrumFactory(**p).params.broadening_method == "voigt_schreier2019"
    with pytest.warns(FutureWarning, match="voigt_whiting1968") as record:
        sf = SpectrumFactory(broadening_method="voigt_poly", **p)
    assert record[0].filename == __file__  # the warning shows the line of the user
    assert sf.params.broadening_method == "voigt_whiting1968"
    with pytest.raises(NotImplementedError), pytest.warns(FutureWarning):
        SpectrumFactory(broadening_method="voigt_poly", truncation=None, **p)

    s = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
    s.conditions["broadening_method"] = "voigt_poly"
    file = s.store(str(tmp_path / "old.spec"), compress=False)
    assert load_spec(file).conditions["broadening_method"] == "voigt_whiting1968"


@pytest.mark.fast
@pytest.mark.parametrize("optimization", [None, "LDM-linear", "ladder"])
def test_voigt_low_pressure(optimization, *args, **kwargs):
    """Hot gas at low pressure: compare with a sum of SciPy Voigt profiles, between lines

    The default method is right, and the approximation of Whiting is too high there.

    Written by AI [Claude Opus 5.6]
    """
    from scipy.constants import k
    from scipy.special import voigt_profile

    setup_test_line_databases()
    T, p, error = 1000, 0.01, {}  # K, bar
    for method in ["voigt_schreier2019", "voigt_whiting1968"]:
        sf = SpectrumFactory(
            2150,
            2180,
            wstep=0.001,
            pressure=p,
            mole_fraction=1,
            truncation=30,
            cutoff=0,
            isotope="1",
            # the ladder does not work with Whiting
            optimization=(
                "LDM-linear"
                if (optimization, method) == ("ladder", "voigt_whiting1968")
                else optimization
            ),
            verbose=False,
            warnings="ignore",
            **({} if method == "voigt_schreier2019" else {"broadening_method": method}),
        )
        sf.load_databank("HITRAN-CO-TEST")
        w, abscoeff = sf.eq_spectrum(Tgas=T).get("abscoeff", wunit="cm-1")
        lines = sf.df1
        exact = np.zeros(len(w))
        for w0, S, gamma_L, gamma_G in zip(
            lines.shiftwav, lines.S, lines.hwhm_lorentz, lines.hwhm_gauss
        ):
            sigma = gamma_G / np.sqrt(2 * np.log(2))
            exact += S * voigt_profile(w - w0, sigma, gamma_L)
        exact *= p * 1e5 / (k * T) * 1e-6  # molecules / cm3
        wings = exact < 1e-3 * exact.max()
        error[method] = np.median(np.abs(abscoeff / exact - 1)[wings])
    assert error["voigt_schreier2019"] < 0.01
    assert error["voigt_whiting1968"] > 0.1


@pytest.mark.fast
def test_broadening_methods_different_conditions(
    verbose=True, plot=False, *args, **kwargs
):
    """
    Test direct a polynomial approximation of a Voigt broadening
    vs convolution of Gaussian x Lorentzian for different spectral
    grid resolutions.

    Notes
    -----

    Reference broadening calculated manually with the HWHM formula of
    `HITRAN.org <https://hitran.org/docs/definitions-and-units/>`_
    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO-TEST in ~/radis.json if not there

    # Conditions
    wstep = 0.005
    wmin = 2150.4  # cm-1
    wmax = 2151.4  # cm-1
    truncation = 1  # cm-1

    for T, p, fwhm_lorentz, fwhm_gauss in [
        # K, bar, expected FWHM for Lorentz, gauss (cm-1)
        (3000, 1, 0.02849411, 0.01594728),
        (300, 1, 0.16023415, 0.00504297),
        (3000, 0.01, 0.00028494, 0.01594728),
    ]:

        # %% Calculate with RADIS
        # ----------
        sf = SpectrumFactory(
            wavenum_min=wmin,
            wavenum_max=wmax,
            mole_fraction=1,
            path_length=1,  # doesnt change anything
            wstep=wstep,
            pressure=p,
            truncation=truncation,
            isotope="1",
            verbose=False,
            warnings={
                "MissingSelfBroadeningWarning": "ignore",
                "NegativeEnergiesWarning": "ignore",
                "HighTemperatureWarning": "ignore",
                "OutOfRangeLinesWarning": "ignore",
                "GaussianBroadeningWarning": "ignore",
                "CollisionalBroadeningWarning": "ignore",
            },
        )
        sf.load_databank("HITRAN-CO-TEST")
        # Manually filter line database, keep one line only:
        sf.df0.drop(sf.df0[sf.df0.vu != 1].index, inplace=True)
        assert isclose(sf.df0.wav, 2150.856008)

        # Calculate spectra (different broadening methods)
        sf.params.broadening_method = "voigt_whiting1968"
        s_whiting = sf.eq_spectrum(Tgas=T, name="whiting")
        sf.params.broadening_method = "voigt_schreier2019"
        s_voigt = sf.eq_spectrum(Tgas=T, name="direct")

        # assert broadening FWHM are correct
        assert isclose(2 * sf.df1.hwhm_gauss[0], fwhm_gauss)
        assert isclose(2 * sf.df1.hwhm_lorentz[0], fwhm_lorentz)

        sf.params.broadening_method = "convolve"
        s_convolve = sf.eq_spectrum(Tgas=T, name="convolve")

        # assert broadening FWHM are correct
        assert isclose(2 * sf.df1.hwhm_gauss[0], fwhm_gauss)
        assert isclose(2 * sf.df1.hwhm_lorentz[0], fwhm_lorentz)

        res = get_residual(s_voigt, s_convolve, "abscoeff")

        if verbose:
            print(
                f"{T} K, {p} bar: FWHM lorentz = {2 * sf.df1.hwhm_lorentz[0]:.3f} cm-1, FWHM gauss = {2 * sf.df1.hwhm_gauss[0]:.3f} cm-1"
            )

        if plot:
            plot_diff(
                s_voigt,
                s_convolve,
                "abscoeff",
                title=(
                    rf"T {T} K, p {p} bar: w$_\mathrm{{L}}$ {2 * float(sf.df1.hwhm_lorentz):.3f}, "
                    rf"w$_\mathrm{{G}}$ {float(sf.df1.hwhm_gauss):.3f} cm$^{{-1}}$"
                ),
            )

        # assert all broadening methods match
        assert res < 2e-4
        assert get_residual(s_whiting, s_convolve, "abscoeff") < 2e-4


@pytest.mark.fast
def test_broadening_methods_different_wstep(verbose=True, plot=False, *args, **kwargs):
    """
    Test direct Voigt broadening vs convolution of Gaussian x Lorentzian
    for different spectral grid resolution
    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO-TEST in ~/radis.json if not there

    # Conditions
    T = 3000
    p = 1
    wmin = 2150  # cm-1
    wmax = 2152  # cm-1
    truncation = 5  # cm-1
    neighbour_lines = 5  # cm-1

    for i, wstep in enumerate([0.01, 0.1, 0.5]):

        # %% Calculate with RADIS
        # ----------
        sf = SpectrumFactory(
            wavenum_min=wmin,
            wavenum_max=wmax,
            mole_fraction=1,
            path_length=1,  # doesnt change anything
            wstep=wstep,
            pressure=p,
            truncation=truncation,
            neighbour_lines=neighbour_lines,
            isotope="1",
            optimization=None,
            verbose=False,
            warnings={
                "MissingSelfBroadeningWarning": "ignore",
                "NegativeEnergiesWarning": "ignore",
                "HighTemperatureWarning": "ignore",
                "GaussianBroadeningWarning": "ignore",
                "AccuracyError": "ignore",
                "AccuracyWarning": "ignore",
            },
        )  # 0.2)
        sf.load_databank("HITRAN-CO-TEST")
        #    s = pl.non_eq_spectrum(Tvib=T, Trot=T, Ttrans=T)
        sf.params.broadening_method = "voigt_whiting1968"
        s_voigt = sf.eq_spectrum(Tgas=T, name="direct")

        sf.params.broadening_method = "convolve"
        s_convolve = sf.eq_spectrum(Tgas=T, name="convolve")

        res = get_residual(s_voigt, s_convolve, "abscoeff")

        if verbose:
            print("Residual:", res)

        # plot the last one
        if plot:
            plot_diff(
                s_voigt,
                s_convolve,
                "abscoeff",
                nfig="test_voigt_broadening_methods" + str(i),
                title=f"P {p} bar, T {T} K, wstep {wstep} cm-1",
            )

        assert res < 2e-4


@pytest.mark.fast
def test_broadening_LDM(verbose=True, plot=False, *args, **kwargs):
    """
    Test use of lineshape template for broadening calculation.

    Ensures that results are the same with and without LDM.
    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO-TEST in ~/radis.json if not there

    # Conditions
    T = 3000
    p = 1
    wstep = 0.002
    wmin = 2150  # cm-1
    wmax = 2152  # cm-1
    truncation = 5  # cm-1
    neighbour_lines = 5  # cm-1

    # %% Calculate with RADIS
    # ----------
    sf = SpectrumFactory(
        wavenum_min=wmin,
        wavenum_max=wmax,
        mole_fraction=1,
        path_length=1,  # doesnt change anything
        wstep=wstep,
        pressure=p,
        truncation=truncation,
        neighbour_lines=neighbour_lines,
        optimization=None,
        isotope="1",
        verbose=False,
        warnings={
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "HighTemperatureWarning": "ignore",
            "GaussianBroadeningWarning": "ignore",
        },
    )
    sf.load_databank("HITRAN-CO-TEST")

    # Reference: calculate without LDM
    assert sf.params["optimization"] is None
    s_ref = sf.eq_spectrum(Tgas=T)
    s_ref.name = f"Reference ({s_ref.conditions['calculation_time']:.2f}s)"

    # LDM:
    sf.params["optimization"] = "LDM-linear"
    sf.params.broadening_method = "convolve"
    s_ldm = sf.eq_spectrum(Tgas=T)
    s_ldm.name = f"LDM ({s_ldm.conditions['calculation_time']:.2f}s)"
    # LDM Voigt with Whiting approximation:
    sf.params.broadening_method = "voigt_whiting1968"
    s_ldm_voigt = sf.eq_spectrum(Tgas=T)
    s_ldm_voigt.name = (
        f"LDM Whiting ({s_ldm_voigt.conditions['calculation_time']:.2f}s)"
    )

    # Compare
    res = get_residual(s_ref, s_ldm, "abscoeff")
    res_voigt = get_residual(s_ldm, s_ldm_voigt, "abscoeff")

    if verbose:
        print("Residual:", res)

    # plot the last one
    if plot:
        plot_diff(s_ref, s_ldm, "abscoeff")
        plt.legend()
        plot_diff(s_ldm, s_ldm_voigt, "abscoeff")

    assert res < 1.2e-5
    assert res_voigt < 1e-5


@pytest.mark.fast
@pytest.mark.parametrize(
    "broadening_method", ["voigt_schreier2019", "voigt_whiting1968", "convolve"]
)
@pytest.mark.parametrize("molecule", ["CO", "CO2"])
@pytest.mark.parametrize("chi", ["westlye2022", 3.0])
def test_chi_only_for_co2(broadening_method, molecule, chi):
    """The chi factor lowers the wings of CO2, and is refused for other molecules."""
    sf = SpectrumFactory(
        wavenum_min=2300,
        wavenum_max=2301,
        species=molecule,
        pressure=10,
        broadening_method=broadening_method,
        verbose=False,
    )
    sf.input.Tgas = 1000
    sf.dataframe_type = "pandas"
    sf.wbroad_centered = np.linspace(-5, 5, 1001)
    df = pd.DataFrame({"hwhm_lorentz": [0.1], "hwhm_gauss": [0.01]})
    sf._reset_profiler(0)
    sf.profiler.start("spectrum_calculation", 1)
    sf.profiler.start("spectrum_calc_before_obj", 2)

    uncorrected, *_ = sf._calc_lineshape_LDM(df)
    sf.params.chi = chi
    if molecule != "CO2":
        with pytest.raises(NotImplementedError, match="only exists for CO2"):
            sf._calc_lineshape_LDM(df)
        return
    corrected, *_ = sf._calc_lineshape_LDM(df)

    for l, profiles in uncorrected.items():
        for m, profile in profiles.items():
            assert corrected[l][m][0] < profile[0]
            assert corrected[l][m][-1] < profile[-1]

    if chi == "westlye2022":
        # The automatic exponent must be recalculated if conditions change.
        sf.input.pressure = 0.5
        low_pressure, *_ = sf._calc_lineshape_LDM(df)
        for l, profiles in uncorrected.items():
            for m, profile in profiles.items():
                np.testing.assert_allclose(low_pressure[l][m], profile)


@pytest.mark.fast
def test_broadening_LDM_FT(verbose=True, plot=False, *args, **kwargs):
    """
    Test use of LDM with and without Fourier Transform

    Ensures that results are the same, and compare calculation times.
    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO-TEST in ~/radis.json if not there

    # Conditions
    T = 3000
    p = 1
    wstep = 0.002
    wmin = 2000  # cm-1
    wmax = 2300  # cm-1
    truncation = 10  # cm-1
    neighbour_lines = 10  # cm-1

    # %% Calculate with RADIS
    # ----------
    sf = SpectrumFactory(
        wavenum_min=wmin,
        wavenum_max=wmax,
        mole_fraction=1,
        path_length=1,  # doesnt change anything
        wstep=wstep,
        pressure=p,
        truncation=truncation,
        neighbour_lines=neighbour_lines,
        isotope="1",
        verbose=verbose,
        optimization="LDM-linear",
        warnings={
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "HighTemperatureWarning": "ignore",
            "GaussianBroadeningWarning": "ignore",
        },
    )
    sf.load_databank("HITRAN-CO-TEST")

    # LDM, real space
    if verbose:
        print("\nConvolve version \n")
    sf.params.broadening_method = "convolve"
    s_ldm = sf.eq_spectrum(Tgas=T)
    s_ldm.name = f"LDM ({s_ldm.conditions['calculation_time']:.2f}s)"

    # LDM , with Fourier
    if verbose:
        print("\nFFT version \n")
    sf.params.broadening_method = "fft"
    s_ldm_fft = sf.eq_spectrum(Tgas=T)
    s_ldm_fft.name = f"LDM FFT ({s_ldm_fft.conditions['calculation_time']:.2f}s)"

    # Compare
    res = get_residual(s_ldm, s_ldm_fft, "abscoeff")

    if verbose:
        print("Residual:", res)

    # plot
    if plot:
        plot_diff(s_ldm, s_ldm_fft, "abscoeff")
        plt.legend()

    assert res < 5e-6


# @pytest.mark.fast #not fast, Nicolas Minesi 08/04/2024
def test_broadening_LDM_noneq(verbose=True, plot=False, *args, **kwargs):
    """
    Test Noneq version of LDM and makes sure it gives the same results as the eq
    one when used with Tvib=Trot

    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    setup_test_line_databases()  # add HITRAN-CO2-TEST in ~/radis.json if not there

    # Conditions
    p = 1
    wstep = 0.002
    wmin = 2380  # cm-1
    wmax = 2400  # cm-1
    truncation = 5  # cm-1
    neighbour_lines = 5  # cm-1

    # %% Calculate with RADIS
    # ----------
    sf = SpectrumFactory(
        wavenum_min=wmin,
        wavenum_max=wmax,
        mole_fraction=1,
        path_length=1,  # doesnt change anything
        wstep=wstep,
        pressure=p,
        truncation=truncation,
        neighbour_lines=neighbour_lines,
        isotope="1",
        verbose=3,
        warnings={
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "HighTemperatureWarning": "ignore",
            "GaussianBroadeningWarning": "ignore",
        },
    )
    sf.load_databank("HITRAN-CO2-TEST", load_columns="noneq")

    # LDM:
    sf.params["optimization"] = "LDM-linear"
    s_ldm_eq = sf.eq_spectrum(Tgas=3000)
    s_ldm_eq.name = f"LDM eq ({s_ldm_eq.conditions['calculation_time']:.2f}s)"

    s_ldm_noneq = sf.non_eq_spectrum(Tvib=3000, Trot=3000)
    s_ldm_noneq.name = f"LDM noneq ({s_ldm_noneq.conditions['calculation_time']:.2f}s)"

    # Compare
    res = get_residual(s_ldm_eq, s_ldm_noneq, "radiance_noslit", Iunit="mW/cm2/sr/nm")

    if verbose:
        print("Residual:", res)

    # plot
    if plot:
        plot_diff(s_ldm_eq, s_ldm_noneq)

    assert res <= 1e-4


@pytest.mark.fast
def test_lineshape(*args, **kwargs):
    """``lineshape`` gives the same spectra as ``truncation`` and ``broadening_method``,
    and refuses wrong inputs

    Written by AI [Claude Opus 5.6]
    """
    from radis import calc_spectrum

    setup_test_line_databases()

    def spectrum(molecule="CO", **options):
        databank = {"CO": "HITRAN-CO-TEST", "CO2": "HITRAN-CO2-TEST"}
        return calc_spectrum(
            2250,
            2400,
            molecule=molecule,
            Tgas=700,
            pressure=20,
            mole_fraction=0.1,
            databank={mol: databank[mol] for mol in np.atleast_1d(molecule)},
            verbose=False,
            warnings="ignore",
            **options,
        )

    def same(s1, s2):
        k1, k2 = s1.get("abscoeff")[1], s2.get("abscoeff")[1]
        return np.array_equal(k1, k2, equal_nan=True)

    default, cut = spectrum(), spectrum(truncation=10)
    assert default.conditions["truncation"] == 50
    assert not same(default, cut)
    new, old = "voigt_schreier2019", "voigt_whiting1968"
    for lineshape in (new, {}, {"profile": new}, {"CO": new}):
        assert same(spectrum(lineshape=lineshape), default)
    whiting = spectrum(broadening_method=old)
    assert not same(whiting, default)
    for lineshape in (old, {"profile": old}, {"CO": old}):
        assert same(spectrum(lineshape=lineshape), whiting)
    assert spectrum(lineshape=old).conditions["broadening_method"] == old
    with pytest.raises(ValueError, match="Two different values"):
        spectrum(lineshape=old, broadening_method=new)
    for lineshape in ({"truncation": 10}, {"CO": {"truncation": 10}}):
        assert same(spectrum(lineshape=lineshape), cut)
    assert same(spectrum(lineshape={"truncation": 10}, truncation=10), cut)
    s = spectrum(lineshape={"truncation": None})
    assert s.conditions["truncation"] is None

    # one shape per molecule: the default is used for the one that is not given
    s = spectrum(["CO", "CO2"], lineshape={"CO": {"truncation": 10}})
    assert not same(s, spectrum(["CO", "CO2"]))
    assert not same(s, spectrum(["CO", "CO2"], truncation=10))

    # chi factor: only for CO2, and lines are not cut unless the user asks for it
    chi = {"chi": "westlye2022"}
    for options, truncation in (
        (dict(lineshape=chi), None),
        (dict(lineshape=chi, truncation=20), 20),
        (dict(lineshape={**chi, "truncation": 20}), 20),
        (dict(lineshape=chi, optimization="LDM-linear", neighbour_lines=5), 160),
    ):
        s = spectrum("CO2", **options)
        assert s.conditions["truncation"] == truncation
        assert s.conditions["chi"] == "westlye2022"
    spectrum(["CO", "CO2"], lineshape={"CO2": chi})
    with pytest.raises(NotImplementedError, match="only exists for CO2"):
        spectrum(["CO", "CO2"], lineshape=chi)

    for lineshape, error in (
        ({"chi": "other"}, NotImplementedError),
        ({"chi": 1}, NotImplementedError),
        ("ht", NotImplementedError),
        ({"profile": "ht"}, NotImplementedError),
        ({"trunc": 10}, ValueError),
        ({"truncation": 0}, ValueError),
        ({"truncation": 10}, ValueError),  # not the same as truncation=20
    ):
        with pytest.raises(error):
            spectrum(lineshape=lineshape, truncation=20)


def test_truncations_and_neighbour_lines(*args, **kwargs):
    """Test new truncations introduced in https://github.com/radis/radis/issues/340

    So far: test that all functions work
    More assertion could be added.
    """
    # TODO  . Check on databases with one line that truncation is achieved, etc.

    # %% Test truncation > lines

    conditions = {
        "wavenum_min": 2100,
        "wavenum_max": 2300,
        "molecule": "CO",
        "isotope": "1,2,3",
        "pressure": 20,  # bar
        "Tgas": 700,
        "mole_fraction": 0.1,
        "path_length": 1,
        "databank": "HITRAN-CO-TEST",
    }

    # No Neighbouring lines, only truncation
    from radis import calc_spectrum

    s_lbl_voigt_trunc10 = calc_spectrum(
        **conditions,
        optimization=None,
        truncation=10,
        neighbour_lines=0,
    )
    assert s_lbl_voigt_trunc10.conditions["truncation"] == 10

    # %% Test no truncation

    from radis import calc_spectrum

    s_lbl_voigt_notrunc = calc_spectrum(
        **conditions,
        optimization=None,
        truncation=None,
    )
    assert s_lbl_voigt_notrunc.conditions["truncation"] is None

    # Effect of neighbour lines on both edges of the spectrum:
    assert (
        s_lbl_voigt_notrunc.get("abscoeff")[1][0]
        > s_lbl_voigt_trunc10.get("abscoeff")[1][0]
    )
    assert (
        s_lbl_voigt_notrunc.get("abscoeff")[1][-1]
        > s_lbl_voigt_trunc10.get("abscoeff")[1][-1]
    )

    # Check incompatibilities correctly raise errors:

    import pytest

    with pytest.raises(NotImplementedError) as err:

        calc_spectrum(
            **conditions,
            optimization=None,
            broadening_method="fft",  # = "fft"
            truncation=10,  # truncation != 0
        )
    assert "Lines cannot be truncated with `broadening_method='fft'`" in str(err.value)

    # %% same with optimization=LDM-linear (DIT)
    with pytest.raises(NotImplementedError) as err:
        calc_spectrum(
            **conditions,
            optimization="LDM-linear",
            broadening_method="fft",  # = "fft"
            truncation=10,  # truncation != 0
        )
    assert "Lines cannot be truncated with `broadening_method='fft'`" in str(err.value)

    # Check for negative truncation

    with pytest.raises(ValueError) as err:

        calc_spectrum(
            **conditions,
            optimization=None,
            truncation=-1,  # truncation < 0
        )
    assert (
        "Lineshape truncation can't be negative. Truncation must be > 0 or None to compute lineshape on the full spectral range"
        in str(err.value)
    )

    # %% same with optimization=LDM-linear (DIT)
    with pytest.raises(ValueError) as err:

        calc_spectrum(
            **conditions,
            optimization="LDM-linear",
            truncation=-1,  # truncation < 0
        )
    assert (
        "Lineshape truncation can't be negative. Truncation must be > 0 or None to compute lineshape on the full spectral range"
        in str(err.value)
    )

    # Check for truncation=None

    with pytest.raises(NotImplementedError) as err:

        calc_spectrum(
            **conditions,
            optimization="LDM-linear",
            broadening_method="voigt_whiting1968",
            truncation=None,  # truncation is None
        )
    assert (
        "Currently `broadening_method='voigt_whiting1968'` doesn't support computation of lineshape on the full spectral range, use `broadening_method='fft'` instead or use a truncation value > 0"
        in str(err.value)
    )

    # %% same with optimization=None but for 'fft' broadening method
    with pytest.raises(NotImplementedError) as err:

        calc_spectrum(
            **conditions,
            optimization=None,
            broadening_method="fft",  # = "fft"
            truncation=None,  # truncation is None
        )
    assert (
        "FFT not implemented with `optimization=None`. Try using LDM method with `optimization='LDM-linear'`"
        in str(err.value)
    )

    # %% Test there is DeprecationError raised
    with pytest.raises(DeprecationWarning) as err:
        calc_spectrum(
            **conditions,
            broadening_max_width=20,  # = "fft"
        )
    assert (
        "To keep the current behavior, replace `broadening_max_width=20` with `truncation=10.0"
        in str(err.value)
    )

    # %% Truncation, no neighbour lines : should be ~ same result that without DIT Optimization
    s_dit_voigt_trunc10 = calc_spectrum(
        **conditions,
        optimization="LDM-linear",
        broadening_method="voigt_whiting1968",  # = "fft"
        truncation=10,  # truncation != 0
        neighbour_lines=0,
    )

    assert get_residual(s_lbl_voigt_trunc10, s_dit_voigt_trunc10, "abscoeff") < 2e-5

    # %% LBL Optimization; with neighbour lines
    # Also check it works with floating point division

    s_lbl_voigt_trunc10 = calc_spectrum(
        **conditions,
        optimization=None,
        broadening_method="voigt_whiting1968",
        wstep=0.31,  # floating point division can create issues. We test here.
        truncation=300,
        neighbour_lines=15,
    )
    assert s_lbl_voigt_trunc10.conditions["truncation"] == 300


@pytest.mark.fast
def test_broadening_warnings(*args, **kwargs):
    """Test AccuracyWarning and AccuracyErrors are properly triggered.

    Inspired by https://github.com/radis/radis/issues/186

    Test :py:meth:`~radis.lbl.broadening.BroadenFactory._check_accuracy`

    Examples
    --------

    ::
            AccuracyError: Some lines are too narrow (FWHM ~ 0.0011 cm⁻¹) for
            the current spectral grid (wstep=0.01). Please reduce wstep to (at least)
            below 0.00055 cm⁻¹ or (suggested) 0.00022 cm⁻¹
    """
    import astropy.units as u

    from radis.misc.warning import AccuracyError, AccuracyWarning

    conditions = {
        # "wavenum_min": 667.58 / u.cm,
        # "wavenum_max": 667.61 / u.cm,
        "wavelength_min": 4170 * u.nm,
        "wavelength_max": 4180 * u.nm,
        "molecule": "CO2",
        "isotope": "1",
        "neighbour_lines": 0,
        "verbose": False,
    }

    # Try with low resolution, expect error :
    with pytest.raises(AccuracyError):
        sf = SpectrumFactory(**conditions, wstep=0.02)
        # sf.fetch_databank("hitran")
        sf.load_databank("HITRAN-CO2-TEST")

        sf.eq_spectrum(
            Tgas=234.5,
            pressure=0.00646122 * u.bar,
            mole_fraction=400e-6,
        )

    with pytest.warns(AccuracyWarning):
        sf = SpectrumFactory(**conditions, wstep=0.002)
        # sf.fetch_databank("hitran")
        sf.load_databank("HITRAN-CO2-TEST")

        sf.eq_spectrum(
            Tgas=234.5,
            pressure=0.00646122 * u.bar,
            mole_fraction=400e-6,
        )


# @pytest.mark.needs_config_file
# @pytest.mark.needs_db_HITEMP_CO2_DUNHAM
@pytest.mark.deprecated
def test_abscoeff_continuum(
    plot=False, verbose=2, warnings=True, threshold=0.1, *args, **kwargs
):
    """
    Test calculation with pseudo-continuum

    Assert results on abscoeff dont change


    Notes
    -----

    Uses HITRAN so it can deployed and tested on `Travis CI <https://travis-ci.com/radis/radis>`_, but we should switch
    to HITEMP if some HITEMP files can be downloaded automatically at the
    execution time.

    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    if verbose:
        printm(">>> test_abscoeff_continuum")

    sf = SpectrumFactory(
        # wavelength_min=4200, # old test - required long download of HITRAN
        # wavelength_max=4500, # was also prone to download error during CI and hard to reproduce
        wavelength_min=4165,
        wavelength_max=4200,
        cutoff=1e-23,
        molecule="CO2",
        isotope="1",
        truncation=5,
        path_length=0.1,
        mole_fraction=1e-3,
        medium="vacuum",
        optimization=None,
        verbose=verbose,
    )
    sf.warnings.update(
        {
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "LinestrengthCutoffWarning": "ignore",
            "HighTemperatureWarning": "ignore",
        }
    )
    # sf.fetch_databank(
    #     "hitran"
    # )  # old test - required long download of HITRAN and was also prone to download error during CI and hard to reproduce
    sf.load_databank(
        "HITRAN-CO2-TEST"
    )  # uses HITRAN: not really valid at this temperature, but runs on all machines without install
    sf._export_continuum = True  # activate it

    # Calculate one without pseudo-continuum
    sf.params.pseudo_continuum_threshold = 0
    s1 = sf.eq_spectrum(Tgas=2000)
    s1.name = f"All lines resolved ({s1.conditions['lines_calculated']}) ({s1.conditions['calculation_time']:.1f}s)"
    assert s1.conditions["pseudo_continuum_threshold"] == 0

    # Calculate one with pseudo-continuum
    sf.params.pseudo_continuum_threshold = threshold
    s2 = sf.eq_spectrum(Tgas=2000)
    s2.name = f"Semi-continuum + {s2.conditions['lines_calculated']} lines ({s2.conditions['calculation_time']:.1f}s)"
    assert s2.conditions["pseudo_continuum_threshold"] == threshold
    assert "abscoeff_continuum" in s2.get_vars()

    # Plot
    if plot:
        plot_diff(
            s1,
            s2,
            "radiance_noslit",
            Iunit="µW/cm2/sr/nm",
            nfig="test_abscoeff_continuum: diff",
        )

        s2.plot(
            "abscoeff",
            label="Full spectrum",
            nfig="test_abscoeff_continuum: show continuum",
            force=True,
        )
        s2.plot(
            "abscoeff_continuum",
            nfig="same",
            label=f"Pseudo-continuum ({s2.conditions['lines_in_continuum']} lines in continuum))",
            force=True,
        )
        plt.legend()

    # Compare
    res = get_residual(s1, s2, "abscoeff")
    if verbose:
        printm("residual:", res)

    globals().update(locals())

    assert res < 1.32e-6


# @pytest.mark.needs_config_file
# @pytest.mark.needs_db_HITEMP_CO2_DUNHAM
@pytest.mark.deprecated
def test_noneq_continuum(plot=False, verbose=2, warnings=True, *args, **kwargs):
    """
    Test calculation with pseudo-continuum under nonequilibrium

    Assert results on emisscoeff dont change


    Notes
    -----

    Uses HITRAN so it can deployed and tested on `Travis CI <https://travis-ci.com/radis/radis>`_, but we should switch
    to HITEMP if some HITEMP files can be downloaded automatically at the
    execution time.

    """

    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    if verbose:
        printm(">>> test_noneq_continuum")

    sf = SpectrumFactory(
        wavelength_min=4165,
        wavelength_max=4200,
        cutoff=1e-23,
        molecule="CO2",
        isotope="1",
        truncation=5,
        neighbour_lines=10,
        path_length=0.1,
        mole_fraction=1e-3,
        medium="vacuum",
        optimization=None,
        verbose=verbose,
    )
    sf.warnings.update(
        {
            "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "LinestrengthCutoffWarning": "ignore",
            "HighTemperatureWarning": "ignore",
        }
    )
    sf.load_databank(
        "HITRAN-CO2-TEST"
    )  # uses HITRAN: not really valid at this temperature, but runs on all machines without install
    sf._export_continuum = True  # activate it

    # Calculate one without pseudo-continuum
    sf.params.pseudo_continuum_threshold = 0
    s1 = sf.non_eq_spectrum(Tvib=2000, Trot=1000)
    s1.name = f"All lines resolved ({s1.conditions['lines_calculated']}) ({s1.conditions['calculation_time']:.1f}s)"
    assert s1.conditions["pseudo_continuum_threshold"] == 0

    # Calculate one with pseudo-continuum
    sf.params.pseudo_continuum_threshold = 0.05
    s2 = sf.non_eq_spectrum(Tvib=2000, Trot=1000)
    s2.name = f"Semi-continuum + {s2.conditions['lines_calculated']} lines ({s2.conditions['calculation_time']:.1f}s)"
    assert s2.conditions["pseudo_continuum_threshold"] == 0.05
    assert "abscoeff_continuum" in s2.get_vars()
    assert "emisscoeff_continuum" in s2.get_vars()

    # Plot
    if plot:
        plot_diff(
            s1,
            s2,
            "radiance_noslit",
            Iunit="µW/cm2/sr/nm",
            nfig="test_noneq_continuum: diff",
        )

        plt.figure("test_noneq_continuum: show continuum").clear()
        s2.plot(
            "emisscoeff", label=s2.name, nfig="test_noneq_continuum: show continuum"
        )
        s2.plot(
            "emisscoeff_continuum",
            nfig="same",
            label=f"Pseudo-continuum (aggreg. {s2.conditions['lines_in_continuum']:g} lines)",
            force=True,
        )

    # Compare
    res = get_residual(s1, s2, "abscoeff") + get_residual(s1, s2, "emisscoeff")
    if verbose:
        printm("residual:", res)

    assert res < 5.2e-6


def test_broadening_chunksize_eq(verbose=True, plot=False, *args, **kwargs):
    """
    Test equilibrium spectra with and without chunksize,
    using different optimization strategies
    and ensure that the residual is very small.

    Tests the chunksize implementation introduced for calculation
    of equilibrium spectra in https://github.com/radis/radis/pull/489/

    """
    if plot:  # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

    sf = SpectrumFactory(
        wavenum_min=2000,
        wavenum_max=2300,
        cutoff=1e-27,
        pressure=1,
        isotope="1,2",
        truncation=5,
        molecule="CO",
        neighbour_lines=5,
        path_length=0.1,
        mole_fraction=1e-3,
        wstep=0.001,
        verbose=True,
    )
    sf.fetch_databank("hitran")
    # sf.params.broadening_method = "convolve"
    Tgas = 2000

    # Testing chunksizes with different optimization strategies
    for optimization in [None, "LDM-linear"]:
        sf.params["optimization"] = optimization  # Setting optimization
        sf.misc["chunksize"] = None
        s_no_chunk = sf.eq_spectrum(Tgas=Tgas)
        s_no_chunk.name = f"no chunksize   ({s_no_chunk.c['calculation_time']:.1f}s)"
        assert (
            s_no_chunk.c["chunksize"] is None
        )  # make sure it was taken into account in Spectrum conditions

        sf.misc["chunksize"] = 1e8  # Setting chunksize
        s_chunk = sf.eq_spectrum(Tgas=Tgas)
        s_chunk.name = (
            f"chunksize {sf.misc.chunksize:.1e}  ({s_chunk.c['calculation_time']:.1f}s)"
        )
        assert s_chunk.c["chunksize"] == 1e8

        # TODO @Sagar: add a way to check that number of chunks is not 1 (else
        # we're just computing all lines at the same time and not checking anything)

        # Residual calculation
        res = get_residual(s_no_chunk, s_chunk, "abscoeff")
        assert res < 1e-6
        print(
            f"Res for chunksize = {sf.misc.chunksize}, optimization = {optimization} : {res}"
        )
        if plot:
            plot_diff(
                s_chunk, s_no_chunk, "abscoeff", title=f"Optimization: {optimization}"
            )


# @pytest.mark.fast #not fast due to connection, Nicolas Minesi 08/04/2024
def test_non_air_diluent(verbose=True, plot=False, *args, **kwargs):
    """Test collisional broadening by other species than air and self (resonant)

    Here, broadening by CO2 yields larger Lorentzian HWHM than air. We check that.

    Introduced in https://github.com/radis/radis/pull/495
    """

    sf = SpectrumFactory(
        wavelength_min=4200,
        wavelength_max=4500,
        cutoff=1e-23,
        molecule="CO",
        isotope="1,2",
        truncation=5,
        neighbour_lines=10,
        path_length=0.1,
        mole_fraction=0.1,
        medium="vacuum",
        optimization=None,
        verbose=verbose,
    )
    sf.warnings.update(
        {
            # "MissingSelfBroadeningWarning": "ignore",
            "NegativeEnergiesWarning": "ignore",
            "LinestrengthCutoffWarning": "ignore",
            "HighTemperatureWarning": "ignore",
            "AccuracyWarning": "ignore",
            "PerformanceWarning": "ignore",
        }
    )
    sf.fetch_databank(
        "hitran",
        load_columns=["diluent", "equilibrium"],
        extra_params="all",
        db_use_cached="regen",  # required to download extra broadening parameters
    )
    # set default behavior of missing custom broadening to be an error: ###Depreciated since radis=0.15
    # sf.warnings["MissingDiluentBroadeningWarning"] = "error"
    # sf.warnings["MissingDiluentBroadeningTdepWarning"] = "error"

    # (1) Calculating spectrum for different diluents
    sf.eq_spectrum(Tgas=2000)
    wl1 = sf.df1["hwhm_lorentz"]
    assert sf._diluent == {"air": 0.9}

    sf.eq_spectrum(Tgas=2000, diluent={"CO2": 0.4, "air": 0.5})
    wl2 = sf.df1["hwhm_lorentz"]
    assert sf._diluent == {"CO2": 0.4, "air": 0.5}

    sf.eq_spectrum(Tgas=2000, diluent="CO2")
    wl3 = sf.df1["hwhm_lorentz"]
    assert sf._diluent == {"CO2": 0.9}

    # Assert that broadening by CO2 increased the broadening width :
    assert (wl1 < wl2).all() and (wl2 < wl3).all()

    # (2) Now, ensures that asking broadening by some species not in database raises
    # an error
    with pytest.raises(ValueError):
        sf.eq_spectrum(Tgas=2000, diluent="X")  # "X" is not a real molecule


# @pytest.mark.fast #not fast due to connection, Nicolas Minesi 08/04/2024
def test_diluents_molefraction(verbose=True, plot=False, *args, **kwargs):
    """
    Assert an error is raised when Molefraction (molecule + diluent) < 1 or > 1
    Assert calculations run when Molefraction (molecule + diluent) == 1
    """
    from radis.misc.warning import MoleFractionError

    sf = SpectrumFactory(
        wavelength_min=4200,
        wavelength_max=4500,
        cutoff=1e-23,
        molecule="CO",
        isotope="1,2",
        truncation=5,
        neighbour_lines=10,
        path_length=0.1,
        mole_fraction=0.1,
        medium="vacuum",
        optimization=None,
        verbose=verbose,
        diluent={"CO2": 0.4, "air": 0.2},
    )
    sf.fetch_databank(
        "hitran",
        load_columns=["diluent", "equilibrium"],
        extra_params="all",
        db_use_cached="regen",  # required to download extra broadening parameters
    )
    # set default behavior of missing custom broadening to be an error:
    sf.warnings["MissingDiluentBroadeningWarning"] = "error"
    sf.warnings["MissingDiluentBroadeningTdepWarning"] = "error"

    # Assert an error is raised when Molefraction (molecule + diluent) < 1
    with pytest.raises(MoleFractionError) as err:
        sf.eq_spectrum(Tgas=300, mole_fraction=0.3)
    assert (
        "of molecule and diluents less than 1. Please set appropriate molefraction value of molecule and diluents"
        in str(err.value)
    )

    # Assert an error is raised when Molefraction (molecule + diluent) > 1
    with pytest.raises(MoleFractionError) as err:
        sf.eq_spectrum(Tgas=300, mole_fraction=0.6)
    assert (
        "of molecule and diluents greater than 1. Please set appropriate molefraction value of molecule and diluents."
        in str(err.value)
    )

    # Molefraction (molecule + diluent) == 1
    sf.eq_spectrum(Tgas=300, mole_fraction=0.4)


def _run_testcases(plot=False, verbose=True, *args, **kwargs):

    # Test broadening
    test_broadening_vs_hapi(plot=plot, verbose=verbose, *args, **kwargs)
    test_broadening_methods_different_conditions(
        plot=plot, verbose=verbose, *args, **kwargs
    )
    test_broadening_methods_different_wstep(plot=plot, verbose=verbose, *args, **kwargs)
    test_broadening_LDM(plot=plot, verbose=verbose, *args, **kwargs)
    test_broadening_LDM_FT(plot=plot, verbose=3, *args, **kwargs)
    test_broadening_LDM_noneq(plot=plot, verbose=verbose, *args, **kwargs)
    test_lineshape(*args, **kwargs)
    test_truncations_and_neighbour_lines(*args, **kwargs)
    test_broadening_chunksize_eq(plot=plot, verbose=verbose, *args, **kwargs)

    # Test warnings
    test_broadening_warnings(*args, **kwargs)

    # Test pseudo-continuum
    test_abscoeff_continuum(plot=plot, verbose=verbose, *args, **kwargs)
    test_noneq_continuum(plot=plot, verbose=verbose, *args, **kwargs)

    # Test diluent broadening
    test_non_air_diluent(verbose=verbose, plot=plot, *args, **kwargs)
    test_diluents_molefraction(verbose=verbose, plot=plot, *args, **kwargs)


if __name__ == "__main__":
    test_broadening_methods_different_conditions()
    # printm("test_broadening: ", _run_testcases(plot=True, verbose=True, debug=False))
    # printm("Testing broadening:", pytest.main(["test_broadening.py", "--pdb"]))
