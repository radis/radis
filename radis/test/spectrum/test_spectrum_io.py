# -*- coding: utf-8 -*-
"""
Test spectrum creation / export
"""

import astropy.units as u
import numpy as np
import pytest

from radis import Spectrum, get_residual, spectrum_test

# Vacuum wavelengths, as specutils assumes
LAM_VAC = np.linspace(500, 501, 11) * u.nm
FLUX = np.arange(1.0, 12.0) * u.Unit("erg cm-2 s-1 AA-1")


@pytest.mark.fast
def test_specutils_io(verbose=True, plot=False, *args, **kwargs):
    """Test Radis/specutils  interface in particular when dealing with wavelengths

    see https://github.com/radis/radis/pull/499
    """

    s = spectrum_test().take("transmittance_noslit")

    processed_spec = Spectrum.from_array(
        *s.get("transmittance_noslit", wunit="nm"),
        "transmittance_noslit",
        wunit="nm",
        Iunit="",
    )

    with pytest.raises(ValueError) as err:

        spec_u = processed_spec.to_specutils(
            "transmittance_noslit", wunit="nm_air", Iunit="default"
        )
        assert (
            "specutil's Spectrum will only handle wavelengths as seen in vacuum"
            in str(err)
        )

    spec_u = processed_spec.to_specutils(
        "transmittance_noslit", wunit="nm_vac", Iunit="default"
    )

    if plot:

        import matplotlib.pyplot as plt

        s.plot("transmittance_noslit", wunit="nm_vac", lw=5)
        plt.plot(spec_u.wavelength.to("nm"), spec_u.flux, lw=3)
        plt.xlim((4591.91, 4597.57))

    assert spec_u.meta["waveunit"] == "nm_vac"  # was corrected properly
    # Reverse

    s2 = Spectrum.from_specutils(spec_u, "transmittance_noslit")

    if plot:

        s2.plot("transmittance_noslit", wunit="nm_vac", lw=1, nfig="same")

    assert get_residual(s, s2, "transmittance_noslit", ignore_nan=True) < 1e-9


@pytest.mark.fast
@pytest.mark.parametrize(
    "unit",
    [u.AA, u.nm, u.um, u.cm, u.cm**-1, u.Hz, u.eV],
    ids=["AA", "nm", "um", "cm", "cm-1", "Hz", "eV"],
)
def test_from_specutils_roundtrip(unit):
    """specutils -> RADIS -> specutils must preserve vacuum wavelengths whatever
    the unit of the spectral axis (Å and µm used to be read as air, ``cm`` as a
    wavenumber, and Hz / eV crashed)."""
    SuSpectrum = pytest.importorskip("specutils").Spectrum

    spec = SuSpectrum(
        spectral_axis=LAM_VAC.to(unit, equivalencies=u.spectral()), flux=FLUX
    )
    s = Spectrum.from_specutils(spec)
    assert s.get_waveunit() == ("nm_vac" if unit.is_equivalent(u.m) else "cm-1")

    back = s.to_specutils()
    lam = back.spectral_axis.to_value(u.nm, equivalencies=u.spectral())
    order = np.argsort(lam)  # compare in wavelength order
    np.testing.assert_allclose(lam[order], LAM_VAC.value, atol=1e-9)
    np.testing.assert_allclose(back.flux.value[order], FLUX.value)


@pytest.mark.fast
def test_from_specutils_converted_axis_keeps_metadata_consistent():
    """RADIS -> specutils -> Å -> RADIS used to fail because the metadata said
    ``nm_vac`` while the axis was labelled as air."""
    pytest.importorskip("specutils")

    s0 = Spectrum.from_array(
        LAM_VAC.value,
        FLUX.value,
        "radiance",
        wunit="nm_vac",
        Iunit="erg cm-2 s-1 AA-1",
    )
    spec_aa = s0.to_specutils().with_spectral_axis_unit(u.AA)
    assert spec_aa.meta["waveunit"] == "nm_vac"

    s = Spectrum.from_specutils(spec_aa)
    assert s.get_waveunit() == "nm_vac"
    assert s.c["waveunit"] == "nm_vac"
    w, _ = s.get("radiance", wunit="nm_vac")
    np.testing.assert_allclose(np.sort(w), LAM_VAC.value, atol=1e-9)


@pytest.mark.fast
def test_from_specutils_non_spectral_axis_raises():
    """A pixel axis cannot be interpreted as wavelength or wavenumber."""
    SuSpectrum = pytest.importorskip("specutils").Spectrum

    spec = SuSpectrum(spectral_axis=np.arange(11.0) * u.pix, flux=FLUX)
    with pytest.raises(ValueError, match="Cannot convert a spectral axis"):
        Spectrum.from_specutils(spec)


@pytest.mark.fast
def test_reading_from_Matlab(verbose=True, plot=False, *args, **kwargs):
    """Test creating a Spectrum from a Matlab file with
    :py:meth:`~radis.spectrum.spectrum.Spectrum.from_mat`
    """

    from radis import Spectrum
    from radis.test.utils import getTestFile

    s = Spectrum.from_mat(
        getTestFile("trimmed_1857_VoigtCO_Minesi.mat"),
        "absorbance",
        wunit="cm-1",
        unit="",
        index=10,
    )

    import numpy as np

    assert np.isclose(s.get("absorbance")[0][100], 2011.5356487633755)
    assert np.isclose(s.get("absorbance")[1][100], 0.005560075444710532)


def test_xsc_io(plot=False, *args, **kwargs):
    """Test Spectrum created from manually downloaded hitran cross section"""

    from radis.phys.units import Unit as u
    from radis.test.utils import getTestFile

    datafile = "CH3COCH3_233.4_375.2_700.0-1780.0_13.xsc"

    s = Spectrum.from_xsc(getTestFile(datafile))

    assert s.c["Tgas"] == 233.4 * u("K")
    assert s.c["pressure"] == 375.2 * u("Torr")

    if plot:
        s.plot()


if __name__ == "__main__":
    test_specutils_io(plot=True)
    test_reading_from_Matlab(plot=True)
    test_xsc_io(plot=True)
