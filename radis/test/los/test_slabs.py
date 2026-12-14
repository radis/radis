# -*- coding: utf-8 -*-
"""

Examples
--------

Run all tests::

    pytest      # (in command line, in project folder)

Run only fast tests (i.e: tests that a  'fast' label)::

    pytest -m fast



"""

import numpy as np
import pandas as pd
import pytest

from radis.los.slabs import MergeSlabs, SerialSlabs


@pytest.mark.fast
def test_merge_slabs(
    verbose=True,
    plot=False,
    close_plots=True,
    warnings=True,
    *args,
    **kwargs,
):
    """Merge 10 slabs with 1/10 of concentration, and compare the results.
    Ensure error is < 0.1%

    Note that we won't have exactly the same results as the broadening is not
    updated in MergeSlabs
    """

    import matplotlib.pyplot as plt

    from radis.test.utils import getTestFile
    from radis.tools.database import load_spec

    if plot:
        plt.ion()  # dont get stuck with Matplotlib if executing through pytest
        if close_plots:
            plt.close("all")

    for optically_thin in [True, False]:

        # Get Some spectra
        s1 = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
        s2 = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.5.spec"), binary=True)
        s1.update("all")
        s2.update("all")

        # Merge 50 times s1 in the same slab
        s50 = [s1] * 50
        s1N = MergeSlabs(*s50, optically_thin=optically_thin)

        if plot:
            for k in ["radiance_noslit"]:  # , 'transmittance_noslit']:
                s2.plot(k, lw=3, label="1x[CO=0.5]")
                s1N.plot(k, nfig="same", label="50x[CO=0.01]")
                plt.legend()
                plt.title(f"Optically thin: {optically_thin}")
                plt.tight_layout()

        if verbose:
            print("test_merge_slabs")
            print(
                f"... Compare 50x[CO=0.01] vs 1x[CON=0.5] (optically thin: {optically_thin})"
            )
            print(
                f"... Difference: {abs(s1N.get_power() / s2.get_power() - 1) * 100:.2f}%"
            )
        assert np.isclose(s2.get_power(), s1N.get_power(), 1.5e-2)


@pytest.mark.fast
def test_merge_slabs_resample_intersect(verbose=True, *args, **kwargs):
    """Test MergeSlabs with resample='intersect' option."""
    from radis.spectrum.operations import crop
    from radis.test.utils import getTestFile
    from radis.tools.database import load_spec

    s = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
    s.update("all")
    s1 = crop(s, 2000, 2200, "cm-1", inplace=False)
    s2 = crop(s, 2100, 2300, "cm-1", inplace=False)
    s_merged = MergeSlabs(s1, s2, resample="intersect")
    w, _ = s_merged.get("radiance_noslit")
    assert np.isclose(w.min(), 2100)
    assert np.isclose(w.max(), 2200)


@pytest.mark.fast
def test_equilibrium_condition():
    """See issue #370

    'thermal_equilibrium' is used to recompute some spectral arrays from others,
    it is important to make sure a line-of-sight doesn't assume thermal equilibrium wrongly
    """

    from radis.test.utils import getTestFile
    from radis.tools.database import load_spec

    s1 = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
    s2 = s1.copy()

    s2.conditions["thermal_equilibrium"] = False
    assert s1.conditions["thermal_equilibrium"] == True
    assert s2.conditions["thermal_equilibrium"] == False

    # Test MergeSlabs
    assert (s1 // s1).is_at_equilibrium() == True
    assert (s2 // s2).is_at_equilibrium() == False
    assert (s1 // s2).is_at_equilibrium() == False
    assert (s2 // s1).is_at_equilibrium() == False

    # Test SerialSlabs
    assert (s1 < s1).is_at_equilibrium() == False
    assert (s2 < s2).is_at_equilibrium() == False
    assert (s1 < s2).is_at_equilibrium() == False
    assert (s2 < s1).is_at_equilibrium() == False


@pytest.mark.fast
def test_serial_slabs_transmittance(
    verbose=True, plot=False, warnings=True, *args, **kwargs
):
    """Add some slabs in series, ensure that overall transmittance decreases
    Also check that some quantities are propagated (like path length?)

    """

    import matplotlib.pyplot as plt

    from radis.test.utils import getTestFile
    from radis.tools.database import load_spec

    if plot:
        plt.ion()  # dont get stuck with Matplotlib if executing through pytest

    # Get Some spectra
    s = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.5.spec"), binary=True)
    #    s.update('all')
    assert "transmittance_noslit" not in s.get_vars()

    s_los = SerialSlabs(s, s, s)

    w, T = s_los.get("transmittance_noslit")
    # note that it was calculated despite transmittance not in the initial
    # spectrum

    s.update("transmittance_noslit")  # get from abscoeff
    w1, T1 = s.get("transmittance_noslit")

    # Check it looks alright
    assert (T <= T1).all()
    assert (T != T1).any()
    assert (w == w1).all()

    # because they were the same slabs, intensive conditions should have been propagated
    assert s.conditions["Tgas"] == s_los.conditions["Tgas"]
    # but extensive shouldnt:
    assert s.conditions["path_length"] * 3 == s_los.conditions["path_length"]

    if verbose:
        print("Tested Serialslabs transmittance decreases s1>s2: OK")


@pytest.mark.fast
def test_serial_slabs_radiance(
    verbose=True, plot=False, warnings=True, *args, **kwargs
):
    """Add some slabs in series under optically thin conditions, ensures
    that radiance is about the sum of all.
    """

    import matplotlib.pyplot as plt

    from radis.test.utils import getTestFile
    from radis.tools.database import load_spec

    if plot:
        plt.ion()  # dont get stuck with Matplotlib if executing through pytest

    # Get Some spectra
    s = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
    s.update("radiance_noslit")

    s_los = SerialSlabs(s, s)

    w, I = s_los.get("radiance_noslit")
    w1, I1 = s.get("radiance_noslit")

    if plot:
        s.plot(nfig="test_serial_slabs_radiance", lw=2)
        plt.title("s>s for almost optically thin conditions")
        s_los.plot(nfig="same")

    # Check it looks alright
    assert np.allclose(I, 2 * I1, rtol=1e-3)

    if verbose:
        print(
            "Tested Serialslabs radiance is added when approximately optically thin: OK"
        )

    # Test operators
    s_serial = s > s
    assert s_serial == s_los


@pytest.mark.fast
def test_loaded_spectrum_lines_without_id(tmp_path):
    """Ensure load_spec, MergeSlabs, and line_survey work when lines lack id."""
    from radis.spectrum import Spectrum
    from radis.tools.database import load_spec

    wav = np.linspace(2100.0, 2110.0, 50)
    abscoeff = np.full_like(wav, 0.01)

    co_lines = pd.DataFrame(
        {
            "wav": [2102.0, 2105.0],
            "shiftwav": [2102.0, 2105.0],
            "int": [1e-20, 2e-20],
            "S": [1e-20, 2e-20],
            "vu": [1, 2],
            "vl": [0, 1],
            "jl": [1, 2],
            "branch": ["P", "R"],
            "iso": [1, 1],
            "A": [1.0, 1.0],
            "fwhm_voigt": [0.1, 0.1],
            "El": [100.0, 200.0],
        }
    )
    co_lines.attrs["id"] = 5
    co_cond = {
        "wavenum_min": 2100.0,
        "wavenum_max": 2110.0,
        "species": "CO",
        "isotope": "1",
        "dbformat": "hitran",
        "path_length": 1.0,
        "Tgas": 700.0,
        "mole_fraction": 0.1,
        "cutoff": 0.0,
        "medium": "air",
        "waveunit": "cm-1",
        "thermal_equilibrium": True,
        "db_use_cached": True,
    }
    co_spec = Spectrum(
        {"wavenumber": wav, "abscoeff": abscoeff},
        lines=co_lines,
        conditions=co_cond,
        cond_units={"path_length": "cm"},
        units={"abscoeff": "cm-1", "wavenumber": "cm-1"},
    )
    co_file = tmp_path / "co_lines.spec"
    co_spec.store(str(co_file), discard=[], compress=False)

    loaded_co = load_spec(str(co_file), binary=False)
    assert "id" not in loaded_co.lines

    survey_html = tmp_path / "survey.html"
    loaded_co.line_survey(
        overlay="abscoeff",
        barwidth="fwhm_voigt",
        writefile=str(survey_html),
    )
    assert survey_html.exists()

    merged = MergeSlabs(loaded_co, loaded_co)
    assert (merged.lines["id"] == 5).all()

    co2_lines = pd.DataFrame(
        {
            "wav": [2102.0, 2105.0],
            "int": [1e-20, 2e-20],
            "v1u": [1, 2],
            "v1l": [0, 1],
        }
    )
    co2_cond = dict(co_cond, species="CO2")
    co2_spec = Spectrum(
        {"wavenumber": wav, "abscoeff": abscoeff},
        lines=co2_lines,
        conditions=co2_cond,
        cond_units={"path_length": "cm"},
        units={"abscoeff": "cm-1", "wavenumber": "cm-1"},
    )
    co2_file = tmp_path / "co2_lines.spec"
    co2_spec.store(str(co2_file), discard=[], compress=False)

    loaded_co2 = load_spec(str(co2_file), binary=False)
    assert "v1u" in loaded_co2.lines


def _run_testcases(
    verbose=True,
    plot=True,
    close_plots=True,
    warnings=True,
    *args,
    **kwargs,
):

    test_merge_slabs(
        verbose=verbose,
        plot=plot,
        close_plots=close_plots,
        warnings=warnings,
        *args,
        **kwargs,
    )

    test_serial_slabs_transmittance(
        verbose=verbose, plot=plot, warnings=warnings, *args, **kwargs
    )

    test_serial_slabs_radiance(
        verbose=verbose, plot=plot, warnings=warnings, *args, **kwargs
    )

    test_equilibrium_condition()


if __name__ == "__main__":
    print("test_slabs: ", _run_testcases(verbose=True))
