# -*- coding: utf-8 -*-
"""
Test query functions



"""

from os.path import exists, join

import pytest

from radis.misc.utils import NotInstalled, not_installed_vaex_args
from radis.misc.warning import DeprecatedFileWarning

try:
    import vaex
except ImportError:
    vaex = NotInstalled(*not_installed_vaex_args)

# pytestmark = pytest.mark.random_order(disabled=True)


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
def test_fetch_astroquery(verbose=True, *args, **kwargs):
    """Test astroquery"""
    from radis.io.query import fetch_astroquery

    df = fetch_astroquery("CO", 1, 2200, 2400, verbose=verbose, cache=False)

    assert df.iloc[0].id == 5
    assert df.iloc[0].iso == 1


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
def test_fetch_astroquery_empty(verbose=True, *args, **kwargs):
    """Test astroquery: get a spectral range where there are no lines"""
    from radis.io.query import fetch_astroquery

    df = fetch_astroquery(
        2, 1, 25000, 50000, verbose=verbose, cache=False
    )  # 200-400 nm

    assert len(df) == 0


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
def test_fetch_astroquery_cache(verbose=True, *args, **kwargs):
    """Test astroquery cache file generation

    - Cache file is generated
    - Cache file is loaded.
    - Different metadata raises an error
    """
    from astroquery.hitran import Hitran

    from radis.io.query import CACHE_FILE_NAME, fetch_astroquery

    df = fetch_astroquery(
        "CO",
        1,
        2200,
        2400,
        verbose=verbose,
        cache="regen",  # Delete existing cache file if needed
    )

    # assert cache file was created
    assert exists(
        join(
            Hitran.cache_location,
            CACHE_FILE_NAME.format(
                **{"molecule": "CO", "isotope": 1, "wmin": 2200, "wmax": 2400}
            ),
        )
    )

    # Try to load with different metadata: expect a DeprecatedFileError
    with pytest.raises(DeprecatedFileWarning):
        df2 = fetch_astroquery(
            "CO",
            1,
            2200,
            2400,
            verbose=verbose,
            cache="force",  # force load of cache file
            expected_metadata={"not_in_metadata": True},
        )
    # Try to load with correct metadata. Expect to work and return the dataframe
    df2 = fetch_astroquery(
        "CO",
        1,
        2200,
        2400,
        verbose=verbose,
        cache="force",  # force load of cache file
    )
    assert (df == df2).all().all()


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
def test_fetch_hitran_CO_pytables(*args, **kwargs):

    from radis.io.hitran import fetch_hitran
    from radis.test.utils import getTestFile

    df = fetch_hitran(
        "CO",
        local_databases=join(getTestFile("."), "hitran"),
        databank_name="HITRAN-CO-TEST-ENGINE-PYTABLES",
        engine="pytables",
    )

    assert len(df) == 5381
    assert df.wav.min() == 3.40191
    assert df.wav.max() == 14477.377153


# TODO : clean database on each new pytest run ?


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
@pytest.mark.skipif(isinstance(vaex, NotInstalled), reason="Vaex not available")
def test_fetch_hitran_CO_vaex(*args, **kwargs):

    from radis.io.hitran import fetch_hitran
    from radis.test.utils import getTestFile

    df = fetch_hitran(
        "CO",
        local_databases=join(getTestFile("."), "hitran"),
        databank_name="HITRAN-CO-TEST-ENGINE-VAEX",
        engine="vaex",
    )

    assert len(df) == 5381
    assert df.wav.min() == 3.40191
    assert df.wav.max() == 14477.377153


# ignored by pytest with argument -m "not needs_connection"
@pytest.mark.needs_connection
def test_fetch_hitran(*args, **kwargs):

    from radis.io.hitran import fetch_hitran

    df = fetch_hitran("CO")

    assert set(df["iso"]) == {1, 2, 3, 4, 5, 6}
    assert len(df) == 5381
    assert df.wav.min() == 3.40191
    assert df.wav.max() == 14477.377153


def test_hitran_isotopologues(*args, **kwargs):
    """Isotopologues to download are the ones HITRAN actually has, capped at 9"""

    from radis.api.hitranapi import get_hitran_isotopologues

    assert get_hitran_isotopologues("CO") == [1, 2, 3, 4, 5, 6]
    assert get_hitran_isotopologues("H2O") == [1, 2, 3, 4, 5, 6, 7]
    # CO2 has 12 isotopologues; only the first 9 are downloaded
    assert get_hitran_isotopologues("CO2") == list(range(1, 10))


@pytest.mark.fast
def test_check_hitran_isotopologue():
    """Downloaded HITRAN tables must match the requested molecule and isotopologue."""
    import pandas as pd

    from radis.api.hitranapi import _check_hitran_isotopologue

    ok_df = pd.DataFrame({"molec_id": [5, 5], "local_iso_id": [6, 6]})
    assert _check_hitran_isotopologue(ok_df, expected_mol_id=5, expected_iso=6) is None

    wrong_iso = pd.DataFrame({"molec_id": [5, 5], "local_iso_id": [2, 2]})
    assert "isotopologue" in _check_hitran_isotopologue(wrong_iso, 5, 6)

    wrong_mol = pd.DataFrame({"molec_id": [1, 1], "local_iso_id": [1, 1]})
    assert "molecule" in _check_hitran_isotopologue(wrong_mol, 2, 1)

    mixed_iso = pd.DataFrame({"molec_id": [5, 5], "local_iso_id": [6, 2]})
    assert _check_hitran_isotopologue(mixed_iso, 5, 6) is not None


@pytest.mark.fast
def test_hitran_download_retries_wrong_isotopologue_and_raises(tmp_path, monkeypatch):
    """download_and_parse retries on wrong isotopologue, cleans bad cache/files, and raises ConnectionError."""
    import hapi

    from radis.api.hitranapi import HITRANDatabaseManager

    fake_cache = {}
    calls = []

    def fake_fetch(table_name, mol_id, iso, wmin, wmax, **kwargs):
        calls.append((table_name, mol_id, iso))
        tempdir = tmp_path / "temp" / "CO"
        tempdir.mkdir(parents=True, exist_ok=True)
        (tempdir / f"{table_name}.data").write_bytes(b"dummy\n")
        (tempdir / f"{table_name}.header").write_bytes(b"header\n")
        # Return iso=2 when iso=6 was requested (mirrors #1049 CI failure)
        fake_cache[table_name] = {
            "data": {"molec_id": [mol_id, mol_id], "local_iso_id": [2, 2]}
        }

    monkeypatch.setattr(hapi, "LOCAL_TABLE_CACHE", fake_cache)
    monkeypatch.setattr(hapi, "db_begin", lambda d: None)
    monkeypatch.setattr(hapi, "fetch", fake_fetch)
    monkeypatch.setattr("radis.api.hitranapi.get_hitran_isotopologues", lambda m: [6])
    monkeypatch.setattr("time.sleep", lambda s: None)

    mgr = HITRANDatabaseManager(
        name="HITRAN-CO-test",
        molecule="CO",
        local_databases=str(tmp_path),
        engine="pytables",
        verbose=False,
    )
    mgr.tempdir = str(tmp_path / "temp")

    with pytest.warns(UserWarning, match="Wrong data returned by HITRAN"):
        with pytest.raises(ConnectionError, match="wrong molecule/isotopologue"):
            mgr.download_and_parse(str(tmp_path / "CO.h5"))

    assert len(calls) == 3
    assert "CO_6" not in fake_cache
    assert not (tmp_path / "temp" / "CO" / "CO_6.data").exists()
    assert not (tmp_path / "temp" / "CO" / "CO_6.header").exists()


@pytest.mark.fast
def test_hitran_download_recovers_after_wrong_isotopologue(tmp_path, monkeypatch):
    """download_and_parse succeeds if a retry returns the requested isotopologue."""
    import hapi

    from radis.api.hitranapi import HITRANDatabaseManager

    class _StopAfterDownload(Exception):
        pass

    fake_cache = {}
    attempts = {"n": 0}

    def fake_fetch(table_name, mol_id, iso, wmin, wmax, **kwargs):
        attempts["n"] += 1
        tempdir = tmp_path / "temp" / "CO"
        tempdir.mkdir(parents=True, exist_ok=True)
        (tempdir / f"{table_name}.data").write_bytes(b"dummy\n")
        (tempdir / f"{table_name}.header").write_bytes(b"header\n")
        returned_iso = 2 if attempts["n"] == 1 else iso
        fake_cache[table_name] = {
            "data": {"molec_id": [mol_id], "local_iso_id": [returned_iso]}
        }

    monkeypatch.setattr(hapi, "LOCAL_TABLE_CACHE", fake_cache)
    monkeypatch.setattr(hapi, "db_begin", lambda d: None)
    monkeypatch.setattr(hapi, "fetch", fake_fetch)
    monkeypatch.setattr("radis.api.hitranapi.get_hitran_isotopologues", lambda m: [6])
    monkeypatch.setattr("time.sleep", lambda s: None)

    mgr = HITRANDatabaseManager(
        name="HITRAN-CO-test",
        molecule="CO",
        local_databases=str(tmp_path),
        engine="pytables",
        verbose=False,
    )
    mgr.tempdir = str(tmp_path / "temp")
    monkeypatch.setattr(
        mgr, "get_datafile_manager", lambda: (_ for _ in ()).throw(_StopAfterDownload())
    )

    with pytest.warns(UserWarning, match="Wrong data returned by HITRAN"):
        with pytest.raises(_StopAfterDownload):
            mgr.download_and_parse(str(tmp_path / "CO.h5"))

    assert attempts["n"] == 2
    assert fake_cache["CO_6"]["data"]["local_iso_id"] == [6]


@pytest.mark.needs_connection
def test_calc_hitran_spectrum(verbose=True, plot=False, *args, **kwargs):
    """
    Test full range & partial loading of CO spectrum
    """

    from radis import spectrum_test

    # The main thing here is to make sure the two function calls work:
    s = spectrum_test(databank=("hitran", "full"), name="full range", verbose=verbose)
    s2 = spectrum_test(
        databank=("hitran", "range"), name="partial range", verbose=verbose
    )

    if plot:
        import matplotlib.pyplot as plt

        from radis import plot_diff

        # Make sure matplotlib is interactive so that test are not stuck in pytest
        plt.ion()

        plot_diff(s, s2, method="ratio")

    # assert s == s2
    # Note: tiny differences (0.56%) probably due to how data is stored on disk
    assert s.compare_with(s2, spectra_only="abscoeff", rtol=0.007, plot=plot)

    return


@pytest.mark.needs_connection
@pytest.mark.skipif(isinstance(vaex, NotInstalled), reason="Vaex not available")
def test_pytable_vs_vaex(verbose=True):
    import numpy as np
    from astropy import units as u

    from radis import SpectrumFactory

    conditions = {
        "wmin": 2116 / u.cm,
        "wmax": 2123 / u.cm,
        "molecule": "CO",
        "isotope": "2",
        "pressure": 1.01325,  # bar
        "mole_fraction": 0.1,
        "path_length": 1,  # cm
        "broadening_method": "fft",
        "verbose": verbose,
    }
    Tgas = 1000
    sf_exo_pytables = SpectrumFactory(**conditions)
    sf_exo_pytables.fetch_databank(
        "exomol",
        database="Li2015",
        memory_mapping_engine="pytables",
        db_use_cached="regen",
    )
    s_exo_pytables = sf_exo_pytables.eq_spectrum(Tgas=Tgas * u.K, path_length=1 * u.cm)

    sf_exo_vaex = SpectrumFactory(**conditions)
    sf_exo_vaex.fetch_databank(
        "exomol", database="Li2015", memory_mapping_engine="vaex", db_use_cached="regen"
    )
    s_exo_vaex = sf_exo_vaex.eq_spectrum(Tgas=Tgas * u.K, path_length=1 * u.cm)

    for key in ["Tdpair", "airbrd", "selbrd", "selbrd_Tdpair"]:
        assert (sf_exo_vaex.df0[key] == sf_exo_pytables.df0[key]).all()

    assert np.isclose(
        s_exo_vaex.get_integral("abscoeff"),
        s_exo_pytables.get_integral("abscoeff"),
    )  # s_exo_vaex.get_integral("abscoeff") - s_exo_pytables.get_integral("abscoeff") = 0.0


def _run_testcases(verbose=True, *args, **kwargs):

    test_fetch_astroquery(verbose=verbose, *args, **kwargs)
    # test_fetch_astroquery_empty(verbose=verbose, *args, **kwargs)
    # test_fetch_astroquery_cache(verbose=verbose, *args, **kwargs)
    # test_fetch_hitran_CO_pytables(*args, **kwargs)
    # test_fetch_hitran_CO_vaex(*args, **kwargs)
    # test_fetch_hitran(*args, **kwargs)
    test_calc_hitran_spectrum(*args, **kwargs)
    # test_pytable_vs_vaex(verbose=verbose)


if __name__ == "__main__":
    # test_fetch_hitran()
    print("test_query.py: ", _run_testcases(verbose=True, plot=True))
