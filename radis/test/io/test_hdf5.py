# -*- coding: utf-8 -*-
"""
Created on Tue Jan 26 20:36:38 2021

@author: erwan
"""

import pytest

from radis.api.hdf5 import DataFileManager, hdf2df
from radis.io.hitran import fetch_hitran
from radis.misc.config import getDatabankEntries
from radis.misc.utils import NotInstalled, not_installed_vaex_args

try:
    import vaex
except ImportError:
    vaex = NotInstalled(*not_installed_vaex_args)


@pytest.mark.fast
@pytest.mark.skipif(isinstance(vaex, NotInstalled), reason="Vaex not available")
def test_hdf5_io_engines(*args, **kwargs):
    """Test different engines implemented in :py:class:`radis.api.hdf5.DataFileManager`"""

    import os
    from os.path import exists

    for file in ["test_pytables.h5", "test_h5py.h5"]:
        if exists(file):
            os.remove(file)

    # Test data
    import h5py
    import numpy as np
    import pandas as pd

    df0 = pd.DataFrame({"a": np.arange(10) ** 2, "b": np.arange(10) ** 3})
    metadata0 = {"some_metadata": True}
    # ... a Pandas HDFStore file
    df0.to_hdf("test_pytables.h5", key="df")
    # ... a h5py file with same content
    with h5py.File("test_h5py.h5", "w") as f:
        # group = f.create_group("df")
        for c in df0.columns:
            f.create_dataset(c, data=df0[c])

    # Test Pytables engine : add_metadata ; load ; read_metadata
    manager = DataFileManager(engine="pytables")
    manager.add_metadata("test_pytables.h5", metadata0)

    df = manager.read("test_pytables.h5")
    assert (df == df0).all().all()
    assert manager.read_metadata("test_pytables.h5") == metadata0

    # Test h5py engine : add_metadata ; load ; read_metadata
    manager = DataFileManager(engine="h5py")
    manager.add_metadata("test_h5py.h5", metadata0, key=None)
    df = manager.read("test_h5py.h5", key=None)
    assert (df == df0).all().all()
    assert manager.read_metadata("test_h5py.h5") == metadata0

    # Test vaex engine : add_metadata ; load ; read_
    # .. also able to read h5py files
    manager = DataFileManager(engine="vaex")
    manager.add_metadata("test_h5py.h5", metadata0, key=None)
    df = manager.read("test_h5py.h5", key=None)
    # this time; df is a vaex DataFrame
    # ... it keeps the file open so we should close the file handle
    assert (df.to_pandas_df() == df0).all().all()
    df.close()
    assert manager.read_metadata("test_h5py.h5", key=None) == metadata0

    # Test get_columns function of DataFileManager
    # For vaex
    manager = DataFileManager(engine="vaex")
    assert list(manager.get_columns("test_h5py.h5")) == ["a", "b"]

    # For pytables
    manager = DataFileManager(engine="pytables")
    assert list(manager.get_columns("test_pytables.h5")) == ["a", "b"]


@pytest.mark.fast
def test_get_columns_feather(tmp_path):
    """Test :py:meth:`~radis.api.hdf5.DataFileManager.get_columns` with the
    feather engine. See https://github.com/radis/radis/issues/1059"""
    import pandas as pd

    file = str(tmp_path / "test_feather.feather")
    pd.DataFrame({"a": [1, 3], "b": [2, 4]}).to_feather(file)

    manager = DataFileManager(engine="feather")
    assert list(manager.get_columns(file)) == ["a", "b"]


@pytest.mark.needs_connection
def test_local_hdf5_lines_loading(*args, **kwargs):
    """
    We use the OH HITRAN line database to test :py:func:`~radis.io.hitemp.fetch_hitran`
    and :py:func:`~radis.api.hdf5.hdf2df`

    - Partial loading (only specific wavenumbers)
    - Only certain isotopes
    - Only certain columns

    """

    fetch_hitran("OH")  # to initialize the database

    path = getDatabankEntries("HITRAN-OH")["path"]

    # Initialize the database
    fetch_hitran("OH")
    path = getDatabankEntries("HITRAN-OH")["path"][0]
    df = hdf2df(path)
    wmin, wmax = df.wav.min(), df.wav.max()
    assert wmin < 2300  # needed for next test to be valid
    assert wmax > 2500  # needed for next test to be valid
    assert len(df.columns) > 5  # many columns loaded by default
    assert len(df.iso.unique()) > 1

    # Test loading only certain columns
    df = hdf2df(path, columns=["wav", "int"])
    assert len(df.columns) == 2 and "wav" in df.columns and "int" in df.columns

    # Test loading only certain isotopes
    df = hdf2df(path, isotope="2")
    assert df.iso.unique() == 2

    # Test partial loading of wavenumbers
    df = hdf2df(path, load_wavenum_min=2300, load_wavenum_max=2500)
    assert df.wav.min() >= 2300
    assert df.wav.max() <= 2500

    # Test with only one
    assert hdf2df(path, load_wavenum_min=2300).wav.min() >= 2300

    # Test with the other
    assert hdf2df(path, load_wavenum_max=2500).wav.max() <= 2500


@pytest.mark.fast
@pytest.mark.parametrize(
    "selection, expected_wav",
    [
        ({"within": [("iso", "2")]}, [2001.0]),
        ({"within": [("iso", "1,2")]}, [2000.0, 2001.0, 2002.0]),
        ({"lower_bound": [("wav", 2001.5)]}, [2002.0]),
        ({"upper_bound": [("wav", 2000.5)]}, [2000.0]),
        ({"lower_bound": [("wav", 1999)]}, [2000.0, 2001.0, 2002.0]),
        ({}, [2000.0, 2001.0, 2002.0]),
    ],
)
def test_feather_load_applies_selection(tmp_path, selection, expected_wav):
    """The feather engine applies ``within`` / ``lower_bound`` / ``upper_bound``
    in :py:meth:`~radis.api.hdf5.DataFileManager.load` like pytables does.

    See https://github.com/radis/radis/issues/1054
    """
    pytest.importorskip("pyarrow")
    import pandas as pd

    df0 = pd.DataFrame(
        {
            "wav": [2000.0, 2001.0, 2002.0],
            "iso": [1, 2, 1],
            "int": [1e-20, 2e-20, 3e-20],
        }
    )
    fname_feather = str(tmp_path / "lines.feather")
    df0.to_feather(fname_feather)
    fname_h5 = str(tmp_path / "lines.h5")
    DataFileManager("pytables").write(
        fname_h5, df0, append=False, data_columns=["wav", "iso"]
    )

    df_feather = DataFileManager("feather").load(fname_feather, **selection)
    df_pytables = DataFileManager("pytables").load(fname_h5, **selection)

    assert list(df_feather["wav"]) == expected_wav
    pd.testing.assert_frame_equal(df_feather, df_pytables)


if __name__ == "__main__":
    test_hdf5_io_engines()
    test_local_hdf5_lines_loading()
