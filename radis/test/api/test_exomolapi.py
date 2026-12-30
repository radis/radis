import numpy as np
import pytest

from radis.api.exomolapi import _map_m0_parameter, check_code_level


@pytest.mark.fast
@pytest.mark.parametrize("bdat_list", [["a1"], ["a0", "a1"], ["a1", "a0"]])
def test_check_bdat_a1(bdat_list):
    bdat = {}
    bdat["code"] = bdat_list
    assert check_code_level(bdat) == "a1"


@pytest.mark.fast
@pytest.mark.parametrize("bdat_list", [["a0"]])
def test_check_bdat_a0(bdat_list):
    bdat = {}
    bdat["code"] = bdat_list
    assert check_code_level(bdat) == "a0"


@pytest.mark.fast
@pytest.mark.parametrize("bdat_list", [["a0", "a1", "a2"]])
def test_check_bdat_no_code_level(bdat_list):
    """a2 is not a valid code level"""
    bdat = {}
    bdat["code"] = bdat_list
    assert check_code_level(bdat) == None


@pytest.mark.fast
def test_map_m0_parameter_replaces_missing_values():
    import pandas as pd

    values = pd.Series([1, 2, 3])
    mapped, missing_count = _map_m0_parameter(values, {1: 0.1, 2: np.nan}, 0.07)

    assert missing_count == 2
    assert mapped.tolist() == [0.1, 0.07, 0.07]


@pytest.mark.fast
def test_make_j2b_beyond_table_uses_last_jlower():
    """J'' above the .broad table get the values of its largest J'' (as PyExoCross),
    J'' missing inside the table keep the defaults"""
    import pandas as pd

    from radis.api.exomolapi import make_j2b
    from radis.misc.warning import AccuracyWarning

    bdat = pd.DataFrame(
        {
            "code": ["a0", "a0", "a0"],
            "alpha_ref": [0.09, 0.08, 0.06],
            "n_Texp": [0.6, 0.55, 0.45],
            "jlower": [0, 1, 3],
        }
    )
    with pytest.warns(AccuracyWarning):
        j2alpha_ref, j2n_Texp = make_j2b(
            bdat, alpha_ref_default=0.07, n_Texp_default=0.5, jlower_max=6
        )
    assert j2alpha_ref.tolist() == [0.09, 0.08, 0.07, 0.06, 0.06, 0.06, 0.06]
    assert j2n_Texp.tolist() == [0.6, 0.55, 0.5, 0.45, 0.45, 0.45, 0.45]


@pytest.mark.fast
def test_broadening_from_recipes_layers_a0_m0():
    """Files mixing recipes (e.g. NH3: a0, m0, m1) use m0 where it has an entry
    (|m| = J'' for P and Q, J'' + 1 for R branch lines) and a0 elsewhere"""
    import pandas as pd

    from radis.api.exomolapi import broadening_from_recipes
    from radis.misc.warning import AccuracyWarning

    bdat = pd.DataFrame(
        {
            "code": ["a0", "a0", "a0", "m0", "m0", "m1"],
            "alpha_ref": [0.09, 0.08, 0.06, 0.11, 0.10, 0.5],
            "n_Texp": [0.6, 0.55, 0.45, 0.7, 0.65, 0.9],
            "jlower": [0, 1, 2, 1, 2, 1],
            "jupper": [np.nan] * 5 + [0],
        }
    )
    #               P(1)  Q(1)  R(1)  R(0)  P(2)  R(2)  Q(5)
    jlower = np.array([1, 1, 1, 0, 2, 2, 5])
    jupper = np.array([0, 1, 2, 1, 1, 3, 5])
    with pytest.warns(AccuracyWarning, match="m1"):
        alpha_ref, n_Texp = broadening_from_recipes(bdat, jlower, jupper)
    # |m|:            1     1     2     1     2     3(a0)  5 (a0, beyond: J''=2)
    assert alpha_ref.tolist() == [0.11, 0.11, 0.10, 0.11, 0.10, 0.06, 0.06]
    assert n_Texp.tolist() == [0.7, 0.7, 0.65, 0.7, 0.65, 0.45, 0.45]

    # m0 alone: |m| beyond the table carry its largest |m|
    m0 = bdat[bdat["code"] == "m0"]
    alpha_ref, _ = broadening_from_recipes(m0, jlower, jupper)
    assert alpha_ref.tolist() == [0.11, 0.11, 0.10, 0.11, 0.10, 0.10, 0.10]


@pytest.mark.fast
def test_broadening_from_recipes_signed_m0():
    """Older m0 tables (e.g. 27Al-1H__air.broad) use the signed m (-J'' for P,
    J'' for Q, J'' + 1 for R), with different P and R values, in any row order"""
    import pandas as pd

    from radis.api.exomolapi import broadening_from_recipes

    m0 = pd.DataFrame(
        {
            "code": ["m0"] * 7,
            "alpha_ref": [0.13, 0.21, 0.12, 0.22, 0.10, 0.11, 0.20],
            "n_Texp": [0.5] * 7,
            "jlower": [2, -2, 3, -3, 0, 1, -1],  # interleaved, as NH3 air
        }
    )
    #             P(1) Q(1) R(1) R(0) P(2) R(2) P(9) R(9) J''=1 -> 3
    jlower = np.array([1, 1, 1, 0, 2, 2, 9, 9, 1])
    jupper = np.array([0, 1, 2, 1, 1, 3, 8, 10, 3])
    alpha_ref, _ = broadening_from_recipes(m0, jlower, jupper)
    # m:             -1    1     2     1    -2     3    -3(min) 3(max)  none
    assert alpha_ref.tolist() == [0.20, 0.11, 0.13, 0.11, 0.21, 0.12, 0.22, 0.12, 0.07]


@pytest.mark.fast
def test_broadening_from_recipes_half_integer_signed_m0():
    """Half-integer J (e.g. 16O-1H__air.broad): m = -0.5 and +0.5 are distinct
    table entries, and the result does not depend on the table row order"""
    import pandas as pd

    from radis.api.exomolapi import broadening_from_recipes

    m0 = pd.DataFrame(
        {
            "code": ["m0"] * 6,
            "alpha_ref": [0.0790, 0.0785, 0.0780, 0.0775, 0.0770, 0.0765],
            "n_Texp": [0.70, 0.69, 0.68, 0.67, 0.66, 0.65],
            "jlower": [-1.5, -0.5, 0.5, 1.5, 2.5, -2.5],
        }
    )
    #               Q(0.5) R(0.5) P(1.5) Q(1.5) R(1.5) P(0.5)->m=-0.5
    jlower = np.array([0.5, 0.5, 1.5, 1.5, 1.5, 0.5])
    jupper = np.array([0.5, 1.5, 0.5, 1.5, 2.5, -0.5])
    # m:                0.5   1.5   -1.5   1.5   2.5   -0.5
    expected = [0.0780, 0.0775, 0.0790, 0.0775, 0.0770, 0.0785]
    for order in (m0, m0.iloc[::-1], m0.sample(frac=1, random_state=0)):
        alpha_ref, n_Texp = broadening_from_recipes(order, jlower, jupper)
        np.testing.assert_allclose(alpha_ref, expected)
        np.testing.assert_allclose(n_Texp, [0.68, 0.67, 0.70, 0.67, 0.66, 0.69])

    # |m| tables with half-integer m
    m0_abs = pd.DataFrame(
        {
            "code": ["m0"] * 3,
            "alpha_ref": [0.08, 0.07, 0.06],
            "n_Texp": [0.5] * 3,
            "jlower": [0.5, 1.5, 2.5],
        }
    )
    alpha_ref, _ = broadening_from_recipes(m0_abs, jlower, jupper)
    np.testing.assert_allclose(alpha_ref, [0.08, 0.07, 0.07, 0.07, 0.06, 0.08])


@pytest.mark.parametrize("engine", ["pytables", "vaex"])
@pytest.mark.parametrize("with_trans_wavenumber", [True, False])
def test_pickup_gE_line_positions_from_states(engine, with_trans_wavenumber):
    """nu_lines = E_upper - E_lower from the states file, even when the .trans
    wavenumber column disagrees (e.g. computed before MARVELisation)"""
    import warnings

    import pandas as pd

    from radis.api.exomolapi import pickup_gE

    states = pd.DataFrame(
        {
            "i": [1, 2, 3],
            "E": [0.0, 1431.977929, 2800.678343],
            "g": [4, 4, 4],
            "J": [0.5, 0.5, 0.5],
        }
    )
    trans = pd.DataFrame({"i_upper": [2, 3], "i_lower": [1, 2], "A": [1.0, 2.0]})
    if with_trans_wavenumber:
        trans["nu_lines"] = [1432.066979, 1368.738823]  # calculated energies
    if engine == "vaex":
        vaex = pytest.importorskip("vaex")
        states, trans = vaex.from_pandas(states), vaex.from_pandas(trans)

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = pickup_gE(states, trans, {}, engine=engine)
    if engine == "vaex":
        out = out.to_pandas_df()
    out = out.sort_values("i_upper")

    np.testing.assert_allclose(out["nu_lines"], [1431.977929, 1368.700414])
    # E_upper is not kept (recoverable as nu_lines + elower)
    assert "eupper" not in out.columns
    np.testing.assert_allclose(
        out["nu_lines"] + out["elower"], [1431.977929, 2800.678343]
    )
    assert any("differ from the states-file" in str(x.message) for x in w) == (
        with_trans_wavenumber
    )


@pytest.mark.fast
@pytest.mark.parametrize("engine", ["pytables", "vaex"])
def test_cache_has_states_nu_lines(engine, tmp_path):
    """.trans caches are trusted only if flagged as written with line positions
    from the states file"""
    import pandas as pd

    from radis.api.exomolapi import NU_LINES_SOURCE_METADATA, cache_has_states_nu_lines
    from radis.api.hdf5 import DataFileManager

    if engine == "vaex":
        pytest.importorskip("vaex")
    mgr = DataFileManager(engine)
    df = pd.DataFrame({"nu_lines": [1.0, 2.0], "elower": [0.0, 1.0]})
    if engine == "vaex":
        import vaex

        df = vaex.from_pandas(df)
    cache_file = mgr.cache_file(tmp_path / "test.trans.bz2")
    mgr.write(cache_file, df)

    assert not cache_has_states_nu_lines(mgr, cache_file)  # old cache
    mgr.add_metadata(cache_file, NU_LINES_SOURCE_METADATA)
    assert cache_has_states_nu_lines(mgr, cache_file)


@pytest.mark.fast
@pytest.mark.parametrize("output", ["pandas", "vaex"])
def test_default_broadening_without_broad_file(output, tmp_path):
    """Without a .broad file, all lines get the default broadening parameters of
    the .def file, for both DataFrame types

    Written by AI [Claude Opus 5.6]"""
    import pandas as pd

    from radis.api.exomolapi import MdbExomol

    df = pd.DataFrame({"jlower": [0, 1, 2], "jupper": [1, 2, 3]})
    if output == "vaex":
        vaex = pytest.importorskip("vaex")
        df = vaex.from_pandas(df)

    # Set only what set_broadening_coef needs: MdbExomol() downloads the database
    mdb = MdbExomol.__new__(MdbExomol)
    mdb.engine = "vaex" if output == "vaex" else "pytables"
    mdb.verbose = False
    mdb.broadf = True
    mdb.broad_files = {"air": str(tmp_path / "missing__air.broad")}
    mdb.alpha_ref_def = 0.0715
    mdb.n_Texp_def = 0.62

    with pytest.warns(UserWarning, match="default broadening parameters are used"):
        mdb.set_broadening_coef(df, output=output, species="air")

    assert df["airbrd"].tolist() == [0.0715] * 3
    assert df["Tdpair"].tolist() == [0.62] * 3
