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
@pytest.mark.parametrize(
    "alpha_val, n_val, expected_alpha, expected_n",
    [
        ("None", "None", None, None),
        ("None   ", "0.5    ", None, 0.5),
        ("0.07   ", "None   ", 0.07, None),
        ("", "nan", None, None),
        ("0.07   ", "0.5    ", 0.07, 0.5),
    ],
)
def test_read_def_handles_none_broadening_defaults(
    tmp_path, alpha_val, n_val, expected_alpha, expected_n
):
    from radis.api.exomolapi import read_def

    def_file = tmp_path / "test.def"
    def_file.write_text(
        "\n".join(
            [
                "H2 # IsoFormula",
                "1 # No. of isotopologues",
                "2.015650064 3.34706e-27 # Isotopologue mass (Da) and (kg)",
                "0 # Lifetime availability",
                "0 # Lande g-factor availability",
                f"{alpha_val} # Default value of Lorentzian half-width for all lines (in cm-1/atm)",
                f"{n_val} # Default value of temperature exponent for all lines",
                "1 # No. of transition files",
                "10000.0 # Maximum wavenumber (in cm-1)",
                "0 # Uncertainty availability (1=yes, 0=no)",
            ]
        ),
        encoding="utf-8",
    )

    result = read_def(def_file)

    assert result["alpha_ref"] == expected_alpha
    assert result["n_Texp"] == expected_n
    assert result["molmass"] == pytest.approx(2.015650064)
    assert result["lifetime"] is False
    assert result["Landé"] is False
    assert result["unc"] is False
