from io import StringIO

import numpy as np
import pytest

from radis.api.atomic_pf_api import read_NIST_pfs
from radis.api.nistapi import nist2df

# Extracts of what NIST ASD 5.12 returned on 31 December 2026.
# The weights of S I are 2J instead of 2J+1.
LEVELS_S_I = """J\tg\tPrefix\tLevel (cm-1)\tSuffix
"2"\t4\t""\t"0.0000"\t""\t
"1"\t2\t""\t"396.05648"\t""\t
"0"\t1\t""\t"573.59573"\t""\t
"2"\t4\t""\t"9238.6090"\t""\t
"0"\t1\t""\t"22179.9542"\t""\t
""\t72\t""\t"79163.866"\t""\t
"---"\t\t""\t"83559.170"\t""\t
"""

LEVELS_NA_I = """J\tg\tPrefix\tLevel (cm-1)\tSuffix
"1/2"\t2\t""\t"0.0000"\t""\t
"3/2"\t4\t""\t"16973.36619"\t""\t
"7/2,9/2"\t18\t""\t"39429.0"\t""\t
"""

LINES_S_I = """ritz_wl_vac(nm)\tAki(s^-1)\tAcc\tEi(cm-1)\tEk(cm-1)\tJ_i\tJ_k\tg_i\tg_k\tType\t
"120.8850"\t"4.33e+06"\tE\t"0.0000"\t"82723.25"\t"2"\t"3"\t4\t6\t\t
"119.2"\t"1.00e+09"\tE\t"0.0000"\t"83870au"\t"2"\t"3"\t4\t6\t\t
"2144.827"\t"1.32e+05"\tD+\t"76654.762"\t"81317.143"\t"5"\t""\t10\t72\t\t
"""


@pytest.mark.fast
def test_nist_levels_weights():
    """The weights are 2J+1, or the ones of NIST if J is not a single value"""
    df = read_NIST_pfs(StringIO(LEVELS_S_I))
    assert df.g[:6].tolist() == [5, 3, 1, 5, 1, 72]
    assert np.isnan(df.g[6])  # ionization limit

    # Partition function at 5000 K. Barklem & Collet (2016) give 8.88
    E = df.E[:6]
    assert np.isclose((df.g[:6] * np.exp(-1.4387769 * E / 5000)).sum(), 8.88, atol=0.01)

    df = read_NIST_pfs(StringIO(LEVELS_NA_I))
    assert df.g.tolist() == [2, 4, 18]


@pytest.mark.fast
def test_nist_lines_weights():
    """Same as above for the lines. The letters after the energies are ignored"""
    df = nist2df(StringIO(LINES_S_I), "S_I").sort_values("Eu")
    assert df.Eu.tolist() == [81317.143, 82723.25, 83870]
    assert df.gl.tolist() == [11, 5, 5]
    assert df.gu.tolist() == [72, 7, 7]
    assert df.jl.tolist() == [5, 2, 2]
    assert df.ju[1:].tolist() == [3, 3]


if __name__ == "__main__":
    test_nist_levels_weights()
    test_nist_lines_weights()
