# -*- coding: utf-8 -*-
"""Unit tests for ExoMol multi-state diatomic 4-temperature non-equilibrium
spectra.

The fast tests here need no database. The tests that require an ExoMol
databank are in ``radis.test.validation.exomol_noneq_diatomics.test_validation_vs_pyexocross_H2_BX``
(needs_connection).
"""

import pytest

from radis.lbl.factory import SpectrumFactory, _count_atoms

# %% ======================================================================
# _count_atoms
# ---------------------


def test_count_atoms():
    assert _count_atoms("H2") == 2
    assert _count_atoms("OH") == 2
    assert _count_atoms("CO") == 2
    assert _count_atoms("O2") == 2
    assert _count_atoms("CO2") == 3
    assert _count_atoms("H2O") == 3
    assert _count_atoms("CH4") == 5
    assert _count_atoms("H2S") == 3
    assert _count_atoms(None) == 0
    assert _count_atoms("") == 0


# %% ======================================================================
# Polyatomic ExoMol guard
# ---------------------


def test_polyatomic_exomol_noneq_not_implemented():
    """4-temperature (electronic) non-eq on a *polyatomic* ExoMol molecule must
    raise NotImplementedError before any databank is loaded."""
    sf = SpectrumFactory(
        wavenum_min=2000,
        wavenum_max=3000,
        molecule="CO2",
        isotope=1,
        verbose=0,
    )
    # Emulate an already-fetched ExoMol databank (fetch_databank sets this)
    sf.params.dbformat = "exomol-radisdb"
    with pytest.raises(NotImplementedError, match="polyatomic"):
        sf.non_eq_spectrum(Tvib=1000, Trot=500, Telec=10000)


def test_diatomic_exomol_noneq_guard_not_triggered():
    """The polyatomic guard must NOT trigger for a diatomic ExoMol molecule.

    We can't run the full non-eq calculation without a databank, so we only
    check that the guard itself does not raise (i.e. the call proceeds past the
    guard and fails later, on the missing databank, with a different error).
    """
    sf = SpectrumFactory(
        wavenum_min=89300,
        wavenum_max=90900,
        molecule="H2",
        isotope=1,
        verbose=0,
    )
    sf.params.dbformat = "exomol-radisdb"
    # No databank loaded: should NOT raise the polyatomic NotImplementedError.
    # It will raise something else (AttributeError / load error) instead.
    with pytest.raises(Exception) as exc_info:
        sf.non_eq_spectrum(Tvib=1000, Trot=500, Telec=10000)
    assert "polyatomic" not in str(exc_info.value).lower()


if __name__ == "__main__":
    test_count_atoms()
    test_polyatomic_exomol_noneq_not_implemented()
    test_diatomic_exomol_noneq_guard_not_triggered()
    print("OK")
