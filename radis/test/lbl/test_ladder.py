# -*- coding: utf-8 -*-
"""Test ``optimization="ladder"``: relative error below 1e-3 at every wavenumber, compared to a direct sum of lines"""

import numpy as np
import pytest

from radis.lbl.broadening import olivero_1977, whiting1968
from radis.lbl.ladder import sum_lines


def end(x, T):
    """End of the lines: 1 until 80 % of the truncation distance T, then goes smoothly to 0 at T

    Written by AI [Claude Opus 5.6]
    """
    u = np.clip((1 - np.abs(x) / T) / 0.2, 0, 1)
    return u**5 * (126 - 420 * u + 540 * u**2 - 315 * u**3 + 70 * u**4)


def direct_sum(v, S, gl, gg, w0, h, W, T):
    """Reference: direct sum of all lines at their exact positions

    Returns two spectra: with the smooth end of the lines, and with lines cut at T. The second one is only used to
    scale errors.

    Written by AI [Claude Opus 5.6]
    """
    w = w0 + h * np.arange(W)
    n = int(round(T / h))
    ref, full = np.zeros(W), np.zeros(W)
    for vi, Si, l, g in zip(v, S, gl, gg):
        wv = olivero_1977(2 * g, 2 * l)
        half = whiting1968(np.arange(n + 1) * h, 2 * l, wv)
        norm = h * (2 * half.sum() - half[0] - half[-1])
        x = np.abs(w - vi)
        i = np.flatnonzero(x <= T)
        k = Si / norm * whiting1968(x[i], 2 * l, wv)
        full[i] += k
        ref[i] += k * end(x[i], T)
    return ref, full


def lines(N, w0, w1, gl, gg, seed=0):
    """Make N random lines

    Written by AI [Claude Opus 5.6]
    """
    rng = np.random.default_rng(seed)
    return (
        rng.uniform(w0, w1, N),
        10 ** rng.uniform(-24, -19, N),
        np.exp(rng.uniform(*np.log(gl), N)),
        np.exp(rng.uniform(*np.log(gg), N)),
    )


def error(k, ref):
    """Largest error of k, relative to the height of the lines before their smooth end

    Written by AI [Claude Opus 5.6]
    """
    ref, full = ref
    ok = full > 1e-9 * full.max()
    return (np.abs(k - ref)[ok] / full[ok]).max()


@pytest.mark.fast
@pytest.mark.parametrize(
    "N, W, h, T, gl, gg",
    [
        (1, 20001, 0.01, 50, (0.07, 0.07), (0.002, 0.002)),  # isolated line, 1 bar
        (
            3,
            20001,
            0.0005,
            2,
            (1e-6, 2e-6),
            (0.002, 0.0025),
        ),  # isolated, very low pressure
        (100, 20001, 0.01, None, (0.03, 0.12), (0.002, 0.0025)),  # no truncation
        (3000, 3001, 0.01, 5, (0.03, 0.12), (0.002, 0.0025)),  # dense, 1 bar
        (3000, 6001, 0.001, 1, (1e-4, 1e-3), (0.002, 0.0025)),  # dense, low pressure
        (300, 5001, 0.01, 10, (0.01, 0.1), (0.01, 0.1)),  # wide ranges of widths
        (300, 20001, 0.0005, 2, (0.1, 0.2), (0.002, 0.0025)),  # widths >> wstep
        (
            50,
            1001,
            0.01,
            0.5,
            (0.03, 0.12),
            (0.002, 0.0025),
        ),  # truncation close to the widths
        (5, 2, 0.01, 5, (0.03, 0.12), (0.002, 0.0025)),  # 2 grid points
    ],
)
def test_ladder_accuracy(N, W, h, T, gl, gg, *args, **kwargs):
    """The error is below 1e-3 with all choices: line by line, shared kernels, or both

    Written by AI [Claude Opus 5.6]
    """
    w0 = 2000.0
    # some lines are out of the grid, e.g. because of the pressure shift
    a = lines(N, w0 - 3.3 * h, w0 + (W + 2.3) * h, gl, gg)
    ref = direct_sum(*a, w0, h, W, T or 1.3 * W * h)  # None: no cut in the range
    for l0 in (None, 0, 2, 4, 99):
        k = sum_lines(*a, w0, h, W, T, l0=l0)
        assert len(k) == W
        assert error(k, ref) < 1e-3, f"first shared level: {l0}"


@pytest.mark.fast
def test_ladder_many_lines(*args, **kwargs):
    """Many lines, with weights read in a table. Threads and the order of lines do not change results

    Written by AI [Claude Opus 5.6]
    """
    w0, h, W, T = 2000.0, 0.01, 1001, 1.0
    a = lines(100000, w0, w0 + 10, (0.03, 0.12), (0.002, 0.0025))
    k = sum_lines(*a, w0, h, W, T, threads=1)
    some = slice(0, W, 25)
    wv = olivero_1977(2 * a[3], 2 * a[2])
    x = np.arange(101)[:, None] * h
    half = np.zeros(len(wv))
    for xi in x[:, 0]:
        half += whiting1968(np.full(len(wv), xi), 2 * a[2], wv) * (
            1 if 0 < xi < T - h / 2 else 0.5
        )
    for i in np.arange(W)[some]:
        d = np.abs(w0 + i * h - a[0])
        y = a[1] / (2 * h * half) * whiting1968(d, 2 * a[2], wv)
        assert abs(k[i] - (y * end(d, T)).sum()) < 1e-3 * y[d <= T].sum()
    assert np.allclose(k, sum_lines(*a, w0, h, W, T, threads=4), rtol=1e-5)
    order = np.argsort(a[0])
    assert np.allclose(k, sum_lines(*(x[order] for x in a), w0, h, W, T), rtol=1e-5)


@pytest.mark.fast
def test_ladder_inputs(*args, **kwargs):
    """Special inputs: no line, zero intensity, no Lorentz width, NaN, lines out of the range

    Written by AI [Claude Opus 5.6]
    """
    a = [np.array([2000.0]), np.array([1.0]), np.array([0.0]), np.array([0.01])]
    k = sum_lines(*a, 1999.0, 0.001, 2001, 1.0)  # no Lorentzian broadening
    assert np.isclose(k.sum() * 0.001, 1, rtol=1e-3)
    assert not sum_lines(*(x[:0] for x in a), 1999.0, 0.001, 2001, 1.0).any()
    assert not sum_lines(a[0], 0 * a[1], *a[2:], 1999.0, 0.001, 2001, 1.0).any()
    with pytest.raises(ValueError, match="finite"):
        sum_lines(a[0], a[1], np.array([np.nan]), a[3], 1999.0, 0.001, 2001, 1.0)
    for j in range(4):  # one NaN among many numbers
        x = [np.full(1000, i[0] + 0.01) for i in a]
        x[j][500] = np.nan
        with pytest.raises(ValueError, match="finite"):
            sum_lines(*x, 1999.0, 0.001, 2001, 1.0)
    # lines that do not reach the grid are ignored
    x = [np.r_[i, i] for i in a]
    x[0][1] = 1e9
    assert np.allclose(sum_lines(*x, 1999.0, 0.001, 2001, 1.0), k)
    with pytest.raises(ValueError, match="positive"):
        sum_lines(*a[:3], np.array([0.0]), 1999.0, 0.001, 2001, 1.0)


def test_ladder_too_many_kernels(monkeypatch, *args, **kwargs):
    """If shared kernels are not accurate enough, lines are computed line by line

    Written by AI [Claude Opus 5.6]
    """
    from radis.lbl import ladder

    kernels = ladder.shared_kernels
    a = lines(300, 2000, 2050, (0.03, 0.12), (0.002, 0.0025))
    ref = direct_sum(*a, 2000, 0.01, 5001, 5)
    monkeypatch.setattr(ladder, "shared_kernels", lambda *a: kernels(*a, rmax=3))
    info = []
    assert error(sum_lines(*a, 2000, 0.01, 5001, 5, l0=0, info=info), ref) < 1e-3
    assert info[0]["kernels"] is None


def test_ladder_spectrum(*args, **kwargs):
    """Same spectra as with ``optimization=None``: equilibrium, nonequilibrium and bands

    ``wstep`` is small because the reference itself has an error: it splits each line between two grid points.
    This error is 1e-3 of the maximum with ``wstep=0.002``, and decreases as ``wstep**2``.

    Written by AI [Claude Opus 5.6]
    """
    from radis import SpectrumFactory
    from radis.test.utils import setup_test_line_databases

    setup_test_line_databases()
    p = dict(
        wavenum_min=2000,
        wavenum_max=2100,
        molecule="CO",
        isotope="1,2,3",
        wstep=0.001,
        truncation=10,
        cutoff=1e-30,
        mole_fraction=0.1,
        path_length=1,
        pressure=1,
        verbose=False,
        warnings="ignore",
    )
    res = {}
    for opt in (None, "ladder"):
        sf = SpectrumFactory(optimization=opt, **p)
        sf.load_databank("HITRAN-CO-TEST")
        s, sn = sf.eq_spectrum(700), sf.non_eq_spectrum(Tvib=1500, Trot=700)
        bands = sf.eq_bands(700)
        res[opt] = [
            s.get("abscoeff")[1],
            sn.get("abscoeff")[1],
            sn.get("emisscoeff")[1],
        ]
        res[opt] += [bands[k].get("abscoeff")[1] for k in sorted(bands)]
    assert len(res[None]) == len(res["ladder"]) > 4  # several bands
    for a, b in zip(res[None], res["ladder"]):
        assert np.abs(a - b).max() < 1e-3 * a.max()
    with pytest.raises(NotImplementedError, match="voigt_poly"):
        SpectrumFactory(
            optimization="ladder",
            broadening_method="fft",
            **{k: v for k, v in p.items() if k != "truncation"},
        )


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
