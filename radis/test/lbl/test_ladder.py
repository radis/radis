# -*- coding: utf-8 -*-
"""Test ``optimization="ladder"``: comparison with a direct sum of lines, and tests of each function"""

import numpy as np
import pytest

from radis.lbl import ladder
from radis.lbl.broadening import olivero_1977, whiting1968
from radis.lbl.ladder import sum_lines


def end(x, trunc):
    """End of the lines: 1 until 80 % of the truncation distance, then goes smoothly to 0

    Written by AI [Claude Opus 5.6]
    """
    u = np.clip((1 - np.abs(x) / trunc) / 0.2, 0, 1)
    return u**5 * (126 - 420 * u + 540 * u**2 - 315 * u**3 + 70 * u**4)


def direct_sum(position, intensity, gamma_L, gamma_G, start, h, S, trunc):
    """Reference: direct sum of all lines at their exact positions

    Returns two spectra: with the smooth end of the lines, and with lines cut at trunc. The
    second one is only used to scale errors.

    Written by AI [Claude Opus 5.6]
    """
    w = start + h * np.arange(S)
    n = int(round(trunc / h))
    ref, full = np.zeros(S), np.zeros(S)
    for p, s, l, g in zip(position, intensity, gamma_L, gamma_G):
        width = olivero_1977(2 * g, 2 * l)
        half = whiting1968(np.arange(n + 1) * h, 2 * l, width)
        area = h * (2 * half.sum() - half[0] - half[-1])
        x = np.abs(w - p)
        i = np.flatnonzero(x <= trunc)
        k = s / area * whiting1968(x[i], 2 * l, width)
        full[i] += k
        ref[i] += k * end(x[i], trunc)
    return ref, full


def lines(N, start, stop, limits_L, limits_G, seed=0):
    """Make N random lines, with widths between limits_L and limits_G

    Written by AI [Claude Opus 5.6]
    """
    rng = np.random.default_rng(seed)
    return (
        rng.uniform(start, stop, N),
        10 ** rng.uniform(-24, -19, N),
        np.exp(rng.uniform(*np.log(limits_L), N)),
        np.exp(rng.uniform(*np.log(limits_G), N)),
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
    "N, S, h, trunc, limits_L, limits_G",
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
def test_ladder_accuracy(N, S, h, trunc, limits_L, limits_G, *args, **kwargs):
    """For these cases, the error is below 1e-3 line by line, with shared kernels, or both

    Written by AI [Claude Opus 5.6]
    """
    start = 2000.0
    # some lines are out of the grid, e.g. because of the pressure shift
    a = lines(N, start - 3.3 * h, start + (S + 2.3) * h, limits_L, limits_G)
    ref = direct_sum(*a, start, h, S, trunc or 1.3 * S * h)  # None: no cut in the range
    for first in (None, 0, 2, 4, 99):
        k = sum_lines(*a, start, h, S, trunc, first_shared_grid=first)
        assert len(k) == S
        assert error(k, ref) < 1e-3, f"first shared grid: {first}"


@pytest.mark.fast
def test_ladder_many_lines(*args, **kwargs):
    """Many lines, with weights read in a table. Threads and the order of lines do not change results

    Written by AI [Claude Opus 5.6]
    """
    start, h, S, trunc = 2000.0, 0.01, 1001, 1.0
    a = lines(100000, start, start + 10, (0.03, 0.12), (0.002, 0.0025))
    k = sum_lines(*a, start, h, S, trunc, threads=1)
    some = slice(0, S, 25)
    width = olivero_1977(2 * a[3], 2 * a[2])
    x = np.arange(101)[:, None] * h
    half = np.zeros(len(width))
    for xi in x[:, 0]:
        half += whiting1968(np.full(len(width), xi), 2 * a[2], width) * (
            1 if 0 < xi < trunc - h / 2 else 0.5
        )
    for i in np.arange(S)[some]:
        d = np.abs(start + i * h - a[0])
        y = a[1] / (2 * h * half) * whiting1968(d, 2 * a[2], width)
        assert abs(k[i] - (y * end(d, trunc)).sum()) < 1e-3 * y[d <= trunc].sum()
    assert np.allclose(k, sum_lines(*a, start, h, S, trunc, threads=4), 1e-5, 0)
    order = np.argsort(a[0])
    assert np.allclose(
        k, sum_lines(*(x[order] for x in a), start, h, S, trunc), rtol=1e-5, atol=0
    )


@pytest.mark.fast
def test_ladder_threads(*args, **kwargs):
    """Two threads must never add to the same points: results with 8 threads were random

    Written by AI [Claude Opus 5.6]
    """
    start, h, S, trunc = 2100.0, 0.002, 100001, 50.0
    a = lines(100000, start, start + 200, (0.02, 0.45), (0.0038, 0.0042))
    k = sum_lines(*a, start, h, S, trunc, threads=1)
    for _ in range(10):
        assert np.allclose(
            k, sum_lines(*a, start, h, S, trunc, threads=8), rtol=1e-4, atol=0
        )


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


# %% Elementary functions


@pytest.mark.fast
def test_ladder_line_shape(*args, **kwargs):
    """Same line shape and widths as the other methods of RADIS, and exact area (step 4)

    Written by AI [Claude Opus 5.6]
    """
    from scipy.integrate import quad

    x = np.linspace(-39, 0, 1000, dtype=np.float32)
    assert np.allclose([ladder._exp(i) for i in x], np.exp(x), rtol=5e-5)
    trunc = 5.0
    for l, g in [(0.07, 0.002), (0.002, 0.07), (0.05, 0.05), (1e-6, 0.01)]:
        width, ratio_L, area = ladder._widths(l, g, trunc)
        assert np.isclose(width, olivero_1977(2 * g, 2 * l), rtol=1e-12)
        x = np.linspace(0, 20, 500)
        ref = whiting1968(x * width, 2 * l, width)
        par = np.float32([ratio_L, 0.016 * (1 - ratio_L) * ratio_L, 1 - ratio_L])
        shape = [ladder._whiting(np.float32(i), *par) for i in x]
        assert np.allclose(shape, ref, rtol=5e-5, atol=1e-9)
        wing = [ladder._whiting_wing(np.float32(i), *par[:2]) for i in x[x > 4]]
        # the exponentials that are left out are below 1e-7 of the line center (1)
        assert np.allclose(wing, ref[x > 4], rtol=5e-5, atol=1e-7)
        points = width * np.array([1, 5, 20])
        half = quad(whiting1968, 0, trunc, (2 * l, width), points=points, limit=200)[0]
        assert np.isclose(area, 2 * half, rtol=1e-5)
        for n in (0.1, 1, 3, 6.9, 7.1):  # lines cut n widths away from their center
            half = quad(whiting1968, 0, n * width, (2 * l, width))[0]
            area = ladder._widths(l, g, n * width)[2]
            assert np.isclose(area, 2 * half, rtol=2e-5)


@pytest.mark.fast
def test_ladder_choose_grids(*args, **kwargs):
    """Step 2: windows add up to 1 until the smooth end of lines, and grids are fine enough

    Written by AI [Claude Opus 5.6]
    """
    u = np.linspace(-0.5, 1.5, 201)
    step = np.array([ladder._smooth_step(np.float32(i)) for i in u])
    assert (step[u <= 0] == 0).all() and np.allclose(step[u >= 1], 1)
    slope = np.gradient(step, u)
    assert np.allclose(
        slope, 630 * (np.clip(u, 0, 1) * (1 - np.clip(u, 0, 1))) ** 4, atol=0.02
    )

    h, trunc = 0.01, 50.0
    center_grid, windows = ladder.choose_grids(
        h, 30001, trunc, (0.03, 0.12), (0.002, 0.0025)
    )
    assert center_grid == 0 and len(windows) == 8  # 7 grids, and the end of lines
    # large lines: the fine grid is not needed
    assert ladder.choose_grids(h, 30001, trunc, (0.5, 0.6), (0.002, 0.0025))[0] == 2
    x = np.linspace(0, 1.1 * trunc, 1000)
    parts = [
        [ladder._window(i, a0, 1 / (z0 - a0), a1, 1 / (z1 - a1)) for i in x]
        for (a0, z0), (a1, z1) in zip(windows[:-1], windows[1:])
    ]
    assert np.allclose(np.sum(parts, axis=0), end(x, trunc), atol=1e-6)
    for grid in range(1, 7):  # at least 5 points before a grid is used
        assert windows[grid, 0] >= 5 * h * 2**grid


@pytest.mark.fast
def test_ladder_first_shared_grid(*args, **kwargs):
    """Step 3: line by line with few lines, shared kernels with many lines

    Written by AI [Claude Opus 5.6]
    """
    args = 30001, 0, 6, 0.01, (0.03, 0.12), (0.002, 0.0025)
    first = [ladder._first_shared_grid(N, *args) for N in (10, 3000, 1000000)]
    assert first[0] == 7 and 0 < first[1] < 7 and first[2] == 0


@pytest.mark.fast
def test_ladder_choose_distances(*args, **kwargs):
    """Step 4b.1: all line shapes are rebuilt from their heights at M distances

    Written by AI [Claude Opus 5.6]
    """
    x = np.linspace(-1, 1, 101)[:, None]
    examples = np.exp(-(x**2) / np.linspace(0.05, 0.5, 60)).astype(np.float32)
    tol = 1e-3
    chosen, kernels, error = ladder._choose_distances(examples.copy(), tol, 48)
    M = len(chosen)
    assert error < tol and M < 15
    assert np.abs(kernels.T @ examples[chosen] - examples).max() < 2 * tol
    assert np.allclose(kernels[:, chosen], np.eye(M), atol=1e-3)  # f_i(d_j)
    assert ladder._choose_distances(examples.copy(), tol, 2)[2] > tol  # not enough


@pytest.mark.fast
def test_ladder_width_numbers(*args, **kwargs):
    """Step 4b.2: numbers of the widths of the table, made from the bits of a number

    Written by AI [Claude Opus 5.6]
    """
    s = 5
    i = ladder._index_of_width(0.07, s)
    assert ladder._index_of_width(0.14, s) == i + 2**s
    assert ladder._width_of_index(i, s) <= 0.07 < ladder._width_of_index(i + 1, s)
    assert ladder._index_of_width(ladder._width_of_index(i, s), s) == i


@pytest.mark.fast
def test_ladder_closest_points(*args, **kwargs):
    """Step 4b.3: closest grid point of each line, for sorted lines or not

    Written by AI [Claude Opus 5.6]
    """
    position = 2000 + 0.1 * np.array([0.4, 3.2, 2.8, 7.6, 7.9])
    for order in (np.argsort(position), np.arange(5), np.arange(5)[::-1]):
        row, points = ladder._closest_points(position[order], 2000.0, 10.0, 20)
        assert list(points) == [0, 3, 8]
        assert list(points[row]) == list(np.array([0, 3, 3, 8, 8])[order])


@pytest.mark.fast
def test_ladder_refine_and_coarsen(*args, **kwargs):
    """Steps 5 and 4b.3: change from one grid to the next

    ``_refine`` is exact for polynomials of degree 7. ``_coarsen`` is its transpose: moving
    the sticks to the coarse grid, or the spectrum to the fine grid, is the same.

    Written by AI [Claude Opus 5.6]
    """
    S = 101
    (n, n2), _ = ladder._layout(S, 2)
    assert n == S + 2 * ladder.PADDING and n2 == 51 + 2 * ladder.PADDING
    x = (np.arange(n) - ladder.PADDING) / S  # positions of the points of both grids
    x2 = 2 * (np.arange(n2) - ladder.PADDING) / S
    inside = slice(ladder.PADDING, ladder.PADDING + S)

    fine = np.ones(n, np.float32)
    ladder._refine((x2**7 - x2**2).astype(np.float32), fine)
    assert np.allclose(fine[inside], 1 + (x**7 - x**2)[inside], atol=1e-6)

    rng = np.random.default_rng(0)
    points = np.array([8, 9, 30, 31, 32, 75, 108])
    sticks = rng.uniform(size=(len(points), 4)).astype(np.float32)
    sticks2, points2 = ladder._coarsen(sticks, points, n2)
    assert (np.diff(points2) > 0).all()
    assert np.allclose(sticks2.sum(axis=0), sticks.sum(axis=0))
    coarse, fine = rng.uniform(size=n2).astype(np.float32), np.zeros(n, np.float32)
    ladder._refine(coarse, fine)
    assert np.allclose(coarse[points2] @ sticks2, fine[points] @ sticks)


@pytest.mark.fast
def test_ladder_convolve(*args, **kwargs):
    """Step 4b.4: same result as np.convolve, with few or many sticks

    Written by AI [Claude Opus 5.6]
    """
    rng = np.random.default_rng(0)
    n, M, size, j0 = 700, 4, 24, -11
    kernels = rng.uniform(-1, 1, (M, size)).astype(np.float32)
    points = np.sort(rng.choice(n, 500, replace=False))
    sticks = rng.uniform(size=(len(points), M)).astype(np.float32)
    ref = np.zeros((M, n))
    ref[:, points] = sticks.T
    ref = sum(np.convolve(s, k) for s, k in zip(ref, kernels))[-j0 : n - j0]
    few, many = np.zeros(n, np.float32), np.zeros(n, np.float32)
    ladder._convolve_few_sticks(sticks, points, few, kernels, j0)
    first = points[0]
    full = ladder._without_gaps(sticks, points, first, points[-1] - first + 1)
    ladder._convolve_many_sticks(full, many, kernels, j0 + first - 3)
    assert np.allclose(few, ref, atol=1e-4)
    assert np.allclose(many, ref, atol=1e-4)


# %% Use in RADIS


def test_ladder_too_many_kernels(monkeypatch, *args, **kwargs):
    """If shared kernels are not accurate enough, lines are computed line by line

    Written by AI [Claude Opus 5.6]
    """
    kernels = ladder.shared_kernels
    a = lines(300, 2000, 2050, (0.03, 0.12), (0.002, 0.0025))
    ref = direct_sum(*a, 2000, 0.01, 5001, 5)
    monkeypatch.setattr(ladder, "shared_kernels", lambda *a: kernels(*a, max_kernels=3))
    info = []
    assert (
        error(sum_lines(*a, 2000, 0.01, 5001, 5, first_shared_grid=0, info=info), ref)
        < 1e-3
    )
    assert info[0]["M"] is None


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
    # no truncation: lines are not cut in the spectral range
    k = []
    for opt in (None, "ladder"):
        sf = SpectrumFactory(optimization=opt, **{**p, "truncation": None})
        sf.load_databank("HITRAN-CO-TEST")
        k.append(sf.eq_spectrum(700).get("abscoeff")[1])
    assert np.allclose(k[0], k[1], rtol=0.01, atol=1e-3 * k[0].max())
    assert np.allclose(k[0][[0, -1]], k[1][[0, -1]], rtol=0.01)


@pytest.mark.fast
@pytest.mark.parametrize(
    "xi, h, trunc, gamma_L",
    [(2.16, 0.02, 250, 0.05), (2.54, 0.05, 50, 0.3), (2.85, 0.1, 250, 1.2)],
)
def test_ladder_chi_factor(xi, h, trunc, gamma_L, *args, **kwargs):
    """CO2 at high pressure: same result as a direct sum, line by line and with kernels

    Written by AI [Claude Opus 5.6]
    """
    start, S = 2000.0, int(400 / h) + 1
    a = lines(60, start, start + 400, (gamma_L, 3 * gamma_L), (0.002, 0.004))
    w, ref, full = start + h * np.arange(S), np.zeros(S), np.zeros(S)
    for p, s, l, g in zip(*a):
        width = olivero_1977(2 * g, 2 * l)
        half = whiting1968(np.arange(int(round(trunc / h)) + 1) * h, 2 * l, width)
        x = np.abs(w - p)
        y = 2 * x / width
        k = s / (h * (2 * half.sum() - half[0] - half[-1]))
        k = k * whiting1968(x, 2 * l, width) * (x <= trunc)
        k *= xi / 2 * np.sin(np.pi / xi) * (1 + y**2) / (1 + y**xi)
        full += k
        ref += k * end(x, trunc)
    for first in (None, 3, 99):
        k = sum_lines(*a, start, h, S, trunc, first_shared_grid=first, xi=xi)
        assert error(k, (ref, full)) < 1e-3, f"first shared grid: {first}"


@pytest.mark.fast
def test_ladder_chi_correction_spectrum(*args, **kwargs):
    """The chi factor gives the same CO2 spectrum with the ladder and with the LDM

    Written by AI [Claude Opus 5.6]
    """
    from radis import SpectrumFactory
    from radis.misc.utils import Default
    from radis.test.utils import setup_test_line_databases

    setup_test_line_databases()

    def spectrum(**options):
        p = dict(
            wavenum_min=2380,
            wavenum_max=2400,
            molecule="CO2",
            isotope="1",
            wstep=0.01,
            truncation=50,
            pressure=20,
            verbose=False,
            warnings="ignore",
        )
        sf = SpectrumFactory(**{**p, **options})
        sf.load_databank("HITRAN-CO2-TEST")
        return sf.eq_spectrum(500).get("abscoeff")[1]

    ladder = dict(optimization="ladder")
    chi = {"chi": "westlye2022"}
    on, off = spectrum(lineshape=chi, **ladder), spectrum(**ladder)
    ldm = spectrum(lineshape=chi, optimization="LDM-linear")
    # the LDM itself is 1 to 2 % away from a direct sum here, see test_ladder_chi_factor
    assert np.abs(on / ldm - 1).max() < 0.02
    assert np.abs(on / off - 1).max() > 0.05  # the correction does something
    # default with a chi factor: lines are not cut (ladder), or cut after the full range (LDM)
    p = dict(lineshape=chi, truncation=Default(50))
    on, ldm = spectrum(**p, **ladder), spectrum(**p, optimization="LDM-linear")
    assert np.abs(on / ldm - 1).max() < 0.02
    assert np.array_equal(spectrum(lineshape={"chi": 2}, **ladder), off)
    # modes without the correction: error, instead of a wrong spectrum
    for options in (
        dict(optimization=None),
        dict(optimization="LDM-linear", broadening_method="fft", truncation=None),
    ):
        with pytest.raises(NotImplementedError, match="chi"):
            spectrum(lineshape=chi, **options)


@pytest.mark.fast
def test_optimization_default_and_old_names(*args, **kwargs):
    """The default is the ladder, or the LDM if the ladder does not work. Old names work

    Written by AI [Claude Opus 5.6]
    """
    import warnings

    from radis import SpectrumFactory

    p = dict(wavenum_min=2000, wavenum_max=2100, molecule="CO", verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert SpectrumFactory(**p).params.optimization == "ladder"
        for method in ("fft", "convolve"):
            sf = SpectrumFactory(broadening_method=method, **p)
            assert sf.params.optimization == "LDM-linear"
    # the user asks for something that does not work
    with pytest.raises(NotImplementedError, match="voigt_poly"):
        SpectrumFactory(optimization="ladder", broadening_method="fft", **p)
    # broadening method changed later
    sf = SpectrumFactory(**p)
    with pytest.warns(UserWarning, match="only works with"):
        sf.params.broadening_method = "fft"
    assert sf.params.optimization == "LDM-linear"
    # old names
    for old, new in (("simple", "LDM-linear"), ("min-RMS", "LDM-min-RMS")):
        with pytest.warns(FutureWarning, match="RADIS 1.1") as record:
            sf = SpectrumFactory(optimization=old, **p)
        assert sf.params.optimization == new
        assert record[0].filename == __file__  # the warning shows the line of the user
        with pytest.warns(FutureWarning, match=new):
            sf.params["optimization"] = old
        assert sf.params.optimization == new


def test_old_optimization_name_in_file(tmp_path, *args, **kwargs):
    """The old name in a file saved by a previous version of RADIS is replaced

    Written by AI [Claude Opus 5.6]
    """
    from radis import load_spec
    from radis.test.utils import getTestFile

    s = load_spec(getTestFile("CO_Tgas1500K_mole_fraction0.01.spec"), binary=True)
    s.conditions["optimization"] = "simple"
    file = s.store(str(tmp_path / "old.spec"), compress=False)
    assert load_spec(file).conditions["optimization"] == "LDM-linear"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
