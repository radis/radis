"""ExoJAX.  exojax_run.py <case> <auto|fixed|direct> [n lines] [nstitch]"""

from common import *
from types import SimpleNamespace as NS
import jax, jax.numpy as jnp, exojax

jax.config.update("jax_enable_x64", True)
c, mode = sys.argv[1:3]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 0
ns = int(sys.argv[4]) if len(sys.argv) > 4 else 1
L, w0, w1, h, T, P, mol, N = load(c, n)
v = L["v"]
W = int(round((w1 - w0) / h))
base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
import importlib.metadata as im

ver = im.version("exojax") + " jax " + jax.__version__
t = []
if (
    mode == "direct"
):  # their line-by-line sum, in blocks of lines because it stores lines x points
    from exojax.opacity.initspec import init_lpf
    from exojax.opacity.lpf.lpf import xsvector

    x = w0 + h * np.arange(W)
    B = max(1, int(12e6 // W))
    sd = L["gg"] / np.sqrt(2 * np.log(2))
    for i in (0, (len(v) - 1) // B * B):
        s = slice(i, i + B)
        np.asarray(
            xsvector(
                init_lpf(v[s], x),
                jnp.array(sd[s]),
                jnp.array(L["gl"][s]),
                jnp.array(L["S"][s]),
            )
        )  # compiles both block sizes before the clock starts
    for _ in range(2):
        a = time.perf_counter()
        k = 0.0
        for i in range(0, len(v), B):
            s = slice(i, i + B)
            k = k + np.asarray(
                xsvector(
                    init_lpf(v[s], x),
                    jnp.array(sd[s]),
                    jnp.array(L["gl"][s]),
                    jnp.array(L["S"][s]),
                )
            )
        t.append(time.perf_counter() - a)
    report(c, "exojax_direct", x, k, t, N, len(v), version=ver, base=base)
else:
    from exojax.opacity.premodit.api import OpaPremodit
    from exojax.utils.grids import wavenumber_grid

    x = np.asarray(wavenumber_grid(w0, w1 - h, W, xsmode="premodit", unit="cm-1")[0])
    Tg = np.array([1.0, 10000.0])
    mass = (
        float(np.sum(L["m"] * L["S"]) / np.sum(L["S"]))
        if c in ("b1", "b2")
        else float(L["m"][0])
    )
    mk = lambda: NS(
        dbtype="exomol",
        molmass=mass,
        T_gQT=Tg,
        gQT=np.ones(2),
        nu_lines=v,
        elower=L["El"],
        line_strength_ref_original=s296(L["S"], v, L["El"], T),
        n_Texp=np.zeros(len(v)),
        alpha_ref=L["gl"] / (P * 1.01325),
    )
    from exojax.opacity import initspec

    put, step = initspec.init_premodit, []  # its step that puts the lines on its grids

    def timed(*q, **kw):
        a = time.perf_counter()
        r = put(*q, **kw)
        np.asarray(r[0])
        step.append(time.perf_counter() - a)
        return r

    initspec.init_premodit = timed
    new = lambda: OpaPremodit(
        mk(),
        x,
        nstitch=ns,
        **(
            dict(auto_trange=(T - 100, T + 100))
            if mode == "auto"
            else dict(
                manual_params=(
                    float(sys.argv[5]) if len(sys.argv) > 5 else 2000.0,
                    T,
                    T * 1.2,
                )
            )
        ),
    )
    a = time.perf_counter()
    o = new()
    setup = time.perf_counter() - a
    for _ in range(3):
        o = None
        o = new()
    for i in range(6):
        a = time.perf_counter()
        k = np.asarray(o.xsvector(T, P * 1.01325))
        t.append(time.perf_counter() - a)
    report(
        c,
        "premodit_" + mode,
        x,
        k,
        t,
        N,
        len(v),
        version=ver,
        setup=setup,
        lines_on_grid=min(step[1:]),
        base=base,
        nstitch=ns,
        dE=float(o.dE),
        Tref=float(o.Tref),
        nE=int(o.ngrid_elower),
        nbroad=int(o.ngrid_broadpar),
    )
