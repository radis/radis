"""All optimizations of RADIS on the same lines.  radis_radis_opt_run.py <case> <method,...>.  optnew: Voigt function of Schreier (2019), if the code has it. optold: Whiting (1968).
Only the broadening step is timed. Truncation = the whole range, 1.3 times for the ladder (its smooth end starts at 80 %). Written by AI [Claude Opus 5.6]
"""

import sys, os, time, json, resource, warnings

warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__))
import numpy as np, pandas as pd, radis, radis.lbl.broadening as B
from radis import SpectrumFactory
from radis.lbl.broadening import BroadenFactory

c = sys.argv[1]
Z = np.load(f"{D}/in_{c}.npz")
v, S, gl, gg = [Z[k] for k in ("v", "S", "gl", "gg")]
w0, w1, h = float(Z["w0"]), float(Z["w1"]), float(Z["h"])
W = int(round((w1 - w0) / h))
x = w0 + h * np.arange(W)
T = w1 - w0
NEW = hasattr(B, "voigt_schreier2019")
BM = "voigt_schreier2019" if NEW else "voigt_poly"
mol = {1: "H2O", 2: "CO2", 5: "CO"}[int(Z["mol"])]
ver = radis.__version__
orig = BroadenFactory._calc_broadening
d = pd.DataFrame(dict(shiftwav=v, wav=v, S=S, hwhm_lorentz=gl, hwhm_gauss=gg))
d["hwhm_voigt"] = B.olivero_1977(2 * gg, 2 * gl) / 2
for m in sys.argv[2].split(","):
    fft = m == "fft"
    radis.config["SPARSE_WAVERANGE"] = False if fft else "auto"
    radis.__version__ = ver
    t = []
    keep = {}
    sf = SpectrumFactory(
        w0,
        w1,
        molecule=mol,
        isotope="1",
        wstep=h,
        truncation=None if fft else 1.3 * T if m == "ladder" else T,
        neighbour_lines=0,
        cutoff=0,
        verbose=0,
        optimization={
            "none": None,
            "linear": "LDM-linear",
            "minrms": "LDM-min-RMS",
            "fft": "LDM-linear",
            "ladder": "ladder",
        }[m],
        broadening_method="fft" if fft else BM,
        **({"chunksize": 4e6} if m == "none" else {}),
    )
    sf.warnings.update(
        {q: "ignore" for q in sf.warnings if isinstance(sf.warnings[q], str)}
    )

    def swap(self):
        self.df1 = d
        a = time.perf_counter()
        r = orig(self)
        t.append(time.perf_counter() - a)
        keep["r"] = r
        return r

    if mol != "H2O":
        radis.__version__ = "1.0.0"  # label of the cached list
    sf.fetch_databank("hitran", load_columns="equilibrium")
    BroadenFactory._calc_broadening = swap
    for _ in range(8):
        sf.eq_spectrum(
            Tgas=300.0, pressure=1.0, mole_fraction=0.2, path_length=1.0
        )  # lines are replaced above
        if t[-1] > 15:
            break
    BroadenFactory._calc_broadening = orig
    xx, k = [np.asarray(q) for q in keep["r"]]
    assert abs(xx[:W] - x[: len(xx)]).max() < 1e-6
    n = f"opt{'new' if NEW else 'old'}_{m}"
    np.savez(f"{D}/out_{c}_{n}.npz", x=x[: len(k)], k=k[:W])
    r = dict(
        case=c,
        code=n,
        points=W,
        lines=len(v),
        first=t[0],
        best=min(t),
        median=float(np.median(t[1:] or t)),
        n=len(t),
        mem=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    )
    print(json.dumps(r), flush=True)
    open(f"{D}/opt_runs.jsonl", "a").write(json.dumps(r) + "\n")
