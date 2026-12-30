"""HAPI2 DIT plugin (hitranonline/hapi2-lbl-dit 5b5f677), unmodified, one core.  dit_run.py <case> [n lines, 0 = all]
Written by AI [Claude Opus 5.6].  "best"/"median" = its LDM step alone, as for RADIS LDM and ladder; "whole" = the full call, with its loop over lines.
"""

import contextlib
import io
import tempfile

from common import *

sys.path.insert(0, os.path.dirname(D) + "/hapi2-lbl-dit")
os.chdir(tempfile.mkdtemp())
import hapi, hapi2
import hapi2_abscoef_discrete.abscoef.discrete.numpy.interfaces as dit

c, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0
L, w0, w1, h, T, P, mol, N = load(c, n)
v = L["v"]
o = np.zeros(len(v))
iso = [int(i) for i in np.unique(L["iso"])]
q = {i: hapi.PYTIPS(mol, i, T) / hapi.PYTIPS(mol, i, 296.0) for i in iso}
x = w0 + h * np.arange(int(round((w1 - w0) / h)))
hapi.LOCAL_TABLE_CACHE["x"] = dict(
    header=dict(table_name="x", number_of_rows=len(v)),
    data=dict(
        molec_id=np.full(len(v), mol),
        local_iso_id=L["iso"].astype(np.int64),
        nu=v,
        sw=s296(L["S"], v, L["El"], T, np.array([q[i] for i in L["iso"]])),
        elower=L["El"],
        gamma_air=L["gl"] / P,
        n_air=o,
        delta_air=o,
        gamma_self=o,
    ),
)
core, step, whole, shape = dit.synthesize_spectrum, [], [], []


def timed(**kw):
    a = time.perf_counter()
    r = core(**kw)
    step.append(time.perf_counter() - a)
    shape.append(r[1].shape)
    return r


dit.synthesize_spectrum = timed
while len(step) < 6 and (len(step) < 2 or sum(whole) + whole[-1] < 900):
    a = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        _, k = dit.absorptionCoefficient_Voigt(
            [(mol, i) for i in iso],
            "x",
            Environment=dict(T=T, p=P),
            WavenumberGrid=x,
            WavenumberStep=h,
            Diluent={"air": 1.0},
            HITRAN_units=True,
        )
    whole.append(time.perf_counter() - a)
report(
    c,
    "hapi2_dit",
    x,
    k,
    step,
    N,
    len(v),
    version="hapi2-lbl-dit 5b5f677, hapi " + hapi.HAPI_VERSION,
    median=float(np.median(step[1:])),
    whole=min(whole),
    matrix=list(shape[0]),
)
