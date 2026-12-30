"""HAPI2: compiled absorptionCoefficient_Voigt, unmodified, one core.  hapi2_run.py <case> <n lines, 0 = all> <full|default wing>"""

import contextlib
import io
import tempfile

from common import *

os.chdir(tempfile.mkdtemp())
import hapi, hapi2
from hapi2.opacity.lbl.numba import (
    absorptionCoefficient_Voigt as voigt,
)  # its config file and database stay in a temporary folder

c, n, wing = sys.argv[1], int(sys.argv[2]), sys.argv[3]
L, w0, w1, h, T, P, mol, N = load(c, n)
v = L["v"]
q = {
    i: hapi.PYTIPS(mol, int(i), T) / hapi.PYTIPS(mol, int(i), 296.0)
    for i in np.unique(L["iso"])
}
x = w0 + h * np.arange(int(round((w1 - w0) / h)))
o = np.zeros(len(v))
d = dict(
    molec_id=np.full(len(v), mol),
    local_iso_id=L["iso"].astype(np.int64),
    nu=v,
    sw=s296(L["S"], v, L["El"], T, np.array([q[i] for i in L["iso"]])),
    elower=L["El"],
    gamma_air=L["gl"] / P,
    n_air=o,
    delta_air=o,
    gamma_self=o,
)
hapi.LOCAL_TABLE_CACHE["x"] = dict(
    header=dict(table_name="x", number_of_rows=len(v)),
    data={a: np.ma.array(b) for a, b in d.items()},
)
t = []
while len(t) < 6 and (len(t) < 2 or sum(t) + t[-1] < 900):
    a = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        _, k = voigt(
            [(mol, int(i)) for i in q],
            "x",
            Environment=dict(T=T, p=P),
            WavenumberGrid=x,
            Diluent={"air": 1.0},
            HITRAN_units=True,
            NCORES=1,
            **(
                dict(WavenumberWing=w1 - w0, WavenumberWingHW=0.0)
                if wing == "full"
                else (
                    dict(WavenumberWing=float(wing), WavenumberWingHW=0.0)
                    if wing != "default"
                    else {}
                )
            ),
        )
    t.append(time.perf_counter() - a)
    if t[-1] > 900:
        break
report(
    c,
    "hapi2_" + wing,
    x,
    k,
    t,
    N,
    len(v),
    version="hapi2 " + hapi2.__version__,
    median=float(np.median(t[1:] or t)),
    spread=float(np.ptp(t[1:] or t)),
)
