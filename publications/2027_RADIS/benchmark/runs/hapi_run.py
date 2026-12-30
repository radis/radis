"""HAPI: absorptionCoefficient_Voigt, unmodified.  hapi_run.py <case> <n lines, 0 = all> <full|default wing>"""

import hapi
from common import *

c, n, wing = sys.argv[1], int(sys.argv[2]), sys.argv[3]
L, w0, w1, h, T, P, mol, N = load(c, n)
v = L["v"]
q = {
    i: hapi.PYTIPS(mol, int(i), T) / hapi.PYTIPS(mol, int(i), 296.0)
    for i in np.unique(L["iso"])
}
x = w0 + h * np.arange(int(round((w1 - w0) / h)))
d = dict(
    molec_id=[mol] * len(v),
    local_iso_id=[int(i) for i in L["iso"]],
    nu=v.tolist(),
    sw=s296(L["S"], v, L["El"], T, np.array([q[i] for i in L["iso"]])).tolist(),
    elower=L["El"].tolist(),
    gamma_air=(L["gl"] / P).tolist(),
    n_air=[0.0] * len(v),
    delta_air=[0.0] * len(v),
    gamma_self=[0.0] * len(v),
)
hapi.LOCAL_TABLE_CACHE["x"] = dict(
    header=dict(table_name="x", number_of_rows=len(v)), data=d
)
t = []
for _ in range(1 if n == 0 else 2):
    a = time.perf_counter()
    _, k = hapi.absorptionCoefficient_Voigt(
        [(mol, int(i)) for i in q],
        "x",
        Environment=dict(T=T, p=P),
        WavenumberGrid=x,
        Diluent={"air": 1.0},
        HITRAN_units=True,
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
report(c, "hapi_" + wing, x, k, t, N, len(v), version=hapi.HAPI_VERSION)
