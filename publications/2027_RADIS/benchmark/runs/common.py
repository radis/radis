import json
import os
import resource
import sys
import time

import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
C2 = 1.4388028496642257


def load(c, n=0):  # n > 0: n lines picked at random (same ones for every code)
    Z = dict(np.load(f"{D}/in_{c}.npz"))
    N = len(Z["v"])
    i = (
        np.sort(np.random.default_rng(1).choice(N, n, replace=False))
        if n and n < N
        else slice(None)
    )
    L = {k: Z[k][i] for k in ("v", "S", "gl", "gg", "El", "iso", "m")}
    w0, w1, h, T, P = [float(Z[k]) for k in ("w0", "w1", "h", "T", "P")]
    return L, w0, w1, h, T, P, int(Z["mol"]), N


def report(
    c, code, x, k, t, N, n, given=None, **kw
):  # given = lines as the code received them, when they differ
    np.savez(f"{D}/out_{c}_{code}.npz", x=x, k=k, n=n if n < N else 0, **(given or {}))
    r = dict(
        case=c,
        code=code,
        points=len(x),
        lines=n,
        of=N,
        first=t[0],
        best=min(t),
        n=len(t),
        **kw,
    )
    r.setdefault("mem", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    print(json.dumps(r), flush=True)
    open(f"{D}/runs.jsonl", "a").write(json.dumps(r) + "\n")


def s296(S, v, El, T, Qr=1.0):
    return (
        S
        * Qr
        * np.exp(C2 * El * (1 / T - 1 / 296))
        * np.expm1(-C2 * v / 296)
        / np.expm1(-C2 * v / T)
    )  # Qr = Q(T) / Q(296)


def child(cmd, cwd, log):
    import subprocess

    a = time.perf_counter()
    p = subprocess.Popen(
        cmd,
        cwd=cwd,
        stdin=open(cmd[-1]) if cmd[-1].endswith(".inp") else subprocess.DEVNULL,
        stdout=open(log, "w"),
        stderr=subprocess.STDOUT,
    )
    _, st, ru = os.wait4(p.pid, 0)
    return time.perf_counter() - a, st, ru.ru_maxrss / 1024, open(log).read()
