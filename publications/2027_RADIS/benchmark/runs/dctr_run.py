"""Bharadwaj's DCTR program (run only, GPL-3.0) on in_<case>.npz, 256 width bins, 4 points, width range of the list.  dctr_run.py <case> [n]"""

from common import *
import re, glob, shutil, struct

c = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 0
L, w0, w1, h, T, P, mol, N = load(c, n)
ns = int(sys.argv[3]) if len(sys.argv) > 3 else 4
h = float(sys.argv[4]) if len(sys.argv) > 4 else h
tag = "" if len(sys.argv) < 4 else f"_{ns}_{h:g}"
X, LEN = 0.2, 5.0
MOL = {1: "H2O", 2: "CO2", 5: "CO2"}[mol]
ID = {"H2O": "01", "CO2": "02"}[MOL]
# his program knows no CO: the name is only a label, lines and mass are given below
W0, W1 = int(w0), int(w1)
v, S, gl = L["v"], L["S"], L["gl"]
R = f"{D}/../../dctr"
B = f"{D}/dc_{c}{tag}"
shutil.rmtree(B, ignore_errors=True)
[
    os.makedirs(f"{B}/{q}")
    for q in (f"Data/HITRAN2020/{MOL}", "PathSpecifications", "Temp")
]
um, iso = np.unique(
    np.round(T * (3.581163e-7 * v / L["gg"]) ** 2, 2), return_inverse=True
)
iso = iso + 1
F = 101325 * 6.02214076e23 * 1e-6 / 8.314 / T * X * LEN
sc = 1 / S.max()
I0 = S * sc / F * np.expm1(-C2 * v / 296) / np.expm1(-C2 * v / T)
rec = np.zeros(len(v), dtype=[("d", "<f8", 8), ("i", "<i4")])
rec["d"][:, 0], rec["d"][:, 1], rec["d"][:, 4], rec["d"][:, 5], rec["i"] = (
    v,
    I0,
    gl,
    gl,
    iso,
)
rec.tofile(f"{B}/Data/HITRAN2020/{MOL}/{ID}_{W0}_{W1}.bin")
key = f"HITRAN {MOL}"
key = bytes([len(key)]) + key.encode()
i4 = lambda *a: struct.pack(f"<{len(a)}i", *a)
f8 = lambda *a: struct.pack(f"<{len(a)}d", *a)
m = len(um)
open(f"{B}/PartitionFunctionTables.bin", "wb").write(
    i4(1)
    + key
    + i4(m)
    + b"".join(i4(j + 1, 1, 2) + f8(1, 1, 5000, 1, 0, 0, 0, 1) for j in range(m))
    + i4(1)
    + key
    + i4(m)
    + b"".join(i4(j + 1, 2) + f8(1, 5000) for j in range(m))
    + i4(1)
    + key
    + f8(296)
    + i4(1)
    + key
    + i4(m)
    + b"".join(i4(j + 1) + f8(1) for j in range(m))
)
open(f"{B}/Data/molecularWeights.dat", "w").write(
    MOL + "\n" + "".join(f"{j + 1}\t{q}\n" for j, q in enumerate(um))
)
open(f"{B}/PathSpecifications/path.dat", "w").write(
    f"Slab1\n{{\nTemperature\t{T}\nPressure\t1\nLength\t{LEN}\n{MOL} MoleFraction\t{X}\n}}\n"
)
for a, q in (("min", gl.min()), ("max", gl.max())):
    for b in ("self", "air"):
        np.savetxt(
            f"{B}/Data/HITRAN2020 {MOL} {a} {b} widths.dat",
            np.full((300, 22), q),
            delimiter="\t",
        )
open(f"{B}/DCTRInput.dat", "w").write(
    f"description=x\nwnumstart={W0}\nwnumend={W1}\nwavenumberresolution={h}\nintensitycutoff=0\nprofile=voigt\nspecies=HITRAN2020 {MOL}\nnwidths=256\nnbinsplit={ns}\npathfile=path.dat\n"
)


def run(reps):
    os.environ["REPS"] = str(reps)
    shutil.rmtree(f"{B}/Outputs", ignore_errors=True)
    _, st, mem, log = child(
        ["dotnet", f"{R}/out/DCTRClasses.dll", B], B, f"{B}/log.txt"
    )
    assert st == 0 and log.count("Run complete: Success") == reps, log[-3000:]
    r = [
        {
            a: float(b)
            for a, b in re.findall(
                r"^RHTC: ([^:]*(?:: GetData)?): Time: (\S+) s",
                open(d + "/TimeReport.dat").read(),
                re.M,
            )
        }
        for d in sorted(glob.glob(f"{B}/Outputs/DCTR/*/*"))
    ]
    d = sorted(glob.glob(f"{B}/Outputs/DCTR/*/*"))[-1]
    return (
        np.loadtxt(d + "/absorptances.dat"),
        [q["Rapid calcs"] + q["Rapid solver finalization"] for q in r],
        mem,
        open(d + "/Widths.dat").read().split("\n")[:3],
    )


_, cold, mem, _ = run(1)
a, warm, _, wd = run(5)
print("widths", wd)
x = w0 + h * np.arange(len(a))
assert abs(a[:, 0] - x).max() < 1e-5, abs(a[:, 0] - x).max()
report(c, "dctr" + tag, x, a[:, 1] / sc, cold + warm[1:], N, len(v), mem=mem)
