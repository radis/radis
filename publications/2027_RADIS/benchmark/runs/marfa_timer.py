"""Copy of MARFA with a timer around its broadening step only: lines, strengths and widths at T are put in memory first.  marfa_timer.py <MARFA> <copy>
The line sum itself is not touched. Written by AI [Claude Opus 5.6]"""

import os
import shutil
import sys

A, B = sys.argv[1:]
shutil.rmtree(B, ignore_errors=True)
shutil.copytree(A, B, ignore=shutil.ignore_patterns(".git", "output"))


def sub(f, *pairs):
    s = open(f"{B}/{f}").read()
    for a, b in pairs:
        assert s.count(a) == 1, (f, a, s.count(a))
        s = s.replace(a, b)
    open(f"{B}/{f}", "w").write(s)


s = open(f"{B}/src/LBL.f90").read()
i = s.index("            read(databaseFileUnit")
j = s.index("            ! DEBUG SECTION !", i)
i2 = s.index("            ! Setting the molar weight")
j2 = s.index("            ! DEBUG SECTION !", i2)
s = (
    s[:i]
    + "            lineWV = memV(I)\n            ios2 = 0\n"
    + s[j:i2]
    + "            shiftedLineWV = memS(I); dopHWHM = memD(I); lorHWHM = memL(I); lineIntensity = memI(I)\n"
    + s[j2:]
)
s = s.replace(
    "contains\n",
    """    real(kind=DP), allocatable :: memV(:), memS(:)
    real, allocatable :: memD(:), memL(:), memI(:)
    integer(kind=8) :: tick0, tick1, tickRate, ticks = 0

contains

    subroutine preload()
        integer :: n, k, e
        inquire(unit=databaseFileUnit, size=n)
        n = n / 36
        allocate(memV(n), memS(n), memD(n), memL(n), memI(n))
        do k = 1, n
            read(databaseFileUnit, rec=k, iostat=e) lineWV, refLineIntensity, gammaForeign, gammaSelf, lineLowerState, &
                                                    foreignTempCoeff, jointMolIso, deltaForeign
            if (e /= 0) stop 9
            isotopeNum = jointMolIso/100
            molarMass = WISO(isotopeNum)
            memV(k) = lineWV
            memS(k) = shiftedLinePosition(lineWV, pressure)
            memD(k) = dopplerHWHM(memS(k), temperature, molarMass)
            memL(k) = lorentzHWHM(pressureParameter=pressure, partialPressureParameter=pSelf, temperatureParameter=temperature)
            memI(k) = intensityOfT(temperature)
        end do
    end subroutine preload
""",
    1,
)
open(f"{B}/src/LBL.f90", "w").write(s)
sub(
    "app/main.f90",
    (
        "        SUBINTERVALS_LOOP: do while",
        "        call preload()\n        SUBINTERVALS_LOOP: do while",
    ),
    (
        "            call resetAbsorptionGridValues()",
        "            call system_clock(tick0, tickRate)\n            call resetAbsorptionGridValues()",
    ),
    (
        "            call cascadeInterpolation()",
        "            call cascadeInterpolation()\n            call system_clock(tick1)\n            ticks = ticks + tick1 - tick0",
    ),
    (
        '    print *, "Took: "',
        '    print *, "Broadening: ", real(ticks, DP) / tickRate\n    print *, "Took: "',
    ),
)
