# -*- coding: utf-8 -*-
"""
=======================
GPU Accelerated Spectra
=======================

Example using GPU calculation with :py:meth:`~radis.lbl.SpectrumFactory.eq_spectrum_gpu`

.. note::

    Systems with a dedicated GPU often have multiple devices available, because they also have an integrated GPU in the
    main processor. This can be selected by chosing a different device_id (e.g. 'nvidia' or 'intel').
    The device id could be a string or an integer. The integer is the device number, starting from 0.
    Look at the device overview printed when running the GPU spectrum to see what options are available.

    Make sure to call gpu_exit() at the end to release all GPU resources.
    This can't be done automatically because Radis doesn't know how long you want to keep using the GPU.
    If you want to immediately exit the GPU calculations, the keyword exit_gpu=True can be passed to
    sf.eq_spectrum_gpu(), but this is uncommon because it doesn't leverage the full power of GPU calculations.

"""

import radis
from radis import SpectrumFactory, plot_diff

# The GPU backend (eq_spectrum_gpu) is not implemented with the shipped default
# SPARSE_WAVERANGE='multi_sparse_grid'. Fall back to the legacy "simple" sparse
# grid so the CPU and GPU parts of this example run identically to previous
# versions.
_sparse_waverange_init = radis.config["SPARSE_WAVERANGE"]
radis.config["SPARSE_WAVERANGE"] = "simple"

sf = SpectrumFactory(
    2150,
    2450,  # cm-1
    molecule="CO2",
    isotope="1",
    wstep=0.002,
    optimization="simple",  # LDM, as in the GPU tests, to bound CPU memory
)

sf.fetch_databank(
    source="hitran"
)  # use hitemp or exomol for accuracy at high tempertatures

T = 1500.0  # K
p = 1.0  # bar
x = 0.8
l = 0.2  # cm
w_slit = 0.5  # cm-1

s_cpu = sf.eq_spectrum(
    name="CPU",
    Tgas=T,
    pressure=p,
    mole_fraction=x,
    path_length=l,
)
s_cpu.apply_slit(w_slit, unit="cm-1")

s_gpu = sf.eq_spectrum_gpu(
    name="GPU",
    Tgas=T,
    pressure=p,
    mole_fraction=x,
    path_length=l,
    # device_id='nvidia',
    exit_gpu=True,
)
s_gpu.apply_slit(w_slit, unit="cm-1")

plot_diff(s_cpu, s_gpu, var="emissivity", wunit="nm", method="diff")

# s_gpu.exit_gpu()

# restore the user configuration (SPARSE_WAVERANGE is a global setting)
radis.config["SPARSE_WAVERANGE"] = _sparse_waverange_init
