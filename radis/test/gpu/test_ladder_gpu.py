# -*- coding: utf-8 -*-
"""Test of the prototype of the ladder on a GPU. Needs a GPU

Written by AI [Claude Opus 5.6]
"""

import numpy as np
import pytest

from radis.lbl.ladder import sum_lines


@pytest.mark.needs_gpu
@pytest.mark.fast
@pytest.mark.parametrize("own_memory", [False, True])
def test_ladder_gpu_equals_cpu(own_memory, monkeypatch, capsys):
    """Same lines on the GPU and on the CPU, at 2 temperatures. The result is repeatable

    With ``own_memory``, the GPU is used like a card that has its own memory: every number
    goes through a copy.

    Written by AI [Claude Opus 5.6]
    """
    import vulkan as vk

    from radis.gpu.ladder_gpu import LadderGPU, c2
    from radis.gpu.vulkan.vulkan_compute_lib import GPUApplication

    # Fails without a GPU: a skipped test would hide it. The log gives the name of the GPU
    with capsys.disabled():
        GPUApplication(verbose=True).free()

    if own_memory:
        create = GPUApplication.createBuffer
        on_gpu = vk.VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT
        shared = on_gpu | vk.VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT

        def createBuffer(self, size, kind, **kwargs):
            if kind & shared == shared:
                return None, None, -1
            buffer = create(self, size, kind | on_gpu, **kwargs)
            return buffer if buffer[0] else create(self, size, kind, **kwargs)

        monkeypatch.setattr(GPUApplication, "createBuffer", createBuffer)

    N, p, mass, start, h, S = 20000, 0.01, 44.0, 2300.0, 0.002, 20001
    r = np.random.default_rng(0)
    position = np.sort(r.uniform(start + 1, start + 39, N))
    log_S0, El = r.normal(0, 3, N), r.uniform(0, 12000, N)
    gamma, n = r.uniform(0.05, 0.12, N).round(4), r.uniform(0.5, 0.8, N).round(2)
    gpu = LadderGPU(position, log_S0, El, gamma, n, mass, p, start, h, S)
    if own_memory:
        assert not any(buffer._combined for buffer in gpu._bufferObjects)
    for T in (300, 1500):
        intensity = np.exp(log_S0 - c2 * El / T) * (1 - np.exp(-c2 * position / T))
        gamma_L = p * gamma * (296 / T) ** n
        gamma_G = 3.5811630e-7 * position * np.sqrt(T / mass)
        # all grids with shared kernels, as on the GPU
        cpu = sum_lines(
            position,
            intensity,
            gamma_L,
            gamma_G,
            start,
            h,
            S,
            50.0,
            first_shared_grid=0,
        )
        result = gpu.spectrum(T)
        assert np.abs(result / cpu - 1).max() < 5e-4
        assert np.array_equal(result, gpu.spectrum(T))
    gpu.free()
