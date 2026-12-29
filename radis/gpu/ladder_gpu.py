# -*- coding: utf-8 -*-
"""Prototype: the ladder (:py:mod:`radis.lbl.ladder`) on a GPU.

Not used by the rest of RADIS.

The line list is sent once. Then, for each temperature, the CPU computes the kernels (step
4b.1) with ``ladder.py``, and the GPU does all the rest: line strengths, widths, and steps
4b.2 to 5. Only the spectrum is read back.

All functions of this file were written by AI [Claude Opus 5.6].
"""

from ctypes import Structure, c_float, c_int, sizeof

import numpy as np
import vulkan as vk

from radis.gpu.gpu import shader_path
from radis.gpu.params import c2, init_L_params
from radis.gpu.vulkan.vulkan_compute_lib import GPUApplication, GPUBuffer, GPUCommand
from radis.lbl import ladder

LOCAL = 64  # threads per group


class _Params(Structure):
    """Numbers sent for each temperature, see cmdLadderConvolve.comp

    Written by AI [Claude Opus 5.6]
    """

    _fields_ = [
        *((x, c_float) for x in ("c2T", "log_rT", "p", "gG", "start", "h", "trunc")),
        *((x, c_int) for x in ("S", "M", "M_wing", "unused1", "unused2")),
        ("grids", c_int * 4 * 32),
        ("parts", c_int * 4 * 32),
    ]


class LadderGPU(GPUApplication):
    """Send the lines to the GPU, then compute spectra with :py:meth:`spectrum`

    Written by AI [Claude Opus 5.6]

    Parameters
    ----------
    position: array (float64), sorted
        positions at the pressure p (cm-1), all in the spectral range
    log_S0, El: arrays
        the strength of a line is ``exp(log_S0 - c2 * El / T) * (1 - exp(-c2 * position / T))``
    gamma, n: arrays
        Lorentz half width at 296 K (cm-1/bar), and its temperature exponent
    molar_mass, p: float
        g/mol, bar
    start, h, S, trunc: see :py:func:`~radis.lbl.ladder.sum_lines`

    shortcut: one isotope, one group of Gauss widths, lines wider than 16 steps refused, and a
    change of pressure needs a new object. Upgrade if the GPU is used in RADIS.
    """

    def __init__(
        self, position, log_S0, El, gamma, n, molar_mass, p, start, h, S, trunc=50.0
    ):
        super().__init__(path=shader_path, verbose=False)
        self.grid = h, S, trunc
        pad = ladder.PADDING
        if np.any(np.diff(position) < 0):
            raise ValueError("Lines must be sorted by position")
        if position[0] < start or position[-1] > start + (S - 1) * h:
            raise ValueError("Lines must be in the spectral range")
        if position[-1] > ladder.GROUP_RATIO * position[0]:
            raise ValueError("Gauss widths are too different for one group")
        # gamma_G = gG * position * sqrt(T)
        self.gG = 3.5811630e-7 * np.sqrt(1 / molar_mass)
        self.G_limits = self.gG * position[0], self.gG * position[-1]
        self.L_limits = init_L_params(n, np.atleast_2d(gamma))
        # 32 bits are not enough for positions: 2e-4 cm-1 at 2300 cm-1. Keep the grid point,
        # and the distance to it
        x = (position - start) / h
        point = np.rint(x)
        offset = (x - point).astype(np.float32)
        first = np.searchsorted(point, np.arange(-pad, S + pad + 1)).astype(np.uint32)
        self.log_scale = float(np.max(log_S0 - c2 / 1000 * El))
        lines = offset, log_S0 - self.log_scale, El, gamma, n

        self.params_d = GPUBuffer(sizeof(_Params), usage="uniform", binding=0)
        self.lines_d = GPUBuffer(4 * 5 * len(position), binding=1)
        self.lines_d.copyToBuffer(np.column_stack(lines).astype(np.float32), 0, 2**25)
        self.first_d = GPUBuffer(first.nbytes, binding=2)
        self.first_d.copyToBuffer(first)
        self.kernels_d = GPUBuffer(4 * 6 * 48, binding=3)
        # grids: the widths do not change their number, see choose_grids
        self.n_grids = len(ladder.choose_grids(h, S, trunc, (h, h), (h, h))[1]) - 1
        sizes, offsets = ladder._layout(S, self.n_grids)
        self.sticks_d = GPUBuffer(4 * 48 * sizes[0], binding=4)
        self.wing_sticks_d = GPUBuffer(4 * 48 * int(offsets[-1]), binding=5)
        self.conv_kernels_d = GPUBuffer(4 * 48 * 2**14, binding=6)  # below 5000 points
        self.to_wings_d = GPUBuffer(4 * 48 * 48, binding=7)
        self.cached = vk.VK_MEMORY_PROPERTY_HOST_CACHED_BIT
        self.out_d = GPUBuffer(4 * int(offsets[-1]), binding=8)

        self.params = self.params_d.getHostStructPtr(_Params)
        self.params.p, self.params.h, self.params.trunc = p, h, trunc
        self.params.start, self.params.S = start - pad * h, sizes[0]
        for grid, (offset, size) in enumerate(zip(offsets, sizes)):
            self.params.grids[grid][:2] = int(offset), size

        def convolve(step, grid):
            groups = sizes[grid] // LOCAL + 1, 1, 1
            constants = LOCAL, 1, 1, step, grid
            return self.cmdScheduleShader("cmdLadderConvolve.spv", groups, constants)

        # GPUs with their own memory: copy the numbers of this temperature to the GPU, and the
        # result back. These copies do nothing if the memory is shared
        inputs = self.params_d, self.kernels_d, self.to_wings_d, self.conv_kernels_d
        self.command_list = [
            *(buffer.cmdTransferStagingBuffer("H2D") for buffer in inputs),
            GPUCommand(self._wait, [], {}),
            self.cmdScheduleShader(
                "cmdLadderSticks.spv", (sizes[0] // LOCAL + 1, 1, 1), (LOCAL, 1, 1)
            ),
            convolve(0, 0),
            *(convolve(1, grid) for grid in range(1, self.n_grids)),
            *(convolve(2, grid) for grid in range(self.n_grids)),
            *(convolve(3, grid) for grid in range(self.n_grids - 2, -1, -1)),
            GPUCommand(self._wait, [], {}),
            self.out_d.cmdTransferStagingBuffer("D2H", size=4 * sizes[0]),
            GPUCommand(self._wait, [], {}),
        ]
        self.writeCommandBuffer()

    cached = 0

    def createBuffer(self, bufferSize, kind=0, usage=0, **kwargs):
        """Same as in RADIS, but the buffer can be copied, and the result is in memory that
        the CPU reads fast

        Written by AI [Claude Opus 5.6]
        """
        copies = (
            vk.VK_BUFFER_USAGE_TRANSFER_SRC_BIT | vk.VK_BUFFER_USAGE_TRANSFER_DST_BIT
        )
        kwargs["usage"] = usage | copies
        if self.cached:
            buffer = super().createBuffer(bufferSize, kind | self.cached, **kwargs)
            if buffer[0]:
                return buffer
        return super().createBuffer(bufferSize, kind, **kwargs)

    def _wait(self):
        """Finish all writes (copies and shaders) before the next command, or the CPU, reads

        Written by AI [Claude Opus 5.6]
        """
        everything = vk.VK_PIPELINE_STAGE_ALL_COMMANDS_BIT
        barrier = vk.VkMemoryBarrier(
            sType=vk.VK_STRUCTURE_TYPE_MEMORY_BARRIER,
            srcAccessMask=vk.VK_ACCESS_MEMORY_WRITE_BIT,
            dstAccessMask=vk.VK_ACCESS_MEMORY_READ_BIT | vk.VK_ACCESS_MEMORY_WRITE_BIT,
        )
        vk.vkCmdPipelineBarrier(
            self._commandBuffer,
            everything,
            everything | vk.VK_PIPELINE_STAGE_HOST_BIT,
            *(0, 1, barrier, 0, None, 0, None),
        )

    def kernels(self, T):
        """Step 4b.1: kernels at the temperature T, computed on the CPU by ladder.py

        Written by AI [Claude Opus 5.6]
        """
        h, S, trunc = self.grid
        log_rT = np.log(296 / T)
        L = [
            self.params.p * np.exp(f(np.array(A) * log_rT + np.array(B)))
            for f, (A, B, _) in zip((np.min, np.max), self.L_limits)
        ]
        G = [x * np.sqrt(T) for x in self.G_limits]
        L, G = ladder._round_out(L, 4), ladder._round_out(G, 16)
        center_grid, windows = ladder.choose_grids(h, S, trunc, L, G)
        if center_grid > 0:
            raise ValueError("The step is too small for these widths")
        if trunc < 14 * (L[1] + G[1]):  # see _widths
            raise ValueError("The truncation is too small for these widths")
        kernels = ladder.shared_kernels(h, S, trunc, 0, len(windows) - 1, L, G)
        if kernels["error"] >= ladder.TOL:
            raise ValueError("Lorentz widths are too different for shared kernels")
        return kernels

    def spectrum(self, T):
        """Sum of all lines at the temperature T: array (float64, size S)

        Written by AI [Claude Opus 5.6]
        """
        k = self.kernels(T)
        table = np.vstack([k["distances"], k["scales"], k["windows"]])
        self.kernels_d.fromArray(np.ascontiguousarray(table.T))
        self.to_wings_d.fromArray(np.ascontiguousarray(k["to_wings"]))
        self.params.M, self.params.M_wing = k["to_wings"].shape
        self.params.c2T, self.params.log_rT = c2 / T, np.log(296 / T)
        self.params.gG = self.gG * np.sqrt(T)
        # line center, then left and right wings for each grid. Unit of the offsets: 4 numbers
        parts = [(0, k["center"][1], 0, k["center_kernels"].shape[1])]
        arrays = [k["center_kernels"]]
        offset = arrays[0].size // 4
        for grid in range(1, self.n_grids):
            left, right = np.flatnonzero(k["wings"][:, 0] == grid)
            pair = k["wing_kernels"][left], k["wing_kernels"][right]
            j0 = k["wings"][[left, right], 1]
            parts.append((offset, *map(int, j0), pair[0].shape[1]))
            arrays += pair
            offset += 2 * pair[0].size // 4
        for grid, part in enumerate(parts):
            self.params.parts[grid][:] = part
        self.conv_kernels_d.fromArray(np.concatenate([x.T.ravel() for x in arrays]))
        self.run()
        out = np.empty(self.grid[1], np.float32)
        self.out_d.toArray(out, srcOffset=4 * ladder.PADDING)
        return out.astype(np.float64) * np.exp(self.log_scale)
