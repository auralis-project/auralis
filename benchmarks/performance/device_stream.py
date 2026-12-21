"""Measure CUDA sensor latency on a synthetic room and a two-channel device."""

import argparse
from types import SimpleNamespace

import numpy as np

from auralis import DRTF, AcousticSensor


def main():
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=int, default=4096)
    parser.add_argument("--blocks", type=int, default=50)
    args = parser.parse_args()
    if args.blocks < 1:
        parser.error("Use a positive block count")
    rng = np.random.default_rng(42)
    responses = rng.random((16, 2, 1024, 4))
    field = SimpleNamespace(
        source_grid=rng.random((16, 3)),
        receiver_grid=rng.random((2, 3)),
        responses=responses,
        ir=responses[..., 0],
        sample_rate=48000,
        speed=343.0,
        _paths={"keys": []},
    )
    filters = DRTF(48, rng.random((48, 2, 192)), 48000, [[0, 0.1, 0], [0, -0.1, 0]])
    inputs = [torch.rand((args.batch, width), device="cuda") for width in (3, 3, 4, 256)]
    for mode in (
        {},
        {"cuda_graph": True},
        {"neighbors": 2, "cuda_graph": True},
        {"directional": True, "cuda_graph": True},
    ):
        sensor = AcousticSensor(field, filters, args.batch, device_id="cuda:0", **mode)
        for _ in range(5):
            sensor.step(*inputs)
        start, stop = (torch.cuda.Event(enable_timing=True) for _ in range(2))
        start.record()
        for _ in range(args.blocks):
            output = sensor.step(*inputs)
        stop.record()
        stop.synchronize()
        if not torch.isfinite(output).all():
            raise RuntimeError("The sensor returned non-finite samples")
        print(mode, round(start.elapsed_time(stop) / args.blocks, 3), "ms per block")


if __name__ == "__main__":
    main()
