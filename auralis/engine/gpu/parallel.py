"""Run the wave solver for different sources on separate GPUs."""
from collections import deque
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import time

_SCENE = None


def devices(ordinals, option="source_gpus"):
    """Translate visible ordinals to device identifiers without changing the parent."""
    from .memory import _visible_gpus
    if not isinstance(ordinals, (list, tuple)) or not ordinals:
        raise ValueError(f"{option} requires a nonempty list of visible GPU ordinals")
    if any(type(x) is not int or x < 0 for x in ordinals) or len(set(ordinals)) != len(ordinals):
        raise ValueError(f"{option} requires distinct nonnegative GPU ordinals")
    if option == "source_gpus" and os.environ.get("AURALIS_FDTD_GPUS", "").strip():
        raise ValueError("source_gpus cannot be combined with AURALIS_FDTD_GPUS")
    visible = _visible_gpus()
    if visible is None:
        return [str(x) for x in ordinals]
    if any(x >= len(visible) for x in ordinals):
        raise ValueError(f"{option} exceeds the visible GPU count")
    return [visible[x] for x in ordinals]


def _initialize(scene, device):
    global _SCENE
    os.environ["CUDA_VISIBLE_DEVICES"] = device
    _SCENE = scene


def _solve(source, receivers, cfg):
    from ..wave.fdtd import wave_on_gpu
    from ..pipeline import source_low_bands
    if not wave_on_gpu(cfg.engine):
        raise RuntimeError(f"No usable GPU for source {source.name}")
    low, _ = source_low_bands(_SCENE, source, receivers, cfg)
    if len(low) != len(receivers) or any(info.engine != "gpu" for _, info, _ in low.values()):
        raise RuntimeError(f"Missing GPU wave results for source {source.name}")
    return low, time.perf_counter()


class SourcePool:
    """One spawned process per GPU, with at most one queued result per device."""

    def __init__(self, stack, scene, cfg, ordinals):
        from ..wave.fdtd import wave_on_gpu
        ids = devices(ordinals)
        if not cfg.fdtd or not wave_on_gpu(cfg.engine):
            raise ValueError("source_gpus requires a GPU wave band")
        self.pools = []
        for device in ids:
            pool = ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn"),
                                       initializer=_initialize, initargs=(scene, device))
            stack.callback(pool.shutdown, wait=True, cancel_futures=True)
            self.pools.append(pool)
        self.seconds = 0.

    def results(self, jobs, cfg):
        """Yield low bands in submission order, overlapping rendering with later solves."""
        jobs = iter(jobs)
        pending = deque()
        start = time.perf_counter()
        end = start

        def submit(pool):
            job = next(jobs, None)
            if job is not None:
                pending.append((pool, pool.submit(_solve, *job, cfg)))

        for pool in self.pools:
            submit(pool)
        while pending:
            pool, future = pending.popleft()
            low, done = future.result()
            end = max(end, done)
            self.seconds = end - start
            submit(pool)
            yield low
