# Moving sources and listeners

A passing source changes pitch because its distance to you changes.
Auralis updates the direct sound at each sample and blends the slower
changes in reverberation between key frames.

![Direct sound, reflections, late sound and low frequencies](../figures/auralisation_moving.svg)

Moving both the source and listener can require many more wave runs than
moving just one. [Estimate the cost first](large-scenes.md).

## Render motion

Use the scene, listener and config from the [engine example](../scripting/engine-api.md).
`dry` is a mono signal at the sample rate of `config`.

```python
import numpy as np
from auralis.engine import MotionConfig, MovingSource, Trajectory, render_moving

times = np.linspace(0, 6, 33)
points = np.column_stack((1 + times, np.full(33, 2.0), np.full(33, 1.5)))
moving = MovingSource("S1", Trajectory(times, points))
motion = MotionConfig(base=config, doppler=True)
audio, info = render_moving(scene, moving, listener, dry, motion)
```

```{eval-rst}
.. autofunction:: auralis.engine.rendering.motion.render_moving

.. autofunction:: auralis.engine.rendering.motion.render_scene_moving
```

## Trajectories and settings

```{eval-rst}
.. autoclass:: auralis.engine.rendering.motion.Trajectory
   :no-members:

.. autoclass:: auralis.engine.rendering.motion.MovingSource
   :no-members:

.. autoclass:: auralis.engine.rendering.motion.MotionConfig
   :no-members:
```
