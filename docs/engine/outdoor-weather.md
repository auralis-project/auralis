# Weather and refraction

Wind and temperature change how fast sound travels at different heights.
This bends the sound path.

| Conditions | What a listener near the ground may hear |
| --- | --- |
| Downwind or cool ground at night | Sound bends down and can carry farther. |
| Upwind or warm ground by day | Sound bends up and can leave a quiet area. |

Over distances beyond 100 m, the change in level can exceed **10 dB**.
[Turbulence](outdoor-turbulence.md) can scatter sound back into quiet areas.

## Sound speed profiles

```python
from auralis.engine.propagation import weather

downwind = weather.effective(c_ground=343.0, temperature_c=15.0,
                             lapse_rate=-0.0098, wind_ref=5.0, wind_height=10.0,
                             roughness=0.1, wind_angle_deg=0.0)
night = weather.linear(343.0, 0.1)          # strong inversion
print(downwind([0.0, 10.0, 100.0]))
```

```{eval-rst}
.. autoclass:: auralis.engine.propagation.weather.SoundSpeedProfile
   :no-members:

.. autofunction:: auralis.engine.propagation.weather.linear

.. autofunction:: auralis.engine.propagation.weather.logarithmic

.. autofunction:: auralis.engine.propagation.weather.piecewise_linear

.. autofunction:: auralis.engine.propagation.weather.effective

.. autofunction:: auralis.engine.propagation.weather.linear_fit
```

## Propagation over flat ground

```python
from auralis.engine.propagation import pe, weather

res = pe.gfpe(100.0, source_height=5.0, max_range=2000.0, heights=[1.5],
              profile=weather.linear(343.0, 0.1), ground="D",
              air_db_per_m=2.2e-4)
level = res.level_re_free_field()[:, 0]     # dB, one value per range step
```

```{eval-rst}
.. autofunction:: auralis.engine.propagation.pe.gfpe

.. autoclass:: auralis.engine.propagation.pe.PEResult
   :members: level_re_free_field, level_re_1m

.. autofunction:: auralis.engine.propagation.pe.transfer_function
```

<details>
<summary>Phase screen and range of validity</summary>

Each step propagates the direct, reflected and surface waves in a uniform
atmosphere. Half the phase correction is applied on each side of the step.
For local wavenumber $k(z)$ and reference wavenumber $k_a$, the corrections
per metre are

$$
\Delta k_{\mathrm{linear}}=k(z)-k_a, \qquad
\Delta k_{\mathrm{quadratic}}=\frac{k(z)^2-k_a^2}{2k_a}.
$$

The linear form is exact for horizontal propagation. Both starters assume
normal incidence for the image source. This approximation loses accuracy
within a fraction of a wavelength of soft ground.

</details>

## Curved rays

```python
from auralis.engine.propagation import curved_rays

rays = curved_rays.eigenrays(1000.0, zs=5.0, zr=1.0, c0=343.0, gradient=0.1)
for ray in rays:
    print(ray.bounces, ray.travel_time, ray.amplitude, ray.caustics)
p = curved_rays.pressure(rays, [500.0, 1000.0], ground="D")
```

```{eval-rst}
.. autofunction:: auralis.engine.propagation.curved_rays.eigenrays

.. autoclass:: auralis.engine.propagation.curved_rays.Eigenray
   :no-members:

.. autofunction:: auralis.engine.propagation.curved_rays.pressure
```
