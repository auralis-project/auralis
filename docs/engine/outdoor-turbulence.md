# Turbulence

Turbulence reduces interference between direct and reflected sound.
It is off by default.

## Turbulence settings

```python
from auralis.engine.pipeline import BakeConfig

cfg = BakeConfig(turbulence={"mu2": 1e-6, "scale": 1.0})
```

```{eval-rst}
.. autoclass:: auralis.engine.propagation.turbulence.Turbulence
   :no-members:
```

<details>
<summary>From weather measurements to variance</summary>

The configuration dictionary also accepts standard deviations `sigma_t` (K)
and `sigma_wind` (m/s) along the path. For absolute temperature $T_0$ and
sound speed $c$, these add the following contributions to `mu2` and `mu2_wind`.

$$
\mu_T^2 = \frac{\sigma_T^2}{4T_0^2}, \qquad
\mu_u^2 = \left(\frac{\sigma_u}{c}\right)^2
$$

For the Gaussian model, `scale` is the length $L$ in $\exp(-r^2/L^2)$.
For von Kármán it is the outer length. Wind uses a solenoidal correlation.

Unless specified, `cn2` and `cv2` follow the von Kármán inertial range
for either spectrum.

$$
C_n^2 \approx 1.91\,\mu_T^2 L^{-2/3}, \qquad
C_v^2 \approx 1.91\,c^2\mu_u^2 L^{-2/3}
$$

</details>

## Coherence and scattering

Use `coherence` for two interfering paths. Set `shadow_floor=True` to include
energy scattered into a screen or refraction shadow.

```{eval-rst}
.. autofunction:: auralis.engine.propagation.turbulence.coherence

.. autofunction:: auralis.engine.propagation.turbulence.spherical_correlation

.. autofunction:: auralis.engine.propagation.turbulence.mean_square_two_path

.. autofunction:: auralis.engine.propagation.turbulence.cross_section

.. autofunction:: auralis.engine.propagation.turbulence.scattered_floor
```

<details>
<summary>Path coherence and the scattering limit</summary>

For phase variance $\sigma^2$ after the amplitude correction and correlation $\rho$,
the interference factor is $T=\exp[-\sigma^2(1-\rho)]$.
For Gaussian temperature fluctuations with no wind shift and maximum separation $h$,

$$
\rho = \frac{\sqrt{\pi} L}{2h}\,\mathrm{erf}(h/L).
$$

See *Predicting Outdoor Sound*, equations 10.17 to 10.20.

In a shadow, `scattered_floor` integrates over the volume visible to both ends.
Each volume element contributes $\sigma(\theta)\,dV/(r_1^2 r_2^2)$ before air and
ground losses. Here $r_1$ and $r_2$ are the distances to the source and listener.
Small `theta_min_deg` values indicate that forward scattering can dominate.

</details>

## Time series

Moving eddies correlate the delays of nearby paths. At time lag $\tau$ the
transverse shift is $v\tau$, where $v$ is the advection speed.

```{eval-rst}
.. autofunction:: auralis.engine.propagation.turbulence.fluctuation_series

.. autofunction:: auralis.engine.propagation.turbulence.render_fluctuating
```
