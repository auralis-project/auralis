# Wall losses along late paths

Which surfaces absorb the sound that reaches a listener? This check repeats the same
ray paths with slightly less reflection to estimate how often the paths hit each
material.

<details class="report">
<summary>Settings, tests and results</summary>

`benchmarks/validation/rendering/loss_check.py` measures which walls the energy reaching the receiver has
encountered. It replays the native tracer with the same seeds and slightly lower
energy reflection factors. A path with $n$ contacts with a material loses a factor
$\exp(-nh)$ when its reflection factor is multiplied by $\exp(-h)$.
The negative derivative of log received energy at $h=0$ therefore counts contacts
weighted by received energy. The script uses a second-order forward difference
with $h=0.002$. It repeats the probe for the seating alone and for all walls.
A lossless, unscored 8 kHz band prevents early termination by Russian roulette.

The window runs from 15 to 35 dB below the initial energy in the predicted
Eyring decay. The spacing estimate divides mean flight distance by mean contact
count plus one, including both end segments. Each pair has equal weight.
This is a receiver statistic. The mean chord $4V/S$ describes a diffuse field
sampled at the walls. The two averages can differ even for a closed mesh.

Run the following command for CR3 and CR4. Repeat CR4 with `chart` and `initial`
in place of `manifest`. Each run checks the material tables and uses three seeds,
ten omnidirectional pairs and 30,000 rays per pair. Only stochastic reflections
enter the decay. The control runs use the same geometry. The uniform case
spreads the same total absorption over all surfaces. The diffuse case scatters
every reflection. The distance case moves the area-averaged Eyring wall loss
into a constant loss per metre. No measured decay enters the calculation.

```bash
python -m benchmarks.validation.rendering.loss_check losses.csv --room CR4 --materials manifest --cuda
```

At 1 kHz the results in `benchmarks/validation/rendering/data/loss_rooms.csv` give the following means.

| Quantity | CR3 | CR4 |
|---|---:|---:|
| Seating share of area | 6.47% | 9.53% |
| Seating share of contacts | 8.09% | 9.50% |
| Mean chord (m) | 4.82 | 5.92 |
| Late path spacing (m) | 6.03 | 8.36 |
| Eyring (s) | 1.330 | 2.095 |
| Traced T30 (s) | 1.492 | 2.364 |
| Uniform T30 (s) | 1.511 | 2.600 |
| Diffuse T30 (s) | 1.506 | 2.419 |
| Uniform and diffuse T30 (s) | 1.521 | 2.650 |
| Distance T30 (s) | 1.312 | 2.100 |

The seats receive at least roughly their area share of contacts. Removing the
concentration of absorption on the seats or making every bounce diffuse fails
to shorten the decay. Changing how losses accumulate along the path has a much
larger effect. The distance control checks the diffuse assumption. It cannot
establish which model best describes the actual surfaces.

</details>
