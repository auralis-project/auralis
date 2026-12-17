# Analytical tail for Eyring materials

Use `eyring_tail` for a single closed room with well mixed sound, opaque walls and
Eyring absorption data. Leave it off when energy can pass between rooms.

<details class="report">
<summary>Settings, tests and results</summary>

Use `engine={"eyring_tail": True}` or `BakeConfig(eyring_tail=True)` only for
one closed, well mixed room with opaque walls and absorption data intended for
Eyring's formula. The default keeps tracing the entire tail. Keep that default
for coupled spaces, directional late reflections and individual surface data.
The option rejects transmitting walls, large discrepancies between projected
volumes and open scenes detected by the escape test. These checks cannot
identify all openings or distinguish two rooms joined by a door.

The option uses the
[perceptual mixing window](complex-binaural-covariance.md#perceptual-mixing).
It fades the
stochastic energy into a diffuse field with a squared sine weight over one
mean flight time in the convex enclosure. Tracing stops at the end of the fade.
The deterministic events and wave calculation stay unchanged. The late
directional moments become isotropic, including the moments for each octave.
The same model serves single pairs, receiver grids and motion.

For volume $V$, area $S$, sound speed $c$, spherical mean source power $Q$,
area-weighted absorption $a$ and air energy loss $m$ in nepers per metre,
the energy per second in each octave is

$$
\frac{4\pi c Q}{V}\exp\left[-ct\left(m-\frac{S}{4V}\ln(1-a)\right)\right].
$$

The engine integrates this expression over each bin. It uses the median of
the three signed volume projections in absolute value. Neither the level nor
the slope depends on a measured response. The run estimate still budgets a
full trace.

Use `eyring_match=True` with `eyring_tail=True` to set the analytical
level from the traced octave energy over the fade. This option is off
by default. See the [level comparison](../validation/driver-tail.md) for the effect
on mean room curves and the check with initial material estimates.

## Errors at individual receivers

The figures are mean absolute errors over source and receiver pairs and the
four octaves from 500 Hz through 4 kHz. Each cell gives the default followed
by the analytical tail. The chart cases average three seeds. The others use
the manifest seed. The BRAS fitted estimates already use measured decay and
Eyring's formula. The initial estimates provide a separate blind check.

| Room and coefficients | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| CR1 fitted | .354 / 1.154 | .378 / .871 | 32.34 / 39.28 | 1.798 / 2.272 |
| CR2 chart | .116 / .116 | .112 / .107 | 8.32 / 7.37 | .727 / .710 |
| CR3 fitted | .131 / .023 | .140 / .181 | 12.47 / 9.41 | 1.241 / .990 |
| CR3 initial | .201 / .237 | .172 / .320 | 13.22 / 17.49 | 1.261 / 1.508 |
| CR4 chart | .306 / .049 | .275 / .153 | 24.96 / 11.25 | 1.300 / 1.143 |
| CR4 initial | .236 / .442 | .291 / .551 | 21.89 / 32.58 | 1.539 / 1.856 |

The result depends strongly on the input assumptions. CR1 has two rooms
connected by a door. A single time constant misses their energy exchange.
Both blind checks favour the full trace. The large improvement on CR4 with
the published table does not generalise to the initial estimates.

## Published mean curves

Repeat the [Wave and rendering options](../validation/solver-options.md) chart protocol on CR2 and CR4 with
`--workers 5`, with and without `--eyring-tail`, passing `--seed 1234`,
`--seed 2234` and `--seed 3234` in turn. Use the standard grid and ray count.
The runs used CUDA synthesis and calibration on one GB200 per run. Both
variants used subdivision factor two in CR4 after reaching the subgrid limit.
The table averages the three errors on each mean curve. The range shows
seed variation for the analytical tail. Treble has one published curve.

| Mean curve error | Published Treble | Default | Analytical tail | Range |
|---|---:|---:|---:|---:|
| CR2 EDT (s) | .141 | .172 | .175 | .171 to .181 |
| CR2 Ts (ms) | 13.01 | 8.62 | 8.08 | 7.89 to 8.43 |
| CR2 C50 (dB) | .858 | .800 | .748 | .718 to .804 |
| CR4 EDT (s) | .220 | .321 | .224 | .208 to .245 |
| CR4 Ts (ms) | 16.79 | 22.94 | 9.96 | 9.77 to 10.09 |
| CR4 C50 (dB) | .995 | 1.405 | 1.079 | 1.043 to 1.124 |
| CR4 D50 | .0490 | .0667 | .0498 | .0476 to .0522 |

The analytical tail has smaller mean curve errors on all seeds for Ts in both
rooms and C50 in CR2. The ordering changes across seeds for CR4 EDT and D50.
These are comparisons with plotted room means. They give no paired Treble
errors or evidence about perceived binaural quality.

For CR1 and CR3 use `benchmarks/bras/rooms/room_protocol.py` with and without
`--engine '{"eyring_tail":true}'`. Repeat CR3 and CR4 with `--initial` for
the blind check. Save the initial runs separately. The following command
checks the matched references and writes the scores in
`benchmarks/validation/rendering/data/eyring_rooms.csv`. The time units are seconds for T30 and EDT
and milliseconds for Ts. C50 and C80 are in dB. D50 is a fraction.

```bash
python -m benchmarks.validation.rendering.eyring_check scores.csv standard/*.json --initial initial/*.json
```

## Ten-pair trace cost

Run `python -m benchmarks.performance.eyring_trace_check CR4 --cuda` and repeat for CR2 and CR3.
One warm-up precedes five timed runs in alternating order on a GB200. The
table gives median seconds for ten omnidirectional pairs at 300,000 rays per
pair with reflection-based scattering and fourth moments. It includes the
diffuse calculation. Image sources, the wave solver and synthesis are excluded.

| Room | Full trace (s) | Analytical tail (s) | Speedup |
|---|---:|---:|---:|
| CR2 | 2.815 | .107 | 26.3× |
| CR3 | 1.399 | .155 | 9.0× |
| CR4 | 2.674 | .343 | 7.8× |

The wave calculation still dominates many hybrid runs. These ratios apply
only to the stochastic stage and involve a change in the physical model.

</details>
