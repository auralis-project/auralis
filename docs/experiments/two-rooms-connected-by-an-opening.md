# Two rooms connected by an opening

Use `coupled_tail` to model the exchange of late sound between two closed rooms through
an opening. It replaces the random tail after mixing. Leave `eyring_tail` off.

<details class="report">
<summary>Settings, tests and results</summary>

Set `coupled_tail` in the simulation's engine options or in `BakeConfig`.
This experimental option replaces the stochastic tail after mixing in
two closed, opaque volumes. The default is `None`. Choose only one of
`coupled_tail` and `eyring_tail`.

```python
engine = {
    "coupled_tail": {
        "normal": [1., 0., 0.],
        "offset_m": 0.285238,
        "opening_m2": 1.50009,
        "trace_directions": False,
    }
}
```

The example describes the wider CR1 opening. The plane has unit normal
$n$ and equation $n\cdot x=d$, where $d$ is `offset_m`. Put the plane
inside the passage. Keep sources and receivers off the plane. Supply
the clear opening area in square metres from geometry. The model assumes
that the plane separates exactly two well mixed rooms and that all exchange
passes through this opening. It cannot infer an opening from a wall material.

The engine clips each wall triangle at this plane and assigns its area and
absorption to the corresponding volumes. It integrates signed distance over
the projected faces to get the volume on each side. The cap in the plane
contributes zero. The plane only affects this calculation. Rays and the wave
solver still use the original mesh.

## Exposed wall area

A door leaf can be entirely on one side of the plane while one face
opens into the opposite room. For the diffuse calculation only, set
`surface_shares` inside `coupled_tail` to a list of triples. Each triple
gives a zero-based triangle index, the fraction exposed to the negative
side ($n\cdot x < d$) and the fraction exposed to the positive side.
For example, `[[12, 1, 0], [13, 0, 0.25]]` assigns triangle 12 to the
negative side and one quarter of triangle 13 to the positive side.
The other three quarters are hidden. Use this only for known overlaps
or surfaces where the geometry identifies the receiving room.

Each index may appear once. Fractions must be non-negative and their
sum cannot exceed one. Omitted faces keep the original plane split.
The volumes, opening, ray paths, wave mesh and materials stay fixed.
The default has no overrides. See the [door panel comparison](../validation/coupled-curves.md)
for the effect on CR1.

## Energy exchange

With energy densities $u_1,u_2$ and clear area $A$, the net flow from room
one to room two is $cA(u_1-u_2)/4$. In each octave the engine adds this
exchange to the two local Eyring losses and the air loss. It integrates
both exponential modes over each time bin. This allows energy transferred
into a reverberant chamber to return to a more absorptive room. With zero
opening the model gives independent rooms. Without wall and air losses,
the total energy $V_1 u_1+V_2 u_2$ stays constant.

The default for this option stops tracing after the perceptual mixing
window and uses isotropic directions in the tail. Set `trace_directions`
to `True` to trace the whole response and scale the directional moments
to the coupled energy in each bin. With `hrtf_octave_moments` the scaling
is separate for each octave. Otherwise it uses the broadband energy.
If a bin has modelled energy but no traced arrivals, the engine warns and
uses isotropic moments for that bin.

## CR1 measurements

Run the following command for doors 1 and 3, for `fitted` and `initial`,
and for seeds 1234, 1235 and 1236. The output directory holds one JSON
file per variant and one score table per command. The joined results are
in `benchmarks/treble/data/coupled_rooms.csv`. The reference runs used CUDA synthesis
and calibration on a GB200, with four pair workers.

```bash
python -m benchmarks.bras.rooms.coupled_check results --door 3 --materials fitted --seed 1234 --workers 4
```

The opening is approximated by a rectangle between the free edge of the
door and the jamb. The mesh gives 0.0889 m² at 4.1° and 1.5001 m² at
30.4°. This neglects the depth of the passage and diffraction. The plane
lies halfway through the wall. The two volumes are about 103 and 123 m³.
The wave solver uses the same 710 Hz crossover for all three variants.
The scores cover the three octaves centred on 1, 2 and 4 kHz above that
crossover, two source positions, two receivers and three seeds. Values
are mean absolute errors. LS1 is in the chamber. LS2 and both receivers
are in the laboratory.

Each cell lists full tracing, one diffuse volume and two coupled volumes
in that order. The 125 and 250 Hz decay warnings for the chamber are
outside these scores.

| Opening and materials | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| 4.1° fitted | .685 / 1.165 / .304 | .488 / 1.436 / .128 | 25 / 73 / 22 | 1.88 / 5.67 / 2.20 |
| 30.4° fitted | .252 / 1.282 / .252 | .376 / 1.050 / .105 | 31 / 44 / 7 | 1.95 / 2.43 / .85 |
| 4.1° initial | .788 / 1.323 / .959 | .920 / 1.468 / 1.059 | 77 / 79 / 93 | 3.12 / 4.29 / 4.89 |
| 30.4° initial | 1.330 / 1.752 / 1.493 | .664 / 1.043 / .767 | 40 / 52 / 54 | 1.32 / 1.14 / 2.80 |

BRAS fitted the two rooms separately using Eyring decay. With these
coefficients, the two-volume option reduces EDT error for both openings.
The similar mean T30 errors at 30.4° hide opposite changes. From full
tracing to coupled volumes, LS1 improves from .440 to .121 s while LS2
worsens from .063 to .383 s. At 4.1°, LS1 C50 error increases from 1.86
to 3.84 dB. The initial estimates favour full tracing over two volumes on
all four group means at both angles. Keep full tracing for blind predictions.

## Cost of the coupled tail

Run `python -m benchmarks.performance.eyring_trace_check CR1 --cuda --repeats 4` for the
wider opening. This uses four omnidirectional pairs with 300,000 rays
each and fourth moments. After a warm-up, the order rotates across four
timed runs. Median times on a GB200 were 1.042 s for full tracing,
0.056 s for one volume, 0.057 s for two volumes and 1.051 s for two
volumes with traced directions. Replacing the late paths by two diffuse
volumes speeds up the stochastic stage by about 18 times. Retaining
traced directions costs about as much as the full trace. These timings
exclude the wave solver, image sources and audio synthesis.

## Neutral-head binaural test

Run both commands with the BRAS scene descriptions and the measured FABIAN
head available locally. Only the aggregate errors go into
`benchmarks/treble/data/coupled_ears.csv`.

```bash
python -m benchmarks.bras.rooms.coupled_ears ears.csv
python -m benchmarks.bras.rooms.coupled_ears directional.csv --directional
```

The BRIR measurements use the wider opening and a Genelec 8020c at two
positions. The neutral head faces each source separately. Both loudspeakers
are aimed horizontally towards the head. The BRIR and RIR meshes have
different origins. Matching wall vertices gives the translation from
BRIR coordinates to the RIR mesh of (−0.000262, −0.012, +0.050) m.
The check uses the BRAS octave directivity with a flat on-axis response,
the measured FABIAN filters and the BRAS band-pass. It reuses the same
wave response across variants for each source. Each signal uses its own
onset. The test makes no adjustment to match a measured decay or level.

The table reports mean absolute error over both sources and three seeds.
Early and late interaural cross-correlation (IACC) use the first 80 ms
and the remainder, averaged over 1, 2 and 4 kHz. Interaural level
difference (ILD) and late coherence use third octaves from 800 Hz through
5 kHz. Each cell gives the standard renderer followed by the covariance
renderer with perceptual mixing, entropy and octave moments.

| Tail | Early IACC | Late IACC | Full ILD (dB) | Late coherence |
|---|---:|---:|---:|---:|
| Full trace | .1464 / .1426 | .0514 / .0458 | .774 / .799 | .0955 / .1005 |
| One volume | .1041 / .1063 | .0559 / .0543 | .772 / .816 | .0968 / .0969 |
| Two volumes | .1573 / .1588 | .0633 / .0518 | .794 / .815 | .0966 / .0907 |
| Two volumes with traced directions | .1590 / .1599 | .0518 / .0457 | .791 / .812 | .0989 / .1018 |

For LS1, retaining the traced directions reduces late IACC error with
the standard renderer from .0596 to .0353. For LS2 it increases from
.0670 to .0684. The overall late IACC error with covariance is close to
the full trace. Early IACC and ILD still favour the full trace over the
coupled variants. Two neutral-head responses cannot establish a listening
preference or predict behaviour during head rotation.

</details>
