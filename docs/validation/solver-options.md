# Wave and rendering options

Use the Python `engine` dictionary to try one change at a time. These options
default to off. They leave the published BRAS configurations unchanged.

```python
import auralis

sim = auralis.Simulation(
    auralis.Room.shoebox((7, 5, 3)),
    [auralis.Source((1.5, 2, 1.6))],
    [auralis.Receiver((5, 2, 1.2))],
    mode="default",
    engine={"wave_ambi_order": 2},
)
print(sim.estimate())
result = sim.run()
print(result.meta["wave_failed"])
```

## Oblique walls and grazing incidence

`fdtd_wall_frame=True` turns the grid around the vertical axis to align the
dominant perpendicular wall families. It weights horizontal normals by projected
area. It also enables anisotropic conformal faces. Use a free grid with conformal
walls. A fixed domain or `fdtd_align=True` would impose another orientation.

In a box rotated through 0, 15, 30 and 45 degrees with 42.4 mm cells, the spread
of T20 at 250 Hz fell from 0.043 s to 0.003 s. The grazing check compares absorbed
energy on a ring to a spherical wave reference at about 73 to 82 degrees from
the normal. The wall is at 30 degrees to the grid before alignment.

| Cell size | Mean absolute relative error | Anisotropic faces | Aligned and anisotropic |
|---|---:|---:|---:|
| 42.4 mm | 51.5% | 23.2% | 2.0% |
| 21.2 mm | 26.0% | 13.3% | 2.9% |

The frequency ranges are 100 to 500 Hz and 100 to 1000 Hz respectively.
A single rotation cannot align all faces of an irregular room. The table below
uses the BRAS room manifests with omnidirectional sources, 710 Hz for CR1 and CR2
and 355 Hz for CR3 and CR4. Errors are mean absolute errors across individual
pairs and six octaves from 125 Hz to 4 kHz. Each cell gives baseline / wall frame.

| Room | EDT (%) | Centre time (%) | C50 (dB) |
|---|---:|---:|---:|
| CR1 | 29.62 / 33.81 | 30.42 / 36.21 | 2.15 / 2.36 |
| CR2 | 9.42 / 10.53 | 10.67 / 12.15 | 1.32 / 1.13 |
| CR3 | 12.70 / 13.45 | 13.60 / 13.56 | 1.39 / 1.48 |
| CR4 | 13.72 / 11.52 | 16.88 / 17.03 | 1.45 / 1.44 |

## Narrow openings

`fdtd_refine_openings=True` solves the flow through a gap on a finer local grid.
It crops around the cells carrying flux and checks the crop at the old resolution.
The time stepping grid stays unchanged. This improves the conductance estimate
for an opening between separate air regions. It cannot resolve wave modes inside
the gap. The fine solve can cost more than the original calculation.

With 100 mm cells and slots of 20, 40 and 60 mm, local refinement from 18 to 36
subdivisions gave conductances of 0.752, 1.382 and 1.735 in grid face units.
Each was within 0.001% of the full channel calculation at 36 subdivisions.
The original values were 0.405, 1.089 and 1.671.

`fdtd_refine_max_cells` limits the extra solve to 120 million cells by default.
When the crop does not fit, the solver warns and keeps the original links.
CR1 with a 4.1 degree door needed 174.5 million cells at 20 subdivisions.
Raising the limit to 480 million changed conductance from 15.36 to 15.57.
Across four pairs at 125 and 250 Hz the C50 mean absolute error rose from 2.852
to 2.865 dB. The decay was too short to judge T30 for two pairs.

## Directional low frequencies

`wave_ambi_order=1` adds six world axis probes per listener.
Order 2 adds eighteen. Pressure derivatives give the directional ACN/SN3D
channels. The crossover applies to those channels and the centre pressure W.
Higher orders keep the geometric response. The default value 0 only replaces W.
Use a hybrid run, binaural output and a saved Ambisonic order at least as high
as the requested wave order. The ear probes still follow the head.

Order 2 preserved all six reported omni metrics for all 34 pairs in CR1 to CR4.
One run per room took 51, 78, 80 and 103 seconds with order 2, compared with
44, 58, 64 and 81 seconds with W alone. The plane wave test checks direction and
head rotation. Omni agreement alone cannot establish directional accuracy.

## Measured heads and late reflections

Set `hrtf_path` to a measured head for binaural output.

- `hrtf_smooth=True` interpolates up to ten neighbours with separate delays
  and limits the power compensation for phase cancellation.
- `hrtf_late_power=True` distributes late energy between ears from the directional
  moments. It needs `late_anisotropy=True` and a tracer that returns moments.
- `hrtf_spectral_coherence=True` shapes the sum and difference signals with the
  measured frequency dependent coherence.

On 2390 withheld FABIAN directions, smoothing changed mean absolute interaural
time error from 15.11 to 14.54 microseconds and level error from 0.449 to 0.452 dB.
During a horizontal turn in 0.1 degree steps, the 99th percentile level jump
fell from 0.922 to 0.785 dB.

Each entry below gives the baseline, late power alone and spectral coherence alone.
Values are mean absolute errors against BRAS binaural recordings.

| Room | Full response ILD (dB) | Late IACC | Late coherence |
|---|---:|---:|---:|
| CR2 | 1.017 / 1.015 / 1.042 | .0433 / .0433 / .0380 | .0843 / .0843 / .0766 |
| CR3 | 1.399 / 1.388 / 1.398 | .0609 / .0609 / .0598 | .1099 / .1098 / .1086 |
| CR4 | 1.129 / 1.102 / 1.186 | .1523 / .1522 / .1507 | .1772 / .1772 / .1726 |

Spectral coherence improved late coherence in every room. In CR3 it also
increased direct sound time error from 4.82 to 10.20 microseconds. These are
signal comparisons. Listening preferences remain untested.

## Reproduce the checks

Run from the repository root with the native libraries built. The spatial check
needs the BRAS scene descriptions, FABIAN and a fresh output directory.

```bash
python tools/wave_options_check.py rotation
python tools/wave_options_check.py grazing
python tools/wave_options_check.py slots
python tools/wave_options_check.py coupling
python tools/wave_options_check.py coupling --refine --max-cells 480000000
python tools/room_protocol.py CR2 base.json
python tools/room_protocol.py CR2 wall.json --engine '{"fdtd_wall_frame":true}'
python tools/room_protocol.py CR2 ambi.json --engine '{"wave_ambi_order":2}'
python tools/head_check.py "$HEAD_NPZ"
python tools/spatial_check.py CR2 spatial-cr2
```

## Multiple listeners

A simulation reuses one native scene, the reflector planes and CUDA trace
buffers across listeners. Each web worker owns its own scene. The buffers grow
to the largest trace on that handle and are released with it. Counters are
cleared and materials, scattering and directivity inputs are uploaded for
each trace. The parameter calculations also reuse octave energies.

Run `PYTHONPATH=. python tools/batch_check.py` with the CUDA library and BRAS
CR2 manifest. On a GB200 node with one GPU, four OpenMP threads, six synthesis
threads and one OpenBLAS thread, the median of three warm runs after one cold
run for LS1 and five receivers was 18.29 s before sharing, 18.18 s with scene
and octave reuse, and 17.84 s with reusable trace buffers too. Setup alone fell
from 7.45 ms to 1.79 ms with scene reuse. The small total change is within the
observed run to run variation. All twelve results had the same SHA-256 digest
over the impulse responses, Ambisonics, energy and direction histograms and
pair parameters.

## Public room comparisons

The [CR2 seminar room](https://docs.treble.tech/validation/rooms/CR2) and
[CR4 auditorium](https://docs.treble.tech/validation/rooms/CR4) checks use
the published absorption tables and omnidirectional sources. CR2 uses the
published mid unit and microphone coordinates. The CR2 ceiling entry at
250 Hz is read as 10%. CR4 uses the BRAS positions and keeps the BRAS data for
linoleum and panels omitted from the table. The crossovers are 710 and 355 Hz.
The public plots do not provide the raw Treble responses or all solver settings.

For each third octave from 100 Hz to 4 kHz the script averages ten positions.
The first two columns compare each prediction to the BRAS mean digitized from
the same SVG. The third column measures how much the BRAS mean changes when
we analyse the original recordings ourselves. The final column uses our
analysis for both Auralis and the recordings and takes the absolute error
**before** averaging across positions. All columns show mean absolute errors.

| Room and quantity | Treble | Auralis | BRAS analysis difference | Auralis by position |
|---|---:|---:|---:|---:|
| CR2 EDT (s) | 0.141 | 0.166 | 0.011 | 0.268 |
| CR2 Ts (ms) | 13.01 | 8.65 | 5.61 | 18.17 |
| CR2 C50 (dB) | 0.858 | 0.780 | 0.354 | 2.043 |
| CR4 EDT (s) | 0.220 | 0.334 | 0.021 | 0.421 |
| CR4 Ts (ms) | 16.79 | 23.03 | 5.12 | 28.51 |
| CR4 C50 (dB) | 0.995 | 1.344 | 0.750 | 2.332 |
| CR4 D50 | 0.049 | 0.064 | 0.036 | 0.105 |

CR2 has a D80 axis and a D50 caption. We exclude that panel. The apparent CR2
advantage in Ts and C50 is smaller than the difference between the two analyses
of the measurement. Treble has smaller errors on all four CR4 mean curves.
These data do not establish an overall ranking.

The JSON also reports errors in spatial standard deviation and relative spectrum.
From 40 to 200 Hz at 1 Hz intervals, each spectrum is centred on its own mean
in dB to remove gain. For CR2, the mean absolute errors against BRAS are
6.71 dB at LS1 to MP4 and 6.36 dB at LS2 to MP5.

Save the light theme ISO parameter SVG from each linked page as `cr2.svg`
and `cr4.svg`. Use the original Dodecahedron SOFA files and install h5py.
The scripts leave the inputs and the archived reports untouched.

```bash
python tools/room_curves.py CR2 cr2.svg comparison2.json "$CR2_SOFA"
python tools/room_curves.py CR4 cr4.svg comparison4.json "$CR4_SOFA"
python tools/room_protocol.py CR4 initial.json --initial --engine '{"infer_materials":true}'
```

With the initial CR4 materials a resonant wall fit triggered the instability
watchdog. Its explicit drive at Nyquist was 54.3, above the single face
limit of 4. The solver now rejects that candidate with a warning and keeps
a stable alternative. Both sources completed the wave band in the repeat run.
The watchdog remains active.

### Independent echo times

The [dEchorate dataset](https://github.com/Chutlhu/dEchorate) supplies raw
beacon coordinates and manual echo annotations for another room. Run
`python tools/echo_check.py "$POSITIONS_CSV" "$ANNOTATIONS_CSV"` with the
Marvel positions file and the 20h19 GUI annotation CSV in the manual annotation
folder. This check orders arrivals within each response. It tests timing without
using the echoes to calibrate the positions. It cannot verify the wall labels,
decay or binaural cues.

| Arrival | Count | Mean absolute error (ms) | 90th percentile (ms) |
|---|---:|---:|---:|
| Direct | 120 | 0.084 | 0.153 |
| First reflections | 720 | 0.183 | 0.366 |

For the BRAS Survey runs, `all_first_order=True` also considers reflectors
outside the plane limit on the first bounce. Run `python tools/first_order_check.py CR4`.
CR2 kept 56 paths and 1.516 dB C50 error. CR3 went from 51 to 58 paths
and from 1.627 to 1.618 dB. CR4 went from 44 to 64 paths and from 1.606
to 1.528 dB. These are absolute errors across positions and six octaves.
