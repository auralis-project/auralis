# Wave and rendering options

These settings are off by default. Change one at a time and
compare with the same scene and source positions.

<details class="report">
<summary>Try an option in Python</summary>

```python
import auralis

sim = auralis.Simulation(
    auralis.Room.shoebox((7, 5, 3), materials={
        "floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}),
    [auralis.Source((1.5, 2, 1.6))],
    [auralis.Receiver((5, 2, 1.2))],
    mode="default",
    engine={"wave_ambi_order": 2},
)
print(sim.estimate())
result = sim.run()
print(result.meta["wave_failed"])
```

</details>

<details class="report">
<summary>Discrete wall fit</summary>

## Discrete wall fit

Set `engine={"fdtd_signed_wall_fit": True}` to fit the absorption
tables at the time step used by the wave solver. It defaults to off.
The two filter branches may have either sign as long as their combined
admittance with the constant term passes the grid passivity check.
The solver prints a warning and keeps the standard fit if it cannot
find an admissible candidate or the absorption error increases.
Physical material models and prescribed admittances keep their own filters.

With smoothed directional apertures, mean EDT error falls from .205 to
.148 s in CR2 and rises from .212 to .216 s in CR4. See the discrete
wall comparison below for the other settings and controls.

</details>

<details class="report">
<summary>Smoothed directional apertures</summary>

## Smoothed directional apertures

Set `engine={"fdtd_smooth_apertures": True}` to distribute the recovered
air volume over neighbouring cells in eight sweeps while keeping separate
apertures along each axis. This requires conformal walls. It enables the
directional correction internally and uses a second-order wall stencil
unless you set `fdtd_wall_order4` explicitly. The option defaults to off.

With third-order image sources and the default tail, smoothing directional
apertures reduces mean low-band EDT error from .289 to .225 s in CR4
and from .311 to .294 s in CR2. The standard isotropic grid still gives
less error in CR2 (.237 s). See the two-by-two comparison below for the
spectral trade-off and the effect of the late tail.

Allow extra host and device memory for the additional grid links.
On an Arm host with concurrent GB200 runs, the median time to compute
the conformal corrections was 3.65 s in CR2 and 49.75 s in CR4.
Reusing them for a second source took less than .1 s and .2 s,
respectively. These are medians over six runs per room with five
receivers per source. They exclude wave propagation.

</details>

<details class="report">
<summary>Oblique walls and grazing incidence</summary>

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

</details>

<details class="report">
<summary>Narrow openings</summary>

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

</details>

<details class="report">
<summary>Directional low frequencies</summary>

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

</details>

<details class="report">
<summary>Measured heads and late reflections</summary>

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

</details>

<details class="report">
<summary>Reproduce the checks</summary>

## Reproduce the checks

Run from the repository root with the native libraries built. The spatial check
needs the BRAS scene descriptions, FABIAN and a fresh output directory.

```bash
python -m benchmarks.validation.solvers.wave_options_check rotation
python -m benchmarks.validation.solvers.wave_options_check grazing
python -m benchmarks.validation.solvers.wave_options_check slots
python -m benchmarks.validation.solvers.wave_options_check coupling
python -m benchmarks.validation.solvers.wave_options_check coupling --refine --max-cells 480000000
python -m benchmarks.bras.rooms.room_protocol CR2 base.json
python -m benchmarks.bras.rooms.room_protocol CR2 wall.json --engine '{"fdtd_wall_frame":true}'
python -m benchmarks.bras.rooms.room_protocol CR2 ambi.json --engine '{"wave_ambi_order":2}'
python -m benchmarks.validation.rendering.head_check "$HEAD_NPZ"
python -m benchmarks.validation.rendering.spatial_check CR2 spatial-cr2
```

</details>

<details class="report">
<summary>Multiple listeners</summary>

## Multiple listeners

A simulation reuses one native scene, the reflector planes and CUDA trace
buffers across listeners. Each worker owns its own scene. The buffers grow
to the largest trace on that handle and are released with it. Counters are
cleared and materials, scattering and directivity inputs are uploaded for
each trace. The parameter calculations also reuse octave energies.

Run `PYTHONPATH=. python -m benchmarks.performance.batch_check` with the CUDA library and BRAS
CR2 manifest. On a GB200 node with one GPU, four OpenMP threads, six synthesis
threads and one OpenBLAS thread, the median of three warm runs after one cold
run for LS1 and five receivers was 18.29 s before sharing, 18.18 s with scene
and octave reuse, and 17.84 s with reusable trace buffers too. Setup alone fell
from 7.45 ms to 1.79 ms with scene reuse. The small total change is within the
observed run to run variation. All twelve results had the same SHA-256 digest
over the impulse responses, Ambisonics, energy and direction histograms and
pair parameters.

</details>

<details class="report">
<summary>Public room comparisons</summary>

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
python -m benchmarks.bras.rooms.room_curves CR2 cr2.svg comparison2.json "$CR2_SOFA"
python -m benchmarks.bras.rooms.room_curves CR4 cr4.svg comparison4.json "$CR4_SOFA"
python -m benchmarks.bras.rooms.room_protocol CR4 initial.json --initial --engine '{"infer_materials":true}'
```

With the initial CR4 materials a resonant wall fit triggered the instability
watchdog. Its explicit drive at Nyquist was 54.3, above the single face
limit of 4. The solver now rejects that candidate with a warning and keeps
a stable alternative. Both sources completed the wave band in the repeat run.
The watchdog remains active.

### CR2 transfer functions at individual positions

[Figure 2 of the seminar room study](https://docs.treble.tech/validation/rooms/CR2)
shows two simulated and measured frequency responses. We compare relative
levels on a linear 1 Hz grid from 40 to 200 Hz, including both endpoints.
The reader uses the tick labels to recover log frequency and linear dB.
It interpolates the original SVG segments in these coordinates. For the
simulated and measured impulse responses we zero pad to a whole number of
seconds and sample the FFT at integer Hz. Each spectrum loses its own
mean gain. No frequency shifts or smoothing are applied. The comparison
does not measure absolute level or phase.

The first plot identifies LS1 to MP4.
The second plot says LS1 to MP5, while the article
says LS2 to MP5. We checked the two plotted **measurements** against
all ten original recordings. The nearest matches are LS1 to MP4 and
LS2 to MP5 with correlations .9994 and .9998. Their absolute errors
are .090 and .070 dB. The next closest recordings differ by 5.22 and
5.83 dB. We use the article's pair names below. This check cannot
identify the source used for Treble's second **simulation**. The CSV
also gives the alternative comparison using the plot title.

The table reports mean absolute errors in dB against the plotted
measurements and Pearson correlations. Auralis uses the
published mid-unit positions, omnidirectional sources and a 710 Hz
crossover specified in the article. The exact numerical settings and
compute cost of the published simulation are unknown. Auralis uses
the absorption table above and keeps the remaining BRAS inputs.
The last column compares all ten Auralis responses against the SOFA
recordings. Only the two plots provide Treble spectra.

| Solver | MP4 dB | MP4 correlation | MP5 dB | MP5 correlation | Ten pairs dB |
| --- | ---: | ---: | ---: | ---: | ---: |
| Treble | 4.830 | .489 | 4.951 | .525 | |
| FDTD 9 | 6.704 | .107 | 6.359 | .319 | 5.877 |
| FDTD 13.5 | 5.809 | .259 | 6.035 | .335 | 5.662 |
| FDTD 18 | 4.890 | .443 | 5.405 | .424 | 5.219 |
| Aligned FDTD 9 | 4.890 | .496 | 4.784 | .599 | 4.715 |
| Aligned FDTD 18 | 4.615 | .534 | 4.606 | .602 | 4.637 |

The FDTD numbers are points per wavelength at 1.5 times the crossover.
For the aligned runs, `fdtd_wall_frame` rotates the grid by 0.086°,
uses anisotropic cut cells and enables the fourth-order wall closure.
At nine points per wavelength the ten-pair error is 5.866 dB with the
fourth-order closure alone, 4.755 dB with anisotropic cells alone and
4.741 dB with both before rotation. Most of the gain comes from the
anisotropic correction. Each of the ten positions improves over standard
FDTD with the aligned fine grid. The eight positions outside the two plots
improve from 5.712 to 4.644 dB on average. At 18 points per wavelength
the subgrid size limit reduces the geometry subdivision factor to two.

### A separate modal comparison

The continuous P1 runs use a 250 Hz crossover, 1400 modes, blended mass,
closer outer layers, split walls and plane-matched projected wall losses.
The wall admittance comes from the 125 Hz absorption. The boundary cuts
are approximate. The finer mesh maps 201.47 of 201.56 m², including
3.21 m² assigned to nearest faces without a matching plane.
The control uses FDTD at 250 Hz with 25.56 points per wavelength to
keep the same physical cell width as standard FDTD at 710 Hz.

| Solver | MP4 dB | MP5 dB | Ten pairs dB |
| --- | ---: | ---: | ---: |
| FDTD control | 6.309 | 5.071 | 5.775 |
| Continuous P1, .275 m | 4.561 | 4.468 | 4.761 |
| Continuous P1, .220 m | 4.372 | 4.686 | 4.548 |

Both modal grids reduce the ten-pair error relative to the control.
These runs change the wave solver, wall model and transition relative
to the public comparison. They cannot isolate the effect of the
discretization alone.

### Frequency sampling check

Repeating the simulations on a 0.25 Hz evaluation grid gives the
following mean absolute errors in dB against the same plotted spectra.
Zero padding allows denser sampling. It does not add independent data or
recover features that the SVG omitted.

| Solver and positions | LS1 to MP4 | LS2 to MP5 |
| --- | ---: | ---: |
| Treble | 4.905 | 4.939 |
| Standard FDTD, article | 6.724 | 6.232 |
| Aligned FDTD 18, article | 4.515 | 4.617 |
| Aligned FDTD 18, SOFA | 4.529 | 4.896 |
| Continuous P1, .220 m, article | 4.271 | 4.720 |

Aligned FDTD at 18 with the article positions gives smaller absolute
and RMS errors and higher correlations than the plotted Treble response
on both grids for both pairs. The advantage for MP5 narrows with SOFA
coordinates. Using LS1 for MP5 as stated in the plot title would instead
give 6.639 dB for aligned FDTD at 18 on the 1 Hz grid. These comparisons
are limited to relative levels in one room and two published curves.

### Reproduce the transfer checks

Save the two light-theme transfer SVG files as `mp4.svg` and `mp5.svg`.
Set `OUT` and `FINE` to separate empty folders outside the repository.
The intermediate files contain measurement spectra. These runs used one
GB200 per simulation with CUDA calibration and synthesis as above.

```bash
python -m benchmarks.bras.rooms.transfer_run "$CR2_SOFA" "$OUT/base.npz"
python -m benchmarks.bras.rooms.transfer_run "$CR2_SOFA" "$OUT/aligned.npz" --ppw 18 --aligned
python -m benchmarks.bras.rooms.transfer_run "$CR2_SOFA" "$OUT/modal.npz" --step .22
python -m benchmarks.bras.rooms.transfer_check mp4.svg mp5.svg scores.csv "$OUT"/*.npz
python -m benchmarks.bras.rooms.transfer_run "$CR2_SOFA" "$FINE/aligned.npz" --ppw 18 --aligned --quarter
python -m benchmarks.bras.rooms.transfer_check mp4.svg mp5.svg fine.csv "$FINE"/*.npz --quarter
```

For the full set in `benchmarks/treble/data/transfer_cr2.csv` run FDTD at 9 and 18
points per wavelength and P1 at .275 and .22 m for each of the three
layouts. The default `table` uses published positions. `--layout sofa`
uses SOFA positions and `--layout woofer` also lowers the wave source to
the published woofer height of .462 m. Repeat both FDTD runs with
`--aligned` for table and woofer and run `--control` for those two layouts.
For table alone run FDTD at 13.5 and repeat the standard grid with
`--wall aniso`, `--wall fourth` and `--wall both` separately. Use distinct
output names. The quarter-Hz file `benchmarks/treble/data/transfer_quarter.csv`
uses the three simulations in the example with `--quarter` plus aligned
FDTD at 18 with SOFA positions.

Each score row gives mean absolute error, root mean square error and
correlation. The `identity` rows compare the ten original measurements
against each plotted measurement. For predictions, `plot` uses the
plotted BRAS curve and `sofa` uses the original recording. The `title`
rows show the effect of using the second plot's title literally.

### Wall treatments across three rooms

At nine points per wavelength, how much of the change comes from the
apertures, the wall closure and the grid orientation? Each entry is
the mean absolute error in dB over ten source and microphone pairs.
Each pair has equal weight. We remove the mean level from each spectrum
and compare at integer Hz from 40 to 200 against the original BRAS
recordings. The crossover is 710 Hz in CR2 and 355 Hz in CR3 and CR4.

| Room and absorption | Default | Anisotropic | Order 4 | Both | Both aligned | Anisotropic wins |
|---|---:|---:|---:|---:|---:|---:|
| CR2 table | 5.877 | 4.755 | 5.866 | 4.741 | 4.715 | 10/10 |
| CR3 manifest | 5.724 | 5.577 | 5.720 | 5.563 | 5.584 | 5/10 |
| CR3 initial | 5.911 | 5.702 | 5.881 | 5.746 | 5.766 | 6/10 |
| CR4 table | 5.492 | 5.259 | 5.474 | 5.332 | 5.333 | 8/10 |
| CR4 initial | 5.537 | 5.360 | 5.514 | 5.369 | 5.369 | 7/10 |

Wins count pairs with lower error for anisotropic apertures alone
than for the default. This comparison explicitly sets
`fdtd_wall_order4=False` since enabling anisotropy alone in the API
normally enables fourth order too. Alignment adds a rotation to both
corrections. In CR3 the rotation increases mean error for both material
sets. With manifest materials the median change from anisotropy alone
is +0.009 dB despite the lower mean. The large improvement in CR2
does not extend uniformly to the other rooms.

Table rows use the published absorption tables above. CR3 uses its
BRAS fitted manifest. The initial rows replace the materials with
BRAS initial estimates and disable material inference. These rows reuse
the same recordings. They check sensitivity to inputs and add no new
positions. No parameters were fitted in this comparison. These results
concern spectral shape only. They cannot establish a gain in decay
accuracy, binaural quality or performance against another simulator.

In CR4 the default limit of 450 million subcells reduces the volume
sampling factor from three to two. Raising the limit to 1500 million
keeps factor three on the same wave grid. With the table, default and
anisotropic errors become 5.506 and 5.252 dB. With initial materials
they become 5.487 and 5.334 dB. The win counts stay at eight and seven.

To reproduce, use the dodecahedron RIR SOFA file for each room.
Keep intermediate files outside the repository. Use empty directories
`WALLS` and `SUBGRID`. Leave FDTD environment overrides unset.

```bash
export AURALIS_SUBGRID_MAX=450
wall_runs() {
    room=$1
    sofa=$2
    prefix=$3
    shift 3
    for option in default aniso fourth both aligned
    do
        case "$option" in
            default) flags="" ;;
            aligned) flags="--aligned" ;;
            *) flags="--wall $option" ;;
        esac
        python -m benchmarks.bras.rooms.transfer_run "$sofa" "$WALLS/${prefix}_$option.npz" \
            --room "$room" "$@" $flags || return 1
    done
}
wall_runs CR2 "$CR2_SOFA" cr2
wall_runs CR3 "$CR3_SOFA" cr3
wall_runs CR3 "$CR3_SOFA" cr3_initial --initial
wall_runs CR4 "$CR4_SOFA" cr4
wall_runs CR4 "$CR4_SOFA" cr4_initial --initial
python -m benchmarks.bras.rooms.wall_transfer wall_transfer.csv "$WALLS"/*.npz

export AURALIS_SUBGRID_MAX=1500
for material in table initial
do
    flags=""
    if [ "$material" = initial ]; then flags="--initial"; fi
    python -m benchmarks.bras.rooms.transfer_run "$CR4_SOFA" "$SUBGRID/$material.npz" --room CR4 $flags
    python -m benchmarks.bras.rooms.transfer_run "$CR4_SOFA" "$SUBGRID/${material}_aniso.npz" \
        --room CR4 --wall aniso $flags
done
python -m benchmarks.bras.rooms.wall_transfer --fine wall_subgrid.csv "$SUBGRID"/*.npz
unset AURALIS_SUBGRID_MAX
```

See `benchmarks/treble/data/wall_transfer.csv` and `benchmarks/treble/data/wall_subgrid.csv`
for errors and correlations by pair. The interaction printed by the tool
is the change from adding fourth order with anisotropic apertures minus
the change from adding it with isotropic apertures.

### Independent echo times

The [dEchorate dataset](https://github.com/Chutlhu/dEchorate) supplies raw
beacon coordinates and manual echo annotations for another room. Run
`python -m benchmarks.bras.rooms.echo_check "$POSITIONS_CSV" "$ANNOTATIONS_CSV"` with the
Marvel positions file and the 20h19 GUI annotation CSV in the manual annotation
folder. This check orders arrivals within each response. It tests timing without
using the echoes to calibrate the positions. It cannot verify the wall labels,
decay or binaural cues.

| Arrival | Count | Mean absolute error (ms) | 90th percentile (ms) |
|---|---:|---:|---:|
| Direct | 120 | 0.084 | 0.153 |
| First reflections | 720 | 0.183 | 0.366 |

For the BRAS Survey runs, `all_first_order=True` also considers reflectors
outside the plane limit on the first bounce. Run `python -m benchmarks.validation.solvers.first_order_check CR4`.
CR2 kept 56 paths and 1.516 dB C50 error. CR3 went from 51 to 58 paths
and from 1.627 to 1.618 dB. CR4 went from 44 to 64 paths and from 1.606
to 1.528 dB. These are absolute errors across positions and six octaves.

### Spatial spread and limits of a comparison from curves

The [CR2](https://docs.treble.tech/validation/rooms/CR2) and
[CR4](https://docs.treble.tech/validation/rooms/CR4) figures also show
standard deviations across ten source and microphone pairs. The reader
checks the 17 frequencies against the octave ticks and verifies that the
two dashed paths are symmetric about each solid mean. The CR2 panel with
the ambiguous D80 label stays excluded. No material parameters come from
the plotted curves.

The following table compares spatial standard deviations. Each entry is
the mean absolute difference from the plotted BRAS deviation across
17 third octaves. Smaller is better. The table treats plotted deviations
as population values. Auralis results average three seeds. The analytical
tail is the optional Eyring model described in [Experimental wave and rendering options](experimental-engine.md).

| Room and quantity | Treble | Auralis default | Auralis Eyring |
| --- | ---: | ---: | ---: |
| CR2 EDT (s) | .0520 | .0645 | .0627 |
| CR2 Ts (ms) | 3.742 | 3.075 | 3.096 |
| CR2 C50 (dB) | .515 | .457 | .460 |
| CR4 EDT (s) | .0662 | .0827 | .0716 |
| CR4 Ts (ms) | 5.740 | 6.714 | 6.566 |
| CR4 C50 (dB) | .672 | .650 | .652 |
| CR4 D50 | .0302 | .0270 | .0271 |

In CR4 the analytical tail reduces mean curve error for Ts from 22.94
to 9.96 ms, below Treble's 16.79 ms. Treble has a smaller error in
spatial spread. The ordering for spread depends on the reference.
Reanalysing the SOFA measurements gives 5.48 ms for Treble and 4.94 ms
for the analytical tail. The latter comparison still uses the published
Treble simulation values.

In CR2 the published LS2 x coordinate is .19 m and the SOFA emitter is
at .119 m. MP1 y is 1.46 m in the publication and 1.426 m in SOFA.
Switching all seven points to SOFA coordinates changes the analytical
tail's Ts mean curve error from 8.08 to 7.86 ms and spread error from
3.10 to 3.22 ms. The Ts mean curve advantage over Treble holds for
all three seeds in both layouts and with either measurement analysis.
The SOFA layout is a sensitivity check. Treble's curve stays fixed.

### What can be inferred about individual positions

For each frequency let `b` be the error in the mean, and `s` and `t`
the simulated and measured population standard deviations. The mean
squared error across pairs equals `b² + s² + t² - 2 r s t`, where
`r` is the correlation across positions. With an unknown correlation,
the bounds are `b² + (s - t)²` and `b² + (s + t)²`. Average each
over bands and take its square root to bound the pooled RMSE. These
are mathematical limits. They do not quantify statistical uncertainty.

The table uses our reanalysis of SOFA for both comparisons. It gives
the possible RMSE range for the published Treble simulation and the
range of actual paired Auralis RMSE over the three Eyring runs.

| Room and quantity | Treble bounds | Auralis paired |
| --- | ---: | ---: |
| CR2 EDT (s) | .189 to .428 | .357 to .359 |
| CR2 Ts (ms) | 22.09 to 35.96 | 23.49 to 23.87 |
| CR2 C50 (dB) | 1.085 to 3.918 | 2.824 to 2.908 |
| CR4 EDT (s) | .302 to .605 | .475 to .489 |
| CR4 Ts (ms) | 25.98 to 48.79 | 26.21 to 27.02 |
| CR4 C50 (dB) | 2.011 to 4.711 | 2.876 to 2.985 |
| CR4 D50 | .0976 to .2280 | .1259 to .1319 |

All the Auralis errors lie inside the respective bounds. This also holds
if both sets of plotted deviations are sample estimates, converted by
multiplying by the square root of 9/10. Ranking by individual position
requires paired Treble values and a common analysis of the responses.

### Reproduce the spatial comparison

Use the SVG and SOFA files above. Run this loop for CR2, then change
the room, SVG and SOFA paths for CR4. Repeat CR2 with `--sofa-positions`
on both simulation commands in a separate folder. Use a fresh folder
per layout. Each JSON holds all ten pairs for each third octave.
Keep these files outside the repository.

```bash
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
for seed in 1234 2234 3234
do
    python -m benchmarks.bras.rooms.room_curves CR2 cr2.svg "$OUT/base-$seed.json" "$CR2_SOFA" \
        --workers 5 --seed "$seed"
    python -m benchmarks.bras.rooms.room_curves CR2 cr2.svg "$OUT/tail-$seed.json" "$CR2_SOFA" \
        --workers 5 --seed "$seed" --eyring-tail
done
python -m benchmarks.bras.rooms.room_spread CR2 cr2.svg "$OUT/results.csv" "$OUT"/*.json
```

The runs used GB200 GPUs with CuPy. CR4 reached the subgrid limit and
used subdivision factor two for both variants. `benchmarks/treble/data/room_spread.csv`
combines the CR2, CR4 and CR2 SOFA layout outputs in that order. The
`table` layout follows the public comparison above. The `reference`
column selects the measurement analysis independently of the layout.
The `ddof` column gives the assumed divisor correction of the published
deviations. The `low` and `high` rows split band centres at the crossover.
Only Auralis against SOFA has an observed paired RMSE. Empty fields
denote unavailable values.

### How much do small reflectors change the room curves?

The 48 largest planar patches cover 99.14% of the triangle area in CR2
and 56.63% in CR4. Grouping by plane and material gives 100 patches in
CR2 and 1,450 in CR4. The following comparison raises the plane limit
to the triangle count for both reflection orders. It keeps the original
grid spacing, ray count, receiver radius and published material table.
Each room has ten source and receiver pairs, two late field models and
three paired seeds. Both plane budgets use the same CUDA backends.
All twelve CR4 runs reached the same subgrid limit and used factor two.

Each entry is the mean absolute error against the published BRAS mean
curve over 17 third octaves. Auralis columns average the three seeds.

| Quantity | Treble | Default 48 | Default all | Eyring 48 | Eyring all |
| --- | ---: | ---: | ---: | ---: | ---: |
| CR2 EDT (s) | .1414 | .1721 | .1723 | .1751 | .1753 |
| CR2 Ts (ms) | 13.01 | 8.62 | 8.49 | 8.08 | 8.04 |
| CR2 C50 (dB) | .858 | .800 | .793 | .748 | .744 |
| CR4 EDT (s) | .2200 | .3211 | .2858 | .2237 | .2611 |
| CR4 Ts (ms) | 16.79 | 22.94 | 19.38 | 9.96 | 10.33 |
| CR4 C50 (dB) | .995 | 1.405 | 1.255 | 1.079 | 1.040 |
| CR4 D50 | .0490 | .0667 | .0591 | .0498 | .0476 |

Two of ten CR2 pairs change, compared with all ten in CR4. In CR4
the default tail gains accuracy on all four mean curves for each seed
when all patches are used. With Eyring, EDT gets worse for every seed.
The Eyring runs with all patches beat Treble on Ts in both rooms and
C50 in CR2 for all three seeds. The smaller D50 error in CR4 holds for
two seeds. The third gives .0501.

The mean curves can hide local errors. For CR4 with Eyring, including
all patches increases the paired D50 RMSE against the SOFA responses
from .1295 to .1338 and C50 from 2.94 to 3.00 dB. Both increases occur
for every seed. This comparison gives no reason to raise the default
limit for every room. Treble's per-position errors remain unknown.

To reproduce the comparison, use the spatial comparison loop above
with the published coordinates. In the same output folder, repeat both
simulation commands with `--all-planes` and a distinct output prefix
such as `all-base-` and `all-tail-`. Then run

```bash
python -m benchmarks.bras.rooms.room_spread CR2 cr2.svg "$OUT/planes.csv" "$OUT"/*.json --compare-planes
```

Repeat for CR4 in a separate folder. The combined results in
`benchmarks/treble/data/full_plane_spread.csv` use `base` and `all` in the
`planes` column. Treble has a single published curve per metric.

### Does a third reflection improve the room curves?

Keep all planes at both orders. At order three the image search takes
over specular paths with three reflections from the stochastic tracer.
The runs use the same material table, grid, positions, ray count and
three paired seeds as above. CR4 again used subdivision factor two.
Each number is a mean absolute error over the 17 third octaves against
the published BRAS mean. The two Auralis columns show order two followed
by order three, averaged over seeds. Treble has one published curve.

| Quantity | Treble | Default tail | Eyring tail |
|---|---:|---:|---:|
| CR2 EDT (s) | .1414 | .1723 / .1719 | .1753 / .1751 |
| CR2 Ts (ms) | 13.01 | 8.49 / 8.44 | 8.04 / 8.07 |
| CR2 C50 (dB) | .858 | .793 / .798 | .744 / .755 |
| CR4 EDT (s) | .2200 | .2858 / .2790 | .2611 / .2673 |
| CR4 Ts (ms) | 16.79 | 19.38 / 18.79 | 10.33 / 10.57 |
| CR4 C50 (dB) | .995 | 1.255 / 1.213 | 1.040 / 1.003 |
| CR4 D50 | .0490 | .0591 / .0571 | .0476 / .0458 |

With the default tail in CR4, order three improves all four mean errors
for every seed. All four still exceed the published Treble errors.
With Eyring, order three improves C50 and D50 but increases the errors
in EDT and Ts. The paired Ts RMSE against the ten measured responses
also rises slightly, from 27.21 to 27.23 ms. The improvement in the
binaural comparison in [Experimental wave and rendering options](experimental-engine.md) therefore has limited
predictive value for the room metrics.

To check dependence on frequency, omit three adjacent third octaves
from both curves and repeat for all 15 possible starting bands. Also
repeat with the mean of the reanalysed SOFA measurements as the common
reference. This checks sensitivity to a missing frequency range. The
overlapping subsets are dependent and give no confidence interval.

At order three with Eyring, Ts error stays below the published Treble
error for every seed, omission and reference. The smallest margins are
1.54 ms in CR2 and 2.75 ms in CR4. The full-band advantage was already
present at order two. The smaller full-band errors for C50 in CR2 and
D50 in CR4 can both reverse under these checks. Treble's individual
position errors remain unknown.

Run the spatial comparison loop twice with the published coordinates
and distinct prefixes in a fresh folder. Add `--all-planes` to both
commands on the first pass and `--third-order` to both on the second.
Then run the following for CR2 and repeat for CR4 in a separate folder.

```bash
python -m benchmarks.bras.rooms.room_orders CR2 cr2.svg "$OUT/orders.csv" "$OUT"/*.json
```

In `benchmarks/treble/data/room_orders.csv`, positive differences favour order three.
The `_min` and `_max` columns give the range across omissions. The
paired RMSE columns use all 170 position and frequency combinations
for each seed, with a value only for the SOFA reference.

### Wall apertures and early decay

Keep all planes through the third reflection and repeat the preceding
comparison with `fdtd_conformal_aniso=True` and `fdtd_wall_order4=False`.
The correction redistributes air volume along walls using directional
face apertures and disables the usual smoothing. Both runs keep the
second-order wall stencil. The grid, materials and seeds stay fixed.
The subgrid factor is three in CR2 and two in CR4 for both models.

Split third octaves by their centre frequency at 710 Hz in CR2 and
355 Hz in CR4. The table gives mean absolute EDT error in seconds
against the published BRAS mean. Each Auralis entry gives the original
apertures followed by the directional correction, averaged over seeds.

| Room | Band centres (Hz) | Treble | Default tail | Eyring tail |
|---|---:|---:|---:|---:|
| CR2 | 100 to 630 | .165 | .237 / .311 | .238 / .311 |
| CR2 | 800 to 4000 | .115 | .099 / .101 | .104 / .105 |
| CR4 | 100 to 315 | .334 | .385 / .289 | .375 / .275 |
| CR4 | 400 to 4000 | .158 | .221 / .219 | .209 / .210 |

The split locates errors in frequency. Both solvers contribute near
the crossover. For example, the low-pass amplitude at 315 Hz is .772
in CR4 and at 400 Hz it is .200. These gains describe the filter alone.
They do not give the energy fractions of the two signals.

In the lower bands the correction improves EDT in CR4 and degrades it
in CR2 for both tails and every seed. The paired errors against SOFA
move in the same directions. Above 355 Hz the mean EDT bias in CR4 with
the correction is +.219 s for the default tail and −.210 s for Eyring.
Changing wall apertures has little effect on this difference.

The following means use all 17 bands and the Eyring tail. The final
column gives Auralis RMSE over the ten positions and all frequencies
against SOFA. Each Auralis column lists the original result first.

| Quantity | Treble mean error | Auralis mean error | Auralis paired RMSE |
|---|---:|---:|---:|
| CR2 EDT (s) | .1414 | .1751 / .2141 | .3580 / .3841 |
| CR2 Ts (ms) | 13.01 | 8.07 / 11.51 | 23.71 / 28.25 |
| CR2 C50 (dB) | .858 | .755 / 1.105 | 2.863 / 2.748 |
| CR4 EDT (s) | .2200 | .2673 / .2330 | .4941 / .4663 |
| CR4 Ts (ms) | 16.79 | 10.57 / 8.51 | 27.23 / 28.73 |
| CR4 C50 (dB) | .995 | 1.003 / .858 | 2.988 / 2.771 |
| CR4 D50 | .0490 | .0458 / .0396 | .1330 / .1242 |

With the correction, the CR4 mean errors for Ts, C50 and D50 are lower
than Treble's for each seed. Only Ts retains that ranking for every
three-band omission and both reference analyses. Its smallest margin
is 5.29 ms. The paired Ts error increases for all seeds in both rooms.
The comparison does not support a general change of defaults or a
ranking of individual positions against Treble.

Repeat the spatial comparison loop in a fresh folder with `--third-order`
on both simulation commands. Repeat with distinct prefixes and add
`--anisotropic` to both commands. Run the following for CR2 and repeat
for CR4 in a separate folder.

```bash
python -m benchmarks.bras.rooms.room_apertures CR2 cr2.svg "$OUT/summary.csv" "$OUT"/*.json --bands "$OUT/bands.csv"
```

See `benchmarks/treble/data/aperture_summary.csv` for all seeds and both references.
Positive omission margins favour the directional correction. In
`benchmarks/treble/data/aperture_bands.csv`, the MSE columns use paired SOFA
measurements and `low_pass` gives the signed gain at the band centre
with filter delay removed at 44.1 kHz.

### Separating aperture direction and volume smoothing

The preceding comparison changes two settings together. The standard
grid spreads the recovered air volume over neighbouring cells in eight
sweeps. Directional apertures normally leave the volume in the first
layer. A diagnostic adds the two other combinations to complete a
two-by-two comparison. It keeps the wall stencil at order two and
the image search at order three. No engine defaults change.

At fixed smoothing, the cell volumes and mapped wall areas match
exactly between the aperture models in both rooms. The grid check
also verifies that the three directional contributions sum to the
capped excess volume of each cell within $2\times10^{-12}$ of one
cell volume. The wall share below is the fraction of total recovered
volume in cells with a positive mapped wall area.

| Room | Sweeps | Wall share | Recovered volume (m³) | Cells at the volume cap |
|---|---:|---:|---:|---:|
| CR2 | 0 | 99.20% | 4.953 | 430 |
| CR2 | 8 | 50.39% | 4.972 | 134 |
| CR4 | 0 | 99.51% | 361.56 | 7,562 |
| CR4 | 8 | 51.06% | 363.47 | 300 |

Smoothing precedes the cap of four cell volumes. Spreading the excess
reduces clipping. It also moves more cells out of the fourth-order
interior stencil because that stencil needs unit volumes and regular
links. In CR4 with directional apertures, the number of fourth-order
cells falls from 20.35 to 14.96 million out of 22.31 million. The
number of extra links rises from 4.45 to 38.85 million. A comparison
of smoothing therefore includes changes in both volume and stencil use.

The table gives low-band EDT mean absolute error in seconds against
the published BRAS mean. Each entry gives eight sweeps followed by
zero sweeps. The last two columns split the change from the standard
grid to unsmoothed directional apertures. Average each change over
both settings of the other factor. The two averages add to the total
change. A negative number means less error.

| Room | Tail | Isotropic | Directional | Direction effect | Removing smoothing |
|---|---|---:|---:|---:|---:|
| CR2 | Default | .237 / .261 | .294 / .311 | +.053 | +.021 |
| CR2 | Eyring | .238 / .263 | .292 / .311 | +.051 | +.021 |
| CR4 | Default | .385 / .459 | .225 / .289 | −.165 | +.069 |
| CR4 | Eyring | .375 / .444 | .215 / .275 | −.164 | +.064 |

Smoothing decreases low-band EDT error for each room, tail, aperture
model and seed. The opposite trends between rooms come from the
directional correction. With Eyring and eight sweeps it increases the
signed mean EDT error from +.057 to +.251 s in CR2 and from −.162 to
+.062 s in CR4. The increase offsets an underestimate in CR4. It makes
an existing overestimate worse in CR2. This observation does not
isolate a material or identify a specific wall.

The spectral comparison leads to a different conclusion. With Eyring,
switching from eight to zero sweeps on directional apertures reduces
the mean absolute error of the relative 40 to 200 Hz spectrum from
4.774 to 4.755 dB in CR2 and from 5.397 to 5.259 dB in CR4.

For context, the following comparison uses directional apertures with
eight sweeps, Eyring and all 17 third octaves. It uses the same ten
positions and three seeds. The last column counts seeds with a smaller
mean curve error than the single published Treble result.

| Quantity | Treble | Auralis | Seeds |
|---|---:|---:|---:|
| CR2 EDT (s) | .1414 | .2047 | 0/3 |
| CR2 Ts (ms) | 13.01 | 10.71 | 3/3 |
| CR2 C50 (dB) | .858 | 1.083 | 0/3 |
| CR4 EDT (s) | .2200 | .2118 | 2/3 |
| CR4 Ts (ms) | 16.79 | 8.03 | 3/3 |
| CR4 C50 (dB) | .995 | .807 | 3/3 |
| CR4 D50 | .0490 | .0377 | 3/3 |

All four CR4 means improve on the published values, but EDT reaches
.228 s for one seed. The paired CR4 Ts RMSE is 28.56 ms against SOFA,
above the standard grid's 27.23 ms. These are exploratory comparisons
on the same rooms. They do not establish an advantage at individual
positions or on unseen scenes.

Reuse the preceding two sets of third-order runs in a folder containing
only their JSON files. Add the two missing combinations with the commands
below. The diagnostic disables smoothing on the isotropic grid. The
second command uses the engine option for smoothed directional apertures.
All twelve runs with that option reproduced the acoustic results of
the directional diagnostic exactly. Use the same CUDA backend settings
as above. Repeat for CR4 with its own inputs and output folder.

```bash
for seed in 1234 2234 3234
do
    for tail in default eyring
    do
        flag=""
        if [ "$tail" = eyring ]; then flag="--eyring-tail"; fi
        python -m benchmarks.bras.rooms.room_donation CR2 cr2.svg "$OUT/iso0-$seed-$tail.json" "$CR2_SOFA" \
            --seed "$seed" --sweeps 0 $flag
        python -m benchmarks.bras.rooms.room_curves CR2 cr2.svg "$OUT/axis8-$seed-$tail.json" "$CR2_SOFA" \
            --seed "$seed" --workers 5 --third-order --smooth-apertures $flag
    done
done
python -m benchmarks.bras.rooms.donation_grid CR2 "$OUT/grid.csv"
python -m benchmarks.bras.rooms.donation_scores CR2 cr2.svg "$OUT/scores.csv" "$OUT"/*.json
```

See `benchmarks/treble/data/donation_geometry.csv` and `benchmarks/treble/data/donation_scores.csv`.
The interaction is the directional effect at eight sweeps minus that at
zero sweeps. The score columns use seconds for EDT, milliseconds for Ts,
dB for C50 and the relative spectrum, and fractions for D50.

### Discrete wall fits and grid resolution

The wave solver converts absorption into a boundary condition. The
standard model fits a continuous admittance first. Its two branches can
miss a peak in the table. The signed fit uses the same two states and
the grid time step. It can reverse the sign of either branch. Passivity
applies to the sum including the constant conductance.

For each of 66 pairs of decay rates, solve a linear least squares
problem for the real part of the discrete admittance. The target is the
inverse Paris formula at 48 logarithmically spaced frequencies. Rank
the candidates by RMS error in diffuse absorption, including the
imaginary part of the admittance. The grid passivity check samples
8,192 frequencies. This check alone does not guarantee room stability.
The existing instability checks remain active.

Both fits use linear interpolation of the published absorption tables.
The diagnostic labelled Band instead treats each coefficient as a
band average with 16 samples equally spaced in log frequency. It uses
the bands centred between 50 Hz and 1.5 times the crossover. The
12 point run keeps the standard fit and changes only the wave grid.
Each row averages the absolute errors of the 17 mean values over three
seeds. The BRAS fitted material estimates already use measured decays.
No response error enters the wall fit.

| Room | Apertures | Fit | Points per wavelength | EDT (s) | Ts (ms) | C50 (dB) | D50 |
|---|---|---|---:|---:|---:|---:|---:|
| CR2 | Treble | | | 0.1414 | 13.01 | 0.858 |  |
| CR2 | Standard | Band | 9 | 0.1577 | 11.01 | 0.642 |  |
| CR2 | Standard | Baseline | 9 | 0.1751 | 8.07 | 0.755 |  |
| CR2 | Standard | Baseline | 12 | 0.1923 | 10.20 | 0.765 |  |
| CR2 | Standard | Signed | 9 | 0.1639 | 11.38 | 0.645 |  |
| CR2 | Directional | Band | 9 | 0.1473 | 8.78 | 0.826 |  |
| CR2 | Directional | Baseline | 9 | 0.2047 | 10.71 | 1.083 |  |
| CR2 | Directional | Baseline | 12 | 0.2201 | 11.88 | 1.066 |  |
| CR2 | Directional | Signed | 9 | 0.1481 | 9.04 | 0.833 |  |
| CR4 | Treble | | | 0.2200 | 16.79 | 0.995 | 0.0490 |
| CR4 | Standard | Band | 9 | 0.2838 | 11.76 | 0.994 | 0.0455 |
| CR4 | Standard | Baseline | 9 | 0.2673 | 10.57 | 1.003 | 0.0458 |
| CR4 | Standard | Baseline | 12 | 0.2697 | 11.12 | 0.958 | 0.0440 |
| CR4 | Standard | Signed | 9 | 0.2762 | 11.14 | 0.964 | 0.0441 |
| CR4 | Directional | Band | 9 | 0.2234 | 9.20 | 0.790 | 0.0369 |
| CR4 | Directional | Baseline | 9 | 0.2118 | 8.03 | 0.807 | 0.0377 |
| CR4 | Directional | Baseline | 12 | 0.2217 | 9.60 | 0.828 | 0.0390 |
| CR4 | Directional | Signed | 9 | 0.2163 | 8.82 | 0.772 | 0.0361 |

The CR2 comparison excludes the ambiguous D50 panel as above.
The CR4 grid used two subdivisions per axis in all runs. The solver
reported a limit of 64 adjacent air pockets at nine points per
wavelength. The finer grid changes the representation of small
openings as well as numerical dispersion.

With directional apertures the signed fit reduces RMS material error
from .01141 to .00436 in CR2 and from .01467 to .01106 in CR4.
It beats the published mean curves on six of seven quantities averaged
over seeds. Treble has lower CR2 EDT error on every seed. CR2 C50 and
CR4 EDT favour Auralis for only two of three seeds. Only Ts in both
rooms keeps its advantage for all seeds, both reference analyses and
every omission of three adjacent bands.

The paired CR2 errors against SOFA also fall. EDT RMSE changes from
.383 to .325 s, Ts from 27.81 to 22.79 ms and C50 from 2.712 to
2.620 dB. CR4 changes less. Its paired D50 RMSE rises from .12239
to .12263. The published plots cannot rank paired errors against
Treble. Repeating seed 1234 with the engine option and directional
apertures exactly reproduced the diagnostic octave and third-octave
values and the relative spectral errors in both rooms.

Two controls use the fitted BRAS manifests and the standard tail with
smoothed directional apertures. The entries are mean absolute errors
across individual pairs and six octaves, first with the standard fit
and then with the signed fit. These controls have no Treble reference.

| Room | EDT (%) | Ts (%) | C50 (dB) | D50 |
|---|---:|---:|---:|---:|
| CR1 | 35.28 / 34.17 | 37.12 / 36.39 | 2.304 / 2.268 | .1107 / .1087 |
| CR3 | 13.91 / 13.86 | 13.80 / 13.72 | 1.516 / 1.509 | .0799 / .0795 |

CR3 T30 error rises from 8.22% to 8.42%. The CR1 response ends
too early for reliable T30 at 125 Hz for two pairs. Reproduce the
controls with the following command and repeat with the fit disabled
and with CR3.

```bash
python -m benchmarks.bras.rooms.room_protocol CR1 control.json --workers 5 \
    --engine '{"fdtd_signed_wall_fit":true,"fdtd_smooth_apertures":true,"seed":1234}'
```

#### Reproduction

Use the same CUDA synthesis and calibration settings as the spatial
comparison. Use an empty folder for each room. Repeat with CR4 and
the corresponding SVG and SOFA files. The two diagnostic runs record
the individual material errors before averaging. To run the engine
option directly, add `--signed-wall-fit` to the nine point
`room_curves.py` command and save its output separately.

```bash
for seed in 1234 2234 3234
do
    for model in standard directional
    do
        flag=""
        if [ "$model" = directional ]; then flag="--smooth-apertures"; fi
        base="$OUT/$model-$seed"
        for ppw in 9 12
        do
            python -m benchmarks.bras.rooms.room_curves CR2 cr2.svg "$base-$ppw.json" "$CR2_SOFA" \
                --workers 5 --third-order --eyring-tail --seed "$seed" --ppw "$ppw" $flag
        done
        python -m benchmarks.bras.rooms.room_wall_fit CR2 cr2.svg "$base-fit.json" "$CR2_SOFA" \
            --seed "$seed" $flag
        python -m benchmarks.bras.rooms.room_wall_fit CR2 cr2.svg "$base-band.json" "$CR2_SOFA" \
            --seed "$seed" --band-average $flag
    done
done
python -m benchmarks.bras.rooms.room_wall_scores CR2 cr2.svg "$OUT/results.csv" "$OUT"/*.json
```

See `benchmarks/treble/data/room_wall_scores.csv`. The two margin columns give
the range of Treble error minus Auralis error after omitting three
consecutive bands. The material columns give RMS absorption error
with equal weight per material. Compare these within a row since the
two fitting objectives sample different frequencies.

Use `fdtd_resonant_wall_fit=True` to let the signed fit include
one damped resonance at a material band centre. It is off by default.
The [resonance comparison](driver-resonance.md) reports the change
in absorption, CR2 transfer functions and CR2 and CR4 mean curves.

### Cost of preparing the reflection planes

The image source search now computes inward edge normals in batches of
up to 65,536 triangles. Offsets preserve each patch's triangle order.
The benchmark uses the ten pairs per room from `chart_inputs` with
the native ray caster, order two, 343 m/s and zero air loss. It times
the patch table separately and again inside `compute_image_sources`.
The old and new implementations alternate which runs first on each
pair. Times are medians in milliseconds per pair on a Grace CPU.

| Room | Patches | Table before | Table after | Search before | Search after | Events |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CR2 | 48 | 3.77 | .20 | 8.53 | 4.98 | 218 |
| CR2 | 100 | 7.69 | .23 | 17.91 | 10.52 | 220 |
| CR4 | 48 | 3.87 | .29 | 9.42 | 5.82 | 95 |
| CR4 | 1,450 | 112.11 | 1.59 | 612.68 | 509.49 | 195 |

Event totals cover all ten pairs. The serialized lists matched byte
for byte in all 40 comparisons. These timings exclude the wave solver,
ray tracing of the late field and rendering.

</details>

<details class="report">
<summary>CPU wave solver with multiple receivers</summary>

## CPU wave solver with multiple receivers

The native CPU solver keeps its worker threads for the duration of a
wave run. The caller handles one range of air cells and waits for all
other ranges to finish before injecting the source, reading receivers
and rotating pressure buffers. Grids below 20,000 air cells and runs
with one thread still use a serial loop.

Run `python -m benchmarks.performance.fdtd_workers PREVIOUS_LIBRARY workers.csv` with
the previous CPU shared library saved outside the checkout and all
three current libraries rebuilt. The script compares the same 64
simultaneous receiver signals for 1,000 steps on a 50 by 40 by 32
grid of 10 cm air cells. It checks every output byte against the
previous serial path. Grid construction is outside the timer.

Median times in seconds over three runs on a Grace CPU follow.
Each cell gives the previous time followed by the time with worker
reuse. The filtered cases use two wall filter branches.

| Scheme | 1 thread | 4 threads | 24 threads |
|---|---:|---:|---:|
| Second order | .155 / .151 | .096 / .046 | .973 / .051 |
| Second order, filtered | .214 / .213 | .155 / .091 | 1.042 / .091 |
| Fourth order, filtered | .308 / .316 | .193 / .122 | 1.117 / .090 |

Worker reuse reduces the overhead of starting threads at each step.
The speed ratios from 11 to 19 at 24 threads reflect that high
overhead on this small grid. Four threads are already competitive
at second order. With one thread the fourth order run took about 3%
longer. These times cover only the wave kernel. They exclude geometry
preparation and rendering.

</details>
