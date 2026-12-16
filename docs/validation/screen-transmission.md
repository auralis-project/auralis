# Transmission through the RS5 screen

With transmission through the screen, all nine positions improved on both metrics
against the plots. Against the recordings, eight held up. At LS1 to MP1, a one-column
shift can change the result.

<details class="report">
<summary>Full study and data</summary>

The [source array experiment](screen-array.md) treats the MDF
partition as opaque. The [BRAS documentation](https://doi.org/10.14279/depositonce-6726.3)
suggests estimating transmission from the sheet density. We use
the stated mass per area and the absorption table supplied for
this screen. All nine positions use the same material and source
settings. The calculation is a separate experiment. It leaves the
standard RS5 insertion loss benchmark unchanged.

## Absorption at normal incidence

The BRAS material description `mat_MDF25mmB_plane` gives a density
of 742.4 kg/m³ and a surface mass of 18.56 kg/m² for the 25 mm sheet.
The absorption coefficients come from a tube measurement on material
A, a similar sheet with a slightly different density. The table gives
normal incidence absorption without impedance or reflection phase.

Assume a positive real reflection coefficient $r = \sqrt{1-\alpha}$
and use $(1-r)/(1+r)$ as the target normalised admittance. Fit two
passive branches with the fourth-order discrete reflection model.
The inputs are the 22 third-octave entries up to 3 kHz. A passivity
check covers 8192 frequencies. No room recording enters the fit.

Across these centres the RMS difference between the table and
$1-|R|^2$ for the discrete wall falls from 0.0143 with the original
seven-band diffuse fit to 0.0067. The wall model still smooths out
features of the table. The `opaque` rows isolate the new wall fit
before we allow motion of the panel.

## Pressure on the two faces

Use the far grid of the [array study](screen-array.md#wave-calculation)
with the same geometry, 2 m horizontal clearance, 12.5 mm cells,
2 kHz crossover and a rigid floor. Each run stores 55 ms of pressure
at 44.1 kHz. Divide the panel into 96 by 42 equal patches. At each
patch centre, place a probe one cell away from each face in air.

Run from each of the three loudspeakers and each of the three
microphones. The loudspeaker runs use the first-order Genelec
pattern at the woofer. For each run, subtract the back pressure
from the front pressure. Call these differences $D_s$ for a source
and $D_r$ for a reciprocal source at a receiver. They include
diffraction and reflections from the floor on both sides.

## First-order transmission

Approximate each patch as a mass per unit area $m$ moving under
the pressure difference. Its normal velocity is $D_s/(i\omega m)$.
For the solver's $1/d$ pressure convention, a unit volume velocity
multiplies the Green function by $i\omega\rho/(4\pi)$. Motion
towards the back displaces opposite volumes at the two faces.
By reciprocity the added transfer function is

$$
\Delta H_{sr} = -\frac{\rho}{4\pi m}
  \sum_p A_p D_{s,p} D_{r,p}.
$$

Here $A_p$ is the patch area in m² and $\rho$ is 1.204 kg/m³.
Use linear convolution for the product of the two propagation
responses. Include the measured axial impulse once. Add the
result to the opaque response before finding the onset or cutting
the time window.

The `forward` rows use the same first-order source in both terms.
The `dipole`, `magnitude` and `complex` rows reconstruct the opaque
term from the reciprocal probes as in the array study. Their
transmission term retains the first-order incident field. This
approximation avoids a separate pair of surface fields for every
array element.

These are controls on the approximation.

- `mass` uses the full patch sum, with no feedback from panel motion.
- `even` and `odd` each use one half of a checkerboard of patches,
  with twice the weight. Their mean **pressure** gives the full sum.
- `loaded` includes the local normal plane-wave radiation impedance
  of both faces. Multiply the mass term by
  $s m/(s m + 2\rho c)$ using a bilinear transform.
- `taper` checks the effect of small signals before the first
  possible arrival in the band-limited probe pressures. Use the
  shorter straight-line distance to each pair of probes. Apply a
  half-cosine rise from 3 ms to 1 ms before this travel time to
  each pressure difference, then compute the full mass term.

This model omits bending stiffness, supports, mechanical resonances
and nonlocal radiation loading. Agreement between patch subsets
checks spatial integration only. It cannot validate the mechanics
or establish a unique cause of the residual errors.

## Scores

Use the [nine plotted RS5 pairs](screen-edge.md#reading-the-plots),
100 to 1783 Hz and a window ending 25 ms after onset. Each column
averages nine correlations or centred RMS errors in dB. The
`far` rows repeat the original absorption and opaque screen.
The Treble estimates use the same published curves throughout.

| Model | Plot correlation | Plot RMS | SOFA correlation | SOFA RMS |
|---|---:|---:|---:|---:|
| Treble | 0.7462 | 3.0404 | 0.7517 | 2.9257 |
| forward opaque | 0.7804 | 2.8160 | 0.7860 | 2.7469 |
| forward mass | 0.7964 | 2.7527 | 0.8025 | 2.6708 |
| forward loaded | 0.7973 | 2.7501 | 0.8031 | 2.6685 |
| forward taper | 0.7954 | 2.7562 | 0.8017 | 2.6730 |
| far dipole | 0.7815 | 2.8105 | 0.7873 | 2.7368 |
| dipole opaque | 0.7811 | 2.8088 | 0.7865 | 2.7401 |
| dipole mass | 0.7966 | 2.7495 | 0.8026 | 2.6679 |
| dipole loaded | 0.7975 | 2.7469 | 0.8032 | 2.6656 |
| dipole taper | 0.7956 | 2.7530 | 0.8018 | 2.6700 |
| far magnitude | 0.7878 | 2.7655 | 0.7934 | 2.6896 |
| magnitude opaque | 0.7873 | 2.7639 | 0.7926 | 2.6928 |
| magnitude mass | 0.8031 | 2.7056 | 0.8090 | 2.6215 |
| magnitude loaded | 0.8040 | 2.7034 | 0.8096 | 2.6194 |
| magnitude taper | 0.8020 | 2.7093 | 0.8082 | 2.6238 |
| far complex | 0.7916 | 2.7573 | 0.7971 | 2.6805 |
| complex opaque | 0.7909 | 2.7563 | 0.7962 | 2.6846 |
| complex mass | 0.8070 | 2.6927 | 0.8132 | 2.6063 |
| complex loaded | 0.8079 | 2.6900 | 0.8139 | 2.6038 |
| complex taper | 0.8060 | 2.6964 | 0.8124 | 2.6086 |

The complex array with the mass term improves both scores over
Treble for each of the nine pairs, using either reference. The
same is true for the taper check. The original source array with
an opaque screen improved both scores at seven pairs. Updating
absorption alone leaves the count at seven.

With the complex array, transmission reduces the RMS error against
the plot at seven pairs. At LS1 to MP1 and LS3 to MP4 it increases
the RMS error and reduces correlation. Dropping any one pair leaves
an average RMS advantage over Treble of at least 0.2839 dB against
the plot and 0.238 dB against SOFA. The two checkerboard estimates
differ in individual RMS scores by less than 0.000006 dB.

### Each plotted pair

The first two columns of scores use the complex array and the
normal-incidence wall fit. The next two add the mass term.
Here $r$ denotes Pearson correlation.

| Pair | Opaque r | RMS | Mass r | RMS | Treble r | RMS |
|---|---:|---:|---:|---:|---:|---:|
| LS1-MP1 | 0.8592 | 4.2749 | 0.8500 | 4.4130 | 0.8101 | 4.5977 |
| LS1-MP3 | 0.7719 | 3.3000 | 0.7918 | 3.1400 | 0.7423 | 3.6055 |
| LS1-MP4 | 0.5911 | 3.2256 | 0.6601 | 2.9814 | 0.5557 | 3.4160 |
| LS2-MP1 | 0.7808 | 3.4170 | 0.8105 | 3.1430 | 0.7635 | 3.5678 |
| LS2-MP3 | 0.8768 | 1.9460 | 0.8814 | 1.8486 | 0.8766 | 2.2344 |
| LS2-MP4 | 0.8491 | 1.9643 | 0.8808 | 1.8282 | 0.8586 | 1.9124 |
| LS3-MP1 | 0.6219 | 3.0323 | 0.6664 | 2.8516 | 0.6176 | 2.9615 |
| LS3-MP3 | 0.8448 | 1.9616 | 0.8777 | 1.8207 | 0.8340 | 2.0026 |
| LS3-MP4 | 0.9228 | 1.6846 | 0.8443 | 2.2077 | 0.6570 | 3.0659 |

For the two positions that previously trailed Treble, the RMS
advantages with transmission are 0.084 dB at LS2 to MP4 and 0.110 dB
at LS3 to MP1. Against SOFA these margins are 0.054 and 0.096 dB.

## Sensitivity

All nine pairs retain the lead on both metrics against both references
when excluding obscured measurement pixels or ending the window
30 ms after arrival. In the 160 to 1500 Hz band the mean advantage
holds but only six of nine pairs improve on both metrics. Ending
the window 25 ms from emission reverses the mean ranking against
the plot. The article does not specify the time origin.

The smallest SOFA margin in the main comparison is at LS1 to MP1.
The estimated Treble error is 4.8143 dB and the mass model gives
4.8079 dB. Adding the local radiation load raises the error to
4.8167 dB, reversing that comparison.

To check the plot calibration, use the same complex mass responses.
Read both plotted curves one column earlier, at the same column
or one column later. Also change the vertical calibration by -1,
0 or +1 pixel per 10 dB. Drop the last column in all nine cases
so both neighbours exist. The calculated and recorded spectra
stay at their original frequencies.

Against the plot, all nine positions retain the lead on both
metrics for every calibration. Against SOFA, eight positions
retain the lead throughout. At LS1 to MP1 even dropping the last
column alone reverses the RMS ranking by 0.00015 dB. Treat this
pair as a tie against SOFA. These checks cover specific reading
errors and time windows. They do not measure uncertainty in the
original experiment.

## Reproduction

Use the [array inputs](screen-array.md#reproduction) including
`SOURCE`, `PLOTS` and `SCENE`. Set `TABLE` to the BRAS file
`3 Surface descriptions/_csv/initial_estimates/mat_MDF25mmB_plane_00deg.csv`.
Use a separate output directory outside the repository. The script
checks the table digest, grid, positions, wall coefficients and
probe responses. Each index runs one microphone and one loudspeaker
on a shared grid. The two indexed GPU grids together use about
90 GiB of device memory per process.

```bash
export AURALIS_FDTD_CONFORMAL=1 AURALIS_FDTD_CONFORMAL_ANISO=1 AURALIS_SUBGRID_MAX=450
for index in 0 1 2
do
    python -m benchmarks.bras.objects.rs5_sheet "$OUT" "$TABLE" run "$index"
done
python -m benchmarks.bras.objects.rs5_sheet "$OUT" "$TABLE" score "$SOURCE" "$PLOTS" "$SCENE"
```

See `benchmarks/treble/data/rs5_sheet.csv` for all three time windows, four
frequency masks, two references and 24 model combinations.
The tables use `window=0.025` and `band=chamber`. The far rows
come from `benchmarks/treble/data/rs5_array.csv`. The pixel shift checks are
in `benchmarks/treble/data/rs5_calibration.csv`.

</details>
