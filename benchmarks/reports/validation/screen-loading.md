# Radiation loading of the RS5 screen

Including the interaction between moving parts of the screen slightly reduced the mean
error. At LS1 to MP1 the small advantage against the recording changed sign.

<details class="report">
<summary>Full study and data</summary>

Sound radiated by one moving part of the panel can act on the
other parts. Including this effect slightly reduces the mean
spectral error. It also reverses the small RMS advantage at LS1
to MP1 against the recording. This supports keeping that comparison
as a tie in the [overall results](bras-comparison.md).

## Delayed pressure feedback

Reuse all six wave fields from the [mass sheet calculation](screen-transmission.md).
The measured source filter, opaque response from the complex array,
MDF absorption and surface mass stay fixed. Both faces see air and
a rigid floor. For the load only, approximate each side by a half
space bounded by a rigid plane outside the moving sheet.

A moving element of area $dA$ has volume velocity $v\,dA$.
The free field pressure at distance $r$ is its time derivative
delayed by $r/c$, times $\rho/(4\pi r)$. The baffle image doubles
the pressure on one side. The two sides contribute equally to the
opposing load. Include a second copy of the sheet reflected across
the floor, with the same horizontal velocity.

Write $D$ for the pressure jump from the original rigid screen
and $u=m\,\partial v/\partial t$ for surface mass times acceleration.
With $S$ the sheet and its floor image, use the approximation

$$
u = D-Ku, \qquad
(Ku)(x,t) = \frac{\rho}{\pi m}
\int_S \frac{u(y,t-|x-y|/c)}{|x-y|}\,dA_y.
$$

Start from $D$ and add $-KD$, $K^2D$ and further terms up to
eight corrections. Replace the source pressure jump in the
[transmission integral](screen-transmission.md#first-order-transmission)
by this sum. The reciprocal microphone field stays unchanged.
Applying the correction to both fields would count it twice.

The load uses a baffle approximation even though the panel has
finite edges. The outer propagation fields still include edge
diffraction. The model omits bending stiffness, mounting and
changes in the load due to the impedance of the panel surface.
The incident field for transmission keeps the first order source
approximation of the mass study.

## Numerical checks

For each of the 96 by 42 patches, hold the acceleration uniform.
Subdivide the source patch into smaller rectangles for integration.
Integrate $1/r$ on each rectangle by differences of the primitive

$$
x\,\operatorname{asinh}(y/|x|)+y\,\operatorname{asinh}(x/|y|).
$$

Use the continuous limit on the axes. This also handles the
self interaction. Divide the rectangle area by the integral to
get the weighted mean distance. Split its travel time between
neighbouring samples with linear weights. This preserves the
total weight and its first time moment. Use zero padding in
space and time for the convolution and keep the original duration
after each correction.

The largest absolute row sum is 0.32235 including the image.
This bounds the amplification of a single iteration in maximum
norm. The eighth change in the transmitted pressure has a
Euclidean norm below 0.000002 times the preceding sum's norm.
Changing from four to eight subdivisions per axis changes the
main RMS scores by less than 0.000002 dB. Changing from three to
eight corrections changes them by less than 0.00003 dB at eight
subdivisions. These checks concern the numerical calculation
within the assumed model.

## Results

Compare all nine spectra from 100 to 1783 Hz with the window
ending 25 ms after onset. Report mean Pearson correlation and
mean centred RMS error in dB. The loaded cases use eight
subdivisions per axis. The first correction is a convergence
check.

| Model | Plot correlation | Plot RMS | SOFA correlation | SOFA RMS |
|---|---:|---:|---:|---:|
| Treble | 0.7462 | 3.0404 | 0.7517 | 2.9257 |
| Mass | 0.8070 | 2.6927 | 0.8132 | 2.6063 |
| One correction | 0.8086 | 2.6874 | 0.8144 | 2.6013 |
| Eight corrections | 0.8084 | 2.6879 | 0.8143 | 2.6018 |

The eight-correction result leads on both measures for every
plotted pair. Against SOFA it does so for eight pairs. At LS1
to MP1 the correlation remains higher, but Treble's RMS error
is lower by 0.00454 dB. The [pixel calibration checks](screen-transmission.md#sensitivity)
give RMS advantages from -0.0416 to +0.0201 dB for Auralis
at that position. All eight other pairs keep both leads across
all nine calibrations. All nine pairs retain both leads against
the published plots at every calibration.

Ending the window 30 ms after onset gives nine numerical wins
against each reference. Ending it 25 ms after emission instead
gives two against the plot and nine against SOFA. Restricting
the original comparison to 160 to 1500 Hz gives seven and six.

## Reproduction

Use the [fourth order pressure captures](screen-transmission.md#reproduction)
in `OUT` and the same inputs. Set `LOAD` to an empty folder
outside the repository. This step uses host memory for the
space and time transforms. It needs no new wave solves.

```bash
python -m benchmarks.bras.objects.rs5_loading "$OUT" "$TABLE" "$SOURCE" "$PLOTS" "$SCENE" "$LOAD" --workers 8
```

Compare `rs5_loading.csv` and `rs5_loading_calibration.csv`
with the copies in `benchmarks/treble/data/`. The `mass` rows reproduce
the complex mass control. In `q8-step3`, for example, the
first number gives subdivisions per axis and the second gives
the number of corrections.

</details>
