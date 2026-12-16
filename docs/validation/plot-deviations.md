# Which standard deviation do the plots use?

Could the convention for computing variation explain the difference between solvers?
The CR2 clarity gap is too large to explain that way. Some smaller margins are
sensitive to the convention.

<details class="report">
<summary>Full study and data</summary>

The [CR2](https://docs.treble.tech/validation/rooms/CR2) and
[CR4](https://docs.treble.tech/validation/rooms/CR4) plots give a
mean and two dashed lines for each series. We can check the
denominator of the variance without any Auralis simulation.

Assume that ten equally weighted values were rounded to a common
decimal step before the means and deviations were calculated.
Using the coarsest such step inferred from the means, **all 272**
deviations pass a necessary arithmetic check for a population
denominator of ten. Only **11** pass with a sample denominator of
nine. This favours the population reading. It does not identify
the original processing code or the ten individual values.

## An integer check

Write the ten values as $h x_i$, where $h$ is the decimal step
and $x_i$ are integers. The mean $m$ fixes their sum $S=10m/h$.
Find the largest power of ten for $h$ that makes this an integer
within the SVG tolerance for all plotted means of each quantity.
Pool the two rooms and the measurement and prediction series.
Use no deviation in this step. Treat both definition panels as
fractions, leaving the [CR2 label](bras-comparison.md#the-fourth-cr2-panel)
open.

If $s$ is the plotted deviation and $d$ is zero for population
or one for sample, the sum of squares must be

$$
Q = (10-d)(s/h)^2 + S^2/10.
$$

Every $x_i^2-x_i$ is even. Therefore $Q$ must be an integer with
the same parity as $S$. Its minimum occurs when the ten integers
differ by at most one. For each eligible $Q$ next to the observed
value, convert back to deviation units and take the smaller
distance to $s$. This is a necessary condition. It does not check
all physical bounds on a set of possible values.

The SVG paths store coordinates to six decimals in points. We use
a tolerance of two millionths of a point for the mean and for the
deviation, converting to parameter units using the outer labelled
ticks. This allowance tests numerical consistency of the vector
paths. It is not a measurement uncertainty estimate.

| Quantity | Step per position | Population | Sample | Sample at ten times tolerance |
|---|---:|---:|---:|---:|
| EDT | 0.001 s | 68/68 | 6/68 | 49/68 |
| Ts | 0.1 ms | 68/68 | 2/68 | 31/68 |
| C50 | 0.01 dB | 68/68 | 3/68 | 24/68 |
| Definition | 0.01 | 68/68 | 0/68 | 0/68 |

Each row covers 17 bands, two rooms and two series. The largest
population residual is below 0.51 millionths of a point. The
alternative sample reading passes 104 of 272 checks at ten times
the tolerance. Finer input steps can make the test less selective.
Different weights, rounding only after aggregation or using
different data for the mean and deviation would change the argument.

## Effect of rounding on the comparison

If each input was rounded to the nearest step, its error is at
most $h/2$. This also bounds the change in the mean and the
population deviation. For the latter, subtracting the mean is an
orthogonal projection. It cannot increase the Euclidean norm of
the rounding errors. Divide that norm by $\sqrt{10}$.

Use the [two-grid prediction average](room-offsets.md) over 28
runs. For a plot comparison the Treble absolute error can change
by $h$ because both plotted values can move. The Auralis error
can change by $h/2$ because only the measured target moves.
The difference can therefore change by up to $1.5h$. For the
SOFA check the target stays fixed and the bound is $h/2$.

Of the 13 leads against the plots, ten exceed this conservative
bound. Three leads in CR4 are smaller.

| Quantity | Treble error minus Auralis error | Bound |
|---|---:|---:|
| D50 mean | 0.00512 | 0.015 |
| Ts spread | 0.10675 ms | 0.15 ms |
| D50 spread | 0.00167 | 0.015 |

Against the recordings, twelve of the thirteen leads exceed the
bound. The remaining CR4 D50 spread lead is 0.00395 against a
bound of 0.005. For both references the CR2 C50 spread deficit
is too large to explain by this rounding alone. These bounds
address rounding only. They do not measure numerical convergence
or the sensitivity to acoustic assumptions.

## Reproduction

Run the following command using the archived plot data and
the two-grid errors in `benchmarks/treble/data/`. It requires only the
Python standard library.

```bash
python -m benchmarks.bras.grids.plot_deviations
```

To repeat the extraction, use the [original plots](bras-comparison.md)
and compare the resulting file with `benchmarks/treble/data/plot_deviations.csv`.

```bash
python -m benchmarks.bras.grids.plot_deviations --charts cr2.svg cr4.svg --export plot_deviations.csv
```

</details>
