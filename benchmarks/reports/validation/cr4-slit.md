# Static flow through a seat gap

How much air moves through a gap between two seats? The assumed length of the air plug
affects the room prediction. The two plug tests alone cannot establish the right
length.

<details class="report">
<summary>Full study and data</summary>

The [backrest model](cr4-tablets.md) joins the nearest two air
cells across a gap. It gives the same flow as a plug of air of
that length. This makes the gap act like a short duct. A thin
sheet should also let the flow spread out on either side.
We can check the magnitude of the difference without using
any room responses.

## An independent reference

Consider one pitch of a straight row with a centred slit.
Keep the two side walls rigid. This gives mirror symmetry with
the neighbouring slits. Assume uniform flow along the height.
Use 525 mm for the pitch and 45 mm for the opening, as before.
At each end of the channel fix the velocity potential, with
opposite unit values on the two ends. Solve the discrete Laplace
equation in the air. Let $Q$ be the total flux through the slit
per unit height. For a uniform channel, the potential difference
divided by $Q$ equals the length divided by pitch. Subtract this
uniform value and multiply by the pitch to obtain the extra
length caused by the opening. This is a static estimate of the
added inertia. It excludes viscosity and frequency dependence.

Each half-channel has $N$ cells across and $M$ columns along
the flow. The far column has fixed potential. A cosine transform
across the width gives modes with eigenvalues
$\mu_k=4\sin^2(k\pi/(2N))$. For each mode the ratio of
the values one and zero columns behind the terminal plane,
after removing the fixed boundary value, is

$$
r_k=\frac{\sinh((M-2)\theta_k)}{\sinh((M-1)\theta_k)},
\qquad \cosh\theta_k=1+\mu_k/2.
$$

Eliminating the interior columns gives terminal admittance
$1+\mu_k-r_k$, with $1/(M-1)$ for the constant mode.
Invert these values in the cosine basis and restrict the result
to open faces to get the matrix $G$. For conductance $w_i$
in face units, solve

$$
(G+\mathrm{diag}(1/(2w_i))) f = \boldsymbol{1},
\qquad Q=\sum_i f_i.
$$

The factor two comes from antisymmetry between the two halves.
Tests compare this calculation with a direct solve of both
halves, including asymmetric conductances. A fully open channel
has zero extra length.

Set $M=N$. In the thin reference, air cells on opposite sides
of the opening are one cell apart. Each mesh below resolves the
slit edges exactly.

| Cells per pitch | Cells across gap | Extra length (m) |
|---:|---:|---:|
| 35 | 3 | 0.75884 |
| 105 | 9 | 0.69818 |
| 315 | 27 | 0.67998 |
| 945 | 81 | 0.67409 |
| 2835 | 243 | 0.67215 |

In the plug approximation, split the opening over cell faces
and divide each face fraction by the terminal distance in cells.
These two grids approximate the room spacings. The offset moves
the opening from the middle of a cell to its edge. With a rigid
side boundary the latter also changes the mirror spacing.

| Cells per pitch | Terminal distance | Centred (m) | Half-cell offset (m) |
|---:|---:|---:|---:|
| 7 | 2 | 1.985 | 1.832 |
| 7 | 3 | 2.785 | 2.632 |
| 15 | 2 | 1.211 | 1.186 |
| 15 | 3 | 1.588 | 1.559 |

## A second room experiment

We keep the nine-point grid and the same 860 backrests without
tablets. Integrate linear interpolation weights across each slit
in the transverse direction. This distributes the opening over
up to three columns and preserves its area and first moment.
Keep the original vertical overlap. There are 6,486 horizontal
strips and 16,962 pairs of air cells. Each pair spans two or
three grid steps. Use the same pairs for all three cases.

1. **Zero** has zero conductance and keeps the lower order
   stencil at the 33,924 terminals.
2. **Plug** divides the distributed areas by the respective
   terminal distances as before.
3. **Thin** uses the seven-cell channel. For each strip multiply
   the plug weights for a full cell height by a single factor.
   Find it by bisection so that the extra length equals the
   2,835-cell value above. For staggered terminals use the
   area-weighted mean separation in the uniform channel term.
   Multiply the result by the actual vertical overlap.

The largest weight per terminal is 0.26423 for plug flow and
0.85300 for the thin model. The correction uses only the
independent channel problem. The model approximates a regular,
infinitely tall array. Real panels have finite height and thickness.
The full room has oblique rows, a sloping floor and a different
wall stencil from the static problem.

## Effect on the room prediction

These are errors in the four spatial deviations against the
published CR4 plot, averaged over 112 ray seeds. The right
columns count smaller errors across the four means and four
deviations. Face overlap uses the original plug model.
The remaining rows use linear interpolation.

| Case | EDT (ms) | Ts (ms) | C50 (dB) | D50 | Plot | SOFA |
|---|---:|---:|---:|---:|---:|---:|
| Treble | 66.19 | 5.740 | 0.67188 | 0.030218 | | |
| Face overlap | 64.64 | 5.564 | 0.65362 | 0.029841 | 8 | 7 |
| Zero | 71.06 | 5.705 | 0.60549 | 0.029858 | 7 | 7 |
| Plug | 64.93 | 5.501 | 0.65194 | 0.029764 | 8 | 7 |
| Thin | 82.15 | 6.312 | 0.73776 | 0.031740 | 3 | 6 |

Both plug models lead on all eight plot comparisons in each
series of 56. The projection makes little difference to the
pooled errors. Increasing flow to match an ideal thin sheet
changes the ranking. The thin model loses all four spreads and
the C50 mean in each series. Against SOFA it loses the EDT
and Ts spreads. Its paired C50 RMS error at the individual
positions improves from 2.661 dB with linear plug flow to
2.540 dB.

The room result depends strongly on the assumed inertance of
the gaps. The two plug calculations do not establish that the
chosen air length is correct. The independent static solution
describes a different physical limit. Choosing the actual flow
would require more information on seat construction or a
separate test of the seat assembly. We keep the original
prediction fixed in the [repeat](bras-repeat.md).

## Reproduction

Use the [independent repeat folders](bras-repeat.md#reproduction).
Choose a new `STATIC` folder for the pressure records.

```bash
python -m benchmarks.bras.seating.cr4_slit audit
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
export AURALIS_SUBGRID_MAX=1500
for mode in zero plug thin
do
    mkdir -p "$STATIC/$mode"
    for unit in low mid high
    do
        python -m benchmarks.bras.seating.cr4_slit capture cr4.svg "$CR4_SOFA" "$ROWS" "$CROSS" \
            "$STATIC/$mode" "$unit" "$mode" > "$STATIC/$mode/CR4-000-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.seating.cr4_slit_scores "$ROWS" "$CROSS" "$REPEAT" "$VALIDATION" \
    "$PANELS" "$STATIC" cr4.svg "$CR4_SOFA" "$STATIC" --workers 4
```

The `cr4_slit` tables include all 112 seeds for each case and
the original plug model with face overlaps. The latter must
match both previously archived series at each seed.

</details>
