# Validation against BRAS

BRAS is a set of room models, materials and acoustic measurements from TU Berlin.
The [standard results](bras-results.md) cover four rooms and four scenes with individual
objects. See the [data licence](../reference/data-licences.md) for reuse.

## Comparison with published Treble results

Each row scores the same 50 comparisons across seven BRAS scenes.
The experiments use different source models and solver settings.

| Measurement reference | Auralis closer | Treble closer | Unresolved |
| --- | ---: | ---: | ---: |
| Curves in Treble’s plots | **50** | 0 | 0 |
| Original BRAS recordings | **48** | 1 | 1 |

Several margins are smaller than the uncertainty in reading the plots.
See the [repeat with new ray seeds](bras-repeat.md) and
[original comparison](bras-comparison.md) for the scoring rules and limits.

## Check the scores

Run this from the repository root. It reads the saved tables with the Python
standard library. It does not rerun simulations.

```bash
python -m benchmarks.treble.bras_coverage
```

## Explore the evidence

- [Rooms and objects](bras-results.md) for errors by scene and measurement.
- [Solver checks](exact-solutions.md) and [convergence](convergence.md) for numerical accuracy.
- [Research studies](research.md) for sources, grids, seating and diffraction.
- [Experimental options](experimental-engine.md) for tests of features that are off by default.

<details>
<summary>How we report errors</summary>

<h2 id="the-rules">The rules</h2>

- **No fitting to the target.** Materials come from the BRAS material data
  and documents. They are never tuned to get closer to the measured responses.
- **Report the strict reading too.** When a metric can be read in a kind way
  and a strict way, both are published.
- **Keep negative results.** What does not help is reported too.

</details>

<details>
<summary>Other checks and references</summary>

<h2 id="exact-references-for-the-geometrical-solver">Exact references for the geometrical solver</h2>

In a box, the geometrical solver is compared with image sources of all orders
and with radiosity. C50 and EDT match these exact references to the second
decimal.

<h2 id="verification-of-the-solvers">Verification of the solvers</h2>

The comparisons with BRAS test the whole chain against measurements. Two more
pages test the solvers alone: against exact solutions, and against their own
resolution (grid step, number of rays). See [exact solutions](exact-solutions.md) and
[convergence](convergence.md).



<h2 id="outdoor-propagation">Outdoor propagation</h2>

Outdoor sound has its own references. The ground reflection is checked against
the exact solution for a point source over an impedance plane (see
{doc}`../engine/outdoor-ground`). Refraction by weather is checked against
exact modes and against the 1995 benchmark cases of Attenborough et al. (see
{doc}`../engine/outdoor-weather`).

<h2 id="binaural-responses">Binaural responses</h2>

BRAS also has binaural responses measured with the FABIAN head in CR2, CR3 and
CR4. {doc}`binaural` compares them with simulated binaural responses: spectra
at each ear, time and level differences between the ears, IACC and the
coherence of the late field.



<h2 id="the-transition-frequency">The transition frequency</h2>

{doc}`transition` runs CR1 and CR2 with the transition between the wave
solver and the rays at 250 Hz, automatic, 710 Hz and 1 kHz. It also compares
the hybrid with the wave solver alone up to 2 kHz, to check the joint.

</details>

<details>
<summary>Run the BRAS harnesses</summary>

<h2 id="reproduce-the-results">Reproduce the results</h2>

The BRAS data goes in `data_bras/`. Each scene has a README next to its
harness, with the exact commands:

| Scene | Harness |
|---|---|
| CR1 to CR4 | `BRAS/CR2/cr2_run.py <manifest>` |
| RS1 | `BRAS/RS1/run.py` |
| RS5, RS6, RS7 | `BRAS/RS5/run.py`, `BRAS/RS6/run.py`, `BRAS/RS7/run.py` |

For example:

```bash
python3 BRAS/CR2/cr2_run.py BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json -o out_cr2
python3 BRAS/bras_jnd.py out_cr2/report.csv
```

The harnesses keep their intermediate results. Running the same command again
resumes where it stopped.

</details>

```{toctree}
:hidden:
:titlesonly:

Measured results <bras-results>
Treble comparison <bras-repeat>
Original study <bras-comparison>
Exact solutions <exact-solutions>
Convergence <convergence>
Binaural responses <binaural>
Crossover <transition>
Research <research>
Experimental options <experimental-engine>
Data and licences <../reference/data-licences>
```
