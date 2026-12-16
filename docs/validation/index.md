(validation-against-bras)=
# BRAS validation

We compare predictions with [measurements from TU Berlin](bras-results.md)
in four rooms and four scenes with individual objects.

```{toctree}
:hidden:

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

(comparison-with-published-treble-results)=
## Auralis and Treble

Which prediction was closer? Both rows cover the same 50 tests across seven scenes.

| Reference | Auralis | Treble | Unresolved |
| --- | ---: | ---: | ---: |
| Published curves | **50** | 0 | 0 |
| BRAS recordings | **48** | 1 | 1 |

The models and settings differ. Some margins are smaller than the uncertainty
in reading the plots. [See the breakdown by scene](bras-repeat.md).

## Explore the evidence

- [Room and object errors](bras-results.md) · [Binaural sound](binaural.md)
- [Exact solutions](exact-solutions.md) · [Grid and ray counts](convergence.md)
- [Research studies](research.md) · [Experimental options](experimental-engine.md)


<details class="report">
<summary>Scoring and reproduction</summary>

## Check the scores

Read the saved results from the repository root.

```bash
python -m benchmarks.treble.bras_coverage
```

[Original study](bras-comparison.md) · [Data licence](../reference/data-licences.md)

<h3 id="the-rules">Scoring rules</h3>

Use the supplied materials. Report both reference sets, including losses and
unresolved cases. Never adjust a material to match the target measurements.

<h3 id="reproduce-the-results">Reproduce the results</h3>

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

<details class="report">
<summary>Other references</summary>

<h3 id="exact-references-for-the-geometrical-solver">Reflections</h3>

Compare [image sources and radiosity](exact-solutions.md#image-sources-and-radiosity).

<h3 id="verification-of-the-solvers">Solvers</h3>

[Check numerical accuracy](convergence.md) as the grid and ray count change.

<h3 id="outdoor-propagation">Outdoor propagation</h3>

See the [ground](../engine/outdoor-ground.md) and [weather](../engine/outdoor-weather.md) checks.

<h3 id="binaural-responses">Binaural sound</h3>

Compare [simulated and measured ear signals](binaural.md) for the FABIAN head.

<h3 id="the-transition-frequency">Transition frequency</h3>

[Compare crossover settings](transition.md) in CR1 and CR2.

</details>
