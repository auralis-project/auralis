# Experimental wave and rendering options

All options in these studies are off by default. The experiments use fixed inputs.
The BRAS fitted estimates already incorporate reverberation measurements.
They are useful for comparing solvers but cannot establish blind prediction accuracy.

Choose a topic for the test conditions, results and commands.

## Wave solvers

```{toctree}
:maxdepth: 3

Modal DG solver <../experiments/modal-discontinuous-galerkin-solver>
Cut tetrahedra <../experiments/cut-tetrahedra-for-imported-rooms>
Continuous elements <../experiments/continuous-elements-and-cuda-modes>
Source batches <../experiments/source-and-receiver-batches-on-tetrahedral-meshes>
```

## Binaural sound

```{toctree}
:maxdepth: 3

Binaural covariance <../experiments/complex-binaural-covariance>
Directional energy <../experiments/directional-energy-by-octave>
```

## Rendering and GPU performance

```{toctree}
:maxdepth: 3

CUDA calibration <../experiments/cuda-free-field-calibration>
Pair rendering <../experiments/parallel-pair-rendering>
Dense hybrid runs <../experiments/dense-hybrid-comparison>
Decay before and after rendering <../experiments/decay-before-and-after-rendering>
Multi-GPU rendering <../experiments/rendering-pairs-on-several-gpus>
```

## Mesh and wall geometry

```{toctree}
:maxdepth: 3

Bounding boxes <../experiments/cut-cells-near-the-bounding-box>
Thin partitions <../experiments/thin-partitions-between-air-nodes>
Edge selection <../experiments/selecting-edges-for-volume-refinement>
Frequency bands <../experiments/balancing-volume-refinement-across-frequency-bands>
Wall intersections <../experiments/refining-the-lattice-near-wall-intersections>
Surface treatment <../experiments/projecting-treatment-onto-the-correct-side-of-a-partition>
```

## Local mesh refinement

```{toctree}
:maxdepth: 3

Mesh alignment <../experiments/aligning-cut-vertices-with-model-edges>
Partition tips <../experiments/local-refinement-at-partition-tips>
Narrow wall faces <../experiments/refining-the-rims-of-narrow-wall-faces>
```

## Scattering and late decay

```{toctree}
:maxdepth: 3

Octave scattering <../experiments/separate-scattering-paths-per-octave>
Wall losses <../experiments/wall-losses-along-late-paths>
Eyring tail <../experiments/analytical-tail-for-eyring-materials>
Coupled rooms <../experiments/two-rooms-connected-by-an-opening>
```
