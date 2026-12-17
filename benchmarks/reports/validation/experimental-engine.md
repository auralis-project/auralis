# Experimental wave and rendering options

All options in these studies are off by default. The experiments use fixed inputs.
The BRAS fitted estimates already incorporate reverberation measurements.
They are useful for comparing solvers but cannot establish blind prediction accuracy.

Choose a topic for the test conditions, results and commands.

## Wave solvers

- [Modal DG solver](../experiments/modal-discontinuous-galerkin-solver.md)
- [Cut tetrahedra](../experiments/cut-tetrahedra-for-imported-rooms.md)
- [Continuous elements](../experiments/continuous-elements-and-cuda-modes.md)
- [Source batches](../experiments/source-and-receiver-batches-on-tetrahedral-meshes.md)

## Binaural sound

- [Binaural covariance](../experiments/complex-binaural-covariance.md)
- [Directional energy](../experiments/directional-energy-by-octave.md)

## Rendering and GPU performance

- [CUDA calibration](../experiments/cuda-free-field-calibration.md)
- [Pair rendering](../experiments/parallel-pair-rendering.md)
- [Dense hybrid runs](../experiments/dense-hybrid-comparison.md)
- [Decay before and after rendering](../experiments/decay-before-and-after-rendering.md)
- [Multi-GPU rendering](../experiments/rendering-pairs-on-several-gpus.md)

## Mesh and wall geometry

- [Bounding boxes](../experiments/cut-cells-near-the-bounding-box.md)
- [Thin partitions](../experiments/thin-partitions-between-air-nodes.md)
- [Edge selection](../experiments/selecting-edges-for-volume-refinement.md)
- [Frequency bands](../experiments/balancing-volume-refinement-across-frequency-bands.md)
- [Wall intersections](../experiments/refining-the-lattice-near-wall-intersections.md)
- [Surface treatment](../experiments/projecting-treatment-onto-the-correct-side-of-a-partition.md)

## Local mesh refinement

- [Mesh alignment](../experiments/aligning-cut-vertices-with-model-edges.md)
- [Partition tips](../experiments/local-refinement-at-partition-tips.md)
- [Narrow wall faces](../experiments/refining-the-rims-of-narrow-wall-faces.md)

## Scattering and late decay

- [Octave scattering](../experiments/separate-scattering-paths-per-octave.md)
- [Wall losses](../experiments/wall-losses-along-late-paths.md)
- [Eyring tail](../experiments/analytical-tail-for-eyring-materials.md)
- [Coupled rooms](../experiments/two-rooms-connected-by-an-opening.md)
