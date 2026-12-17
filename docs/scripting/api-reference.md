# Engine functions

```{list-table}
:header-rows: 1

* - Module
  - Functions
* - [Simulation](engine-api.md)
  - {py:func}`~auralis.engine.pipeline.bake`,
    {py:func}`~auralis.engine.pipeline.bake_pair`,
    {py:func}`~auralis.engine.pipeline.precompute_low_bands`
* - [Scenes](engine-api.md#scenedata)
  - {py:func}`~auralis.engine.geometry.make_shoebox`,
    {py:func}`~auralis.engine.geometry.add_box`,
    {py:func}`~auralis.engine.project.build_scene`
* - [Wave solver](../engine/wave-solver.md)
  - {py:func}`~auralis.engine.wave.fdtd.run_low_band`,
    {py:func}`~auralis.engine.wave.fdtd.voxelize`
* - [Crossover](../engine/hybrid.md)
  - {py:func}`~auralis.engine.wave.fdtd.design_crossover`,
    {py:func}`~auralis.engine.wave.fdtd.fuse_low_high`
* - [Ray tracing](../engine/geometrical-solver.md)
  - {py:func}`~auralis.engine.geometrical.ism.compute_image_sources`,
    {py:func}`~auralis.engine.geometrical.diffraction.compute_diffraction`,
    {py:func}`~auralis.engine.geometrical.diffraction.compute_double_diffraction`
* - [Directivity](../engine/directivity-from-geometry.md)
  - {py:func}`~auralis.engine.acoustics.directivity.get_directivity`,
    {py:func}`~auralis.engine.acoustics.radiator.cabinet_directivity`
* - [Motion](../engine/moving-sources.md)
  - {py:func}`~auralis.engine.rendering.motion.render_moving`,
    {py:func}`~auralis.engine.rendering.motion.render_scene_moving`
* - [Spatial audio](../engine/binaural-ambisonics.md)
  - {py:func}`~auralis.engine.rendering.ambidecode.decoder_filters`,
    {py:func}`~auralis.engine.rendering.ambidecode.decode`,
    {py:func}`~auralis.engine.rendering.ambidecode.rotation_matrix`
* - [Outdoor sound](../engine/outdoor-ground.md)
  - {py:func}`~auralis.engine.propagation.ground.ground_spec`,
    {py:func}`~auralis.engine.propagation.pe.ground_admittance`
* - [Weather](../engine/outdoor-weather.md)
  - {py:func}`~auralis.engine.propagation.weather.effective`,
    {py:func}`~auralis.engine.propagation.pe.gfpe`,
    {py:func}`~auralis.engine.propagation.curved_rays.eigenrays`
* - [Turbulence](../engine/outdoor-turbulence.md)
  - {py:func}`~auralis.engine.propagation.turbulence.coherence`,
    {py:func}`~auralis.engine.propagation.turbulence.scattered_floor`
```

```{toctree}
:hidden:
:maxdepth: 1

Bake and scene setup <engine-api>
```

## Presets

```{eval-rst}
.. autofunction:: auralis.engine.presets.default_settings

.. autofunction:: auralis.engine.presets.engine_settings
```

## Acoustic parameters

```{eval-rst}
.. autofunction:: auralis.engine.acoustics.parameters.pair_parameters

.. autofunction:: auralis.engine.acoustics.parameters.iso3382

.. autofunction:: auralis.engine.acoustics.rirmetrics.band_metrics

.. autofunction:: auralis.engine.acoustics.metrics.compute_metrics

.. autofunction:: auralis.engine.acoustics.metrics.format_report
```

## Audio files

```{eval-rst}
.. autofunction:: auralis.engine.rendering.wavio.read_wav

.. autofunction:: auralis.engine.rendering.wavio.write_wav

.. autofunction:: auralis.engine.rendering.convolve.fft_convolve

.. autofunction:: auralis.engine.rendering.convolve.make_test_signal
```
