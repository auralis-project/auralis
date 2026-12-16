# API reference

This page is built from the docstrings in the code. It lists the high-level
API first, then the main classes and functions of `auralis.engine`.

## High-level API

See {doc}`python-api` for a guided tour.

```{eval-rst}
.. autoclass:: auralis.Room
   :members: shoebox, from_file, from_model, from_manifest, layers, materials, missing_materials,
      set_material, set_materials, triangles, face_areas, area, layer_areas, bbox,
      is_closed, volume, reverberation_estimate

.. autoclass:: auralis.Material
   :members: porous, from_library, from_entry, from_manifest_entry, entry, manifest_entry

.. autoclass:: auralis.Source
   :members: engine_def

.. autoclass:: auralis.Receiver
   :members: engine_def

.. autoclass:: auralis.Simulation
   :members: from_manifest, mode, manifest, config, estimate, run, sweep

.. autoclass:: auralis.Results
   :members: keys, fs, ir_scale, table, plot, save, load

.. autoclass:: auralis.PairResult
   :members: table, response, save_wav, auralize, plot

.. autoclass:: auralis.Vary
   :members: material, thickness, flow_resistivity, scattering, source_position,
      receiver_position, transition, parse, from_dict

.. autoclass:: auralis.Study
   :members: variants, variant_labels, variant_simulation, estimate, run

.. autoclass:: auralis.StudyResults
   :members: labels, reuse_summary, parameters, values, table, plot, save, load

.. autofunction:: auralis.study.line

.. autofunction:: auralis.study.grid

.. autofunction:: auralis.parameters

.. autofunction:: auralis.auralize

.. autofunction:: auralis.info
```

## Models

See {doc}`models`.

```{eval-rst}
.. autofunction:: auralis.io.load_model

.. autoclass:: auralis.io.Model
   :members: scale, bounds, triangles, face_areas, area_by_layer, check, is_closed,
      volume, to_obj

.. autofunction:: auralis.io.read_model

.. autofunction:: auralis.io.supported_formats

.. autofunction:: auralis.io.write_obj

.. autofunction:: auralis.io.roomgen.generate

.. autofunction:: auralis.io.roomgen.box

.. autofunction:: auralis.io.roomgen.inclined_box

.. autofunction:: auralis.io.roomgen.l_shape

.. autofunction:: auralis.io.roomgen.t_shape

.. autofunction:: auralis.io.roomgen.u_shape

.. autofunction:: auralis.io.roomgen.extruded_polygon
```

## Material library

See {doc}`materials-library`.

```{eval-rst}
.. autofunction:: auralis.materials.get

.. autofunction:: auralis.materials.search

.. autofunction:: auralis.materials.all

.. autofunction:: auralis.materials.categories

.. autofunction:: auralis.materials.libraries

.. autofunction:: auralis.materials.reload

.. autoclass:: auralis.materials.LibraryMaterial
   :members: absorption_full, to_dict

.. autofunction:: auralis.materials.porous_alpha

```

## Simulation modes and parameters

```{eval-rst}
.. autofunction:: auralis.engine.presets.default_settings

.. autofunction:: auralis.engine.presets.engine_settings

.. autofunction:: auralis.engine.acoustics.parameters.pair_parameters

.. autofunction:: auralis.engine.acoustics.parameters.iso3382
```

## Engine: running a simulation

```{eval-rst}
.. autoclass:: auralis.engine.config.BakeConfig
   :no-members:

.. autoclass:: auralis.engine.config.BakeResult
   :no-members:

.. autoclass:: auralis.engine.pipeline.SourceDef
   :no-members:

.. autoclass:: auralis.engine.pipeline.ReceiverDef
   :no-members:

.. autofunction:: auralis.engine.pipeline.bake

.. autofunction:: auralis.engine.pipeline.bake_pair

.. autofunction:: auralis.engine.pipeline.precompute_low_bands

.. autofunction:: auralis.engine.pipeline.source_low_bands

.. autofunction:: auralis.engine.pipeline.ensemble_low_bands

.. autofunction:: auralis.engine.pipeline.wave_plan

.. autofunction:: auralis.engine.pipeline.reciprocal_low_bands

.. autofunction:: auralis.engine.pipeline.estimate_max_time
```

## Scenes and materials

```{eval-rst}
.. autoclass:: auralis.engine.geometry.SceneData
   :members: from_materials

.. autofunction:: auralis.engine.geometry.make_shoebox

.. autofunction:: auralis.engine.geometry.add_box

.. autofunction:: auralis.engine.geometry.box_triangles

.. autofunction:: auralis.engine.acoustics.materials.get_preset

.. autofunction:: auralis.engine.project.build_scene

.. autofunction:: auralis.engine.project.build_config
```

## Wave solver

```{eval-rst}
.. autofunction:: auralis.engine.wave.fdtd.run_low_band

.. autofunction:: auralis.engine.wave.fdtd.voxelize

.. autofunction:: auralis.engine.wave.fdtd.design_crossover

.. autofunction:: auralis.engine.wave.fdtd.fuse_low_high

.. autofunction:: auralis.engine.wave.fdtd.surface_taps
```

## Moving sources

```{eval-rst}
.. autoclass:: auralis.engine.rendering.motion.Trajectory
   :no-members:

.. autoclass:: auralis.engine.rendering.motion.MovingSource
   :no-members:

.. autoclass:: auralis.engine.rendering.motion.MotionConfig
   :no-members:

.. autofunction:: auralis.engine.rendering.motion.render_moving

.. autofunction:: auralis.engine.rendering.motion.render_scene_moving
```

## Outdoor propagation

See {doc}`../engine/outdoor-weather`.

```{eval-rst}
.. autoclass:: auralis.engine.propagation.weather.SoundSpeedProfile
   :no-members:

.. autofunction:: auralis.engine.propagation.weather.linear

.. autofunction:: auralis.engine.propagation.weather.logarithmic

.. autofunction:: auralis.engine.propagation.weather.piecewise_linear

.. autofunction:: auralis.engine.propagation.weather.effective

.. autofunction:: auralis.engine.propagation.weather.linear_fit

.. autofunction:: auralis.engine.propagation.pe.gfpe

.. autoclass:: auralis.engine.propagation.pe.PEResult
   :members: level_re_free_field, level_re_1m

.. autofunction:: auralis.engine.propagation.pe.transfer_function

.. autofunction:: auralis.engine.propagation.pe.ground_admittance

.. autofunction:: auralis.engine.propagation.curved_rays.eigenrays

.. autoclass:: auralis.engine.propagation.curved_rays.Eigenray
   :no-members:

.. autofunction:: auralis.engine.propagation.curved_rays.pressure
```

## Turbulence

See {doc}`../engine/outdoor-turbulence`.

```{eval-rst}
.. autoclass:: auralis.engine.propagation.turbulence.Turbulence
   :no-members:

.. autofunction:: auralis.engine.propagation.turbulence.coherence

.. autofunction:: auralis.engine.propagation.turbulence.spherical_correlation

.. autofunction:: auralis.engine.propagation.turbulence.mean_square_two_path

.. autofunction:: auralis.engine.propagation.turbulence.cross_section

.. autofunction:: auralis.engine.propagation.turbulence.scattered_floor

.. autofunction:: auralis.engine.propagation.turbulence.fluctuation_series

.. autofunction:: auralis.engine.propagation.turbulence.render_fluctuating
```

## Parameters

```{eval-rst}
.. autofunction:: auralis.engine.acoustics.rirmetrics.band_metrics

.. autofunction:: auralis.engine.acoustics.metrics.compute_metrics

.. autofunction:: auralis.engine.acoustics.metrics.format_report
```

## Binaural and Ambisonics

```{eval-rst}
.. autofunction:: auralis.engine.rendering.ambidecode.decoder_filters

.. autofunction:: auralis.engine.rendering.ambidecode.decode

.. autofunction:: auralis.engine.rendering.ambidecode.rotation_matrix

.. autofunction:: auralis.engine.rendering.ir_synthesis.sh_sn3d
```

## Directivity

```{eval-rst}
.. autoclass:: auralis.engine.acoustics.directivity.Directivity
   :no-members:

.. autofunction:: auralis.engine.acoustics.directivity.get_directivity

.. autofunction:: auralis.engine.acoustics.radiator.cabinet_directivity

.. autofunction:: auralis.engine.acoustics.radiator.far_field

.. autofunction:: auralis.engine.acoustics.radiator.sphere_cap_far_field
```

## Audio files

```{eval-rst}
.. autofunction:: auralis.engine.rendering.wavio.read_wav

.. autofunction:: auralis.engine.rendering.wavio.write_wav

.. autofunction:: auralis.engine.rendering.convolve.fft_convolve

.. autofunction:: auralis.engine.rendering.convolve.make_test_signal
```
