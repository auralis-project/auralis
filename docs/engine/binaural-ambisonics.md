# Binaural output and Ambisonics

Choose the output for the way you plan to listen.

| Playback | Output |
| --- | --- |
| Headphones, fixed orientation | Binaural audio has one signal per ear. |
| Head tracking or a speaker array | Ambisonics lets you rotate and decode the sound field later. |

A head-related transfer function (HRTF) describes how your head and ears
filter sounds from each direction. Auralis can use a simple model or the
measured FABIAN head.

[Listen to a room](../user-guide/listening.md) ·
[Compare with measured ear signals](../validation/bras-results.md#binaural-responses)

## Decode an Ambisonics response

Auralis uses ACN channel order and SN3D normalisation.
An order `n` response has `(n + 1) ** 2` channels. This example uses order 2.

```python
from auralis.engine.rendering.ambidecode import decode, decoder_filters

filters, latency = decoder_filters(2, pair.fs)
stereo = decode(pair.ambisonic, filters)[latency:]
```

```{eval-rst}
.. autofunction:: auralis.engine.rendering.ambidecode.decoder_filters

.. autofunction:: auralis.engine.rendering.ambidecode.decode
```

## Rotate the sound field

```{eval-rst}
.. autofunction:: auralis.engine.rendering.ambidecode.rotation_matrix

.. autofunction:: auralis.engine.rendering.ir_synthesis.sh_sn3d
```
