# Changelog

## 0.2.0

- Add rigid sphere and BEM device models, DRTF filters and SOFA support.
- Extend Ambisonic wave probes to order 10.
- Add adaptive acoustic fields, dynamic scenes and microphone electronics.
- Support multisource GPU streaming and hybrid decoding in `AcousticSensor`.
- Expand physical validation with BRAS and HUTUBS.
- Simplify documentation navigation and API parameter tables.

Linux only. The x86_64 wheel includes the CPU library. Build from source for CUDA.

## 0.1.0

First public release of Auralis.

- Simulate rooms and outdoor spaces with a hybrid wave and ray solver.
- Render impulse responses, binaural audio and Ambisonics.
- Run simulations from Python, the `auralis` command or the MCP server.
- Install the Linux x86_64 CPU wheel from GitHub Releases or build from source for CUDA.

On BRAS, Auralis was closer than Treble to the published measurement curves in
50 of 50 tests. With the original recordings, Auralis led in 48 tests, Treble
led in one and one was unresolved. Settings varied by study.

[Installation](https://auralis.readthedocs.io/en/latest/getting-started/installation.html) ·
[BRAS comparison](https://auralis.readthedocs.io/en/latest/validation/bras-repeat.html)
