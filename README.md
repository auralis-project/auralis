<p align="center">
  <img src="figures/logo.svg" alt="Auralis" width="100%">
</p>

<p align="center">
  <a href="https://auralis.readthedocs.io/en/latest/">
    <img alt="Documentation"
      src="https://img.shields.io/badge/Documentation-FFC837?style=for-the-badge">
  </a>
  <a href="https://auralis.readthedocs.io/en/latest/scripting/mcp.html">
    <img alt="MCP server"
      src="https://img.shields.io/badge/MCP_server-275EAA?style=for-the-badge">
  </a>
  <a href="examples/notebooks/">
    <img alt="Notebooks"
      src="https://img.shields.io/badge/Notebooks-6946A5?style=for-the-badge">
  </a>
</p>

Auralis turns 3D models of rooms and outdoor spaces into impulse responses and binaural audio.
It combines wave simulation at low frequencies with ray tracing at high frequencies.

## Auralis vs. Treble on BRAS

| Measurement reference | Auralis wins | Treble wins | Unresolved |
| --- | :---: | :---: | :---: |
| Measured curves in Treble’s published plots | ![50 / 50][plots] | 0 | 0 |
| Original BRAS recordings | ![48 / 50][recordings] | 1 | 1 |

[plots]: https://img.shields.io/badge/50%20%2F%2050-087779?style=flat-square
[recordings]: https://img.shields.io/badge/48%20%2F%2050-087779?style=flat-square

Both rows score the same predictions across seven BRAS scenes. Settings vary by study.
Some differences are smaller than the uncertainty in reading the plots.

[Results and methods](docs/validation/bras-repeat.md) ·
[Reproduce the scores](benchmarks/README.md)

## Listen on headphones

https://github.com/user-attachments/assets/4221f0a3-0ed5-4bc7-96c5-0cf7b4e9dc60

*Mozart’s Symphony No. 40 at the Musikverein in Vienna rendered by Auralis.
Odeon A/S supplied the model and the Technical University of Denmark’s anechoic recordings.*

## Install

Auralis supports Linux only. Use Python 3.9 or later and a C++17 compiler.

```bash
git clone https://github.com/auralis-project/auralis.git
cd auralis
python -m pip install -e .
```

[Linux CPU wheel](https://github.com/auralis-project/auralis/releases) ·
[Installation guide](https://auralis.readthedocs.io/en/latest/getting-started/installation.html) ·
[Changelog](CHANGELOG.md)

<details>
<summary>Licences and credits</summary>

- Auralis code and pyroomacoustics material tables (EPFL-LCAV, after Vorländer) use
  the [MIT licence](LICENSE).
- [BRAS models, materials and positions](BRAS/LICENSE.md) from TU Berlin use CC BY-SA 4.0.
- The FABIAN head from TU Berlin uses CC BY 4.0. Renders that use it include the credit.
- Odeon models, materials and recordings require an Odeon licence for local research.
  The repository excludes these files and the FABIAN head.

[Data and licences](https://auralis.readthedocs.io/en/latest/reference/data-licences.html)

</details>
