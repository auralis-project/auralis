# Physical checks

```bash
auralis validate --suite all -o first.json
auralis validate --engine gpu --previous first.json -o next.json
```

The report gives numerical errors. A positive delta means a larger error.
A missing dataset is skipped. A failed calculation gives exit code 1.

Use `--suite` to run a single check.

| Suite | Comparison |
|---|---|
| free | Direct path gain, delay and phase |
| sphere | Boundary elements against the rigid sphere solution |
| cylinder | Infinite cylinder series against an independent line source model |
| wedge | UTD jump at the shadow boundary |
| shoebox | Six reflection times and gains |
| piston | Discretised disc pattern against the Bessel solution |
| doppler | Pitch of a moving source |
| reciprocity | Exchange of source and receiver in a rigid room |

GPU mode uses CUDA for rays and PyTorch for sphere scattering.
The analytical checks run on CPU.

```bash
auralis validate --suite hutubs --hutubs measured.sofa --prediction simulated.sofa
auralis validate --suite bras --bras measured.wav simulated.wav
```

HUTUBS expects matching ear order and source distance. Provide all
measured directions within 0.01 degrees. Omit the prediction for a
rigid sphere with two flush microphones. BRAS compares T30, EDT and C80 on
channel zero of a matching pair. Neither dataset is bundled.

Device errors use 125 Hz steps from 250 Hz to below 7750 Hz.
Delay comes from the interaural phase slope below 1250 Hz.

To render all ten pairs in the seminar room, run from the repository root.

```bash
auralis validate --suite bras --engine gpu \
  --bras-room BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json BRAS/CR2/reference_run/report.csv
```

This compares the new T30, EDT, C50 and centre time against the measured octave columns.
