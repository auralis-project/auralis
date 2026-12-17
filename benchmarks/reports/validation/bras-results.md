# Measured rooms and objects

The seminar room has the smallest average error. The coupled rooms are
hardest to predict, especially when the door is nearly closed.

## Rooms (CR scenes)

![Mean errors range from 1.14 JND in CR2 to 3.75 in CR1.](../../../docs/figures/room-errors.svg)

One just noticeable difference (JND) is roughly the smallest change a
listener can hear. **Lower is better.** These standard runs use a different
protocol from the [Treble comparison](bras-repeat.md).

<details class="report">
<summary>Errors by room and frequency band</summary>

Each room result is the mean error over the source and receiver pairs and the
octave bands, in just noticeable differences (JND):

| Parameter | One JND |
|---|---|
| T30 | 5 % |
| C50 | 1 dB |
| Ts | 10 ms |
| Level per band | 1 dB |

A value of 1 JND means the error is just at the limit of what a listener can
hear. The parameters are computed on the omnidirectional response, like the
omni microphone of BRAS, in true octave bands.

| Scene | Room | Mean error | Share within 1 JND |
|---|---|---|---|
| CR2 | Seminar room | 1.14 JND | 62 % |
| CR3 | Chamber music hall | 1.50 JND | 41 % |
| CR4 | Auditorium | 1.84 JND | 34 % |
| CR1 | Coupled rooms, door at 30.4° | 2.81 JND | 27 % |
| CR1 | Coupled rooms, door at 4.1° | 3.75 JND | 22 % |

What is known about the remaining errors:

- **CR3 and CR4:** the simulated T30 is 10 to 16 % too long between 250 Hz
  and 2 kHz. The BRAS "fitted" materials were tuned with the Eyring formula,
  which assumes a diffuse field. With little scattering on the walls, the real
  decay depends on scattering that the data does not describe. Auralis does not
  add scattering to hide this.
- **All rooms, 2 kHz:** the level is 3 dB too high. The source data sheet and
  the direct sound of the room sessions do not agree at 2 kHz. Auralis keeps
  the data sheet.
- **CR1:** the coupling between the two rooms is right when the grid resolves
  it. The low end of the reverberant room is too long, for the same reason as
  CR3 and CR4. The decay of the laboratory is too slow because the BRAS model
  puts its equipment boxes 1 to 7 cm from the walls. 12 % of the laboratory's
  surface sits in these narrow gaps, where rays rarely go. The BRAS absorption
  was fitted with Eyring's formula over the whole area. Details:
  `BRAS/CR1/README.md`.

### The top octave

The 8 kHz analysis octave has its upper transition around
11.3 kHz. The top synthesis band extends to Nyquist. A low-pass
filter at 11314 Hz changes C50 and centre time by different
amounts in those bands. The table gives the range over all ten
CR2 dodecahedron recordings at 44100 Hz.

| Band | Decrease in C50 | Increase in Ts |
|---|---:|---:|
| Analysis octave | 0.10 to 0.31 dB | 1.1 to 2.4 ms |
| Synthesis band | 1.96 to 2.83 dB | 15.5 to 20.9 ms |

To repeat the check, set `BRAS_CR2_WAV` to an original mono CR2
dodecahedron WAV and run
`python -m pytest tests/test_bras_data_checks.py -k cr2_8k -s`.
The [published room curves](bras-comparison.md) for CR2 and
CR4 use third octaves up to 4 kHz.

</details>

## Scenes with one object (RS scenes)

A screen, a solid body and rows of seats change the sound reaching the microphone.
Insertion loss measures that change against the free field.
Correlation is highest for the screen in third octaves (**0.913**).

<details class="report">
<summary>Insertion loss and microphone positions</summary>

These scenes have a single condition. The metric is the **insertion loss**:
the response with the object against the free-field response. It removes the
response and the directivity of the loudspeaker. Auralis reports the Pearson
correlation with the measurement from 160 Hz to 2 kHz, in third-octave bands
and raw.

| Scene | Content | Insertion loss, third octaves | Raw transfer function |
|---|---|---|---|
| RS7 | Rows of seats (seat dip) | 0.901 | 0.770 |
| RS6 | A finite body (diffraction) | 0.888 | 0.671 |
| RS5 | A screen edge (hybrid wave and UTD) | 0.913 | 0.642 |

The loudspeaker of these scenes is a Genelec 8020. Below its 3 kHz crossover
only its woofer radiates, so the wave solver puts the source at the woofer.
The position comes from the maker's drawing: 44 mm below the BRAS reference
point. With the source at the reference point, the scores are 0.890 (RS7),
0.836 (RS6) and, for RS5, 0.71 in raw insertion loss (0.76 at the woofer).

</details>

## Reflection from a plane (RS1)

Replacing the rigid floor changes the spectrum. The correlation with the
measured change is **0.825** for the absorber and **0.826** for the diffuser.

<details class="report">
<summary>Floor states and input geometry</summary>

RS1 compares a rigid floor with an absorbing floor and with a diffuser. The
metric is the correlation of the transfer function differences between two
states.

| Difference | Correlation |
|---|---|
| Rigid against absorbing | 0.825 |
| Rigid against diffuser | 0.826 |

These numbers use the anisotropic wall correction, like the other open scenes,
on a converged grid. Two input details decide the diffuser score. With them
wrong, it drops to 0.263:

- In the diffuser state, BRAS raised every loudspeaker and microphone by
  240 mm, the height of the slats. Its diagrams and model show it, and the
  measured reflection arrives at the time the raised geometry predicts. The
  SOFA files mix up the heights of the three states and give those of the rigid
  floor.
- The source is the woofer of the loudspeaker, 44 mm below the BRAS reference
  point, as in RS5 to RS7. The loudspeakers of RS1 are tilted, so this changes
  the path difference between the direct sound and the reflection by about 2 cm.

Both come from the BRAS description and the maker's drawing, not from the
measured responses. Details: `BRAS/RS1/README.md`.

See [Reflection from a plane](plane-reflection.md) for the microphone identification and the
comparison with the two published difference plots. See [RS1 individual spectra](plane-spectra.md)
for the 11 individual spectra and the measured loudspeaker response.
The [RS1 on a common wave grid](plane-scattering.md) study checks a common wave grid on all 29 recordings.

</details>
