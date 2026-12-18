# BRAS measurements

## Rooms

![Mean error by room and door angle](../figures/room-errors.svg)

One just noticeable difference (JND) is about the smallest change a listener
can hear. Lower errors are better.

| Room | Mean error | Within 1 JND |
| --- | ---: | ---: |
| CR2 seminar room | 1.14 JND | 62% |
| CR3 chamber music hall | 1.50 JND | 41% |
| CR4 auditorium | 1.84 JND | 34% |
| CR1 coupled rooms, door at 30.4° | 2.81 JND | 27% |
| CR1 coupled rooms, door at 4.1° | 3.75 JND | 22% |

These averages cover source and receiver pairs and octave bands.
One JND here is 5% for T30, 1 dB for C50 and level, or 10 ms for centre time.
The [Treble comparison](bras-repeat.md) uses a separate protocol.

## Objects

Correlation with the measured change in level from 160 Hz to 2 kHz.
Higher values indicate a closer match in spectral shape.

| Scene | Quantity | Correlation |
| --- | --- | ---: |
| RS1 absorbing floor | Difference from rigid floor | 0.825 |
| RS1 diffuser | Difference from rigid floor | 0.826 |
| RS5 screen | Third-octave insertion loss | 0.913 |
| RS6 solid body | Third-octave insertion loss | 0.888 |
| RS7 rows of seats | Third-octave insertion loss | 0.901 |

## Binaural responses

![Frequency error for the two ears in CR2, CR3 and CR4](../figures/binaural/spectra.png)

With the measured FABIAN head, average errors mostly stay within ±3 dB from
250 Hz to 8 kHz. At 12.5 and 16 kHz, the full response is 4 to 10 dB too loud.

[BRAS scenes and commands](https://github.com/auralis-project/auralis/tree/main/BRAS)
