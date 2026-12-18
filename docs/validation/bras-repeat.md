# Treble comparison

Auralis was closer to the published measurement curves in **50 of 50** tests.
Against the original BRAS recordings, Auralis led in **48**, Treble in **one**
and **one** was unresolved.

| Tests | Auralis leads on published curves | Auralis leads on recordings |
| --- | ---: | ---: |
| Object spectra | 26/26 | 25/26 |
| Coupled rooms | 8/8 | 8/8 |
| Seminar room | 8/8 | 8/8 |
| Auditorium | 8/8 | 7/8 |
| **Total** | **50/50** | **48/50** |

## Scope

The tests use different scene settings. Some BRAS materials include estimates
from measured decay times. No single preset produced all 50 results.

The room scores for CR2 and CR4 average errors over 112 ray seeds.
Some leads are smaller than the uncertainty in reading a plot.
On recordings, Treble led on centre-time variation in CR4. The RS5 screen
comparison was too close to call.

## Check the scores

Run this from the repository root to read the saved tables.

```bash
python -m benchmarks.treble.bras_coverage
```

[Methods and inputs][reports]

[reports]: https://github.com/auralis-project/auralis/tree/main/benchmarks/reports/validation
