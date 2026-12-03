# Vibration Trend Classification

Entry for the [Vibration Trend Classification](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty on make.fun.

[![make.fun](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## What it does

`main.py` reads one JSON line `{"timestamps": [...], "values": [...]}` (4–30,000
readings, days in [0, 3650]) and writes one JSON line `{"label", "onset_time"}`:

| Label | Meaning |
| --- | --- |
| `sustained_rise` | Values keep rising from an onset and do not return |
| `step_stable` | A sustained level shift that then stays flat |
| `spike_recovery` | A sharp burst that returns to baseline |
| `no_change` | No confirmed change |
| `insufficient_data` | Too few active readings / too short a span / tail-only departure |

Standard library only — no dependencies.

## How it works

1. **Active-run extraction.** Floor/idle readings (values at ~0.01x the mode, or
   long identical runs) are excluded from counting and from the trend analysis,
   but *leading* and *trailing* floor runs are kept so the timestamp span is
   not shortened.
2. **Insufficient-data rules (A/B/C).** Fewer than 15 active readings, an active
   span under 14 days, or a clear departure only in the last few readings
   → `insufficient_data`.
3. **Spike check.** A ≥1.8x burst over baseline that is followed by a return to
   near-baseline within ~14 days → `spike_recovery`.
4. **Level-change gate.** A bin-median split search (change-point in level and
   spread, robust to glitches) must find a split with a ≥1.5x level shift.
5. **Onset.** A forward scan from the early baseline: the first reading whose
   next readings stay above baseline ×1.3 (threshold set from the baseline's own
   variability) — strict pass first, relaxed pass if the gate already confirmed
   a change. Onset is the midpoint of the bracketing gap.
6. **Shape.** Post-onset quarters decide rise vs step: a still-rising final
   quarter means `sustained_rise`, a plateau means `step_stable`.

## Usage

```bash
python3 main.py <input.json> <output.json>
```

Reads `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when run through the
make.fun kit (`main.py` is invoked with input/output paths by the harness).

## Test evidence

- **8/8 provided dev examples pass** the kit's official checker
  (`examples/reference/checker/main.ts`), including correct labels and
  onsets within the ±4-day tolerance.
- **13/16 self-built synthetic cases pass** (all 5 labels covered: flat,
  drift, bimodal, linear/slow/early/late rises, 2x/1.25x/ramp/small-base
  steps, 3x/15x spikes, too-few/too-short/tail-only insufficient data).
  The 3 misses are slow-rise onsets that land 6–12 days late — the label is
  right in each; the scan threshold is deliberately kept high because the
  dev examples show pre-onset drift of similar size, so a lower threshold
  fires early on real generator output.

## License

MIT — see [LICENSE](LICENSE).
