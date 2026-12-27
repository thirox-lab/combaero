# Blind prediction: Emidio's hot effusion plates

Written on 27 December 2026, before anyone here saw a measured value. A joint
test with the kitoki project, which prepared `conditions.csv`, has read the
measurements, and has sent no result or hint. Its CFD of the same plates is not
blind.

- `predict.py`: the model, its assumptions and its variants; run it to
  reproduce `prediction.csv`.
- `conditions.csv`: the inputs, with their source in line 1.
- `prediction.csv`: eta = (T_hot - T_wall) / (T_hot - T_cold) on both faces at
  the middle and the end of the perforated length, hole mass flux and Cd. The
  rig's camera saw the cold face: **score `eta_cold_face`**.

**The prediction is the variant `default`.** The others are labelled and were
committed with it; none may be picked after the comparison.

## Cold face, middle / end

| case | default | best_judgement |
|---|---|---|
| G2_AT2 | 0.80 / 0.81 | 0.75 / 0.78 |
| G2_AT3 | 0.86 / 0.87 | 0.84 / 0.87 |
| G2_AT4 | 0.89 / 0.90 | 0.88 / 0.90 |
| G2_AT5 | 0.90 / 0.91 | 0.87 / 0.90 |
| G1_AT4 | 0.81 / 0.81 | 0.79 / 0.82 |
| G1_AT5 | 0.83 / 0.84 | 0.79 / 0.82 |
| G3_AT4 | 0.93 / 0.94 | 0.92 / 0.94 |
| G3_AT5 | 0.94 / 0.95 | 0.92 / 0.94 |

## What we expect to be wrong, said beforehand

- **Too high everywhere.** On the DLR plates (Behrendt et al. 2008) the default
  was 0.13 to 0.24 too high, mostly because jets raise the gas-side coefficient
  and the element has no closure for that. `best_judgement_augmented` multiplies
  it by the 1.5 that rig needed: 0.67 to 0.89 at the middle. If one variant is
  near, we expect it to be this one.
- **Too much coolant.** The holes pass 1.3 to 1.7 times the printed M, as on the
  DLR plates (Cd 0.78 to 0.80 for the 0.48 to 0.60 that dP and M imply). Below
  Re 1e4 and at 30 degrees the hole correlation is outside its range.
- **The rise along the plate** comes only from the coolant diluting the gas of
  the assumed 20 d channel. A real film would add to it, a taller channel take
  from it (`unmixed_hot_gas`: none).
- The film variant is outside its correlation's data (M up to 2.5) at every condition.

## Notes

- One panel per hole row. Three rows per panel move eta by 0.005 at most, one
  panel for the whole plate by 0.03 to 0.05.
- `second_law_ok` is `no` for one variant of one case (`duct_fed_static_drive`,
  G3_AT4): over half the cold flow leaves through the holes, and the station
  model recovers slightly too much pressure (sigma -1e-4).
- AT5's printed hot flux, 12, does not fit its own dP; `*_G_hot_alt` uses 9.8,
  kitoki's inference.
