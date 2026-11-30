# Corrections to the technical report and changes to the code

Status: 29 November 2026. This file lists what was found when the submitted technical report
(31 August 2026) was rebuilt in code, what the code now corrects, and what is still an assumption.

## 1. How to read this

`cabinsim` now contains one model: the report's own method (sections 3 to 6). Every step cites the
report section it comes from. The corrections in section 2 below are switches in
`src/cabinsim/config/model.yaml` (`corrections:`):

- all switches off: the model reproduces the submitted report (`python -m cabinsim.run --as-submitted`;
  `tests/test_model.py` checks Tables 5, 8 and 9) for V0 and V1. V2 and V3 contain the metamaterial, which is
  always computed (C4, no switch: the report's flat +8 dB is no longer modelled);
- all switches on (default): the corrected result.

`python -m cabinsim.run` prints both, and a ledger that switches the corrections on one at a time.

Source tags in the YAML files: `TASK` = given by the LHT task, `LIT` = literature, `ASM` = assumption
(with the report's AS-number), `FIT` = fitted to the report's own tables because its text does not give
the value. `python -m cabinsim.assumptions` lists every ASM and FIT value.

## 2. Corrections that change the numbers

### C1 Cabin impedance in the receiver equation (+4.9 dB on every level)

Report 3.5 uses `Lp,in = Lp,ext - TL`. The TL of the report is a ratio of intensities (two-medium mass
law), and intensity and pressure are linked by the impedance of the air they travel in: `I = p^2 / (rho c)`.
Outside, `Lp,ext` was turned into a pressure with `Z_outside = 107.8 Pa s/m` (report 3.3). The transmitted
intensity must be turned back into a pressure with `Z_cabin = 330.1 Pa s/m`:

    Lp,in = Lp,ext - TL + 10 log10(Z_cabin / Z_outside) = Lp,ext - TL + 4.86 dB

Check: for a heavy panel the cabin pressure is `p_t / p_i = 2 Z_cabin / (w m'')`, which does not depend on
the outside air at all. The report's own statement "thin cold air is a poor driver of the panel: about 7 dB"
is true for intensity, but in pressure the net gain over sea level is only 20 log10(413 / 330) = 1.9 dB.

### C2 Projected area (-2.5 dB on every level)

Report 3.1 states that the power a face intercepts is proportional to `S cos(theta)`, but 3.5 does not
apply it. A plane wave at theta = 55.6 deg brings `I cos(theta)` per unit wall area:

    Lp,in = Lp,ext + 10 log10(cos theta) - TL + 10 log10(Z_cabin / Z_outside)

(10 log10(cos 55.6 deg) = -2.48 dB.) C1 and C2 together: +2.38 dB.

### C3 Damping-layer mass in the skin leaf (-0.1 to -0.2 dB(A) on V1 to V3)

Table 8 adds a 0.40 kg/m^2 constrained-layer damping layer bonded to the skin, but 6.1 uses
m1 = 6.28 kg/m^2 (bare skin). The code counts it as smeared mass: m1 = 6.68 kg/m^2.

### C4 Metamaterial computed after Langfeldt (2018) instead of the flat +8 dB (V2 +3.8, V3 +2.8 dB(A))

AS-10 adds a flat +8 dB to the TL over 80-200 Hz "from the metamaterial literature", with no source. That
assumption is gone; it is no longer available as an option. The metamaterial is now computed with the
validated models of F. Langfeldt, *Membrane-type acoustic metamaterials for aircraft noise shields*,
dissertation, TU Hamburg 2018 (doi:10.15480/882.1780), in `src/cabinsim/amm.py`:

- **Unit cell (Langfeldt 2.1):** a prestressed rectangular membrane, simply supported at the cell frame, with a
  rigid cylindrical mass at its centre; the membrane modes are coupled to the mass at matching points over its
  footprint. The cell's effective surface mass density m_eff(f) follows from its response to a uniform
  pressure (Eq. 2.71, 2.72). Check (`tests/test_amm.py`): the TL peaks of Langfeldt's measured impedance-tube
  cells (260 and 400 Hz; here 249 and 390 Hz) and of his aircraft noise-shield cell (100 Hz; here 99 Hz).
- **Placement (Langfeldt 3.1):** the metamaterial is a separate layer inside the air gap, as Langfeldt models
  and tests it: skin | blanket | air | MAM layer | air | trim, a transfer-matrix model with the MAM layer as
  [[1, j w m_eff], [0, 1]], the blanket of report Table 6 as an equivalent fluid (Miki 1990), averaged over
  field incidence up to 78 deg. The gain (with minus without the MAM layer) is added to the report's Sharp TL.
- **Design (Langfeldt 4.2.2, all LIT):** his aircraft noise-shield cell: 137 x 117 mm, Orastick polyester film
  92 g/m^2 at 200 N/m prestress, loss factor 0.001, one 50 mm steel mass of 11.6 g per cell, TL peak at
  100 Hz; 0.82 kg/m^2. Assumed (ASM): the cell frame, 0.18 kg/m^2 so that the layer keeps the report's
  1.00 kg/m^2 (Langfeldt's demonstrator grid was heavier), and the layer in the middle of the 74 mm air gap.

Result: +8.1 dB at 100 Hz and +8.5 dB at 125 Hz, but -2.0 dB at 80 Hz, -2.1 dB at 200 Hz and -1 to -2 dB at
25-40 Hz (the cell's own resonances), and up to -4 dB at 0.8-3 kHz (the light membrane splits the air gap;
there the wall is at the 48 dB flanking limit anyway, so the result does not change). V2 is 0.3 dB(A) quieter
than V1 (report: 2.2), and V3 (54.3 dB(A)) is the same as V1 + active trim without the metamaterial
(54.4 dB(A)). Changing the design does not help: a peak tuned to 120-156 Hz (lighter mass), the layer near the
blanket or near the trim, or two layers tuned to 100 and 120 Hz (Langfeldt's demonstrator idea) all give
56.3-56.8 dB(A) for V2. A narrowband TL peak cannot move a broadband level much, and Langfeldt reports the same
limit from his full-scale fuselage test (flanking paths and the spatial excitation reduced the measured gain).

### Result

At the seated ear. "Report" = the printed Table 9; "as submitted" = the code with every
correction off; "corrected" = default.

| Variant | Report dB(A) | As submitted | Corrected dB(A) | Report SIL | Corrected SIL | Corrected NC | Corrected RC |
|---|---|---|---|---|---|---|---|
| V0 bare shell | 67.7 | 67.7 | **70.1** | 54.0 | 56.4 | NC-70 at 500 Hz | 61(R) |
| V1 conventional | 54.9 | 54.8 | **56.8** | 41.9 | 43.8 | NC-60 at 125 Hz | 47(R) |
| V2 + AMM | 52.7 | 54.5 | **56.5** | 41.9 | 43.9 | NC-55 at 250 Hz | 47(N) |
| V3 + active trim | 51.5 | 52.1 | **54.3** | 41.7 | 43.9 | NC-55 at 500 Hz | 47(N) |

"As submitted" is the code with C1-C3 off; since C4 has no off position, V2 and V3 there differ from the printed
report (54.5 and 52.1 against 52.7 and 51.5 dB(A)).

What does not change: the ranking of the variants, the V0 to V1 reduction (13.3 dB(A)), the mass budget
(Table 8) and SIL. What changes with C4: the metamaterial gives 0.3 dB(A) instead of 2.2 (report), and all of
V1 to V3 (2.5 dB(A)) comes from the active trim; V3 is NC-55, not NC-50. The corrected SIL values (43.8-43.9 dB)
are still inside the 41-46 dB that completion centres report (report refs. 4, 5) and below the 48-52 dB VIP
target. The corrected V3 (54.3 dB(A)) is about 24 dB above the 30 dB(A) indoor sleep value.

### Reclined passenger (task A5): computed instead of the flat +2 dB

Task A5 asks how the compartment works for a passenger lying down. The report (AS-9, 6.4) adds a flat
+2 dB to the seated level, because "the head comes closer to the outboard wall and lower". Its wall model
cannot give more: the mass law treats the wall as an infinite plate, whose transmitted field is a plane wave
with the same level everywhere. The code now treats the window wall as the finite 3.0 x 2.3 m panel it is
(`src/cabinsim/receiver.py`) and computes the level change from the seated to the lying ear in every band:

- up to 2 kHz, the Rayleigh integral of a baffled plane radiator (Fahy and Gardonio 2007, ch. 3). The wall
  moves with the forced waves of a diffuse incident field (field incidence up to 78 deg, the assumption
  behind the report's field-incidence TL), all with the same amplitude (mass-controlled wall);
- above 2 kHz, the energy limit: the wall radiates as incoherent Lambert elements and the level follows the
  solid angle the wall subtends at the ear. The Rayleigh result agrees with it within 0.2 dB from 1.6 to 4 kHz.

Only the difference between the two ears is used; the seated level stays as in section 2. The same change
is applied to every variant, and the active trim is assumed to keep its 7 dB at the lying head (ASM).

Ear positions (ASM, `compartment.yaml`): seated [0.5, 1.4, 1.2] m, read from the head in task Figure 1 at
seated head height; lying [0.3, 0.8, 0.65] m, following report AS-9 and 6.4 (the head comes closer to the
outboard wall and lower). 0.8 m from the window wall is the distance at which the computed change matches
the report's +2 dB, so the lying position is chosen to be consistent with the report; the task does not
draw a lying layout.

| Variant | Seated dB(A) | Lying dB(A) | Change | Seated NC | Lying NC |
|---|---|---|---|---|---|
| V0 bare shell | 70.1 | 72.2 | +2.1 | NC-70 | above NC-70 |
| V1 conventional | 56.8 | 58.8 | +1.9 | NC-60 | NC-60 |
| V2 + AMM | 56.5 | 58.6 | +2.0 | NC-55 | NC-60 |
| V3 + active trim | 54.3 | 56.4 | +2.1 | NC-55 | NC-55 |

The change is now computed per band (+1.3 to +2.2 dB) instead of assumed. It depends on where the head is,
mainly on its distance from the window wall:

| Lying head | Ear [x, y, z] (m) | Change per band (dB) | Change in dB(A), V0 | V3 lying dB(A) |
|---|---|---|---|---|
| bed along x, head aft, as far from the wall as seated | [0.3, 1.4, 0.65] | -0.8 to -0.4 | -0.5 | 53.8 |
| bed along x, head forward | [2.4, 1.4, 0.65] | -0.2 to 0.0 | -0.1 | 54.2 |
| reclined chair, not flat | [0.2, 1.4, 0.9] | -0.8 to -0.5 | -0.5 | 53.8 |
| head 1.0 m from the wall | [0.3, 1.0, 0.65] | +0.5 to +1.2 | +1.1 | 55.4 |
| head 0.8 m from the wall (default) | [0.3, 0.8, 0.65] | +1.3 to +2.2 | +2.1 | 56.4 |
| head 0.5 m from the wall | [0.3, 0.5, 0.65] | +2.5 to +4.0 | +3.9 | 58.2 |

The report's +2 dB holds if the head comes to about 0.8 m from the window wall; if it stays 1.4 m away
(bed along x as Figure 1's furniture suggests), lying is 0.5 dB quieter than seated. The +2 dB also relies
on the seated ear at 1.4 m (Figure 1): with AS-9's 1.0 m the change to the same lying ear is only +0.3 dB.
For sleep, V3 lying is 54-58 dB(A) in every case, 24-28 dB above the 30 dB(A) indoor value, so the
conclusion of report 6.4 holds.
Not included: resonant (bay mode) radiation of the panels, the shielding of the seat back, and reflections
(excluded by the task).

## 3. Report numbers that do not follow from its own method

These are fixed simply by computing them from the spectra.

| Where | Report says | Computed | Why |
|---|---|---|---|
| AS-9, Table 9 and 6.4, reclined position | seated + 2 dB: V1 56.9 dB(A), NC-55; V3 53.5 dB(A) | as submitted, lying: V1 56.7 dB(A), NC-60 | The +2 dB is a flat assumption; the code computes the change (section 2, "Reclined passenger") and, with the lying head 0.8 m from the wall, gets the report's dB(A). V1 lying is NC-60, not NC-55: V1 seated has only 1.2 dB margin at 125 Hz |
| Table 9, V3 SIL | 41.7 (V2: 41.9) | equal to V2 | The active trim works at 50-250 Hz; SIL uses the 500 Hz to 4 kHz octaves |
| Table 9 and section 4, V0 RC | 59(N), "pleasant frequency mix" | 59(R) | By the rule the report itself uses in 6.3, the 500 Hz octave (with the 690 Hz fan tone) is 5.6 dB above the reference line: rumble, not neutral |
| Table 9, V2 and V3 RC | 45(R) | 44(N) as submitted | No octave at or below 500 Hz is more than 5 dB above the line; the report's own Figure 5 shows the same |
| Section 3.4, modal density | "fewer than one [mode] below 200 Hz" | about 92 | With the report's n(f) = 0.46 modes/Hz. The intended point is probably the bay: no bay mode below f11 = 335 Hz |
| Table 9, loudness | 18.5 / 10.5 / 9.5 / 8.5 sone | 18.7 / 9.5 / 8.3 / 7.3 (as submitted) | The report used a simplified Zwicker sum (about +-20 %), although Table 3 cites ISO 532-1. The code uses ISO 532-1 (mosqito), free field |

Note on "RC Mark II": the R / N / H tags with the +5 dB (low frequency) and +3 dB (high frequency) rules,
which the report applies, are the rules of the original RC method. RC Mark II (ANSI/ASA S12.2) judges the
spectral balance with a quality-assessment index. The code applies the rule the report states and calls
the rating "RC".

## 4. Report text and references (no effect on the numbers)

- Section 7.3 is cited three times (Table 2 AS-3, Table 3, section 5) for "what absorption is worth once
  reflections are allowed", but there is no such section: that content is missing. Section 7 is the test flight.
- Other broken references: "Section 7.4" (the metrics discussion is 6.2 and 6.3), "Section 10" for the
  active measures (it is 9), "Sections 6.4 and 6.5" (there is no 6.5), table numbers jump from 9 to 11,
  Table 11 cites "the 6.3 model" (there is no room model).
- Reference [20]: the indoor sleep value of about 30 dB(A) comes from the WHO Guidelines for Community
  Noise (1999). The 2018 Environmental Noise Guidelines for the European Region give outdoor night levels
  per source, not an indoor bedroom value.
- Section 9: "the 63 and 124 Hz residual" should read the 63 and 125 Hz octaves.
- AS-9 places the ear 1.0 m from the wall. In task Figure 1 the passenger's head is drawn roughly 1.4 m
  from the window wall. The seated level has no distance term (open point O4); the ear positions are used
  only for the reclined comparison, which takes the figure's 1.4 m.
- Section 6.4 says the reclined head comes closer to the outboard wall. In task Figure 1 the seat is on the
  aisle side and converts to a bed along x, so the head does not come closer to the window wall.

## 5. Open points: assumptions that remain

| No. | Point | What the code does |
|---|---|---|
| O1 | Critical band of the orthotropic skin. The report uses the cabin sound speed (2336-2764 Hz). For waves from outside the lowest trace-matching frequency uses the outside sound speed (1716-2030 Hz); at the actual 55.6 deg incidence trace matching is at 2521-2983 Hz | Keeps the report's band: it lies between the two, so it is not clearly wrong |
| O2 | The coincidence plateau is 7.1 dB below the mass law, and above it TL rises 14.8 dB/octave. Neither number is in the report text | Fitted to report Table 5 (tag FIT). Sharp/Cremer theory gives 9 dB/octave above coincidence; only V0 above 1 kHz depends on it |
| O3 | Metamaterial: +8 dB over 80-200 Hz "from the metamaterial literature" (AS-10, no specific source) | Settled by C4: computed after Langfeldt (2018) with his aircraft cell design. What stays assumed: the cell frame mass (0.18 kg/m^2, to keep the report's 1.00 kg/m^2) and the layer's position in the gap (middle; near the blanket or the trim changes V2 by 0.3 dB(A)) |
| O4 | Receiver: the panel's near field is assumed to saturate, so the geometric term 10 log10(S / 2 pi r^2) (+0.4 dB at 1 m by the report's formula) is left out | As the report |
| O5 | Source: acoustic efficiency 1e-5 and cruise thrust 55 kN have no source (AS-5). Every level moves one to one with 10 log10(eta F) | As the report, tagged ASM |
| O6 | Flanking limit 48 dB (AS-8), fuel 3.5 %/h (5.3), active trim 7 dB over 50-250 Hz (AS-10, inside Misol 2019's measured 6.3-7.7 dB) | As the report |
| O7 | Coordinates: +x forward (the passenger in task Figure 1 faces +x), +y inboard from the window wall, +z up; the engine is 10 m aft, 8.5 m outboard, 3.5 m below the floor | Used everywhere (the old code had x positive aft from the fan face) |

## 6. Changes to the code (29 November 2026)

Removed, because they are not part of the report's method:

- the transfer-matrix sidewall model (curved, pressurised skin; blanket; finite-panel radiation), the
  structure-borne bridge path, the window path, the turbulent boundary layer, the fuselage projection, the
  reverberant cabin, the constrained-layer damping model, the shunted piezo patches, the FxLMS simulations
  (active trim panel and the V3.1 headrest ANC), the FDTD, the heat map, the sensitivity study, the COMSOL
  coupons, the formula checks, and the demo pages that used them;
- variant V3.1 (headrest ANC). V3 is the active trim panel as in the report;
- the flat reclined offset (AS-9: seated + 2 dB). The reclined case is now computed (`receiver.py`, section 2)
  and shown once: a table and one figure, not in every figure.

Why the old "report scenario" gave about 81 dB(A) for V0 instead of 67.7: it only switched off four
features and kept the transfer-matrix model. Its curved, pressurised skin has membrane resonances between
150 and 400 Hz (TL 6.8 dB in the 315 Hz band at the report's angle), the opposite of the report's curvature
stiffening, which added about 6.4 dB(A); the old engine position and the sum over a 10 m cabin section,
together with C1, made up the rest.

Added:

- `receiver.py`: the reclined passenger (task A5) from the finite window wall (section 2);
- `amm.py`: the metamaterial computed after Langfeldt (2018) (C4); the report's flat +8 dB and its settings
  (`amm_gain`, `amm_band`) are removed;
- layer types in `materials.yaml` (`skin_layer`, `absorber`, `trim`, `metamaterial`, `active`), each with only
  the properties the model uses: the blanket, the metamaterial and the active trim now carry their own data
  (they were global settings), and a layer acts because it is in the variant (the `amm` and `active_control`
  flags of the variants are gone). The app has one table per type and the skin's properties.

Fixed:

- loudness was `nan` everywhere (the mosqito package was missing); it is now a dependency;
- the old pipeline crashed when only V0 was selected;
- bands now run from 25 Hz to 10 kHz (were 50 Hz to 5 kHz, so the 8 kHz octave was missing from NC);
  exact band centres are base ten as in IEC 61260-1:2014 (the report used base two: 0.1 dB difference);
- the coordinate system follows the task;
- every input carries a TASK, LIT, ASM or FIT tag.
