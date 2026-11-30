# Project guide

A plain-language tour of `cabinsim`: what it computes, one calculation followed by hand from the engine to
the passenger's ear, how to change inputs (also on site in Hamburg), and the questions the jury is likely
to ask. The method is the one of our technical report; the corrections we made after submission are in
[`CORRECTIONS.md`](CORRECTIONS.md).

## 1. What the model does

The task: a VIP compartment of 3.0 × 2.0 × 2.3 m on a twin-engine long-haul wide-body with an all-CFRP
fuselage (we use the Boeing 787-9), cruising at 36 000 ft. The sound source is an engine at
[-10; -8.5; -3.5] m from the compartment origin. No reflections, only the dominant sound path.

The model follows the sound in seven steps, separately in each 1/3-octave band from 25 Hz to 10 kHz:

| Step | What | Code | Report |
|---|---|---|---|
| 1 | Air outside (36 000 ft) and in the cabin (6 000 ft, 22 °C) from the standard atmosphere | `atmosphere.py` | Table 1 |
| 2 | Which compartment faces the engine sees, at what distance and angle | `geometry.py` | 3.1, Table 4 |
| 3 | Engine sound power and its spectrum | `source.py` | 3.2 |
| 4 | Sound level arriving at the window wall | `source.py` | 3.3 |
| 5 | Transmission loss (TL) of the wall of each variant | `wall.py`, `model.py` | 3.4, 3.5, 6.1 |
| 6 | Level at the seated passenger's ear | `model.py` | 3.5, AS-9, AS-10 |
| 7 | Single numbers: dB(A), SIL, NC, RC, loudness | `metrics.py` | 2, Table 9 |
| 8 | The passenger lying down (task A5): level change from the seated to the lying ear | `receiver.py` | 6.4, AS-9 |

## 2. Coordinates and geometry

The task's Figure 1 is a top view with the coordinate system in red. We read it as:

- origin: the corner at the aft end of the window wall, on the floor;
- **+x forward**, towards the cockpit (the passenger in the figure faces +x);
- **+y inboard**, from the window wall (y = 0, the outer shell) towards the aisle;
- **+z up**.

So the engine is 10 m aft of the compartment, 8.5 m outboard of the window wall and 3.5 m below the floor.
It "sees" three faces: the window wall, the aft end wall and the floor. For each face the code computes the
distance r from the engine to the face centre, the direction u, and the angle theta between u and the face
normal. The power a face catches is proportional to its area times cos(theta) (its projected area):

| Face | r | theta | Area | Projected area | Share |
|---|---|---|---|---|---|
| window wall (outer shell) | 15.04 m | 55.6° | 6.9 m² | 3.90 m² | 46 % |
| aft end wall | 14.56 m | 46.6° | 4.6 m² | 3.16 m² | 38 % |
| floor | 15.32 m | 76.8° | 6.0 m² | 1.37 m² | 16 % |

Only the window wall is the outer shell (task), and it is the largest share, so it is the dominant path.
Carrying all three faces would add 10 log10(8.43 / 3.90) = 3.3 dB.

## 3. One band by hand: 630 Hz (the fan tone)

The fan has 18 blades and turns at 2 300 rpm, so the blade-passage frequency is 18 × 2300 / 60 = 690 Hz;
it falls in the 630 Hz band.

1. **Sound power.** W = eta × F × U = 1e-5 × 55 000 N × 250.9 m/s = 138 W, so Lw = 10 log10(138 / 1e-12)
   = 141.4 dB. The spectrum rises 3 dB per octave up to 500 Hz and falls 5 dB per octave above it; the
   630 Hz band is 8 dB higher because of the tone. This band gets **Lw = 137.5 dB**.
2. **Spreading to the wall.** Lp,ext = Lw − 10 log10(4 pi r²) + 10 log10(Z_outside / 400)
   = 137.5 − 34.5 − 5.7 = **97.3 dB**. The last term is there because the outside air is thin
   (Z = rho c = 107.8 Pa s/m instead of about 400).
3. **Wall TL, bare shell (V0).** Mass law for a 6.28 kg/m² skin between outside air and cabin air:
   TL0 = 10 log10[((Z1 + Z2)² + (w m'')²) / (4 Z1 Z2)] = 36.4 dB; minus 5 dB for sound arriving from many
   angles (field incidence) gives **TL = 31.4 dB**. At 630 Hz the curvature correction is zero (it acts
   below the 358 Hz ring frequency) and coincidence starts only near 1.2 kHz.
4. **To the ear.** Lp,in = Lp,ext + 10 log10(cos theta) − TL + 10 log10(Z_cabin / Z_outside)
   = 97.3 − 2.5 − 31.4 + 4.9 = **68.3 dB** for V0.
5. **Treated wall (V1).** Above the cavity limit frequency (439 Hz) the double wall gives
   TL1 + TL2 + 6 dB, far more than 48 dB, so the flanking limit (48 dB) decides: 97.3 − 2.5 − 48 + 4.9
   = **51.7 dB**. V2 and V3 have the same wall here.

Every band is done the same way; dB(A), SIL, NC and loudness then combine the bands.

## 4. Why a rumble remains: 125 Hz

The double wall (skin, air cavity, trim) has a mass-air-mass resonance at
f0 = (1 / 2 pi) √(gamma p (m1 + m2) / (d m1 m2)) = 122 Hz (m1 = 6.68, m2 = 2.0 kg/m², d = 0.125 m). Near f0
the two leaves move together and the cavity does not help, so V1 is hardly better than V0 there (TL 23.1 dB
against 22.6 dB). That is why V1 is NC-60 controlled at 125 Hz although its SIL is low: SIL only looks at
500 Hz to 4 kHz. V2's metamaterial (a membrane layer in the air gap after Langfeldt 2018, TL peak at 100 Hz)
adds about 8 dB at 100 and 125 Hz but takes about 2 dB away at 80 and 200 Hz (its own resonances), so V2 is
NC-55 set at 250 Hz; V3's active trim takes another 7 dB off between 50 and 250 Hz at the ear. After that the
500 Hz octave (with the fan tone) controls NC.

## 5. The variants

| Variant | Added layers | Added mass | What it changes in the model |
|---|---|---|---|
| V0 bare shell | none | 0 | single wall: the skin |
| V1 conventional | damping layer (0.40), blanket (0.34), trim with septum (2.00 kg/m²) | 2.74 kg/m², 96 kg | double wall after Sharp, capped at 48 dB |
| V2 + AMM | metamaterial + micro-perforated layer (1.00) | 3.74 kg/m², 131 kg | membrane MAM layer in the air gap (Langfeldt 2018, peak 100 Hz): about +8 dB at 100-125 Hz, about −2 dB at 80 and 200 Hz (report: flat +8 dB over 80-200 Hz) |
| V3 + active trim | actuators and electronics (0.30) | 4.04 kg/m², 141 kg | −7 dB at the ear over 50-250 Hz |

Masses are over the 35.0 m² envelope (the materials enclose the whole compartment, task notes).

## 6. Results and corrections

`python -m cabinsim.run` prints the full table. Seated, corrected: V0 70.1, V1 56.8, V2 56.5,
V3 54.3 dB(A). As submitted in the report: 67.7, 54.9, 52.7, 51.5 dB(A).
The 2.2 to 2.4 dB difference comes from two terms that the report's receiver equation left out (+4.9 dB
cabin impedance, −2.5 dB projected area) and from counting the damping layer's mass in the skin.
All of it is explained in [`CORRECTIONS.md`](CORRECTIONS.md), together with the report numbers that do not
follow from its own method (for example V0 is RC 59(R), not 59(N)) and the open assumptions.

## 7. Changing inputs

- **YAML:** every number is in `src/cabinsim/config/*.yaml` with a tag (TASK, LIT, ASM, FIT) and a note.
  Copy the folder, edit, run with `--config-dir`.
- **App:** `python -m streamlit run app/app.py`. The sidebar has three steps: **1** add a material: it makes a
  new variant (V4, V5, ...) as a copy of the variant you start from, with the new material added or in place of
  the layer of the same type; V0-V3 never change; **2** your variants: tick their layers, edit the materials
  you added, delete a variant; **3** expert settings (corrections, engine, wall, skin, ear positions; closed
  by default; they change every variant). The page shows each variant's dB(A) (a new variant against the
  one it started from), a list of what you changed, the full table and the figures. "Reset everything" goes
  back to the defaults. Edits live in the browser session: download the config (Files tab) to keep them;
  changed values come back tagged `ASM [changed in app]`.
- **New material data on site:** in the app, step 1 "Add a material": choose its type, give it a name, enter
  its data and the variant to start from; it becomes a new variant. Each type asks only for the properties
  the model uses, and each of them changes the result:

  | Type | Where it sits | Properties |
  |---|---|---|
  | `skin_layer` | bonded to the skin (damping layer) | surface mass (adds to the outer leaf) |
  | `absorber` | blanket in the cavity | density, thickness (its mass), flow resistivity (damps the cavity in the metamaterial calculation) |
  | `trim` | trim panel, septum | surface mass (the inner leaf) |
  | `metamaterial` | membrane (MAM) layer in the air gap | cell size, membrane mass, prestress, loss factor, added mass and its diameter, frame mass, distance from the trim |
  | `active` | active control | surface mass, reduction at the ear (dB), band (Hz) |

  The skin itself (thickness, density, moduli, Poisson ratio) is editable too. In the report's double-wall
  formula the blanket's acoustic effect is fixed (+6 dB above f_l), so a new absorber changes V1 through its
  mass only, and V2/V3 also through the metamaterial calculation. If the supplier gives a TL curve instead of
  material data, it has no direct input; say so when presenting.
- **The report as submitted:** `python -m cabinsim.run --as-submitted`, or untick the corrections in the app.

## 8. What the model leaves out

The task itself removes reflections and every path but the dominant one, so the model has no room
acoustics and no flanking paths except the flat 48 dB limit. Other limits (the open points O1 to O7 in
`CORRECTIONS.md`): the acoustic efficiency and the thrust have no source; the metamaterial gain is computed
from assumed resonator data, not from a measurement of the material; the coincidence region is fitted to the report's own Table 5; the receiver is
assumed to sit in the panel's near field. `python -m cabinsim.assumptions` lists every assumed value.

## 9. Likely jury questions

- **Why only the window wall?** The task says the outer shell is at the window area and only the dominant
  path counts. The other two faces the engine sees would add 3.3 dB.
- **Why is cabin pressure air in the formula?** Intensity and pressure are linked by rho c of the air the
  wave is in. Outside it is 107.8, inside 330.1 Pa s/m; leaving it out (as the report did) underestimates
  the cabin level by 4.9 dB.
- **Why does the composite need more treatment than aluminium?** Its stiffness-to-mass ratio puts the
  coincidence band at 2.3-2.8 kHz, inside the speech range, against about 7.5 kHz for a 1.6 mm aluminium skin.
- **Why does SIL not change from V1 to V3?** SIL uses only the 500 Hz to 4 kHz octaves, and V2 and V3 work
  below 250 Hz. NC and loudness do show the gain.
- **What about the lying position?** The report assumed seated + 2 dB (AS-9). Its wall is an infinite
  plate, so the level cannot depend on where the head is. We now treat the window wall as the finite
  3.0 x 2.3 m panel (Rayleigh integral, energy limit above 2 kHz) and compute the change. With the head
  0.8 m from the window wall (report: closer to the wall and lower) it is +1.3 to +2.2 dB per band, +2 dB(A),
  the report's value. If the head stayed 1.4 m from the wall it would be 0.5 dB quieter: the answer depends
  on how close the bed puts the head to the window. Details in `CORRECTIONS.md`.
- **Where does V2's gain come from?** The report assumed +8 dB over 80-200 Hz. We now compute it with
  Langfeldt's validated model (TU Hamburg dissertation 2018, Airbus-funded) and his aircraft cell design:
  137 x 117 mm polyester membrane cells with a 11.6 g steel mass, as a layer inside the air gap. Our code
  reproduces his measured and modelled TL peaks within 5 %. The cells block about 8 dB at 100-125 Hz, but
  their own resonances let about 2 dB more through at 80 and 200 Hz, so V2 gains only 0.3 dB(A) over V1, and
  V3 is the same as V1 + active trim without the metamaterial (54.3 against 54.4 dB(A)). Retuning, moving
  the layer or a second layer does not change this; Langfeldt saw the same limit in his fuselage test.
- **Is the compartment good for sleeping?** V3 lying is 56.4 dB(A), about 26 dB above the 30 dB(A) WHO
  value for undisturbed sleep, and what is left is low-frequency rumble and the 690 Hz tone.
- **How sure are the absolute levels?** The source (acoustic efficiency) is the largest uncertainty: every
  level moves one to one with 10 log10(eta). Differences between variants are much more robust than
  absolute levels.

## 10. Files

| File | What it holds |
|---|---|
| `src/cabinsim/model.py` | the chain, the corrections, the ledger: start reading here |
| `src/cabinsim/wall.py` | every wall formula with its report section |
| `src/cabinsim/geometry.py`, `source.py`, `atmosphere.py` | steps 1 to 4 |
| `src/cabinsim/receiver.py` | step 8: the lying passenger (finite wall) |
| `src/cabinsim/amm.py` | the metamaterial after Langfeldt (2018) (correction C4) |
| `src/cabinsim/metrics.py` | dB(A), SIL, NC, RC, loudness |
| `tests/test_model.py` | the report reproduction (Tables 5, 8, 9) and the size of each correction |
| `docs/CORRECTIONS.md` | everything we changed and why |
