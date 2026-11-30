# cabinsim — EB205 InnovAero 2026 VIP compartment noise model

Simulation software of team EB205 (Lufthansa Technik InnovAero 2026). It computes the engine noise that
reaches a passenger in the 3.0 × 2.0 × 2.3 m VIP compartment of the task, through the CFRP window wall of a
twin-engine long-haul wide-body (reference airframe Boeing 787-9) cruising at 36 000 ft, for four variants:

| Key | Content (technical report Table 8) |
|---|---|
| `V0_bare` | bare 4 mm CFRP shell (task A3) |
| `V1_passive` | V0 + constrained-layer damping + fibreglass blanket + trim panel with bonded septum (double wall) |
| `V2_amm_mpp` | V1 + membrane acoustic metamaterial layer in the air gap (Langfeldt 2018 model and cell design) |
| `V3_active_trim` | V2 + active trim panels (50-250 Hz) |

The model is the technical report's own method (sections 3 to 6), step by step, with four corrections
that are listed and explained in [`docs/CORRECTIONS.md`](docs/CORRECTIONS.md). With the corrections switched
off it reproduces the submitted report (Tables 5, 8 and 9; checked by the tests) for V0 and V1; the
metamaterial of V2 and V3 is always computed after Langfeldt (2018), not with the report's flat +8 dB.

A plain-language tour (one calculation followed from the engine to the ear, how to change inputs on site,
likely jury questions) is in [`docs/PROJECT_GUIDE.md`](docs/PROJECT_GUIDE.md).

## Coordinate system (task Figure 1)

Origin at the aft end of the window wall, on the floor. **+x forward** (towards the cockpit; the seated
passenger faces +x), **+y inboard** (from the window wall y = 0 towards the aisle), **+z up**. The engine at
[-10; -8.5; -3.5] m is 10 m aft, 8.5 m outboard of the window wall and 3.5 m below the floor.

## Install

Python 3.11 or newer. From the repository folder:

```bash
python3 -m venv .venv
source .venv/bin/activate            # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -e ".[dev,app]"
```

`.[dev,app]` adds the tests, matplotlib and the Streamlit app; the core alone is `python -m pip install -e .`
(numpy, scipy, pyyaml and mosqito for ISO 532-1 loudness).

## Run

| command | what it does |
|---|---|
| `python -m cabinsim.run` | runs every variant (about 1 s), prints report Tables 4, 5, 8, 9, the corrections ledger and the lying passenger (task A5), writes `out/results.json`, `out/spectra.csv`, `out/summary.csv` |
| `python -m cabinsim.run --as-submitted` | the same with every correction off (the report as submitted) |
| `python -m cabinsim.run --plots` | also saves the figures as PNG in `out/figures/` |
| `python -m cabinsim.run --config-dir my_config` | runs with your own copy of the YAML files |
| `python -m cabinsim.assumptions` | lists every ASM (assumption) and FIT (fitted) value with its note; `--all` lists every value |
| `python -m streamlit run app/app.py` | team tool: add a material as a new variant (V4, V5, ...; V0-V3 stay fixed), compare, listen, download results and config |
| `python -m cabinsim.demo_export` | refreshes the offline demo (`demo/data/demo_data.js`, `demo/audio/*.wav`) |
| `python -m pytest` | runs the tests (about 5 s) |

## Configuration

Every number lives in `src/cabinsim/config/*.yaml` with its unit, a source tag and a note:

- `TASK` — given in the LHT task description
- `LIT` — literature (source in the note)
- `ASM` — assumption (with the report's AS-number where there is one)
- `FIT` — fitted to the report's own tables because its text does not give the value

| file | content |
|---|---|
| `flight.yaml` | altitude, Mach number, cabin altitude and temperature (air from the ISA) |
| `compartment.yaml` | size, outer-shell face, bands, SIL target, loudness field, seated and lying ear positions |
| `engine.yaml` | source position, thrust, acoustic efficiency, fan, spectrum shape |
| `materials.yaml` | CFRP skin, fuselage, cavity, treatment layers (type and the properties the model uses) |
| `solutions.yaml` | the variants and their treatment layers (`extends` copies another variant) |
| `model.yaml` | the report's method constants, the corrections switches and the receiver (lying passenger) settings |
| `audio.yaml` | sound-file settings |

**New material data on site:** add a block under `treatments` in `materials.yaml` (or a row in the app's
table for that layer type: `skin_layer`, `absorber`, `trim`, `metamaterial`, `active`), list it in a
variant, and run again. Each type has only the properties the model uses (see the comment in `materials.yaml`).

## Package layout

```
src/cabinsim/
  params.py          YAML loader + source tags
  atmosphere.py      ISA air outside and in the cabin (report Table 1)
  geometry.py        compartment faces, vector decomposition of the incident field (report 3.1, Table 4)
  source.py          engine sound power and spectrum, incident level (report 3.2, 3.3)
  wall.py            closed forms, mass law, curvature and coincidence, Sharp double wall (report 3.4, 3.5, 6.1)
  model.py           the chain for every variant, the corrections, the ledger
  receiver.py        finite window wall: seated vs lying ear (task A5; Rayleigh integral, energy limit)
  amm.py             metamaterial: membrane cell model and multi-layer wall after Langfeldt (2018) (C4)
  metrics.py         dB sums, A-weighting, SIL, NC, RC, ISO 532-1 loudness
  run.py             command line
  export.py          JSON / CSV / PNG output
  plots.py           figures (report Figures 1, 4, 5, Table 9; reduction over V0 in place of Figure 3)
  auralisation.py    band levels -> .wav (shaped noise + the fan tone)
  demo_export.py     data and sound files for the demo pages
  assumptions.py     assumption register
  config_writer.py   writes edited parameters back to tagged YAML
app/app.py           Streamlit page
demo/                offline pages: index.html (results), listen.html (A/B listening)
tests/               pytest
```

## Jury demo (offline)

Open `demo/index.html` by double-clicking it; no internet or server is needed (the data is a `.js` file and
the sounds are `.wav` files next to the pages). After changing the configuration run
`python -m cabinsim.demo_export` to refresh it. All sound files share one gain, so the level differences are
the model's; set the volume once on V0 and use headphones.
