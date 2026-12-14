[![Chaperone Flow. Aurora A frame 700, observed activation loop in teal and forecast mean in orange.](docs/cover.png)](https://joecampdb.github.io/chaperone-flow/index.html#system=aurora-bound-clone25&frame=700)

# Chaperone Flow

**A molecular dynamics workbench where every claim comes with a frame you can open.** Explore public simulations, rotate an observed structure over a forecast, and see how much a result changes across independent runs. The demo runs in your browser. No account, GPU rental, or API key.

[![Release](https://img.shields.io/github/v/release/joecampdb/chaperone-flow?color=253f96&label=release)](https://github.com/joecampdb/chaperone-flow/releases/latest)
[![Live atlas](https://img.shields.io/badge/open-live_atlas-008570)](https://joecampdb.github.io/chaperone-flow/index.html#system=aurora-bound-clone25&frame=700)
[![Render](https://img.shields.io/badge/ray_tracer-4K_PNG-b34e28)](https://joecampdb.github.io/chaperone-flow/aurora-frame-700-overlay-4k.png)

## Bring your own ligand pair · v0.2.0

**Which ligand spends more time near a residue, and does the answer hold across runs?** Give Flow two sets of trajectories, identify the ligand and matching residue in each topology, and get an offline report with the counts and structures behind the answer. All analysis runs on your CPU.

| Try a report | What you can check |
| --- | --- |
| [Wild-type KRAS · Tyr64](https://joecampdb.github.io/chaperone-flow/ligand-pairs/kras/) | The general importer reproduces all 50 published hit counts and denominators across five cutoffs and ten runs. |
| [p38α kinase · Met109](https://joecampdb.github.io/chaperone-flow/ligand-pairs/p38/) | Both compounds come within 4 Å of Met109 in all 16 sampled frames in each of four runs. The first 15 ns per run test transfer to another protein. |

[Download the local tool with both example datasets](https://github.com/joecampdb/chaperone-flow/releases/download/v0.2.0/chaperone-flow-ligand-pairs-v0.2.0.zip) · [Set up your first comparison](docs/LIGAND_PAIRS.md) · [What other tools do and where the scientific gaps remain](docs/COMPARISON.md)

```sh
python -m pip install -r requirements-pair.txt
python pair_contacts.py examples/p38/manifest.json --out p38-review
```

Open `p38-review/index.html`, pick a run, and inspect its median, closest or farthest frame. For your own data, copy the manifest and change the file paths and selections. [Open the ligand-pair workspace](https://joecampdb.github.io/chaperone-flow/ligand-pairs.html)

## Try it in 60 seconds

1. **[Open Aurora A at frame 700](https://joecampdb.github.io/chaperone-flow/index.html#system=aurora-bound-clone25&frame=700).** Think of a simulation as a flipbook of a protein moving. Each dot opens one saved picture. The teal loop shows where it landed in the simulation. Orange shows where the model expected it to land.
2. **Drag the protein.** Both shapes turn together. Choose **Close-up**, then **View → Side by side**. Release the mouse to let the browser ray trace the scene. **Save ray-traced PNG** exports your angle at up to 3840 pixels.
3. **[Try to beat “stay still”](https://joecampdb.github.io/chaperone-flow/forecast.html#system=aurora&fold=aurora-bound-clone25&frame=700).** A simple guess puts the loop exactly where it started. Scientists call that *persistence*. The forecast has to earn its extra complexity.

<details>
<summary><b>Did the forecast win? Reveal the held-out results.</b></summary>

Mean error in the modeled Cα positions, in ångströms. Lower is better. Each test trajectory was held out during fitting.

| Region | Flow | Stay still |
| --- | ---: | ---: |
| Aurora A activation loop | 1.461 | **1.454** |
| KRAS G12C switch II | 1.303 | **1.296** |
| KRAS G12C α3 pocket wall | **0.803** | 0.813 |

The advantage changes with the region and is small across all three. Only the highlighted region is forecast. The scaffold and molecular partner come from the observed frame.

</details>

## A result worth clicking

**Does wild-type KRAS touch adagrasib and sotorasib differently?** We checked Tyr64 in ten public simulations. Each ran for 5 µs. The chart shows the percentage of 941 sampled frames per run in which ligand and residue heavy atoms came within 4 Å.

[![Tyr64 contact occupancy. The five adagrasib replicas span 13.4–89.1 percent and the five sotorasib replicas span 0–34.2 percent.](docs/replicas.png)](https://joecampdb.github.io/chaperone-flow/kras-contact-report.html)

<details>
<summary><b>What changed when we went from 200 frames to 9,410?</b></summary>

The mean gap held at **43 percentage points**. The clean separation between the two drugs disappeared. One adagrasib run reached only **13.4%** occupancy, below two sotorasib runs. The difference between the means also depended on how close atoms had to be to count as touching. At 3 Å it was just **2.1 points**.

</details>

**[Read the one-page report and click a measurement](https://joecampdb.github.io/chaperone-flow/kras-contact-report.html)** · [Download replica counts](dist/kras-pair/dense/occupancies.csv) · [Get all distances](dist/kras-pair/dense/distances.csv) · [Original trajectories](https://doi.org/10.5281/zenodo.10812233)

### Read the story behind the result

[**The KRAS run that changed the headline**](https://joecampdb.github.io/chaperone-flow/field-notes/tyr64.html) follows the one adagrasib run that changed what we could say about Tyr64. Open two frames from that run and inspect the atoms yourself.

[**Sampling density and the Tyr64 contact in wild-type KRAS** (PDF)](https://joecampdb.github.io/chaperone-flow/field-notes/Chaperone-Flow-Tyr64-research-note.pdf) gives the measurements, five contact cutoffs, replica sensitivity, and the limits of the forecast benchmark. Each dot in Figure 1 opens a molecular structure.

## Pick a question

| Question | Open the experiment |
| --- | --- |
| What changes in Aurora A’s activation loop with and without TPX2? | [Matched MD report](https://joecampdb.github.io/chaperone-flow/aurora-report.html) |
| Which part of the KRAS G12C pocket moves while sotorasib stays tethered? | [Pocket report](https://joecampdb.github.io/chaperone-flow/kras-report.html) |
| How does ergotamine move while its Asp129 contact stays close? | [Ligand pose report](https://joecampdb.github.io/chaperone-flow/ergotamine-report.html) |
| What can we see at the proposed UBE2C–RNF214 interface? | [Static ternary prediction](https://joecampdb.github.io/chaperone-flow/systems.html#ube2c). Public time-resolved evidence for this pair remains an open need. |

## Run your own copy

Clone or download this repository. From its top directory, run:

```sh
python -m http.server 8000 --bind 127.0.0.1 --directory dist
```

Open [the local atlas](http://127.0.0.1:8000/index.html#system=aurora-bound-clone25&frame=700). The checked-in site includes the data needed to explore the examples. The larger source trajectories are downloaded separately for rebuilding. [Methods, data credits, and rebuild commands](docs/METHODS.md)

## What ships next?

**v0.1.0 · Public research preview.** Curated systems, two ligand-comparison sampling densities, checked RMSDs, held-out forecasts, clickable frames, and local ray tracing. This project uses [RosettaCommons Chaperone](https://github.com/RosettaCommons/chaperone) for data handling and native RMSD checks. The forecast model, reports, and browser interface are developed here. Third-party data, structures and viewer software retain their respective terms. [Bundled viewer license](dist/vendor/3Dmol-LICENSE.txt)

**v0.2.0 · Bring your own ligand pair.** The importer ships with reusable inputs, two tested targets, minimum-image distance measurements, per-run counts, and an offline review package. See the [validation and input guide](docs/LIGAND_PAIRS.md).

**Next candidate milestone.** Have an independent analyst repeat a real comparison using Flow and their usual workflow. Record disagreements, time to a verified report, and which input formats or chemical interaction definitions would have changed the answer.

[Report a bad frame or request a dataset](https://github.com/joecampdb/chaperone-flow/issues)
