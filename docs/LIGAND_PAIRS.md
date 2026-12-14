# Bring your own ligand pair

Use this workflow when you have saved trajectories of two ligands bound to the same target and want to compare contact with one corresponding residue. It runs on local CPU. The output folder opens directly in a browser and can be copied to another computer. Anyone you give it to can read its exported coordinates, run names and measurements.

## Try the supplied examples

Extract the [ligand-pair download](https://github.com/joecampdb/chaperone-flow/releases/download/v0.2.0/chaperone-flow-ligand-pairs-v0.2.0.zip), or start in the source checkout. Create a Python 3.11 or 3.12 environment and run the following with that environment active. Installing the dependencies requires internet access once. Both examples include their input coordinates.

```sh
python -m pip install -r requirements-pair.txt
python pair_contacts.py examples/kras/manifest.json --out kras-review
python pair_contacts.py examples/p38/manifest.json --out p38-review
python refs_verify_pairs.py kras-review p38-review
```

Open either output directory's `index.html`. The KRAS validation uses the archived contact counts for ten runs at five cutoffs. The four p38α excerpts exercise a standard trajectory reader on another target. Their 0–15 ns window supports an interoperability test and a description of those snapshots.

## Set up your comparison

Make a JSON manifest alongside the input files. In this example both PDB topologies have explicit elements, residue 64 in chain A is tyrosine, and the ligand has residue name LIG. Replace those selections with the identities in your files. Each selection must resolve to one residue. Use the same named residue atoms across the runs.

```json
{
  "schema_version": 1,
  "title": "Tyr64 proximity in two ligand complexes",
  "cutoffs_A": [3, 3.5, 4, 4.5, 5],
  "runs": [
    {
      "ligand": "Compound A",
      "replica": "1",
      "topology": "compound-a.pdb",
      "trajectory": "compound-a.xtc",
      "residue_label": "Tyr64",
      "residue_selection": "chainID A and resname TYR and resid 64",
      "ligand_selection": "resname LIG"
    },
    {
      "ligand": "Compound B",
      "replica": "1",
      "topology": "compound-b.pdb",
      "trajectory": "compound-b.xtc",
      "residue_label": "Tyr64",
      "residue_selection": "chainID A and resname TYR and resid 64",
      "ligand_selection": "resname LIG"
    }
  ]
}
```

Add a run entry for each separately generated trajectory. The ligand name groups runs, and the replica label identifies a run within that group. Keep consecutive segments from a single simulation together. Resolve alternate locations, insertion codes, chain ambiguities and multiple ligand copies in the selections. The topology must describe the trajectory atoms in their stored order.

```sh
python pair_contacts.py my-pair.json --out my-pair-report
```

Open `my-pair-report/index.html`. Keep the whole folder together to retain the viewer, PDB downloads and tables. Choose a new output directory for a subsequent run.

## Coordinates, times and selections

- **Ordinary trajectories.** Supply a topology with atom names, residue identities and elements, plus a trajectory readable by MDAnalysis with known length and time units. The p38α example uses PDB and XTC. MDAnalysis normalizes coordinates to ångströms before measuring distances. Periodic imaging is on by default and requires a valid unit cell. Set `"periodic": false` only if direct Cartesian distances are appropriate for your input.
- **A subset with original IDs.** For a regularly spaced extraction, `source_frame_offset` and `source_frame_stride` map each input index to its original frame number. `time_step_ns` and `time_offset_ns` can define a known source clock. A prepared NPZ can instead preserve arbitrary source IDs and times. It holds `xyz` of shape (frames, atoms, 3) in Å, integer `ids`, `ns`, and, for periodic data, `box` per frame with three lengths in Å or three lengths and three angles in degrees. The KRAS example uses this format to retain deposited precision and frame IDs.
- **Sampling.** Per-run `start`, `stop` and `step` use zero-based input indices with exclusive stop. Compare comparable physical windows and intervals. This workflow counts sampled snapshots equally. An irregularly sampled trajectory can give a different answer from a time-weighted occupancy.

## Read the report

For each snapshot, the analysis measures the shortest periodic distance between selected residue and ligand heavy atoms, unless periodicity has been explicitly disabled. The numerator is the number of distances **at or below** the cutoff. The denominator is the number of selected snapshots in that run. Each ligand mean gives its runs equal weight. With at least two runs per group, the omission range drops one run from each ligand in all combinations. It has no assigned confidence level.

The frame links open actual selected coordinates from the median-distance, closest and farthest snapshots in each run. The exported PDB contains the selected heavy atoms, reimaged and centered for inspection. Use the source-frame identifier and topology for the full complex. The measured distance, closest atom names, counts and input hashes remain available in `distances.csv`, `frames.csv`, `occupancies.csv` and `provenance.json`.

The contact workflow measures geometry in recorded trajectories. Affinity, contact chemistry, residence times, and temporal forecasts need separate evidence. For a fair comparison with other tools, first match the atom selection, imaging, sampling grid, cutoff inclusivity and denominator. [Tool comparison and remaining scientific problems](COMPARISON.md)
