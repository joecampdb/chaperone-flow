# Chaperone Flow

Open dist/forecast.html for the forecast workspace or dist/index.html for the measured trajectory atlas. The site and frame downloads work offline. To serve it locally, run the following from this directory and open http://127.0.0.1:18765/forecast.html

    python -m http.server 18765 --bind 127.0.0.1 --directory dist

Click a point to inspect its zero-based source frame. For Aurora A and KRAS, the molecular viewer opens the observed and forecast regions in one rotatable overlay. Use **Close-up** to inspect the region or **Frame link** to return to that point. **Play** advances through the displayed MD frames at a fixed visual cadence. PDB downloads contain the saved atom subset at standard PDB coordinate precision. The deposited trajectories provide the original coordinates for all-atom reanalysis.

## Installed environment

The upstream RosettaCommons/chaperone checkout is at commit 86f7aca63db6102a16fba673fd0f35922d77296a. The controller is installed editable in .venv under Ubuntu-22.04 WSL with Python 3.12 and CPU PyTorch. This project uses Chaperone's native PipelineDataHandler for the coordinate artifacts and their measurements. The independent browser viewer consumes the same frame records as the handler exporter. Chaperone supplies the native RMSD checks. The forecast workspace uses a separate local conditional flow-matching model built on the deposited MD.

## Rebuild

The raw source files are in raw/. Run these commands from the project directory in PowerShell with the existing Windows scientific Python (MDAnalysis 2.7.0 and NumPy 1.26.4). SHA-256 checks pin the original trajectory and topology bytes. The first exporter can download missing AdK sources. The URLs for the other four files are in data_extra.py.

    python adk.py
    python data_extra.py
    wsl -d Ubuntu-22.04 -- env CHAPERONE_COMPUTE_BACKEND=local .venv/bin/python export_frames.py

The last command exports the displayed frames into dist/frames/ and writes flow-frames.parquet with Chaperone. Its structure paths refer to this WSL checkout. Rerun the export after moving it. The first two commands rebuild measurements; the third only needs the bundled JS datasets. No accounts, keys or cloud compute are needed for the demo.

## Sources and interpretation

- Adenylate kinase: Seyler and Beckstein, https://doi.org/10.6084/m9.figshare.5108170.v1 (CC BY 4.0). Sampled Cα coordinates and derived domain-center distances. Time is relative to the first saved frame.
- Serotonin receptor and ergotamine: ProLIF v2.1.0 data, https://github.com/chemosim-lab/ProLIF/tree/v2.1.0/prolif/data . Only the first continuous segment is used. Distances are geometric measurements to ligand nitrogen atoms; they do not classify an ionic interaction.
- Aromatase and letrozole: OpenMMDL metal test trajectory, https://github.com/wolberlab/OpenMMDL/tree/main/openmmdl/tests/data/in . The Fe–N distance describes deposited coordinates. A mechanistic interpretation needs the metal parameters and a suitable model of coordination.
- The two ligand RMSDs use fixed heavy-atom correspondence after receptor Cα alignment to the first analyzed frame. The raw coordinates displayed preserve source orientation. Neither short excerpt supports a kinetic or binding-affinity estimate. The web app displays original frame IDs and omits time where unverified.

## Native ergotamine RMSD run

From this directory in PowerShell, run:

    wsl -d Ubuntu-22.04 -- .venv/bin/python native_ergotamine.py

The runner passes pairs of frame PDBs (reference 0, mobile 0–83) to the upstream RMSDBlock through ExecutionEngine in local CPU mode. It aligns the 302 receptor Cα atoms, measures 43 ligand heavy atoms, and returns fragment RMSDs for the 19-atom lysergic portion, 7-atom benzyl group, and 17-atom peptide remainder. Atom correspondence is fixed and symmetry remapping is disabled. Chaperone retains native-rmsd/pipeline.json and native-rmsd/rmsd/output.parquet.

The 336 results must agree to within 0.0001 Å with the stored NumPy reference (rounded to five decimal places). A successful run writes dist/ergotamine-native-rmsd.csv and the source-ID map dist/ergotamine-native.js used by the viewer. The Asp129 distance, fragment-centroid shift, and ligand-core-fit check remain independently computed. The native block runs on the saved PDB atom subset; the reference was measured from the deposited trajectory.

## KRAS G12C bound-state pocket review

Open dist/kras-report.html for the one-page sotorasib analysis. Its frame links also work directly from disk. The frames are from Tatu Pantsar's Full_replica1.zip, Zenodo 3711537 (CC BY 4.0), a different inhibitor complex from the single 4LYF crystal structure in Structural references.

To rebuild using the existing Windows scientific Python and WSL CPU controller, from this project directory:

    python kras_source.py
    python kras_analysis.py
    wsl -d Ubuntu-22.04 -- .venv/bin/python kras_native.py
    python kras_web_metrics.py

The source sampler fetches selected records using HTTP ranges and decodes original Desmond DTR coordinates with MDTraj. It preserves the zero-based IDs, timestamps, topology and ligand tether. It samples 39 of 10,010 frames from one replica. The source CMS and frame index use ZIP member CRC checks, and sampled record hashes are saved locally. The analyst checks source coordinates against the downloadable atom-subset PDBs. The independent native Chaperone comparison uses those PDBs, rounded to 0.001 Å. The viewer uses native regional RMSDs and transforms the reference loop into the selected frame using the same core fit. The report's measurements are rounded to two decimals; CSVs retain precision.

## What Flow currently computes

The trajectory explorer displays deposited MD snapshots. The forecast workspace fits a conditional flow to lagged displacements on local CPU and compares generated Cα conformations with future MD snapshots. Both open from dist/ without a server.

### Reproduce a forecast

From this directory, after preparing the Aurora inputs below:

    python kras_forecast_source.py
    python build_forecasts.py

Use `python build_forecasts.py --aurora-only` to build the Aurora-only edition. Open dist/forecast.html. Training, scoring, and ensemble sampling happen once during the build. Downloadable CSVs contain training and test trajectory IDs, both MD times, individual errors and interval hits.

**Physical target.** Forecast the 26 Aurora activation-loop Cα positions after 12.5 ns in each TPX2 condition. For sotorasib-bound KRAS G12C, forecast switch II (60–76) or the α3 wall (92–105) at the available lag of approximately 12 ns. Hold out one complete trajectory at a time and fit on the other two of the same condition. Align each pose on the scaffold of an external crystal. The KRAS crystal (4LYF) contains compound 8. All KRAS MD coordinates come from Pantsar's full construct with sotorasib. Eleven well-separated triplets per trajectory supply both one- and two-step comparisons.

**Model.** Each training pair supplies a starting pose and an observed displacement. Fit PCA on the training displacements. In four standardized PCs, the endpoint distribution is a mixture centered on those training displacements with Gaussian width 0.30. A Gaussian kernel on starting coordinates weights similar training starts. Its bandwidth is the median eighth-neighbor distance among training starts. For each held-out split use the conditional expectation of the velocity of a straight noise-to-displacement interpolant. This is the analytic least-squares flow-matching field. Integrate it with 24 midpoint steps from Gaussian noise to each forecast displacement. The flow coordinate runs from zero to one. The MD timestamps supply the physical lag.

**Validation.** Use 64 repeatable draws per forecast. Structural error is the Cα RMSD of the ensemble mean to the observed endpoint in common scaffold coordinates. Persistence uses the starting coordinates. The plotted median and 10th–90th percentiles use each sample's RMSD to the crystal. Coverage counts the fraction of observed scalar values within that interval. The fair ensemble energy score uses Cα RMS distance and excludes diagonal self-pairs. The additional baseline adds all observed training displacements to the current pose with equal weight. For the two-step test, generate a second displacement from each sampled first pose and check a real frame two lags later. Summaries average available test events, which are correlated within a trajectory. The model generates coarse Cα traces and has no atomistic force field or explicit bond constraints.

The method draws on [conditional flow matching](https://arxiv.org/abs/2210.02747) and the lag-conditioned transition distributions in [TITO](https://pmc.ncbi.nlm.nih.gov/articles/PMC13060594/). The ensemble view draws on the multiple-path question explored by [BranchSBM](https://arxiv.org/abs/2506.09007) and [EntangledSBM](https://arxiv.org/abs/2511.07406). Observed future poses enter only the evaluation and display.

### Reproduce the PyMOL cartoons

With the forecast source data available, run these commands from this directory:

    python aurora_backbone.py
    python build_forecasts.py
    wsl -d Ubuntu-22.04 -- env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/python3 build_cartoons.py --workers 4

The Aurora extractor selects the deposited N, Cα, C and O atoms for each original MD frame and verifies its Cα coordinates against the original analysis. KRAS has heavy-atom coordinates for both the GTPase and sotorasib. The mesh exporter uses open-source PyMOL 2.5, fits the observed scaffold to the same crystal as the forecast, assigns secondary structure from the observed backbone, and exports its native cartoon triangles. TPX2 is shown as a separate chain. Bound sotorasib is shown as sticks.

### Inspect and export an overlay

Click a point to superpose the observed region (teal) and forecast mean (orange) on the same blue MD scaffold. Drag to rotate. Use **View** to isolate either region or compare them side by side with synchronized cameras. The molecular partner, when present, comes from the observed trajectory. Only the highlighted region has a forecast. Its cartoon follows the predicted Cα coordinates with secondary-structure styling from the starting backbone. The forecast workspace also includes individual samples, a starting-pose comparison, and a residue locator for the largest observed-to-mean Cα separation.

When rotation stops, browser workers ray trace the native PyMOL triangles at the current camera angle with interpolated surface normals, cast shadows and antialiasing. **Save ray-traced PNG** renders the selected view at 2048 or 3840 pixels on its longest edge and preserves its aspect ratio. Both the preview and export run locally. The export contains the molecular scene. The frame download retains the original MD coordinates, and the mesh vertices used for display are quantized to 0.01 Å.

### Rebuild the additional atlas comparisons

The atlas and forecast plots sample different frames. The additional comparisons use starting frames from the same public MD trajectory as each selected endpoint. The held-out trajectory is excluded from model fitting. KRAS frame 0 serves as a forecast origin, paired with the measured coordinates at frame 12.

With the forecast sources and meshes already prepared, run the following from this directory. The first two commands retrieve MD data. The remaining commands use local CPU.

    python atlas_pair_sources.py aurora
    python atlas_pair_sources.py kras
    python build_atlas_forecasts.py build aurora
    python build_atlas_forecasts.py build kras
    wsl -d Ubuntu-22.04 -- /usr/bin/python3 build_atlas_forecasts.py meshes aurora
    wsl -d Ubuntu-22.04 -- /usr/bin/python3 build_atlas_forecasts.py meshes kras
    python build_atlas_forecasts.py map

## Aurora A with and without TPX2

Open dist/aurora-report.html locally. From this directory, rebuild the report in order:

    python aurora_source.py
    python aurora_analysis.py
    wsl -d Ubuntu-22.04 -- .venv/bin/python aurora_native.py
    python aurora_report.py

The source sampler reads selected frames from Folding@home projects 11419 (with TPX2) and 11418 (without TPX2), RUN0, clones 25–27. The frame downloads preserve kinase and TPX2 Cα coordinates. The reference overlay and four RMSD scores use the same C-lobe fit against crystal structure 1OL5. Both simulated kinases have unphosphorylated Thr287 and Thr288. The crystal has phosphothreonines at these positions.

### Reproduce the KRAS WT Tyr64 sensitivity report

From this directory, with the ten KRAS WT topology and trajectory indexes prepared by `ligand_pair_fetch.py`, run:

    python tyr64_dense_fetch.py
    python tyr64_dense_analysis.py
    python tyr64_dense_report.py

The fetch step streams compressed members from Zenodo record 10812233 (about 20 GB for a fresh run), checks their ZIP CRCs, and caches only the sampled solute coordinates in `raw/tyr64-dense`. Completed blocks can be reused. Each 5 ns timestamp from 200 to 4900 ns maps to the nearest deposited time within 0.02 ns. Residue 64 must be tyrosine in every topology. The primary measurement is the shortest periodic ligand-to-residue heavy-atom distance. Run-level occupancy is the fraction of sampled frames at or below the stated cutoff. The report and CSVs open through the local server at `dist/kras-contact-report.html` and `dist/kras-pair/dense/`.

## Publishing the static demo

GitHub Pages serves the root of the `gh-pages` branch. After committing site updates on main, publish the contents of dist from the repository root:

    git subtree split --prefix=dist -b publish-site
    git push origin publish-site:gh-pages
    git branch -d publish-site

The public release tags refer to the source tree on main.
