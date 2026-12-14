# Two ligand pairs with saved coordinates

From the repository root, run the examples and compare both outputs with their frozen references. Choose fresh output directories. The examples, viewer and checks run locally.

```sh
python pair_contacts.py examples/kras/manifest.json --out reports/kras
python pair_contacts.py examples/p38/manifest.json --out reports/p38
python refs_verify_pairs.py reports/kras reports/p38
```

Open either report’s `index.html`. The import manifest specifies which residue and ligand to measure and how each run is identified. The CSV reference files are read only by the final verification command.

## GDP-bound wild-type KRAS

The [KRAS inputs](kras/manifest.json) contain the deposited coordinates of all heavy atoms in Tyr64 and each ligand. Each of ten runs has 941 samples at nominal 5 ns intervals from 0.20 to 4.90 µs inclusive. Every NPZ holds a frame-by-atom Cartesian array in ångströms, the three orthorhombic cell lengths per frame, original zero-based frame IDs, and time in ns. The matching PDB defines atom order and element identity. Display chains A and L identify receptor and ligand. The compact example supports measurements on Tyr64.

The regression check requires **all 50 counts and denominators** to agree with the [v0.1.0 results](../dist/kras-pair/dense/occupancies.csv). It also compares all 9,410 frame IDs, times and shortest distances with the released measurements. Access to the source atom coordinates permits different cutoffs to be measured independently.

Derived from the public trajectories of Tatu Pantsar and Kari Kopra, distributed under CC BY 4.0. Processing comprised frame and atom selection, compact storage, and receptor/ligand display labels. [Original deposit](https://doi.org/10.5281/zenodo.10812233) · [Study](https://doi.org/10.1021/acschembio.4c00315) · [License](https://creativecommons.org/licenses/by/4.0/)

## p38α kinase

The [p38 inputs](p38/manifest.json) contain PDB topology and XTC trajectories for compounds 1 and 2 from Pantsar and colleagues’ study. The study identifies Met109 as a shared kinase hinge contact. Each ligand contributes the first 16 frames from **two distinct deposited production runs**, spaced about 1 ns apart (0–15.00003 ns). The full deposited runs extend beyond 2 µs. These early excerpts test the software on a second target and file format. Longer, independently sampled windows would be needed to compare equilibrium occupancies. Minimum heavy-atom distance describes proximity and cannot establish a hydrogen bond or residence time.

PDB and XTC files retain all receptor and ligand heavy atoms, standard display chain IDs A and L, original residue numbers, cell dimensions and source timestamps. Compound 1 is 3FF (residue 362, 36 heavy atoms). Its source CMS lists two parts of this single ligand separated by protein records. The conversion groups the ligand atoms together and applies the same permutation to their coordinates. Source labels longer than the PDB four-character field have explicit aliases in the PDB REMARK records. Compound 2 is 78L (residue 401, 44 heavy atoms). The XTC writer uses five decimal places in nm.

The [reference distances](p38/source-distances.csv) were calculated from the extracted Desmond records before XTC conversion, with double-precision pairwise subtraction and the orthorhombic minimum-image convention. The check requires all 64 frames and times, an absolute distance tolerance of 0.0002 Å per frame, and exact agreement of all 20 hit counts and denominators. At 4 Å, every run has 16 contacts in 16 frames. At 3 Å, compound 1 has 11 and 15, and compound 2 has 9 and 14.

Derived from public CC BY 4.0 data deposited by Tatu Pantsar and Stefan Laufer. The source archives are `Cmpd1_Rep1.zip`, `Cmpd1_Rep2.zip`, `Cmpd2_Rep1.zip` and `Cmpd2_Rep2.zip`. The example extracts short heavy-atom subsets, changes display atom order and labels, and converts Desmond to XTC. [Compound 1 deposit](https://doi.org/10.5281/zenodo.4572444) · [Compound 2 deposit](https://doi.org/10.5281/zenodo.4561797) · [Study](https://doi.org/10.1038/s41467-022-28164-4) · [License](https://creativecommons.org/licenses/by/4.0/)

## Optional reconstruction from deposits

The normal import above needs only `requirements-pair.txt`. Source reconstruction also uses MDTraj’s DTR reader, requests and the existing source-preparation dependencies. Run commands from the repository root. The KRAS source preparation reads remote trajectory blocks and can transfer many gigabytes. The checked-in fixtures are sufficient to rerun the full regression without downloading those archives.

```sh
python ligand_pair_fetch.py
python tyr64_dense_fetch.py
python refs_prepare_pairs.py kras

python refs_fetch_p38.py
python refs_prepare_pairs.py p38
```

The p38 fetcher requests archive byte ranges for the topology, original trajectory index, metadata and first sixteen complete trajectory records. It verifies these extracted bytes against [the source hashes](p38/source-hashes.json) before conversion. Run the import and verification sequence above to compare regenerated inputs with the references.
