![PhyloTree](assets/phylotree_banner.png)

# PhyloTree

A Windows desktop application and CLI pipeline built on [**scikit-bio**](https://github.com/scikit-bio/scikit-bio) for fetching sequences by NCBI accession number, running multiple sequence alignment, computing pairwise evolutionary distances, and reconstructing **UPGMA**, **Neighbor Joining (NJ)**, and **Balanced Minimum Evolution (BME)** phylogenetic trees with 300 DPI `.jpg` exports.

## Features
- **NCBI Accession Input:** Paste Protein or Nucleotide/mRNA accessions (or load `.txt`/`.csv` files), with optional custom tip labels (`ACCESSION,Label`).
- **Auto-CDS Extraction for Long mRNAs:** Automatically fetches NCBI annotated CDS (`fasta_cds_na`) or extracts the longest ORF for transcripts `>5,000 nt` so global alignment completes in seconds.
- **3-Tree Reconstruction:** Generates **UPGMA**, **NJ**, and **BME** trees using `scikit-bio` (`multi_align_prot`, `multi_align_nucl`, `align_dists`, `upgma`, `nj`, `bme`).
- **Visual Previews & Exports:** Previews tree `.jpg`s inside the Tkinter app and exports `fetched_sequences.fasta`, `aligned_sequences.fasta`, `distance_matrix.csv`, `.nwk` Newick files, and 300 DPI `.jpg` images.

## Examples Included
- Accession lists:
  - [`examples/nrip1_protein_accessions.txt`](examples/nrip1_protein_accessions.txt)
  - [`examples/nrip1_mrna_accessions.txt`](examples/nrip1_mrna_accessions.txt)
- Generated NRIP1 Protein trees:
  - [`examples/protein/trees_combined.jpg`](examples/protein/trees_combined.jpg)
  - Individual `.jpg` and `.nwk` files in `examples/protein/`
- Generated NRIP1 mRNA (CDS) trees:
  - [`examples/mrna/trees_combined.jpg`](examples/mrna/trees_combined.jpg)
  - Individual `.jpg` and `.nwk` files in `examples/mrna/`

![NRIP1 Protein Phylogenetic Trees](examples/protein/trees_combined.jpg)

## Windows Installer (`PhyloTree-Setup.exe`)
Download **`PhyloTree-Setup.exe`** from the [**Releases**](https://github.com/Tafsirul22/PhyloTree/releases) page.
- Bundles Python and all required libraries (`scikit-bio`, `numpy`, `scipy`, `pandas`, `matplotlib`, `pillow`, `requests`, `biom-format`) — **no Python or `pip install` required**.
- Installs `PhyloTree.exe`, example accession lists & tree images, Start Menu shortcuts, and an uninstaller.

## Quick Start (From Source)

```powershell
pip install -r requirements.txt
python skbio_phylo_app.py
```

To build `PhyloTree-Setup.exe` locally (requires [Inno Setup 6](https://jrsoftware.org/isinfo.php)):
```powershell
pyinstaller --noconfirm --windowed --onedir --name "PhyloTree" --icon assets/phylotree.ico --add-data "assets;assets" --collect-all skbio --collect-all biom --collect-all array_api_compat skbio_phylo_app.py
iscc installer.iss
```

## Credits & Acknowledgments
- **Upstream Library:** [**scikit-bio**](https://github.com/scikit-bio/scikit-bio) (`BSD-3-Clause` License) — powers all sequence structures, multiple sequence alignment, distance matrix calculations, and UPGMA/NJ/BME tree reconstruction.
- **Sequence Data:** [NCBI Entrez E-utilities](https://www.ncbi.nlm.nih.gov/).
- **Contributors:**
  - **Tafsirul22 (Project Lead & Domain Direction):** Defined the pipeline requirements, supplied the 12-species `NRIP1` protein/mRNA benchmark queries, guided the Windows GUI design choices, and directed the `.jpg` and `.exe` deliverables.
  - **Antigravity (AI Engineering Assistant):** Implemented the `scikit-bio` alignment/tree pipeline, 300 DPI `.jpg` renderer, Tkinter desktop UI, and PyInstaller `.exe` packaging.

## License
Licensed under the **BSD-3-Clause** License. See [`LICENSE`](LICENSE).
