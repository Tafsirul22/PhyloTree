"""Backend core for the scikit-bio Accession-to-Trees Windows App."""

from __future__ import annotations

import csv
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import requests

# Ensure compiled site-packages skbio is used when running from source repo
_repo_dir = Path(__file__).resolve().parent.parent
_repo_norm = os.path.normcase(str(_repo_dir))
if not list((_repo_dir / "skbio" / "metadata").glob("_intersection*.pyd")):
    sys.path = [p for p in sys.path if os.path.normcase(os.path.abspath(p or ".")) != _repo_norm]

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from skbio import DNA, DistanceMatrix, Protein, TabularMSA, TreeNode
from skbio.alignment import align_dists, multi_align_nucl, multi_align_prot
from skbio.sequence.distance import kmer_distance
from skbio.tree import bme, nj, upgma


NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
PROTEIN_PREFIXES = ("NP_", "XP_", "WP_", "AP_", "YP_", "ZP_")
NUCCORE_PREFIXES = ("NM_", "XM_", "NR_", "XR_", "NC_", "NG_", "NT_", "NW_", "NZ_")


@dataclass
class AccessionEntry:
    accession: str
    label: str | None = None


def parse_accession_lines(text: str) -> list[AccessionEntry]:
    """Parse lines of 'ACCESSION' or 'ACCESSION,Label' / 'ACCESSION Label'."""
    entries: list[AccessionEntry] = []
    seen: set[str] = set()
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        # Split on comma, tab, or whitespace
        parts = re.split(r"[\s,;]+", line, maxsplit=1)
        acc = parts[0].strip()
        if not acc:
            continue
        label = parts[1].strip() if len(parts) > 1 and parts[1].strip() else None
        if acc not in seen:
            seen.add(acc)
            entries.append(AccessionEntry(accession=acc, label=label))
    return entries


def parse_species_lines(text: str) -> list[str]:
    """Parse one species name per line."""
    species: list[str] = []
    seen: set[str] = set()
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.lower() not in seen:
            seen.add(line.lower())
            species.append(line)
    return species


def resolve_species_gene_to_accessions(
    gene_name: str,
    species_list: list[str],
    seq_type: str = "protein",
    log: Callable[[str], None] = print,
) -> list[AccessionEntry]:
    """Search NCBI Protein or Nucleotide for each species + gene and return best accessions."""
    gene = gene_name.strip()
    if not gene:
        raise ValueError("Please enter a gene name (e.g. NRIP1).")
    if len(species_list) < 3:
        raise ValueError("Please enter at least 3 species names.")

    db = "protein" if seq_type == "protein" else "nuccore"
    preferred_prefixes = ("NP_", "XP_") if db == "protein" else ("NM_", "XM_")
    entries: list[AccessionEntry] = []

    log(f"Searching NCBI {db} for gene '{gene}' across {len(species_list)} species...")
    for sp in species_list:
        base_term = f'{gene}[Gene] AND "{sp}"[Organism]'
        if db == "nuccore":
            base_term += " AND biomol_mrna[PROP]"

        # Try RefSeq first, then fall back to unfiltered
        ids: list[str] = []
        for term in (f"{base_term} AND refseq[filter]", base_term):
            time.sleep(0.35)
            r = requests.get(
                NCBI_ESEARCH_URL,
                params={"db": db, "term": term, "retmode": "json", "retmax": 10, "tool": "PhyloTree"},
                timeout=30,
            )
            r.raise_for_status()
            ids = r.json().get("esearchresult", {}).get("idlist", [])
            if ids:
                break

        if not ids:
            log(f"  {sp}: NOT FOUND (skipped)")
            continue

        time.sleep(0.35)
        s = requests.get(
            NCBI_ESUMMARY_URL,
            params={"db": db, "id": ",".join(ids), "retmode": "json", "tool": "PhyloTree"},
            timeout=30,
        )
        s.raise_for_status()
        summary_res = s.json().get("result", {})

        candidates: list[tuple[int, int, str]] = []
        for uid in ids:
            doc = summary_res.get(uid)
            if not isinstance(doc, dict):
                continue
            acc = doc.get("accessionversion") or doc.get("caption") or ""
            slen = int(doc.get("slen") or 0)
            if not acc:
                continue
            # Rank: primary RefSeq (NP_/NM_) = 2, predicted RefSeq (XP_/XM_) = 1, other = 0
            if acc.startswith(preferred_prefixes[0]):
                tier = 2
            elif acc.startswith(preferred_prefixes[1]):
                tier = 1
            else:
                tier = 0
            candidates.append((tier, slen, acc))

        if not candidates:
            log(f"  {sp}: no valid accession summary (skipped)")
            continue

        candidates.sort(reverse=True)
        _, best_len, best_acc = candidates[0]
        sp_label = re.sub(r"\s+", "_", sp)
        unit = "aa" if db == "protein" else "nt"
        log(f"  {sp} -> {best_acc} ({best_len} {unit})")
        entries.append(AccessionEntry(accession=best_acc, label=sp_label))

    if len(entries) < 3:
        raise ValueError(f"Only {len(entries)} species returned valid sequences; at least 3 are required.")
    return entries


def fetch_gene_dna_from_ncbi(
    gene_name: str,
    species_list: list[str],
    log: Callable[[str], None] = print,
) -> list[tuple[str, str, str]]:
    """Fetch genomic DNA locus for a gene across species via NCBI Gene -> Nuccore."""
    gene = gene_name.strip()
    log(f"Searching NCBI Gene for genomic DNA of '{gene}' across {len(species_list)} species...")
    results: list[tuple[str, str, str]] = []

    for sp in species_list:
        term = f'{gene}[Gene Name] AND "{sp}"[Organism]'
        time.sleep(0.35)
        r = requests.get(
            NCBI_ESEARCH_URL,
            params={"db": "gene", "term": term, "retmode": "json", "retmax": 5, "tool": "PhyloTree"},
            timeout=30,
        )
        r.raise_for_status()
        ids = r.json().get("esearchresult", {}).get("idlist", [])
        if not ids:
            log(f"  {sp}: gene record NOT FOUND (skipped)")
            continue

        time.sleep(0.35)
        s = requests.get(
            NCBI_ESUMMARY_URL,
            params={"db": "gene", "id": ids[0], "retmode": "json", "tool": "PhyloTree"},
            timeout=30,
        )
        s.raise_for_status()
        doc = s.json().get("result", {}).get(ids[0], {})
        ginfo_list = doc.get("genomicinfo") or []
        if not ginfo_list:
            log(f"  {sp}: no genomic coordinates (skipped)")
            continue

        ginfo = ginfo_list[0]
        chracc = ginfo.get("chraccver")
        cstart = int(ginfo.get("chrstart", 0))
        cstop = int(ginfo.get("chrstop", 0))
        if not chracc:
            continue

        seq_start = min(cstart, cstop) + 1
        seq_stop = max(cstart, cstop) + 1
        strand = "1" if cstart <= cstop else "2"

        time.sleep(0.35)
        ef = requests.get(
            NCBI_EFETCH_URL,
            params={
                "db": "nuccore",
                "id": chracc,
                "seq_start": str(seq_start),
                "seq_stop": str(seq_stop),
                "strand": strand,
                "rettype": "fasta",
                "retmode": "text",
                "tool": "PhyloTree",
            },
            timeout=60,
        )
        ef.raise_for_status()
        blocks = _parse_fasta_blocks(ef.text)
        if not blocks:
            log(f"  {sp}: empty genomic FASTA (skipped)")
            continue
        _, seq = blocks[0]
        seq = seq.upper().replace("U", "T")
        sp_label = re.sub(r"\s+", "_", sp)
        acc_loc = f"{chracc}:{seq_start}-{seq_stop}"
        log(f"  {sp} -> {acc_loc} ({len(seq)} bp)")
        results.append((sp_label, acc_loc, seq))

    if len(results) < 3:
        raise ValueError(f"Only {len(results)} species returned genomic DNA; at least 3 are required.")
    return results


def _build_and_save_trees(
    dm: DistanceMatrix,
    out_dir: Path,
    seq_type_label: str,
    metric_label: str,
    n_seqs: int,
    log: Callable[[str], None] = print,
) -> tuple[dict[str, TreeNode], dict[str, Path], dict[str, Path], Path]:
    """Save distance CSV, UPGMA/NJ/BME Newick files, and 300 DPI JPGs."""
    dm_csv = out_dir / "distance_matrix.csv"
    with dm_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([""] + list(dm.ids))
        for row_id, row_vals in zip(dm.ids, dm.data):
            writer.writerow([row_id] + [f"{v:.6f}" for v in row_vals])

    log("Building UPGMA, Neighbor Joining (NJ), and BME trees...")
    trees: dict[str, TreeNode] = {
        "UPGMA": upgma(dm),
        "NJ": nj(dm),
        "BME": bme(dm),
    }

    xlabel = f"Distance ({metric_label})"
    jpg_paths: dict[str, Path] = {}
    nwk_paths: dict[str, Path] = {}

    for name, tree in trees.items():
        key = name.lower()
        nwk_path = out_dir / f"tree_{key}.nwk"
        tree.write(str(nwk_path), format="newick")
        nwk_paths[name] = nwk_path

        fig, ax = plt.subplots(figsize=(8.5, max(5.0, n_seqs * 0.45)), dpi=300)
        draw_tree_on_ax(ax, tree, f"{seq_type_label} — {name}", xlabel=xlabel)
        jpg_path = out_dir / f"tree_{key}.jpg"
        fig.savefig(jpg_path, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        jpg_paths[name] = jpg_path

    fig, axes = plt.subplots(1, 3, figsize=(22.5, max(5.5, n_seqs * 0.48)), dpi=300)
    for ax, (name, tree) in zip(axes, trees.items()):
        draw_tree_on_ax(ax, tree, name, xlabel=xlabel)
    fig.suptitle(f"{seq_type_label} Phylogenetic Trees ({metric_label})", fontsize=14, fontweight="bold", y=1.02)
    combined_jpg = out_dir / "trees_combined.jpg"
    fig.savefig(combined_jpg, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    jpg_paths["Combined"] = combined_jpg

    return trees, jpg_paths, nwk_paths, dm_csv


def run_genomic_dna_pipeline(
    gene_name: str,
    species_list: list[str],
    out_dir: Path,
    metric: str = "auto",
    log: Callable[[str], None] = print,
) -> dict[str, object]:
    """Fetch genomic DNA loci for a gene across species and build UPGMA, NJ, BME trees."""
    fetched = fetch_gene_dna_from_ncbi(gene_name, species_list, log=log)
    out_dir.mkdir(parents=True, exist_ok=True)
    fetched_fasta = out_dir / "fetched_sequences.fasta"
    fetched_fasta.write_text(
        "".join(f">{lbl} {acc}\n{seq}\n" for lbl, acc, seq in fetched),
        encoding="utf-8",
    )

    skbio_seqs = [DNA(seq, metadata={"id": lbl, "accession": acc}) for lbl, acc, seq in fetched]
    max_len = max(len(s) for s in skbio_seqs)

    if max_len <= 6000:
        log(f"Running multiple sequence alignment (DNA, {len(skbio_seqs)} sequences)...")
        align_res = multi_align_nucl(skbio_seqs)
        msa = TabularMSA.from_path_seqs(align_res.path, skbio_seqs)
        msa.index = [s.metadata["id"] for s in skbio_seqs]
        aligned_fasta = out_dir / "aligned_sequences.fasta"
        msa.write(str(aligned_fasta), format="fasta")
        resolved_metric = "jc69" if metric == "auto" else metric
        dm = align_dists(msa, metric=resolved_metric, shared_by_all=False)
        msa_text = str(msa)
    else:
        log(f"Genomic DNA up to {max_len:,} bp; computing alignment-free k-mer distances (k=7)...")
        resolved_metric = "kmer (k=7)"
        dm = DistanceMatrix.from_iterable(
            skbio_seqs,
            metric=lambda a, b: kmer_distance(a, b, k=7),
            keys=[s.metadata["id"] for s in skbio_seqs],
        )
        aligned_fasta = fetched_fasta
        msa_text = f"Alignment-free k-mer distance (k=7) used for long genomic DNA (max length: {max_len:,} bp)."

    trees, jpg_paths, nwk_paths, dm_csv = _build_and_save_trees(
        dm=dm,
        out_dir=out_dir,
        seq_type_label=f"{gene_name} DNA",
        metric_label=resolved_metric,
        n_seqs=len(skbio_seqs),
        log=log,
    )
    log(f"DNA results saved to: {out_dir}")
    return {
        "seq_type": "dna",
        "metric": resolved_metric,
        "msa": msa_text,
        "distance_matrix": dm,
        "trees": trees,
        "jpg_paths": jpg_paths,
        "nwk_paths": nwk_paths,
        "aligned_fasta": aligned_fasta,
        "distance_csv": dm_csv,
        "out_dir": out_dir,
    }


def run_species_gene_all_pipeline(
    gene_name: str,
    species_list: list[str],
    out_dir: Path,
    auto_cds: bool = True,
    log: Callable[[str], None] = print,
) -> dict[str, dict[str, object]]:
    """Run Protein, mRNA, and DNA pipelines for a Gene + Species list."""
    all_results: dict[str, dict[str, object]] = {}

    log("=== [1/3] PROTEIN PIPELINE ===")
    prot_entries = resolve_species_gene_to_accessions(gene_name, species_list, seq_type="protein", log=log)
    all_results["Protein"] = run_accession_pipeline(
        entries=prot_entries,
        out_dir=out_dir / "protein",
        seq_type="protein",
        metric="pdist",
        auto_cds=auto_cds,
        log=log,
    )

    log("\n=== [2/3] mRNA PIPELINE ===")
    mrna_entries = resolve_species_gene_to_accessions(gene_name, species_list, seq_type="dna", log=log)
    all_results["mRNA"] = run_accession_pipeline(
        entries=mrna_entries,
        out_dir=out_dir / "mrna",
        seq_type="dna",
        metric="jc69",
        auto_cds=auto_cds,
        log=log,
    )

    log("\n=== [3/3] GENOMIC DNA PIPELINE ===")
    all_results["DNA"] = run_genomic_dna_pipeline(
        gene_name=gene_name,
        species_list=species_list,
        out_dir=out_dir / "dna",
        metric="auto",
        log=log,
    )

    log(f"\nAll 3 datasets (Protein, mRNA, DNA) completed! Saved under: {out_dir}")
    return all_results


def infer_seq_type(entries: list[AccessionEntry]) -> str:
    """Infer 'protein' or 'dna' from accession prefixes."""
    prot_hits = sum(1 for e in entries if e.accession.upper().startswith(PROTEIN_PREFIXES))
    nucl_hits = sum(1 for e in entries if e.accession.upper().startswith(NUCCORE_PREFIXES))
    if prot_hits > nucl_hits:
        return "protein"
    if nucl_hits > prot_hits:
        return "dna"
    # Fallback: NCBI protein accessions often have 3 letters + 5 digits (e.g. AAH12345.1)
    prot_genbank = sum(1 for e in entries if re.match(r"^[A-Z]{3}\d{5}(\.\d+)?$", e.accession.upper()))
    return "protein" if prot_genbank > len(entries) / 2 else "dna"


def _parse_fasta_blocks(fasta_text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into list of (header, sequence)."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_chunks: list[str] = []
    for line in fasta_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_chunks)))
            header = line[1:].strip()
            seq_chunks = []
        else:
            seq_chunks.append(line)
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records


def _extract_label_from_header(header: str, fallback_acc: str) -> str:
    """Extract a clean label (e.g. Homo_sapiens_NP_003480.2 or species) from FASTA header."""
    # Protein FASTA headers typically end with [Homo sapiens]
    m_org = re.search(r"\[([^\[\]]+)\]\s*$", header)
    if m_org:
        org = re.sub(r"\s+", "_", m_org.group(1).strip())
        return f"{org}_{fallback_acc}"
    # Nucleotide FASTA headers: "NM_003489.4 Homo sapiens nuclear receptor..."
    parts = header.split()
    if len(parts) >= 3 and parts[1][0].isupper() and parts[2][0].islower():
        return f"{parts[1]}_{parts[2]}_{fallback_acc}"
    return fallback_acc


def _extract_longest_orf(seq_str: str) -> str:
    """Extract longest ATG...stop ORF from a DNA/mRNA sequence."""
    seq_upper = seq_str.upper().replace("U", "T")
    best = ""
    for frame in range(3):
        for m in re.finditer(r"ATG(?:[ACGT]{3})*?(?:TAA|TAG|TGA)", seq_upper[frame:]):
            if m.start() % 3 == 0 and len(m.group(0)) > len(best):
                best = m.group(0)
    return best


def fetch_sequences_from_ncbi(
    entries: list[AccessionEntry],
    seq_type: str,
    auto_cds: bool = True,
    log: Callable[[str], None] = print,
) -> list[tuple[str, str, str]]:
    """Fetch sequences from NCBI E-utilities efetch in batch."""
    db = "protein" if seq_type == "protein" else "nuccore"
    accs = [e.accession for e in entries]
    label_map = {e.accession.split(".")[0].upper(): e.label for e in entries}

    log(f"Fetching {len(accs)} {db} accession(s) from NCBI...")
    params = {
        "db": db,
        "id": ",".join(accs),
        "rettype": "fasta",
        "retmode": "text",
        "tool": "scikit-bio-phylo-app",
    }
    resp = requests.get(NCBI_EFETCH_URL, params=params, timeout=60)
    resp.raise_for_status()
    raw_records = _parse_fasta_blocks(resp.text)
    if not raw_records:
        raise RuntimeError("NCBI returned no sequences. Check that the accession numbers match the selected sequence type.")

    # Optionally fetch pre-annotated CDS for nucleotide records if any are >5000 nt
    cds_by_parent: dict[str, str] = {}
    if db == "nuccore" and auto_cds and any(len(seq) > 5000 for _, seq in raw_records):
        log("Long mRNA/nucleotide records (>5,000 nt) detected; fetching annotated CDS from NCBI...")
        time.sleep(0.35)
        cds_params = {**params, "rettype": "fasta_cds_na"}
        cds_resp = requests.get(NCBI_EFETCH_URL, params=cds_params, timeout=60)
        if cds_resp.ok:
            for hdr, seq in _parse_fasta_blocks(cds_resp.text):
                # Header format: >lcl|NM_003489.4_cds_NP_003480.2_1 ...
                m_acc = re.search(r"lcl\|([A-Za-z0-9_]+?)(?:\.\d+)?_cds_", hdr)
                if m_acc:
                    parent = m_acc.group(1).upper()
                    if parent not in cds_by_parent or len(seq) > len(cds_by_parent[parent]):
                        cds_by_parent[parent] = seq

    results: list[tuple[str, str, str]] = []
    used_labels: dict[str, int] = {}

    for header, seq in raw_records:
        acc_token = header.split()[0].split("|")[-1]
        acc_base = acc_token.split(".")[0].upper()
        custom_label = label_map.get(acc_base)
        final_label = custom_label or _extract_label_from_header(header, acc_token)

        # Deduplicate labels if needed
        if final_label in used_labels:
            used_labels[final_label] += 1
            final_label = f"{final_label}_{used_labels[final_label]}"
        else:
            used_labels[final_label] = 1

        final_seq = seq.upper()
        if db == "nuccore":
            final_seq = final_seq.replace("U", "T")
            if auto_cds and len(final_seq) > 5000:
                if acc_base in cds_by_parent and len(cds_by_parent[acc_base]) >= 150:
                    final_seq = cds_by_parent[acc_base].upper().replace("U", "T")
                    log(f"  {final_label}: using NCBI annotated CDS ({len(final_seq)} nt)")
                else:
                    orf = _extract_longest_orf(final_seq)
                    if len(orf) >= 150:
                        final_seq = orf
                        log(f"  {final_label}: extracted longest ORF ({len(final_seq)} nt)")
                    else:
                        log(f"  {final_label}: no long ORF found, using full sequence ({len(final_seq)} nt)")
            else:
                log(f"  {final_label}: {len(final_seq)} nt")
        else:
            log(f"  {final_label}: {len(final_seq)} aa")

        results.append((final_label, acc_token, final_seq))

    return results


def _layout_tree(tree: TreeNode) -> tuple[dict[TreeNode, float], dict[TreeNode, float], TreeNode]:
    t = tree.copy()
    for node in t.traverse():
        if node.length is None:
            node.length = 0.0
    tips = list(t.tips())
    y_coords: dict[TreeNode, float] = {tip: float(i) for i, tip in enumerate(tips)}
    x_coords: dict[TreeNode, float] = {t: 0.0}
    for node in t.preorder(include_self=False):
        x_coords[node] = x_coords[node.parent] + max(0.0, float(node.length))
    for node in t.postorder():
        if not node.is_tip():
            child_ys = [y_coords[c] for c in node.children]
            y_coords[node] = sum(child_ys) / len(child_ys)
    return x_coords, y_coords, t


def draw_tree_on_ax(ax: plt.Axes, tree: TreeNode, title: str, xlabel: str) -> None:
    x_coords, y_coords, t = _layout_tree(tree)
    max_x = max(x_coords.values()) if x_coords else 1.0
    if max_x == 0:
        max_x = 1.0

    for node in t.preorder(include_self=False):
        px, py = x_coords[node.parent], y_coords[node.parent]
        cx, cy = x_coords[node], y_coords[node]
        ax.plot([px, px], [py, cy], color="#2c3e50", linewidth=1.6, solid_capstyle="round")
        ax.plot([px, cx], [cy, cy], color="#2c3e50", linewidth=1.6, solid_capstyle="round")

    pad = max_x * 0.02
    for tip in t.tips():
        tx, ty = x_coords[tip], y_coords[tip]
        label = (tip.name or "").replace("_", " ")
        ax.scatter([tx], [ty], color="#1f77b4", s=24, zorder=3)
        ax.text(tx + pad, ty, label, va="center", ha="left", fontsize=9.5, color="#111111")

    ax.set_title(title, fontsize=12, fontweight="bold", pad=10, color="#1a252f")
    ax.set_xlabel(xlabel, fontsize=9.5, color="#333333")
    ax.set_xlim(-max_x * 0.03, max_x * 1.50)
    ax.set_ylim(-0.7, len(list(t.tips())) - 0.3)
    ax.invert_yaxis()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.yaxis.set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, color="#888888")


def run_accession_pipeline(
    entries: list[AccessionEntry],
    out_dir: Path,
    seq_type: str = "auto",
    metric: str = "auto",
    auto_cds: bool = True,
    log: Callable[[str], None] = print,
) -> dict[str, object]:
    """End-to-end pipeline: fetch by accession -> align -> distance matrix -> 3 trees + JPGs."""
    if len(entries) < 3:
        raise ValueError("Please enter at least 3 accession numbers to build phylogenetic trees.")

    resolved_type = infer_seq_type(entries) if seq_type == "auto" else seq_type.lower()
    if resolved_type not in ("protein", "dna"):
        raise ValueError(f"Unsupported sequence type: {resolved_type}")

    if metric == "auto":
        resolved_metric = "pdist" if resolved_type == "protein" else "jc69"
    else:
        resolved_metric = metric

    fetched = fetch_sequences_from_ncbi(entries, seq_type=resolved_type, auto_cds=auto_cds, log=log)
    if len(fetched) < 3:
        raise ValueError(f"Only {len(fetched)} sequence(s) retrieved; at least 3 are required.")

    out_dir.mkdir(parents=True, exist_ok=True)
    fetched_fasta = out_dir / "fetched_sequences.fasta"
    fetched_fasta.write_text(
        "".join(f">{lbl if acc in lbl else f'{lbl} {acc}'}\n{seq}\n" for lbl, acc, seq in fetched),
        encoding="utf-8",
    )

    # Convert to skbio sequence objects
    cls = Protein if resolved_type == "protein" else DNA
    # Replace ambiguous chars outside standard alphabet if needed? skbio DNA/Protein supports IUPAC
    skbio_seqs = [cls(seq, metadata={"id": lbl, "accession": acc}) for lbl, acc, seq in fetched]

    log(f"Running multiple sequence alignment ({resolved_type}, {len(skbio_seqs)} sequences)...")
    align_res = multi_align_prot(skbio_seqs) if resolved_type == "protein" else multi_align_nucl(skbio_seqs)
    msa = TabularMSA.from_path_seqs(align_res.path, skbio_seqs)
    msa.index = [s.metadata["id"] for s in skbio_seqs]

    aligned_fasta = out_dir / "aligned_sequences.fasta"
    msa.write(str(aligned_fasta), format="fasta")
    log(f"Alignment complete: {len(msa)} sequences × {msa.shape.position} positions.")

    log(f"Computing pairwise distance matrix (metric={resolved_metric}, pairwise deletion)...")
    dm = align_dists(msa, metric=resolved_metric, shared_by_all=False)
    if not np.isfinite(dm.data).all() and resolved_metric != "pdist":
        log(f"Warning: '{resolved_metric}' produced NaN/Inf (saturation or sparse overlap); falling back to 'pdist'...")
        resolved_metric = "pdist"
        dm = align_dists(msa, metric=resolved_metric, shared_by_all=False)

    if not np.isfinite(dm.data).all():
        log("Warning: 'pdist' still has non-overlapping pairs; falling back to alignment-free k-mer distance (k=5)...")
        resolved_metric = "kmer (k=5)"
        dm = DistanceMatrix.from_iterable(
            skbio_seqs,
            metric=lambda a, b: kmer_distance(a, b, k=5),
            keys=[s.metadata["id"] for s in skbio_seqs],
        )

    dm_csv = out_dir / "distance_matrix.csv"
    with dm_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([""] + list(dm.ids))
        for row_id, row_vals in zip(dm.ids, dm.data):
            writer.writerow([row_id] + [f"{v:.6f}" for v in row_vals])

    log("Building UPGMA, Neighbor Joining (NJ), and BME trees...")
    trees: dict[str, TreeNode] = {
        "UPGMA": upgma(dm),
        "NJ": nj(dm),
        "BME": bme(dm),
    }

    xlabel = f"Distance ({resolved_metric})"
    jpg_paths: dict[str, Path] = {}
    nwk_paths: dict[str, Path] = {}

    for name, tree in trees.items():
        key = name.lower()
        nwk_path = out_dir / f"tree_{key}.nwk"
        tree.write(str(nwk_path), format="newick")
        nwk_paths[name] = nwk_path

        fig, ax = plt.subplots(figsize=(8.5, max(5.0, len(skbio_seqs) * 0.45)), dpi=300)
        draw_tree_on_ax(ax, tree, f"{name} Tree", xlabel=xlabel)
        jpg_path = out_dir / f"tree_{key}.jpg"
        fig.savefig(jpg_path, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        jpg_paths[name] = jpg_path

    # Combined 3-panel JPG
    fig, axes = plt.subplots(1, 3, figsize=(22.5, max(5.5, len(skbio_seqs) * 0.48)), dpi=300)
    for ax, (name, tree) in zip(axes, trees.items()):
        draw_tree_on_ax(ax, tree, name, xlabel=xlabel)
    fig.suptitle(f"Phylogenetic Trees ({resolved_type.upper()}, {resolved_metric})", fontsize=14, fontweight="bold", y=1.02)
    combined_jpg = out_dir / "trees_combined.jpg"
    fig.savefig(combined_jpg, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    jpg_paths["Combined"] = combined_jpg

    log(f"All results saved to: {out_dir}")
    return {
        "seq_type": resolved_type,
        "metric": resolved_metric,
        "msa": msa,
        "distance_matrix": dm,
        "trees": trees,
        "jpg_paths": jpg_paths,
        "nwk_paths": nwk_paths,
        "aligned_fasta": aligned_fasta,
        "distance_csv": dm_csv,
        "out_dir": out_dir,
    }
