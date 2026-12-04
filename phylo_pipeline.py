"""Phylogenetic pipeline using scikit-bio:
1. Multiple sequence alignment (multi_align_nucl / multi_align_prot)
2. Pairwise distance matrix (align_dists)
3. Three phylogenetic trees: UPGMA, Neighbor Joining (NJ), and Balanced Minimum Evolution (BME)
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Iterable

# Ensure the compiled wheel in site-packages is used if Cython extensions
# have not been built in-place inside the cloned repository.
_repo_dir = Path(__file__).resolve().parent
_repo_norm = os.path.normcase(str(_repo_dir))
if not list((_repo_dir / "skbio" / "metadata").glob("_intersection*.pyd")):
    sys.path = [p for p in sys.path if os.path.normcase(os.path.abspath(p or ".")) != _repo_norm]

from skbio import DNA, Protein, RNA, TabularMSA
from skbio.alignment import align_dists, multi_align_nucl, multi_align_prot
from skbio.io import read as skbio_read
from skbio.sequence import GrammaredSequence
from skbio.tree import TreeNode, bme, nj, upgma


SEQ_TYPES: dict[str, type[GrammaredSequence]] = {
    "dna": DNA,
    "rna": RNA,
    "protein": Protein,
}


def prepare_sequences(
    sequences: Iterable[tuple[str, str] | GrammaredSequence],
    seq_type: str = "dna",
) -> list[GrammaredSequence]:
    """Convert raw (id, seq) pairs or Sequence objects into typed skbio sequences."""
    cls = SEQ_TYPES[seq_type.lower()]
    prepared: list[GrammaredSequence] = []
    for idx, item in enumerate(sequences, start=1):
        if isinstance(item, GrammaredSequence):
            seq = item
            if "id" not in seq.metadata:
                seq.metadata["id"] = f"seq_{idx}"
            prepared.append(seq)
        else:
            seq_id, seq_str = item
            prepared.append(cls(seq_str, metadata={"id": seq_id}))
    if len(prepared) < 3:
        raise ValueError("At least 3 sequences are required to build phylogenetic trees.")
    return prepared


def run_pipeline(
    sequences: Iterable[tuple[str, str] | GrammaredSequence],
    seq_type: str = "dna",
    metric: str | None = None,
) -> dict[str, object]:
    """Align sequences, compute distance matrix, and build UPGMA, NJ, and BME trees."""
    seq_type_norm = seq_type.lower()
    if seq_type_norm not in SEQ_TYPES:
        raise ValueError(f"Unsupported seq_type {seq_type!r}. Choose from {list(SEQ_TYPES)}.")

    seqs = prepare_sequences(sequences, seq_type=seq_type_norm)

    # 1. Multiple Sequence Alignment
    if seq_type_norm in ("dna", "rna"):
        align_result = multi_align_nucl(seqs)
        default_metric = "jc69"
    else:
        align_result = multi_align_prot(seqs)
        default_metric = "pdist"

    msa = TabularMSA.from_path_seqs(align_result.path, seqs)
    msa.index = [seq.metadata["id"] for seq in seqs]

    # 2. Pairwise Distance Matrix from Alignment (pairwise deletion so a gap in one sequence doesn't mask all others)
    dist_metric = metric or default_metric
    dm = align_dists(msa, metric=dist_metric, shared_by_all=False)

    # 3. Build the three phylogenetic trees
    trees: dict[str, TreeNode] = {
        "UPGMA": upgma(dm),
        "NJ": nj(dm),
        "BME": bme(dm),
    }

    return {
        "sequences": seqs,
        "msa": msa,
        "distance_matrix": dm,
        "metric": dist_metric,
        "trees": trees,
    }


def load_fasta(fasta_path: Path, seq_type: str = "dna") -> list[GrammaredSequence]:
    """Load sequences from a FASTA file."""
    cls = SEQ_TYPES[seq_type.lower()]
    return list(skbio_read(str(fasta_path), format="fasta", constructor=cls))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Align a list of sequences and build UPGMA, NJ, and BME trees using scikit-bio."
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=None,
        help="Optional path to an input FASTA file. Uses built-in sample sequences if omitted.",
    )
    parser.add_argument(
        "--seq-type",
        choices=["dna", "rna", "protein"],
        default="dna",
        help="Sequence type (default: dna).",
    )
    parser.add_argument(
        "--metric",
        default=None,
        help="Distance metric for align_dists (default: jc69 for DNA/RNA, pdist for protein).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Optional directory to save aligned FASTA and Newick tree files.",
    )
    args = parser.parse_args()

    if args.fasta is not None:
        raw_sequences = load_fasta(args.fasta, seq_type=args.seq_type)
    else:
        raw_sequences = [
            ("Human",    "ATGCGATACGATAGCTAGCTAGCTGACTGATCGTAGC"),
            ("Chimp",    "ATGCGATACGATAGCTAGCTAGCTGACTGATCGTAAC"),
            ("Gorilla",  "ATGCGATACGATAGCTAGCTTGCTGACTGATCGTACC"),
            ("Mouse",    "ATGCGCTACGTTAGCAAGCTAGCTGACTGATGGTAGC"),
            ("Rat",      "ATGCGCTACGTTAGCAAGCTAGCTGACTCATGGTAGT"),
        ]

    results = run_pipeline(raw_sequences, seq_type=args.seq_type, metric=args.metric)
    msa: TabularMSA = results["msa"]  # type: ignore[assignment]
    dm = results["distance_matrix"]
    trees: dict[str, TreeNode] = results["trees"]  # type: ignore[assignment]

    print("=== Multiple Sequence Alignment ===")
    print(msa)
    print()

    print(f"=== Pairwise Distance Matrix (metric: {results['metric']}) ===")
    print(dm)
    print()

    for name, tree in trees.items():
        print(f"=== {name} Tree ===")
        print(tree.ascii_art())
        print(f"Newick: {str(tree).strip()}")
        print()

    if args.out_dir is not None:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        msa_path = args.out_dir / "aligned_sequences.fasta"
        msa.write(str(msa_path), format="fasta")
        for name, tree in trees.items():
            tree_path = args.out_dir / f"tree_{name.lower()}.nwk"
            tree.write(str(tree_path), format="newick")
        print(f"Saved alignment and Newick trees to: {args.out_dir}")


if __name__ == "__main__":
    main()
