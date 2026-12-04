"""Render Newick trees (UPGMA, NJ, BME) as high-resolution JPG images using matplotlib."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

_repo_dir = Path(__file__).resolve().parent
_repo_norm = os.path.normcase(str(_repo_dir))
if not list((_repo_dir / "skbio" / "metadata").glob("_intersection*.pyd")):
    sys.path = [p for p in sys.path if os.path.normcase(os.path.abspath(p or ".")) != _repo_norm]

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skbio import TreeNode


def _layout_tree(tree: TreeNode) -> tuple[dict[TreeNode, float], dict[TreeNode, float]]:
    """Compute (x, y) coordinates for a rectangular phylogram layout."""
    t = tree.copy()
    # Ensure root has a clean starting x=0 and all nodes have non-negative lengths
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

    # Remap keys back? No, we return the copied tree's nodes and use t in plotting
    return x_coords, y_coords, t


def draw_tree_on_ax(ax: plt.Axes, tree: TreeNode, title: str, xlabel: str = "Evolutionary Distance") -> None:
    """Draw a rectangular phylogram on a matplotlib Axes."""
    x_coords, y_coords, t = _layout_tree(tree)
    max_x = max(x_coords.values()) if x_coords else 1.0
    if max_x == 0:
        max_x = 1.0

    for node in t.preorder(include_self=False):
        px, py = x_coords[node.parent], y_coords[node.parent]
        cx, cy = x_coords[node], y_coords[node]
        # Vertical segment from parent y to child y at parent x
        ax.plot([px, px], [py, cy], color="#2c3e50", linewidth=1.6, solid_capstyle="round")
        # Horizontal segment from parent x to child x at child y
        ax.plot([px, cx], [cy, cy], color="#2c3e50", linewidth=1.6, solid_capstyle="round")

    # Tip labels
    pad = max_x * 0.02
    for tip in t.tips():
        tx, ty = x_coords[tip], y_coords[tip]
        label = (tip.name or "").replace("_", " ")
        ax.scatter([tx], [ty], color="#1f77b4", s=24, zorder=3)
        ax.text(tx + pad, ty, label, va="center", ha="left", fontsize=9.5, fontweight="medium", color="#111111")

    ax.set_title(title, fontsize=12, fontweight="bold", pad=10, color="#1a252f")
    ax.set_xlabel(xlabel, fontsize=9.5, color="#333333")
    ax.set_xlim(-max_x * 0.03, max_x * 1.48)
    ax.set_ylim(-0.7, len(list(t.tips())) - 0.3)
    ax.invert_yaxis()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.yaxis.set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35, color="#888888")


def render_directory(result_dir: Path, dataset_label: str, xlabel: str) -> list[Path]:
    """Render UPGMA, NJ, BME individual JPGs and a combined 3-panel JPG."""
    methods = [("upgma", "UPGMA"), ("nj", "Neighbor Joining (NJ)"), ("bme", "Balanced Minimum Evolution (BME)")]
    trees: list[tuple[str, str, TreeNode]] = []
    for key, label in methods:
        nwk_path = result_dir / f"tree_{key}.nwk"
        if nwk_path.exists():
            trees.append((key, label, TreeNode.read(str(nwk_path), format="newick")))

    saved: list[Path] = []
    for key, label, tree in trees:
        fig, ax = plt.subplots(figsize=(8.5, 5.5), dpi=300)
        draw_tree_on_ax(ax, tree, f"{dataset_label} — {label}", xlabel=xlabel)
        out_jpg = result_dir / f"tree_{key}.jpg"
        fig.savefig(out_jpg, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        saved.append(out_jpg)

    if trees:
        fig, axes = plt.subplots(1, len(trees), figsize=(7.5 * len(trees), 5.8), dpi=300)
        if len(trees) == 1:
            axes = [axes]
        for ax, (_, label, tree) in zip(axes, trees):
            draw_tree_on_ax(ax, tree, label, xlabel=xlabel)
        fig.suptitle(f"{dataset_label} Phylogenetic Trees", fontsize=14, fontweight="bold", y=1.02)
        combined_jpg = result_dir / "trees_combined.jpg"
        fig.savefig(combined_jpg, format="jpeg", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        saved.append(combined_jpg)

    return saved


def main() -> None:
    parser = argparse.ArgumentParser(description="Export Newick trees to JPG images.")
    parser.add_argument("--dir", type=Path, required=True, help="Directory containing tree_*.nwk files.")
    parser.add_argument("--label", default="Phylogenetic Analysis", help="Title prefix for plots.")
    parser.add_argument("--xlabel", default="Evolutionary Distance", help="X-axis label.")
    args = parser.parse_args()

    saved = render_directory(args.dir, args.label, args.xlabel)
    for path in saved:
        print(f"Saved: {path}")


if __name__ == "__main__":
    main()
