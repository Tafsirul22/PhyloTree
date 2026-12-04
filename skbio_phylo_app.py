"""Windows Desktop App (Tkinter) for PhyloTree (scikit-bio DNA / mRNA / Protein Pipeline)."""

from __future__ import annotations

import os
import queue
import sys
import tempfile
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from PIL import Image, ImageTk

from phylo_core import (
    parse_accession_lines,
    parse_species_lines,
    resolve_species_gene_to_accessions,
    run_accession_pipeline,
    run_genomic_dna_pipeline,
    run_species_gene_all_pipeline,
)


SAMPLE_ACCESSIONS = """# Enter one NCBI accession per line (optional custom label after comma or space)
XP_054180843.1,Homo_sapiens
XP_063659808.1,Pan_troglodytes
NP_001345167.1,Mus_musculus
NP_001094030.1,Rattus_norvegicus
XP_046765224.1,Gallus_gallus
"""

SAMPLE_SPECIES = """# Enter one species name per line
Homo sapiens
Pan troglodytes
Macaca mulatta
Mus musculus
Rattus norvegicus
Gallus gallus
Cygnus olor
Xenopus tropicalis
"""


class PhyloApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title("PhyloTree — scikit-bio Phylogenetic Pipeline (DNA / mRNA / Protein)")
        self.root.geometry("1300x840")
        self.root.minsize(1040, 700)

        self.log_queue: queue.Queue[str] = queue.Queue()
        self.result_queue: queue.Queue[tuple[str, object]] = queue.Queue()
        self.image_refs: dict[str, ImageTk.PhotoImage] = {}
        self.raw_images: dict[str, Image.Image] = {}
        self.image_labels: dict[str, ttk.Label] = {}
        self.all_datasets: dict[str, dict] = {}
        self.active_dataset_var = tk.StringVar(value="")
        self.current_out_dir = Path.home() / "Documents" / "PhyloTree_results"

        self._build_ui()
        self._poll_queues()

    def _build_ui(self) -> None:
        style = ttk.Style()
        if "vista" in style.theme_names():
            style.theme_use("vista")

        main_pane = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)

        # --- Left Control Panel ---
        left = ttk.Frame(main_pane, width=390)
        main_pane.add(left, weight=0)

        self.input_notebook = ttk.Notebook(left)
        self.input_notebook.pack(fill=tk.BOTH, expand=True, pady=(0, 8))

        # Tab 1 (Default): Species + Gene Name
        sp_tab = ttk.Frame(self.input_notebook, padding=6)
        self.input_notebook.add(sp_tab, text="By Species + Gene")

        gene_row = ttk.Frame(sp_tab)
        gene_row.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(gene_row, text="Gene Name:", font=("Segoe UI", 10, "bold")).pack(side=tk.LEFT)
        self.gene_var = tk.StringVar(value="NRIP1")
        ttk.Entry(gene_row, textvariable=self.gene_var, font=("Consolas", 10)).pack(
            side=tk.LEFT, fill=tk.X, expand=True, padx=(8, 0)
        )

        ttk.Label(sp_tab, text="Species List (one per line):", font=("Segoe UI", 10, "bold")).pack(anchor="w")
        sp_frame = ttk.Frame(sp_tab)
        sp_frame.pack(fill=tk.BOTH, expand=True, pady=(4, 0))
        self.sp_text = tk.Text(sp_frame, height=10, width=40, font=("Consolas", 10), undo=True)
        sp_scroll = ttk.Scrollbar(sp_frame, orient=tk.VERTICAL, command=self.sp_text.yview)
        self.sp_text.configure(yscrollcommand=sp_scroll.set)
        self.sp_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sp_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.sp_text.insert("1.0", SAMPLE_SPECIES)

        sp_btns = ttk.Frame(sp_tab)
        sp_btns.pack(fill=tk.X, pady=(6, 0))
        ttk.Button(sp_btns, text="Load Sample", command=self._load_sample_sp).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(sp_btns, text="Load File...", command=lambda: self._load_file(self.sp_text)).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(sp_btns, text="Clear", command=lambda: self.sp_text.delete("1.0", tk.END)).pack(side=tk.LEFT)

        # Tab 2: Accession Numbers
        acc_tab = ttk.Frame(self.input_notebook, padding=6)
        self.input_notebook.add(acc_tab, text="By Accession")

        ttk.Label(acc_tab, text="NCBI Accession Numbers", font=("Segoe UI", 10, "bold")).pack(anchor="w")
        ttk.Label(
            acc_tab,
            text="One per line. Optional label: ACCESSION,Label",
            foreground="#555555",
        ).pack(anchor="w", pady=(0, 4))

        acc_frame = ttk.Frame(acc_tab)
        acc_frame.pack(fill=tk.BOTH, expand=True)
        self.acc_text = tk.Text(acc_frame, height=11, width=40, font=("Consolas", 10), undo=True)
        acc_scroll = ttk.Scrollbar(acc_frame, orient=tk.VERTICAL, command=self.acc_text.yview)
        self.acc_text.configure(yscrollcommand=acc_scroll.set)
        self.acc_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        acc_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.acc_text.insert("1.0", SAMPLE_ACCESSIONS)

        acc_btns = ttk.Frame(acc_tab)
        acc_btns.pack(fill=tk.X, pady=(6, 0))
        ttk.Button(acc_btns, text="Load Sample", command=self._load_sample_acc).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(acc_btns, text="Load File...", command=lambda: self._load_file(self.acc_text)).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(acc_btns, text="Clear", command=lambda: self.acc_text.delete("1.0", tk.END)).pack(side=tk.LEFT)

        # Settings
        settings = ttk.LabelFrame(left, text="Pipeline Settings", padding=8)
        settings.pack(fill=tk.X, pady=(0, 8))

        ttk.Label(settings, text="Fetch & Build:").grid(row=0, column=0, sticky="w", pady=3)
        self.seq_type_var = tk.StringVar(value="all (DNA + mRNA + Protein)")
        ttk.Combobox(
            settings,
            textvariable=self.seq_type_var,
            values=["all (DNA + mRNA + Protein)", "protein", "mrna", "dna", "auto"],
            state="readonly",
            width=24,
        ).grid(row=0, column=1, sticky="ew", padx=(6, 0), pady=3)

        ttk.Label(settings, text="Distance Metric:").grid(row=1, column=0, sticky="w", pady=3)
        self.metric_var = tk.StringVar(value="auto")
        ttk.Combobox(
            settings,
            textvariable=self.metric_var,
            values=["auto", "pdist", "jc69", "k2p", "f81", "f84", "tn93", "hamming"],
            state="readonly",
            width=24,
        ).grid(row=1, column=1, sticky="ew", padx=(6, 0), pady=3)

        self.auto_cds_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(
            settings,
            text="Auto-extract CDS for long mRNA (>5,000 nt)",
            variable=self.auto_cds_var,
        ).grid(row=2, column=0, columnspan=2, sticky="w", pady=(6, 2))
        settings.columnconfigure(1, weight=1)

        # Output directory
        out_frame = ttk.LabelFrame(left, text="Output Folder", padding=8)
        out_frame.pack(fill=tk.X, pady=(0, 8))
        self.out_var = tk.StringVar(value=str(self.current_out_dir))
        ttk.Entry(out_frame, textvariable=self.out_var).pack(fill=tk.X, pady=(0, 6))
        out_btns = ttk.Frame(out_frame)
        out_btns.pack(fill=tk.X)
        ttk.Button(out_btns, text="Browse...", command=self._browse_out).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(out_btns, text="Open Folder", command=self._open_out).pack(side=tk.LEFT)

        # Run button & progress
        self.run_btn = ttk.Button(left, text="Fetch, Align & Build All 3 Trees", command=self._start_pipeline)
        self.run_btn.pack(fill=tk.X, ipady=6, pady=(0, 6))

        self.progress = ttk.Progressbar(left, mode="indeterminate")
        self.progress.pack(fill=tk.X, pady=(0, 6))

        ttk.Label(left, text="Run Log:", font=("Segoe UI", 9, "bold")).pack(anchor="w")
        log_frame = ttk.Frame(left)
        log_frame.pack(fill=tk.BOTH, expand=True)
        self.log_text = tk.Text(log_frame, height=7, width=40, font=("Consolas", 9), state=tk.DISABLED)
        log_scroll = ttk.Scrollbar(log_frame, orient=tk.VERTICAL, command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=log_scroll.set)
        self.log_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        log_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        # --- Right Results Panel ---
        right = ttk.Frame(main_pane)
        main_pane.add(right, weight=1)

        ds_bar = ttk.Frame(right)
        ds_bar.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(ds_bar, text="Dataset View:", font=("Segoe UI", 10, "bold")).pack(side=tk.LEFT, padx=(0, 8))
        self.dataset_combo = ttk.Combobox(
            ds_bar,
            textvariable=self.active_dataset_var,
            values=[],
            state="readonly",
            width=18,
        )
        self.dataset_combo.pack(side=tk.LEFT)
        self.dataset_combo.bind("<<ComboboxSelected>>", lambda _e: self._on_dataset_selected())

        self.notebook = ttk.Notebook(right)
        self.notebook.pack(fill=tk.BOTH, expand=True)

        for tab_key, tab_title in [
            ("Combined", "Combined Trees (JPG)"),
            ("UPGMA", "UPGMA (JPG)"),
            ("NJ", "NJ (JPG)"),
            ("BME", "BME (JPG)"),
        ]:
            frame = ttk.Frame(self.notebook)
            self.notebook.add(frame, text=tab_title)
            lbl = ttk.Label(frame, text="Run the pipeline to preview the tree JPG.", anchor="center")
            lbl.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
            lbl.bind("<Configure>", lambda _e, k=tab_key: self._refresh_image(k))
            self.image_labels[tab_key] = lbl

        dm_frame = ttk.Frame(self.notebook)
        self.notebook.add(dm_frame, text="Distance Matrix")
        self.dm_text = tk.Text(dm_frame, font=("Consolas", 10), wrap=tk.NONE)
        dm_y = ttk.Scrollbar(dm_frame, orient=tk.VERTICAL, command=self.dm_text.yview)
        dm_x = ttk.Scrollbar(dm_frame, orient=tk.HORIZONTAL, command=self.dm_text.xview)
        self.dm_text.configure(yscrollcommand=dm_y.set, xscrollcommand=dm_x.set)
        dm_y.pack(side=tk.RIGHT, fill=tk.Y)
        dm_x.pack(side=tk.BOTTOM, fill=tk.X)
        self.dm_text.pack(fill=tk.BOTH, expand=True)

        info_frame = ttk.Frame(self.notebook)
        self.notebook.add(info_frame, text="Alignment & Newick")
        self.info_text = tk.Text(info_frame, font=("Consolas", 10), wrap=tk.WORD)
        info_y = ttk.Scrollbar(info_frame, orient=tk.VERTICAL, command=self.info_text.yview)
        self.info_text.configure(yscrollcommand=info_y.set)
        info_y.pack(side=tk.RIGHT, fill=tk.Y)
        self.info_text.pack(fill=tk.BOTH, expand=True)

    def _load_sample_acc(self) -> None:
        self.acc_text.delete("1.0", tk.END)
        self.acc_text.insert("1.0", SAMPLE_ACCESSIONS)

    def _load_sample_sp(self) -> None:
        self.gene_var.set("NRIP1")
        self.sp_text.delete("1.0", tk.END)
        self.sp_text.insert("1.0", SAMPLE_SPECIES)

    def _load_file(self, target_widget: tk.Text) -> None:
        path = filedialog.askopenfilename(
            title="Select Input List",
            filetypes=[("Text / CSV files", "*.txt *.csv *.tsv"), ("All files", "*.*")],
        )
        if path:
            content = Path(path).read_text(encoding="utf-8", errors="replace")
            target_widget.delete("1.0", tk.END)
            target_widget.insert("1.0", content)

    def _browse_out(self) -> None:
        chosen = filedialog.askdirectory(title="Select Output Folder")
        if chosen:
            self.out_var.set(chosen)

    def _open_out(self) -> None:
        out_path = Path(self.out_var.get().strip())
        out_path.mkdir(parents=True, exist_ok=True)
        os.startfile(str(out_path))

    def _append_log(self, msg: str) -> None:
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.insert(tk.END, msg + "\n")
        self.log_text.see(tk.END)
        self.log_text.configure(state=tk.DISABLED)

    def _start_pipeline(self) -> None:
        mode_idx = self.input_notebook.index(self.input_notebook.select())
        out_dir = Path(self.out_var.get().strip() or str(self.current_out_dir))
        seq_choice = self.seq_type_var.get()
        metric = self.metric_var.get()
        auto_cds = self.auto_cds_var.get()

        if mode_idx == 0:
            gene_name = self.gene_var.get().strip()
            species_list = parse_species_lines(self.sp_text.get("1.0", tk.END))
            if not gene_name:
                messagebox.showwarning("Missing Gene Name", "Please enter a gene name (e.g. NRIP1).")
                return
            if len(species_list) < 3:
                messagebox.showwarning("Need More Species", "Please enter at least 3 species names.")
                return
            entries = []
        else:
            entries = parse_accession_lines(self.acc_text.get("1.0", tk.END))
            if len(entries) < 3:
                messagebox.showwarning("Need More Accessions", "Please enter at least 3 NCBI accession numbers.")
                return
            if seq_choice.startswith("all"):
                messagebox.showinfo(
                    "Accession Mode",
                    "In 'By Accession' mode, 'auto' will be used for your accession list. "
                    "Use 'By Species + Gene' to fetch DNA + mRNA + Protein together.",
                )
                seq_choice = "auto"
            gene_name = ""
            species_list = []

        self.run_btn.configure(state=tk.DISABLED)
        self.progress.start(12)
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.delete("1.0", tk.END)
        self.log_text.configure(state=tk.DISABLED)

        def worker() -> None:
            try:
                log_fn = lambda m: self.log_queue.put(m)
                if mode_idx == 0:
                    if seq_choice.startswith("all"):
                        res_map = run_species_gene_all_pipeline(
                            gene_name=gene_name,
                            species_list=species_list,
                            out_dir=out_dir,
                            auto_cds=auto_cds,
                            log=log_fn,
                        )
                    elif seq_choice == "dna":
                        res_map = {
                            "DNA": run_genomic_dna_pipeline(
                                gene_name=gene_name,
                                species_list=species_list,
                                out_dir=out_dir / "dna",
                                metric=metric,
                                log=log_fn,
                            )
                        }
                    else:
                        t_key = "dna" if seq_choice == "mrna" else ("protein" if seq_choice == "auto" else seq_choice)
                        label = "mRNA" if t_key == "dna" else "Protein"
                        resolved = resolve_species_gene_to_accessions(
                            gene_name=gene_name,
                            species_list=species_list,
                            seq_type=t_key,
                            log=log_fn,
                        )
                        res_map = {
                            label: run_accession_pipeline(
                                entries=resolved,
                                out_dir=out_dir / label.lower(),
                                seq_type=t_key,
                                metric=metric,
                                auto_cds=auto_cds,
                                log=log_fn,
                            )
                        }
                else:
                    t_key = "dna" if seq_choice == "mrna" else seq_choice
                    res = run_accession_pipeline(
                        entries=entries,
                        out_dir=out_dir,
                        seq_type=t_key,
                        metric=metric,
                        auto_cds=auto_cds,
                        log=log_fn,
                    )
                    res_map = {str(res["seq_type"]).upper(): res}

                self.result_queue.put(("ok", (out_dir, res_map)))
            except Exception as exc:
                self.result_queue.put(("err", str(exc)))

        threading.Thread(target=worker, daemon=True).start()

    def _refresh_image(self, key: str) -> None:
        img = self.raw_images.get(key)
        lbl = self.image_labels.get(key)
        if img is None or lbl is None:
            return
        w = max(lbl.winfo_width() - 16, 200)
        h = max(lbl.winfo_height() - 16, 200)
        copy = img.copy()
        copy.thumbnail((w, h), Image.Resampling.LANCZOS)
        photo = ImageTk.PhotoImage(copy)
        self.image_refs[key] = photo
        lbl.configure(image=photo, text="")

    def _on_dataset_selected(self) -> None:
        ds_name = self.active_dataset_var.get()
        if ds_name in self.all_datasets:
            self._display_dataset(self.all_datasets[ds_name])

    def _display_dataset(self, res: dict) -> None:
        jpg_paths: dict[str, Path] = res["jpg_paths"]
        for key, path in jpg_paths.items():
            with Image.open(path) as im:
                self.raw_images[key] = im.convert("RGB")
            self._refresh_image(key)

        dm = res["distance_matrix"]
        self.dm_text.delete("1.0", tk.END)
        header = "\t".join(["ID"] + list(dm.ids))
        lines = [header]
        for rid, row in zip(dm.ids, dm.data):
            lines.append("\t".join([rid] + [f"{v:.5f}" for v in row]))
        self.dm_text.insert("1.0", "\n".join(lines))

        self.info_text.delete("1.0", tk.END)
        info_lines = [
            f"Sequence Type: {res['seq_type']}",
            f"Distance Metric: {res['metric']}",
            f"Output Folder: {res['out_dir']}",
            "",
            "=== Alignment / Distance Info ===",
            str(res["msa"]),
            "",
        ]
        for name, tree in res["trees"].items():
            info_lines.append(f"=== {name} Newick ===")
            info_lines.append(str(tree).strip())
            info_lines.append("")
        self.info_text.insert("1.0", "\n".join(info_lines))

    def _poll_queues(self) -> None:
        while not self.log_queue.empty():
            self._append_log(self.log_queue.get_nowait())

        while not self.result_queue.empty():
            status, payload = self.result_queue.get_nowait()
            self.progress.stop()
            self.run_btn.configure(state=tk.NORMAL)
            if status == "ok":
                out_dir, res_map = payload  # type: ignore[misc]
                self.all_datasets = res_map
                names = list(res_map.keys())
                self.dataset_combo.configure(values=names)
                self.active_dataset_var.set(names[0])
                self._display_dataset(res_map[names[0]])
                self.notebook.select(0)
                messagebox.showinfo(
                    "Complete",
                    f"Pipeline finished for: {', '.join(names)}!\nResults saved to:\n{out_dir}",
                )
            else:
                self._append_log(f"ERROR: {payload}")
                messagebox.showerror("Pipeline Error", str(payload))

        self.root.after(100, self._poll_queues)


def _run_self_test() -> None:
    """Headless verification for frozen PyInstaller executable."""
    entries = parse_accession_lines(
        "XP_054180843.1,Homo_sapiens\nXP_063659808.1,Pan_troglodytes\nNP_001345167.1,Mus_musculus"
    )
    with tempfile.TemporaryDirectory() as tmp:
        res = run_accession_pipeline(entries, Path(tmp), seq_type="protein", metric="pdist")
        assert (Path(tmp) / "trees_combined.jpg").exists()
        assert len(res["trees"]) == 3
    print("SELF_TEST_OK")


def main() -> None:
    if "--self-test" in sys.argv:
        _run_self_test()
        return
    root = tk.Tk()
    PhyloApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
