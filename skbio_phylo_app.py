"""Windows Desktop App (Tkinter) for PhyloTree (scikit-bio DNA / mRNA / Protein Pipeline)."""

from __future__ import annotations

import os
import queue
import sys
import tempfile
import threading
import tkinter as tk
import webbrowser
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

NAVY = "#0f2439"
TEAL = "#129b8a"
TEAL_HOVER = "#0e8072"
BG_LIGHT = "#f4f7f9"
TEXT_MUTED = "#5a6b7c"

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


def _asset_path(filename: str) -> Path:
    """Resolve asset path in both development and PyInstaller frozen builds."""
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent))
    return base / "assets" / filename


class PhyloApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title("PhyloTree — Phylogenetic Analysis")
        self.root.geometry("1340x880")
        self.root.minsize(1060, 720)
        self.root.configure(bg=BG_LIGHT)

        ico_path = _asset_path("phylotree.ico")
        if ico_path.exists():
            try:
                self.root.iconbitmap(str(ico_path))
            except Exception:
                pass

        self.log_queue: queue.Queue[str] = queue.Queue()
        self.result_queue: queue.Queue[tuple[str, object]] = queue.Queue()
        self.image_refs: dict[str, ImageTk.PhotoImage] = {}
        self.raw_images: dict[str, Image.Image] = {}
        self.image_labels: dict[str, ttk.Label] = {}
        self.all_datasets: dict[str, dict] = {}
        self.active_dataset_var = tk.StringVar(value="")
        self.status_var = tk.StringVar(value="Ready")
        self.current_out_dir = Path.home() / "Documents" / "PhyloTree_results"
        self.header_icon_ref: ImageTk.PhotoImage | None = None
        self.about_banner_ref: ImageTk.PhotoImage | None = None

        self._build_ui()
        self._poll_queues()

    def _build_ui(self) -> None:
        style = ttk.Style()
        if "vista" in style.theme_names():
            style.theme_use("vista")
        style.configure("TFrame", background=BG_LIGHT)
        style.configure("TLabel", background=BG_LIGHT)
        style.configure("TLabelframe", background=BG_LIGHT)
        style.configure("TLabelframe.Label", background=BG_LIGHT, font=("Segoe UI", 9, "bold"), foreground=NAVY)

        # --- Top Branded Header ---
        header = tk.Frame(self.root, bg=NAVY, height=68)
        header.pack(fill=tk.X, side=tk.TOP)
        header.pack_propagate(False)

        icon_png = _asset_path("phylotree_icon.png")
        if icon_png.exists():
            with Image.open(icon_png) as im:
                im_resized = im.resize((46, 46), Image.Resampling.LANCZOS)
                self.header_icon_ref = ImageTk.PhotoImage(im_resized)
            tk.Label(header, image=self.header_icon_ref, bg=NAVY).pack(side=tk.LEFT, padx=(16, 10), pady=10)

        title_box = tk.Frame(header, bg=NAVY)
        title_box.pack(side=tk.LEFT, pady=10)
        name_row = tk.Frame(title_box, bg=NAVY)
        name_row.pack(anchor="w")
        tk.Label(name_row, text="Phylo", font=("Segoe UI", 17, "bold"), fg="#ffffff", bg=NAVY).pack(side=tk.LEFT)
        tk.Label(name_row, text="Tree", font=("Segoe UI", 17, "bold"), fg=TEAL, bg=NAVY).pack(side=tk.LEFT)
        tk.Label(
            title_box,
            text="PHYLOGENETIC ANALYSIS  •  Explore evolutionary relationships",
            font=("Segoe UI", 9),
            fg="#b7c6d4",
            bg=NAVY,
        ).pack(anchor="w")

        right_hdr = tk.Frame(header, bg=NAVY)
        right_hdr.pack(side=tk.RIGHT, padx=16)

        self.status_badge = tk.Label(
            right_hdr,
            textvariable=self.status_var,
            font=("Segoe UI", 9, "bold"),
            fg="#ffffff",
            bg="#1e3a57",
            padx=12,
            pady=4,
        )
        self.status_badge.pack(side=tk.LEFT, padx=(0, 10))

        about_btn = tk.Button(
            right_hdr,
            text="About & Credits",
            font=("Segoe UI", 9, "bold"),
            fg="#ffffff",
            bg=TEAL,
            activebackground=TEAL_HOVER,
            activeforeground="#ffffff",
            relief=tk.FLAT,
            padx=12,
            pady=4,
            cursor="hand2",
            command=self._show_about,
        )
        about_btn.pack(side=tk.LEFT)

        # --- Main Content PanedWindow ---
        main_pane = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=12, pady=(10, 6))

        # --- Left Control Panel ---
        left = ttk.Frame(main_pane, width=400)
        main_pane.add(left, weight=0)

        self.input_notebook = ttk.Notebook(left)
        self.input_notebook.pack(fill=tk.BOTH, expand=True, pady=(0, 8))

        # Tab 1 (Default): Species + Gene Name
        sp_tab = ttk.Frame(self.input_notebook, padding=8)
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
        self.sp_text = tk.Text(sp_frame, height=10, width=40, font=("Consolas", 10), undo=True, relief=tk.SOLID, bd=1)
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
        acc_tab = ttk.Frame(self.input_notebook, padding=8)
        self.input_notebook.add(acc_tab, text="By Accession")

        ttk.Label(acc_tab, text="NCBI Accession Numbers", font=("Segoe UI", 10, "bold")).pack(anchor="w")
        ttk.Label(
            acc_tab,
            text="One per line. Optional label: ACCESSION,Label",
            foreground=TEXT_MUTED,
        ).pack(anchor="w", pady=(0, 4))

        acc_frame = ttk.Frame(acc_tab)
        acc_frame.pack(fill=tk.BOTH, expand=True)
        self.acc_text = tk.Text(acc_frame, height=10, width=40, font=("Consolas", 10), undo=True, relief=tk.SOLID, bd=1)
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
            width=25,
        ).grid(row=0, column=1, sticky="ew", padx=(6, 0), pady=3)

        ttk.Label(settings, text="Distance Metric:").grid(row=1, column=0, sticky="w", pady=3)
        self.metric_var = tk.StringVar(value="auto")
        ttk.Combobox(
            settings,
            textvariable=self.metric_var,
            values=["auto", "pdist", "jc69", "k2p", "f81", "f84", "tn93", "hamming"],
            state="readonly",
            width=25,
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

        # Primary Run Button
        self.run_btn = tk.Button(
            left,
            text="Fetch, Align & Build All 3 Trees",
            font=("Segoe UI", 10, "bold"),
            fg="#ffffff",
            bg=TEAL,
            activebackground=TEAL_HOVER,
            activeforeground="#ffffff",
            relief=tk.FLAT,
            pady=9,
            cursor="hand2",
            command=self._start_pipeline,
        )
        self.run_btn.pack(fill=tk.X, pady=(0, 6))

        self.progress = ttk.Progressbar(left, mode="indeterminate")
        self.progress.pack(fill=tk.X, pady=(0, 6))

        ttk.Label(left, text="Execution Log:", font=("Segoe UI", 9, "bold"), foreground=NAVY).pack(anchor="w")
        log_frame = ttk.Frame(left)
        log_frame.pack(fill=tk.BOTH, expand=True)
        self.log_text = tk.Text(
            log_frame, height=6, width=40, font=("Consolas", 9), state=tk.DISABLED, relief=tk.SOLID, bd=1
        )
        log_scroll = ttk.Scrollbar(log_frame, orient=tk.VERTICAL, command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=log_scroll.set)
        self.log_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        log_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        # --- Right Results Panel ---
        right = ttk.Frame(main_pane)
        main_pane.add(right, weight=1)

        ds_bar = ttk.Frame(right)
        ds_bar.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(ds_bar, text="Dataset View:", font=("Segoe UI", 10, "bold"), foreground=NAVY).pack(
            side=tk.LEFT, padx=(0, 8)
        )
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
            lbl = ttk.Label(frame, text="Run the pipeline to preview the 300 DPI tree JPG.", anchor="center")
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

        # --- Footer Credits Bar ---
        footer = tk.Frame(self.root, bg="#e6ecf2", height=28)
        footer.pack(fill=tk.X, side=tk.BOTTOM)
        footer.pack_propagate(False)

        tk.Label(
            footer,
            text="Powered by ",
            font=("Segoe UI", 8),
            fg=TEXT_MUTED,
            bg="#e6ecf2",
        ).pack(side=tk.LEFT, padx=(12, 0))

        skbio_link = tk.Label(
            footer,
            text="scikit-bio (BSD-3-Clause)",
            font=("Segoe UI", 8, "underline"),
            fg=NAVY,
            bg="#e6ecf2",
            cursor="hand2",
        )
        skbio_link.pack(side=tk.LEFT)
        skbio_link.bind("<Button-1>", lambda _e: webbrowser.open("https://github.com/scikit-bio/scikit-bio"))

        tk.Label(
            footer,
            text="  |  Created by Tafsirul22 & Antigravity  |  Data: NCBI Entrez",
            font=("Segoe UI", 8),
            fg=TEXT_MUTED,
            bg="#e6ecf2",
        ).pack(side=tk.LEFT)

    def _show_about(self) -> None:
        win = tk.Toplevel(self.root)
        win.title("About & Credits — PhyloTree")
        win.geometry("560x460")
        win.resizable(False, False)
        win.configure(bg="#ffffff")
        win.transient(self.root)
        win.grab_set()

        ico_path = _asset_path("phylotree.ico")
        if ico_path.exists():
            try:
                win.iconbitmap(str(ico_path))
            except Exception:
                pass

        banner_path = _asset_path("phylotree_banner.png")
        if banner_path.exists():
            with Image.open(banner_path) as im:
                im_copy = im.copy()
                im_copy.thumbnail((500, 160), Image.Resampling.LANCZOS)
                self.about_banner_ref = ImageTk.PhotoImage(im_copy)
            tk.Label(win, image=self.about_banner_ref, bg="#ffffff").pack(pady=(14, 6))

        body = tk.Frame(win, bg="#ffffff", padx=24)
        body.pack(fill=tk.BOTH, expand=True)

        tk.Label(
            body,
            text="Version 1.0.0  •  Open Source (BSD-3-Clause License)",
            font=("Segoe UI", 9, "bold"),
            fg=TEAL,
            bg="#ffffff",
        ).pack(anchor="w", pady=(0, 8))

        tk.Label(
            body,
            text="Upstream Library Credit:",
            font=("Segoe UI", 9, "bold"),
            fg=NAVY,
            bg="#ffffff",
        ).pack(anchor="w")

        link = tk.Label(
            body,
            text="https://github.com/scikit-bio/scikit-bio  (BSD-3-Clause)",
            font=("Segoe UI", 9, "underline"),
            fg="#0b66c3",
            bg="#ffffff",
            cursor="hand2",
        )
        link.pack(anchor="w", pady=(0, 8))
        link.bind("<Button-1>", lambda _e: webbrowser.open("https://github.com/scikit-bio/scikit-bio"))

        credits_text = (
            "scikit-bio provides the core bioinformatics structures, progressive multiple "
            "sequence alignment, pairwise distance matrices, and UPGMA / NJ / BME tree algorithms.\n\n"
            "Contributors & Acknowledgments:\n"
            "• Tafsirul22 (Project Lead & Domain Direction): Defined the pipeline architecture, "
            "NRIP1 multi-species benchmark queries, DNA/mRNA/Protein workflow, and Windows app design.\n"
            "• Antigravity (AI Engineering Assistant): Implemented the scikit-bio pipeline, "
            "300 DPI tree renderer, Tkinter desktop UI, and PyInstaller / Inno Setup packaging."
        )
        tk.Label(
            body,
            text=credits_text,
            font=("Segoe UI", 9),
            fg="#2c3e50",
            bg="#ffffff",
            justify=tk.LEFT,
            wraplength=510,
        ).pack(anchor="w", pady=(0, 12))

        tk.Button(
            win,
            text="Close",
            font=("Segoe UI", 9, "bold"),
            fg="#ffffff",
            bg=NAVY,
            relief=tk.FLAT,
            padx=20,
            pady=5,
            cursor="hand2",
            command=win.destroy,
        ).pack(pady=(0, 14))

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

        self.run_btn.configure(state=tk.DISABLED, bg="#7aa6a1")
        self.status_var.set("Running...")
        self.status_badge.configure(bg=TEAL)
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
            self.run_btn.configure(state=tk.NORMAL, bg=TEAL)
            if status == "ok":
                out_dir, res_map = payload  # type: ignore[misc]
                self.all_datasets = res_map
                names = list(res_map.keys())
                self.dataset_combo.configure(values=names)
                self.active_dataset_var.set(names[0])
                self._display_dataset(res_map[names[0]])
                self.notebook.select(0)
                self.status_var.set("Complete")
                self.status_badge.configure(bg="#1b7a43")
                messagebox.showinfo(
                    "Complete",
                    f"Pipeline finished for: {', '.join(names)}!\nResults saved to:\n{out_dir}",
                )
            else:
                self.status_var.set("Error")
                self.status_badge.configure(bg="#b02a37")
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
