"""Windows Desktop App (Tkinter) for scikit-bio Accession-to-Trees Pipeline."""

from __future__ import annotations

import os
import queue
import sys
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from PIL import Image, ImageTk

from phylo_core import parse_accession_lines, run_accession_pipeline


SAMPLE_ACCESSIONS = """# Enter one NCBI accession per line (optional custom label after comma or space)
XP_054180843.1,Homo_sapiens
XP_063659808.1,Pan_troglodytes
NP_001345167.1,Mus_musculus
NP_001094030.1,Rattus_norvegicus
XP_046765224.1,Gallus_gallus
"""


class PhyloApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title("scikit-bio Phylogenetic Pipeline (UPGMA / NJ / BME)")
        self.root.geometry("1260x800")
        self.root.minsize(1000, 660)

        self.log_queue: queue.Queue[str] = queue.Queue()
        self.result_queue: queue.Queue[tuple[str, object]] = queue.Queue()
        self.image_refs: dict[str, ImageTk.PhotoImage] = {}
        self.raw_images: dict[str, Image.Image] = {}
        self.image_labels: dict[str, ttk.Label] = {}
        self.current_out_dir = Path.home() / "Documents" / "skbio_phylo_results"

        self._build_ui()
        self._poll_queues()

    def _build_ui(self) -> None:
        style = ttk.Style()
        if "vista" in style.theme_names():
            style.theme_use("vista")

        main_pane = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)

        # --- Left Control Panel ---
        left = ttk.Frame(main_pane, width=360)
        main_pane.add(left, weight=0)

        ttk.Label(left, text="NCBI Accession Numbers", font=("Segoe UI", 11, "bold")).pack(anchor="w")
        ttk.Label(
            left,
            text="One per line. Optional label: ACCESSION,Label",
            foreground="#555555",
        ).pack(anchor="w", pady=(0, 4))

        acc_frame = ttk.Frame(left)
        acc_frame.pack(fill=tk.BOTH, expand=True)
        self.acc_text = tk.Text(acc_frame, height=14, width=40, font=("Consolas", 10), undo=True)
        acc_scroll = ttk.Scrollbar(acc_frame, orient=tk.VERTICAL, command=self.acc_text.yview)
        self.acc_text.configure(yscrollcommand=acc_scroll.set)
        self.acc_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        acc_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.acc_text.insert("1.0", SAMPLE_ACCESSIONS)

        btn_row = ttk.Frame(left)
        btn_row.pack(fill=tk.X, pady=(6, 10))
        ttk.Button(btn_row, text="Load Sample", command=self._load_sample).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(btn_row, text="Load File...", command=self._load_file).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(btn_row, text="Clear", command=lambda: self.acc_text.delete("1.0", tk.END)).pack(side=tk.LEFT)

        # Settings
        settings = ttk.LabelFrame(left, text="Pipeline Settings", padding=8)
        settings.pack(fill=tk.X, pady=(0, 10))

        ttk.Label(settings, text="Sequence Type:").grid(row=0, column=0, sticky="w", pady=3)
        self.seq_type_var = tk.StringVar(value="auto")
        ttk.Combobox(
            settings,
            textvariable=self.seq_type_var,
            values=["auto", "protein", "dna"],
            state="readonly",
            width=18,
        ).grid(row=0, column=1, sticky="ew", padx=(6, 0), pady=3)

        ttk.Label(settings, text="Distance Metric:").grid(row=1, column=0, sticky="w", pady=3)
        self.metric_var = tk.StringVar(value="auto")
        ttk.Combobox(
            settings,
            textvariable=self.metric_var,
            values=["auto", "pdist", "jc69", "k2p", "f81", "f84", "tn93", "hamming"],
            state="readonly",
            width=18,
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
        out_frame.pack(fill=tk.X, pady=(0, 10))
        self.out_var = tk.StringVar(value=str(self.current_out_dir))
        ttk.Entry(out_frame, textvariable=self.out_var).pack(fill=tk.X, pady=(0, 6))
        out_btns = ttk.Frame(out_frame)
        out_btns.pack(fill=tk.X)
        ttk.Button(out_btns, text="Browse...", command=self._browse_out).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(out_btns, text="Open Folder", command=self._open_out).pack(side=tk.LEFT)

        # Run button & progress
        self.run_btn = ttk.Button(left, text="Run Alignment & Build 3 Trees", command=self._start_pipeline)
        self.run_btn.pack(fill=tk.X, ipady=6, pady=(0, 6))

        self.progress = ttk.Progressbar(left, mode="indeterminate")
        self.progress.pack(fill=tk.X, pady=(0, 6))

        ttk.Label(left, text="Run Log:", font=("Segoe UI", 9, "bold")).pack(anchor="w")
        log_frame = ttk.Frame(left)
        log_frame.pack(fill=tk.BOTH, expand=True)
        self.log_text = tk.Text(log_frame, height=8, width=40, font=("Consolas", 9), state=tk.DISABLED)
        log_scroll = ttk.Scrollbar(log_frame, orient=tk.VERTICAL, command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=log_scroll.set)
        self.log_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        log_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        # --- Right Results Notebook ---
        right = ttk.Frame(main_pane)
        main_pane.add(right, weight=1)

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

        # Distance Matrix Tab
        dm_frame = ttk.Frame(self.notebook)
        self.notebook.add(dm_frame, text="Distance Matrix")
        self.dm_text = tk.Text(dm_frame, font=("Consolas", 10), wrap=tk.NONE)
        dm_y = ttk.Scrollbar(dm_frame, orient=tk.VERTICAL, command=self.dm_text.yview)
        dm_x = ttk.Scrollbar(dm_frame, orient=tk.HORIZONTAL, command=self.dm_text.xview)
        self.dm_text.configure(yscrollcommand=dm_y.set, xscrollcommand=dm_x.set)
        dm_y.pack(side=tk.RIGHT, fill=tk.Y)
        dm_x.pack(side=tk.BOTTOM, fill=tk.X)
        self.dm_text.pack(fill=tk.BOTH, expand=True)

        # Alignment & Newick Tab
        info_frame = ttk.Frame(self.notebook)
        self.notebook.add(info_frame, text="Alignment & Newick")
        self.info_text = tk.Text(info_frame, font=("Consolas", 10), wrap=tk.WORD)
        info_y = ttk.Scrollbar(info_frame, orient=tk.VERTICAL, command=self.info_text.yview)
        self.info_text.configure(yscrollcommand=info_y.set)
        info_y.pack(side=tk.RIGHT, fill=tk.Y)
        self.info_text.pack(fill=tk.BOTH, expand=True)

    def _load_sample(self) -> None:
        self.acc_text.delete("1.0", tk.END)
        self.acc_text.insert("1.0", SAMPLE_ACCESSIONS)

    def _load_file(self) -> None:
        path = filedialog.askopenfilename(
            title="Select Accession List",
            filetypes=[("Text / CSV files", "*.txt *.csv *.tsv"), ("All files", "*.*")],
        )
        if path:
            content = Path(path).read_text(encoding="utf-8", errors="replace")
            self.acc_text.delete("1.0", tk.END)
            self.acc_text.insert("1.0", content)

    def _browse_out(self) -> None:
        chosen = filedialog.askdirectory(title="Select Output Folder")
        if chosen:
            self.out_var.set(chosen)

    def _open_out(self) -> None:
        out_path = Path(self.out_var.get().strip())
        out_path.mkdir(parents=True, exist_ok=True)
        os.startfile(str(out_path))  # Windows explorer

    def _append_log(self, msg: str) -> None:
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.insert(tk.END, msg + "\n")
        self.log_text.see(tk.END)
        self.log_text.configure(state=tk.DISABLED)

    def _start_pipeline(self) -> None:
        entries = parse_accession_lines(self.acc_text.get("1.0", tk.END))
        if len(entries) < 3:
            messagebox.showwarning("Need More Accessions", "Please enter at least 3 NCBI accession numbers.")
            return

        out_dir = Path(self.out_var.get().strip() or str(self.current_out_dir))
        seq_type = self.seq_type_var.get()
        metric = self.metric_var.get()
        auto_cds = self.auto_cds_var.get()

        self.run_btn.configure(state=tk.DISABLED)
        self.progress.start(12)
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.delete("1.0", tk.END)
        self.log_text.configure(state=tk.DISABLED)

        def worker() -> None:
            try:
                res = run_accession_pipeline(
                    entries=entries,
                    out_dir=out_dir,
                    seq_type=seq_type,
                    metric=metric,
                    auto_cds=auto_cds,
                    log=lambda m: self.log_queue.put(m),
                )
                self.result_queue.put(("ok", res))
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

    def _display_results(self, res: dict) -> None:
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
            "=== Multiple Sequence Alignment ===",
            str(res["msa"]),
            "",
        ]
        for name, tree in res["trees"].items():
            info_lines.append(f"=== {name} Newick ===")
            info_lines.append(str(tree).strip())
            info_lines.append("")
        self.info_text.insert("1.0", "\n".join(info_lines))
        self.notebook.select(0)

    def _poll_queues(self) -> None:
        while not self.log_queue.empty():
            self._append_log(self.log_queue.get_nowait())

        while not self.result_queue.empty():
            status, payload = self.result_queue.get_nowait()
            self.progress.stop()
            self.run_btn.configure(state=tk.NORMAL)
            if status == "ok":
                self._display_results(payload)  # type: ignore[arg-type]
                messagebox.showinfo("Complete", f"Pipeline finished!\nResults saved to:\n{payload['out_dir']}")
            else:
                self._append_log(f"ERROR: {payload}")
                messagebox.showerror("Pipeline Error", str(payload))

        self.root.after(100, self._poll_queues)


def main() -> None:
    root = tk.Tk()
    PhyloApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
