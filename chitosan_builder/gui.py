from __future__ import annotations

import tkinter as tk
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, ttk

import numpy as np
from PIL import Image, ImageTk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

from .molecule import ChainState, apply_transforms, build_chain, load_templates, replace_sequence_preserving_controls
from .sdf import write_sdf
from .sxm import SxmData, SxmFrame, load_sxm_data

ATOM_COLORS = {"C": "#303030", "O": "#d62728", "N": "#1f77b4", "H": "#c8c8c8"}
ATOM_RADIUS = {"C": 8, "O": 8, "N": 9, "H": 5}
COLORMAPS = ["gray", "hot", "viridis", "blue-red"]
VIEW_MODES = ["2D overlay", "3D molecule"]


class ChitosanBuilderApp(tk.Tk):
    def __init__(self, root_dir: Path):
        super().__init__()
        self.root_dir = root_dir
        self.title("Chitosan STM Builder")
        self.geometry("1250x820")

        self.templates = load_templates(root_dir)
        self.sequence = tk.StringVar(value="AAAA")
        self.status = tk.StringVar(value="Ready")
        self.view_mode = tk.StringVar(value="2D overlay")
        self.selected_unit = tk.StringVar(value="Unit 1")
        self.placement_vars = [tk.DoubleVar(value=0.0) for _ in range(6)]
        self.unit_torsion_vars = [tk.DoubleVar(value=0.0) for _ in range(4)]
        self.ring_color = tk.StringVar(value="#f4d58d")
        self.ring_opacity = tk.DoubleVar(value=0.35)
        self.colormap = tk.StringVar(value="gray")
        self.sxm_channel = tk.StringVar(value="")
        self.mirror_x = tk.BooleanVar(value=False)
        self.mirror_y = tk.BooleanVar(value=False)
        self.molecule_scale = tk.DoubleVar(value=1.0)
        self.atom_radius_scale = tk.DoubleVar(value=1.0)
        self.contrast_low = tk.DoubleVar(value=1.0)
        self.contrast_high = tk.DoubleVar(value=99.0)
        self.gaussian_enabled = tk.BooleanVar(value=False)
        self.gaussian_sigma = tk.DoubleVar(value=1.0)
        self.cosine_filter_enabled = tk.BooleanVar(value=False)
        self.cosine_cutoff = tk.DoubleVar(value=0.08)
        self.cosine_strength = tk.DoubleVar(value=1.0)
        self.steric_status = tk.StringVar(value="Steric: OK")
        self.torsions: dict[int, tuple[float, float, float]] = {}
        self.c2n_torsions: dict[int, float] = {}
        self.c1c4_flips: dict[int, float] = {}
        self.base_state: ChainState | None = None
        self.current_state: ChainState | None = None
        self.background_photo: ImageTk.PhotoImage | None = None
        self.background_photo_size: tuple[int, int] | None = None
        self.background_display_size: tuple[int, int] | None = None
        self.background_scan_range_nm: tuple[float, float] | None = None
        self.background_image: Image.Image | None = None
        self.background_note = ""
        self.background_dirty = True
        self.sxm_data: SxmData | None = None
        self.mpl_figure: Figure | None = None
        self.mpl_canvas: FigureCanvasTkAgg | None = None
        self.mpl_toolbar: NavigationToolbar2Tk | None = None
        self.mpl_axes = None
        self.mpl_frame: ttk.Frame | None = None

        self._build_ui()
        self.rebuild_chain(reset_torsions=True)

    def _build_ui(self) -> None:
        main = ttk.Frame(self)
        main.pack(fill=tk.BOTH, expand=True)
        left = ttk.Frame(main)
        left.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        right_canvas = tk.Canvas(main, width=360, highlightthickness=0)
        right_scrollbar = ttk.Scrollbar(main, orient=tk.VERTICAL, command=right_canvas.yview)
        right_canvas.configure(yscrollcommand=right_scrollbar.set)
        right_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        right_canvas.pack(side=tk.RIGHT, fill=tk.Y, padx=(0, 8), pady=8)
        right = ttk.Frame(right_canvas)
        right_window = right_canvas.create_window((0, 0), window=right, anchor="nw")

        def configure_scroll_region(_event=None):
            right_canvas.configure(scrollregion=right_canvas.bbox("all"))

        def configure_frame_width(event):
            right_canvas.itemconfigure(right_window, width=event.width)

        right.bind("<Configure>", configure_scroll_region)
        right_canvas.bind("<Configure>", configure_frame_width)
        right_canvas.bind("<MouseWheel>", lambda event: right_canvas.yview_scroll(int(-1 * (event.delta / 120)), "units"))

        self.canvas = tk.Canvas(left, bg="white", highlightthickness=0)
        self.canvas.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        self.canvas.bind("<Configure>", lambda _event: self.redraw())

        self.mpl_frame = ttk.Frame(left)
        self.mpl_figure = Figure(figsize=(7, 6), dpi=100)
        self.mpl_axes = self.mpl_figure.add_subplot(111, projection="3d")
        self.mpl_canvas = FigureCanvasTkAgg(self.mpl_figure, master=self.mpl_frame)
        self.mpl_canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.mpl_toolbar = NavigationToolbar2Tk(self.mpl_canvas, self.mpl_frame, pack_toolbar=False)
        self.mpl_toolbar.update()
        self.mpl_toolbar.pack(fill=tk.X)

        top = ttk.LabelFrame(right, text="Molecule")
        top.pack(fill=tk.X, pady=4)
        ttk.Label(top, text="View mode").pack(anchor="w")
        view_combo = ttk.Combobox(top, textvariable=self.view_mode, values=VIEW_MODES, state="readonly")
        view_combo.pack(fill=tk.X, pady=2)
        view_combo.bind("<<ComboboxSelected>>", lambda _event: self.on_view_mode_changed())
        view_buttons = ttk.Frame(top)
        view_buttons.pack(fill=tk.X, pady=2)
        ttk.Button(view_buttons, text="Top View", command=self.set_3d_top_view).pack(side=tk.LEFT, expand=True, fill=tk.X, padx=(0, 2))
        ttk.Button(view_buttons, text="Isometric", command=self.set_3d_isometric_view).pack(side=tk.LEFT, expand=True, fill=tk.X, padx=(2, 0))
        ttk.Label(top, text="Sequence (A/D)").pack(anchor="w")
        row = ttk.Frame(top)
        row.pack(fill=tk.X)
        ttk.Entry(row, textvariable=self.sequence, width=22).pack(side=tk.LEFT, fill=tk.X, expand=True)
        ttk.Button(row, text="Build", command=self.on_build).pack(side=tk.LEFT, padx=4)

        io = ttk.LabelFrame(right, text="Files")
        io.pack(fill=tk.X, pady=4)
        ttk.Button(io, text="Load SXM Background", command=self.on_load_sxm).pack(fill=tk.X, pady=2)
        ttk.Button(io, text="Load PNG Background", command=self.on_load_png).pack(fill=tk.X, pady=2)
        ttk.Button(io, text="Save Current SDF", command=self.on_save_sdf).pack(fill=tk.X, pady=2)

        bg = ttk.LabelFrame(right, text="Background")
        bg.pack(fill=tk.X, pady=4)
        ttk.Label(bg, text="SXM channel").pack(anchor="w")
        self.sxm_channel_combo = ttk.Combobox(bg, textvariable=self.sxm_channel, state="readonly")
        self.sxm_channel_combo.pack(fill=tk.X, pady=2)
        self.sxm_channel_combo.bind("<<ComboboxSelected>>", lambda _event: self.on_sxm_channel_changed())
        ttk.Label(bg, text="Color scale").pack(anchor="w")
        cmap_combo = ttk.Combobox(bg, textvariable=self.colormap, values=COLORMAPS, state="readonly")
        cmap_combo.pack(fill=tk.X, pady=2)
        cmap_combo.bind("<<ComboboxSelected>>", lambda _event: self.on_colormap_changed())
        ttk.Checkbutton(bg, text="Mirror X", variable=self.mirror_x, command=self.on_background_view_changed).pack(anchor="w")
        ttk.Checkbutton(bg, text="Mirror Y", variable=self.mirror_y, command=self.on_background_view_changed).pack(anchor="w")
        self.colorbar_canvas = tk.Canvas(bg, height=28, highlightthickness=1, highlightbackground="#777777")
        self.colorbar_canvas.pack(fill=tk.X, pady=(6, 2))
        self.colorbar_canvas.bind("<Configure>", lambda _event: self.draw_colorbar())
        self._slider(bg, "Contrast low %", self.contrast_low, 0.0, 50.0, self.on_background_processing_changed)
        self._slider(bg, "Contrast high %", self.contrast_high, 50.0, 100.0, self.on_background_processing_changed)
        ttk.Button(bg, text="Reset Contrast", command=self.on_reset_contrast).pack(fill=tk.X, pady=(2, 0))

        processing = ttk.LabelFrame(right, text="Filter / Processing")
        processing.pack(fill=tk.X, pady=4)
        ttk.Checkbutton(
            processing,
            text="Gaussian smooth",
            variable=self.gaussian_enabled,
            command=self.on_background_processing_changed,
        ).pack(anchor="w")
        self._slider(processing, "Gaussian sigma", self.gaussian_sigma, 0.2, 10.0, self.on_background_processing_changed)
        ttk.Checkbutton(
            processing,
            text="Cosine high-pass filter",
            variable=self.cosine_filter_enabled,
            command=self.on_background_processing_changed,
        ).pack(anchor="w")
        self._slider(processing, "Cutoff", self.cosine_cutoff, 0.01, 0.50, self.on_background_processing_changed)
        self._slider(processing, "Strength", self.cosine_strength, 0.0, 1.0, self.on_background_processing_changed)

        placement = ttk.LabelFrame(right, text="Molecule Placement (Unit 1 Anchor)")
        placement.pack(fill=tk.X, pady=4)
        for label, var, lo, hi in zip(
            ["x", "y", "z", "Rx", "Ry", "Rz"],
            self.placement_vars,
            [-100, -100, -50, -180, -180, -180],
            [100, 100, 50, 180, 180, 180],
        ):
            self._slider(placement, label, var, lo, hi, self.on_controls_changed)

        unit_controls = ttk.LabelFrame(right, text="Monosaccharide Unit")
        unit_controls.pack(fill=tk.X, pady=4)
        self.unit_combo = ttk.Combobox(unit_controls, textvariable=self.selected_unit, state="readonly")
        self.unit_combo.pack(fill=tk.X, pady=3)
        self.unit_combo.bind("<<ComboboxSelected>>", lambda _event: self.load_unit_torsions())
        for label, var in zip(["phi prev-unit", "psi prev-unit", "C2-N", "C1-C4 flip"], self.unit_torsion_vars):
            self._slider(unit_controls, label, var, -180, 180, self.on_unit_torsions_changed)

        appearance = ttk.LabelFrame(right, text="Appearance")
        appearance.pack(fill=tk.X, pady=4)
        color_row = ttk.Frame(appearance)
        color_row.pack(fill=tk.X, pady=2)
        ttk.Label(color_row, text="Ring color").pack(side=tk.LEFT)
        self.ring_color_swatch = tk.Label(color_row, width=4, background=self.ring_color.get(), relief=tk.SUNKEN)
        self.ring_color_swatch.pack(side=tk.LEFT, padx=6)
        ttk.Button(color_row, text="Choose", command=self.on_choose_ring_color).pack(side=tk.LEFT)
        self._slider(appearance, "Ring opacity", self.ring_opacity, 0.0, 1.0, self.redraw)
        self._slider(appearance, "Molecule scale", self.molecule_scale, 0.2, 5.0, self.redraw)
        self._slider(appearance, "Atom/bond size", self.atom_radius_scale, 0.2, 3.0, self.redraw)

        sterics = ttk.LabelFrame(right, text="Steric Check")
        sterics.pack(fill=tk.X, pady=4)
        self.steric_label = tk.Label(sterics, textvariable=self.steric_status, bg="#2ca02c", fg="white", font=("TkDefaultFont", 10, "bold"))
        self.steric_label.pack(fill=tk.X, padx=4, pady=4)

        ttk.Label(right, textvariable=self.status, wraplength=330).pack(fill=tk.X, pady=8)

    def _slider(self, parent: ttk.Frame, label: str, var: tk.DoubleVar, lo: float, hi: float, command) -> None:
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=2)
        value = ttk.Label(frame, width=7)
        value.pack(side=tk.RIGHT)
        ttk.Label(frame, text=label).pack(anchor="w")

        def update(*_args):
            value.config(text=f"{var.get():.1f}")
            command()

        scale = ttk.Scale(frame, from_=lo, to=hi, variable=var, command=lambda _v: update())
        scale.pack(fill=tk.X)
        update()

    def on_build(self) -> None:
        try:
            self.sequence.set(replace_sequence_preserving_controls(self.sequence.get()))
            self.rebuild_chain(reset_torsions=False)
        except Exception as exc:
            messagebox.showerror("Build failed", str(exc))

    def rebuild_chain(self, reset_torsions: bool) -> None:
        sequence = replace_sequence_preserving_controls(self.sequence.get())
        self.base_state = build_chain(sequence, self.templates)
        if reset_torsions:
            self.torsions = {}
            self.c2n_torsions = {}
            self.c1c4_flips = {}
        else:
            self.torsions = {k: v for k, v in self.torsions.items() if k < len(sequence) - 1}
            self.c2n_torsions = {k: v for k, v in self.c2n_torsions.items() if k < len(sequence)}
            self.c1c4_flips = {k: v for k, v in self.c1c4_flips.items() if k < len(sequence)}
        values = [f"Unit {i + 1}" for i in range(len(sequence))]
        self.unit_combo["values"] = values
        if values and self.selected_unit.get() not in values:
            self.selected_unit.set(values[0])
        self.load_unit_torsions()
        self.update_current_state()
        self.status.set(f"Built {sequence}: {len(self.current_state.atoms if self.current_state else [])} atoms")

    def selected_unit_index(self) -> int:
        text = self.selected_unit.get()
        if not text:
            return 0
        return int(text.split()[-1]) - 1

    def load_unit_torsions(self) -> None:
        unit_i = self.selected_unit_index()
        link_vals = (0.0, 0.0) if unit_i == 0 else self.torsions.get(unit_i - 1, (0.0, 0.0, 0.0))[:2]
        vals = (*link_vals, self.c2n_torsions.get(unit_i, 0.0), self.c1c4_flips.get(unit_i, 0.0))
        for var, val in zip(self.unit_torsion_vars, vals):
            var.set(val)
        self.update_current_state()

    def on_unit_torsions_changed(self) -> None:
        if self.base_state is None:
            return
        unit_i = self.selected_unit_index()
        phi, psi, c2n, c1c4 = (var.get() for var in self.unit_torsion_vars)
        if unit_i > 0:
            self.torsions[unit_i - 1] = (phi, psi, 0.0)
        self.c2n_torsions[unit_i] = c2n
        self.c1c4_flips[unit_i] = c1c4
        self.update_current_state()

    def on_controls_changed(self) -> None:
        self.update_current_state()

    def on_choose_ring_color(self) -> None:
        color = colorchooser.askcolor(color=self.ring_color.get(), title="Choose pyranose ring color")
        if color[1]:
            self.ring_color.set(color[1])
            self.ring_color_swatch.config(background=color[1])
            self.redraw()

    def on_view_mode_changed(self) -> None:
        if self.view_mode.get() == "3D molecule":
            self.canvas.pack_forget()
            assert self.mpl_frame is not None
            self.mpl_frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        else:
            assert self.mpl_frame is not None
            self.mpl_frame.pack_forget()
            self.canvas.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        self.redraw()

    def set_3d_top_view(self) -> None:
        if self.view_mode.get() != "3D molecule":
            self.view_mode.set("3D molecule")
            self.on_view_mode_changed()
        if self.mpl_axes is not None:
            self.mpl_axes.view_init(elev=90, azim=-90)
        if self.mpl_canvas is not None:
            self.mpl_canvas.draw_idle()

    def set_3d_isometric_view(self) -> None:
        if self.view_mode.get() != "3D molecule":
            self.view_mode.set("3D molecule")
            self.on_view_mode_changed()
        if self.mpl_axes is not None:
            self.mpl_axes.view_init(elev=28, azim=-55)
        if self.mpl_canvas is not None:
            self.mpl_canvas.draw_idle()

    def update_current_state(self) -> None:
        if self.base_state is None:
            return
        placement = tuple(var.get() for var in self.placement_vars)
        self.current_state = apply_transforms(
            self.base_state,
            placement,
            self.torsions,
            self.c2n_torsions,
            self.c1c4_flips,
        )
        self.update_steric_status()
        self.redraw()

    def update_steric_status(self) -> None:
        if self.current_state is None:
            return
        clashes = self.find_steric_clashes(cutoff=1.15)
        if clashes:
            self.steric_status.set(f"Steric: {len(clashes)} clash(es)")
            self.steric_label.configure(bg="#d62728")
        else:
            self.steric_status.set("Steric: OK")
            self.steric_label.configure(bg="#2ca02c")

    def find_steric_clashes(self, cutoff: float) -> list[tuple[int, int]]:
        assert self.current_state is not None
        atoms = self.current_state.atoms
        bonded = {tuple(sorted((a, b))) for a, b, _order in self.current_state.bonds}
        heavy = [i for i, atom in enumerate(atoms) if atom.element != "H"]
        clashes: list[tuple[int, int]] = []
        cutoff2 = cutoff * cutoff
        for pos, i in enumerate(heavy):
            xi, yi, zi = atoms[i].coord
            for j in heavy[pos + 1 :]:
                if tuple(sorted((i, j))) in bonded:
                    continue
                xj, yj, zj = atoms[j].coord
                dist2 = (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2
                if dist2 < cutoff2:
                    clashes.append((i, j))
        return clashes

    def on_load_sxm(self) -> None:
        path = filedialog.askopenfilename(filetypes=[("SXM files", "*.sxm"), ("All files", "*.*")])
        if not path:
            return
        try:
            self.sxm_data = load_sxm_data(path)
        except Exception as exc:
            messagebox.showerror("SXM load failed", str(exc))
            return
        keys = [frame.key for frame in self.sxm_data.frames]
        self.sxm_channel_combo["values"] = keys
        preferred = next((key for key in keys if key.lower().startswith("z forward")), keys[0])
        self.sxm_channel.set(preferred)
        self._set_background_from_sxm_frame(self._selected_sxm_frame())
        self.status.set(f"Loaded {Path(path).name}: {self.background_note}")
        self.redraw()

    def on_load_png(self) -> None:
        path = filedialog.askopenfilename(filetypes=[("PNG files", "*.png"), ("All files", "*.*")])
        if not path:
            return
        try:
            image = Image.open(path).convert("RGB")
        except OSError as exc:
            messagebox.showerror("PNG load failed", str(exc))
            return
        self.sxm_data = None
        self.sxm_channel_combo["values"] = []
        self.sxm_channel.set("")
        width, height = image.size
        self.background_image = image
        self.background_scan_range_nm = None
        self.background_note = f"PNG background, {width}x{height}"
        self.background_dirty = True
        self.status.set(f"Loaded {Path(path).name}: {self.background_note}")
        self.redraw()

    def on_sxm_channel_changed(self) -> None:
        frame = self._selected_sxm_frame()
        if frame is not None:
            self._set_background_from_sxm_frame(frame)
            self.status.set(self.background_note)
            self.redraw()

    def on_colormap_changed(self) -> None:
        if self.sxm_data is not None:
            frame = self._selected_sxm_frame()
            if frame is not None:
                self._set_background_from_sxm_frame(frame)
        self.draw_colorbar()
        self.redraw()

    def on_reset_contrast(self) -> None:
        self.contrast_low.set(1.0)
        self.contrast_high.set(99.0)
        self.on_background_processing_changed()

    def on_background_processing_changed(self) -> None:
        if self.contrast_low.get() >= self.contrast_high.get():
            if self.contrast_low.get() >= 99.0:
                self.contrast_low.set(98.0)
            self.contrast_high.set(min(100.0, self.contrast_low.get() + 1.0))
        if self.sxm_data is not None:
            frame = self._selected_sxm_frame()
            if frame is not None:
                self._set_background_from_sxm_frame(frame)
        self.draw_colorbar()
        self.redraw()

    def on_background_view_changed(self) -> None:
        self.background_dirty = True
        self.redraw()

    def _selected_sxm_frame(self) -> SxmFrame | None:
        if self.sxm_data is None:
            return None
        selected = self.sxm_channel.get()
        for frame in self.sxm_data.frames:
            if frame.key == selected:
                return frame
        return self.sxm_data.frames[0]

    def _set_background_from_sxm_frame(self, frame: SxmFrame | None) -> None:
        if frame is None:
            return
        values = self._apply_processing(frame.values)
        gray = self._scale_values_to_gray(values)
        rgb = self._apply_colormap(gray, self.colormap.get())
        self.background_image = Image.fromarray(rgb, mode="RGB")
        self.background_scan_range_nm = frame.scan_range_nm
        self.background_note = frame.note
        self.background_dirty = True

    def on_save_sdf(self) -> None:
        if self.current_state is None:
            return
        path = filedialog.asksaveasfilename(defaultextension=".sdf", filetypes=[("SDF files", "*.sdf")])
        if not path:
            return
        write_sdf(path, self.current_state.atoms, self.current_state.bonds)
        self.status.set(f"Saved {path}")

    def redraw(self) -> None:
        if self.view_mode.get() == "3D molecule":
            self.redraw_3d()
            return
        self.canvas.delete("all")
        width = max(1, self.canvas.winfo_width())
        height = max(1, self.canvas.winfo_height())
        if self.background_image is not None:
            if self.background_dirty or self.background_photo_size != (width, height):
                self.background_photo = self._make_scaled_photo(width, height)
                self.background_photo_size = (width, height)
                self.background_dirty = False
            self.canvas.create_image(width / 2, height / 2, image=self.background_photo, anchor="center")
        if self.current_state is None or not self.current_state.atoms:
            return

        scale_x, scale_y = self._molecule_pixel_scale(width, height)

        def project(coord):
            x = width / 2 + coord[0] * scale_x
            y = height / 2 - coord[1] * scale_y
            return x, y

        ring_order = ["C1", "C2", "C3", "C4", "C5", "O5C5"]
        ring_opacity = self.ring_opacity.get()
        ring_stipple = self._opacity_to_stipple(ring_opacity)
        visual_scale = max(0.2, self.molecule_scale.get())
        radius_scale = max(0.2, self.atom_radius_scale.get())
        draw_scale = visual_scale * radius_scale
        bond_width = max(1, int(round(2 * draw_scale)))
        ring_width = max(1, int(round(2 * draw_scale)))
        for unit_lookup in self.current_state.label_to_index:
            if all(label in unit_lookup for label in ring_order):
                points = []
                for label in ring_order:
                    points.extend(project(self.current_state.atoms[unit_lookup[label][0]].coord))
                if ring_opacity > 0:
                    self.canvas.create_polygon(
                        points,
                        fill=self.ring_color.get(),
                        outline="#8a6d1f",
                        width=ring_width,
                        stipple=ring_stipple,
                    )
                else:
                    self.canvas.create_polygon(points, fill="", outline="#8a6d1f", width=ring_width)

        for a_i, b_i, _order in self.current_state.bonds:
            ax, ay = project(self.current_state.atoms[a_i].coord)
            bx, by = project(self.current_state.atoms[b_i].coord)
            self.canvas.create_line(ax, ay, bx, by, fill="#111111", width=bond_width)

        for atom in self.current_state.atoms:
            x, y = project(atom.coord)
            r = max(1, ATOM_RADIUS.get(atom.element, 3) * draw_scale)
            self.canvas.create_oval(x - r, y - r, x + r, y + r, fill=ATOM_COLORS.get(atom.element, "#888888"), outline="black")

    def redraw_3d(self) -> None:
        if self.mpl_axes is None or self.mpl_canvas is None:
            return
        ax = self.mpl_axes
        elev, azim = ax.elev, ax.azim
        ax.clear()
        self._draw_background_sheet_3d(ax)
        self._draw_molecule_3d(ax)
        ax.set_xlabel("X (Angstrom)")
        ax.set_ylabel("Y (Angstrom)")
        ax.set_zlabel("Z (Angstrom)")
        ax.view_init(elev=elev, azim=azim)
        ax.set_box_aspect(self._box_aspect_3d())
        self.mpl_canvas.draw_idle()

    def _draw_background_sheet_3d(self, ax) -> None:
        if self.background_image is None:
            return
        image = self.background_image
        if self.mirror_x.get() or self.mirror_y.get():
            if self.mirror_x.get() and self.mirror_y.get():
                image = image.transpose(Image.Transpose.ROTATE_180)
            elif self.mirror_x.get():
                image = image.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
            elif self.mirror_y.get():
                image = image.transpose(Image.Transpose.FLIP_TOP_BOTTOM)
        image = image.resize((160, 160), Image.Resampling.BILINEAR)
        rgba = np.asarray(image.convert("RGBA"), dtype=np.float32) / 255.0
        range_x, range_y = self._background_range_angstrom()
        x = np.linspace(-range_x / 2.0, range_x / 2.0, rgba.shape[1])
        y = np.linspace(-range_y / 2.0, range_y / 2.0, rgba.shape[0])
        xx, yy = np.meshgrid(x, y)
        zz = np.zeros_like(xx)
        ax.plot_surface(xx, yy, zz, facecolors=rgba, rstride=1, cstride=1, linewidth=0, shade=False, alpha=0.9)

    def _draw_molecule_3d(self, ax) -> None:
        if self.current_state is None or not self.current_state.atoms:
            return
        visual_scale = max(0.2, self.molecule_scale.get())
        radius_scale = max(0.2, self.atom_radius_scale.get())
        draw_scale = visual_scale * radius_scale
        for a_i, b_i, _order in self.current_state.bonds:
            a = self.current_state.atoms[a_i].coord
            b = self.current_state.atoms[b_i].coord
            ax.plot([a[0], b[0]], [a[1], b[1]], [a[2], b[2]], color="#111111", linewidth=max(0.5, 1.5 * draw_scale))
        for element in sorted({atom.element for atom in self.current_state.atoms}):
            group = [atom for atom in self.current_state.atoms if atom.element == element]
            xs = [atom.coord[0] for atom in group]
            ys = [atom.coord[1] for atom in group]
            zs = [atom.coord[2] for atom in group]
            size = (ATOM_RADIUS.get(element, 3) * draw_scale) ** 2 * 5
            ax.scatter(xs, ys, zs, s=size, c=ATOM_COLORS.get(element, "#888888"), edgecolors="black", linewidths=0.4, depthshade=True)
        self._set_3d_limits(ax)

    def _background_range_angstrom(self) -> tuple[float, float]:
        if self.background_scan_range_nm is not None:
            return self.background_scan_range_nm[0] * 10.0, self.background_scan_range_nm[1] * 10.0
        if self.background_image is not None:
            width, height = self.background_image.size
            scale = 0.2
            return width * scale, height * scale
        return 60.0, 60.0

    def _set_3d_limits(self, ax) -> None:
        range_x, range_y = self._background_range_angstrom()
        xs = [-range_x / 2.0, range_x / 2.0]
        ys = [-range_y / 2.0, range_y / 2.0]
        zs = [0.0, 1.0]
        if self.current_state is not None and self.current_state.atoms:
            xs.extend(atom.coord[0] for atom in self.current_state.atoms)
            ys.extend(atom.coord[1] for atom in self.current_state.atoms)
            zs.extend(atom.coord[2] for atom in self.current_state.atoms)
        pad = 3.0
        ax.set_xlim(min(xs) - pad, max(xs) + pad)
        ax.set_ylim(min(ys) - pad, max(ys) + pad)
        ax.set_zlim(min(zs) - pad, max(zs) + pad)

    def _box_aspect_3d(self) -> tuple[float, float, float]:
        range_x, range_y = self._background_range_angstrom()
        z_span = 20.0
        if self.current_state is not None and self.current_state.atoms:
            zs = [atom.coord[2] for atom in self.current_state.atoms]
            z_span = max(5.0, max(zs) - min(zs) + 6.0)
        return max(range_x, 1.0), max(range_y, 1.0), z_span

    def _opacity_to_stipple(self, opacity: float) -> str:
        if opacity >= 0.75:
            return ""
        if opacity >= 0.5:
            return "gray75"
        if opacity >= 0.25:
            return "gray50"
        return "gray25"

    def _make_scaled_photo(self, canvas_width: int, canvas_height: int) -> ImageTk.PhotoImage:
        assert self.background_image is not None
        image = self.background_image
        if self.mirror_x.get() or self.mirror_y.get():
            transpose = None
            if self.mirror_x.get() and self.mirror_y.get():
                transpose = Image.Transpose.ROTATE_180
            elif self.mirror_x.get():
                transpose = Image.Transpose.FLIP_LEFT_RIGHT
            elif self.mirror_y.get():
                transpose = Image.Transpose.FLIP_TOP_BOTTOM
            image = image.transpose(transpose)
        source_width, source_height = image.size
        scale = min(canvas_width / source_width, canvas_height / source_height)
        target_width = max(1, int(source_width * scale))
        target_height = max(1, int(source_height * scale))
        self.background_display_size = (target_width, target_height)
        resized = image.resize((target_width, target_height), Image.Resampling.BILINEAR)
        return ImageTk.PhotoImage(resized)

    def _molecule_pixel_scale(self, canvas_width: int, canvas_height: int) -> tuple[float, float]:
        visual_scale = self.molecule_scale.get()
        if self.background_scan_range_nm is not None and self.background_display_size is not None:
            range_x_ang = self.background_scan_range_nm[0] * 10.0
            range_y_ang = self.background_scan_range_nm[1] * 10.0
            if range_x_ang > 0 and range_y_ang > 0:
                return (
                    self.background_display_size[0] / range_x_ang * visual_scale,
                    self.background_display_size[1] / range_y_ang * visual_scale,
                )
        # PNG backgrounds do not carry physical calibration, so use a visible default.
        default_scale = min(canvas_width, canvas_height) / 60.0
        return default_scale * visual_scale, default_scale * visual_scale

    def _apply_processing(self, values: np.ndarray) -> np.ndarray:
        data = values
        if self.gaussian_enabled.get():
            data = self._gaussian_smooth(data, self.gaussian_sigma.get())
        if not self.cosine_filter_enabled.get():
            return data
        cutoff = max(0.01, min(0.5, self.cosine_cutoff.get()))
        strength = max(0.0, min(1.0, self.cosine_strength.get()))
        if strength == 0.0:
            return data
        data = np.nan_to_num(data.astype(np.float64), nan=float(np.nanmean(data)))
        freq = np.fft.fft2(data)
        fy = np.fft.fftfreq(data.shape[0])[:, None]
        fx = np.fft.fftfreq(data.shape[1])[None, :]
        radius = np.sqrt(fx * fx + fy * fy)
        lowpass = np.zeros_like(radius)
        inside = radius < cutoff
        lowpass[inside] = 0.5 * (1.0 + np.cos(np.pi * radius[inside] / cutoff))
        smooth = np.fft.ifft2(freq * lowpass).real
        return data - smooth * strength

    def _gaussian_smooth(self, values: np.ndarray, sigma: float) -> np.ndarray:
        sigma = max(0.2, float(sigma))
        radius = max(1, int(3.0 * sigma))
        x = np.arange(-radius, radius + 1, dtype=np.float64)
        kernel = np.exp(-(x * x) / (2.0 * sigma * sigma))
        kernel /= kernel.sum()
        data = np.nan_to_num(values.astype(np.float64), nan=float(np.nanmean(values)))
        padded_x = np.pad(data, ((0, 0), (radius, radius)), mode="edge")
        smoothed_x = np.apply_along_axis(lambda row: np.convolve(row, kernel, mode="valid"), 1, padded_x)
        padded_y = np.pad(smoothed_x, ((radius, radius), (0, 0)), mode="edge")
        return np.apply_along_axis(lambda col: np.convolve(col, kernel, mode="valid"), 0, padded_y)

    def _scale_values_to_gray(self, values: np.ndarray) -> np.ndarray:
        finite = values[np.isfinite(values)]
        if finite.size == 0:
            return np.full(values.shape, 128, dtype=np.uint8)
        lo, hi = np.percentile(finite, [self.contrast_low.get(), self.contrast_high.get()])
        if hi <= lo:
            lo = float(finite.min())
            hi = float(finite.max())
        if hi <= lo:
            return np.full(values.shape, 128, dtype=np.uint8)
        clipped = np.clip(values, lo, hi)
        clipped = np.nan_to_num(clipped, nan=lo, posinf=hi, neginf=lo)
        return ((clipped - lo) * 255.0 / (hi - lo)).astype(np.uint8)

    def _apply_colormap(self, gray: np.ndarray, cmap: str) -> np.ndarray:
        t = gray.astype(np.float32) / 255.0
        if cmap == "hot":
            rgb = np.stack(
                [np.clip(3 * t, 0, 1), np.clip(3 * t - 1, 0, 1), np.clip(3 * t - 2, 0, 1)],
                axis=-1,
            )
            return (rgb * 255).astype(np.uint8)
        if cmap == "viridis":
            stops = np.array([(68, 1, 84), (59, 82, 139), (33, 145, 140), (94, 201, 98), (253, 231, 37)], dtype=np.float32)
            pos = t * (len(stops) - 1)
            idx = np.clip(pos.astype(np.int16), 0, len(stops) - 2)
            frac = pos - idx
            rgb = stops[idx] * (1 - frac[..., None]) + stops[idx + 1] * frac[..., None]
            return rgb.astype(np.uint8)
        if cmap == "blue-red":
            rgb = np.stack([t, 1.0 - np.abs(t - 0.5) * 2.0, 1.0 - t], axis=-1)
            return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)
        return np.repeat(gray[..., None], 3, axis=-1)

    def draw_colorbar(self) -> None:
        if not hasattr(self, "colorbar_canvas"):
            return
        width = max(2, self.colorbar_canvas.winfo_width())
        height = max(2, self.colorbar_canvas.winfo_height())
        gray = np.linspace(0, 255, width, dtype=np.uint8)[None, :]
        rgb = self._apply_colormap(gray, self.colormap.get())
        image = Image.fromarray(np.repeat(rgb, height, axis=0), mode="RGB")
        self.colorbar_photo = ImageTk.PhotoImage(image)
        self.colorbar_canvas.delete("all")
        self.colorbar_canvas.create_image(0, 0, image=self.colorbar_photo, anchor="nw")
        self.colorbar_canvas.create_text(4, height - 3, text=f"{self.contrast_low.get():.1f}%", fill="white", anchor="sw")
        self.colorbar_canvas.create_text(width - 4, height - 3, text=f"{self.contrast_high.get():.1f}%", fill="white", anchor="se")


def main() -> None:
    root_dir = Path(__file__).resolve().parents[1]
    app = ChitosanBuilderApp(root_dir)
    app.mainloop()
