from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from PIL import Image
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor, QImage, QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QInputDialog,
    QPushButton,
    QScrollArea,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from .molecule import ChainState, apply_transforms, build_chain, load_templates, replace_sequence_preserving_controls
from .sdf import Atom, read_sdf_geometry, read_sdf_metadata, write_avogadro_sdf, write_sdf
from .structure_canvas import CanvasMolecule, StructureCanvas
from .sxm import SxmData, SxmFrame, load_sxm_data

COLORMAPS = ["gray", "hot", "viridis", "blue-red", "hsv", "julio"]


class FloatSlider(QWidget):
    def __init__(self, label: str, low: float, high: float, value: float, callback) -> None:
        super().__init__()
        self.low = low
        self.high = high
        self.callback = callback
        self.label = QLabel(label)
        self.value_label = QLabel(f"{value:.2f}")
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, 1000)
        self.slider.valueChanged.connect(self._emit)
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(self.label)
        row.addStretch(1)
        row.addWidget(self.value_label)
        layout.addLayout(row)
        layout.addWidget(self.slider)
        self.set_value(value, emit=False)

    def value(self) -> float:
        t = self.slider.value() / 1000.0
        return self.low + t * (self.high - self.low)

    def set_value(self, value: float, emit: bool = True) -> None:
        value = max(self.low, min(self.high, value))
        raw = int(round((value - self.low) / (self.high - self.low) * 1000))
        blocked = self.slider.blockSignals(not emit)
        self.slider.setValue(raw)
        self.slider.blockSignals(blocked)
        self.value_label.setText(f"{value:.2f}")

    def _emit(self) -> None:
        self.value_label.setText(f"{self.value():.2f}")
        self.callback()


class MainWindow(QMainWindow):
    def __init__(self, root_dir: Path) -> None:
        super().__init__()
        self.root_dir = root_dir
        self.setWindowTitle("Chitosan STM Builder")
        self.resize(1250, 850)

        self.templates = load_templates(root_dir)
        self.sequence_edit = QLineEdit("AAAA")
        self.viewer = StructureCanvas()
        self.status = QLabel("Ready")
        self.steric_label = QLabel("Steric: OK")
        self.steric_label.setAlignment(Qt.AlignCenter)
        self.steric_label.setStyleSheet("background:#2ca02c; color:white; font-weight:bold; padding:4px;")

        self.sxm_data: SxmData | None = None
        self.background_rgb: np.ndarray | None = None
        self.background_range_angstrom: tuple[float, float] | None = None
        self.temp_dir: Path | None = None
        self.autosave_timer = QTimer(self)
        self.autosave_timer.setInterval(5 * 60 * 1000)
        self.autosave_timer.timeout.connect(self.autosave_current_structure)
        self.base_state: ChainState | None = None
        self.current_state: ChainState | None = None
        self.torsions: dict[int, tuple[float, float, float]] = {}
        self.c2n_torsions: dict[int, float] = {}
        self.c1c4_flips: dict[int, float] = {}

        self._build_ui()
        self.rebuild_chain(reset_torsions=True)

    def _build_ui(self) -> None:
        central = QWidget()
        root = QHBoxLayout(central)
        root.addWidget(self.viewer, 1)

        panel = QWidget()
        panel_layout = QVBoxLayout(panel)
        scroll = QScrollArea()
        scroll.setWidget(panel)
        scroll.setWidgetResizable(True)
        scroll.setMinimumWidth(370)
        root.addWidget(scroll)
        self.setCentralWidget(central)

        molecule = QGroupBox("Molecule")
        molecule_layout = QVBoxLayout(molecule)
        top_buttons = QHBoxLayout()
        top_view = QPushButton("Top View")
        iso_view = QPushButton("Isometric")
        top_view.clicked.connect(self.viewer.top_view)
        iso_view.clicked.connect(self.viewer.isometric_view)
        top_buttons.addWidget(top_view)
        top_buttons.addWidget(iso_view)
        molecule_layout.addLayout(top_buttons)
        molecule_layout.addWidget(QLabel("Sequence (A/D)"))
        row = QHBoxLayout()
        row.addWidget(self.sequence_edit)
        build = QPushButton("Build")
        build.clicked.connect(self.on_build)
        row.addWidget(build)
        molecule_layout.addLayout(row)
        panel_layout.addWidget(molecule)

        files = QGroupBox("Files")
        files_layout = QVBoxLayout(files)
        load_sxm = QPushButton("Load SXM Background")
        load_png = QPushButton("Load PNG Background")
        load_saved = QPushButton("Load Saved/Temp SDF")
        save_sdf = QPushButton("Save Current SDF")
        export_avogadro = QPushButton("Export Avogadro SDF")
        choose_temp = QPushButton("Choose Temp Folder")
        load_sxm.clicked.connect(self.on_load_sxm)
        load_png.clicked.connect(self.on_load_png)
        load_saved.clicked.connect(self.on_load_saved_sdf)
        save_sdf.clicked.connect(self.on_save_sdf)
        export_avogadro.clicked.connect(self.on_export_avogadro_sdf)
        choose_temp.clicked.connect(self.choose_temp_folder)
        self.temp_folder_label = QLabel("Temp folder: not set")
        self.temp_folder_label.setWordWrap(True)
        files_layout.addWidget(self.temp_folder_label)
        files_layout.addWidget(choose_temp)
        files_layout.addWidget(load_sxm)
        files_layout.addWidget(load_png)
        files_layout.addWidget(load_saved)
        files_layout.addWidget(save_sdf)
        files_layout.addWidget(export_avogadro)
        panel_layout.addWidget(files)

        bg = QGroupBox("Background")
        bg_layout = QVBoxLayout(bg)
        self.channel_combo = QComboBox()
        self.channel_combo.currentIndexChanged.connect(self.on_background_changed)
        self.colormap_combo = QComboBox()
        self.colormap_combo.addItems(COLORMAPS)
        self.colormap_combo.currentIndexChanged.connect(self.on_background_changed)
        self.mirror_x = QCheckBox("Mirror X")
        self.mirror_y = QCheckBox("Mirror Y")
        self.mirror_x.stateChanged.connect(self.on_mirror_changed)
        self.mirror_y.stateChanged.connect(self.on_mirror_changed)
        self.colorbar = QLabel()
        bg_layout.addWidget(QLabel("SXM channel"))
        bg_layout.addWidget(self.channel_combo)
        bg_layout.addWidget(QLabel("Color scale"))
        bg_layout.addWidget(self.colormap_combo)
        bg_layout.addWidget(self.mirror_x)
        bg_layout.addWidget(self.mirror_y)
        bg_layout.addWidget(self.colorbar)
        self.contrast_low = FloatSlider("Contrast low %", 0.0, 50.0, 1.0, self.on_background_changed)
        self.contrast_high = FloatSlider("Contrast high %", 50.0, 100.0, 99.0, self.on_background_changed)
        reset_contrast = QPushButton("Reset Contrast")
        reset_contrast.clicked.connect(self.on_reset_contrast)
        bg_layout.addWidget(self.contrast_low)
        bg_layout.addWidget(self.contrast_high)
        bg_layout.addWidget(reset_contrast)
        panel_layout.addWidget(bg)

        processing = QGroupBox("Filter / Processing")
        proc_layout = QVBoxLayout(processing)
        self.gaussian_enabled = QCheckBox("Gaussian smooth")
        self.cosine_enabled = QCheckBox("Cosine high-pass filter")
        self.gaussian_enabled.stateChanged.connect(self.on_background_changed)
        self.cosine_enabled.stateChanged.connect(self.on_background_changed)
        self.gaussian_sigma = FloatSlider("Gaussian sigma", 0.2, 10.0, 1.0, self.on_background_changed)
        self.cosine_cutoff = FloatSlider("Cutoff", 0.01, 0.50, 0.08, self.on_background_changed)
        self.cosine_strength = FloatSlider("Strength", 0.0, 1.0, 1.0, self.on_background_changed)
        proc_layout.addWidget(self.gaussian_enabled)
        proc_layout.addWidget(self.gaussian_sigma)
        proc_layout.addWidget(self.cosine_enabled)
        proc_layout.addWidget(self.cosine_cutoff)
        proc_layout.addWidget(self.cosine_strength)
        panel_layout.addWidget(processing)

        placement = QGroupBox("Molecule Placement (Unit 1 Anchor)")
        placement_layout = QVBoxLayout(placement)
        self.placement_sliders = [
            FloatSlider("x", -100, 100, 0, self.update_current_state),
            FloatSlider("y", -100, 100, 0, self.update_current_state),
            FloatSlider("z", -50, 50, 0, self.update_current_state),
            FloatSlider("Rx", -180, 180, 0, self.update_current_state),
            FloatSlider("Ry", -180, 180, 0, self.update_current_state),
            FloatSlider("Rz", -180, 180, 0, self.update_current_state),
        ]
        for slider in self.placement_sliders:
            placement_layout.addWidget(slider)
        panel_layout.addWidget(placement)

        unit = QGroupBox("Monosaccharide Unit")
        unit_layout = QVBoxLayout(unit)
        self.unit_combo = QComboBox()
        self.unit_combo.currentIndexChanged.connect(self.load_unit_torsions)
        self.phi_slider = FloatSlider("phi prev-unit", -180, 180, 0, self.on_unit_torsions_changed)
        self.psi_slider = FloatSlider("psi prev-unit", -180, 180, 0, self.on_unit_torsions_changed)
        self.c2n_slider = FloatSlider("C2-N", -180, 180, 0, self.on_unit_torsions_changed)
        self.c1c4_flip_button = QPushButton("Flip C1-C4: off")
        self.c1c4_flip_button.clicked.connect(self.on_c1c4_flip_clicked)
        unit_layout.addWidget(self.unit_combo)
        unit_layout.addWidget(self.phi_slider)
        unit_layout.addWidget(self.psi_slider)
        unit_layout.addWidget(self.c2n_slider)
        unit_layout.addWidget(self.c1c4_flip_button)
        panel_layout.addWidget(unit)

        appearance = QGroupBox("Appearance")
        app_layout = QVBoxLayout(appearance)
        color_button = QPushButton("Choose Ring Color")
        color_button.clicked.connect(self.on_choose_ring_color)
        self.ring_color = QColor("#f4d58d")
        self.ring_opacity = FloatSlider("Ring opacity", 0.0, 1.0, 0.35, self.update_current_state)
        self.molecule_scale = FloatSlider("Molecule scale", 0.2, 5.0, 1.0, self.update_current_state)
        self.atom_size = FloatSlider("Atom/bond size", 0.2, 3.0, 1.0, self.update_current_state)
        app_layout.addWidget(color_button)
        app_layout.addWidget(self.ring_opacity)
        app_layout.addWidget(self.molecule_scale)
        app_layout.addWidget(self.atom_size)
        panel_layout.addWidget(appearance)

        sterics = QGroupBox("Steric Check")
        sterics_layout = QVBoxLayout(sterics)
        sterics_layout.addWidget(self.steric_label)
        panel_layout.addWidget(sterics)

        panel_layout.addWidget(self.status)
        panel_layout.addStretch(1)
        self.draw_colorbar()

    def on_build(self) -> None:
        try:
            self.sequence_edit.setText(replace_sequence_preserving_controls(self.sequence_edit.text()))
            self.rebuild_chain(reset_torsions=False)
        except Exception as exc:
            QMessageBox.critical(self, "Build failed", str(exc))

    def rebuild_chain(self, reset_torsions: bool) -> None:
        sequence = replace_sequence_preserving_controls(self.sequence_edit.text())
        self.base_state = build_chain(sequence, self.templates)
        if reset_torsions:
            self.torsions = {}
            self.c2n_torsions = {}
            self.c1c4_flips = {}
        else:
            self.torsions = {k: v for k, v in self.torsions.items() if k < len(sequence) - 1}
            self.c2n_torsions = {k: v for k, v in self.c2n_torsions.items() if k < len(sequence)}
            self.c1c4_flips = {k: v for k, v in self.c1c4_flips.items() if k < len(sequence)}
        self.update_unit_combo(sequence)
        self.load_unit_torsions()
        self.update_current_state(refocus=True)
        self.status.setText(f"Built {sequence}")

    def update_unit_combo(self, sequence: str) -> None:
        selected = self.unit_combo.currentIndex()
        self.unit_combo.blockSignals(True)
        self.unit_combo.clear()
        self.unit_combo.addItems([f"Unit {i + 1}" for i in range(len(sequence))])
        if self.unit_combo.count():
            self.unit_combo.setCurrentIndex(max(0, min(self.unit_combo.count() - 1, selected)))
        self.unit_combo.blockSignals(False)

    def selected_unit_index(self) -> int:
        return max(0, self.unit_combo.currentIndex())

    def load_unit_torsions(self) -> None:
        unit_i = self.selected_unit_index()
        link_vals = (0.0, 0.0) if unit_i == 0 else self.torsions.get(unit_i - 1, (0.0, 0.0, 0.0))[:2]
        vals = (*link_vals, self.c2n_torsions.get(unit_i, 0.0))
        for slider, value in zip([self.phi_slider, self.psi_slider, self.c2n_slider], vals):
            slider.set_value(value, emit=False)
        self.update_c1c4_button_text()
        self.update_current_state()

    def on_unit_torsions_changed(self) -> None:
        unit_i = self.selected_unit_index()
        if unit_i > 0:
            self.torsions[unit_i - 1] = (self.phi_slider.value(), self.psi_slider.value(), 0.0)
        self.c2n_torsions[unit_i] = self.c2n_slider.value()
        self.update_current_state()

    def on_c1c4_flip_clicked(self) -> None:
        unit_i = self.selected_unit_index()
        current = self.c1c4_flips.get(unit_i, 0.0)
        self.c1c4_flips[unit_i] = 0.0 if current else 180.0
        self.update_c1c4_button_text()
        self.update_current_state()

    def update_c1c4_button_text(self) -> None:
        unit_i = self.selected_unit_index()
        state = "on" if self.c1c4_flips.get(unit_i, 0.0) else "off"
        self.c1c4_flip_button.setText(f"Flip C1-C4: {state}")

    def update_current_state(self, refocus: bool = False) -> None:
        if self.base_state is None:
            return
        placement = tuple(slider.value() for slider in self.placement_sliders)
        self.current_state = apply_transforms(self.base_state, placement, self.torsions, self.c2n_torsions, self.c1c4_flips)
        self.update_steric_status()
        molecule = CanvasMolecule(self.current_state.atoms, self.current_state.bonds)
        self.viewer.set_scene(
            molecule,
            self._display_background_rgb(),
            self.background_range_angstrom,
            self.molecule_scale.value(),
            self.atom_size.value(),
            self.ring_color,
            self.ring_opacity.value(),
            refocus=refocus,
        )

    def on_load_sxm(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load SXM", str(self.root_dir), "SXM files (*.sxm);;All files (*.*)")
        if not path:
            return
        try:
            self.sxm_data = load_sxm_data(path)
        except Exception as exc:
            QMessageBox.critical(self, "SXM load failed", str(exc))
            return
        self.channel_combo.blockSignals(True)
        self.channel_combo.clear()
        self.channel_combo.addItems([frame.key for frame in self.sxm_data.frames])
        preferred = next((i for i, frame in enumerate(self.sxm_data.frames) if frame.key.lower().startswith("z forward")), 0)
        self.channel_combo.setCurrentIndex(preferred)
        self.channel_combo.blockSignals(False)
        self.on_background_changed(refocus=True)
        self.status.setText(f"Loaded {Path(path).name}")

    def on_load_png(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load PNG", str(self.root_dir), "PNG files (*.png);;All files (*.*)")
        if not path:
            return
        try:
            image = Image.open(path).convert("RGB")
        except OSError as exc:
            QMessageBox.critical(self, "PNG load failed", str(exc))
            return
        self.sxm_data = None
        self.channel_combo.clear()
        self.background_rgb = np.asarray(image, dtype=np.uint8)
        width, height = image.size
        self.background_range_angstrom = (width * 0.2, height * 0.2)
        self.update_current_state(refocus=True)
        self.status.setText(f"Loaded {Path(path).name}")

    def on_save_sdf(self) -> None:
        if self.current_state is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save SDF", str(self.root_dir / "fit.sdf"), "SDF files (*.sdf)")
        if path:
            write_sdf(path, self.current_state.atoms, self.current_state.bonds, self.gui_state_metadata())
            self.status.setText(f"Saved {path}")

    def on_export_avogadro_sdf(self) -> None:
        if self.current_state is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Avogadro SDF", str(self.root_dir / "fit_avogadro.sdf"), "SDF files (*.sdf)")
        if path:
            write_avogadro_sdf(path, self.current_state.atoms, self.current_state.bonds)
            self.status.setText(f"Exported Avogadro SDF: {path}")

    def on_load_saved_sdf(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load Saved/Temp SDF", str(self.root_dir), "SDF files (*.sdf);;All files (*.*)")
        if not path:
            return
        try:
            metadata = read_sdf_metadata(path)
            elements, coords, bonds = read_sdf_geometry(path)
            if metadata:
                self.restore_gui_state(metadata)
                self.status.setText(f"Loaded saved state from {Path(path).name}")
                return

            sequence, ok = QInputDialog.getText(
                self,
                "Sequence Required",
                "This SDF has no saved GUI metadata. Enter the A/D sequence used to create it:",
                text=self.sequence_edit.text(),
            )
            if not ok:
                return
            sequence = replace_sequence_preserving_controls(sequence)
            loaded_state = build_chain(sequence, self.templates)
            if len(loaded_state.atoms) != len(coords):
                raise ValueError(f"Atom count mismatch: sequence {sequence} builds {len(loaded_state.atoms)} atoms, SDF has {len(coords)} atoms")
            atoms = [Atom(label=template_atom.label, element=element, coord=coord) for template_atom, element, coord in zip(loaded_state.atoms, elements, coords)]
            self.sequence_edit.setText(sequence)
            self.base_state = ChainState(atoms=atoms, bonds=bonds or loaded_state.bonds, unit_atom_indices=loaded_state.unit_atom_indices, label_to_index=loaded_state.label_to_index)
            self.reset_all_transform_controls()
            self.update_unit_combo(sequence)
            self.load_unit_torsions()
            self.update_current_state(refocus=True)
            self.status.setText(f"Loaded geometry from {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Load SDF failed", str(exc))

    def gui_state_metadata(self) -> dict:
        return {
            "version": 1,
            "sequence": self.sequence_edit.text(),
            "placement": [slider.value() for slider in self.placement_sliders],
            "torsions": {str(k): list(v) for k, v in self.torsions.items()},
            "c2n_torsions": {str(k): v for k, v in self.c2n_torsions.items()},
            "c1c4_flips": {str(k): v for k, v in self.c1c4_flips.items()},
            "selected_unit": self.selected_unit_index(),
        }

    def restore_gui_state(self, metadata: dict) -> None:
        sequence = replace_sequence_preserving_controls(metadata.get("sequence", self.sequence_edit.text()))
        self.sequence_edit.setText(sequence)
        self.torsions = {int(k): tuple(v) for k, v in metadata.get("torsions", {}).items()}
        self.c2n_torsions = {int(k): float(v) for k, v in metadata.get("c2n_torsions", {}).items()}
        self.c1c4_flips = {int(k): float(v) for k, v in metadata.get("c1c4_flips", {}).items()}
        for slider, value in zip(self.placement_sliders, metadata.get("placement", [])):
            slider.set_value(float(value), emit=False)
        self.rebuild_chain(reset_torsions=False)
        selected = int(metadata.get("selected_unit", 0))
        if self.unit_combo.count():
            self.unit_combo.setCurrentIndex(max(0, min(self.unit_combo.count() - 1, selected)))
        self.load_unit_torsions()

    def reset_all_transform_controls(self) -> None:
        self.torsions = {}
        self.c2n_torsions = {}
        self.c1c4_flips = {}
        for slider in self.placement_sliders:
            slider.set_value(0.0, emit=False)
        for slider in [self.phi_slider, self.psi_slider, self.c2n_slider]:
            slider.set_value(0.0, emit=False)
        self.update_c1c4_button_text()

    def require_temp_folder(self) -> None:
        if self.temp_dir is not None:
            return
        QMessageBox.information(
            self,
            "Temporary SDF Folder Required",
            "Choose a folder for temporary SDF autosaves before using the GUI.",
        )
        if not self.choose_temp_folder(required=True):
            self.close()

    def choose_temp_folder(self, required: bool = False) -> bool:
        path = QFileDialog.getExistingDirectory(self, "Choose temporary SDF autosave folder", str(self.root_dir))
        if not path:
            if required:
                QMessageBox.critical(self, "Temp Folder Required", "No temp folder was selected. Closing the GUI.")
            return False
        self.temp_dir = Path(path)
        self.temp_folder_label.setText(f"Temp folder: {self.temp_dir}")
        self.autosave_timer.start()
        self.autosave_current_structure()
        return True

    def autosave_current_structure(self) -> None:
        if self.temp_dir is None or self.current_state is None:
            return
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        path = self.temp_dir / f"chitosan_autosave_{timestamp}.sdf"
        try:
            write_sdf(path, self.current_state.atoms, self.current_state.bonds, self.gui_state_metadata())
            self.prune_autosaves()
            self.status.setText(f"Autosaved temporary SDF: {path.name}")
        except OSError as exc:
            self.status.setText(f"Autosave failed: {exc}")

    def prune_autosaves(self) -> None:
        if self.temp_dir is None:
            return
        files = sorted(self.temp_dir.glob("chitosan_autosave_*.sdf"), key=lambda p: p.stat().st_mtime, reverse=True)
        for old_file in files[6:]:
            try:
                old_file.unlink()
            except OSError:
                pass

    def on_background_changed(self, *args, refocus: bool = False) -> None:
        if self.sxm_data is not None and self.channel_combo.currentIndex() >= 0:
            frame = self.sxm_data.frames[self.channel_combo.currentIndex()]
            values = self._apply_processing(frame.values)
            gray = self._scale_values_to_gray(values)
            self.background_rgb = self._apply_colormap(gray, self.colormap_combo.currentText())
            if frame.scan_range_nm is not None:
                self.background_range_angstrom = (frame.scan_range_nm[0] * 10.0, frame.scan_range_nm[1] * 10.0)
        self.draw_colorbar()
        self.update_current_state(refocus=refocus)

    def on_mirror_changed(self) -> None:
        self.update_current_state()

    def on_reset_contrast(self) -> None:
        self.contrast_low.set_value(1.0, emit=False)
        self.contrast_high.set_value(99.0, emit=False)
        self.on_background_changed()

    def on_choose_ring_color(self) -> None:
        color = QColorDialog.getColor(self.ring_color, self, "Choose ring color")
        if color.isValid():
            self.ring_color = color
            self.update_current_state()

    def _display_background_rgb(self) -> np.ndarray | None:
        if self.background_rgb is None:
            return None
        image = self.background_rgb
        if self.mirror_x.isChecked():
            image = image[:, ::-1]
        if self.mirror_y.isChecked():
            image = image[::-1, :]
        return np.ascontiguousarray(image)

    def _apply_processing(self, values: np.ndarray) -> np.ndarray:
        data = values
        if self.gaussian_enabled.isChecked():
            data = self._gaussian_smooth(data, self.gaussian_sigma.value())
        if not self.cosine_enabled.isChecked():
            return data
        cutoff = max(0.01, min(0.5, self.cosine_cutoff.value()))
        strength = max(0.0, min(1.0, self.cosine_strength.value()))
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
        lo, hi = np.percentile(finite, [self.contrast_low.value(), self.contrast_high.value()])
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
            rgb = np.stack([np.clip(3 * t, 0, 1), np.clip(3 * t - 1, 0, 1), np.clip(3 * t - 2, 0, 1)], axis=-1)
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
        if cmap == "hsv":
            return self._hsv_colormap(t)
        if cmap == "julio":
            stops = np.array(
                [
                    (0, 0, 0),
                    (24, 18, 69),
                    (38, 72, 132),
                    (46, 138, 139),
                    (111, 190, 104),
                    (246, 229, 84),
                    (255, 255, 255),
                ],
                dtype=np.float32,
            )
            return self._interpolated_colormap(t, stops)
        return np.repeat(gray[..., None], 3, axis=-1)

    def _interpolated_colormap(self, t: np.ndarray, stops: np.ndarray) -> np.ndarray:
        pos = t * (len(stops) - 1)
        idx = np.clip(pos.astype(np.int16), 0, len(stops) - 2)
        frac = pos - idx
        rgb = stops[idx] * (1 - frac[..., None]) + stops[idx + 1] * frac[..., None]
        return rgb.astype(np.uint8)

    def _hsv_colormap(self, t: np.ndarray) -> np.ndarray:
        h = (2.0 / 3.0) * (1.0 - t)
        s = np.ones_like(t)
        v = np.ones_like(t)
        i = np.floor(h * 6.0).astype(np.int16)
        f = h * 6.0 - i
        p = v * (1.0 - s)
        q = v * (1.0 - f * s)
        u = v * (1.0 - (1.0 - f) * s)
        i = i % 6
        rgb = np.zeros(t.shape + (3,), dtype=np.float32)
        masks = [i == n for n in range(6)]
        rgb[masks[0]] = np.stack([v, u, p], axis=-1)[masks[0]]
        rgb[masks[1]] = np.stack([q, v, p], axis=-1)[masks[1]]
        rgb[masks[2]] = np.stack([p, v, u], axis=-1)[masks[2]]
        rgb[masks[3]] = np.stack([p, q, v], axis=-1)[masks[3]]
        rgb[masks[4]] = np.stack([u, p, v], axis=-1)[masks[4]]
        rgb[masks[5]] = np.stack([v, p, q], axis=-1)[masks[5]]
        return (rgb * 255).astype(np.uint8)

    def draw_colorbar(self) -> None:
        gray = np.linspace(0, 255, 256, dtype=np.uint8)[None, :]
        rgb = np.repeat(self._apply_colormap(gray, self.colormap_combo.currentText()), 20, axis=0)
        image = QImage(rgb.data, rgb.shape[1], rgb.shape[0], rgb.strides[0], QImage.Format_RGB888).copy()
        self.colorbar.setPixmap(QPixmap.fromImage(image).scaledToWidth(320, Qt.SmoothTransformation))

    def update_steric_status(self) -> None:
        if self.current_state is None:
            return
        clashes = self.find_steric_clashes(cutoff=1.15)
        if clashes:
            self.steric_label.setText(f"Steric: {len(clashes)} clash(es)")
            self.steric_label.setStyleSheet("background:#d62728; color:white; font-weight:bold; padding:4px;")
        else:
            self.steric_label.setText("Steric: OK")
            self.steric_label.setStyleSheet("background:#2ca02c; color:white; font-weight:bold; padding:4px;")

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


def main() -> None:
    app = QApplication(sys.argv)
    window = MainWindow(Path(__file__).resolve().parents[1])
    window.show()
    QTimer.singleShot(0, window.require_temp_folder)
    sys.exit(app.exec())
