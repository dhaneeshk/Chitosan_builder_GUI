from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from ase.data import atomic_numbers, covalent_radii
from ase.data.colors import jmol_colors
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QImage, QMouseEvent, QPainter, QPen, QBrush, QPixmap, QWheelEvent
from PySide6.QtWidgets import QWidget

from .sdf import Atom

ASE_BACKGROUND = "#ffffff"
ASE_FOREGROUND = (0.82, 0.82, 0.82, 1.0)
ASE_RADII_SCALE = 0.89


@dataclass(frozen=True)
class CanvasMolecule:
    atoms: list[Atom]
    bonds: list[tuple[int, int, int]]


class StructureCanvas(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.setMinimumSize(640, 520)
        self.setMouseTracking(True)
        self.molecule: CanvasMolecule | None = None
        self.background_rgb: np.ndarray | None = None
        self.background_pixmap: QPixmap | None = None
        self.background_range_angstrom = (60.0, 60.0)
        self.rotation = rotation_matrix(0.0, 0.0, 0.0)
        self.scale = 1.0
        self.pan = np.zeros(2)
        self.view_center = np.zeros(3)
        self.has_focused_once = False
        self.pending_initial_focus = False
        self.last_mouse_position: QPointF | None = None
        self.molecule_scale = 1.0
        self.atom_size_scale = 1.0
        self.ring_color = QColor("#f4d58d")
        self.ring_opacity = 0.35

    def set_scene(
        self,
        molecule: CanvasMolecule | None,
        background_rgb: np.ndarray | None,
        background_range_angstrom: tuple[float, float] | None,
        molecule_scale: float,
        atom_size_scale: float,
        ring_color: QColor | None = None,
        ring_opacity: float = 0.35,
        refocus: bool = False,
    ) -> None:
        self.molecule = molecule
        self.background_rgb = background_rgb
        self.background_pixmap = self._rgb_to_pixmap(background_rgb) if background_rgb is not None else None
        if background_range_angstrom is not None:
            self.background_range_angstrom = background_range_angstrom
        self.molecule_scale = molecule_scale
        self.atom_size_scale = atom_size_scale
        if ring_color is not None:
            self.ring_color = ring_color
        self.ring_opacity = max(0.0, min(1.0, ring_opacity))
        if refocus or not self.has_focused_once:
            self.focus()
            self.has_focused_once = True
        self.update()

    def reset_view(self) -> None:
        self.rotation = rotation_matrix(0.0, 0.0, 0.0)
        self.scale = 1.0
        self.pan = np.zeros(2)
        self.view_center = np.zeros(3)
        self.has_focused_once = False
        self.focus()
        self.update()

    def top_view(self) -> None:
        self.rotation = rotation_matrix(0.0, 0.0, 0.0)
        self.focus()
        self.update()

    def isometric_view(self) -> None:
        self.rotation = rotation_matrix(22.0, 0.0, -35.0)
        self.focus()
        self.update()

    def focus(self) -> None:
        if self.background_pixmap is not None:
            range_x, range_y = self.background_range_angstrom
            self.view_center = np.zeros(3)
            self.scale = min(self.width() / max(range_x, 1e-6), self.height() / max(range_y, 1e-6))
            self.pan = np.zeros(2)
            return
        points = self._scene_points()
        if points.size == 0:
            self.scale = 1.0
            self.view_center = np.zeros(3)
            return
        self.view_center = points.mean(axis=0)
        projected = points @ self.rotation
        lower = projected[:, :2].min(axis=0)
        upper = projected[:, :2].max(axis=0)
        span = np.maximum(upper - lower, 1e-6)
        margin = 0.82
        self.scale = min(self.width() / span[0], self.height() / span[1]) * margin
        self.pan = np.zeros(2)

    def paintEvent(self, event) -> None:  # noqa: N802
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.fillRect(self.rect(), QColor(ASE_BACKGROUND))

        self._draw_fixed_background(painter)
        if self.molecule is None or not self.molecule.atoms:
            painter.setPen(QPen(QColor("#dddddd"), 1))
            painter.drawText(self.rect(), Qt.AlignCenter, "No structure loaded")
            return
        positions, radii = self._projected_atom_data()
        self._draw_pyranose_rings(painter, positions)
        self._draw_bonds(painter, positions)
        self._draw_atoms(painter, positions, radii)

    def mousePressEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        self.last_mouse_position = event.position()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        if self.last_mouse_position is None:
            self.last_mouse_position = event.position()
            return
        delta = event.position() - self.last_mouse_position
        self.last_mouse_position = event.position()
        if event.buttons() & Qt.LeftButton:
            self.rotation = self.rotation @ rotation_matrix(float(-delta.y()) * 0.5, float(-delta.x()) * 0.5, 0.0)
            self.update()
        elif event.buttons() & (Qt.MiddleButton | Qt.RightButton):
            self.pan += np.array([float(delta.x()), float(delta.y())])
            self.update()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        self.last_mouse_position = None

    def wheelEvent(self, event: QWheelEvent) -> None:  # noqa: N802
        factor = 1.15 if event.angleDelta().y() > 0 else 1 / 1.15
        self.scale *= factor
        self.update()

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        self.focus()
        self.update()

    def _scene_points(self) -> np.ndarray:
        points = []
        range_x, range_y = self.background_range_angstrom
        points.extend(
            [
                [-range_x / 2, -range_y / 2, 0],
                [range_x / 2, -range_y / 2, 0],
                [range_x / 2, range_y / 2, 0],
                [-range_x / 2, range_y / 2, 0],
            ]
        )
        if self.molecule is not None:
            points.extend([list(atom.coord) for atom in self.molecule.atoms])
        return np.array(points, dtype=float) if points else np.empty((0, 3))

    def _project_points(self, points: np.ndarray) -> np.ndarray:
        center = (self.view_center @ self.rotation)[:2]
        projected = points @ self.rotation
        screen = (projected[:, :2] - center) * self.scale
        screen[:, 0] += self.width() / 2 + self.pan[0]
        screen[:, 1] = self.height() / 2 - screen[:, 1] + self.pan[1]
        return np.column_stack([screen, projected[:, 2]])

    def _projected_atom_data(self) -> tuple[np.ndarray, np.ndarray]:
        assert self.molecule is not None
        positions = np.array([atom.coord for atom in self.molecule.atoms], dtype=float) * self.molecule_scale
        numbers = np.array([atomic_numbers.get(atom.element, 6) for atom in self.molecule.atoms], dtype=int)
        radii = covalent_radii[numbers] * ASE_RADII_SCALE * self.scale * self.atom_size_scale
        return self._project_points(positions), radii

    def _draw_fixed_background(self, painter: QPainter) -> None:
        if self.background_pixmap is None:
            return
        target = self._background_target_rect()
        painter.drawPixmap(target, self.background_pixmap, QRectF(self.background_pixmap.rect()))

    def _background_target_rect(self) -> QRectF:
        range_x, range_y = self.background_range_angstrom
        if range_x <= 0 or range_y <= 0:
            return QRectF(0, 0, self.width(), self.height())
        widget_ratio = self.width() / max(self.height(), 1)
        bg_ratio = range_x / range_y
        if widget_ratio > bg_ratio:
            height = float(self.height())
            width = height * bg_ratio
        else:
            width = float(self.width())
            height = width / bg_ratio
        return QRectF((self.width() - width) / 2.0, (self.height() - height) / 2.0, width, height)

    def _rgb_to_pixmap(self, rgb: np.ndarray) -> QPixmap:
        image = np.ascontiguousarray(rgb, dtype=np.uint8)
        qimage = QImage(image.data, image.shape[1], image.shape[0], image.strides[0], QImage.Format_RGB888).copy()
        return QPixmap.fromImage(qimage)

    def _draw_bonds(self, painter: QPainter, positions: np.ndarray) -> None:
        assert self.molecule is not None
        pen = QPen(QColor("#111111"), max(1.0, 2.0 * self.atom_size_scale))
        painter.setPen(pen)
        items = []
        for a, b, _order in self.molecule.bonds:
            items.append(((positions[a, 2] + positions[b, 2]) / 2.0, a, b))
        for _depth, a, b in sorted(items, key=lambda item: item[0]):
            painter.drawLine(QPointF(float(positions[a, 0]), float(positions[a, 1])), QPointF(float(positions[b, 0]), float(positions[b, 1])))

    def _draw_pyranose_rings(self, painter: QPainter, positions: np.ndarray) -> None:
        if self.molecule is None or self.ring_opacity <= 0:
            return
        ring_order = ["C1", "C2", "C3", "C4", "C5", "O5C5"]
        units: dict[str, dict[str, int]] = {}
        for index, atom in enumerate(self.molecule.atoms):
            if ":" not in atom.label:
                continue
            unit, label = atom.label.split(":", 1)
            units.setdefault(unit, {})[label] = index
        rings = []
        for labels in units.values():
            if all(label in labels for label in ring_order):
                atom_indices = [labels[label] for label in ring_order]
                depth = float(np.mean([positions[idx, 2] for idx in atom_indices]))
                rings.append((depth, atom_indices))
        color = QColor(self.ring_color)
        color.setAlphaF(self.ring_opacity)
        painter.setBrush(QBrush(color))
        painter.setPen(QPen(QColor("#8a6d1f"), max(1.0, 1.5 * self.atom_size_scale)))
        for _depth, atom_indices in sorted(rings, key=lambda item: item[0]):
            painter.drawPolygon([QPointF(float(positions[idx, 0]), float(positions[idx, 1])) for idx in atom_indices])

    def _draw_atoms(self, painter: QPainter, positions: np.ndarray, radii: np.ndarray) -> None:
        assert self.molecule is not None
        order = np.argsort(positions[:, 2])
        for index in order:
            x, y, _ = positions[index]
            radius = max(float(radii[index]), 2.0)
            number = atomic_numbers.get(self.molecule.atoms[index].element, 6)
            color = QColor.fromRgbF(*jmol_colors[number])
            painter.setPen(QPen(QColor("#000000"), 1.0))
            painter.setBrush(QBrush(color))
            painter.drawEllipse(QPointF(float(x), float(y)), radius, radius)

    def _draw_axes(self, painter: QPainter) -> None:
        if self.molecule is None or not self.molecule.atoms:
            origin = np.zeros(3)
            length = 5.0
        else:
            positions = np.array([atom.coord for atom in self.molecule.atoms], dtype=float) * self.molecule_scale
            origin = positions.mean(axis=0)
            length = max(float(np.ptp(positions, axis=0).max()) * 0.18, 2.0)
        axes = (
            (np.array([origin, origin + [length, 0, 0]], dtype=float), QColor("#cc0000")),
            (np.array([origin, origin + [0, length, 0]], dtype=float), QColor("#008800")),
            (np.array([origin, origin + [0, 0, length]], dtype=float), QColor("#0040dd")),
        )
        for segment, color in axes:
            points = self._project_points(segment)
            painter.setPen(QPen(color, 2.0))
            painter.drawLine(QPointF(float(points[0, 0]), float(points[0, 1])), QPointF(float(points[1, 0]), float(points[1, 1])))


def rotation_matrix(x_deg: float, y_deg: float, z_deg: float) -> np.ndarray:
    x, y, z = np.deg2rad([x_deg, y_deg, z_deg])
    rx = np.array([[1, 0, 0], [0, np.cos(x), -np.sin(x)], [0, np.sin(x), np.cos(x)]])
    ry = np.array([[np.cos(y), 0, np.sin(y)], [0, 1, 0], [-np.sin(y), 0, np.cos(y)]])
    rz = np.array([[np.cos(z), -np.sin(z), 0], [np.sin(z), np.cos(z), 0], [0, 0, 1]])
    return rz @ ry @ rx
