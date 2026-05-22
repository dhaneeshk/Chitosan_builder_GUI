from __future__ import annotations

from dataclasses import dataclass
import json
import textwrap
from pathlib import Path

from .geometry import Vec3


@dataclass(frozen=True)
class Atom:
    label: str
    element: str
    coord: Vec3


@dataclass(frozen=True)
class SdfMolecule:
    atoms: list[Atom]
    bonds: list[tuple[int, int, int]]


def _parse_counts_line(line: str) -> tuple[int, int]:
    parts = line.split()
    if parts and parts[0].isdigit() and len(parts[0]) > 3 and len(line) >= 6:
        atom_text = line[0:3].strip()
        bond_text = line[3:6].strip()
        if atom_text.isdigit() and bond_text.isdigit():
            return int(atom_text), int(bond_text)
    if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
        return int(parts[0]), int(parts[1])
    if len(line) >= 6:
        atom_text = line[0:3].strip()
        bond_text = line[3:6].strip()
        if atom_text.isdigit() and bond_text.isdigit():
            return int(atom_text), int(bond_text)
    raise ValueError(f"Could not parse SDF counts line: {line!r}")


def _parse_bond_line(line: str) -> tuple[int, int, int]:
    parts = line.split()
    if parts and parts[0].isdigit() and len(parts[0]) > 3 and len(line) >= 9:
        a_text = line[0:3].strip()
        b_text = line[3:6].strip()
        order_text = line[6:9].strip()
        if a_text.isdigit() and b_text.isdigit() and order_text.isdigit():
            return int(a_text) - 1, int(b_text) - 1, int(order_text)
    if len(parts) >= 3:
        return int(parts[0]) - 1, int(parts[1]) - 1, int(parts[2])
    if len(line) >= 9:
        a_text = line[0:3].strip()
        b_text = line[3:6].strip()
        order_text = line[6:9].strip()
        if a_text.isdigit() and b_text.isdigit() and order_text.isdigit():
            return int(a_text) - 1, int(b_text) - 1, int(order_text)
    raise ValueError(f"Could not parse SDF bond line: {line!r}")


def read_labels(path: str | Path) -> list[str]:
    labels = [line.strip() for line in Path(path).read_text().splitlines() if line.strip()]
    if len(labels) != len(set((i, label) for i, label in enumerate(labels))):
        raise ValueError(f"Could not read labels from {path}")
    return labels


def read_labeled_sdf(sdf_path: str | Path, label_path: str | Path) -> SdfMolecule:
    lines = Path(sdf_path).read_text().splitlines()
    labels = read_labels(label_path)
    if len(lines) < 4:
        raise ValueError(f"SDF is too short: {sdf_path}")

    atom_count, bond_count = _parse_counts_line(lines[3])
    if atom_count != len(labels):
        raise ValueError(f"{sdf_path} has {atom_count} atoms but {label_path} has {len(labels)} labels")

    atoms: list[Atom] = []
    for label, line in zip(labels, lines[4 : 4 + atom_count]):
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"Bad atom line in {sdf_path}: {line!r}")
        atoms.append(Atom(label=label, element=parts[3], coord=(float(parts[0]), float(parts[1]), float(parts[2]))))

    bonds: list[tuple[int, int, int]] = []
    for line in lines[4 + atom_count : 4 + atom_count + bond_count]:
        bonds.append(_parse_bond_line(line))
    return SdfMolecule(atoms=atoms, bonds=bonds)


def read_sdf_geometry(path: str | Path) -> tuple[list[str], list[Vec3], list[tuple[int, int, int]]]:
    lines = Path(path).read_text().splitlines()
    if len(lines) < 4:
        raise ValueError(f"SDF is too short: {path}")
    atom_count, bond_count = _parse_counts_line(lines[3])
    elements: list[str] = []
    coords: list[Vec3] = []
    for line in lines[4 : 4 + atom_count]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"Bad atom line in {path}: {line!r}")
        coords.append((float(parts[0]), float(parts[1]), float(parts[2])))
        elements.append(parts[3])
    bonds: list[tuple[int, int, int]] = []
    for line in lines[4 + atom_count : 4 + atom_count + bond_count]:
        bonds.append(_parse_bond_line(line))
    return elements, coords, bonds


def read_sdf_metadata(path: str | Path) -> dict:
    lines = Path(path).read_text().splitlines()
    for i, line in enumerate(lines):
        if line.strip() == ">  <CHITOSAN_BUILDER_STATE>":
            payload: list[str] = []
            for value in lines[i + 1 :]:
                if not value.strip():
                    break
                payload.append(value)
            if payload:
                return json.loads("".join(payload))
    return {}


def _write_property(handle, name: str, value: object) -> None:
    payload = json.dumps(value, sort_keys=True)
    handle.write(f">  <{name}>\n")
    for chunk in textwrap.wrap(payload, width=200, break_long_words=False, break_on_hyphens=False):
        handle.write(chunk + "\n")
    handle.write("\n")


def write_sdf(path: str | Path, atoms: list[Atom], bonds: list[tuple[int, int, int]], metadata: dict | None = None) -> None:
    with Path(path).open("w", encoding="utf-8") as handle:
        handle.write("Chitosan STM Fit\n")
        handle.write("chitosan_builder\n")
        handle.write("Generated by Python GUI\n")
        handle.write(f"{len(atoms):>3d} {len(bonds):>3d}  0  0  0  0  0  0  0  0  0  0999 V2000\n")
        for atom in atoms:
            x, y, z = atom.coord
            handle.write(f"{x:10.4f}{y:10.4f}{z:10.4f} {atom.element:<2s}  0  0  0  0  0  0  0  0  0  0  0  0\n")
        for a, b, order in bonds:
            handle.write(f"{a + 1:>3d} {b + 1:>3d} {order:>3d}  0  0  0  0\n")
        handle.write("M  END\n")
        _write_property(handle, "ATOM_LABELS", [atom.label for atom in atoms])
        if metadata is not None:
            _write_property(handle, "CHITOSAN_BUILDER_STATE", metadata)
        handle.write("$$$$\n")


def write_avogadro_sdf(path: str | Path, atoms: list[Atom], bonds: list[tuple[int, int, int]]) -> None:
    """Write a strict molecule-only V2000 SDF for external viewers.

    This intentionally omits GUI metadata/property blocks and uses fixed-width
    MDL fields because Avogadro is stricter about V2000 column positions.
    """
    with Path(path).open("w", encoding="utf-8") as handle:
        handle.write("Chitosan STM Fit\n")
        handle.write("chitosan_builder\n")
        handle.write("Exported for Avogadro\n")
        handle.write(f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0            999 V2000\n")
        for atom in atoms:
            x, y, z = atom.coord
            handle.write(f"{x:10.4f}{y:10.4f}{z:10.4f} {atom.element:<2s}  0  0  0  0  0  0  0  0  0  0  0  0\n")
        for a, b, order in bonds:
            handle.write(f"{a + 1:3d}{b + 1:3d}{order:3d}  0  0  0  0\n")
        handle.write("M  END\n$$$$\n")
