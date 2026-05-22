from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .geometry import Vec3, add, centroid, normalize, rotate_point_around_axis, rotate_xyz, scale, sub
from .sdf import Atom, SdfMolecule, read_labeled_sdf

RING_LABELS = ["C1", "C2", "C3", "C4", "C5", "O5C5"]
ACETYL_LABELS = {"C1Ac", "C2Ac", "O2Ac", "HC2Ac"}


@dataclass
class UnitTemplate:
    atoms: list[Atom]
    bonds: list[tuple[int, int, int]]


@dataclass
class ChainState:
    atoms: list[Atom]
    bonds: list[tuple[int, int, int]]
    unit_atom_indices: list[list[int]]
    label_to_index: list[dict[str, list[int]]]


def load_templates(root: str | Path) -> dict[str, UnitTemplate]:
    root = Path(root)
    a = read_labeled_sdf(root / "A.sdf", root / "A_labelled.txt")
    a_template = UnitTemplate(atoms=a.atoms, bonds=a.bonds)
    d_template = _make_d_from_a(a)
    return {"A": a_template, "D": d_template}


def _make_d_from_a(a: SdfMolecule) -> UnitTemplate:
    keep_old_to_new: dict[int, int] = {}
    atoms: list[Atom] = []
    for old_i, atom in enumerate(a.atoms):
        if atom.label in ACETYL_LABELS:
            continue
        keep_old_to_new[old_i] = len(atoms)
        atoms.append(atom)

    bonds = []
    for old_a, old_b, order in a.bonds:
        if old_a in keep_old_to_new and old_b in keep_old_to_new:
            bonds.append((keep_old_to_new[old_a], keep_old_to_new[old_b], order))

    by_label = _label_lookup(a.atoms)
    n = a.atoms[by_label["N"][0]].coord
    c1ac = a.atoms[by_label["C1Ac"][0]].coord
    new_h = add(n, scale(normalize(sub(c1ac, n)), 1.02))
    n_new = _label_lookup(atoms)["N"][0]
    atoms.append(Atom(label="HN", element="H", coord=new_h))
    bonds.append((n_new, len(atoms) - 1, 1))
    return UnitTemplate(atoms=atoms, bonds=bonds)


def build_chain(sequence: str, templates: dict[str, UnitTemplate]) -> ChainState:
    sequence = sequence.upper().strip()
    if not sequence or any(ch not in templates for ch in sequence):
        raise ValueError("Sequence must contain only A and D units")

    atoms: list[Atom] = []
    bonds: list[tuple[int, int, int]] = []
    unit_atom_indices: list[list[int]] = []
    label_to_index: list[dict[str, list[int]]] = []

    previous_o1_position: Vec3 | None = None
    previous_c1_global: int | None = None

    for unit_i, code in enumerate(sequence):
        template = templates[code]
        local_lookup = _label_lookup(template.atoms)
        offset = (0.0, 0.0, 0.0)
        if previous_o1_position is not None:
            offset = sub(previous_o1_position, template.atoms[local_lookup["O4C4"][0]].coord)

        remove_labels = set()
        if unit_i < len(sequence) - 1:
            remove_labels.update({"O1C1", "HO1"})
        if unit_i > 0:
            remove_labels.add("HO4")

        old_to_global: dict[int, int] = {}
        unit_indices: list[int] = []
        unit_lookup: dict[str, list[int]] = {}
        for old_i, atom in enumerate(template.atoms):
            if atom.label in remove_labels:
                continue
            coord = add(atom.coord, offset)
            global_i = len(atoms)
            atoms.append(Atom(label=f"U{unit_i + 1}:{atom.label}", element=atom.element, coord=coord))
            old_to_global[old_i] = global_i
            unit_indices.append(global_i)
            unit_lookup.setdefault(atom.label, []).append(global_i)

        for old_a, old_b, order in template.bonds:
            if old_a in old_to_global and old_b in old_to_global:
                bonds.append((old_to_global[old_a], old_to_global[old_b], order))

        if previous_c1_global is not None:
            bonds.append((previous_c1_global, unit_lookup["O4C4"][0], 1))

        unit_atom_indices.append(unit_indices)
        label_to_index.append(unit_lookup)

        if unit_i < len(sequence) - 1:
            previous_o1_position = add(template.atoms[local_lookup["O1C1"][0]].coord, offset)
        previous_c1_global = unit_lookup["C1"][0]

    return ChainState(atoms=atoms, bonds=bonds, unit_atom_indices=unit_atom_indices, label_to_index=label_to_index)


def apply_transforms(
    state: ChainState,
    placement: tuple[float, float, float, float, float, float],
    torsions: dict[int, tuple[float, float, float]],
    c2n_torsions: dict[int, float] | None = None,
    c1c4_flips: dict[int, float] | None = None,
) -> ChainState:
    atoms = [Atom(label=a.label, element=a.element, coord=a.coord) for a in state.atoms]

    for link_i in sorted(torsions):
        if link_i < 0 or link_i >= len(state.unit_atom_indices) - 1:
            continue
        phi, psi, omega = torsions[link_i]
        downstream = [idx for unit in state.unit_atom_indices[link_i + 1 :] for idx in unit]
        axes = [
            (state.label_to_index[link_i]["C1"][0], state.label_to_index[link_i + 1]["O4C4"][0], phi),
            (state.label_to_index[link_i + 1]["O4C4"][0], state.label_to_index[link_i + 1]["C4"][0], psi),
            (state.label_to_index[link_i + 1]["C4"][0], state.label_to_index[link_i + 1]["C5"][0], omega),
        ]
        for a_i, b_i, angle in axes:
            if angle == 0:
                continue
            axis_a = atoms[a_i].coord
            axis_b = atoms[b_i].coord
            for idx in downstream:
                atom = atoms[idx]
                atoms[idx] = Atom(atom.label, atom.element, rotate_point_around_axis(atom.coord, axis_a, axis_b, angle))

    if c2n_torsions:
        for unit_i, angle in sorted(c2n_torsions.items()):
            if angle == 0 or unit_i < 0 or unit_i >= len(state.unit_atom_indices):
                continue
            lookup = state.label_to_index[unit_i]
            if "C2" not in lookup or "N" not in lookup:
                continue
            atom_list = _n_substituent_atoms(lookup)
            if not atom_list:
                continue
            axis_a = atoms[lookup["C2"][0]].coord
            axis_b = atoms[lookup["N"][0]].coord
            for idx in atom_list:
                atom = atoms[idx]
                atoms[idx] = Atom(atom.label, atom.element, rotate_point_around_axis(atom.coord, axis_a, axis_b, angle))

    if c1c4_flips:
        for unit_i, angle in sorted(c1c4_flips.items()):
            if angle == 0 or unit_i < 0 or unit_i >= len(state.unit_atom_indices):
                continue
            lookup = state.label_to_index[unit_i]
            if "C1" not in lookup or "C4" not in lookup:
                continue
            fixed_anchors = set(lookup.get("O1C1", [])) | set(lookup.get("O4C4", []))
            unit_atoms = [idx for idx in state.unit_atom_indices[unit_i] if idx not in fixed_anchors]
            axis_a = atoms[lookup["C1"][0]].coord
            axis_b = atoms[lookup["C4"][0]].coord
            for idx in unit_atoms:
                atom = atoms[idx]
                atoms[idx] = Atom(atom.label, atom.element, rotate_point_around_axis(atom.coord, axis_a, axis_b, angle))

    x, y, z, rx, ry, rz = placement
    unit1_center = centroid([atoms[idx].coord for idx in state.unit_atom_indices[0]])
    placed = []
    for atom in atoms:
        shifted = sub(atom.coord, unit1_center)
        rotated = rotate_xyz(shifted, rx, ry, rz)
        placed.append(Atom(atom.label, atom.element, add(rotated, (x, y, z))))

    return ChainState(placed, state.bonds, state.unit_atom_indices, state.label_to_index)


def _n_substituent_atoms(lookup: dict[str, list[int]]) -> list[int]:
    labels = ["C1Ac", "C2Ac", "O2Ac", "HC2Ac", "HN"]
    atoms: list[int] = []
    for label in labels:
        atoms.extend(lookup.get(label, []))
    return atoms


def replace_sequence_preserving_controls(sequence: str) -> str:
    sequence = sequence.upper().replace(" ", "")
    if not sequence or any(ch not in "AD" for ch in sequence):
        raise ValueError("Use a sequence like AAAA or ADAA")
    return sequence


def _label_lookup(atoms: list[Atom]) -> dict[str, list[int]]:
    lookup: dict[str, list[int]] = {}
    for i, atom in enumerate(atoms):
        lookup.setdefault(atom.label, []).append(i)
    return lookup
