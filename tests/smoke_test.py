from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from chitosan_builder.molecule import apply_transforms, build_chain, load_templates
from chitosan_builder.sdf import write_sdf
from chitosan_builder.sxm import load_sxm_data, load_sxm_preview


def main() -> None:
    root = ROOT
    templates = load_templates(root)
    assert len(templates["A"].atoms) == 30
    assert len(templates["D"].atoms) == 25

    chain = build_chain("ADAA", templates)
    assert len(chain.unit_atom_indices) == 4
    assert chain.label_to_index[0].get("O1C1") is None
    assert chain.label_to_index[1].get("HO4") is None
    assert chain.label_to_index[-1].get("O1C1") is not None

    moved = apply_transforms(chain, (1, 2, 3, 10, 20, 30), {0: (30, 0, 0), 2: (0, 45, 0)})
    out = root / "smoke_fit.sdf.tmp"
    write_sdf(out, moved.atoms, moved.bonds)
    out.unlink()

    for sxm in root.glob("*.sxm"):
        preview = load_sxm_preview(sxm)
        assert preview.width > 0
        assert preview.height > 0
        assert len(preview.pixels) == preview.width * preview.height
        sxm_data = load_sxm_data(sxm)
        assert sxm_data.frames
        assert any("Z" in frame.key for frame in sxm_data.frames)
    print("smoke test passed")


if __name__ == "__main__":
    main()
