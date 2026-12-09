"""Export one BREP solid for each component of the original STEP assemblies."""

from argparse import ArgumentParser
from pathlib import Path

import FreeCAD as App
import Import

ROOT = Path(__file__).resolve().parent
ASSEMBLIES = {
    "diagonal": ("사방사선.step", ("A", "B", "C", "D")),
    "bridge": ("장인 공.step", ("A", "B", "C", "D")),
    "revi": ("LPBF_RevI_40mm_ASSEMBLED_fixed.step", ("A", "B", "KEY")),
}


def export(src, out, case, labels):
    doc = App.newDocument(case)
    try:
        Import.insert(str(src), doc.Name)
        parts = [
            obj.Shape
            for obj in doc.Objects
            if obj.TypeId == "Part::Feature" and obj.Shape.Solids
        ]
        if len(parts) != len(labels):
            raise ValueError(f"Expected {len(labels)} solids for {src}, got {len(parts)}.")
        out.mkdir(parents=True, exist_ok=True)
        for label, shape in zip(labels, parts):
            target = out / f"part_{label}.brep"
            shape.exportBrep(str(target))
            print(target)
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--step-dir", type=Path, required=True)
    parser.add_argument("--cases-dir", type=Path, default=ROOT / "rebuilt-cases")
    args = parser.parse_args()
    for case, (filename, labels) in ASSEMBLIES.items():
        source = args.step_dir.resolve() / filename
        if not source.is_file():
            raise FileNotFoundError(source)
        export(source, args.cases_dir.resolve() / case, case, labels)
