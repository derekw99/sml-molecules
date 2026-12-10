#!/usr/bin/env python3
"""Export built SML structures into this static site.

Reads a local SML checkout and writes only coordinates plus derived
metadata. It does not copy SML source, manuals, or notes.

    python tools/export_from_sml.py /path/to/sml
    python tools/export_from_sml.py /path/to/sml --out .

A molecule is included when SML wrote a structure JSON (a ``molecule``
atom list, or a ``molecules`` list for a hydrogen-bond assembly).
Inputs with no JSON are skipped. Sugar and ATP are included. Hydrogen-bond
assemblies that live in ``data/`` (a ``$MOL`` input, or a multi-fragment
JSON) are filed under Clusters instead of CHOPNS.

Properties come from RDKit applied to the SMILES. When the SMILES is not
a chemical SMILES (a peptide or polysaccharide sequence), counts are taken
from the built atoms instead. The SDF coordinates are always SML's.

Alternate names are the ``$AKA`` lines (comma-separated aliases on one
line, or several lines). ``$PHYP`` and ``$CHMP`` are copied as written.
A ``{name}.jpg`` next to the structure is copied to ``molecules/images/``.
Each run also writes ``molecules/version.json``. The site uses that stamp
so a normal reload fetches the new index and media.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

DIRS = ("data", "med", "sugar", "ATP", "protein", "dna", "rna")
CATEGORY_FOR = {
    "med": "Medicines",
    "sugar": "Sugars",
    "ATP": "ATP",
    "protein": "Proteins",
    "dna": "DNA",
    "rna": "RNA",
}
CATEGORY_ORDER = [
    "CHOPNS",
    "Medicines",
    "Clusters",
    "Sugars",
    "ATP",
    "Proteins",
    "RNA",
    "DNA",
]
VERDICT_RE = re.compile(r"(?m)^verdict:\s*(OK|MINOR|ERROR|REF BAD|NOT RUN)\b")
SUMMARY_RE = re.compile(r"(?m)^summary:\s*(.+?)\s*$")
ISSUE_RE = re.compile(r"^\*\*(ERROR|WARN)\*\*\s*(.*\S)\s*$")
MOL_LINE_RE = re.compile(r"(?m)^\$MOL\b")
SML_LINE_RE = re.compile(r"(?m)^\$SML\s+(\S.*?)\s*$")
TAG_RE = re.compile(r"^(\$[A-Za-z0-9_+-]+)\s*(.*)$")


def norm_elem(value) -> str:
    text = str(value or "").strip()
    if not text:
        return "X"
    return text[0].upper() + text[1:].lower()


def mol_counts_line(natoms: int, nbonds: int, version: str) -> str:
    # V3000 stores the real counts on the CTAB line. The fourth SDF line only
    # has to carry the version tag at columns 35-39, which is where 3Dmol reads it.
    if version == "V3000":
        line = "  0  0  0     0  0            999 V3000"
    else:
        line = f"{natoms:3d}{nbonds:3d}  0  0  0  0  0  0  0  0999 {version}"
    if line[34:39] != version:
        raise RuntimeError(f"counts line is misaligned: {line!r}")
    return line


def mol_atom_line(x: float, y: float, z: float, elem: str) -> str:
    sym = f"{norm_elem(elem):<3}"[:3]
    line = f"{x:10.4f}{y:10.4f}{z:10.4f} {sym} 0  0  0  0  0  0  0  0  0  0  0  0"
    if line[31:34] != sym or len(f"{x:10.4f}") != 10:
        raise RuntimeError(f"atom line is misaligned: {line!r}")
    return line


def fits_v2000(x: float, y: float, z: float) -> bool:
    return all(len(f"{value:10.4f}") == 10 for value in (x, y, z))


def fragments(doc: dict) -> list:
    groups = doc.get("molecules")
    if (
        isinstance(groups, list)
        and groups
        and all(isinstance(item, dict) and isinstance(item.get("molecule"), list) for item in groups)
    ):
        return groups
    if isinstance(doc.get("molecule"), list):
        return [doc]
    return []


def collect_geometry(doc: dict):
    atoms = []
    bonds = []
    rings = []
    seen = set()
    for frag in fragments(doc):
        base = len(atoms)
        local = {}
        for atom in frag.get("molecule") or []:
            local[atom.get("AtomKey")] = base + len(atoms)
            atoms.append(atom)
        for rec in frag.get("bLink") or []:
            if not isinstance(rec, list) or len(rec) < 5:
                continue
            left = local.get(rec[0])
            right = local.get(rec[2])
            if left is None or right is None or left == right:
                continue
            pair = (min(left, right), max(left, right))
            if pair in seen:
                continue
            seen.add(pair)
            try:
                order = int(rec[4])
            except (TypeError, ValueError):
                order = 1
            if order <= 0:
                order = 4
            elif order > 4:
                order = 1
            bonds.append((left, right, order))
        for ring in frag.get("rings") or []:
            if isinstance(ring, dict):
                rings.append(ring)
    return atoms, bonds, rings


def atom_labels_and_specials(atoms: list) -> tuple[list, list]:
    """SML atom keys, and types that are not the plain element symbol.

    Labels are the JSON AtomKey (C1, O9, H23) so they match the eval file.
    A special type is included when Type differs from Element, for example
    N4 with type N6.
    """
    labels = []
    specials = []
    for atom in atoms:
        key = str(atom.get("AtomKey") or "").strip()
        elem = norm_elem(atom.get("Element"))
        typ = str(atom.get("Type") or "").strip()
        labels.append(key or elem)
        if typ and typ != elem:
            specials.append({"label": key or elem, "type": typ})
    return labels, specials


def find_source_mp4(json_path: Path) -> Path | None:
    direct = json_path.with_suffix(".mp4")
    if direct.is_file():
        return direct
    want = json_path.stem.casefold()
    for path in json_path.parent.glob("*.mp4"):
        if path.stem.casefold() == want:
            return path
    return None


def encode_movie(src: Path, dest: Path) -> bool:
    """H.264 at 960x768, CRF 28. Keeps the RDOM title readable and the file small."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".tmp.mp4")
    try:
        subprocess.run(
            [
                "ffmpeg", "-y", "-i", str(src),
                "-vf", "scale=960:768:flags=lanczos",
                "-c:v", "libx264", "-pix_fmt", "yuv420p",
                "-crf", "28", "-preset", "veryfast",
                "-an", "-movflags", "+faststart",
                str(tmp),
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
    except (subprocess.CalledProcessError, FileNotFoundError):
        tmp.unlink(missing_ok=True)
        return False
    tmp.replace(dest)
    return dest.is_file() and dest.stat().st_size > 1000


def movie_rel(out: Path, directory: str, stem: str, json_path: Path) -> str | None:
    dest = out / "molecules" / "videos" / directory / f"{stem}.mp4"
    rel = dest.relative_to(out).as_posix()
    src = find_source_mp4(json_path)
    if src is not None:
        if not (dest.is_file() and dest.stat().st_size > 1000 and dest.stat().st_mtime >= src.stat().st_mtime):
            if not encode_movie(src, dest):
                return rel if dest.is_file() and dest.stat().st_size > 1000 else None
        return rel
    if dest.is_file() and dest.stat().st_size > 1000:
        return rel
    return None


def write_sdf(path: Path, title: str, atoms: list, bonds: list) -> None:
    coords = []
    for atom in atoms:
        raw = atom.get("coord") or [0, 0, 0]
        coords.append(tuple(float(v) for v in raw[:3]))
    use_v2000 = (
        len(atoms) <= 999
        and len(bonds) <= 999
        and all(fits_v2000(*xyz) for xyz in coords)
    )
    lines = [title[:80] or "SML", "  SML           3D", "SML coordinates"]
    if use_v2000:
        lines.append(mol_counts_line(len(atoms), len(bonds), "V2000"))
        for (x, y, z), atom in zip(coords, atoms):
            lines.append(mol_atom_line(x, y, z, atom.get("Element")))
        for left, right, order in bonds:
            lines.append(f"{left + 1:3d}{right + 1:3d}{order:3d}  0  0  0  0")
    else:
        lines.append(mol_counts_line(len(atoms), len(bonds), "V3000"))
        lines.append("M  V30 BEGIN CTAB")
        lines.append(f"M  V30 COUNTS {len(atoms)} {len(bonds)} 0 0 0")
        lines.append("M  V30 BEGIN ATOM")
        for index, ((x, y, z), atom) in enumerate(zip(coords, atoms), start=1):
            elem = norm_elem(atom.get("Element"))
            lines.append(f"M  V30 {index} {elem} {x:.4f} {y:.4f} {z:.4f} 0")
        lines.append("M  V30 END ATOM")
        lines.append("M  V30 BEGIN BOND")
        for index, (left, right, order) in enumerate(bonds, start=1):
            lines.append(f"M  V30 {index} {order} {left + 1} {right + 1}")
        lines.append("M  V30 END BOND")
        lines.append("M  V30 END CTAB")
    lines.append("M  END")
    lines.append("$$$$")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def mol_title(text: str | None) -> str | None:
    if not text:
        return None
    line = text.splitlines()[0].strip()
    if not line or line.startswith("$"):
        return None
    title = line.split("#", 1)[0].strip()
    return title or None


def mol_smiles(text: str | None) -> str | None:
    if not text:
        return None
    match = SML_LINE_RE.search(text)
    if not match:
        return None
    smiles = match.group(1).strip()
    return smiles or None


def mol_tags(text: str | None) -> dict[str, list[str]]:
    """$TAG lines the way make_molecules.parse_mol reads them."""
    tags: dict[str, list[str]] = {}
    if not text:
        return tags
    for line in text.splitlines():
        raw = line.strip()
        if not raw.startswith("$"):
            continue
        match = TAG_RE.match(raw)
        if not match:
            continue
        tags.setdefault(match.group(1), []).append(match.group(2).strip())
    return tags


def mol_aliases(tags: dict[str, list[str]]) -> list[str]:
    """$AKA aliases. Several names on one line are separated by a comma and a space.

    A comma inside a name, as in 2,2'-dithiodiethanol, is not followed by a space.
    """
    names = []
    seen = set()
    for raw in tags.get("$AKA", []):
        for part in re.split(r",\s+", raw):
            name = part.strip()
            key = name.casefold()
            if name and key not in seen:
                seen.add(key)
                names.append(name)
    return names


def mol_prose(tags: dict[str, list[str]], key: str) -> str:
    parts = [part.strip() for part in tags.get(key, []) if part and part.strip()]
    return " ".join(parts)


def find_source_jpg(json_path: Path) -> Path | None:
    """{name}.jpg written next to the structure, the same stem as the mp4."""
    for ext in (".jpg", ".jpeg", ".JPG", ".JPEG"):
        direct = json_path.with_suffix(ext)
        if direct.is_file():
            return direct
    want = json_path.stem.casefold()
    for path in json_path.parent.iterdir():
        if path.suffix.lower() in {".jpg", ".jpeg"} and path.stem.casefold() == want:
            return path
    return None


def copy_jpg(out: Path, directory: str, stem: str, json_path: Path) -> str | None:
    dest = out / "molecules" / "images" / directory / f"{stem}.jpg"
    src = find_source_jpg(json_path)
    if src is None:
        dest.unlink(missing_ok=True)
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)
    return dest.relative_to(out).as_posix()


def parse_eval(text: str | None):
    """Return verdict, the eval summary line, and tagged problem lines.

    Problem lines are copied after the ``**ERROR**`` or ``**WARN**`` tag,
    with the atoms and values left as the eval file wrote them.
    """
    if not text:
        return None, "", []
    verdict_match = VERDICT_RE.search(text)
    verdict = verdict_match.group(1) if verdict_match else None
    summary_match = SUMMARY_RE.search(text)
    summary = summary_match.group(1).strip() if summary_match else ""
    if not summary and verdict_match:
        detail = re.search(r"(?m)^verdict:.*\(([^)]*)\)\s*$", text)
        if detail:
            summary = detail.group(1).strip()
    issues = []
    for line in text.splitlines():
        match = ISSUE_RE.match(line.strip())
        if not match:
            continue
        issues.append({"level": match.group(1), "text": match.group(2)})
    return verdict, summary[:300], issues


def hill_formula(elements: list[str]) -> str:
    counts = Counter(elements)
    ordered = []
    if counts.get("C"):
        ordered.append("C")
        if counts.get("H"):
            ordered.append("H")
    ordered.extend(sorted(sym for sym in counts if sym not in ordered))
    parts = []
    for sym in ordered:
        count = counts[sym]
        parts.append(sym if count == 1 else f"{sym}{count}")
    return "".join(parts)


def structure_properties(atoms: list, rings: list) -> dict:
    elements = [norm_elem(atom.get("Element")) for atom in atoms]
    table = Chem.GetPeriodicTable()
    weight = sum(table.GetAtomicWeight(elem) for elem in elements)
    sizes = []
    aromatic = 0
    for ring in rings:
        size = ring.get("ring_atoms")
        if not isinstance(size, int):
            members = ring.get("atoms") or []
            size = len(members)
        if size:
            sizes.append(int(size))
        if ring.get("is_aromatic"):
            aromatic += 1
    chiral = 0
    for atom in atoms:
        flag = atom.get("chiral")
        if flag not in (None, 0, "0", ""):
            chiral += 1
    return {
        "formula": hill_formula(elements),
        "molecular_weight": round(weight, 2),
        "heavy_atoms": sum(elem != "H" for elem in elements),
        "atom_count": len(elements),
        "ring_count": len(sizes),
        "ring_sizes": sizes,
        "aromatic_rings": aromatic,
        "chiral_centers": chiral,
        "properties": "structure",
    }


def rdkit_properties(smiles: str, heavy_expected: int):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    if mol.GetNumHeavyAtoms() != heavy_expected:
        return None
    with_h = Chem.AddHs(mol)
    ring_info = mol.GetRingInfo()
    sizes = sorted(len(ring) for ring in ring_info.AtomRings())
    aromatic = 0
    for ring in ring_info.AtomRings():
        if all(mol.GetAtomWithIdx(index).GetIsAromatic() for index in ring):
            aromatic += 1
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(Descriptors.MolWt(mol), 2),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "atom_count": with_h.GetNumAtoms(),
        "ring_count": len(sizes),
        "ring_sizes": sizes,
        "aromatic_rings": aromatic,
        "chiral_centers": len(centers),
        "properties": "rdkit",
    }


def casefold_map(paths) -> dict[str, Path]:
    found = {}
    for path in paths:
        found.setdefault(path.stem.casefold(), path)
    return found


def display_smiles(doc: dict, mol_text: str | None, frags: list) -> str:
    if len(frags) > 1:
        parts = [str(frag.get("smiles") or "").strip() for frag in frags]
        parts = [part for part in parts if part]
        if parts:
            return ".".join(parts)
    smiles = str(doc.get("smiles") or "").strip()
    if smiles:
        return smiles
    return mol_smiles(mol_text) or ""


def display_name(doc: dict, mol_text: str | None, stem: str) -> str:
    name = str(doc.get("mol_name") or "").strip()
    if name:
        return name
    title = mol_title(mol_text)
    # A one-token title is often a copied file id. Keep a descriptive title,
    # and otherwise use this file's own id.
    if title and (" " in title or title.casefold() == stem.casefold()):
        return title
    return str(doc.get("file_name") or stem)


def category_of(directory: str, mol_text: str | None, frags: list) -> str:
    if directory == "data":
        assembled = bool(mol_text and MOL_LINE_RE.search(mol_text))
        if assembled or len(frags) >= 2:
            return "Clusters"
        return "CHOPNS"
    return CATEGORY_FOR[directory]


def load_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def export_dir(root: Path, directory: str, structures: Path, out: Path):
    folder = root / directory
    exported = []
    skipped = []
    failures = []
    if not folder.is_dir():
        return exported, skipped, failures
    json_paths = sorted(
        path for path in folder.glob("*.json") if path.name != "basis.json"
    )
    mol_paths = sorted(folder.glob("*.mol"))
    eval_paths = sorted(folder.glob("*.eval"))
    mol_by_key = casefold_map(mol_paths)
    eval_by_key = casefold_map(eval_paths)
    built_keys = set()
    for path in json_paths:
        doc = load_json(path)
        if not isinstance(doc, dict):
            failures.append(f"{directory}/{path.name}: JSON did not parse")
            continue
        frags = fragments(doc)
        atoms, bonds, rings = collect_geometry(doc)
        if not atoms:
            failures.append(f"{directory}/{path.name}: no atoms")
            continue
        if any(not isinstance(atom.get("coord"), list) or len(atom.get("coord")) < 3 for atom in atoms):
            failures.append(f"{directory}/{path.name}: an atom has no coordinate")
            continue
        built_keys.add(path.stem.casefold())
        mol_path = mol_by_key.get(path.stem.casefold())
        mol_text = mol_path.read_text(encoding="utf-8", errors="replace") if mol_path else None
        eval_path = eval_by_key.get(path.stem.casefold())
        eval_text = eval_path.read_text(encoding="utf-8", errors="replace") if eval_path else None
        verdict, summary, issues = parse_eval(eval_text)
        smiles = display_smiles(doc, mol_text, frags)
        props = structure_properties(atoms, rings)
        if smiles:
            from_smiles = rdkit_properties(smiles, props["heavy_atoms"])
            if from_smiles:
                props = from_smiles
        stem = path.stem
        rel = Path("molecules") / "structures" / directory / f"{stem}.sdf"
        write_sdf(structures / directory / f"{stem}.sdf", display_name(doc, mol_text, stem), atoms, bonds)
        labels, specials = atom_labels_and_specials(atoms)
        tags = mol_tags(mol_text)
        record = {
            "id": f"{directory}/{stem}",
            "name": display_name(doc, mol_text, stem),
            "category": category_of(directory, mol_text, frags),
            "directory": directory,
            "smiles": smiles,
            "formula": props["formula"],
            "molecular_weight": props["molecular_weight"],
            "heavy_atoms": props["heavy_atoms"],
            "atom_count": props["atom_count"],
            "ring_count": props["ring_count"],
            "ring_sizes": props["ring_sizes"],
            "aromatic_rings": props["aromatic_rings"],
            "chiral_centers": props["chiral_centers"],
            "verdict": verdict,
            "eval_summary": summary,
            "eval_issues": issues,
            "file": rel.as_posix(),
            "structure_atoms": len(atoms),
            "fragment_count": len(frags),
            "properties": props["properties"],
            "atom_labels": labels,
            "special_types": specials,
            "video": movie_rel(out, directory, stem, path),
        }
        aliases = mol_aliases(tags)
        if aliases:
            record["aka"] = aliases
        phyp = mol_prose(tags, "$PHYP")
        if phyp:
            record["phyp"] = phyp
        chmp = mol_prose(tags, "$CHMP")
        if chmp:
            record["chmp"] = chmp
        jpg = copy_jpg(out, directory, stem, path)
        if jpg:
            record["jpg"] = jpg
        exported.append(record)
    for mol_path in mol_paths:
        if mol_path.stem.casefold() in built_keys:
            continue
        eval_path = eval_by_key.get(mol_path.stem.casefold())
        eval_text = eval_path.read_text(encoding="utf-8", errors="replace") if eval_path else ""
        verdict, _summary, _issues = parse_eval(eval_text)
        if verdict == "NOT RUN" or "no sml output" in eval_text.lower():
            reason = "SML did not write a structure (.json missing; eval NOT RUN)"
        elif eval_text:
            reason = "an evaluation file exists, but the built .json is not in the checkout"
        else:
            reason = "no built structure (.json) in the checkout"
        skipped.append({
            "id": f"{directory}/{mol_path.stem}",
            "name": mol_title(mol_path.read_text(encoding="utf-8", errors="replace")) or mol_path.stem,
            "directory": directory,
            "reason": reason,
        })
    return exported, skipped, failures


def write_version(out: Path) -> str:
    """Stamp under molecules/ so a publish can refresh browsers without editing the page."""
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    path = out / "molecules" / "version.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"version": stamp}, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {path} {stamp}")
    return stamp


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sml", type=Path, help="path to a local SML checkout")
    parser.add_argument("--out", type=Path, default=Path("."), help="site root to write (default: .)")
    args = parser.parse_args(argv)
    root = args.sml.expanduser().resolve()
    if not root.is_dir():
        print(f"not a directory: {root}", file=sys.stderr)
        return 1
    out = args.out.expanduser().resolve()
    structures = out / "molecules" / "structures"
    if structures.exists():
        shutil.rmtree(structures)
    structures.mkdir(parents=True, exist_ok=True)
    molecules = []
    skipped = []
    failures = []
    for directory in DIRS:
        exported, missing, bad = export_dir(root, directory, structures, out)
        molecules.extend(exported)
        skipped.extend(missing)
        failures.extend(bad)
    order = {name: index for index, name in enumerate(CATEGORY_ORDER)}
    molecules.sort(key=lambda item: (order.get(item["category"], 99), item["name"].casefold(), item["id"]))
    index = {
        "categories": ["All", *CATEGORY_ORDER],
        "molecules": molecules,
    }
    index_path = out / "molecules" / "index.json"
    index_path.write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")
    write_version(out)
    counts = Counter(item["category"] for item in molecules)
    print(f"wrote {len(molecules)} molecules to {index_path}")
    for name in CATEGORY_ORDER:
        print(f"  {name:12} {counts.get(name, 0)}")
    clusters = [item for item in molecules if item["category"] == "Clusters"]
    print(f"clusters ({len(clusters)}):")
    for item in clusters:
        print(f"  {item['id']}  {item['name']}")
    print(f"skipped ({len(skipped)}):")
    for item in skipped:
        print(f"  {item['id']}  {item['reason']}")
    if failures:
        print(f"unreadable ({len(failures)}):")
        for line in failures:
            print(f"  {line}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
