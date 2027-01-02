#!/usr/bin/env python3
"""Export built SML structures into this static site.

Reads a local SML checkout and writes only coordinates plus derived
metadata. It does not copy SML source, manuals, or notes.

    python tools/export_from_sml.py /path/to/sml
    python tools/export_from_sml.py /path/to/sml --out .

A molecule is included when SML wrote a structure JSON (a ``molecule``
atom list, or a ``molecules`` list for a hydrogen-bond assembly).
Inputs with no JSON are skipped. Sugar and ATP are included. Hydrogen-bond
assemblies that live in ``cluster/`` (a ``$MOL`` input, or a multi-fragment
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
import sqlite3
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

DIRS = ("mol", "cluster", "med", "sugar", "lipid", "atp", "protein", "dna", "rna")
CATEGORY_FOR = {
    "med": "Medicines",
    "sugar": "Sugars",
    "lipid": "Lipids",
    "atp": "ATP",
    "protein": "Proteins",
    "dna": "DNA",
    "rna": "RNA",
}
CATEGORY_ORDER = [
    "CHOPNS",
    "Medicines",
    "Clusters",
    "Sugars",
    "Lipids",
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
SUGAR_LIBRARY_RE = re.compile(r"(?m)^\$BIOP\s+sugar library\b")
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


_BASIS_TYPES: dict = {}
_BOND_WORDS = {"1": "single", "2": "double", "3": "triple", "0": "aromatic"}


def load_basis_types(root: Path) -> None:
    """Read the SML basis set (basis.json) so special types can be described."""
    global _BASIS_TYPES
    path = root / "basis.json"
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
        _BASIS_TYPES = doc.get("basis") or {}
    except (OSError, ValueError):
        _BASIS_TYPES = {}


def basis_type_description(typ: str) -> str:
    """Short description of an SML atom type from its basis pattern.

    The pattern lists the bond orders on the atom (1 single, 2 double,
    3 triple, 0 aromatic) and, after the dash, its lone pairs, e.g.
    P2:2111-0 -> "tetrahedral P, 1 double + 3 single bonds".
    """
    entry = _BASIS_TYPES.get(typ)
    if not isinstance(entry, dict):
        return ""
    blis = str(entry.get("blis") or "")
    bonds, _, lp = blis.partition("-")
    elem = str(entry.get("Element") or typ)
    nb = len(bonds)
    try:
        nlp = int(lp)
    except ValueError:
        nlp = int(entry.get("nLP") or 0)
    shape = ""
    if nb == 6:
        shape = "octahedral"
    elif nb == 5:
        shape = "trigonal-bipyramidal"
    elif nb == 4:
        shape = "tetrahedral"
    elif nb == 3:
        shape = "pyramidal" if nlp else "planar"
    elif nb == 2:
        shape = "bent" if nlp else "linear"
    parts = []
    for code in "0231":
        n = bonds.count(code)
        if n:
            parts.append(f"{n} {_BOND_WORDS[code]}")
    text = f"{shape} {elem}".strip()
    if parts:
        text += ", " + " + ".join(parts) + (" bond" if sum(bonds.count(c) for c in "0231") == 1 else " bonds")
    return text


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
            item = {"label": key or elem, "type": typ}
            desc = basis_type_description(typ)
            if desc:
                item["desc"] = desc
            specials.append(item)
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
        # Pictures (*.jpg) are not stored in the SML repository, so a checkout
        # without them keeps the picture already published for this id.
        if dest.is_file():
            return dest.relative_to(out).as_posix()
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


def load_db_tags(root: Path) -> dict:
    """Read non-exclusive attribute tags (Med, Sugar, Lipid, Ion) from mol/molecules.db."""
    db_path = root / "mol" / "molecules.db"
    out = {}
    if not db_path.is_file():
        return out
    try:
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        try:
            cols = {r[1] for r in con.execute("PRAGMA table_info(molecules)").fetchall()}
            if "tags" in cols:
                for folder, stem, tags in con.execute("SELECT folder, stem, tags FROM molecules"):
                    if tags:
                        out[(folder, stem.casefold())] = [t.strip() for t in tags.split(",") if t.strip()]
        finally:
            con.close()
    except sqlite3.Error:
        pass
    return out


def load_db_parents(root: Path) -> dict:
    """Read parent_stem of ionic forms from mol/molecules.db: (folder, stem) -> parent stem."""
    db_path = root / "mol" / "molecules.db"
    out = {}
    if not db_path.is_file():
        return out
    try:
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        try:
            cols = {r[1] for r in con.execute("PRAGMA table_info(molecules)").fetchall()}
            if "parent_stem" in cols:
                for folder, stem, parent in con.execute("SELECT folder, stem, parent_stem FROM molecules"):
                    if parent:
                        out[(folder, stem.casefold())] = parent
        finally:
            con.close()
    except sqlite3.Error:
        pass
    return out


def link_ions(molecules: list, parents: dict) -> None:
    """Add parent / ionic-form links between neutral molecules and their ions."""
    by_key = {(m["directory"], m["id"].split("/", 1)[1].casefold()): m for m in molecules}
    for m in molecules:
        stem = m["id"].split("/", 1)[1]
        parent = parents.get((m["directory"], stem.casefold()))
        if not parent:
            continue
        pm = by_key.get((m["directory"], parent.casefold()))
        if pm is None or pm is m:
            continue
        m["parent"] = {"id": pm["id"], "name": pm["name"]}
        pm.setdefault("ions", []).append({"id": m["id"], "name": m["name"]})
    for m in molecules:
        if "ions" in m:
            m["ions"].sort(key=lambda x: x["id"].casefold())


def category_of(directory: str, mol_text: str | None, frags: list) -> str:
    if directory == "cluster":
        return "Clusters"
    if directory in ("mol", "data"):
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


def export_dir(root: Path, directory: str, structures: Path, out: Path, db_tags: dict | None = None):
    folder = root / directory
    exported = []
    skipped = []
    failures = []
    if not folder.is_dir():
        return exported, skipped, failures
    # Local unit copies listed in units.txt come from mol/ (tools/sync_units.py);
    # they are exported from mol/, not again from the derived folder.
    copies = set()
    units = folder / "units.txt"
    if units.is_file():
        for line in units.read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                # "stem" or "src_stem dest_stem": both names are unit copies.
                for word in line.split():
                    copies.add(word.casefold())
    # OPT=1 peptide outputs are name_1.json (plain names are OPT=0). They are
    # not published as separate molecules.
    mol_stems = {p.stem.casefold() for p in folder.glob("*.mol")}

    def is_opt1_output(stem: str) -> bool:
        key = stem.casefold()
        return key.endswith("_1") and key not in mol_stems and key[:-2] in mol_stems

    json_paths = sorted(
        path for path in folder.glob("*.json")
        if path.name != "basis.json" and path.stem.casefold() not in copies
        and not is_opt1_output(path.stem)
    )
    mol_paths = sorted(folder.glob("*.mol"))
    eval_paths = sorted(folder.glob("*.eval"))
    # Biochain evaluations are stored apart from the structures. The published
    # biochain verdicts are the OPT=0 results in fig/eval/biochains/opt0/.
    if directory in ("protein", "dna", "rna"):
        bio = root / "fig" / "eval" / "biochains" / "opt0" / directory
        if bio.is_dir():
            have = {p.stem.casefold() for p in eval_paths}
            eval_paths = eval_paths + [p for p in sorted(bio.glob("*.eval")) if p.stem.casefold() not in have]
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
            "tags": (db_tags or {}).get((directory, path.stem.casefold()), []),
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
        if mol_path.stem.casefold() in copies:
            continue  # unit copy from mol/; exported from mol/ instead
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


# Layout before the 2026-12-30 restructure of the SML repository:
# data/ held the basic molecules and the hydrogen-bond clusters, ATP/ held ATP.
LEGACY_DIRS = {"data": ("mol", "cluster"), "ATP": ("atp", "mol")}
# Old directories a moved molecule may take its picture/movie from. med/ did not
# move, so its files are never taken. sugar/ lost its basic molecules to mol/ on
# 2026-12-31; a sugar/ picture is taken only when sugar/ no longer exports that
# stem (the sac-* chains stay in sugar/).
MEDIA_SOURCES = {
    "mol": ("data", "protein", "dna", "rna", "atp", "ATP", "sugar", "med"),
    "cluster": ("data",),
    "atp": ("ATP",),
}
MEDIA_KINDS = (("images", ".jpg", "jpg"), ("videos", ".mp4", "video"))


def _media_files(folder: Path) -> dict:
    """casefolded file name -> path, for the files directly inside folder."""
    found = {}
    if folder.is_dir():
        for path in sorted(folder.iterdir()):
            if path.is_file():
                found.setdefault(path.name.casefold(), path)
    return found


def relocate_media(out: Path, molecules: list, root: Path | None = None) -> None:
    """Move pictures and movies that were published under an old directory.

    A molecule whose id changed (data/water -> mol/water, data/nma2 ->
    cluster/NMA2, protein/aa-gly -> mol/aa-gly, ...) keeps its picture and
    movie: the file published under the old directory and stem is moved to
    molecules/<kind>/<directory>/<stem> with the new exact spelling.
    """
    moved = 0
    for kind, ext, field in MEDIA_KINDS:
        base = out / "molecules" / kind
        if not base.is_dir():
            continue
        by_dir = {d.name: _media_files(d) for d in sorted(base.iterdir()) if d.is_dir()}
        # (directory, stem casefold) of every exported molecule: a file that
        # belongs to a molecule still exported from that directory stays there.
        owners = {
            (r["directory"], r["id"].split("/", 1)[1].casefold()) for r in molecules
        }
        # mol/<src> was copied into a derived folder as <dest> (units.txt
        # "src dest"), e.g. mol/ribofuranose -> rna/ribose: the old derived
        # picture/movie is named after dest.
        alias = {}
        if root is not None:
            for (directory, dest), source in _unit_sources(root).items():
                if dest != source.casefold():
                    alias.setdefault(source.casefold(), []).append((directory, dest))
        for record in molecules:
            directory = record["directory"]
            stem = record["id"].split("/", 1)[1]
            dest = base / directory / f"{stem}{ext}"
            if dest.is_file():
                record[field] = dest.relative_to(out).as_posix()
                continue
            want = f"{stem}{ext}".casefold()
            names = [(directory, stem.casefold())]
            if directory == "mol":
                names += alias.get(stem.casefold(), [])
            source = None
            # Same directory, different capitalization (nma2 -> NMA2).
            candidate = by_dir.get(directory, {}).get(want)
            if candidate is not None and candidate.name != dest.name:
                source = candidate
            if source is None:
                for old in MEDIA_SOURCES.get(directory, ()):
                    for owner_dir, name in names:
                        if name != stem.casefold() and owner_dir != old:
                            continue
                        if (old, name) in owners:
                            continue
                        candidate = by_dir.get(old, {}).get(f"{name}{ext}".casefold())
                        if candidate is not None:
                            source = candidate
                            break
                    if source is not None:
                        break
            if source is None:
                if not dest.is_file():
                    record.pop(field, None)
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            source.rename(dest)
            by_dir[source.parent.name].pop(source.name.casefold(), None)
            by_dir.setdefault(directory, {})[dest.name.casefold()] = dest
            record[field] = dest.relative_to(out).as_posix()
            moved += 1
    print(f"moved {moved} picture/movie files to their new directories")


def _unit_sources(root: Path) -> dict:
    """(derived dir, local stem casefold) -> mol/ stem, from each units.txt."""
    sources = {}
    for directory in DIRS:
        units = root / directory / "units.txt"
        if directory == "mol" or not units.is_file():
            continue
        for line in units.read_text(encoding="utf-8").splitlines():
            words = line.split("#", 1)[0].split()
            if words:
                sources[(directory, words[-1].casefold())] = words[0]
    return sources


def _exact_stem(folder: Path, stem: str) -> str | None:
    """Stem of folder/<stem>.json with the spelling on disk, or None."""
    if (folder / f"{stem}.json").is_file():
        # Trust the directory listing, which keeps the on-disk spelling.
        for path in folder.iterdir():
            if path.suffix == ".json" and path.stem.casefold() == stem.casefold():
                return path.stem
    return None


def write_redirects(root: Path, out: Path, molecules: list, previous_ids: list) -> None:
    """Map ids published under the old layout to the ids used now.

    The page is addressed by "#<id>" (for example #data/water). Old ids are
    the ids of the previous molecules/index.json plus the ids that earlier
    redirects already pointed from. molecules/redirects.json keeps every old
    id -> new id pair, so links made before the restructure still open the
    right molecule.
    """
    path = out / "molecules" / "redirects.json"
    old_map = {}
    if path.is_file():
        try:
            old_map = dict(json.loads(path.read_text(encoding="utf-8")).get("redirects") or {})
        except (OSError, json.JSONDecodeError, AttributeError):
            old_map = {}
    new_ids = {record["id"] for record in molecules}
    by_stem = {}
    by_norm = {}
    for record in molecules:
        st = record["id"].split("/", 1)[1].casefold()
        by_stem.setdefault(st, []).append(record["id"])
        by_norm.setdefault(st.replace("_", "-"), []).append(record["id"])
    units = _unit_sources(root)
    mol_dir = root / "mol"

    def target_for(old_id: str) -> str | None:
        if "/" not in old_id:
            return None
        directory, stem = old_id.split("/", 1)
        directory = {"ATP": "atp"}.get(directory, directory)
        if directory in ("protein", "dna", "rna", "atp", "cluster", "sugar", "lipid", "med"):
            source = units.get((directory, stem.casefold()))
            if source is not None:
                exact = _exact_stem(mol_dir, source) or source
                if f"mol/{exact}" in new_ids:
                    return f"mol/{exact}"
        candidates = by_stem.get(stem.casefold(), []) or by_norm.get(stem.casefold().replace("_", "-"), [])
        if old_id in candidates:
            return None
        legacy = {"data": ("mol", "cluster"), "atp": ("atp", "mol")}.get(directory)
        if legacy:
            for new_dir in legacy:
                hit = [c for c in candidates if c.split("/", 1)[0] == new_dir]
                if len(hit) == 1:
                    return hit[0]
        same = [c for c in candidates if c.split("/", 1)[0] == directory]
        if len(same) == 1:
            return same[0]
        mol_hit = [c for c in candidates if c.startswith("mol/")]
        if len(mol_hit) == 1:
            return mol_hit[0]
        if len(candidates) == 1:
            return candidates[0]
        return None

    redirects = {}
    for old_id in list(previous_ids) + list(old_map):
        if old_id in new_ids:
            continue
        target = target_for(old_id)
        if target is None and old_id in old_map:
            # Follow an earlier redirect whose target has itself moved.
            target = old_map[old_id] if old_map[old_id] in new_ids else target_for(old_map[old_id])
        if target is not None and target != old_id:
            redirects[old_id] = target
    path.write_text(
        json.dumps({"redirects": dict(sorted(redirects.items()))}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {path} ({len(redirects)} old ids)")


def prune_unlisted_media(out: Path, molecules: list) -> None:
    """Drop pictures and movies that no exported molecule uses any more."""
    removed = 0
    for kind, _ext, field in MEDIA_KINDS:
        base = out / "molecules" / kind
        if not base.is_dir():
            continue
        used = {record[field] for record in molecules if record.get(field)}
        for folder in sorted(base.iterdir()):
            if not folder.is_dir():
                continue
            for path in sorted(folder.iterdir()):
                if path.is_file() and path.relative_to(out).as_posix() not in used:
                    path.unlink()
                    removed += 1
            if not any(folder.iterdir()):
                folder.rmdir()
    if removed:
        print(f"removed {removed} picture/movie files no longer listed")


def export_site_reactions(root: Path, out: Path, site_ids: set) -> None:
    """Write molecules/reactions.json and molecules/reactions/<id>.json from react/**/*.rea.

    Uses tools/export_reactions.py next to this file, which reuses the SML
    checkout's tools/rxn_energy.py parser. A failure here is reported but does
    not undo the molecule export.
    """
    helper = Path(__file__).resolve().parent / "export_reactions.py"
    if not helper.is_file():
        print("reactions: tools/export_reactions.py is missing; reactions not exported")
        return
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location("export_reactions", helper)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.export_reactions(root, out, set(site_ids))
    except Exception as exc:
        print(f"reactions: export failed: {exc}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sml", type=Path, help="path to a local SML checkout")
    parser.add_argument("--out", type=Path, default=Path("."), help="site root to write (default: .)")
    args = parser.parse_args(argv)
    root = args.sml.expanduser().resolve()
    load_basis_types(root)
    if not root.is_dir():
        print(f"not a directory: {root}", file=sys.stderr)
        return 1
    out = args.out.expanduser().resolve()
    structures = out / "molecules" / "structures"
    previous_ids = []
    old_index = out / "molecules" / "index.json"
    if old_index.is_file():
        try:
            previous_ids = [
                str(item.get("id"))
                for item in json.loads(old_index.read_text(encoding="utf-8")).get("molecules") or []
                if item.get("id")
            ]
        except (OSError, json.JSONDecodeError, AttributeError):
            previous_ids = []
    if structures.exists():
        shutil.rmtree(structures)
    structures.mkdir(parents=True, exist_ok=True)
    molecules = []
    skipped = []
    failures = []
    db_tags = load_db_tags(root)
    db_parents = load_db_parents(root)
    for directory in DIRS:
        exported, missing, bad = export_dir(root, directory, structures, out, db_tags)
        molecules.extend(exported)
        skipped.extend(missing)
        failures.extend(bad)
    link_ions(molecules, db_parents)
    order = {name: index for index, name in enumerate(CATEGORY_ORDER)}
    molecules.sort(key=lambda item: (order.get(item["category"], 99), item["name"].casefold(), item["id"]))
    index = {
        "categories": ["All", *CATEGORY_ORDER],
        "molecules": molecules,
    }
    relocate_media(out, molecules, root)
    prune_unlisted_media(out, molecules)
    write_redirects(root, out, molecules, previous_ids)
    index_path = out / "molecules" / "index.json"
    index_path.write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")
    export_site_reactions(root, out, {item["id"] for item in molecules})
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
