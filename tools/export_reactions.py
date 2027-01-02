#!/usr/bin/env python3
"""Export SML reaction files (react/**/*.rea) as site data.

Called by export_from_sml.py after the molecule index is written.  It reuses
the parser and evaluator of the SML checkout (tools/rxn_energy.py, which uses
tools/moldb.py to resolve species names) and writes only generated data:

    molecules/reactions.json          index of all reactions and the
                                      molecule -> reactions map
    molecules/reactions/<id>.json     one file per reaction, <id> being the
                                      path under react/ without ".rea"

Only .rea files are read; react/README.md and notes are never copied.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sys
from pathlib import Path

ROLE_ORDER = {"reactant": 0, "product": 1, "catalyst": 2, "solvent": 3, "reagent": 4}


def _load_rxn(root: Path):
    tools = str(root / "tools")
    if tools not in sys.path:
        sys.path.insert(0, tools)
    for name in ("rxn_energy", "moldb"):
        mod = sys.modules.get(name)
        if mod is not None and not str(getattr(mod, "__file__", "")).startswith(tools):
            del sys.modules[name]
    import rxn_energy  # noqa: E402  (from the SML checkout)
    import moldb  # noqa: E402
    return rxn_energy, moldb


def _round(value, digits=3):
    if value is None:
        return None
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if v == 0:
        v = 0.0
    return round(v, digits)


def _note(value: str | None) -> str | None:
    """Text inside the trailing [..] of a field value, if any."""
    if not value:
        return None
    m = re.search(r"\[(.*)\]\s*$", value.strip())
    return m.group(1).strip() if m else None


def _leading(rx, value: str | None):
    if value is None:
        return None
    try:
        return rx._leading_energy(value)
    except Exception:
        return None


def _coeff_text(c: float) -> str:
    if abs(c - round(c)) < 1e-9:
        return str(int(round(c)))
    return f"{c:g}"


def _reaction_id(root: Path, path: str) -> str:
    rel = os.path.relpath(os.path.realpath(path), os.path.realpath(root / "react"))
    rel = rel.replace(os.sep, "/")
    return rel[:-4] if rel.lower().endswith(".rea") else rel


class Resolver:
    def __init__(self, rx, moldb, db_path: str, site_ids: set[str]):
        self.rx = rx
        self.moldb = moldb
        self.db_path = db_path
        self.site_ids = site_ids
        self.unresolved: dict[str, set] = {}

    def site_id(self, path: str | None) -> str | None:
        return path if path and path in self.site_ids else None

    def species(self, row: dict, rid: str) -> dict:
        role = row["role"]
        text = row.get("text") or ""
        electron = bool(row.get("electron")) or self.rx.is_electron_text(
            self.moldb.split_coefficient(text)[0])
        name, coeff = self.moldb.split_coefficient(text)
        if role in ("catalyst", "solvent", "reagent"):
            coeff = row.get("coefficient", 1.0) or 1.0
        item = {
            "role": role,
            "text": name,
            "coefficient": _round(coeff, 6),
        }
        if electron:
            item["text"] = "e-"
            item["electron"] = True
            item["id"] = None
            return item
        path = row.get("path") if row.get("status") == "ok" else None
        if path is None and role in ("catalyst", "solvent", "reagent"):
            # Catalysts kept as text are allowed; link only when the name resolves.
            for alt in re.split(r"\s+or\s+", name, flags=re.I):
                hit = self.moldb.resolve(alt.strip(), db_path=self.db_path)
                if hit:
                    path = f"{hit['folder']}/{hit['stem']}"
                    break
        sid = self.site_id(path)
        item["id"] = sid
        if path:
            item["source"] = path
        if row.get("name"):
            item["name"] = row["name"]
        if sid is None and role in ("reactant", "product"):
            self.unresolved.setdefault(name, set()).add(rid)
            if path and path.startswith("atom/"):
                item["atom"] = True
        return item


def _leaf_record(rx, node: dict, root: Path, resolver: Resolver) -> dict:
    res = node["res"]
    rid = _reaction_id(root, node["path"])
    fields = res.get("fields") or {}
    fl = {k.lower(): v for k, v in fields.items()}
    ef = res.get("energy_form") or {}
    efr = res.get("energy_form_result") or {}
    rows = sorted(res.get("rows") or [], key=lambda r: (ROLE_ORDER.get(r["role"], 9),
                  int(re.sub(r"\D", "", r.get("key", "")) or 0)))
    species = [resolver.species(r, rid) for r in rows
               if r["role"] in ROLE_ORDER]
    electrons = ef.get("electrons", 0.0) or 0.0
    # Electrons written only as the Electrons field are added to the equation.
    if electrons and not any(s.get("electron") for s in species):
        species.append({"role": "product" if electrons < 0 else "reactant", "text": "e-",
                        "coefficient": abs(electrons), "electron": True, "id": None})
    sml = res["EnergyCalc"]["kJ_mol"] if res.get("complete") and res.get("EnergyCalc") else None
    rec = {
        "id": rid,
        "kind": "reaction",
        "title": node["name"],
        "description": _title_line(node["text"]),
        "species": species,
        "equation": _equation_text(species),
        "energy_form": ef.get("form", "heat"),
        "energy_chg": _round(_leading(rx, fl.get("energychg"))),
        "energy_calc": _round(sml),
        "energy_nonheat": _round(efr.get("nonheat")) if ef.get("form", "heat") != "heat"
        or fl.get("energynonheat") else None,
        "electrons": _round(electrons, 6),
        "balanced": res.get("balanced"),
    }
    for key, out in (("energychg", "energy_chg_note"), ("energycalc", "energy_calc_note"),
                     ("energyg", "energy_g_note"), ("energynonheat", "energy_nonheat_note")):
        n = _note(fl.get(key))
        if n:
            rec[out] = n
    if "energyg" in fl:
        rec["energy_g"] = _round(_leading(rx, fl.get("energyg")))
    if fl.get("energychg") and rec["energy_chg"] is None:
        rec["energy_chg_unavailable"] = True
    if sml is None:
        rec["energy_calc_unavailable"] = True
        if res.get("problems"):
            rec["problems"] = list(res["problems"])
    form = rec["energy_form"]
    params = {}
    if form == "light":
        for k in ("wavelength_nm", "photons", "quantum_yield", "photon_kj"):
            if efr.get(k) is not None:
                params[k] = _round(efr[k], 4)
        if "thresholdenergy" in fl:
            params["threshold_kj"] = _round(_leading(rx, fl.get("thresholdenergy")))
    if form == "electric":
        if efr.get("potential_V") is not None:
            params["potential_V"] = _round(efr["potential_V"], 4)
            params["potential_kind"] = "electrode" if "electrodepotential" in fl else "cell"
        if efr.get("n") is not None:
            params["n"] = _round(efr["n"], 6)
    if "inputenergy" in fl:
        params["input_energy"] = fl["inputenergy"]
    if params:
        rec["form_parameters"] = params
    if rec["energy_nonheat"] is not None and efr.get("nonheat_origin"):
        rec["energy_nonheat_origin"] = efr["nonheat_origin"]
    for tag in ("phase", "location"):
        if tag in node.get("tags", {}):
            rec[tag] = node["tags"][tag]
    return rec


def _title_line(text: str) -> str | None:
    for raw in text.splitlines():
        s = raw.strip()
        if s.startswith("#"):
            t = s.lstrip("#").strip()
            return t or None
    return None


def _equation_text(species: list[dict]) -> str:
    def side(role):
        parts = []
        for s in species:
            if s["role"] != role:
                continue
            c = s["coefficient"] or 1
            parts.append(s["text"] if abs(c - 1) < 1e-9 else f"{_coeff_text(c)} {s['text']}")
        return " + ".join(parts)
    return f"{side('reactant') or '(nothing)'} -> {side('product') or '(nothing)'}"


def _net_species(rx, node: dict, resolver: Resolver, rid: str) -> list[dict]:
    out = []
    net = node["net"]
    for key in sorted(net, key=lambda k: net[k]["label"].casefold()):
        e = net[key]
        c = e["coeff"]
        item = {"role": "product" if c > 0 else "reactant", "text": e["label"],
                "coefficient": _round(abs(c), 6)}
        if key.startswith("unresolved:"):
            item["id"] = None
            resolver.unresolved.setdefault(e["label"], set()).add(rid)
        else:
            item["id"] = resolver.site_id(key)
            item["source"] = key
            if item["id"] is None:
                resolver.unresolved.setdefault(e["label"], set()).add(rid)
                if key.startswith("atom/"):
                    item["atom"] = True
        out.append(item)
    el = node.get("electrons") or 0.0
    if el:
        out.append({"role": "product" if el < 0 else "reactant", "text": "e-",
                    "coefficient": _round(abs(el), 6), "electron": True, "id": None})
    out.sort(key=lambda s: 0 if s["role"] == "reactant" else 1)
    return out


def _subtotals(rx, node: dict) -> dict:
    leaves: list = []
    rx._collect_leaves(node, 1.0, {}, leaves, "")
    result = {}
    for tag in ("phase", "location"):
        groups: dict = {}
        for lf in leaves:
            g = lf["tags"].get(tag)
            if g:
                groups.setdefault(g, []).append(lf)
        if not groups:
            continue
        rows = []
        for g, items in groups.items():
            lit_vals = [lf for lf in items if lf["node"]["lit"] is not None]
            sml_vals = [lf for lf in items if lf["node"]["sml"] is not None]
            rows.append({
                "group": g,
                "steps": len(items),
                "energy_chg": _round(sum(lf["mult"] * lf["node"]["lit"] for lf in lit_vals)) if lit_vals else None,
                "energy_chg_partial": bool(lit_vals) and len(lit_vals) < len(items),
                "energy_calc": _round(sum(lf["mult"] * lf["node"]["sml"] for lf in sml_vals)) if sml_vals else None,
                "energy_calc_partial": bool(sml_vals) and len(sml_vals) < len(items),
                "energy_nonheat": _round(sum(lf["mult"] * (lf["node"]["nonheat"] or 0.0) for lf in items)),
                "electrons": _round(sum(lf["mult"] * lf["node"]["electrons"] for lf in items), 6),
            })
        result[tag] = rows
    return result


def _composite_record(rx, node: dict, root: Path, resolver: Resolver) -> dict:
    rid = _reaction_id(root, node["path"])
    steps = []
    for st in node["steps"]:
        p = st["pointer"]
        ch = st["node"]
        tags = dict(ch["tags"])
        tags.update(p["tags"])
        step = {
            "index": p["index"],
            "id": _reaction_id(root, ch["path"]),
            "title": ch["name"],
            "kind": "composite" if ch["kind"] == "composite" else "reaction",
            "multiplier": _round(p["multiplier"], 6),
            "energy_form": "composite" if ch["kind"] == "composite" else ch.get("form", "heat"),
            "energy_chg": _round(ch["lit"]),
            "energy_calc": _round(ch["sml"] if ch["sml"] is not None else ch.get("sml_partial")),
            "energy_nonheat": _round(ch["nonheat"]),
            "electrons": _round(ch["electrons"], 6),
        }
        if ch["sml"] is None:
            step["energy_calc_partial"] = True
        for tag in ("phase", "location"):
            if tags.get(tag):
                step[tag] = tags[tag]
        steps.append(step)
    net = _net_species(rx, node, resolver, rid)
    rec = {
        "id": rid,
        "kind": "composite",
        "title": node["name"],
        "description": _title_line(node["text"]),
        "steps": steps,
        "net_species": net,
        "equation": _equation_text(net),
        "energy_chg": _round(node["lit"]),
        "energy_calc": _round(node["sml"] if node["sml"] is not None else node["sml_partial"]),
        "energy_nonheat": _round(node["nonheat"]),
        "nonheat_by_form": {k: _round(v) for k, v in sorted(node["nonheat_by_form"].items())},
        "electrons": _round(node["electrons"], 6),
        "balanced": node["balanced"],
    }
    if node["lit"] is None:
        rec["energy_chg_unavailable"] = True
        if node["n_lit"]:
            rec["energy_chg_partial"] = _round(node["lit_partial"])
    if node["sml"] is None:
        rec["energy_calc_partial"] = True
    for tag in ("phase", "location"):
        if tag in node.get("tags", {}):
            rec[tag] = node["tags"][tag]
    subs = _subtotals(rx, node)
    if subs:
        rec["subtotals"] = subs
    return rec


def _leaf_molecules(rec: dict) -> set[str]:
    return {s["id"] for s in rec.get("species", []) if s.get("id")}


def _descendants(rid: str, records: dict, seen: set | None = None) -> set[str]:
    seen = seen if seen is not None else set()
    for st in records[rid].get("steps", []):
        if st["id"] not in seen:
            seen.add(st["id"])
            _descendants(st["id"], records, seen)
    return seen


def export_reactions(root: Path, out: Path, site_ids: set[str]) -> dict:
    root = Path(root)
    out = Path(out)
    react_dir = root / "react"
    index_path = out / "molecules" / "reactions.json"
    detail_dir = out / "molecules" / "reactions"
    if not react_dir.is_dir() or not (root / "tools" / "rxn_energy.py").is_file():
        print("reactions: no react/ folder or tools/rxn_energy.py in the SML checkout; skipped")
        return {}
    rx, moldb = _load_rxn(root)
    db_path = str(root / "mol" / "molecules.db")
    resolver = Resolver(rx, moldb, db_path, site_ids)
    files = sorted(p for p in react_dir.rglob("*.rea") if p.is_file())
    records: dict[str, dict] = {}
    nodes: dict[str, dict] = {}
    failures = []
    for path in files:
        try:
            node = rx.load_node(str(path), db_path, [])
        except Exception as exc:  # keep the rest of the site export going
            failures.append(f"{path.relative_to(root)}: {exc}")
            continue
        rid = _reaction_id(root, str(path))
        nodes[rid] = node
        if node["kind"] == "composite":
            records[rid] = _composite_record(rx, node, root, resolver)
        else:
            records[rid] = _leaf_record(rx, node, root, resolver)

    # Parents (composites that use this reaction as a step).
    for rid, rec in records.items():
        rec["used_in"] = []
    for rid, rec in records.items():
        for st in rec.get("steps", []):
            if st["id"] in records:
                records[st["id"]]["used_in"].append({"id": rid, "title": rec["title"]})

    # Molecule -> reactions.  Direct: the molecule is a species of the reaction.
    # Via steps: a composite whose steps (at any depth) use the molecule.
    by_mol: dict[str, list] = {}
    listed: dict[str, set] = {}
    for rid, rec in records.items():
        if rec["kind"] != "reaction":
            continue
        for mid in _leaf_molecules(rec):
            listed.setdefault(mid, set()).add(rid)
            by_mol.setdefault(mid, []).append({"id": rid, "title": rec["title"],
                                               "kind": "reaction", "via": "direct"})
    for rid, rec in records.items():
        if rec["kind"] != "composite":
            continue
        mols = set(s["id"] for s in rec["net_species"] if s.get("id"))
        for d in _descendants(rid, records):
            if records[d]["kind"] == "reaction":
                mols |= _leaf_molecules(records[d])
        for mid in mols:
            if rid in listed.get(mid, set()):
                continue
            listed.setdefault(mid, set()).add(rid)
            by_mol.setdefault(mid, []).append({"id": rid, "title": rec["title"],
                                               "kind": "composite", "via": "steps"})
    for mid in by_mol:
        by_mol[mid].sort(key=lambda e: (e["via"] != "direct", e["title"].casefold(), e["id"]))

    if detail_dir.exists():
        shutil.rmtree(detail_dir)
    detail_dir.mkdir(parents=True, exist_ok=True)
    for rid, rec in records.items():
        if not rec["used_in"]:
            del rec["used_in"]
        target = detail_dir / f"{rid}.json"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(rec, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")

    listing = []
    for rid in sorted(records, key=lambda r: (records[r]["title"].casefold(), r)):
        rec = records[rid]
        listing.append({
            "id": rid,
            "title": rec["title"],
            "kind": rec["kind"],
            "equation": rec["equation"],
            "energy_form": rec.get("energy_form", "composite"),
            "group": rid.rsplit("/", 1)[0] if "/" in rid else "",
        })
        if rec["kind"] == "composite":
            # Direct sub-steps, so the index can list composites with links to their steps.
            listing[-1]["steps"] = [{"id": st["id"], "title": st["title"], "kind": st["kind"],
                                     "multiplier": st.get("multiplier", 1)}
                                    for st in rec.get("steps", [])]
            listing[-1]["energy_calc"] = rec.get("energy_calc")
    unresolved = {k: sorted(v) for k, v in sorted(resolver.unresolved.items())}
    index = {
        "count": len(listing),
        "reactions": listing,
        "by_molecule": {k: by_mol[k] for k in sorted(by_mol)},
        "unresolved_species": unresolved,
    }
    index_path.write_text(json.dumps(index, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    n_comp = sum(1 for r in records.values() if r["kind"] == "composite")
    print(f"wrote {len(listing)} reactions ({len(listing) - n_comp} plain, {n_comp} composite) to {index_path}")
    print(f"  molecules with reactions: {len(by_mol)}")
    print(f"  unresolved species ({len(unresolved)}): " + ", ".join(unresolved))
    if failures:
        print(f"  reaction files not exported ({len(failures)}):")
        for line in failures:
            print(f"    {line}")
    return index
