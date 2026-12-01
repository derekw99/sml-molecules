# SML Molecules

A public browser of 3D structures built by SML.

**Live site:** https://derekw99.github.io/sml-molecules/

The page is one static file. [3Dmol.js](https://3dmol.csb.pitt.edu/) is loaded from a CDN and draws into a `<div>` on that page. Choosing another molecule, or using the arrow buttons, replaces the model in that same viewer. It does not open a second HTML file, a popup, or a new tab. Drag to rotate, scroll or pinch to zoom, and right-drag or use two fingers to pan.

Categories, in menu order:

| Menu | SML directory |
| --- | --- |
| CHOPNS | `data/`, except hydrogen-bond assemblies |
| Medicines | `med/` |
| Clusters | `data/` inputs that assemble fragments with `$MOL` |
| Sugars | `sugar/` |
| ATP | `ATP/` |
| Proteins | `protein/` |
| RNA | `rna/` |
| DNA | `dna/` |

Search matches a name (case-insensitive, partial) or a SMILES substring (case-sensitive). Ring, aromatic, chiral, and eval filters apply inside the selected category. Left and right arrows, and the ← → keys, walk that filtered list and wrap at the ends. On a phone, swipe the title bar.

Coordinates in the SDF files are the ones SML wrote. Formula, molecular weight, atom counts, rings, and chiral-center counts are computed with RDKit from the SMILES. A peptide or polysaccharide sequence is not a chemical SMILES, so those counts come from the built atoms instead.

This repository does not contain SML's source, manuals, or notes.

## Refresh after SML changes

On a machine that has the private SML checkout and RDKit:

```bash
pip install rdkit
python tools/export_from_sml.py /path/to/sml
git add molecules
git commit -m "Refresh exported structures"
git push origin main
```

The export reads built `*.json` files next to each `*.mol`. It skips an input when SML never wrote that JSON. It does not run SML, and it does not modify the SML checkout.

Sugar units and chains are included only when their JSON is present. Those JSON files are not always stored in the SML repository. Build them there first, with movies and HTML turned off, then export:

```bash
cd /path/to/sml/sugar
SML_NO_MOVIE=1 SML_STRUCT_HTML=0 SML_STRUCT_JPG=0 python ../sml.py AGLC.mol
```

Repeat for the other `sugar/*.mol` files. Build the plain `$SML` sugars before the `$SAC` chains, because a chain reads the unit JSON. Do not commit those commands, or any SML source, into this public repository.

GitHub Actions deploys `main` to Pages. The workflow is `.github/workflows/pages.yml`. In the repository settings, Pages must use **GitHub Actions** as the source.
