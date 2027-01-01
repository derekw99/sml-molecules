# SML Molecules

A public browser of 3D structures built by SML.

**Live site:** https://derekw99.github.io/sml-molecules/

Author: Huangxin (Derek) Wang

The page is one static file. [3Dmol.js](https://3dmol.csb.pitt.edu/) is loaded from a CDN and draws into a `<div>` on that page. Choosing another molecule, or using the arrow buttons, replaces the model in that same viewer. It does not open a second HTML file, a popup, or a new tab. Drag to rotate, scroll or pinch to zoom, and right-drag or use two fingers to pan.

Categories, in menu order:

| Menu | SML directory |
| --- | --- |
| CHOPNS | `mol/`, the basic molecules built from SMILES |
| Medicines | `med/` |
| Clusters | `cluster/`, the hydrogen-bond assemblies |
| Sugars | `sugar/` |
| ATP | `atp/` |
| Proteins | `protein/` |
| RNA | `rna/` |
| DNA | `dna/` |

Search matches a name (case-insensitive, partial) or a SMILES substring (case-sensitive). Ring, aromatic, chiral, and eval filters apply inside the selected category. Left and right arrows, and the ← → keys, walk that filtered list and wrap at the ends. On a phone, swipe the title bar.

Coordinates in the SDF files are the ones SML wrote. Formula, molecular weight, atom counts, rings, and chiral-center counts are computed with RDKit from the SMILES. A peptide or polysaccharide sequence is not a chemical SMILES, so those counts come from the built atoms instead.

Atom labels in the 3D view use SML's atom keys (`C1`, `O9`, `H23`), the same names as the eval file. Under the viewer, atoms whose SML type is not the plain element symbol are listed as `N4 — type N6 (planar N, 3 single bonds)`, so the type name cannot be mistaken for an atom name. If the checkout has a `.mp4` next to the structure, the page plays a smaller H.264 copy beside the viewer. That movie is where the RDOM caption is shown.

This repository does not contain SML's source, manuals, or notes.

## Refresh after SML changes

On a machine that has the private SML checkout, RDKit, and ffmpeg:

```bash
pip install rdkit
python tools/export_from_sml.py /path/to/sml
git add molecules
git commit -m "Refresh exported structures"
git fetch origin main
git push origin main
```

Old links such as `#data/water` or `#ATP/amp` still open the same molecule: `molecules/redirects.json` maps ids from before the `data/` to `mol/` layout change to the current ids. Unit copies that the derived folders (`cluster/`, `protein/`, `dna/`, `rna/`, `atp/`) sync from `mol/` are exported once, from `mol/`. Pictures and movies already published are kept and moved along with their molecule.

The export reads built `*.json` files next to each `*.mol`. It skips an input when SML never wrote that JSON. It does not run SML, and it does not modify the SML checkout. When `{name}.mp4` is present, ffmpeg re-encodes it to `molecules/videos/` at 960×768, H.264, CRF 28, with no audio. A molecule with no movie is still exported; the page simply has no player for it.

Sugar units and chains are included only when their JSON is present. Those JSON files are not always stored in the SML repository. Build them there first, with movies and HTML turned off, then export:

```bash
cd /path/to/sml/sugar
SML_NO_MOVIE=1 SML_STRUCT_HTML=0 SML_STRUCT_JPG=0 python ../sml.py AGLC.mol
```

Repeat for the other `sugar/*.mol` files. Build the plain `$SML` sugars before the `$SAC` chains, because a chain reads the unit JSON. Do not commit those commands, or any SML source, into this public repository.

GitHub Actions deploys `main` to Pages. The workflow is `.github/workflows/pages.yml`. In the repository settings, Pages must use **GitHub Actions** as the source.
