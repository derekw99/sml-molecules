// Separate summary page for proteins, DNA and RNA: #biochains/summary.
let bioCleanups = [];

function stopBioSummary() {
  for (const cleanup of bioCleanups) {
    try { cleanup(); } catch (error) { /* The view may already be removed. */ }
  }
  bioCleanups = [];
}

function bioDihedral(a, b, c, d) {
  const sub = (x, y) => [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
  const dot = (x, y) => x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
  const cross = (x, y) => [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
  const b0 = sub(a, b);
  let b1 = sub(c, b);
  const b2 = sub(d, c);
  const n = Math.hypot(...b1);
  b1 = b1.map((x) => x / n);
  const p0 = dot(b0, b1), p2 = dot(b2, b1);
  const v = b0.map((x, i) => x - p0 * b1[i]);
  const w = b2.map((x, i) => x - p2 * b1[i]);
  return Math.atan2(dot(cross(b1, v), w), dot(v, w)) * 180 / Math.PI;
}

function bioLabel(label) {
  const at = label.lastIndexOf("_");
  const atom = at < 0 ? label : label.slice(0, at);
  const residue = at < 0 ? "" : label.slice(at + 1);
  return atom.replace(/^CA$/, "Cα").replace(/'/g, "′") + (residue ? " (" + residue + ")" : "");
}

function bioFragment(text, mol, residues) {
  const lines = text.split(/\r?\n/);
  const n = parseInt(lines[3].slice(0, 3), 10);
  const nb = parseInt(lines[3].slice(3, 6), 10);
  const names = mol.atom_labels || [];
  if (names.length !== n) throw new Error("Atom labels do not match the structure.");
  const atoms = [];
  const map = new Map();
  for (let i = 0; i < n; i++) {
    const label = names[i];
    const match = /_(\d+)$/.exec(label);
    if (!match || !residues.includes(Number(match[1]))) continue;
    const l = lines[4 + i];
    map.set(i, atoms.length);
    atoms.push({
      label,
      elem: l.slice(31, 34).trim(),
      p: [Number(l.slice(0, 10)), Number(l.slice(10, 20)), Number(l.slice(20, 30))],
      line: l,
    });
  }
  const bonds = [];
  const adj = atoms.map(() => new Set());
  for (let i = 0; i < nb; i++) {
    const l = lines[4 + n + i];
    const a = parseInt(l.slice(0, 3), 10) - 1;
    const b = parseInt(l.slice(3, 6), 10) - 1;
    if (map.has(a) && map.has(b)) {
      const x = map.get(a), y = map.get(b);
      bonds.push([x, y, parseInt(l.slice(6, 9), 10)]);
      adj[x].add(y);
      adj[y].add(x);
    }
  }
  const pad = (x) => String(x).padStart(3, " ");
  const out = [mol.id, "  SML           3D", "", pad(atoms.length) + pad(bonds.length) + "  0  0  0  0  0  0  0  0999 V2000"];
  atoms.forEach((a) => out.push(a.line));
  bonds.forEach(([a, b, order]) => out.push(pad(a + 1) + pad(b + 1) + pad(order) + "  0  0  0  0"));
  out.push("M  END");
  return { atoms, bonds, adj, sdf: out.join("\n") + "\n", index: new Map(atoms.map((a, i) => [a.label, i])) };
}

const bioProtein = {
  protein: {
    id: "protein/pep3", residues: [1, 2, 3], title: "Protein tripeptide fragment",
    sourceNote: "residues 1–3 (Gly–Ala–Val)",
    torsions: [
      { name: "φ", desc: "φ of residue 2", atoms: ["C_1", "N_2", "CA_2", "C_2"] },
      { name: "ψ", desc: "ψ of residue 2", atoms: ["N_2", "CA_2", "C_2", "N_3"] },
      { name: "ω", desc: "ω between residues 2 and 3", atoms: ["CA_2", "C_2", "N_3", "CA_3"] },
    ],
  },
};

function bioNucleicSpec(id) {
  return {
    id, residues: [1, 2], title: (id.startsWith("rna") ? "RNA" : "DNA") + " dinucleotide",
    sourceNote: "nucleotides 1 and 2 (A and " + (id.startsWith("rna") ? "U" : "T") + ")",
    torsions: [
      { name: "α", desc: "α of nucleotide 2", atoms: ["O3'_1", "P_2", "O5'_2", "C5'_2"] },
      { name: "β", desc: "β of nucleotide 2", atoms: ["P_2", "O5'_2", "C5'_2", "C4'_2"] },
      { name: "γ", desc: "γ of nucleotide 2", atoms: ["O5'_2", "C5'_2", "C4'_2", "C3'_2"] },
      { name: "δ", desc: "δ of nucleotide 2", atoms: ["C5'_2", "C4'_2", "C3'_2", "O3'_2"] },
      { name: "ε", desc: "ε of nucleotide 1", atoms: ["C4'_1", "C3'_1", "O3'_1", "P_2"] },
      { name: "ζ", desc: "ζ of nucleotide 1", atoms: ["C3'_1", "O3'_1", "P_2", "O5'_2"] },
      { name: "χ", desc: "χ of nucleotide 1 (purine A)", atoms: ["O4'_1", "C1'_1", "N9_1", "C4_1"] },
      { name: "χ", desc: "χ of nucleotide 2 (pyrimidine)", atoms: ["O4'_2", "C1'_2", "N1_2", "C2_2"] },
    ],
  };
}

function bioButton(text) {
  const b = el("button", "bio-button", text);
  b.type = "button";
  return b;
}

function bioInteractive(number, specs) {
  const fig = el("figure", "bio-figure bio-interactive");
  const controls = el("div", "bio-controls");
  const sourceBox = el("label", "bio-control");
  const source = document.createElement("select");
  specs.forEach((spec, i) => {
    const option = el("option", null, spec.title + " — " + spec.id);
    option.value = String(i);
    source.append(option);
  });
  sourceBox.append(el("span", null, "Fragment"), source);

  const torsionBox = el("label", "bio-control");
  const selector = document.createElement("select");
  selector.className = "bio-torsion-select";
  torsionBox.append(el("span", null, "Torsion"), selector);
  const cycle = bioButton("Cycle torsions");
  cycle.setAttribute("aria-pressed", "false");
  controls.append(sourceBox, torsionBox, cycle);

  const description = el("p", "bio-description");
  const host = el("div", "bio-viewer");
  host.setAttribute("role", "img");
  host.setAttribute("aria-label", "Interactive 3D torsion illustration");

  const rotation = el("div", "bio-controls");
  const sliderLabel = el("label", "bio-control bio-slider");
  const slider = document.createElement("input");
  slider.type = "range";
  slider.min = "-180";
  slider.max = "180";
  slider.step = "1";
  slider.value = "0";
  sliderLabel.append(el("span", null, "Rotate central bond"), slider);
  const reset = bioButton("Reset angle");
  rotation.append(sliderLabel, reset);
  const note = el("p", "rxn-note");
  const caption = el("figcaption");
  fig.append(controls, description, host, rotation, note, caption);

  let disposed = false;
  let viewer = null;
  let fragment = null;
  let model = null;
  let timer = null;
  let request = 0;
  let selected = 0;
  let quad = [];
  let moving = null;
  let current = specs[0];

  function fillSelector() {
    selector.replaceChildren();
    current.torsions.forEach((t, i) => {
      const o = el("option", null, t.desc);
      o.value = String(i);
      selector.append(o);
    });
    selector.value = String(selected);
  }

  function stopCycle() {
    if (timer) clearInterval(timer);
    timer = null;
    cycle.textContent = "Cycle torsions";
    cycle.setAttribute("aria-pressed", "false");
  }

  function setTorsion(i) {
    selected = i;
    selector.value = String(i);
    slider.value = "0";
    if (!fragment) return;
    const t = current.torsions[i];
    quad = t.atoms.map((name) => fragment.index.get(name));
    const a = quad[1], b = quad[2];
    moving = new Set([b]);
    const stack = [b];
    while (stack.length) {
      const x = stack.pop();
      for (const y of fragment.adj[x]) {
        if ((x === a && y === b) || (x === b && y === a)) continue;
        if (!moving.has(y)) {
          moving.add(y);
          stack.push(y);
        }
      }
    }
    if (moving.has(a)) moving = null;
    slider.disabled = !moving || !viewer;
    reset.disabled = slider.disabled;
    draw();
  }

  function draw() {
    if (!fragment || disposed) return;
    const t = current.torsions[selected];
    const offset = Number(slider.value);
    const positions = fragment.atoms.map((a) => a.p.slice());
    if (moving && offset) {
      const origin = fragment.atoms[quad[1]].p;
      const end = fragment.atoms[quad[2]].p;
      let axis = end.map((x, i) => x - origin[i]);
      const len = Math.hypot(...axis);
      axis = axis.map((x) => x / len);
      const angle = offset * Math.PI / 180;
      const c = Math.cos(angle), s = Math.sin(angle);
      // Rotating the later end about the bond axis changes the dihedral.
      for (const i of moving) {
        const v = positions[i].map((x, k) => x - origin[k]);
        const dot = v[0] * axis[0] + v[1] * axis[1] + v[2] * axis[2];
        const cr = [
          axis[1] * v[2] - axis[2] * v[1],
          axis[2] * v[0] - axis[0] * v[2],
          axis[0] * v[1] - axis[1] * v[0],
        ];
        positions[i] = origin.map((x, k) => x + v[k] * c + cr[k] * s + axis[k] * dot * (1 - c));
      }
    }
    const angle = bioDihedral(...quad.map((i) => positions[i]));
    description.textContent = t.desc + ": " + quad.map((i) => bioLabel(fragment.atoms[i].label)).join(" – ") +
      "   |   " + angle.toFixed(1) + "°";
    host.setAttribute("aria-label", description.textContent);
    note.textContent = moving
      ? (offset ? "Illustrative rotation by " + offset + "°. " : "") +
        "Drag to turn the view and scroll to zoom. The rotation slider changes only this illustration, not the published structure."
      : "δ rotates about C4′–C3′, which is part of the sugar ring, so this bond cannot be rotated independently in the illustration. Drag to turn the view and scroll to zoom.";
    if (!viewer || !model) return;
    const atoms = model.selectedAtoms({});
    atoms.forEach((a, i) => {
      a.x = positions[i][0];
      a.y = positions[i][1];
      a.z = positions[i][2];
    });
    viewer.setStyle({}, { stick: { radius: 0.10, opacity: 0.28, hidden: false } });
    viewer.setStyle({ elem: "H" }, {});
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    viewer.setStyle({ index: quad }, { stick: { radius: 0.23, colorscheme: "Jmol" }, sphere: { scale: 0.25, colorscheme: "Jmol" } });
    const pos = (i) => ({ x: positions[i][0], y: positions[i][1], z: positions[i][2] });
    for (let j = 0; j < 3; j++) {
      viewer.addCylinder({
        start: pos(quad[j]), end: pos(quad[j + 1]),
        radius: j === 1 ? 0.25 : 0.16,
        color: j === 1 ? "#d16b00" : "#7452a8",
        fromCap: 2, toCap: 2,
      });
    }
    quad.forEach((i, j) => {
      const p = pos(i);
      viewer.addLabel((j + 1) + "  " + bioLabel(fragment.atoms[i].label), {
        position: { x: p.x + (j % 2 === 0 ? -0.45 : 0.45), y: p.y + (j < 2 ? 0.45 : -0.45), z: p.z },
        fontSize: 13,
        fontColor: "#1a2421",
        backgroundColor: "#ffffff",
        backgroundOpacity: 0.88,
        showBackground: true,
        borderThickness: 0.5,
        borderColor: "#7452a8",
      });
    });
    viewer.render();
  }

  async function load(index) {
    const token = ++request;
    current = specs[index];
    selected = 0;
    fragment = null;
    model = null;
    fillSelector();
    controls.querySelector(".bio-torsion-select").disabled = true;
    cycle.disabled = true;
    slider.disabled = true;
    reset.disabled = true;
    if (viewer) {
      viewer.clear();
      viewer.render();
    }
    const mol = state.molecules.find((m) => m.id === current.id);
    caption.replaceChildren(document.createTextNode("Figure " + number + ". Interactive 3D illustration of " +
      (specs === bioProteinList ? "protein" : "nucleic-acid") + " torsions in "));
    if (mol) caption.append(link(molHash(mol.id), mol.id));
    else caption.append(document.createTextNode(current.id));
    caption.append(document.createTextNode(", " + current.sourceNote +
      ". Hydrogens are hidden for clarity. The four defining atoms are numbered in order, the paths are purple, and the central bond is orange."));
    description.textContent = "Loading structure…";
    try {
      if (!mol) throw new Error("The fragment is not published.");
      const response = await fetch(versioned(mol.file));
      if (!response.ok) throw new Error(String(response.status));
      const text = await response.text();
      if (disposed || token !== request) return;
      fragment = bioFragment(text, mol, current.residues);
      for (const t of current.torsions) {
        const q = t.atoms.map((name) => fragment.index.get(name));
        if (q.some((i) => i === undefined) || q.slice(1).some((i, j) => !fragment.adj[q[j]].has(i))) {
          throw new Error("The torsion atoms were not found in the structure.");
        }
      }
      let unavailable = null;
      if (!window.$3Dmol) unavailable = "The 3D viewer did not load.";
      else {
        try {
          if (!viewer) viewer = $3Dmol.createViewer(host, { backgroundColor: "white", antialias: true });
          model = viewer.addModel(fragment.sdf, "sdf");
        } catch (error) {
          unavailable = "The 3D viewer did not load.";
          viewer = null;
        }
      }
      let status = host.querySelector(".bio-viewer-status");
      if (status) status.remove();
      if (unavailable) host.append(el("p", "bio-viewer-status", unavailable));
      controls.querySelector(".bio-torsion-select").disabled = false;
      cycle.disabled = false;
      setTorsion(0);
      if (viewer) {
        viewer.resize();
        viewer.zoomTo();
        viewer.render();
      }
    } catch (error) {
      if (disposed || token !== request) return;
      fragment = null;
      description.textContent = "This illustration could not be loaded: " + error.message;
    }
  }

  source.addEventListener("change", () => {
    stopCycle();
    load(Number(source.value));
  });
  selector.addEventListener("change", () => {
    stopCycle();
    setTorsion(Number(selector.value));
  });
  cycle.addEventListener("click", () => {
    if (timer) {
      stopCycle();
      return;
    }
    cycle.textContent = "Stop cycling";
    cycle.setAttribute("aria-pressed", "true");
    timer = setInterval(() => {
      if (disposed || !fig.isConnected || rxnView.hidden) {
        stopCycle();
        return;
      }
      if (!document.hidden) setTorsion((selected + 1) % current.torsions.length);
    }, 3000);
  });
  slider.addEventListener("input", () => {
    stopCycle();
    if (fragment) draw();
  });
  reset.addEventListener("click", () => {
    slider.value = "0";
    if (fragment) draw();
  });

  const resize = () => {
    if (!disposed && viewer && fig.isConnected) {
      viewer.resize();
      viewer.render();
    }
  };
  window.addEventListener("resize", resize);
  bioCleanups.push(() => {
    disposed = true;
    request++;
    stopCycle();
    window.removeEventListener("resize", resize);
    if (viewer) {
      viewer.clear();
      const canvas = host.querySelector("canvas");
      if (canvas) {
        const gl = canvas.getContext("webgl2") || canvas.getContext("webgl");
        if (gl) {
          const lose = gl.getExtension("WEBGL_lose_context");
          if (lose) lose.loseContext();
        }
      }
      viewer = null;
    }
  });
  return { fig, start: () => load(0) };
}

const bioProteinList = [bioProtein.protein];
const bioNucleicList = [bioNucleicSpec("rna/rna_au"), bioNucleicSpec("dna/dna_at")];

function bioImageFigure(number, file, alt, caption) {
  const fig = el("figure", "bio-figure");
  const wrap = el("div", "rxn-scroll");
  const img = document.createElement("img");
  img.src = "biochains/" + file + "?v=20270101summary";
  img.alt = alt;
  img.loading = "lazy";
  if (file.endsWith(".svg")) img.className = "bio-diagram";
  wrap.append(img);
  fig.append(wrap, el("figcaption", null, "Figure " + number + ". " + caption));
  return fig;
}

function bioVideoFigure(number, file, label, caption) {
  const fig = el("figure", "bio-figure bio-video-figure");
  const vid = document.createElement("video");
  vid.src = "biochains/" + file + "?v=20270101rdom";
  vid.controls = true;
  vid.loop = true;
  vid.muted = true;
  vid.playsInline = true;
  vid.preload = "metadata";
  vid.setAttribute("aria-label", label);
  fig.append(vid, el("figcaption", null, "Figure " + number + ". " + caption));
  return fig;
}

function bioSummaryNav() {
  const nav = el("p", "rxn-nav");
  nav.append(link("#biochains", "← BioChains: all chains"), document.createTextNode(" · "), link("#browse", "Molecules"));
  return nav;
}

function showBioChainSummary() {
  ++rxnState.token;
  setReactionMode(true);
  document.title = "BioChains Summary · SML Molecules";
  const view = rxnView;
  const root = el("div", "bio-summary");
  root.append(bioSummaryNav(), el("h2", "rxn-title", "BioChains Summary"));

  const opt = el("section");
  opt.innerHTML = 
    '<h3>How the chains are built: OPT=0 and OPT=1</h3>' +
    '<p>For a protein, OPT chooses whether SML builds the backbone from known angles or searches for those angles itself.</p>' +
    '<ul>' +
    '<li><strong>OPT=0 builds from reference angles.</strong> SML copies the backbone angles φ and ψ supplied with the chain, usually taken from an experimental structure, and sets every peptide bond ω to <em>trans</em>. It then adjusts side chains and other groups that turn relatively easily, including a pass that improves hydrogen bonds. Proline’s φ is constrained by its ring. A backbone angle with no reference value is relaxed instead.</li>' +
    '<li><strong>OPT=1 searches for the backbone angles.</strong> SML tries different φ and ψ angles without reading the reference angles, starting at the N-terminus and trying helix-like and sheet-like arrangements, then refines the result. Peptide bonds are again set to <em>trans</em>. The reference is used afterwards to measure how close the result is.</li>' +
    '</ul>' +
    '<p>OPT=0 is the default for proteins when reference φ and ψ angles are available. If either set is missing, SML runs the OPT=1 search. Because both modes set peptide bonds to <em>trans</em>, the builds in this evaluation did not retain the reference <em>cis</em> peptide bonds.</p>' +
    '<p><strong>RNA and DNA are built the same way in both modes</strong>; OPT does not change their construction. RNA copies supplied reference torsions when they are present and can adjust torsions slightly to reduce clashes. DNA is assembled from nucleotide units without copying reference backbone torsions.</p>' +
    '<p>The two modes were evaluated as separate builds of 211 chains. OPT=0 first had 1,200 seconds (20 minutes) per chain; the 63 chains that timed out were run again with 3,600 seconds (1 hour), and 57 of them finished. OPT=1 had 600 seconds (10 minutes) per chain and was not run again. The chain <strong>rna/rna_auc2</strong> failed in both modes because SML did not recognize an RNA base.</p>' +
    '<div class="rxn-scroll"><table class="rxn-table bio-opt-table"><caption>Table 1. Completion of the OPT=0 and OPT=1 builds</caption>' +
    '<thead><tr><th scope="col">Mode</th><th scope="col">Time limit per chain</th><th scope="col" class="num">Done</th><th scope="col" class="num">Timed out</th><th scope="col" class="num">Failed</th></tr></thead>' +
    '<tbody><tr><th scope="row">OPT=0</th><td>1,200 s initially; 3,600 s for the rerun</td><td class="num">204</td><td class="num">6</td><td class="num">1</td></tr>' +
    '<tr><th scope="row">OPT=1</th><td>600 s</td><td class="num">64</td><td class="num">146</td><td class="num">1</td></tr></tbody></table></div>' +
    '<p class="rxn-note">“Done” means the build finished; it does not mean the structure passed every evaluation check. The structures in the BioChains list are from the OPT=0 builds.</p>';
  root.append(opt);

  root.append(el("h3", null, "Protein backbone torsions"));
  root.append(el("p", null, "A torsion (dihedral) angle describes the twist around the middle bond of four consecutive atoms. It is 0° when the two end atoms point in the same direction when viewed along that bond, and ±180° when they point in opposite directions."));
  root.append(bioImageFigure(1, "protein_torsions.svg",
    "Diagram of a protein backbone showing phi around N-C alpha, psi around C alpha-C, and omega around the peptide C-N bond.",
    "Protein backbone torsion angles. φ turns about N–Cα, ψ about Cα–C, and ω about the peptide bond C–N. The labels beneath the atoms identify the residue."));
  const pv = bioInteractive(2, bioProteinList);
  root.append(pv.fig);

  root.append(el("h3", null, "RNA and DNA backbone torsions"));
  root.append(el("p", null, "Six backbone torsions, α through ζ, describe a nucleic-acid strand in the 5′ to 3′ direction. χ describes the orientation of the base attached to the sugar. DNA and RNA use the same atom definitions."));
  root.append(bioImageFigure(3, "nucleic_acid_torsions.svg",
    "Diagram of a nucleic-acid backbone showing alpha, beta, gamma, delta, epsilon, zeta, and chi with their defining atoms.",
    "Nucleic-acid backbone torsions α, β, γ, δ, ε and ζ, and the glycosidic torsion χ. Each marker sits on the central bond of its torsion."));
  const nv = bioInteractive(4, bioNucleicList);
  root.append(nv.fig);

  root.append(el("h3", null, "Evaluation results"));
  root.append(el("p", null, "OPT=0 stayed close to the reference protein backbone: the mean absolute differences were 0.54° for φ and 0° for ψ, and 87.9% of reference hydrogen bonds were kept (442 of 503). In the smaller set completed by OPT=1, the mean differences were 39.83° for φ and 84.61° for ψ. The two modes completed different sets of proteins, so Figure 6 compares the 20 proteins completed by both."));
  const summaries = [
    [5, "protein_ramachandran.png", "Protein Ramachandran maps", "Protein Ramachandran maps comparing φ and ψ in the reference structures, OPT=0 and OPT=1."],
    [6, "protein_metrics.png", "Protein comparison metrics for OPT=0 and OPT=1", "Protein metrics for the 20 proteins completed in both modes: backbone angle differences, clashes, hydrogen-bond recall and heavy-atom RMSD."],
    [7, "rna_torsions.png", "RNA torsion and sugar pucker maps", "RNA backbone torsions, glycosidic angles and sugar puckering, comparing available reference angles with OPT=0 and OPT=1."],
    [8, "dna_torsions.png", "DNA torsion and sugar pucker maps", "DNA backbone torsions, glycosidic angles and sugar puckering in OPT=0 and OPT=1."],
  ];
  for (const [n, file, alt, caption] of summaries) root.append(bioImageFigure(n, file, alt, caption));

  root.append(el("h3", null, "Dynamic RDOM torsion motion (T = 300 K)"));
  root.append(el("p", null, "These 3D movies illustrate SML’s temperature-driven RDOM torsion motion on two-unit chains. Each rotatable torsion oscillates around its built angle by an amplitude inversely related to its RDOM barrier energy V: amp = 18° × T / (T + 60·V) for V < 15 kJ/mol, and 0° at or above 15 kJ/mol (illustrative scaling, not an exact Boltzmann distribution). Each rotation is a rigid SO(3) turn that preserves bond lengths and atomic unit-vector frames."));
  const movies = [
    [9, "gly_cys.mp4", "Gly-Cys dipeptide 3D RDOM torsion movie",
      "Gly–Cys dipeptide at T = 300 K (Gly has no side chain; Cys has a –CH₂–SH thiol with yellow S). Low-barrier backbone torsions φ and ψ (V = 0.9 kJ/mol, ±15.25°) swing visibly; terminal and side-chain torsions (4.9–12.1 kJ/mol, ±5.26°–9.09°) swing moderately; the high-barrier peptide bond ω (75.3 kJ/mol) and C-terminal C–OH (54.4 kJ/mol) exceed the 15 kJ/mol cutoff and stay rigid (0°)."],
    [10, "rna_au.mp4", "RNA ApU dinucleotide 3D RDOM torsion movie",
      "RNA dinucleotide ApU (purine A + pyrimidine U) at T = 300 K. Low-barrier backbone torsions β and ε (V = 4.5 kJ/mol, ±9.47°) swing most, glycosidic χ (8.3 kJ/mol, ±6.77°) swings moderately, α, γ and ζ (12.1 kJ/mol, ±5.26°) move less, and the endocyclic sugar-ring torsion δ is not an RDOM bond and stays fixed (0°)."],
    [11, "dna_gc.mp4", "DNA dGpC dinucleotide 3D RDOM torsion movie",
      "DNA dinucleotide dGpC (purine G + pyrimidine C) at T = 300 K. Backbone torsions β and ε (V = 4.5 kJ/mol, ±9.47°) swing most, glycosidic χ (8.3 kJ/mol, ±6.77°) swings moderately, α, γ and ζ (12.1 kJ/mol, ±5.26°) move less, and endocyclic δ stays fixed (0°)."],
  ];
  for (const [n, file, label, caption] of movies) root.append(bioVideoFigure(n, file, label, caption));
  const bottom = bioSummaryNav();
  bottom.classList.add("bio-bottom-nav");
  root.append(bottom);
  view.replaceChildren(root);
  window.scrollTo(0, 0);
  pv.start();
  nv.start();
}
