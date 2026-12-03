/* One page, one viewer. Browse buttons replace the model in place. */

const STYLES = {
  stick: { stick: { radius: 0.15 } },
  ball: { stick: { radius: 0.14 }, sphere: { scale: 0.28 } },
  sphere: { sphere: { scale: 1 } },
};

const state = {
  molecules: [],
  category: "All",
  query: "",
  hasRings: "any",
  ringCount: "any",
  ringSize: "any",
  aromatic: "any",
  chiral: "any",
  verdict: "any",
  style: "stick",
  labels: true,
  currentId: null,
};

const els = {
  category: document.getElementById("category"),
  search: document.getElementById("search"),
  hasRings: document.getElementById("has-rings"),
  ringCount: document.getElementById("ring-count"),
  ringSize: document.getElementById("ring-size"),
  aromatic: document.getElementById("aromatic"),
  chiral: document.getElementById("chiral"),
  verdict: document.getElementById("verdict"),
  reset: document.getElementById("reset"),
  count: document.getElementById("count"),
  results: document.getElementById("results"),
  name: document.getElementById("mol-name"),
  pos: document.getElementById("mol-pos"),
  prev: document.getElementById("prev"),
  next: document.getElementById("next"),
  viewer: document.getElementById("viewer"),
  status: document.getElementById("viewer-status"),
  labels: document.getElementById("labels"),
  download: document.getElementById("download"),
  labelNote: document.getElementById("label-note"),
  props: document.getElementById("props"),
  smiles: document.getElementById("smiles"),
  smilesLabel: document.getElementById("smiles-label"),
  summary: document.getElementById("summary"),
  issues: document.getElementById("issues"),
  specials: document.getElementById("specials"),
  movieWrap: document.getElementById("movie-wrap"),
  movie: document.getElementById("movie"),
  viewRow: document.querySelector(".view-row"),
  browse: document.getElementById("browse-bar"),
};

let viewer = null;
let loadToken = 0;

function encodePath(path) {
  return path.split("/").map(encodeURIComponent).join("/");
}

function verdictClass(verdict) {
  if (verdict === "OK") return "ok";
  if (verdict === "MINOR") return "minor";
  if (verdict === "ERROR") return "error";
  if (verdict === "REF BAD") return "refbad";
  return "";
}

function verdictText(verdict) {
  return verdict || "Unevaluated";
}

function matches(mol) {
  if (state.category !== "All" && mol.category !== state.category) return false;
  const query = state.query.trim();
  if (query) {
    const nameHit = mol.name.toLowerCase().includes(query.toLowerCase());
    const smilesHit = (mol.smiles || "").includes(query);
    if (!nameHit && !smilesHit) return false;
  }
  const rings = mol.ring_count || 0;
  if (state.hasRings === "yes" && rings < 1) return false;
  if (state.hasRings === "no" && rings > 0) return false;
  if (state.ringCount === "5+" && rings < 5) return false;
  if (state.ringCount !== "any" && state.ringCount !== "5+" && rings !== Number(state.ringCount)) return false;
  const sizes = mol.ring_sizes || [];
  if (state.ringSize === "8+" && !sizes.some((size) => size >= 8)) return false;
  if (state.ringSize !== "any" && state.ringSize !== "8+" && !sizes.includes(Number(state.ringSize))) return false;
  const aromatic = (mol.aromatic_rings || 0) > 0;
  if (state.aromatic === "yes" && !aromatic) return false;
  if (state.aromatic === "no" && aromatic) return false;
  const chiral = (mol.chiral_centers || 0) > 0;
  if (state.chiral === "yes" && !chiral) return false;
  if (state.chiral === "no" && chiral) return false;
  if (state.verdict !== "any" && (mol.verdict || "") !== state.verdict) return false;
  return true;
}

function filtered() {
  return state.molecules.filter(matches);
}

function renderList() {
  const list = filtered();
  els.count.textContent = `${list.length} molecule${list.length === 1 ? "" : "s"}`;
  els.results.replaceChildren();
  const fragment = document.createDocumentFragment();
  for (const mol of list) {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "card" + (mol.id === state.currentId ? " active" : "");
    button.setAttribute("role", "listitem");
    button.dataset.id = mol.id;
    const name = document.createElement("strong");
    name.textContent = mol.name;
    const meta = document.createElement("span");
    meta.className = "meta";
    const bits = [mol.category, mol.formula || ""];
    if (mol.ring_count) bits.push(`${mol.ring_count} ring${mol.ring_count === 1 ? "" : "s"}`);
    meta.textContent = bits.filter(Boolean).join(" · ");
    const pill = document.createElement("span");
    pill.className = "pill " + verdictClass(mol.verdict);
    pill.textContent = verdictText(mol.verdict);
    button.append(name, pill, meta);
    button.addEventListener("click", () => select(mol.id, true));
    fragment.appendChild(button);
  }
  if (!list.length) {
    const empty = document.createElement("p");
    empty.className = "hint";
    empty.textContent = "No molecules match.";
    fragment.appendChild(empty);
  }
  els.results.appendChild(fragment);
}

function row(label, value) {
  const tr = document.createElement("tr");
  const th = document.createElement("th");
  th.scope = "row";
  th.textContent = label;
  const td = document.createElement("td");
  td.textContent = value;
  tr.append(th, td);
  return tr;
}

function fillProps(mol) {
  const sizes = (mol.ring_sizes || []).join(", ") || "—";
  const source = mol.properties === "rdkit" ? "from SMILES" : "from the built atoms";
  els.props.replaceChildren(
    row("Category", mol.category),
    row("Formula", mol.formula || "—"),
    row("Molecular weight", mol.molecular_weight != null ? `${mol.molecular_weight} g/mol` : "—"),
    row("Heavy atoms", String(mol.heavy_atoms ?? "—")),
    row("Atom count", String(mol.atom_count ?? "—")),
    row("Rings", String(mol.ring_count ?? 0)),
    row("Ring sizes", sizes),
    row("Aromatic rings", String(mol.aromatic_rings ?? 0)),
    row("Chiral centers", String(mol.chiral_centers ?? 0)),
    row("Properties", source),
    row("Eval", verdictText(mol.verdict)),
  );
  renderIssues(mol);
  const sequence = mol.properties !== "rdkit" && mol.smiles && !mol.smiles.includes("(") && /[a-z]/.test(mol.smiles) === false && mol.smiles.length < 80;
  els.smilesLabel.textContent = mol.properties === "rdkit" ? "SMILES" : (mol.smiles ? "SMILES / sequence" : "SMILES");
  if (sequence) els.smilesLabel.textContent = "Sequence";
  els.smiles.textContent = mol.smiles || "—";
  els.summary.textContent = mol.eval_summary || "";
}

function issueBox(kind, title, items) {
  const box = document.createElement("div");
  box.className = "issues " + kind;
  const heading = document.createElement("h3");
  heading.textContent = title;
  const list = document.createElement("ul");
  for (const item of items) {
    const li = document.createElement("li");
    li.textContent = item.text;
    list.appendChild(li);
  }
  box.append(heading, list);
  return box;
}

function renderIssues(mol) {
  els.issues.replaceChildren();
  const issues = mol.eval_issues || [];
  const errors = issues.filter((item) => item.level === "ERROR");
  const warns = issues.filter((item) => item.level === "WARN");
  if (mol.verdict === "ERROR" && errors.length) {
    els.issues.append(issueBox("error", "Errors", errors));
  }
  if ((mol.verdict === "ERROR" || mol.verdict === "MINOR") && warns.length) {
    els.issues.append(issueBox("minor", "Minor", warns));
  }
}

function currentMol() {
  return state.molecules.find((item) => item.id === state.currentId) || null;
}

function applyStyle() {
  if (!viewer) return;
  viewer.setStyle({}, STYLES[state.style]);
  viewer.removeAllLabels();
  const atoms = viewer.selectedAtoms({});
  const mol = currentMol();
  const names = (mol && mol.atom_labels) || [];
  if (state.labels) {
    atoms.forEach((atom, index) => {
      const text = names[index] || atom.elem;
      viewer.addLabel(text, {
        position: { x: atom.x, y: atom.y, z: atom.z },
        fontSize: atoms.length > 400 ? 10 : 12,
        fontColor: "#1a2421",
        backgroundOpacity: 0,
        showBackground: false,
      });
    });
  }
  els.labelNote.hidden = true;
  viewer.render();
}

function renderSpecials(mol) {
  const items = mol.special_types || [];
  els.specials.replaceChildren();
  if (!items.length) {
    els.specials.hidden = true;
    return;
  }
  const heading = document.createElement("h3");
  heading.textContent = "Special types";
  const list = document.createElement("ul");
  for (const item of items) {
    const li = document.createElement("li");
    li.textContent = `${item.label}: ${item.type}`;
    list.appendChild(li);
  }
  els.specials.append(heading, list);
  els.specials.hidden = false;
}

function showMovie(mol) {
  if (!mol.video) {
    els.movie.pause();
    els.movie.removeAttribute("src");
    els.movie.load();
    els.movieWrap.hidden = true;
    els.viewRow.classList.add("single");
    return;
  }
  const src = encodePath(mol.video);
  els.movieWrap.hidden = false;
  els.viewRow.classList.remove("single");
  els.movie.pause();
  els.movie.src = src;
  els.movie.load();
  const pending = els.movie.play();
  if (pending && typeof pending.catch === "function") pending.catch(() => {});
  requestAnimationFrame(() => {
    if (viewer) viewer.resize();
  });
}

async function showMolecule(mol) {
  const token = ++loadToken;
  els.name.textContent = mol.name;
  const list = filtered();
  const index = list.findIndex((item) => item.id === mol.id);
  els.pos.textContent = index >= 0 ? `${index + 1} of ${list.length}` : `— of ${list.length}`;
  fillProps(mol);
  renderSpecials(mol);
  showMovie(mol);
  els.download.href = encodePath(mol.file);
  els.download.setAttribute("download", mol.file.split("/").pop());
  els.status.hidden = false;
  els.status.textContent = "Loading structure…";
  if (!viewer) {
    els.status.hidden = false;
    els.status.textContent = "The 3D viewer did not load.";
    return;
  }
  try {
    const response = await fetch(encodePath(mol.file));
    if (!response.ok) throw new Error(String(response.status));
    const text = await response.text();
    if (token !== loadToken) return;
    viewer.removeAllModels();
    viewer.removeAllLabels();
    viewer.addModel(text, "sdf");
    applyStyle();
    viewer.zoomTo();
    viewer.render();
    requestAnimationFrame(() => {
      viewer.resize();
      viewer.zoomTo();
      viewer.render();
    });
    els.status.hidden = true;
  } catch (error) {
    if (token !== loadToken) return;
    els.status.hidden = false;
    els.status.textContent = "This structure could not be loaded in the viewer.";
  }
}

function scrollCardInList(card) {
  const list = els.results;
  const listRect = list.getBoundingClientRect();
  const cardRect = card.getBoundingClientRect();
  if (cardRect.top < listRect.top) {
    list.scrollTop -= listRect.top - cardRect.top;
  } else if (cardRect.bottom > listRect.bottom) {
    list.scrollTop += cardRect.bottom - listRect.bottom;
  }
}

function select(id, scrollList) {
  const mol = state.molecules.find((item) => item.id === id);
  if (!mol) return;
  state.currentId = id;
  const hash = "#" + encodeURIComponent(id);
  if (location.hash !== hash) history.replaceState(null, "", hash);
  renderList();
  if (scrollList) {
    const card = els.results.querySelector(`[data-id="${CSS.escape(id)}"]`);
    if (card) scrollCardInList(card);
  }
  showMolecule(mol);
}

function step(delta) {
  const list = filtered();
  if (!list.length) return;
  let index = list.findIndex((item) => item.id === state.currentId);
  if (index < 0) index = delta > 0 ? -1 : 0;
  const next = list[(index + delta + list.length) % list.length];
  select(next.id, true);
}

function readControls() {
  state.category = els.category.value;
  state.query = els.search.value;
  state.hasRings = els.hasRings.value;
  state.ringCount = els.ringCount.value;
  state.ringSize = els.ringSize.value;
  state.aromatic = els.aromatic.value;
  state.chiral = els.chiral.value;
  state.verdict = els.verdict.value;
  const list = filtered();
  if (!list.some((item) => item.id === state.currentId)) {
    state.currentId = list.length ? list[0].id : null;
  }
  renderList();
  if (state.currentId) showMolecule(state.molecules.find((item) => item.id === state.currentId));
  else {
    els.name.textContent = "No match";
    els.pos.textContent = "0 of 0";
    if (viewer) {
      viewer.removeAllModels();
      viewer.removeAllLabels();
      viewer.render();
    }
  }
}

function initViewer() {
  if (!window.$3Dmol) {
    els.status.hidden = false;
    els.status.textContent = "The 3D viewer did not load.";
    return;
  }
  viewer = $3Dmol.createViewer(els.viewer, {
    backgroundColor: "white",
    antialias: true,
  });
  viewer.render();
  window.addEventListener("resize", () => {
    if (viewer) viewer.resize();
  });
}

function bind() {
  for (const el of [els.category, els.hasRings, els.ringCount, els.ringSize, els.aromatic, els.chiral, els.verdict]) {
    el.addEventListener("change", readControls);
  }
  els.search.addEventListener("input", readControls);
  els.reset.addEventListener("click", () => {
    els.search.value = "";
    els.hasRings.value = "any";
    els.ringCount.value = "any";
    els.ringSize.value = "any";
    els.aromatic.value = "any";
    els.chiral.value = "any";
    els.verdict.value = "any";
    readControls();
  });
  els.prev.addEventListener("click", () => step(-1));
  els.next.addEventListener("click", () => step(1));
  document.querySelectorAll("[data-style]").forEach((button) => {
    button.addEventListener("click", () => {
      state.style = button.dataset.style;
      document.querySelectorAll("[data-style]").forEach((item) => {
        item.classList.toggle("on", item === button);
      });
      applyStyle();
    });
  });
  els.labels.addEventListener("click", () => {
    state.labels = !state.labels;
    els.labels.setAttribute("aria-pressed", state.labels ? "true" : "false");
    applyStyle();
  });
  document.addEventListener("keydown", (event) => {
    if (event.altKey || event.metaKey || event.ctrlKey) return;
    const tag = document.activeElement && document.activeElement.tagName;
    if (tag === "INPUT" || tag === "SELECT" || tag === "TEXTAREA") return;
    if (event.key === "ArrowLeft") {
      event.preventDefault();
      step(-1);
    } else if (event.key === "ArrowRight") {
      event.preventDefault();
      step(1);
    }
  });
  let startX = 0;
  let startY = 0;
  els.browse.addEventListener("touchstart", (event) => {
    if (event.touches.length !== 1) return;
    startX = event.touches[0].clientX;
    startY = event.touches[0].clientY;
  }, { passive: true });
  els.browse.addEventListener("touchend", (event) => {
    const touch = event.changedTouches[0];
    const dx = touch.clientX - startX;
    const dy = touch.clientY - startY;
    if (Math.abs(dx) > 60 && Math.abs(dx) > Math.abs(dy) * 1.5) step(dx < 0 ? 1 : -1);
  }, { passive: true });
}

async function boot() {
  initViewer();
  bind();
  try {
    const response = await fetch("molecules/index.json");
    if (!response.ok) throw new Error(String(response.status));
    const data = await response.json();
    state.molecules = data.molecules || [];
  } catch (error) {
    els.count.textContent = "The molecule index did not load.";
    els.status.textContent = "The molecule index did not load.";
    return;
  }
  let requested = null;
  if (location.hash.length > 1) {
    try {
      requested = decodeURIComponent(location.hash.slice(1));
    } catch (error) {
      requested = null;
    }
  }
  if (requested && state.molecules.some((item) => item.id === requested)) {
    state.currentId = requested;
    const mol = state.molecules.find((item) => item.id === requested);
    if (mol) els.category.value = mol.category;
    state.category = els.category.value;
  }
  readControls();
}

boot();
