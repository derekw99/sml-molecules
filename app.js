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
  aka: document.getElementById("mol-aka"),
  formula: document.getElementById("mol-formula"),
  rings: document.getElementById("mol-rings"),
  extra: document.getElementById("mol-extra"),
  cameo: document.getElementById("cameo"),
  cameoImg: document.getElementById("cameo-img"),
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
  metaRepeat: document.getElementById("meta-repeat"),
  specials: document.getElementById("specials"),
  movieWrap: document.getElementById("movie-wrap"),
  movie: document.getElementById("movie"),
  viewRow: document.querySelector(".view-row"),
  browse: document.getElementById("browse-bar"),
  fav: document.getElementById("fav"),
  slide: document.getElementById("slide"),
  slideSecs: document.getElementById("slide-secs"),
  rand: document.getElementById("rand"),
};

const FAV_KEY = "sml_favs";
let favIds = [];
let playing = false;
let slideTimer = null;
let slideGen = 0;
const sdfReady = new Map();
let preloadVideoEl = null;

let viewer = null;
let loadToken = 0;
let assetVersion = "";

function encodePath(path) {
  const encoded = String(path).split("/").map(encodeURIComponent).join("/");
  if (!assetVersion || encoded.includes("?")) return encoded;
  return encoded + "?v=" + encodeURIComponent(assetVersion);
}

async function loadAssetVersion() {
  try {
    const response = await fetch("molecules/version.json", { cache: "no-store" });
    if (!response.ok) return;
    const data = await response.json();
    const stamp = data && (data.version || data.stamp);
    if (stamp) assetVersion = String(stamp);
  } catch (error) {
    assetVersion = "";
  }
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

function parseFavs(value) {
  if (!value) return [];
  return String(value).split(",").map((item) => item.trim()).filter(Boolean);
}

function uniqueIds(ids) {
  const seen = new Set();
  const out = [];
  for (const id of ids) {
    if (id && !seen.has(id)) {
      seen.add(id);
      out.push(id);
    }
  }
  return out;
}

function favHas(id) {
  return favIds.includes(id);
}

function loadFavs() {
  try {
    favIds = uniqueIds(parseFavs(localStorage.getItem(FAV_KEY)));
  } catch (error) {
    favIds = [];
  }
}

function saveFavs() {
  try {
    localStorage.setItem(FAV_KEY, favIds.join(","));
  } catch (error) {
    /* private mode can refuse the write */
  }
}

function fillFavLabel() {
  const option = els.category.querySelector('option[value="Favorites"]');
  if (option) option.textContent = `Favorites (${favIds.length})`;
}

function pruneFavs() {
  const known = new Set(state.molecules.map((mol) => mol.id));
  const kept = favIds.filter((id) => known.has(id));
  if (kept.length !== favIds.length) {
    favIds = kept;
    saveFavs();
  }
}

const TAG_FOR_CATEGORY = { Medicines: "Med", Sugars: "Sugar", Lipids: "Lipid", Ions: "Ion" };

function matchesCategory(mol, category) {
  if (category === "All") return true;
  if (category === "Favorites") return favHas(mol.id);
  if (mol.category === category) return true;
  const tag = TAG_FOR_CATEGORY[category];
  return Boolean(tag && Array.isArray(mol.tags) && mol.tags.includes(tag));
}

function matches(mol) {
  if (!matchesCategory(mol, state.category)) return false;
  const query = state.query.trim();
  if (query) {
    const needle = query.toLowerCase();
    const nameHit = mol.name.toLowerCase().includes(needle);
    const fileHit = fileName(mol).toLowerCase().includes(needle);
    const smilesHit = (mol.smiles || "").includes(query);
    if (!nameHit && !fileHit && !smilesHit) return false;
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
    name.textContent = fileName(mol);
    const pill = document.createElement("span");
    pill.className = "pill " + verdictClass(mol.verdict);
    pill.textContent = verdictText(mol.verdict);
    button.append(name, pill);
    button.addEventListener("click", () => select(mol.id, true));
    fragment.appendChild(button);
  }
  if (!list.length) {
    const empty = document.createElement("p");
    empty.className = state.category === "Favorites" ? "empty-note" : "hint";
    if (state.category === "Favorites" && !favIds.length) {
      empty.textContent = "No favorites yet. Click the star next to the molecule name, or press F, on any molecule to save it here.";
    } else if (state.category === "Favorites") {
      empty.textContent = "None of your favorites match these filters.";
    } else {
      empty.textContent = "No molecules match.";
    }
    fragment.appendChild(empty);
  }
  els.results.appendChild(fragment);
  setSlideEnabled();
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

function linkRow(label, items) {
  const tr = document.createElement("tr");
  const th = document.createElement("th");
  th.scope = "row";
  th.textContent = label;
  const td = document.createElement("td");
  items.forEach((item, i) => {
    if (i) td.append(document.createTextNode(", "));
    td.append(link("#" + encodeURIComponent(item.id), item.name || item.id));
  });
  tr.append(th, td);
  return tr;
}

function fillProps(mol) {
  const sizes = (mol.ring_sizes || []).join(", ") || "—";
  const source = mol.properties === "rdkit" ? "from SMILES" : "from the built atoms";
  els.props.replaceChildren(
    row("Category", mol.category),
    ...(Array.isArray(mol.tags) && mol.tags.length ? [row("Tags", mol.tags.join(", "))] : []),
    ...(mol.parent ? [linkRow("Neutral form", [mol.parent])] : []),
    ...(Array.isArray(mol.ions) && mol.ions.length ? [linkRow("Ionic forms", mol.ions)] : []),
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

// H-bonds as in the SML movie and its 3D HTML viewer: bold dotted light-blue
// (#7EC8E3) line from the acceptor A to the donor hydrogen H, with a solid
// arrow head at H. mol.hbonds lists [hydrogen, acceptor] atom rows.
const HBOND_COLOR = "#7EC8E3";

function drawHbonds(mol) {
  if (!viewer) return;
  viewer.removeAllShapes();
  const pairs = (mol && mol.hbonds) || [];
  if (!pairs.length) return;
  const atoms = viewer.selectedAtoms({});
  for (const pair of pairs) {
    const H = atoms[pair[0]];
    const A = atoms[pair[1]];
    if (!H || !A) continue;
    const dx = H.x - A.x;
    const dy = H.y - A.y;
    const dz = H.z - A.z;
    const len = Math.sqrt(dx * dx + dy * dy + dz * dz);
    if (!(len > 1e-6)) continue;
    const ux = dx / len;
    const uy = dy / len;
    const uz = dz / len;
    const head = Math.min(0.32, 0.3 * len);
    const shaft = len - head;
    const n = Math.max(2, Math.round(shaft / 0.2));
    for (let k = 0; k <= n; k++) {
      const t = (shaft * k) / n;
      viewer.addSphere({
        center: { x: A.x + ux * t, y: A.y + uy * t, z: A.z + uz * t },
        radius: 0.06,
        color: HBOND_COLOR,
      });
    }
    viewer.addArrow({
      start: { x: A.x + ux * shaft, y: A.y + uy * shaft, z: A.z + uz * shaft },
      end: { x: H.x, y: H.y, z: H.z },
      radius: 0.06,
      radiusRatio: 2.6,
      mid: 0.01,
      color: HBOND_COLOR,
    });
  }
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
    li.textContent = item.desc
      ? `${item.label} — type ${item.type} (${item.desc})`
      : `${item.label} — type ${item.type}`;
    list.appendChild(li);
  }
  els.specials.append(heading, list);
  els.specials.hidden = false;
}

function updateFavButton(mol) {
  if (!mol) {
    els.fav.hidden = true;
    els.fav.setAttribute("aria-pressed", "false");
    return;
  }
  const on = favHas(mol.id);
  els.fav.hidden = false;
  els.fav.setAttribute("aria-pressed", on ? "true" : "false");
  els.fav.setAttribute("aria-label", on ? "Remove from favorites" : "Add to favorites");
  els.fav.title = on ? "Remove from favorites (F)" : "Add to favorites (F)";
}

function clearStage() {
  if (viewer) {
    viewer.removeAllModels();
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    viewer.render();
  }
  els.movie.pause();
  els.movie.removeAttribute("src");
  els.movie.load();
  els.movieWrap.hidden = true;
  els.viewRow.classList.add("single");
  els.specials.replaceChildren();
  els.specials.hidden = true;
  els.issues.replaceChildren();
  els.props.replaceChildren();
  els.smiles.textContent = "";
  els.summary.textContent = "";
  els.status.hidden = true;
  clearMetaRepeat();
}

function fileName(mol) {
  const id = mol && mol.id ? String(mol.id) : "";
  const slash = id.lastIndexOf("/");
  return slash >= 0 ? id.slice(slash + 1) : id;
}

function ringLabel(mol) {
  const count = mol.ring_count || 0;
  const sizes = (mol.ring_sizes || []).filter((size) => size).join(", ");
  const noun = count === 1 ? "ring" : "rings";
  return sizes ? `${count} ${noun} (${sizes})` : `${count} ${noun}`;
}

function fieldText(value) {
  if (Array.isArray(value)) return value.map((item) => String(item).trim()).filter(Boolean).join(", ");
  if (value == null) return "";
  return String(value).trim();
}

// Repeat NAME, AKA, $CHMP and $PHYP below the 3D graph, as plain selectable
// text, because the header above the graph can be hard to read and copy.
function fillMetaRepeat(mol) {
  const box = els.metaRepeat;
  if (!box) return;
  const rows = [["NAME", fieldText(mol.name)]];
  const aka = fieldText(mol.aka != null ? mol.aka : mol.aliases);
  if (aka) rows.push(["AKA", aka]);
  const chmp = fieldText(mol.chmp);
  if (chmp) rows.push(["$CHMP", chmp]);
  const phyp = fieldText(mol.phyp);
  if (phyp) rows.push(["$PHYP", phyp]);
  const nodes = [];
  for (const [label, value] of rows) {
    const dt = document.createElement("dt");
    dt.textContent = label;
    const dd = document.createElement("dd");
    dd.textContent = value || "\u2014";
    nodes.push(dt, dd);
  }
  box.replaceChildren(...nodes);
  box.hidden = false;
}

function clearMetaRepeat() {
  const box = els.metaRepeat;
  if (!box) return;
  box.replaceChildren();
  box.hidden = true;
}

function fillInfo(mol) {
  const aka = fieldText(mol.aka != null ? mol.aka : mol.aliases);
  els.aka.hidden = !aka;
  els.aka.textContent = aka ? `AKA ${aka}` : "";
  const formula = fieldText(mol.formula);
  els.formula.hidden = !formula;
  els.formula.textContent = formula;
  const rings = ringLabel(mol);
  els.rings.hidden = false;
  els.rings.textContent = rings;
  const phyp = fieldText(mol.phyp);
  const chmp = fieldText(mol.chmp);
  const bits = [];
  if (phyp) bits.push(`PHYP ${phyp}`);
  if (chmp) bits.push(`CHMP ${chmp}`);
  els.extra.hidden = !bits.length;
  els.extra.textContent = bits.join(" · ");
  const jpg = fieldText(mol.jpg || mol.image);
  if (jpg) {
    const src = encodePath(jpg);
    els.cameo.hidden = false;
    els.cameo.href = src;
    els.cameoImg.src = src;
    els.cameoImg.alt = `${mol.name} preview`;
  } else {
    els.cameo.hidden = true;
    els.cameo.removeAttribute("href");
    els.cameoImg.removeAttribute("src");
    els.cameoImg.alt = "";
  }
}

function clearInfo() {
  els.aka.hidden = true;
  els.aka.textContent = "";
  els.formula.hidden = true;
  els.formula.textContent = "";
  els.rings.hidden = true;
  els.rings.textContent = "";
  els.extra.hidden = true;
  els.extra.textContent = "";
  els.cameo.hidden = true;
  els.cameo.removeAttribute("href");
  els.cameoImg.removeAttribute("src");
  els.cameoImg.alt = "";
}

function showEmpty() {
  const noneSaved = state.category === "Favorites" && !favIds.length;
  els.name.textContent = noneSaved ? "No favorites yet" : "No match";
  els.pos.textContent = "0 / 0";
  clearInfo();
  updateFavButton(null);
  clearStage();
}

function slideMs() {
  const value = parseInt(els.slideSecs.value, 10);
  return (value > 0 ? value : 15) * 1000;
}

function clearSlideTimer() {
  if (slideTimer) {
    clearTimeout(slideTimer);
    slideTimer = null;
  }
}

function categoryOrder() {
  return Array.from(els.category.options, (option) => option.value);
}

function listForCategory(category) {
  const previous = state.category;
  state.category = category;
  const list = filtered();
  state.category = previous;
  return list;
}

function nextSlideTarget() {
  const order = categoryOrder();
  let start = order.indexOf(state.category);
  if (start < 0) start = 0;
  const list = filtered();
  const index = list.findIndex((item) => item.id === state.currentId);
  if (list.length && index < list.length - 1) {
    return { category: state.category, id: list[index < 0 ? 0 : index + 1].id };
  }
  for (let step = 1; step <= order.length; step += 1) {
    const category = order[(start + step) % order.length];
    const nextList = listForCategory(category);
    if (nextList.length) return { category, id: nextList[0].id };
  }
  return null;
}

function setSlideEnabled() {
  els.slide.disabled = !nextSlideTarget();
  els.rand.disabled = filtered().length < 1;
}

function randomMolecule() {
  const list = filtered();
  if (list.length <= 1) return;
  const index = list.findIndex((item) => item.id === state.currentId);
  let next = index;
  while (next === index) next = Math.floor(Math.random() * list.length);
  select(list[next].id, true);
}

function scheduleAdvance() {
  clearSlideTimer();
  if (!playing || document.hidden) return;
  if (!nextSlideTarget()) return;
  slideTimer = setTimeout(advanceSlide, slideMs());
}

function bumpTimer() {
  slideGen += 1;
  scheduleAdvance();
}

function setPlaying(on) {
  playing = !!on;
  els.slide.setAttribute("aria-pressed", playing ? "true" : "false");
  els.slide.classList.toggle("is-playing", playing);
  els.slide.textContent = playing ? "❚❚ Pause" : "▶ Slideshow";
  clearSlideTimer();
  if (playing) scheduleAdvance();
}

function toggleSlide() {
  if (!playing && !nextSlideTarget()) return;
  setPlaying(!playing);
}

function preloadVideo(src) {
  return new Promise((resolve) => {
    if (!preloadVideoEl) {
      preloadVideoEl = document.createElement("video");
      preloadVideoEl.muted = true;
      preloadVideoEl.preload = "auto";
      preloadVideoEl.playsInline = true;
    }
    let settled = false;
    const done = () => {
      if (settled) return;
      settled = true;
      resolve();
    };
    preloadVideoEl.addEventListener("loadeddata", done, { once: true });
    preloadVideoEl.addEventListener("error", done, { once: true });
    if (preloadVideoEl.getAttribute("src") !== src) {
      preloadVideoEl.src = src;
      preloadVideoEl.load();
    } else if (preloadVideoEl.readyState >= 2) {
      done();
      return;
    }
    setTimeout(done, 8000);
  });
}

async function prefetchMol(mol) {
  const jobs = [];
  if (mol.file && !sdfReady.has(mol.id)) {
    jobs.push(fetch(encodePath(mol.file)).then(async (response) => {
      if (!response.ok) return;
      sdfReady.set(mol.id, await response.text());
    }).catch(() => {}));
  }
  if (mol.video) jobs.push(preloadVideo(encodePath(mol.video)));
  await Promise.race([
    Promise.all(jobs),
    new Promise((resolve) => setTimeout(resolve, 8000)),
  ]);
}

async function advanceSlide() {
  slideTimer = null;
  if (!playing || document.hidden) return;
  const target = nextSlideTarget();
  if (!target) return;
  const mol = state.molecules.find((item) => item.id === target.id);
  if (!mol) return;
  const gen = ++slideGen;
  await prefetchMol(mol);
  if (gen !== slideGen || !playing || document.hidden) return;
  if (target.category !== state.category) {
    state.category = target.category;
    els.category.value = target.category;
  }
  select(target.id, true);
}

function toggleFav() {
  const mol = currentMol();
  if (!mol) return;
  const index = filtered().findIndex((item) => item.id === mol.id);
  if (favHas(mol.id)) favIds = favIds.filter((id) => id !== mol.id);
  else favIds.push(mol.id);
  saveFavs();
  fillFavLabel();
  if (state.category === "Favorites") {
    const nextList = filtered();
    if (!nextList.length) {
      state.currentId = null;
      renderList();
      showEmpty();
      bumpTimer();
      return;
    }
    const next = nextList[Math.min(Math.max(index, 0), nextList.length - 1)];
    select(next.id, true);
    return;
  }
  updateFavButton(mol);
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
  els.pos.textContent = index >= 0 ? `${index + 1} / ${list.length}` : `— / ${list.length}`;
  fillInfo(mol);
  fillMetaRepeat(mol);
  fillMolReactions(mol);
  fillProps(mol);
  renderSpecials(mol);
  showMovie(mol);
  els.download.href = encodePath(mol.file);
  els.download.setAttribute("download", mol.file.split("/").pop());
  updateFavButton(mol);
  els.status.hidden = false;
  els.status.textContent = "Loading structure…";
  if (!viewer) {
    els.status.hidden = false;
    els.status.textContent = "The 3D viewer did not load.";
    return;
  }
  try {
    let text = sdfReady.get(mol.id);
    if (!text) {
      const response = await fetch(encodePath(mol.file));
      if (!response.ok) throw new Error(String(response.status));
      text = await response.text();
      sdfReady.set(mol.id, text);
    }
    if (token !== loadToken) return;
    viewer.removeAllModels();
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    viewer.addModel(text, "sdf");
    applyStyle();
    drawHbonds(mol);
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
  bumpTimer();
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
  else showEmpty();
  bumpTimer();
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
  els.fav.addEventListener("click", (event) => {
    event.preventDefault();
    event.stopPropagation();
    toggleFav();
  });
  els.rand.addEventListener("click", (event) => {
    event.preventDefault();
    event.stopPropagation();
    randomMolecule();
  });
  els.slide.addEventListener("click", (event) => {
    event.preventDefault();
    event.stopPropagation();
    toggleSlide();
  });
  els.slideSecs.addEventListener("change", () => {
    if (playing) bumpTimer();
  });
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
    if (rxnState.view) return;
    const tag = document.activeElement && document.activeElement.tagName;
    if (tag === "INPUT" || tag === "SELECT" || tag === "TEXTAREA") return;
    if (event.key === "ArrowLeft") {
      event.preventDefault();
      step(-1);
    } else if (event.key === "ArrowRight") {
      event.preventDefault();
      step(1);
    } else if (event.key === "r" || event.key === "R") {
      event.preventDefault();
      randomMolecule();
    } else if (event.key === "f" || event.key === "F") {
      event.preventDefault();
      toggleFav();
    } else if (event.key === " " || event.key === "Spacebar") {
      if (tag === "BUTTON") return;
      event.preventDefault();
      toggleSlide();
    }
  });
  document.addEventListener("visibilitychange", () => {
    if (document.hidden) clearSlideTimer();
    else if (playing) scheduleAdvance();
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
  loadFavs();
  fillFavLabel();
  initViewer();
  bind();
  await loadAssetVersion();
  try {
    const indexUrl = assetVersion ? encodePath("molecules/index.json") : "molecules/index.json";
    const response = await fetch(indexUrl, assetVersion ? undefined : { cache: "no-store" });
    if (!response.ok) throw new Error(String(response.status));
    const data = await response.json();
    state.molecules = data.molecules || [];
    pruneFavs();
    fillFavLabel();
  } catch (error) {
    els.count.textContent = "The molecule index did not load.";
    els.status.textContent = "The molecule index did not load.";
    installReactionRouting();
    routeFromHash();
    return;
  }
  installReactionRouting();
  const reactionStart = !!reactionRoute(currentHash());
  let requested = null;
  if (location.hash.length > 1 && !reactionStart) {
    try {
      requested = decodeURIComponent(location.hash.slice(1));
    } catch (error) {
      requested = null;
    }
  }
  // Ids published before the 2026-12-30 layout change (data/, ATP/, and the
  // units that moved from protein/, dna/, rna/ into mol/) are mapped to the
  // current id by molecules/redirects.json.
  if (requested && !state.molecules.some((item) => item.id === requested)) {
    try {
      const redirectUrl = assetVersion ? encodePath("molecules/redirects.json") : "molecules/redirects.json";
      const response = await fetch(redirectUrl, assetVersion ? undefined : { cache: "no-store" });
      if (response.ok) {
        const table = (await response.json()).redirects || {};
        if (table[requested]) requested = table[requested];
      }
    } catch (error) {
      // Without the table an old id simply falls back to the default molecule.
    }
  }
  if (requested && state.molecules.some((item) => item.id === requested)) {
    state.currentId = requested;
    const mol = state.molecules.find((item) => item.id === requested);
    if (mol) els.category.value = mol.category;
    state.category = els.category.value;
  }
  const initialRoute = reactionRoute(currentHash());
  if (initialRoute && (initialRoute.kind === "landing" || initialRoute.kind === "browse")) {
    routeFromHash();
    return;
  }
  setReactionMode(false);
  readControls();
  if (reactionStart) routeFromHash();
  updateMainNav();
}

boot();

// ---------------------------------------------------------------------------
// Reactions. molecules/reactions.json lists every exported reaction and maps
// each molecule id to the reactions it takes part in. Each reaction has
// molecules/reactions/<id>.json. Routes: #reactions (index) and
// #react/<id> (one reaction). Molecule routes are unchanged.
// ---------------------------------------------------------------------------
const rxnState = { index: null, indexPromise: null, details: new Map(), token: 0, view: null };
let rxnView = null;
let molReactionsBox = null;

function molHash(id) {
  return "#" + encodeURIComponent(id);
}

function rxnHash(id) {
  return "#react/" + String(id).split("/").map(encodeURIComponent).join("/");
}

function currentHash() {
  if (location.hash.length <= 1) return "";
  try {
    return decodeURIComponent(location.hash.slice(1));
  } catch (error) {
    return location.hash.slice(1);
  }
}

const browseCategories = ["All", "CHOPNS", "Medicines", "Clusters", "ATP", "Proteins", "RNA", "DNA", "Lipids", "Sugars", "Ions", "Favorites"];

function browseCategory(value) {
  const v = value.toLowerCase();
  if (v === "lipid" || v === "lipids") return "Lipids";
  if (v === "ion" || v === "ions") return "Ions";
  return browseCategories.find((category) => category.toLowerCase() === v) || "All";
}

function reactionRoute(hash) {
  if (hash === "" || hash === "home" || hash === "home/") return { kind: "landing" };
  if (hash === "browse" || hash === "browse/") return { kind: "browse", category: "All" };
  if (hash.startsWith("browse/")) return { kind: "browse", category: browseCategory(hash.slice(7).split("/")[0]) };
  if (hash === "reactions" || hash === "reactions/") return { kind: "index" };
  if (hash === "biochains" || hash === "biochains/") return { kind: "biochains" };
  if (hash === "biochains/summary" || hash === "biochains/summary/") return { kind: "biochain-summary" };
  if (hash.startsWith("react/")) return { kind: "reaction", id: hash.slice(6).replace(/\/+$/, "") };
  return null;
}

function versioned(path) {
  return assetVersion ? encodePath(path) : path;
}

async function loadReactionIndex() {
  if (rxnState.index) return rxnState.index;
  if (!rxnState.indexPromise) {
    rxnState.indexPromise = fetch(versioned("molecules/reactions.json"), assetVersion ? undefined : { cache: "no-store" })
      .then((response) => (response.ok ? response.json() : null))
      .then((data) => {
        rxnState.index = data;
        return data;
      })
      .catch(() => null);
  }
  return rxnState.indexPromise;
}

async function loadReaction(id) {
  if (rxnState.details.has(id)) return rxnState.details.get(id);
  const path = "molecules/reactions/" + id.split("/").map(encodeURIComponent).join("/") + ".json";
  try {
    const response = await fetch(versioned(path));
    if (!response.ok) return null;
    const data = await response.json();
    rxnState.details.set(id, data);
    return data;
  } catch (error) {
    return null;
  }
}

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text != null) node.textContent = text;
  return node;
}

function link(href, text, className) {
  const a = el("a", className, text);
  a.href = href;
  return a;
}

function coeffText(c) {
  if (c == null) return "";
  const n = Number(c);
  if (Math.abs(n - 1) < 1e-9) return "";
  return (Math.abs(n - Math.round(n)) < 1e-9 ? String(Math.round(n)) : String(n)) + " ";
}

function speciesNode(s) {
  const span = el("span", "rxn-species");
  const c = coeffText(s.coefficient);
  if (c) span.append(document.createTextNode(c));
  if (s.electron) {
    span.append(document.createTextNode("e\u207b"));
  } else if (s.id) {
    const a = link(molHash(s.id), s.text);
    if (s.name && s.name !== s.text) a.title = s.name;
    span.append(a);
  } else {
    const t = el("span", "rxn-plain", s.text);
    if (s.atom) t.title = "Single atom (database entry, no structure page)";
    span.append(t);
  }
  return span;
}

function equationNode(species) {
  const p = el("p", "rxn-equation");
  const side = (role) => (species || []).filter((s) => s.role === role);
  const write = (list) => {
    if (!list.length) {
      p.append(document.createTextNode("(nothing)"));
      return;
    }
    list.forEach((s, i) => {
      if (i) p.append(document.createTextNode(" + "));
      p.append(speciesNode(s));
    });
  };
  write(side("reactant"));
  p.append(el("span", "rxn-arrow", " \u2192 "));
  write(side("product"));
  return p;
}

function fmtEnergy(v) {
  if (v == null) return "not available";
  const n = Number(v);
  return (n > 0 ? "+" : "") + n.toFixed(3);
}

function fmtElectrons(v) {
  const n = Number(v || 0);
  if (!n) return "0";
  const a = Math.abs(n);
  const t = Math.abs(a - Math.round(a)) < 1e-9 ? String(Math.round(a)) : String(a);
  return (n < 0 ? "\u2212" : "+") + t + (n < 0 ? " (released)" : " (absorbed)");
}

function energyTable(rec) {
  const table = el("table", "rxn-table rxn-energy");
  const body = document.createElement("tbody");
  const rowOf = (label, value, note) => {
    const tr = document.createElement("tr");
    tr.append(el("th", null, label));
    const td = el("td", null, value);
    if (note) td.append(el("span", "rxn-note", " " + note));
    tr.append(td);
    body.append(tr);
  };
  const composite = rec.kind === "composite";
  let lit = fmtEnergy(rec.energy_chg);
  if (rec.energy_chg == null && rec.energy_chg_partial != null) lit = "partial " + fmtEnergy(rec.energy_chg_partial);
  rowOf(composite ? "Literature \u0394H, sum of steps (kJ/mol)" : "Literature \u0394H\u00b0 (kJ/mol)", lit, rec.energy_chg_note);
  let calc = fmtEnergy(rec.energy_calc);
  if (rec.energy_calc_partial) calc = "partial " + calc;
  rowOf(composite ? "SML EnergyCalc, sum of steps (kJ/mol)" : "SML EnergyCalc (kJ/mol)", calc, composite ? null : rec.energy_calc_note);
  const form = composite ? null : rec.energy_form || "heat";
  if (composite) {
    const byForm = rec.nonheat_by_form || {};
    const forms = Object.keys(byForm);
    if (forms.length) {
      for (const f of forms) rowOf("Non-heat energy, " + f + " (kJ/mol)", fmtEnergy(byForm[f]));
    } else {
      rowOf("Non-heat energy (kJ/mol)", fmtEnergy(rec.energy_nonheat == null ? 0 : rec.energy_nonheat));
    }
  } else {
    let label = "Non-heat energy (kJ/mol)";
    if (form !== "heat") label = "Non-heat energy, " + form + " (kJ/mol)";
    const value = form === "heat" && rec.energy_nonheat == null ? "0.000" : fmtEnergy(rec.energy_nonheat == null ? 0 : rec.energy_nonheat);
    rowOf(label, value, rec.energy_nonheat_origin ? rec.energy_nonheat_origin.replace(/^derived: /, "") : null);
    rowOf("Energy form", form);
    const fp = rec.form_parameters || {};
    if (fp.wavelength_nm != null) rowOf("Wavelength", fp.wavelength_nm + " nm");
    if (fp.photons != null) rowOf("Photons per reaction", String(fp.photons));
    if (fp.photon_kj != null) rowOf("Energy per mole of photons (kJ/mol)", Number(fp.photon_kj).toFixed(3));
    if (fp.quantum_yield != null && fp.quantum_yield !== 1) rowOf("Quantum yield", String(fp.quantum_yield));
    if (fp.threshold_kj != null) rowOf("Threshold energy (kJ/mol)", Number(fp.threshold_kj).toFixed(3));
    if (fp.potential_V != null) rowOf(fp.potential_kind === "electrode" ? "Electrode potential E\u00b0 (V)" : "Cell potential E (V)", String(fp.potential_V));
    if (fp.n != null && form === "electric") rowOf("Electrons transferred, n", String(fp.n));
  }
  if (rec.energy_g != null || rec.energy_g_note) {
    rowOf("\u0394G\u00b0\u2032 (kJ/mol)", fmtEnergy(rec.energy_g), rec.energy_g_note);
  }
  rowOf("Electrons", fmtElectrons(rec.electrons));
  if (rec.phase) rowOf("Phase", rec.phase);
  if (rec.location) rowOf("Location", rec.location);
  if (rec.balanced != null) rowOf("Atom and charge balance", rec.balanced ? "balanced" : "not balanced");
  table.append(body);
  return table;
}

function stepTable(rec) {
  const table = el("table", "rxn-table rxn-steps");
  const head = document.createElement("thead");
  const hr = document.createElement("tr");
  for (const h of ["Step", "Reaction", "\u00d7", "Phase", "Location", "SML EnergyCalc", "Non-heat", "Electrons"]) {
    hr.append(el("th", null, h));
  }
  head.append(hr);
  const body = document.createElement("tbody");
  for (const st of rec.steps || []) {
    const tr = document.createElement("tr");
    tr.append(el("td", null, String(st.index)));
    const td = el("td");
    td.append(link(rxnHash(st.id), st.title));
    if (st.kind === "composite") td.append(el("span", "rxn-tag", " composite"));
    else if (st.energy_form && st.energy_form !== "heat") td.append(el("span", "rxn-tag", " " + st.energy_form));
    tr.append(td);
    tr.append(el("td", "num", coeffText(st.multiplier).trim() || "1"));
    tr.append(el("td", null, st.phase || ""));
    tr.append(el("td", null, st.location || ""));
    tr.append(el("td", "num", st.energy_calc == null ? "n/a" : fmtEnergy(st.energy_calc) + (st.energy_calc_partial ? "*" : "")));
    tr.append(el("td", "num", st.energy_nonheat == null ? "n/a" : Number(st.energy_nonheat).toFixed(3)));
    tr.append(el("td", "num", Number(st.electrons || 0) ? fmtElectrons(st.electrons).split(" ")[0] : "0"));
    body.append(tr);
  }
  table.append(head, body);
  const wrap = el("div", "rxn-scroll");
  wrap.append(table);
  const note = el("p", "rxn-note", "Energies are per step as written; the totals multiply each step by its count (\u00d7).");
  const box = el("div");
  box.append(wrap, note);
  return box;
}

function subtotalTable(title, rows) {
  const box = el("div", "rxn-subtotal");
  box.append(el("h4", null, title));
  const table = el("table", "rxn-table");
  const head = document.createElement("thead");
  const hr = document.createElement("tr");
  for (const h of [title.replace("Subtotals by ", ""), "Steps", "Literature \u0394H", "SML EnergyCalc", "Non-heat", "Electrons"]) hr.append(el("th", null, h));
  head.append(hr);
  const body = document.createElement("tbody");
  let partial = false;
  for (const r of rows) {
    const tr = document.createElement("tr");
    tr.append(el("td", null, r.group));
    tr.append(el("td", "num", String(r.steps)));
    tr.append(el("td", "num", r.energy_chg == null ? "n/a" : fmtEnergy(r.energy_chg) + (r.energy_chg_partial ? "*" : "")));
    tr.append(el("td", "num", r.energy_calc == null ? "n/a" : fmtEnergy(r.energy_calc) + (r.energy_calc_partial ? "*" : "")));
    tr.append(el("td", "num", r.energy_nonheat == null ? "n/a" : Number(r.energy_nonheat).toFixed(3)));
    tr.append(el("td", "num", Number(r.electrons || 0) ? fmtElectrons(r.electrons).split(" ")[0] : "0"));
    if (r.energy_chg_partial || r.energy_calc_partial) partial = true;
    body.append(tr);
  }
  table.append(head, body);
  box.append(table);
  if (partial) box.append(el("p", "rxn-note", "* partial: at least one step in this group has no value."));
  return box;
}

function ensureReactionView() {
  if (rxnView) return rxnView;
  rxnView = el("main", "rxn-view");
  rxnView.id = "reaction-view";
  rxnView.hidden = true;
  const layout = document.querySelector("main.layout");
  layout.parentNode.insertBefore(rxnView, layout.nextSibling);
  return rxnView;
}

function setReactionMode(on) {
  const layout = document.querySelector("main.layout");
  const view = ensureReactionView();
  layout.hidden = on;
  view.hidden = !on;
  const landing = document.getElementById("landing");
  if (landing) landing.hidden = true;
  if (on) {
    if (playing) setPlaying(false);
    els.movie.pause();
  }
}

function navLine(extra) {
  const p = el("p", "rxn-nav");
  p.append(link("#browse", "\u2190 Molecules"));
  p.append(document.createTextNode(" \u00b7 "));
  p.append(link("#reactions", "All reactions"));
  if (extra) {
    p.append(document.createTextNode(" \u00b7 "));
    p.append(extra);
  }
  return p;
}

function reactionSignNote() {
  return el("p", "rxn-sign", "Energies are the changes from reactants to products, in kJ/mol: a positive value means energy is absorbed (endothermic, e.g. photosynthesis +2882) and a negative value means energy is released (exothermic), and EnergyNonHeat follows the same sign rule.");
}

async function showReactionIndex() {
  const token = ++rxnState.token;
  setReactionMode(true);
  const view = rxnView;
  view.replaceChildren(navLine(), el("h2", "rxn-title", "Reactions"), reactionSignNote());
  document.title = "Reactions \u00b7 SML Molecules";
  const index = await loadReactionIndex();
  if (token !== rxnState.token) return;
  if (!index) {
    view.append(el("p", null, "The reaction index did not load."));
    return;
  }
  const list = index.reactions || [];
  view.append(el("p", "rxn-note", list.length + " reactions exported from the SML reaction files. Composite reactions are made of steps."));
  const composites = list.filter((r) => r.kind === "composite");
  const singles = list.filter((r) => r.kind !== "composite");
  const eqText = (r) => (r.equation || "").replace("->", "\u2192").replace(/e-(?=\s|$| \+)/g, "e\u207b");
  function indexTable(rows, withType) {
    const table = el("table", "rxn-table rxn-index");
    const head = document.createElement("thead");
    const hr = document.createElement("tr");
    for (const h of withType ? ["Reaction", "Equation", "Type", "Group"] : ["Reaction", "Equation", "Group"]) hr.append(el("th", null, h));
    head.append(hr);
    table.append(head);
    const body = document.createElement("tbody");
    for (const r of rows) {
      const tr = document.createElement("tr");
      const td = el("td");
      td.append(link(rxnHash(r.id), r.title));
      tr.append(td);
      tr.append(el("td", "rxn-eq-cell", eqText(r)));
      if (withType) tr.append(el("td", null, r.energy_form || "heat"));
      tr.append(el("td", null, r.group || ""));
      body.append(tr);
    }
    table.append(body);
    const wrap = el("div", "rxn-scroll");
    wrap.append(table);
    return wrap;
  }
  if (composites.length) {
    view.append(el("h3", "rxn-subtitle", "Composite reactions (" + composites.length + ")"));
    view.append(el("p", "rxn-note", "Each composite is built from sub-steps; its steps are listed with it and stay in the single-step list below."));
    const ctable = el("table", "rxn-table rxn-index rxn-composites");
    const chead = document.createElement("thead");
    const chr = document.createElement("tr");
    for (const h of ["Composite reaction", "Net equation", "Steps", "Group"]) chr.append(el("th", null, h));
    chead.append(chr);
    ctable.append(chead);
    const cbody = document.createElement("tbody");
    for (const r of composites) {
      const tr = document.createElement("tr");
      const td = el("td");
      td.append(link(rxnHash(r.id), r.title));
      tr.append(td);
      tr.append(el("td", "rxn-eq-cell", eqText(r)));
      const std = el("td", "rxn-step-links");
      const ol = el("ol", "rxn-step-list");
      for (const st of r.steps || []) {
        const li = el("li");
        li.append(link(rxnHash(st.id), st.title));
        const mult = Number(st.multiplier || 1);
        if (mult !== 1) li.append(el("span", "rxn-mult", " \u00d7 " + coeffText(mult).trim()));
        if (st.kind === "composite") li.append(el("span", "rxn-tag", " composite"));
        ol.append(li);
      }
      if (!(r.steps || []).length) std.append(link(rxnHash(r.id), "see steps"));
      std.append(ol);
      tr.append(std);
      tr.append(el("td", null, r.group || ""));
      cbody.append(tr);
    }
    ctable.append(cbody);
    const cwrap = el("div", "rxn-scroll");
    cwrap.append(ctable);
    view.append(cwrap);
  }
  view.append(el("h3", "rxn-subtitle", "Single-step reactions (" + singles.length + ")"));
  view.append(indexTable(singles, true));
  window.scrollTo(0, 0);
}

function showBioChains() {
  ++rxnState.token;
  setReactionMode(true);
  const view = rxnView;
  document.title = "BioChains · SML Molecules";
  const nav = el("p", "rxn-nav");
  nav.append(link("#browse", "← Molecules"));
  const groups = [["protein", "Proteins"], ["dna", "DNA"], ["rna", "RNA"], ["med", "Medicines (macromolecules)"]];
  const lists = groups.map(([dir]) => state.molecules.filter((m) => m.directory === dir));
  const total = lists.reduce((n, list) => n + list.length, 0);
  const fragments = [nav, el("h2", "rxn-title", "BioChains"),
    el("p", "rxn-note", total + " proteins, DNA, RNA and macromolecule medicine chains exported from SML.")];
  const summary = el("p", "bio-summary-link");
  summary.append(link("#biochains/summary", "BioChains Summary →"),
    el("span", null, "How OPT=0 and OPT=1 build chains, diagrams and 3D views of backbone torsions, and evaluation figures."));
  fragments.push(summary);
  groups.forEach(([dir, title], i) => {
    const list = lists[i];
    const section = el("section", "bio-section");
    section.dataset.directory = dir;
    section.append(el("h3", null, title + " (" + list.length + ")"));
    const table = el("table", "rxn-table rxn-index bio-table");
    const head = document.createElement("thead");
    const hr = document.createElement("tr");
    for (const h of ["Name", "Atoms", "Eval", "Eval summary"]) {
      const th = el("th", null, h);
      th.scope = "col";
      hr.append(th);
    }
    head.append(hr);
    table.append(head);
    const body = document.createElement("tbody");
    for (const m of list) {
      const tr = document.createElement("tr");
      const name = el("td");
      name.append(link(molHash(m.id), m.name || fileName(m)));
      if (m.name && m.name !== fileName(m)) {
        name.append(document.createElement("br"), el("span", "rxn-tag", fileName(m)));
      }
      const verdict = el("td");
      verdict.append(el("span", "pill " + verdictClass(m.verdict), verdictText(m.verdict)));
      tr.append(name,
        el("td", "num", m.atom_count != null ? String(m.atom_count) : "—"),
        verdict,
        el("td", null, m.eval_summary || "—"));
      body.append(tr);
    }
    table.append(body);
    const wrap = el("div", "rxn-scroll");
    wrap.append(table);
    section.append(wrap);
    fragments.push(section);
  });
  view.replaceChildren(...fragments);
  window.scrollTo(0, 0);
}

async function showReaction(id) {
  const token = ++rxnState.token;
  setReactionMode(true);
  const view = rxnView;
  view.replaceChildren(navLine(), reactionSignNote(), el("p", "rxn-note", "Loading reaction\u2026"));
  const rec = await loadReaction(id);
  if (token !== rxnState.token) return;
  if (!rec) {
    view.replaceChildren(navLine(), el("h2", "rxn-title", "Reaction not found"), reactionSignNote(), el("p", null, "No reaction named " + id + " is published."));
    return;
  }
  document.title = rec.title + " \u00b7 SML Molecules";
  const nodes = [navLine()];
  nodes.push(el("h2", "rxn-title", rec.title));
  nodes.push(reactionSignNote());
  if (rec.description && rec.description.toLowerCase() !== String(rec.title).toLowerCase()) {
    nodes.push(el("p", "rxn-desc", rec.description));
  }
  const kindBits = [rec.kind === "composite" ? "Composite reaction" : "Reaction"];
  if (rec.kind !== "composite" && rec.energy_form && rec.energy_form !== "heat") kindBits.push("energy form: " + rec.energy_form);
  nodes.push(el("p", "rxn-kind", kindBits.join(" \u00b7 ")));
  if (rec.kind === "composite") {
    nodes.push(el("h3", null, "Net reaction"));
    nodes.push(equationNode(rec.net_species));
    nodes.push(el("h3", null, "Totals"));
    nodes.push(energyTable(rec));
    nodes.push(el("h3", null, "Steps"));
    nodes.push(stepTable(rec));
    const subs = rec.subtotals || {};
    if (subs.phase) nodes.push(subtotalTable("Subtotals by phase", subs.phase));
    if (subs.location) nodes.push(subtotalTable("Subtotals by location", subs.location));
  } else {
    nodes.push(equationNode(rec.species));
    const others = (rec.species || []).filter((s) => s.role !== "reactant" && s.role !== "product");
    if (others.length) {
      const p = el("p", "rxn-others");
      others.forEach((s, i) => {
        if (i) p.append(document.createTextNode("; "));
        p.append(document.createTextNode(s.role + ": "));
        p.append(speciesNode(s));
      });
      nodes.push(p);
    }
    nodes.push(el("h3", null, "Energies"));
    nodes.push(energyTable(rec));
  }
  if (rec.used_in && rec.used_in.length) {
    const p = el("p", "rxn-used");
    p.append(document.createTextNode("Step in: "));
    rec.used_in.forEach((u, i) => {
      if (i) p.append(document.createTextNode(", "));
      p.append(link(rxnHash(u.id), u.title));
    });
    nodes.push(p);
  }
  view.replaceChildren(...nodes);
  window.scrollTo(0, 0);
}

function ensureMolReactionsBox() {
  if (molReactionsBox) return molReactionsBox;
  molReactionsBox = el("section", "mol-reactions");
  molReactionsBox.id = "mol-reactions";
  molReactionsBox.hidden = true;
  molReactionsBox.setAttribute("aria-label", "Reactions");
  const anchor = els.metaRepeat;
  anchor.parentNode.insertBefore(molReactionsBox, anchor.nextSibling);
  return molReactionsBox;
}

async function fillMolReactions(mol) {
  const box = ensureMolReactionsBox();
  box.hidden = true;
  box.replaceChildren();
  const index = await loadReactionIndex();
  if (!index || state.currentId !== mol.id || rxnState.view) return;
  const list = (index.by_molecule || {})[mol.id] || [];
  if (!list.length) return;
  box.append(el("h3", "mol-reactions-title", "Reactions"));
  const ul = el("ul", "mol-reactions-list");
  for (const r of list) {
    const li = document.createElement("li");
    li.append(link(rxnHash(r.id), r.title));
    if (r.via === "steps") li.append(el("span", "rxn-tag", " composite, via its steps"));
    else if (r.kind === "composite") li.append(el("span", "rxn-tag", " composite"));
    ul.append(li);
  }
  box.append(ul);
  box.hidden = false;
}

const biochainCategories = ["ATP", "Proteins", "RNA", "DNA", "Lipids", "Sugars", "Medicines"];

function updateMainNav() {
  const hash = currentHash();
  document.querySelectorAll("nav.credit a").forEach((a) => {
    const target = a.getAttribute("href");
    const active = (target === "#" && (hash === "" || hash === "home" || hash === "home/")) ||
      (target === "#reactions" && (hash === "reactions" || hash === "reactions/" || hash.startsWith("react/"))) ||
      (target === "#biochains" && (hash === "biochains" || hash.startsWith("biochains/")));
    if (active) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  });
}

async function showLanding() {
  ++rxnState.token;
  setReactionMode(true);
  rxnView.hidden = true;
  const landing = document.getElementById("landing");
  landing.hidden = false;
  document.title = "SML Molecules";
  const count = (category) => state.molecules.filter((m) => matchesCategory(m, category)).length;
  const exactCount = (category) => state.molecules.filter((m) => m.category === category).length;
  const molecules = (n) => n + (n === 1 ? " molecule" : " molecules");
  landing.querySelectorAll("[data-count]").forEach((node) => {
    const category = node.dataset.count;
    if (category === "All") node.textContent = String(state.molecules.length);
    else if (category === "Biochains") {
      node.textContent = molecules(state.molecules.filter((m) => biochainCategories.includes(m.category)).length);
    } else if (category.startsWith("Biochain:")) {
      node.textContent = molecules(exactCount(category.slice(9)));
    } else if (category !== "Reactions") node.textContent = molecules(count(category));
  });
  window.scrollTo(0, 0);
  const reactions = await loadReactionIndex();
  const node = landing.querySelector('[data-count="Reactions"]');
  if (reactions) {
    const n = (reactions.reactions || []).length;
    node.textContent = n + (n === 1 ? " reaction" : " reactions");
  } else node.textContent = "";
}

function resetBrowseControls(category) {
  els.category.value = category;
  els.search.value = "";
  els.hasRings.value = "any";
  els.ringCount.value = "any";
  els.ringSize.value = "any";
  els.aromatic.value = "any";
  els.chiral.value = "any";
  els.verdict.value = "any";
}

function showBrowse(category) {
  ++rxnState.token;
  rxnState.view = null;
  setReactionMode(false);
  resetBrowseControls(category);
  document.title = (category === "All" ? "Browse molecules" : (category === "Lipids" ? "Lipid" : category)) + " · SML Molecules";
  readControls();
  if (viewer) {
    requestAnimationFrame(() => {
      if (!document.querySelector("main.layout").hidden) {
        viewer.resize();
        viewer.zoomTo();
        viewer.render();
      }
    });
  }
  window.scrollTo(0, 0);
}

function routeFromHash() {
  stopBioSummary();
  updateMainNav();
  const route = reactionRoute(currentHash());
  if (route && route.kind === "browse") {
    showBrowse(route.category);
    return true;
  }
  if (route && route.kind === "landing") {
    rxnState.view = route;
    showLanding();
    return true;
  }
  if (route) {
    rxnState.view = route;
    if (route.kind === "index") showReactionIndex();
    else if (route.kind === "biochains") showBioChains();
    else if (route.kind === "biochain-summary") showBioChainSummary();
    else showReaction(route.id);
    return true;
  }
  const wasReaction = !!rxnState.view;
  rxnState.view = null;
  rxnState.token++;
  setReactionMode(false);
  document.title = "SML Molecules";
  return wasReaction ? "left" : false;
}

async function showMoleculeFromHash() {
  let requested = currentHash() || null;
  if (requested && !state.molecules.some((item) => item.id === requested)) {
    try {
      const response = await fetch(versioned("molecules/redirects.json"), assetVersion ? undefined : { cache: "no-store" });
      if (response.ok) {
        const table = (await response.json()).redirects || {};
        if (table[requested]) requested = table[requested];
      }
    } catch (error) {
      // fall back to the current molecule
    }
  }
  if (requested && state.molecules.some((item) => item.id === requested)) {
    const mol = state.molecules.find((item) => item.id === requested);
    if (!filtered().some((item) => item.id === requested)) {
      resetBrowseControls(mol.category);
      state.category = mol.category;
      readControls();
    }
    if (requested !== state.currentId) select(requested, true);
    else showMolecule(mol);
  } else if (state.currentId) {
    select(state.currentId, false);
  }
}

function installReactionRouting() {
  window.addEventListener("hashchange", () => {
    const result = routeFromHash();
    if (result === true) return;
    showMoleculeFromHash();
  });
  // Choosing a molecule while a reaction page is open returns to the browser.
  els.results.addEventListener("click", () => {
    if (rxnState.view) {
      stopBioSummary();
      rxnState.view = null;
      setReactionMode(false);
    }
  });
}
