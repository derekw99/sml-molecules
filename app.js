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

function matches(mol) {
  if (state.category === "Favorites") {
    if (!favHas(mol.id)) return false;
  } else if (state.category !== "All" && mol.category !== state.category) return false;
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
    li.textContent = `${item.label}: ${item.type}`;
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
  readControls();
}

boot();
