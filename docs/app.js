"use strict";

const DATA = "data/";

let aliases     = {};  // alias_lower → canonical_symbol
let ontology    = {};  // CL_ID → {label, ancestors: [CL_ID, ...]}
let handPicked  = {};  // cell_type_name → Set of canonical gene symbols
let tissueCache = {};  // slug → tissue marker data

// ── DOM refs ──────────────────────────────────────────────────────────────────
const tissueSelect = document.getElementById("tissue-select");
const geneInput    = document.getElementById("gene-input");
const searchBtn    = document.getElementById("search-btn");
const statusEl     = document.getElementById("status");
const summaryEl    = document.getElementById("gene-summary");
const legendEl     = document.getElementById("legend");
const resultsEl    = document.getElementById("results");

// ── Init ──────────────────────────────────────────────────────────────────────
async function init() {
  try {
    const [tissuesData, aliasData, ontologyData, handPickedRaw] = await Promise.all([
      fetchJSON(DATA + "tissues.json"),
      fetchJSON(DATA + "aliases.json"),
      fetchJSON(DATA + "cl_ontology.json"),
      fetchJSON(DATA + "hand_picked.json").catch(() => ({})),  // optional — fail silently
    ]);

    aliases  = aliasData;
    ontology = ontologyData;

    // Normalise hand-picked gene symbols through the alias map
    for (const [cellType, genes] of Object.entries(handPickedRaw)) {
      if (cellType.startsWith("_")) continue;  // skip metadata keys like _readme
      const canonical = new Set();
      for (const gene of genes) {
        const resolved = aliasData[gene.toLowerCase()];
        if (resolved) canonical.add(resolved);
      }
      if (canonical.size > 0) handPicked[cellType] = canonical;
    }

    tissueSelect.innerHTML = '<option value="">— Select a tissue —</option>';
    for (const t of tissuesData) {
      const opt = document.createElement("option");
      opt.value = t.slug;
      opt.textContent = `${t.name} (${t.n_cell_types} cell types)`;
      tissueSelect.appendChild(opt);
    }

    tissueSelect.disabled = false;
    searchBtn.disabled = false;
    setStatus("Ready. Select a tissue and enter your gene list.", false);
  } catch (err) {
    setStatus("Failed to load data: " + err.message, true);
  }
}

// ── Event listeners ───────────────────────────────────────────────────────────
searchBtn.addEventListener("click", runSearch);
geneInput.addEventListener("keydown", (e) => {
  if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) runSearch();
});

// ── Search ────────────────────────────────────────────────────────────────────
async function runSearch() {
  const slug = tissueSelect.value;
  if (!slug) { setStatus("Please select a tissue.", true); return; }

  const rawLines = geneInput.value.split("\n");
  const { canonicalSet, aliasMap, unrecognized } = normalizeGenes(rawLines);

  if (canonicalSet.size === 0) {
    setStatus("No recognized genes found. Check your input.", true);
    return;
  }

  renderGeneSummary(aliasMap, unrecognized);
  setStatus("Loading tissue data…", false);
  resultsEl.innerHTML = "";

  try {
    const tissueData = await loadTissue(slug);
    const matches = findMatches(tissueData, canonicalSet);
    annotateRelationships(matches);
    renderResults(matches);
    const n = matches.length;
    setStatus(
      n > 0
        ? `Found ${n} cell type${n !== 1 ? "s" : ""} with at least one marker match.`
        : "No cell types matched your gene list in this tissue.",
      false
    );
  } catch (err) {
    setStatus("Error: " + err.message, true);
    console.error(err);
  }
}

// ── Gene normalisation ────────────────────────────────────────────────────────
function normalizeGenes(lines) {
  const canonicalSet = new Set();
  const aliasMap = [];
  const unrecognized = [];
  const seen = new Set();

  for (const line of lines) {
    const gene = line.trim();
    if (!gene) continue;
    const canonical = aliases[gene.toLowerCase()];
    if (canonical) {
      if (!seen.has(canonical)) {
        seen.add(canonical);
        canonicalSet.add(canonical);
        aliasMap.push({ input: gene, canonical,
          isMapped: gene.toLowerCase() !== canonical.toLowerCase() });
      }
    } else {
      if (!unrecognized.includes(gene)) unrecognized.push(gene);
    }
  }
  return { canonicalSet, aliasMap, unrecognized };
}

// ── Matching ──────────────────────────────────────────────────────────────────
function findMatches(tissueData, canonicalSet) {
  const results = [];
  for (const [cellType, data] of Object.entries(tissueData)) {
    const censusMatched = data.markers.filter((m) => canonicalSet.has(m.g));

    // Hand-picked matches: user's genes that are in the hand-picked set for this cell type
    const hpGenes = handPicked[cellType] || new Set();
    const hpMatched = [...canonicalSet].filter((g) => hpGenes.has(g));

    if (censusMatched.length === 0 && hpMatched.length === 0) continue;

    results.push({
      cellType,
      clId: data.cl || null,
      matched: censusMatched,       // Census-derived markers
      hpMatched,                    // Hand-picked markers
    });
  }
  // Sort: total matches first, then alphabetical
  results.sort((a, b) => {
    const nA = a.matched.length + a.hpMatched.length;
    const nB = b.matched.length + b.hpMatched.length;
    return nB - nA || a.cellType.localeCompare(b.cellType);
  });
  return results;
}

// ── Ontology relationships ────────────────────────────────────────────────────

// Returns matched ancestor CL IDs of `clId` (ancestors that are in matchedClIdSet).
function getMatchedAncestors(clId, matchedClIdSet) {
  const anc = ontology[clId]?.ancestors || [];
  return anc.filter((id) => matchedClIdSet.has(id));
}

// Returns the direct matched parents of `clId`:
// matched ancestors B such that no other matched ancestor C sits between B and clId
// (i.e., C is a descendant of B and an ancestor of clId).
function getDirectMatchedParents(clId, matchedClIdSet) {
  const ancestors = getMatchedAncestors(clId, matchedClIdSet);
  if (ancestors.length === 0) return [];
  // Keep only those not "shadowed" by a closer matched ancestor
  return ancestors.filter((b) =>
    !ancestors.some((c) => c !== b && (ontology[c]?.ancestors || []).includes(b))
  );
}

// Annotate each match with .parentNames and .childNames among the matched set.
function annotateRelationships(matches) {
  const matchedClIdSet = new Set(matches.map((m) => m.clId).filter(Boolean));
  const clIdToName = {};
  for (const m of matches) {
    if (m.clId) clIdToName[m.clId] = m.cellType;
  }

  for (const m of matches) {
    if (!m.clId || !ontology[m.clId]) {
      m.parentNames = [];
      m.childNames = [];
      continue;
    }

    const parentIds = getDirectMatchedParents(m.clId, matchedClIdSet);
    m.parentNames = parentIds.map((id) => clIdToName[id]).filter(Boolean);

    // Children: other matched cell types that have m as a direct parent
    m.childNames = matches
      .filter((other) => other.clId && other.clId !== m.clId &&
        getDirectMatchedParents(other.clId, matchedClIdSet).includes(m.clId))
      .map((other) => other.cellType);
  }
}

// ── Rendering ─────────────────────────────────────────────────────────────────
function renderResults(matches) {
  legendEl.classList.remove("hidden");

  if (matches.length === 0) {
    resultsEl.innerHTML =
      '<div class="no-match">No cell types matched your markers in this tissue.</div>';
    return;
  }

  resultsEl.innerHTML = matches.map(({ cellType, matched, hpMatched, parentNames, childNames }) => {
    const totalMatches = matched.length + hpMatched.length;

    const censusChips = matched
      .slice()
      .sort((a, b) => a.r - b.r)
      .map((m) =>
        `<div class="gene-chip" title="Rank ${m.r} of 25 markers for this cell type.&#10;Score: Cohen's d = ${m.s.toFixed(3)} (10th-percentile effect size vs all other cell types in this tissue).">
          <span class="gene-name">${escHtml(m.g)}</span>
          <span class="gene-meta">rank ${m.r} · score ${m.s.toFixed(2)}</span>
        </div>`
      ).join("");

    const hpChips = hpMatched
      .map((g) =>
        `<div class="gene-chip gene-chip--handpicked" title="Hand-picked marker for this cell type.">
          <span class="gene-name">${escHtml(g)}</span>
          <span class="gene-meta">★ hand-picked</span>
        </div>`
      ).join("");

    const lineage = [
      parentNames.length > 0
        ? `<div class="lineage lineage-parent">Subtype of: ${parentNames.map((n) => `<em>${escHtml(n)}</em>`).join(", ")}</div>`
        : "",
      childNames.length > 0
        ? `<div class="lineage lineage-child">Includes matched subtypes: ${childNames.map((n) => `<em>${escHtml(n)}</em>`).join(", ")}</div>`
        : "",
    ].join("");

    return `<div class="result-card">
      <div class="result-card-header">
        <span class="cell-type-name">${escHtml(cellType)}</span>
        <span class="match-badge">${totalMatches} match${totalMatches !== 1 ? "es" : ""}</span>
      </div>
      ${lineage}
      <div class="gene-chips">${censusChips}${hpChips}</div>
    </div>`;
  }).join("");
}

function renderGeneSummary(aliasMap, unrecognized) {
  const total = aliasMap.length + unrecognized.length;
  let html = `<strong class="recognized">${aliasMap.length} of ${total} gene${total !== 1 ? "s" : ""} recognized.</strong>`;

  const mapped = aliasMap.filter((a) => a.isMapped);
  if (mapped.length > 0) {
    html += `<div class="alias-list">Mapped aliases: ${mapped
      .map((a) => `<span>${escHtml(a.input)} → ${escHtml(a.canonical)}</span>`)
      .join(", ")}</div>`;
  }

  if (unrecognized.length > 0) {
    html += `<div style="margin-top:0.4rem"><span class="unrecognized">${unrecognized.length} not recognized:</span>
      <div class="warn-list">${unrecognized.map(escHtml).join(", ")}</div></div>`;
  }

  summaryEl.innerHTML = html;
  summaryEl.classList.remove("hidden");
}

// ── Helpers ───────────────────────────────────────────────────────────────────
async function fetchJSON(url) {
  const resp = await fetch(url);
  if (!resp.ok) throw new Error(`HTTP ${resp.status} fetching ${url}`);
  return resp.json();
}

async function loadTissue(slug) {
  if (!tissueCache[slug]) {
    tissueCache[slug] = await fetchJSON(`${DATA}markers_${slug}.json`);
  }
  return tissueCache[slug];
}

function setStatus(msg, isError) {
  statusEl.textContent = msg;
  statusEl.style.color = isError ? "#c05a00" : "#555";
  statusEl.classList.remove("hidden");
}

function escHtml(str) {
  return str.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
}

// ── Start ─────────────────────────────────────────────────────────────────────
init();
