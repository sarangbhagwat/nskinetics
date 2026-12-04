// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The Glossary workspace: instant search, A-Z jump, cross-links and
// "where it shows up" for every term.
import { KIND_INFO } from '../../content/units.js';
import { foldText } from './text.js';
import { h, icon, button, clear, roving, copyText, shownForCopy, scrollWithin, symbolNodes } from './dom.js';

const LETTERS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'.split('');

/** The A-Z letter a term is filed under. */
export function letterOf(entry) {
  // "α-Amylase" files under A (its id is alpha-amylase), "k_La" under K
  const t = foldText(entry.term);
  if (/^[a-z]/.test(t)) return t[0].toUpperCase();
  const m = /[a-z]/.exec(entry.id);
  return m ? m[0].toUpperCase() : '#';
}

/** Search key of a term: term, aliases, id words and definition, folded. */
function haystack(entry) {
  const names = [entry.term, ...(entry.aka || []), entry.id.replace(/-/g, ' ')].map(foldText);
  return {
    names,                                   // each name on its own
    words: new Set(names.join(' ').split(/[^a-z0-9]+/).filter(Boolean)),
    term: names.join(' | '),
    def: foldText(entry.definition),
  };
}

/**
 * The words of a search query, folded exactly like the texts they are
 * compared with (`foldText`: NFD, combining marks stripped, lower case).
 * null means "no query": the box is empty or holds only spaces. A query that
 * has characters but folds to nothing (a lone accent) gives [], and a search
 * for it finds nothing, never everything.
 */
export function queryWords(query) {
  const raw = String(query ?? '');
  if (!raw.trim()) return null;
  return foldText(raw).split(/\s+/).filter(Boolean);
}

/** Words shorter than this are too common inside other words to be searched as fragments. */
const FRAGMENT_MIN = 3;
const escapeRe = (w) => w.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');

/**
 * Terms matching a query, best first: the term starts with it, a word of the
 * term (or of an alias) starts with it, the term contains it, the definition
 * contains it. Every word of the query must match somewhere.
 *
 * A word of one or two characters only matches where a word of a term or
 * alias begins: "e" and "é" find Enzyme burden and Economy of scale, not every
 * term with an e somewhere in its definition. A name or a word of a name
 * that equals the query word ranks first ("pi" finds PI before Pinch point).
 * No query (see `queryWords`) returns every term.
 */
export function searchGlossary(glossary, query) {
  const words = queryWords(query);
  if (words === null) return glossary.map((g) => g);
  if (!words.length) return [];
  const scored = [];
  for (const g of glossary) {
    const hs = haystack(g);
    let score = 0;
    let ok = true;
    for (const w of words) {
      const fragment = w.length >= FRAGMENT_MIN;
      const e = escapeRe(w);
      if (hs.names.includes(w)) score += 12;
      else if (hs.words.has(w)) score += 9;
      else if (hs.term.startsWith(w)) score += 8;
      else if (new RegExp(`(^|[^a-z0-9])${e}`).test(hs.term)) score += 5;
      else if (fragment && hs.term.includes(w)) score += 3;
      else if (fragment && hs.def.includes(w)) score += 1;
      else { ok = false; break; }
    }
    if (ok) scored.push({ g, score });
  }
  scored.sort((a, b) => b.score - a.score || a.g.term.localeCompare(b.g.term, 'en', { sensitivity: 'base' }));
  return scored.map((s) => s.g);
}

// Wrap every occurrence of the folded words in <mark>, inside text nodes only.
function markMatches(el, words) {
  if (!words.length) return;
  const walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT);
  const nodes = [];
  while (walker.nextNode()) nodes.push(walker.currentNode);
  for (const node of nodes) {
    const text = node.nodeValue;
    // fold character by character so indices map back to the original text
    let folded = '';
    const map = [];
    for (let i = 0; i < text.length; i++) {
      const f = foldText(text[i]);
      for (let k = 0; k < f.length; k++) { folded += f[k]; map.push(i); }
    }
    const ranges = [];
    for (const w of words) {
      const anywhere = w.length >= FRAGMENT_MIN;   // short words are only searched where a word begins
      let at = folded.indexOf(w);
      while (at >= 0) {
        if (anywhere || at === 0 || !/[a-z0-9]/.test(folded[at - 1])) ranges.push([map[at], map[at + w.length - 1] + 1]);
        at = folded.indexOf(w, at + w.length);
      }
    }
    if (!ranges.length) continue;
    ranges.sort((a, b) => a[0] - b[0]);
    const frag = document.createDocumentFragment();
    let pos = 0;
    for (const [a, b] of ranges) {
      if (a < pos) continue;
      if (a > pos) frag.append(text.slice(pos, a));
      frag.append(h('mark', { class: 'lrn-mark', text: text.slice(a, b) }));
      pos = b;
    }
    if (pos < text.length) frag.append(text.slice(pos));
    node.replaceWith(frag);
  }
}

/** Mount the Glossary workspace into `el`. */
export function mountGlossary(el, rt) {
  const root = h('div', { class: 'lrn lrn-ws lrn-glossary' });
  el.append(root);
  const sorted = [...rt.glossary].sort((a, b) => {
    const la = letterOf(a), lb = letterOf(b);
    return la.localeCompare(lb) || foldText(a.term).localeCompare(foldText(b.term), 'en');
  });
  const letters = new Set(sorted.map(letterOf));
  let query = '';

  const search = h('input', {
    type: 'search', class: 'lrn-input lrn-gl__search', id: 'lrn-gl-search', autocomplete: 'off', spellcheck: 'false',
    placeholder: 'Search terms and definitions', 'aria-label': 'Search the glossary',
    oninput: (ev) => { query = ev.target.value; renderList(); },
    onkeydown: (ev) => {
      if (ev.key === 'Escape' && search.value) { ev.stopPropagation(); search.value = ''; query = ''; renderList(); }
    },
  });
  const count = h('p', { class: 'lrn-gl__count', role: 'status' });
  const az = h('div', { class: 'lrn-az', role: 'group', 'aria-label': 'Jump to a letter', dataset: { lrnRoving: '' } },
    LETTERS.map((L) => h('button', {
      type: 'button', class: 'lrn-az__btn', text: L, disabled: !letters.has(L) || null,
      'aria-label': letters.has(L) ? `Jump to ${L}` : `${L}: no terms`,
      onclick: () => jumpLetter(L),
    })));
  roving(az, '.lrn-az__btn:not(:disabled)', { orientation: 'both' });
  const listEl = h('div', { class: 'lrn-gl__list' });

  const tools = h('div', { class: 'lrn-gl__tools' },
    h('div', { class: 'lrn-inputwrap lrn-inputwrap--search' }, icon('search'), search),
    az, count);
  root.append(
    h('header', { class: 'lrn-ws__head' },
      h('h2', { class: 'lrn-ws__title', text: 'Glossary' }),
      h('p', { class: 'lrn-ws__lead', text: `${sorted.length} terms of the plant, its unit operations and its economics. Underlined words anywhere in the twin open here.` })),
    tools,
    listEl);

  function whereBody(entry) {
    const w = rt.where.index.get(entry.id);
    const out = [];
    const data = rt.ctx.data;
    const unitBtn = (id) => h('li', null, h('button', {
      type: 'button', class: 'lrn-chip lrn-chip--btn', title: rt.showTitle(rt.unitTitle(id)),
      onclick: () => rt.show({ type: 'unit', id }),
    }, icon('locate'), data.unit(id)?.label || id));
    const unitIds = new Set(w.units);
    const groups = [];
    for (const kind of w.kinds) {
      const ids = data.units.filter((u) => u.kind === kind).map((u) => u.id);
      if (ids.length) groups.push({ title: KIND_INFO[kind]?.title || kind, ids });
      for (const id of ids) unitIds.delete(id);
    }
    if (unitIds.size) groups.push({ title: 'Units whose notes mention it', ids: [...unitIds] });
    if (groups.length) {
      out.push(h('div', { class: 'lrn-where__group' },
        h('div', { class: 'lrn-subhead', text: 'Equipment' }),
        groups.map((g) => h('div', { class: 'lrn-where__kind' },
          h('span', { class: 'lrn-where__kindname', text: g.title }),
          h('ul', { class: 'lrn-chips' }, g.ids.slice(0, 8).map(unitBtn),
            g.ids.length > 8 ? h('li', { class: 'lrn-muted', text: `and ${g.ids.length - 8} more` }) : null)))));
    }
    if (w.tours.length) {
      out.push(h('div', { class: 'lrn-where__group' },
        h('div', { class: 'lrn-subhead', text: 'Tour stops' }),
        h('ul', { class: 'lrn-rows' }, w.tours.slice(0, 8).map(({ tour: tid, stop }) => {
          const tour = rt.tours.find((t) => t.id === tid);
          return h('li', null, h('button', { type: 'button', class: 'lrn-link-row', onclick: () => rt.startTour(tid, stop) },
            icon('route'),
            h('span', { class: 'lrn-link-row__text' }, tour.stops[stop].title, h('span', { class: 'lrn-link-row__sub', text: `${tour.title}, stop ${stop + 1}` })),
            icon('chevronRight', 'lrn-link-row__go')));
        }), w.tours.length > 8 ? h('li', { class: 'lrn-muted', text: `and ${w.tours.length - 8} more stops` }) : null)));
    }
    if (w.exercises.length) {
      out.push(h('div', { class: 'lrn-where__group' },
        h('div', { class: 'lrn-subhead', text: 'Exercises' }),
        h('ul', { class: 'lrn-rows' }, w.exercises.map((id) => {
          const ex = rt.exercises.find((e) => e.id === id);
          return h('li', null, h('button', { type: 'button', class: 'lrn-link-row', onclick: () => rt.openExercise(id) },
            icon('pencil'), h('span', { class: 'lrn-link-row__text', text: ex.title }), icon('chevronRight', 'lrn-link-row__go')));
        }))));
    }
    return out;
  }

  function termArticle(entry, words) {
    const w = rt.where.index.get(entry.id);
    const places = (w.kinds.length ? 1 : 0) + (w.units.length && !w.kinds.length ? 1 : 0);
    const n = w.tours.length + w.exercises.length + places;
    const title = h('h4', { class: 'lrn-gterm__term' }, symbolNodes(entry.term));
    const def = h('p', { class: 'lrn-gterm__def' }, rt.rich(entry.definition, { skip: entry.id }));
    const aka = entry.aka?.length ? h('p', { class: 'lrn-gterm__aka' }, 'Also: ', h('span', { text: entry.aka.join(', ') })) : null;
    if (words.length) { markMatches(title, words); markMatches(def, words); if (aka) markMatches(aka, words); }
    let where = null;
    if (n) {
      const parts = [];
      const unitCount = new Set([...w.units, ...w.kinds.flatMap((k) => rt.ctx.data.units.filter((u) => u.kind === k).map((u) => u.id))]).size;
      if (unitCount) parts.push(`${unitCount} unit${unitCount > 1 ? 's' : ''}`);
      if (w.tours.length) parts.push(`${w.tours.length} tour stop${w.tours.length > 1 ? 's' : ''}`);
      if (w.exercises.length) parts.push(`${w.exercises.length} exercise${w.exercises.length > 1 ? 's' : ''}`);
      const body = h('div', { class: 'lrn-where__body' });
      where = h('details', { class: 'lrn-where' },
        h('summary', null, icon('chevronRight', 'lrn-sec__chev'), h('span', { text: `Where it shows up: ${parts.join(', ')}` })), body);
      where.addEventListener('toggle', () => { if (where.open && !body.firstChild) body.append(...whereBody(entry)); });
    }
    return h('article', { class: 'lrn-gterm', id: `lrn-g-${entry.id}`, dataset: { term: entry.id }, tabindex: '-1' },
      h('div', { class: 'lrn-gterm__head' }, title,
        button({ icon: 'link', 'aria-label': `Copy a link to ${entry.term}`, title: 'Copy a link to this term', kind: 'ghost', small: true, class: 'lrn-gterm__link' }, async () => {
          const link = rt.linkTo(`glossary-${entry.id}`);
          const ok = await copyText(link, { title: `Copy the link to ${entry.term}` });
          if (ok) rt.toast('Link copied.', 'info');
          // blocked: the shell has opened its dialog with the link selected; say so only when nothing did
          else if (!shownForCopy(link)) rt.toast(`Copying is blocked here. The link ends in #glossary-${entry.id}`, 'warn');
        })),
      aka, def,
      entry.see?.length ? h('div', { class: 'lrn-gterm__see' },
        h('span', { class: 'lrn-gterm__seelabel', text: 'See also' }),
        h('ul', { class: 'lrn-chips' }, entry.see.map((id) => rt.matcher.entry(id)).filter(Boolean).map((g) => h('li', null,
          h('button', { type: 'button', class: 'lrn-chip lrn-chip--btn', onclick: () => open(g.id) }, symbolNodes(g.term)))))) : null,
      where);
  }

  function renderList() {
    const asked = queryWords(query);   // null: no query, the whole glossary by letter
    const words = asked || [];
    clear(listEl);
    if (asked === null) {
      count.textContent = '';
      az.hidden = false;
      for (const L of LETTERS) {
        const group = sorted.filter((g) => letterOf(g) === L);
        if (!group.length) continue;
        listEl.append(h('section', { class: 'lrn-gl__group', 'aria-labelledby': `lrn-gl-${L}` },
          h('h3', { class: 'lrn-gl__letter', id: `lrn-gl-${L}`, tabindex: '-1', text: L }),
          group.map((g) => termArticle(g, words))));
      }
      return;
    }
    az.hidden = true;
    const hits = searchGlossary(rt.glossary, query);
    count.textContent = hits.length ? `${hits.length} term${hits.length > 1 ? 's' : ''} match “${query.trim()}”.` : `No term matches “${query.trim()}”. Try a shorter word.`;
    listEl.append(...hits.map((g) => termArticle(g, words)));
  }

  function reveal(target, flash = true) {
    if (!target) return;
    scrollWithin(target, { block: 'start', smooth: !rt.state.reducedMotion, margin: (tools.offsetHeight || 0) + 6 });
    try { target.focus({ preventScroll: true }); } catch (err) { target.focus(); }
    if (flash) {
      target.classList.remove('is-flash');
      void target.offsetWidth;
      target.classList.add('is-flash');
    }
  }
  function jumpLetter(L) { reveal(listEl.querySelector(`#lrn-gl-${L}`), false); }

  /** Show one term (clears the search), or just the glossary when `id` is null. */
  function open(id) {
    if (!id) return true;
    if (!rt.matcher.entry(id)) return false;
    if (query) { query = ''; search.value = ''; renderList(); }
    const target = listEl.querySelector(`#lrn-g-${CSS.escape(id)}`);
    // the panel may still be hidden while the shell switches workspace
    const go = () => reveal(target);
    if (root.offsetParent === null) setTimeout(go, 60); else go();
    return true;
  }

  renderList();
  const pending = rt.pending.glossary;
  rt.pending.glossary = undefined;
  if (pending) setTimeout(() => open(pending), 0);

  return { show() {}, hide() {}, open };
}
