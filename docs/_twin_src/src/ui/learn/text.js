// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Text logic of the learning UI. Pure: no DOM, no app state. Everything takes
// the parsed plant data (`ctx.data.raw`) and a scenario id as arguments.
//
//   renderLive(text, data, sc)      placeholders -> numbers; sentences whose
//                                   placeholders do not resolve are dropped
//   createGlossaryMatcher(GLOSSARY) whole-word glossary term finder
//   matcher.segment(text, seen?)    -> [{text} | {text, term: id}]
//   mathTokens(plain)               Unicode equation -> typographic tokens
//   foldText(s)                     case- and diacritics-insensitive key
//   buildWhereIndex(content)        glossary id -> where the term shows up
//   relatedForUnit(unit, content)   exercises, tour stops and terms of a unit
import { renderText, PLACEHOLDER_RE, extractPlaceholders } from '../../content/placeholders.js';

const BAD_NUMBER = /\b(?:NaN|undefined|Infinity|null)\b/;

/** Split a text into sentences. Placeholders (which contain dots) are kept whole. */
export function splitSentences(text) {
  if (typeof text !== 'string' || !text.trim()) return [];
  const held = [];
  const masked = text.replace(PLACEHOLDER_RE, (m) => { held.push(m); return `\u0001${held.length - 1}\u0002`; });
  const parts = [];
  // A sentence ends at . ! or ? (optionally followed by a closing bracket or
  // quote) when white space and a capital, digit, bracket or placeholder follow.
  const re = /[.!?]["')\]”’]*\s+(?=[\p{Lu}\p{N}"'(\[“‘\u0001])/gu;
  let start = 0;
  let m;
  while ((m = re.exec(masked))) {
    const end = m.index + m[0].length;
    // do not split after a known abbreviation ("e.g.", "i.e.", "vs.", "approx."); a
    // single letter is not one: sentences here often end in a unit ("... 4.5 h.")
    const before = masked.slice(start, m.index + 1);
    if (/\b(?:e\.g|i\.e|vs|approx|ca|cf|Fig|No|Eq)\.$/.test(before) && m[0][0] === '.') continue;
    parts.push(masked.slice(start, end));
    start = end;
  }
  if (start < masked.length) parts.push(masked.slice(start));
  return parts.map((p) => p.replace(/\u0001(\d+)\u0002/g, (_m, i) => held[Number(i)]));
}

/**
 * Render a content text for one scenario.
 * Returns {text, complete, hidden, missing}: `text` never contains a raw
 * placeholder, a dash standing for a missing value, "NaN" or "undefined".
 * A sentence whose placeholders do not resolve is dropped (`hidden` counts
 * them); `text` is '' when nothing is left, and the caller hides the note.
 */
export function renderLive(text, data, scenarioId) {
  if (typeof text !== 'string' || !text) return { text: '', complete: true, hidden: 0, missing: [] };
  const whole = renderText(text, data, scenarioId);
  if (!whole.missing.length && !BAD_NUMBER.test(stripStatic(text, whole.text))) {
    return { text: whole.text.trim(), complete: true, hidden: 0, missing: [] };
  }
  const kept = [];
  const missing = [];
  let hidden = 0;
  for (const sentence of splitSentences(text)) {
    const r = renderText(sentence, data, scenarioId);
    if (r.missing.length || BAD_NUMBER.test(stripStatic(sentence, r.text))) {
      hidden++;
      missing.push(...r.missing);
    } else {
      kept.push(r.text.trim());
    }
  }
  return { text: kept.join(' ').trim(), complete: false, hidden, missing };
}

// "null"/"undefined" written by an author are fine; only values that came out
// of a placeholder count. Compare against the text with placeholders removed.
function stripStatic(source, rendered) {
  if (!extractPlaceholders(source).length) return '';
  const fixed = source.split(PLACEHOLDER_RE).filter((_, i) => i % 3 === 0);
  let rest = rendered;
  for (const part of fixed) if (part) rest = rest.split(part).join(' ');
  return rest;
}

// ------------------------------------------------------------- folding
/** Lower-case, strip diacritics, unify dashes and quotes: the search key of a text. */
export function foldText(s) {
  return String(s ?? '')
    .normalize('NFD').replace(/[̀-ͯ]/g, '')
    .replace(/[‐-―−]/g, '-')
    .replace(/[‘’]/g, "'")
    .toLowerCase();
}

// ------------------------------------------------------------ glossary
const GENERIC_TAIL = /\s+(?:operation|process|method|kinetics|analysis|equation)$/i;
// Aliases that are ordinary words in running text.
const ALIAS_STOP = new Set(['rate']);
// A term that is also something else: skip the match when this follows it.
const NOT_BEFORE = { pi: /^\s+(?:controller|control|loop|action)\b/i };
const isAcronym = (s) => /^[A-Z0-9]{2,6}$/.test(s);
const escapeRe = (s) => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
const WORD_CHAR = /[\p{L}\p{N}_]/u;
const MATH_AFTER = /^\s*[=·×^]/;
const MATH_BEFORE = /[=·×^/]\s*$/;

/** The surface forms a glossary entry is recognised by in running text. */
export function termForms(entry) {
  const forms = new Set();
  const add = (s) => {
    const t = s.trim();
    if (t.length >= 2 && !ALIAS_STOP.has(t.toLowerCase())) forms.add(t);
  };
  const term = entry.term;
  add(term);
  // "Internal rate of return (IRR)" -> "Internal rate of return", "IRR";
  // "Enzyme (metabolic) burden" -> "Enzyme burden"; "Reflux ratio (R)" -> "Reflux ratio".
  const paren = /\(([^)]+)\)/.exec(term);
  if (paren) {
    add(term.replace(/\s*\([^)]*\)\s*/, ' '));
    if (isAcronym(paren[1])) add(paren[1]);
  }
  for (const f of [...forms]) if (GENERIC_TAIL.test(f)) add(f.replace(GENERIC_TAIL, ''));
  for (const a of entry.aka || []) add(a);
  return [...forms];
}

/**
 * Build the glossary matcher. Matching is whole-word, case-insensitive
 * (acronyms: case-sensitive), longest form first; a regular plural ("-s",
 * "-es") also matches; hyphen and en dash are interchangeable.
 */
export function createGlossaryMatcher(glossary) {
  const byForm = new Map();   // folded form -> {id, acronym, form}
  for (const entry of glossary) {
    for (const form of termForms(entry)) {
      const key = foldText(form);
      if (!byForm.has(key)) byForm.set(key, { id: entry.id, acronym: isAcronym(form), form });
    }
  }
  const forms = [...byForm.values()].sort((a, b) => b.form.length - a.form.length);
  const alt = forms.map((f) => escapeRe(f.form).replace(/[-–]/g, '[-‐-–]')).join('|');
  const re = forms.length ? new RegExp(`(${alt})(e?s)?`, 'giu') : null;
  const byId = new Map(glossary.map((g) => [g.id, g]));

  /** All matches of a text, in order: [{index, length, id}]. */
  function find(text) {
    const out = [];
    if (!re || typeof text !== 'string') return out;
    re.lastIndex = 0;
    let m;
    while ((m = re.exec(text))) {
      const hit = accept(text, m);
      if (hit) { out.push(hit); re.lastIndex = hit.index + hit.length; } else re.lastIndex = m.index + 1;
    }
    return out;
  }

  function accept(text, m) {
    const base = byForm.get(foldText(m[1]));
    if (!base) return null;
    let length = m[0].length;
    // whole word: try with the plural ending first, then without
    const boundary = (end) => !WORD_CHAR.test(text[end] ?? '') ;
    if (m.index > 0 && WORD_CHAR.test(text[m.index - 1])) return null;
    if (!boundary(m.index + length)) {
      if (!m[2] || !boundary(m.index + m[1].length)) return null;
      length = m[1].length;
    }
    if (base.acronym && m[1] !== base.form) return null;
    const after = text.slice(m.index + length);
    const before = text.slice(0, m.index);
    if (NOT_BEFORE[base.id]?.test(after)) return null;
    // not inside an inline equation ("OTR = k_La (C* − C)") or a compound number
    if (MATH_AFTER.test(after) || MATH_BEFORE.test(before)) return null;
    if (/\d$/.test(before) || /^\d/.test(after)) return null;
    return { index: m.index, length, id: base.id };
  }

  /**
   * Cut a paragraph into plain and glossary segments. Each term is linked at
   * its first occurrence only; pass the same `seen` set to several texts that
   * form one paragraph. `skip` is a term id not to link (its own definition).
   */
  function segment(text, seen = new Set(), skip = null) {
    const out = [];
    let at = 0;
    for (const hit of find(text)) {
      if (hit.id === skip || seen.has(hit.id)) continue;
      seen.add(hit.id);
      if (hit.index > at) out.push({ text: text.slice(at, hit.index) });
      out.push({ text: text.slice(hit.index, hit.index + hit.length), term: hit.id });
      at = hit.index + hit.length;
    }
    if (at < text.length) out.push({ text: text.slice(at) });
    return out;
  }

  /** Ids of every term a text mentions (all occurrences, deduplicated). */
  function mentions(text) {
    return [...new Set(find(text).map((h) => h.id))];
  }

  return { find, segment, mentions, entry: (id) => byId.get(id), forms };
}

// ------------------------------------------------------------ equations
const SUB_DIGITS = '₀-₉';
const FORMULA_RE = new RegExp(`^(?:[A-Z][a-z]?[${SUB_DIGITS}]*){2,}$`);
const DIATOMIC = new Set(['O₂', 'N₂', 'H₂']);
const UNIT_WORDS = /^(?:g\/g|kg\/kg|mol\/mol|kg|g|K|h|°F|°C)$/;

/**
 * Turn the Unicode `plain` form of an equation into typographic tokens:
 *   {t: 'var', text}    a one-letter quantity (set in italics)
 *   {t: 'text', text}   words, functions, chemical formulas, numbers, operators
 *   {t: 'sub', tokens} / {t: 'sup', tokens}
 * "a_b" becomes a subscript, "a^b" and "a^(b)" a superscript.
 */
export function mathTokens(plain) {
  const src = String(plain ?? '');
  const out = [];
  let i = 0;
  const push = (t, text) => {
    const last = out[out.length - 1];
    if (t === 'text' && last && last.t === 'text') last.text += text; else out.push({ t, text });
  };
  const letter = /[\p{L}̇]/u;
  const subChar = new RegExp(`[${SUB_DIGITS}ᵢⱼₙₐ-ₜ]`);
  while (i < src.length) {
    const ch = src[i];
    if (ch === '_') {
      // subscript: letters/digits, with ",x" continuing it when no space follows the comma
      const m = /^[\p{L}\p{N}₀-₉]+(?:,[\p{L}\p{N}]+)*/u.exec(src.slice(i + 1));
      if (m) {
        let sub = m[0];
        let tail = '';
        // k_La: the subscript is L, a is the interfacial area
        const prev = out[out.length - 1];
        if (sub === 'La' && prev && prev.text === 'k') { sub = 'L'; tail = 'a'; }
        out.push({ t: 'sub', tokens: [{ t: 'text', text: sub }] });
        if (tail) out.push({ t: 'var', text: tail });
        i += 1 + m[0].length;
        continue;
      }
    }
    if (ch === '^') {
      const rest = src.slice(i + 1);
      if (rest[0] === '(') {
        let depth = 0;
        let j = 0;
        for (; j < rest.length; j++) {
          if (rest[j] === '(') depth++;
          else if (rest[j] === ')') { depth--; if (depth === 0) break; }
        }
        if (depth === 0 && j < rest.length) {
          out.push({ t: 'sup', tokens: mathTokens(rest.slice(1, j)) });
          i += 1 + j + 1;
          continue;
        }
      }
      const m = /^[-−+]?[\p{L}\p{N}.]+/u.exec(rest);
      if (m) {
        out.push({ t: 'sup', tokens: mathTokens(m[0]) });
        i += 1 + m[0].length;
        continue;
      }
    }
    if (letter.test(ch)) {
      let j = i;
      while (j < src.length && (letter.test(src[j]) || subChar.test(src[j]))) j++;
      // a chemical formula may contain digits between element symbols
      let word = src.slice(i, j);
      const lettersOnly = word.replace(new RegExp(subChar.source, 'g'), '');
      const prevText = out.length && out[out.length - 1].t === 'text' ? out[out.length - 1].text : '';
      const afterNumber = /\d\s$/.test(prevText);
      if (FORMULA_RE.test(word) || DIATOMIC.has(word)) {
        push('text', word);
      } else if (afterNumber && UNIT_WORDS.test(src.slice(i).match(/^[^\s)]+/)?.[0] ?? '')) {
        word = src.slice(i).match(/^[^\s)]+/)[0];
        push('text', word);
        j = i + word.length;
      } else if ([...lettersOnly.normalize('NFC')].length === 1) {
        out.push({ t: 'var', text: word });
      } else if (/^[Δ∂][\p{L}]$/u.test(lettersOnly)) {
        push('text', word[0]);
        out.push({ t: 'var', text: word.slice(1) });
      } else {
        push('text', word);
      }
      i = j;
      continue;
    }
    push('text', ch);
    i++;
  }
  return out;
}

/** Split a `plain` equation that holds several statements ("a = b ; c = d"). */
export function equationLines(plain) {
  return String(plain ?? '').split(/\s+;\s+/).map((s) => s.trim()).filter(Boolean);
}

// ---------------------------------------------------------- where index
const stopTexts = (s) => [s.title, s.text, s.question?.prompt, s.question?.answer].filter(Boolean);
const exerciseTexts = (ex) => [
  ex.title, ex.prompt, ...(ex.hints || []), ...(ex.given || []),
  ...(ex.choices || []).flatMap((c) => [c.text, c.feedback]),
  typeof ex.solution === 'string' ? ex.solution : '',
].filter(Boolean);
const kindTexts = (k) => [
  k.title, k.what, k.how, k.model, ...(k.principles || []), ...(k.lookFor || []),
  ...(k.misconceptions || []), ...(k.equations || []).flatMap((e) => [e.label, e.note]),
].filter(Boolean);
const unitTexts = (info) => [
  info?.role, info?.inactive, ...(info?.notes || []).map((n) => (typeof n === 'string' ? n : n.text)),
].filter(Boolean);
const withoutPlaceholders = (t) => t.replace(PLACEHOLDER_RE, ' 0 ');

/**
 * Where each glossary term shows up, computed once from the content:
 *   index.get(termId) -> {kinds: [kindId], units: [unitId], tours: [{tour, stop}], exercises: [id]}
 * `units` are the units whose own role or notes mention the term; `kinds`
 * the equipment kinds whose general text does. Also returns `termsOf`
 * lookups used by the Learn card.
 */
export function buildWhereIndex({ glossary, kindInfo, unitInfo, tours, exercises, units = [], matcher }) {
  const m = matcher || createGlossaryMatcher(glossary);
  const index = new Map(glossary.map((g) => [g.id, { kinds: [], units: [], tours: [], exercises: [] }]));
  const scan = (texts) => {
    const ids = new Set();
    for (const t of texts) for (const id of m.mentions(withoutPlaceholders(t))) ids.add(id);
    return ids;
  };
  const kindsInUse = new Set(units.map((u) => u.kind));
  const termsOfKind = new Map();
  for (const [kind, info] of Object.entries(kindInfo)) {
    const ids = scan(kindTexts(info));
    termsOfKind.set(kind, ids);
    if (units.length && !kindsInUse.has(kind)) continue;
    for (const id of ids) index.get(id).kinds.push(kind);
  }
  const termsOfUnit = new Map();
  const unitIds = units.length ? units.map((u) => u.id) : Object.keys(unitInfo);
  for (const id of unitIds) {
    const ids = scan(unitTexts(unitInfo[id]));
    termsOfUnit.set(id, ids);
    for (const t of ids) index.get(t).units.push(id);
  }
  for (const tour of tours) {
    tour.stops.forEach((stop, i) => {
      for (const t of scan(stopTexts(stop))) index.get(t).tours.push({ tour: tour.id, stop: i });
    });
  }
  for (const ex of exercises) {
    for (const t of scan(exerciseTexts(ex))) index.get(t).exercises.push(ex.id);
  }
  return { index, termsOfKind, termsOfUnit };
}

/** {type, id} of the unit, stream or area a placeholder path reads, or null. */
export function pathRef(path) {
  const p = String(path ?? '').trim().replace(/^@[^:]+:/, '');
  const m = /^(unit|stream|area)\.([^.]+)\./.exec(p);
  if (m) return { type: m[1], id: m[2] };
  const a = /^tea\.by_area\.([^.]+)/.exec(p);
  return a ? { type: 'area', id: a[1] } : null;
}

function refsOfTexts(texts) {
  const refs = [];
  for (const t of texts) for (const p of extractPlaceholders(t)) { const r = pathRef(p.path); if (r) refs.push(r); }
  return refs;
}

/** Units and streams an exercise reads: [{type, id}] (deduplicated, focus first). */
export function exerciseRefs(ex) {
  const refs = [];
  if (ex.focus) refs.push({ type: 'unit', id: ex.focus });
  for (const d of ex.data || []) { const r = pathRef(d.path); if (r) refs.push(r); }
  refs.push(...refsOfTexts(exerciseTexts(ex)));
  const seen = new Set();
  return refs.filter((r) => { const k = `${r.type}:${r.id}`; if (seen.has(k)) return false; seen.add(k); return true; });
}

/**
 * Exercises and tour stops that involve one unit.
 *   exercises: [{id, direct}]   direct = the exercise focuses on or reads the unit;
 *                               otherwise it reads a stream entering or leaving it
 *   tours: [{tour, stop}]       first stop of each tour that focuses on, highlights
 *                               or reads the unit
 */
export function relatedForUnit(unit, { tours, exercises }) {
  if (!unit) return { exercises: [], tours: [] };
  const streams = new Set([...(unit.ins || []), ...(unit.outs || [])].filter(Boolean));
  const ex = [];
  for (const e of exercises) {
    const refs = exerciseRefs(e);
    if (refs.some((r) => r.type === 'unit' && r.id === unit.id)) ex.push({ id: e.id, direct: true });
    else if (refs.some((r) => r.type === 'stream' && streams.has(r.id))) ex.push({ id: e.id, direct: false });
  }
  ex.sort((a, b) => Number(b.direct) - Number(a.direct));
  const stops = [];
  for (const tour of tours) {
    let best = null;
    tour.stops.forEach((stop, i) => {
      const focus = stop.focus?.type === 'unit' && stop.focus.id === unit.id;
      const lit = (stop.highlight?.units || []).includes(unit.id);
      const read = refsOfTexts(stopTexts(stop)).some((r) => r.type === 'unit' && r.id === unit.id);
      const score = focus ? 3 : read ? 2 : lit ? 1 : 0;
      if (score && (!best || score > best.score)) best = { tour: tour.id, stop: i, score };
    });
    if (best) stops.push(best);
  }
  stops.sort((a, b) => b.score - a.score);
  return { exercises: ex, tours: stops.map(({ tour, stop }) => ({ tour, stop })) };
}
