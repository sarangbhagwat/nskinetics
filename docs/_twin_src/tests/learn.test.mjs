// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the pure logic of the learning UI (src/ui/learn/*.js): answer
// parsing and checking, glossary auto-linking, live text, the tour state
// machine, the progress store, the "where it shows up" index, and the
// player-side evaluation of every exercise and tour stop against
// data/plant_data.json. node --test, no dependencies, no DOM.

import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import { parseAnswer, checkAnswer, toleranceText } from '../src/ui/learn/answers.js';
import {
  renderLive, splitSentences, createGlossaryMatcher, termForms, mathTokens, equationLines, foldText,
  buildWhereIndex, relatedForUnit, pathRef, exerciseRefs,
} from '../src/ui/learn/text.js';
import {
  createProgressStore, exerciseScenarios, pickScenario, exerciseView, answerText, answerKeyRow,
  answerKeyTSV, answerKeyMarkdown, tourPlan, stopView, stopDwellMs, createTourSession, parseLearnHash,
  stopHighlight, stopOutlets, stopCamera, LOW_UNIT_M,
} from '../src/ui/learn/model.js';
import { KINDS, CUTAWAY_KINDS, supportsCutaway, buildEquipment } from '../src/equipment/index.js';
import { searchGlossary, queryWords, letterOf } from '../src/ui/learn/glossary.js';
import { sceneAccess } from '../src/ui/learn/scene.js';
import { sci } from '../src/ui/format.js';
import { GLOSSARY } from '../src/content/glossary.js';
import { TOURS } from '../src/content/tours.js';
import { EXERCISES } from '../src/content/exercises.js';
import { KIND_INFO, UNIT_INFO, COURSES, getUnitInfo, noteApplies, unitNoteTexts } from '../src/content/units.js';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DATA = JSON.parse(fs.readFileSync(path.join(HERE, '..', 'data', 'plant_data.json'), 'utf8'));
const SRC = path.join(HERE, '..', 'src');
const SCENARIOS = Object.keys(DATA.scenarios);
// A rendered text must hold no raw placeholder and no broken number; the em
// dash is what the resolver writes for a missing value (authors may use it too,
// so texts written by hand are checked with NO_RAW and `hidden === 0`).
const NO_RAW = /\{\{|\}\}|NaN|undefined|Infinity/;
const BAD_TEXT = /\{\{|\}\}|NaN|undefined|Infinity|—/;
// What must never reach the screen in any scenario: a raw placeholder or a value that was not a value.
const BROKEN = /\{\{|\}\}|\bNaN\b|\bundefined\b|\bnull\b|\[object |Infinity/;
const matcher = createGlossaryMatcher(GLOSSARY);
const linked = (text, seen) => matcher.segment(text, seen).map((s) => (s.term ? `[${s.text}|${s.term}]` : s.text)).join('');

// ------------------------------------------------------- answer parsing

test('parseAnswer reads decimal point, decimal comma and scientific notation', () => {
  const one = (s) => { const r = parseAnswer(s); assert.ok(r.ok, `${s} should parse`); return r.values; };
  assert.deepEqual(one('1250'), [1250]);
  assert.deepEqual(one('12.5'), [12.5]);
  assert.deepEqual(one('12,5'), [12.5]);
  assert.deepEqual(one('.5'), [0.5]);
  assert.deepEqual(one('1.2e3'), [1200]);
  assert.deepEqual(one('1.2E-3'), [0.0012]);
  assert.deepEqual(one('1.2×10^3'), [1200]);
  assert.deepEqual(one('1,2 x 10^-3'), [0.0012]);
  assert.deepEqual(one('1.2·10³'), [1200]);
  assert.deepEqual(one('1.2*10^(3)'), [1200]);
  assert.deepEqual(one('10^3'), [1000]);
  assert.deepEqual(one('−3.5'), [-3.5]);
  assert.deepEqual(one('+7'), [7]);
  assert.deepEqual(one('≈ 12.5'), [12.5]);
});

test('parseAnswer handles thousands separators and trailing units', () => {
  assert.deepEqual(parseAnswer('1 234,5').values, [1234.5]);
  assert.deepEqual(parseAnswer('1,234.5').values, [1234.5]);
  assert.deepEqual(parseAnswer('1.234,5').values, [1234.5]);
  assert.deepEqual(parseAnswer('1,234,567').values, [1234567]);
  assert.deepEqual(parseAnswer("56'970").values, [56970]);
  // one comma followed by three digits is ambiguous: both readings are offered
  assert.deepEqual(parseAnswer('1,234').values, [1.234, 1234]);
  assert.deepEqual(parseAnswer('0,234').values, [0.234]);
  assert.deepEqual(parseAnswer('327 kg/t').values, [327]);
  assert.equal(parseAnswer('327 kg/t').unitText, 'kg/t');
  assert.deepEqual(parseAnswer('45 %').values, [45]);
  assert.deepEqual(parseAnswer('3.2 MW').values, [3.2]);
});

test('parseAnswer rejects empty input, words and arithmetic', () => {
  assert.equal(parseAnswer('').error, 'empty');
  assert.equal(parseAnswer('   ').error, 'empty');
  assert.equal(parseAnswer('abc').error, 'not-a-number');
  assert.equal(parseAnswer('1.2.3').error, 'not-a-number');
  assert.equal(parseAnswer('12/4').error, 'expression');
  assert.equal(parseAnswer('2*3').error, 'expression');
  assert.equal(parseAnswer('2 + 3').error, 'expression');
  for (const s of ['', 'abc', '12/4']) assert.deepEqual(parseAnswer(s).values, []);
});

// ------------------------------------------------------ answer checking

test('checkAnswer: correct, close, wrong sign, too high and too low', () => {
  assert.equal(checkAnswer(327, 327.48, 0.01).verdict, 'correct');
  assert.equal(checkAnswer(330.7, 327.48, 0.01).verdict, 'correct');           // +0.98 %
  assert.equal(checkAnswer(335, 327.48, 0.01).verdict, 'close');               // +2.3 %, within 3x
  assert.match(checkAnswer(335, 327.48, 0.01).message, /rounding/i);
  assert.equal(checkAnswer(340, 327.48, 0.01).verdict, 'high');                // +3.8 %
  assert.equal(checkAnswer(200, 327.48, 0.01).verdict, 'low');
  assert.equal(checkAnswer(-327, 327.48, 0.01).verdict, 'sign');
  assert.equal(checkAnswer(27.9, -28, 0.02).verdict, 'sign');
  assert.equal(checkAnswer(NaN, 1, 0.01).verdict, 'invalid');
  assert.equal(checkAnswer([], 1, 0.01).verdict, 'invalid');
});

test('checkAnswer diagnoses unit slips by their factor', () => {
  const kgt = checkAnswer(0.32748, 327.48, 0.01, { units: 'kg/t' });
  assert.equal(kgt.verdict, 'units');
  assert.match(kgt.message, /1000 times too small/);
  assert.match(kgt.message, /kg vs t/);
  assert.match(kgt.message, /kg\/t/);
  const big = checkAnswer(327480, 327.48, 0.01);
  assert.equal(big.verdict, 'units');
  assert.match(big.message, /1000 times too large/);
  const kJh = checkAnswer(28 * 3.6e6, 28, 0.02, { units: 'MW' });
  assert.equal(kJh.verdict, 'units');
  assert.match(kJh.message, /kJ\/h vs MW/);
  const kW = checkAnswer(28 * 3600, 28, 0.02, { units: 'kW' });
  assert.equal(kW.verdict, 'units');
  assert.match(kW.message, /3600 times too large/);
  const pct = checkAnswer(0.452, 45.2, 0.01, { units: '%' });
  assert.equal(pct.verdict, 'units');
  assert.match(pct.message, /in %, not as a fraction/);
  const perYear = checkAnswer(10 * 7920, 10, 0.01, { units: 'M$', hours: 7920 });
  assert.equal(perYear.verdict, 'units');
  assert.match(perYear.message, /per year/);
  const million = checkAnswer(78.6e6, 78.6, 0.01, { units: 'M$' });
  assert.equal(million.verdict, 'units');
  assert.match(million.message, /\$ vs M\$/);
  // a wrong number that is no known factor stays plainly wrong
  assert.equal(checkAnswer(327.48 * 7.3, 327.48, 0.01).verdict, 'high');
});

test('checkAnswer: an expected answer of 0 uses the tolerance as an absolute band', () => {
  assert.equal(checkAnswer(0, 0, 0.01).verdict, 'correct');
  assert.equal(checkAnswer(0.009, 0, 0.01).verdict, 'correct');
  assert.equal(checkAnswer(-0.02, 0, 0.01).verdict, 'close');
  assert.equal(checkAnswer(0.5, 0, 0.01).verdict, 'high');
  assert.equal(checkAnswer(-0.5, 0, 0.01).verdict, 'low');
  // the band is absolute, in the answer's units: 0.01 around 0, whatever the size of the typed number
  assert.equal(checkAnswer(0.0100001, 0, 0.01).verdict, 'close');
  assert.equal(checkAnswer(0.031, 0, 0.01).verdict, 'high');
  assert.equal(checkAnswer(1e6, 0, 0.01, { units: 'kg/h' }).verdict, 'high', 'no unit-factor guess against an answer of 0');
  assert.equal(checkAnswer(parseAnswer('0,005').values, 0, 0.01).verdict, 'correct');
  for (const r of [checkAnswer(0, 0, 0.01), checkAnswer(5, 0, 0.01), checkAnswer(-5, 0, 0.01)]) assert.ok(!/NaN|Infinity/.test(r.message), r.message);
});

test('toleranceText: a percentage of the answer, or an absolute band when the answer is 0', () => {
  assert.equal(toleranceText(0.01), '±1 %');
  assert.equal(toleranceText(0.005), '±0.5 %');
  assert.equal(toleranceText(0.02, 327.5, 'kg/t'), '±2 %');
  assert.equal(toleranceText(0.02, -4.2, 'MW'), '±2 %', 'relative for a negative answer too');
  // expected answer 0: "±1 %" of nothing would be meaningless
  assert.equal(toleranceText(0.01, 0, 'kg/h'), '±0.01 kg/h');
  assert.equal(toleranceText(0.5, 0, '%'), '±0.5 %', 'here % is the unit of the answer');
  assert.equal(toleranceText(0.01, 0), '±0.01');
  assert.equal(toleranceText(0.01, 0, '-'), '±0.01', 'a dimensionless answer has no unit to show');
  assert.equal(toleranceText(1e-4, 0, 'mol/L'), '±1.0×10⁻⁴ mol/L');
  assert.equal(toleranceText(2.5e6, 0, 'kJ/h'), '±2.5×10⁶ kJ/h');
  // what the text promises is what the checker does
  for (const [tol, units] of [[0.01, 'kg/h'], [1e-4, 'mol/L'], [3, 'kW']]) {
    assert.equal(checkAnswer(tol * 0.999, 0, tol, { units }).verdict, 'correct');
    assert.equal(checkAnswer(-tol * 0.999, 0, tol, { units }).verdict, 'correct');
    assert.notEqual(checkAnswer(tol * 1.001, 0, tol, { units }).verdict, 'correct');
  }
  // the answer key uses the same text
  const zero = { id: 'z', title: 'Z', course: 'meb', level: 1, type: 'numeric', prompt: 'p', data: [], hints: [], answer: { path: 'A:fermentation.results.isobutanol_titer', units: 'g/L', tolerance: 0.05 }, solution: ['s'] };
  const view = exerciseView(zero, DATA, 'A');
  if (!view.error && view.answer === 0) {
    assert.equal(answerKeyRow(zero, DATA, SCENARIOS, 'A').tolerance, '±0.05 g/L');
  }
});

test('the learning UI keeps no copies of shared helpers and uses no undocumented shell API', () => {
  const files = ['ui/learn.js', ...fs.readdirSync(path.join(SRC, 'ui/learn')).filter((f) => f.endsWith('.js')).map((f) => `ui/learn/${f}`)];
  assert.ok(files.length >= 10);
  const code = Object.fromEntries(files.map((f) => [f, fs.readFileSync(path.join(SRC, f), 'utf8')]));
  for (const [f, source] of Object.entries(code)) {
    const text = source.replace(/\/\*[\s\S]*?\*\//g, '').replace(/\/\/.*$/gm, '');   // comments may name what is not used
    // clipboard: the one helper is copyText of src/ui/dom.js
    assert.ok(!/navigator\.clipboard|execCommand/.test(text), `${f} has clipboard code of its own`);
    // scientific notation: sci() of src/ui/format.js
    assert.ok(!/toExponential|\$\{[^}]*\}×10/.test(text), `${f} formats scientific notation itself`);
    // the shell has no slot for the tour bar; the bar places itself from ui:layout
    assert.ok(!/tourBarSlot/.test(text), `${f} uses ui.tourBarSlot, which is not part of the shell contract`);
    // the scene API is reached through sceneAccess only (null-safe without WebGL)
    if (f !== 'ui/learn/scene.js') assert.ok(!/ctx\.scene\s*\.|ctx\.scene\?\./.test(text), `${f} calls the scene directly`);
    // never
    assert.ok(!/window\.print|\balert\(|\bconfirm\(|\bprompt\(/.test(text), `${f} uses a blocking browser dialog`);
  }
  assert.match(code['ui/learn/dom.js'], /export \{ copyText \} from '\.\.\/dom\.js';/);
  const shared = fs.readFileSync(path.join(SRC, 'ui/dom.js'), 'utf8');
  assert.match(shared, /export async function copyText\(text, \{ manual = true, title = /, 'the shared clipboard helper the learning UI imports');
  const shell = fs.readFileSync(path.join(SRC, 'ui/index.js'), 'utf8');
  assert.match(shell, /get has3D\(\)/); assert.match(shell, /refuse3D:/);
});

test('numbers the learning UI writes itself use the shared scientific notation', () => {
  assert.equal(sci(1e-4, 2), '1.0×10⁻⁴', 'the helper of src/ui/format.js');
  assert.equal(answerText(1e-4), '1.000×10⁻⁴');
  assert.equal(answerText(-2.5e-6), '−2.500×10⁻⁶');
  assert.equal(answerText(1.234e-7), '1.234×10⁻⁷');
  assert.equal(answerText(1e21), '1.000×10²¹');
  assert.equal(answerText(0.00123), '0.001230', 'ordinary sizes stay in plain notation');
  assert.equal(answerText(12345.678), '12,350');
  assert.equal(answerText(0), '0');
  assert.equal(answerText(NaN), '');
  // every form shown can be typed back
  for (const v of [1e-4, -2.5e-6, 1.234e-7, 1e21, 0.00123, 12345.678]) {
    const typed = parseAnswer(answerText(v));
    assert.ok(typed.ok, answerText(v));
    assert.equal(checkAnswer(typed.values, v, 0.01).verdict, 'correct', answerText(v));
  }
  // unit-slip messages: "3.6×10⁶ times", never "3.6×10^6" or "3.6e+6"
  const slip = checkAnswer(5 * 3.6e6, 5, 0.01, { units: 'MW' });
  assert.equal(slip.verdict, 'units');
  assert.match(slip.message, /about 3\.6×10⁶ times too large/);
  for (const f of [1e3, 3600, 1e6, 101325, 3.6e6]) {
    for (const x of [5 * f, 5 / f]) assert.ok(!/\^|e[+-]?\d/.test(checkAnswer(x, 5, 0.01, { units: 'kW' }).message.replace(/\b(?:the|are|one|see|use|time|times|large|size|sure|per|year|here)\b/gi, '')), checkAnswer(x, 5, 0.01, { units: 'kW' }).message);
  }
});

test('checkAnswer keeps the best reading of an ambiguous input', () => {
  assert.equal(checkAnswer(parseAnswer('1,234').values, 1234, 0.01).verdict, 'correct');
  assert.equal(checkAnswer(parseAnswer('1,234').values, 1.234, 0.01).verdict, 'correct');
  assert.equal(checkAnswer(parseAnswer('56,970').values, 56972, 0.01).value, 56970);
});

// ------------------------------------------------- glossary auto-linking

test('glossary matcher: whole words, case-insensitive, first occurrence per paragraph', () => {
  assert.equal(linked('The titer is high. A higher titer costs time.'), 'The [titer|titer] is high. A higher titer costs time.');
  assert.equal(linked('Titer and yield matter.'), '[Titer|titer] and [yield|yield] matter.');
  // not inside a longer word
  assert.equal(linked('The mashed potato is unyielding.'), 'The mashed potato is unyielding.');
  // a shared `seen` set makes several texts one paragraph
  const seen = new Set();
  assert.equal(linked('The azeotrope limits it.', seen), 'The [azeotrope|azeotrope] limits it.');
  assert.equal(linked('Past the azeotrope.', seen), 'Past the azeotrope.');
  // a term's own definition does not link to itself
  assert.ok(!matcher.segment('Titer is a concentration.', new Set(), 'titer').some((s) => s.term));
});

test('glossary matcher: longest match first, plurals, dashes, acronyms', () => {
  assert.equal(linked('A fed-batch run.'), 'A [fed-batch|fed-batch] run.');
  assert.equal(linked('The beer column boils the beer.'), 'The [beer column|beer-column] boils the [beer|beer].');
  assert.equal(linked('Seven glucose spikes were fed.'), 'Seven [glucose spikes|glucose-spike] were fed.');
  assert.equal(linked('The molecular sieves dry it.'), 'The [molecular sieves|molecular-sieve] dry it.');
  assert.equal(linked('Vapor-liquid equilibrium data.'), '[Vapor-liquid equilibrium|vle] data.');
  assert.equal(linked('Vapor–liquid equilibrium data.'), '[Vapor–liquid equilibrium|vle] data.');
  assert.equal(linked('Use the McCabe-Thiele method.'), 'Use the [McCabe-Thiele method|mccabe-thiele].');
  assert.equal(linked('The MPSP and the internal rate of return.'), 'The [MPSP|mpsp] and the [internal rate of return|irr].');
  // acronyms match in upper case only
  assert.equal(linked('We try our best.'), 'We try our best.');
  assert.equal(linked('TRY and OUR are acronyms.'), '[TRY|try] and [OUR|our] are acronyms.');
  // "PI" is the profitability index, but not in "PI controller"
  assert.equal(linked('A PI controller trims it; the PI is NPV over TCI.'), 'A PI controller trims it; the [PI|pi] is [NPV|npv] over [TCI|tci].');
  // the alias "rate" of Productivity is too common to link
  assert.equal(linked('The flow rate doubles.'), 'The flow rate doubles.');
});

test('glossary matcher: nothing is linked inside an equation or a number', () => {
  assert.equal(linked('Oxygen transfer: OTR = k_La (C* − C) caps growth.'), 'Oxygen transfer: OTR = k_La (C* − C) caps growth.');
  assert.equal(linked('Here COP = Q/W.'), 'Here COP = Q/W.');
  // a term glued to a number is part of a quantity, not a term
  assert.equal(linked('It is 5PI wide.'), 'It is 5PI wide.');
  for (const g of GLOSSARY) {
    // every term is recognised when written out, and resolves to an existing id
    const hits = matcher.mentions(`See ${g.term} here.`);
    assert.ok(hits.length >= 1, `"${g.term}" is not recognised in running text`);
    for (const id of hits) assert.ok(matcher.entry(id), `unknown id ${id}`);
    assert.ok(termForms(g).length >= 1);
  }
  assert.ok(matcher.mentions('See k_La here.').includes('kla'));
  assert.ok(matcher.mentions('The reflux ratio is low.').includes('reflux-ratio'));
});

test('foldText and glossary search ignore case and diacritics', () => {
  assert.equal(foldText('Café Crème — McCabe–Thiele'), 'cafe creme - mccabe-thiele');
  const ids = (q) => searchGlossary(GLOSSARY, q).map((g) => g.id);
  assert.equal(ids('mpsp')[0], 'mpsp');
  assert.equal(ids('MCCABE thiele')[0], 'mccabe-thiele');
  assert.ok(ids('alpha amylase').includes('alpha-amylase'));
  assert.ok(ids('azeotrópe').includes('azeotrope'));
  assert.ok(ids('discount rate').includes('irr'), 'definition text is searched');
  assert.deepEqual(ids('zzzzqq'), []);
  assert.equal(ids('').length, GLOSSARY.length);
  assert.equal(letterOf(GLOSSARY.find((g) => g.id === 'alpha-amylase')), 'A');
  assert.equal(letterOf(GLOSSARY.find((g) => g.id === 'kla')), 'K');
  for (const g of GLOSSARY) assert.match(letterOf(g), /^[A-Z]$/, g.id);
});

test('glossary search: accents fold on both sides, and a query that finds nothing never shows everything', () => {
  const ids = (q) => searchGlossary(GLOSSARY, q).map((g) => g.id);
  const all = GLOSSARY.length;
  // no query: the whole glossary. Only an empty box (or one with nothing but spaces) is "no query".
  for (const q of ['', '  ', '\t', null, undefined]) {
    assert.equal(queryWords(q), null, JSON.stringify(q));
    assert.equal(ids(q).length, all, JSON.stringify(q));
  }
  // an accented letter is the letter: same words, same results, and only terms with a word that starts with it
  assert.deepEqual(queryWords('é'), ['e']);
  assert.deepEqual(queryWords('É'), ['e']);
  assert.deepEqual(queryWords('  Naïve   Café '), ['naive', 'cafe']);
  assert.deepEqual(ids('é'), ids('e'));
  assert.deepEqual(ids('É'), ids('e'));
  const e = searchGlossary(GLOSSARY, 'é');
  assert.ok(e.length > 0 && e.length < all / 2, `"é" finds ${e.length} of ${all} terms`);
  for (const g of e) {
    const names = [g.term, ...(g.aka || []), g.id.replace(/-/g, ' ')].map(foldText).join(' | ');
    assert.match(names, /(^|[^a-z0-9])e/, `${g.id}: a word of the term or an alias starts with e`);
  }
  assert.ok(ids('é').includes('enzyme-burden'));
  // one and two letters never match inside words or definitions; three letters do
  assert.ok(ids('in').length < all / 2);
  assert.equal(ids('pi')[0], 'pi', 'a term that is the query comes first');
  assert.ok(ids('azeotr').includes('heteroazeotrope'));
  // nothing matches: no results, not all of them
  assert.deepEqual(ids('naïve'), []);
  assert.deepEqual(ids('%'), []);
  assert.deepEqual(ids('<b>x</b>'), []);
  assert.deepEqual(ids('<img src=x onerror=alert(1)>'), []);
  assert.deepEqual(ids('.*'), [], 'the query is text, not a pattern');
  assert.deepEqual(ids('(('), []);
  // characters that fold to nothing (a lone combining accent): a query, with no results
  assert.deepEqual(queryWords('\u0301'), []);
  assert.deepEqual(ids('\u0301'), []);
  assert.deepEqual(ids(' \u0301 \u0308 '), []);
  // the glossary's own accented and dashed names are found from plain typing, and the other way round
  assert.equal(ids('mccabe-thiele')[0], 'mccabe-thiele');
  assert.equal(ids('McCabe–Thiele')[0], 'mccabe-thiele');
  assert.equal(ids('ázéótrope')[0], 'azeotrope');
  for (const g of GLOSSARY) assert.ok(ids(g.term).includes(g.id), `${g.id}: found by its own name`);
});

// ------------------------------------------------------------ live text

test('renderLive fills placeholders and drops sentences with missing values', () => {
  const ok = renderLive('The plant takes {{stream.corn.F_mass | t/h | 1f}} t/h of corn.', DATA, SCENARIOS[0]);
  assert.equal(ok.complete, true);
  assert.match(ok.text, /^The plant takes \d+\.\d t\/h of corn\.$/);
  const part = renderLive('Good {{meta.operating_hours | 0f}} h. Bad {{stream.no_such_stream.F_mass}} kg/h. Also good.', DATA, SCENARIOS[0]);
  assert.equal(part.hidden, 1);
  assert.match(part.text, /^Good [\d,]+ h\. Also good\.$/);
  assert.deepEqual(part.missing, ['stream.no_such_stream.F_mass']);
  const none = renderLive('Only {{unit.NOPE.power}} kW.', DATA, SCENARIOS[0]);
  assert.equal(none.text, '');
  assert.equal(renderLive('', DATA, SCENARIOS[0]).text, '');
  assert.equal(renderLive('No placeholders, undefined behaviour is a phrase.', DATA, 'A').text, 'No placeholders, undefined behaviour is a phrase.');
});

test('splitSentences keeps placeholders, decimals and abbreviations whole', () => {
  const s = splitSentences('V406 has {{unit.V406.design.Number of reactors | 0f}} vessels of 3.5 m³. Each is cleaned (3 h), e.g. Monday. (This is a model.) Open the lab!');
  assert.equal(s.length, 4);
  assert.ok(s[0].includes('{{unit.V406.design.Number of reactors | 0f}}'));
  assert.ok(s[1].startsWith('Each is cleaned'));
  assert.deepEqual(splitSentences(''), []);
});

test('unit notes render cleanly for every unit in every scenario', () => {
  let shown = 0;
  for (const unit of DATA.units) {
    const { kind, info } = getUnitInfo(unit);
    assert.ok(kind && info, `${unit.id}: no content`);
    for (const sc of SCENARIOS) {
      const active = DATA.scenarios[sc].units?.[unit.id]?.active;
      if (!active) {
        const idle = renderLive(info.inactive || '', DATA, sc).text;
        assert.ok(!NO_RAW.test(idle), `${unit.id} [${sc}] inactive text: ${idle}`);
        continue;
      }
      for (const note of unitNoteTexts(info)) {
        if (!noteApplies(note, DATA, sc)) continue;
        const r = renderLive(note.text, DATA, sc);
        assert.equal(r.hidden, 0, `${unit.id} [${sc}]: a sentence was hidden (${r.missing})`);
        assert.ok(!NO_RAW.test(r.text), `${unit.id} [${sc}]: ${r.text}`);
        if (r.text) shown++;
      }
    }
  }
  assert.ok(shown > 100, `${shown} notes shown`);
});

// ------------------------------------------------------------ equations

test('mathTokens typesets variables, subscripts, superscripts and formulas', () => {
  const kinds = (plain) => mathTokens(plain).map((t) => (t.t === 'sub' || t.t === 'sup' ? `${t.t}(${t.tokens.map((x) => x.text).join('')})` : `${t.t}:${t.text}`));
  assert.deepEqual(kinds('τ = V / Q'), ['var:τ', 'text: = ', 'var:V', 'text: / ', 'var:Q']);
  assert.deepEqual(kinds('μ_max'), ['var:μ', 'sub(max)']);
  assert.deepEqual(kinds('k_La'), ['var:k', 'sub(L)', 'var:a']);
  assert.deepEqual(kinds('h_out,s'), ['var:h', 'sub(out,s)']);
  assert.deepEqual(kinds('A^(N+1)'), ['var:A', 'sup(N+1)']);
  assert.deepEqual(kinds('(1 + i)^-t').slice(-1), ['sup(−t)'.replace('−', '-')]);
  assert.deepEqual(kinds('C₂H₅OH + 3 O₂'), ['text:C₂H₅OH + 3 O₂']);
  assert.deepEqual(kinds('ΔT'), ['text:Δ', 'var:T']);
  assert.deepEqual(kinds('Wᵢ'), ['var:Wᵢ']);
  assert.deepEqual(kinds('exp(−k_E·E)'), ['text:exp(−', 'var:k', 'sub(E)', 'text:·', 'var:E', 'text:)']);
  assert.deepEqual(equationLines('a = b ; c = d'), ['a = b', 'c = d']);
  for (const [kind, info] of Object.entries(KIND_INFO)) {
    for (const eq of info.equations) {
      for (const line of equationLines(eq.plain)) {
        const flat = (toks) => toks.map((t) => (t.tokens ? flat(t.tokens) : t.text)).join('');
        const text = flat(mathTokens(line));
        assert.ok(text.length > 0, `${kind}: ${eq.label}`);
        // every "_" and "^" of the plain form became a sub- or superscript
        assert.ok(!/[_^]/.test(text), `${kind}: "${line}" leaves markup in "${text}"`);
      }
    }
  }
});

// -------------------------------------------------------- progress store

function fakeStorage(initial = {}) {
  const map = new Map(Object.entries(initial));
  return {
    getItem: (k) => (map.has(k) ? map.get(k) : null),
    setItem: (k, v) => { map.set(k, String(v)); },
    removeItem: (k) => { map.delete(k); },
    map,
  };
}

test('progress store records attempts, hints, solved state and survives a reload', () => {
  const storage = fakeStorage();
  const p = createProgressStore(storage, 'k');
  assert.equal(p.persistent, true);
  assert.equal(p.status('x'), 'new');
  p.recordHint('x', 1);
  assert.equal(p.status('x'), 'attempted');
  p.recordAttempt('x', { correct: false, answer: '12', scenario: 'A' });
  p.recordAttempt('x', { correct: true, answer: '12,5', scenario: 'A' });
  p.recordAttempt('x', { correct: true, answer: '9', scenario: 'B' });
  p.recordHint('x', 2);
  p.recordHint('x', 1);
  const r = p.exercise('x');
  assert.deepEqual([r.attempts, r.hints, r.solved, r.last, r.lastScenario], [3, 2, true, '9', 'B']);
  assert.deepEqual(r.solvedIn, ['A', 'B']);
  assert.equal(p.status('x'), 'solved');
  p.recordReveal('y');
  assert.equal(p.status('y'), 'attempted');
  p.recordStop('t', 0, 3); p.recordStop('t', 2, 3);
  assert.deepEqual(p.tour('t'), { seen: [0, 2], done: false, last: 2 });
  p.recordStop('t', 1, 3);
  assert.equal(p.tour('t').done, true);
  p.setSection('card.notes', false);
  // a new store on the same storage reads everything back
  const q = createProgressStore(storage, 'k');
  assert.equal(q.status('x'), 'solved');
  assert.equal(q.exercise('x').attempts, 3);
  assert.equal(q.tour('t').done, true);
  assert.equal(q.section('card.notes', true), false);
  assert.equal(q.section('never.set', true), true);
  // reset
  let events = 0;
  q.on(() => { events++; });
  q.reset('exercises');
  assert.equal(q.status('x'), 'new');
  assert.equal(q.tour('t').done, true, 'tours are kept by reset("exercises")');
  q.reset();
  assert.equal(q.tour('t').done, false);
  assert.equal(events, 2);
});

test('progress store falls back to memory when storage is missing, broken or corrupt', () => {
  const none = createProgressStore(null);
  assert.equal(none.persistent, false);
  none.recordAttempt('x', { correct: true, answer: '1', scenario: 'A' });
  assert.equal(none.status('x'), 'solved');

  const throwing = { getItem() { throw new Error('denied'); }, setItem() { throw new Error('denied'); } };
  const t = createProgressStore(throwing);
  assert.equal(t.persistent, false);
  t.recordHint('x', 1);
  assert.equal(t.status('x'), 'attempted');

  const corrupt = createProgressStore(fakeStorage({ k: '{not json' }), 'k');
  assert.equal(corrupt.status('x'), 'new');
  corrupt.recordAttempt('x', { correct: false, answer: '1', scenario: 'A' });
  assert.equal(corrupt.status('x'), 'attempted');

  // storage that fills up later: the store keeps working in memory
  let calls = 0;
  const quota = { getItem: () => null, setItem() { if (++calls > 1) throw new Error('quota'); } };
  const s = createProgressStore(quota);
  assert.equal(s.persistent, true);
  s.recordAttempt('x', { correct: true, answer: '1', scenario: 'A' });
  assert.equal(s.persistent, false);
  assert.equal(s.status('x'), 'solved');
});

// ------------------------------------------------------------ deep links

test('parseLearnHash accepts only plain #tour-, #exercise- and #glossary- hashes of known ids', () => {
  const known = { tours: TOURS.map((t) => t.id), exercises: EXERCISES.map((e) => e.id), glossary: GLOSSARY.map((g) => g.id) };
  const tour = TOURS[0].id;
  assert.deepEqual(parseLearnHash(`#tour-${tour}`, known), { kind: 'tour', id: tour, stop: 0 });
  assert.deepEqual(parseLearnHash(`tour-${tour}-3`, known), { kind: 'tour', id: tour, stop: 2 });
  assert.deepEqual(parseLearnHash(`#exercise-${EXERCISES[0].id}`, known), { kind: 'exercise', id: EXERCISES[0].id });
  assert.deepEqual(parseLearnHash('#glossary-mpsp', known), { kind: 'glossary', id: 'mpsp' });
  for (const h of ['', '#', '#tour-', '#tour-nope', '#exercise-nope', '#glossary-nope', '#unit=V406&theme=dark', '#V406',
    `#tour-${tour}?x=1`, `#tour-${tour}/2`, '#glossary-mpsp&x', `#tour-${tour}-0`]) {
    assert.equal(parseLearnHash(h, known), null, h);
  }
});

test('every link the UI hands out opens its target in a fresh tab, without the welcome dialog', () => {
  // "Copy link" of an exercise is `<page>#exercise-<id>` (runtime.linkTo). In a
  // fresh tab the shell shows its first-run welcome unless the hash is a deep
  // link (the `deepLinked` pattern in src/ui/index.js); the browser run of this
  // is described in the hand-over notes of the learning UI.
  const shell = fs.readFileSync(path.join(SRC, 'ui/index.js'), 'utf8');
  // the shell asks this module's own parser, behind a prefix pattern of its own
  assert.match(shell, /import \{ parseLearnHash \} from '\.\/learn\/model\.js';/);
  const m = /const kind = \/(.+?)\/\.exec\(location\.hash\)/.exec(shell);
  assert.ok(m, 'the shell reads the kind of a deep link from the location hash');
  const prefix = new RegExp(m[1]);
  assert.match(shell, /const deepLinked = !!kind && !!parseLearnHash\(location\.hash,/);
  assert.match(shell, /if \(!deepLinked && .*showWelcome\(/);
  const deepLinked = { test: (hash) => prefix.test(hash) && !!parseLearnHash(hash, known) };
  const known = { tours: TOURS.map((t) => t.id), exercises: EXERCISES.map((e) => e.id), glossary: GLOSSARY.map((g) => g.id) };
  const links = [
    ...EXERCISES.map((e) => [`#exercise-${e.id}`, { kind: 'exercise', id: e.id }]),
    ...TOURS.map((t) => [`#tour-${t.id}`, { kind: 'tour', id: t.id, stop: 0 }]),
    ...TOURS.map((t) => [`#tour-${t.id}-${t.stops.length}`, { kind: 'tour', id: t.id, stop: t.stops.length - 1 }]),
    ...GLOSSARY.map((g) => [`#glossary-${g.id}`, { kind: 'glossary', id: g.id }]),
  ];
  for (const [hash, target] of links) {
    assert.deepEqual(parseLearnHash(hash, known), target, hash);
    assert.ok(deepLinked.test(hash), `${hash} must not be covered by the welcome dialog`);
  }
  assert.ok(!deepLinked.test('') && !deepLinked.test('#unit=V406'), 'a plain visit still gets the welcome');
  assert.ok(!deepLinked.test('#tour-nope') && !deepLinked.test('#exercise-'), 'and so does a link to nothing');
});

// -------------------------------------------------------------- tours

function fakeHost(initial = {}) {
  const state = { scenario: 'A', overlay: 'none', selection: null, reducedMotion: false, ...initial };
  const log = [];
  const toasts = [];
  let session = null;
  const host = {
    state, log, toasts,
    getState: () => state,
    setState(patch) {
      for (const [k, v] of Object.entries(patch)) {
        if (JSON.stringify(state[k]) === JSON.stringify(v)) continue;
        state[k] = v;
        log.push(['state', k, v]);
        session?.noteUserChange(k, v);   // what the bus does in the app
      }
    },
    emit(type, payload) {
      log.push([type, payload]);
      if (type === 'scene:highlight') session?.noteUserChange('highlight', payload);
    },
    toast: (message, kind) => toasts.push({ message, kind }),
    scenarioIds: ['A', 'B', 'C'],
    scenarioLabel: (id) => `<${id}>`,
    progress: [],
    onProgress: (id, i, n) => host.progress.push([id, i, n]),
    bind(s) { session = s; },
    /** A change made by the student, outside the session. */
    user(patch) { host.setState(patch); },
  };
  return host;
}

const TOUR = {
  id: 't', title: 'T', scenario: 'A',
  stops: [
    { title: 's0', focus: { type: 'unit', id: 'U0' }, highlight: { units: ['U0', 'U1'], streams: ['x'] }, overlay: 'temperature', text: 'a' },
    { title: 's1', focus: { type: 'stream', id: 'x' }, text: 'b' },
    { title: 's2', focus: { type: 'unit', id: 'U2' }, scenario: 'B', overlay: 'none', text: 'c' },
    { title: 's3', focus: { type: 'area', id: 'ar' }, pose: { position: [1, 2, 3], target: [0, 0, 0] }, text: 'd' },
    { title: 's4', focus: { type: 'unit', id: 'U4' }, scenario: 'C', text: 'e' },
  ],
};
const lastOf = (log, type) => [...log].reverse().find((e) => e[0] === type)?.[1];

test('tourPlan: the scenario follows the content rule; unknown scenarios become null', () => {
  assert.deepEqual(tourPlan(TOUR, ['A', 'B', 'C']).map((p) => p.scenario), ['A', 'A', 'B', 'B', 'C']);
  assert.deepEqual(tourPlan(TOUR, ['A', 'C']).map((p) => p.scenario), ['A', 'A', null, null, 'C']);
  assert.deepEqual(tourPlan(TOUR).map((p) => p.scenario), ['A', 'A', 'B', 'B', 'C']);
});

test('tourPlan: overlay, cutaway, comparison and highlight belong to one stop and are not inherited', () => {
  // a stop without an overlay shows none, whatever the stop before it showed
  assert.deepEqual(tourPlan(TOUR, ['A', 'B', 'C']).map((p) => p.overlay), ['temperature', 'none', 'none', 'none', 'none']);
  const tour = {
    id: 'k', scenario: 'A',
    stops: [
      { title: 'a', overlay: 'heat_duty', cutaway: true, compare: 'B', highlight: { units: ['U'], streams: ['s'] }, text: '' },
      { title: 'b', text: '' },
      { title: 'c', overlay: 'keep', text: '' },                   // nothing to keep: the stop before had none
      { title: 'd', overlay: 'power', text: '' },
      { title: 'e', keep: ['overlay'], text: '' },                 // explicitly keeps "power"
      { title: 'f', overlay: 'keep', text: '' },                   // and again
      { title: 'g', compare: 'A', text: '' },                      // comparing a scenario with itself is no comparison
      { title: 'h', compare: 'missing', text: '' },
    ],
  };
  const plan = tourPlan(tour, ['A', 'B']);
  assert.deepEqual(plan.map((p) => p.overlay), ['heat_duty', 'none', 'none', 'power', 'power', 'power', 'none', 'none']);
  assert.deepEqual(plan.map((p) => p.cutaway), [true, false, false, false, false, false, false, false]);
  assert.deepEqual(plan.map((p) => p.compare), ['B', null, null, null, null, null, null, null]);
  assert.deepEqual(plan.map((p) => p.highlight), [{ units: ['U'], streams: ['s'] }, ...Array(7).fill({ units: [], streams: [] })]);
  // in the shipped tours no stop inherits an overlay: every plan entry is the stop's own value
  for (const t of TOURS) {
    tourPlan(t, SCENARIOS).forEach((step, i) => {
      const own = t.stops[i].overlay;
      if (own !== 'keep' && !t.stops[i].keep?.includes('overlay')) assert.equal(step.overlay, own || 'none', `${t.id} stop ${i + 1}`);
    });
  }
});

test('stopHighlight adds the outlet streams of the focused unit that the stop itself reads', () => {
  const outs = (id) => ({ DEC: ['org', 'aq'], COL: ['top'] }[id] || []);
  const stop = {
    focus: { type: 'unit', id: 'DEC' }, highlight: { units: ['DEC'], streams: ['feed'] },
    text: 'Organic layer {{stream.org.F_mass | 0f}} kg/h from a feed of {{stream.feed.F_mass | 0f}}; column top {{stream.top.F_mass}}.',
    question: { prompt: 'p', answer: 'Aqueous: {{@B:stream.aq.massfrac.Water | %0}}.' },
  };
  assert.deepEqual(stopOutlets(stop, outs), ['org', 'aq']);
  assert.deepEqual(stopHighlight(stop, outs), { units: ['DEC'], streams: ['feed', 'org', 'aq'] });
  assert.deepEqual(stopHighlight(stop), { units: ['DEC'], streams: ['feed'] }, 'no stream topology: content only');
  // a stop that lists no highlight gets none, and a stream focus has no outlets
  assert.deepEqual(stopHighlight({ ...stop, highlight: undefined }, outs), { units: [], streams: [] });
  assert.deepEqual(stopOutlets({ ...stop, focus: { type: 'stream', id: 'org' } }, outs), []);
  // against the data: the decanter stop of the isobutanol tour shows both layers
  const tour = TOURS.find((t) => t.id === 'isobutanol-recovery');
  const unitOuts = (id) => DATA.units.find((u) => u.id === id)?.outs || [];
  const jump = tour.stops.find((st) => /decanter jumps/i.test(st.title));
  const hl = stopHighlight(jump, unitOuts);
  for (const id of unitOuts(jump.focus.id)) assert.ok(hl.streams.includes(id), `outlet ${id} is highlighted`);
});

test('tour session: each stop applies scenario, overlay, selection, highlight and camera', () => {
  const host = fakeHost({ scenario: 'C', overlay: 'pressure', selection: { type: 'unit', id: 'MINE' } });
  const s = createTourSession(host);
  host.bind(s);
  assert.equal(s.active, false);
  assert.equal(s.next(), false);
  assert.equal(s.start(TOUR, 0), true);
  assert.equal(s.active, true);
  assert.deepEqual([s.index, s.count, s.scenario], [0, 5, 'A']);
  assert.deepEqual([host.state.scenario, host.state.overlay], ['A', 'temperature']);
  assert.deepEqual(host.state.selection, { type: 'unit', id: 'U0' });
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: ['U0', 'U1'], streams: ['x'] });
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'U0' });
  assert.equal(host.toasts.length, 1, 'the scenario switch is announced');
  assert.match(host.toasts[0].message, /<A>/);
  assert.deepEqual(host.progress.at(-1), ['t', 0, 5]);

  // stop 1: no highlight and no overlay of its own -> both cleared; the scenario stays; no new toast
  assert.equal(s.next(), true);
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: [], streams: [] });
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'stream', id: 'x' });
  assert.deepEqual(host.state.selection, { type: 'stream', id: 'x' });
  assert.deepEqual([host.state.scenario, host.state.overlay], ['A', 'none']);
  assert.equal(host.toasts.length, 1);

  // stop 2 switches scenario (it stays for the stops after it)
  s.next();
  assert.deepEqual([host.state.scenario, host.state.overlay, s.scenario], ['B', 'none', 'B']);
  assert.equal(host.toasts.length, 2);
  // stop 3 keeps scenario B and flies to an explicit pose
  s.next();
  assert.equal(host.state.scenario, 'B');
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: TOUR.stops[3].pose });
  assert.deepEqual(host.state.selection, { type: 'area', id: 'ar' });
  // going back recomputes the scenario from the start of the tour
  assert.equal(s.goTo(0), true);
  assert.deepEqual([host.state.scenario, host.state.overlay, s.scenario], ['A', 'temperature', 'A']);
  assert.equal(s.goTo(1), true);
  assert.deepEqual([host.state.scenario, host.state.overlay, s.scenario], ['A', 'none', 'A']);
  assert.equal(s.goTo(1), false, 'already there');
  s.goTo(99);
  assert.deepEqual([s.index, host.state.scenario], [4, 'C']);
  assert.equal(s.next(), false, 'no stop after the last');
  s.restart();
  assert.deepEqual([s.index, host.state.scenario], [0, 'A']);
  assert.equal(s.back(), false);

  // exit restores what the student had
  assert.equal(s.exit(), true);
  assert.equal(s.active, false);
  assert.deepEqual([host.state.scenario, host.state.overlay], ['C', 'pressure']);
  assert.deepEqual(host.state.selection, { type: 'unit', id: 'MINE' });
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: [], streams: [] });
  assert.deepEqual(lastOf(host.log, 'learn:tour-end'), { id: 't' });
  assert.match(host.toasts.at(-1).message, /back in scenario <C>/);
  assert.equal(s.exit(), false);
});

test('tour session: starts at a given stop, restores the highlight, respects reduced motion', () => {
  const host = fakeHost({ scenario: 'A', reducedMotion: true });
  const s = createTourSession(host);
  host.bind(s);
  host.emit('scene:highlight', { units: ['MINE'], streams: [] });     // the student's own highlight
  s.start(TOUR, 3);
  assert.deepEqual([s.index, host.state.scenario, host.state.overlay], [3, 'B', 'none']);
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: TOUR.stops[3].pose, duration: 0 });
  s.exit();
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: ['MINE'], streams: [] });
  assert.equal(host.state.scenario, 'A');
  // out-of-range and non-numeric start indices are clamped
  s.start(TOUR, -4); assert.equal(s.index, 0); s.exit();
  s.start(TOUR, NaN); assert.equal(s.index, 0); s.exit();
  s.start(TOUR, 99); assert.equal(s.index, 4); s.exit();
  assert.equal(s.start(null), false);
  assert.equal(s.start({ id: 'empty', stops: [] }), false);
});

test('tour session: a change the student makes during the tour is what exit restores', () => {
  const host = fakeHost({ scenario: 'C', overlay: 'pressure' });
  const s = createTourSession(host);
  host.bind(s);
  const seen = [];
  s.on((ev) => seen.push(ev.type));
  s.start(TOUR, 0);
  host.user({ scenario: 'B' });                       // the student switches scenario mid-tour
  host.user({ overlay: 'power' });
  host.user({ selection: { type: 'unit', id: 'CLICKED' } });
  assert.ok(seen.includes('user-scenario'));
  assert.equal(s.scenario, 'A', 'the stop still describes scenario A');
  assert.equal(host.state.overlay, 'power', 'the student may look at another overlay during a stop');
  s.reapply();
  assert.deepEqual([host.state.scenario, host.state.overlay], ['A', 'temperature'], 'showing the stop again puts its own state back');
  host.user({ overlay: 'power' });
  s.next();
  assert.equal(host.state.overlay, 'none', 'the next stop does not inherit what the student picked');
  host.user({ overlay: 'power' });
  s.exit();
  assert.deepEqual([host.state.scenario, host.state.overlay], ['B', 'power']);
  assert.deepEqual(host.state.selection, { type: 'unit', id: 'CLICKED' });
});

test('tour session: every stop sets overlay, cutaway, comparison and highlight from itself, by any route', () => {
  const tour = {
    id: 'h', scenario: 'A',
    stops: [
      { title: 'a', focus: { type: 'unit', id: 'U0' }, overlay: 'heat_duty', cutaway: true, compare: 'B', highlight: { units: ['U0'], streams: ['s'] }, text: '' },
      { title: 'b', focus: { type: 'unit', id: 'U1' }, text: '' },
      { title: 'c', focus: { type: 'unit', id: 'U2' }, overlay: 'power', text: '' },
      { title: 'd', focus: { type: 'unit', id: 'U3' }, overlay: 'keep', text: '' },
    ],
  };
  const shown = (host) => ({
    scenario: host.state.scenario, overlay: host.state.overlay, cutaway: host.state.cutaway,
    compare: host.state.compareScenario, selection: host.state.selection, highlight: lastOf(host.log, 'scene:highlight'),
  });
  const visit = (route, before = {}) => {
    const host = fakeHost({ scenario: 'C', overlay: 'pressure', cutaway: false, compareScenario: null, ...before });
    const s = createTourSession(host);
    host.bind(s);
    s.start(tour, route[0]);
    for (const i of route.slice(1)) s.goTo(i);
    return { host, s, state: shown(host) };
  };
  // stop 0 turns everything on
  assert.deepEqual(visit([0]).state, {
    scenario: 'A', overlay: 'heat_duty', cutaway: true, compare: 'B',
    selection: { type: 'unit', id: 'U0' }, highlight: { units: ['U0'], streams: ['s'] },
  });
  // stop 1 mentions none of it: all of it is off, although the stop before had it on
  const plain = { scenario: 'A', overlay: 'none', cutaway: false, compare: null, selection: { type: 'unit', id: 'U1' }, highlight: { units: [], streams: [] } };
  assert.deepEqual(visit([0, 1]).state, plain);
  // the same stop reached directly, backwards, or from a plant the student had set up differently
  assert.deepEqual(visit([1]).state, plain);
  assert.deepEqual(visit([3, 2, 1]).state, plain);
  assert.deepEqual(visit([1], { overlay: 'heat_duty', cutaway: true, compareScenario: 'B' }).state, plain);
  // what the student switches on during a stop does not leak into the next one
  const { host, s } = visit([1]);
  host.user({ cutaway: true });
  host.user({ compareScenario: 'B' });
  host.user({ overlay: 'water' });
  s.next();
  assert.deepEqual([host.state.overlay, host.state.cutaway, host.state.compareScenario], ['power', false, null]);
  // "keep" is the one explicit exception, and it is the same by any route
  assert.equal(visit([2, 3]).state.overlay, 'power');
  assert.equal(visit([3]).state.overlay, 'power');
  assert.equal(visit([0, 3]).state.overlay, 'power');
  // leaving puts back the plant as it was before the tour
  const left = visit([0, 1, 2], { overlay: 'pressure', cutaway: true, compareScenario: 'B' });
  left.s.exit();
  assert.deepEqual([left.host.state.scenario, left.host.state.overlay, left.host.state.cutaway, left.host.state.compareScenario], ['C', 'pressure', true, 'B']);
  // a host without cutaway or comparison state is left alone
  const bare = fakeHost({ scenario: 'A', overlay: 'none' });
  const sb = createTourSession(bare);
  bare.bind(sb);
  sb.start(tour, 0);
  assert.ok(!('cutaway' in bare.state) && !('compareScenario' in bare.state));
  sb.exit();
  assert.ok(!('cutaway' in bare.state) && !('compareScenario' in bare.state));
});

test('stopCamera: a low unit is asked for as an isolated close-up; content can decide for itself', () => {
  const sizes = { DEC: { w: 5.4, d: 2.9, h: 2.6 }, PUMP: { w: 1.6, d: 0.7, h: 1 }, COL: { w: 4, d: 4, h: 30 } };
  const sizeOf = (id) => sizes[id] || null;
  const unit = (id, more = {}) => ({ focus: { type: 'unit', id }, ...more });
  assert.deepEqual(stopCamera(unit('DEC'), sizeOf), { type: 'unit', id: 'DEC', closeUp: true, isolate: true });
  assert.deepEqual(stopCamera(unit('PUMP'), sizeOf), { type: 'unit', id: 'PUMP', closeUp: true, isolate: true });
  assert.deepEqual(stopCamera(unit('COL'), sizeOf), { type: 'unit', id: 'COL' }, 'a tall unit keeps the standard framing');
  assert.ok(LOW_UNIT_M > 2.6 && LOW_UNIT_M < 30);
  // content markers win over the size rule
  assert.deepEqual(stopCamera(unit('COL', { closeUp: true }), sizeOf), { type: 'unit', id: 'COL', closeUp: true, isolate: true });
  assert.deepEqual(stopCamera(unit('COL', { closeUp: true, isolate: false }), sizeOf), { type: 'unit', id: 'COL', closeUp: true });
  assert.deepEqual(stopCamera(unit('DEC', { closeUp: false }), sizeOf), { type: 'unit', id: 'DEC' });
  assert.deepEqual(stopCamera(unit('DEC', { isolate: false }), sizeOf), { type: 'unit', id: 'DEC', closeUp: true });
  // no size known (no scene), a failing lookup: the standard request
  assert.deepEqual(stopCamera(unit('DEC')), { type: 'unit', id: 'DEC' });
  assert.deepEqual(stopCamera(unit('GONE'), sizeOf), { type: 'unit', id: 'GONE' });
  assert.deepEqual(stopCamera(unit('DEC'), () => { throw new Error('no scene'); }), { type: 'unit', id: 'DEC' });
  // streams, areas, authored poses and stops without a focus are not second-guessed
  assert.deepEqual(stopCamera({ focus: { type: 'stream', id: 'feed' } }, sizeOf), { type: 'stream', id: 'feed' });
  assert.deepEqual(stopCamera({ focus: { type: 'area', id: '200' }, closeUp: true }, sizeOf), { type: 'area', id: '200' });
  const pose = { position: [1, 2, 3], target: [0, 0, 0] };
  assert.deepEqual(stopCamera({ focus: { type: 'unit', id: 'DEC' }, pose }, sizeOf), { type: 'pose', pose });
  assert.equal(stopCamera({ text: 'x' }, sizeOf), null);
  assert.equal(stopCamera({ focus: { type: 'unit' } }, sizeOf), null);
});

test('tour session: a low focused unit gets an isolated close-up with its outlets marked; isolation never outlives its stop', () => {
  const tour = {
    id: 'c', scenario: 'A',
    stops: [
      { title: 'low, own highlight', focus: { type: 'unit', id: 'DEC' }, highlight: { units: ['DEC', 'MIX'], streams: ['feed'] }, text: '{{stream.org.F_mass}}' },
      { title: 'low, no highlight', focus: { type: 'unit', id: 'DEC' }, text: 'Layers {{stream.org.F_mass}} and {{stream.aq.F_mass}}.' },
      { title: 'tall', focus: { type: 'unit', id: 'COL' }, text: 'x' },
      { title: 'no focus', text: 'x' },
      { title: 'authored pose', focus: { type: 'unit', id: 'DEC' }, pose: { position: [1, 2, 3], target: [0, 0, 0] }, text: 'x' },
    ],
  };
  const host = fakeHost({ scenario: 'A', overlay: 'none', reducedMotion: false });
  const isolations = [];
  host.outletsOf = (id) => (id === 'DEC' ? ['org', 'aq'] : []);
  host.unitSize = (id) => (id === 'DEC' ? { w: 5.4, d: 2.9, h: 2.6 } : id === 'COL' ? { w: 4, d: 4, h: 30 } : null);
  host.isolate = (id) => isolations.push(id);
  const s = createTourSession(host);
  host.bind(s);
  const cameras = () => host.log.filter((e) => e[0] === 'camera:focus').length;
  s.start(tour, 0);
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'DEC', closeUp: true, isolate: true });
  assert.equal(cameras(), 1, 'one camera request per stop');
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: ['DEC', 'MIX'], streams: ['feed', 'org'] }, 'the content highlight plus the outlet the text reads');
  s.next();
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: ['DEC'], streams: ['org', 'aq'] }, 'no highlight in the content: the unit and its outlets');
  s.next();
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'COL' }, 'the scene ends the isolation with this plain request');
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: [], streams: [] }, 'no close-up, nothing marked');
  assert.deepEqual(isolations, []);
  s.next();
  assert.equal(cameras(), 3, 'a stop without a focus does not move the camera');
  assert.deepEqual(isolations, [null], 'but it ends an isolation left by the stop before');
  s.next();
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: { position: [1, 2, 3], target: [0, 0, 0] } }, 'an authored pose is not second-guessed');
  // looking again repeats the stop's own camera request
  s.goTo(1);
  const before = cameras();
  assert.equal(s.lookAgain(), true);
  assert.equal(cameras(), before + 1);
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'DEC', closeUp: true, isolate: true });
  s.goTo(3);
  assert.equal(s.lookAgain(), false, 'nothing to look at in a stop without a focus');
  // reduced motion: the camera jumps
  host.state.reducedMotion = true;
  s.goTo(0);
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'DEC', closeUp: true, isolate: true, duration: 0 });
  // leaving the tour ends the isolation; a scene without isolation never breaks the tour
  isolations.length = 0;
  s.exit();
  assert.deepEqual(isolations, [null]);
  assert.equal(s.lookAgain(), false);
  host.isolate = () => { throw new Error('no isolation in this scene'); };
  host.unitSize = () => { throw new Error('no scene'); };
  assert.equal(s.start(tour, 3), true);
  assert.equal(s.goTo(1), true);
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'unit', id: 'DEC', duration: 0 });
  assert.deepEqual(lastOf(host.log, 'scene:highlight'), { units: [], streams: [] });
  assert.equal(s.exit(), true);
});

test('tour session: leaving a tour flies the camera back to where it stood before the tour', () => {
  const before = { position: [10, 20, 30], target: [1, 2, 3] };
  const host = fakeHost({ scenario: 'C', overlay: 'pressure', reducedMotion: false });
  let pose = before;
  let reads = 0;
  host.getPose = () => { reads++; return pose; };
  const s = createTourSession(host);
  host.bind(s);
  s.start(TOUR, 0);
  assert.equal(reads, 1, 'the pose is read once, when the tour starts');
  pose = { position: [0, 5, 0], target: [0, 0, 0] };      // the tour and the student move the camera
  s.next(); s.next();
  assert.deepEqual(s.saved.pose, before, 'what is remembered does not follow the camera');
  s.exit();
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: before });
  assert.deepEqual([host.state.scenario, host.state.overlay], ['C', 'pressure'], 'along with the rest of the student\'s state');
  assert.equal(host.log.filter((e) => e[0] === 'camera:focus' && e[1].type === 'pose' && e[1].pose === TOUR.stops[3].pose).length, 0);
  // the remembered pose is a copy: later changes of the scene's object do not reach it
  before.position[0] = 999;
  pose = before;
  s.start(TOUR, 1);
  before.position[0] = 10;
  s.exit();
  assert.deepEqual(lastOf(host.log, 'camera:focus').pose.position, [999, 20, 30]);
  // reduced motion: the camera cuts back
  host.state.reducedMotion = true;
  s.start(TOUR, 0);
  s.exit();
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: before, duration: 0 });
  host.state.reducedMotion = false;
  // one tour replacing another: no flight back in between, and the second gives back the pose from before the first
  const first = { position: [7, 7, 7], target: [0, 0, 0] };
  pose = first;
  s.start(TOUR, 0);
  pose = { position: [1, 1, 1], target: [0, 0, 0] };
  const mark = host.log.length;
  s.start({ id: 'u', scenario: 'A', stops: [{ title: 'only', focus: { type: 'unit', id: 'Z' }, text: 'z' }] });
  assert.deepEqual(host.log.slice(mark).filter((e) => e[0] === 'camera:focus').map((e) => e[1].type), ['unit']);
  s.exit();
  assert.deepEqual(lastOf(host.log, 'camera:focus'), { type: 'pose', pose: first });
  // no pose to read (no scene, an old scene, a broken answer): the tour runs and exit does not move the camera
  for (const getPose of [undefined, () => null, () => ({ position: [1, 2], target: [0, 0, 0] }), () => ({ position: [1, 2, NaN], target: [0, 0, 0] }), () => { throw new Error('no scene'); }]) {
    const h2 = fakeHost({ scenario: 'A' });
    if (getPose) h2.getPose = getPose;
    const s2 = createTourSession(h2);
    h2.bind(s2);
    assert.equal(s2.start(TOUR, 0), true);
    assert.equal(s2.saved.pose, null);
    s2.next();
    assert.equal(s2.exit(), true);
    assert.deepEqual(lastOf(h2.log, 'camera:focus'), { type: 'stream', id: 'x' }, 'the last camera request is the last stop\'s');
  }
});

test('sceneAccess never assumes a scene: null, missing methods, throwing methods and odd answers', () => {
  const none = sceneAccess(() => null);
  assert.equal(none.available(), false, 'ctx.scene === null is the application running without its 3D view');
  assert.equal(none.unitSize('V406'), null);
  assert.equal(none.getPose(), null);
  assert.equal(none.isolate(null), undefined);
  assert.equal(none.isolate('V406'), undefined);
  // not attached yet, or a page whose "scene" only listens to the bus: available, and still nothing assumed
  for (const scene of [undefined, {}, { listUnits: 3, getPose: null }]) {
    const a = sceneAccess(() => scene);
    assert.equal(a.available(), true);
    assert.equal(a.unitSize('V406'), null);
    assert.equal(a.getPose(), null);
    a.isolate(null);
  }
  const broken = sceneAccess(() => ({
    listUnits() { throw new Error('lost context'); }, getPose() { throw new Error('lost context'); }, isolate() { throw new Error('lost context'); },
  }));
  assert.equal(broken.unitSize('V406'), null);
  assert.equal(broken.getPose(), null);
  broken.isolate(null);
  assert.equal(sceneAccess(() => { throw new Error('no ctx'); }).unitSize('V406'), null);
  const odd = sceneAccess(() => ({ listUnits: () => [null, { id: 'A' }, { id: 'B', w: 1, d: 2, h: 'tall' }, { id: 'C', w: 1, d: 2, h: 3, more: true }], getPose: () => ({ position: [1, 2, 3] }) }));
  assert.equal(odd.unitSize('A'), null);
  assert.equal(odd.unitSize('B'), null);
  assert.deepEqual(odd.unitSize('C'), { w: 1, d: 2, h: 3 });
  assert.equal(odd.unitSize('nope'), null);
  assert.equal(odd.getPose(), null);
  // a working scene: the answers are copies
  const pose = { position: [1, 2, 3], target: [4, 5, 6] };
  const calls = [];
  const ok = sceneAccess(() => ({ listUnits: () => [{ id: 'U202', w: 5.4, d: 2.9, h: 2.6 }], getPose: () => pose, isolate: (id) => calls.push(id) }));
  assert.deepEqual(ok.unitSize('U202'), { w: 5.4, d: 2.9, h: 2.6 });
  assert.deepEqual(ok.getPose(), pose);
  assert.notEqual(ok.getPose().position, pose.position);
  ok.isolate(null); ok.isolate('U202');
  assert.deepEqual(calls, [null, 'U202']);
  // the scene is read at every call (main.js sets ctx.scene after the shell exists)
  const ctx = {};
  // the shell's own flag (ui.has3D) switches the 3D view off too, and its refuse3D() is the message to show
  const said = [];
  const ui = { has3D: true, refuse3D() { said.push('refused'); return !this.has3D; } };
  const withShell = sceneAccess(() => ({}), () => ui);
  assert.equal(withShell.available(), true);
  assert.equal(withShell.refuse(), false, 'the shell does not refuse while it has a 3D view');
  ui.has3D = false;
  assert.equal(withShell.available(), false);
  assert.equal(withShell.refuse(), true);
  assert.deepEqual(said, ['refused', 'refused']);
  assert.equal(sceneAccess(() => null).refuse(), false, 'no shell: the caller shows its own message');
  assert.equal(sceneAccess(() => null, () => ({})).refuse(), false);
  assert.equal(sceneAccess(() => null, () => ({ refuse3D() { throw new Error('x'); } })).refuse(), false);
  assert.equal(sceneAccess(() => ({}), () => { throw new Error('no ui'); }).available(), true);
  const late = sceneAccess(() => ctx.scene);
  assert.equal(late.available(), true);
  ctx.scene = null;
  assert.equal(late.available(), false);
});

test('without the 3D view (ctx.scene === null) a tour is a narrated walkthrough and an exercise works as usual', () => {
  // The host is wired the way src/ui/learn/runtime.js wires it, around a context whose scene is null.
  const ctx = { scene: null, state: { scenario: 'B', overlay: 'none', selection: null, cutaway: false, compareScenario: null, reducedMotion: false } };
  const scene = sceneAccess(() => ctx.scene);
  const events = [];
  const toasts = [];
  let session = null;
  const host = {
    getState: () => ctx.state,
    setState: (patch) => { for (const [k, v] of Object.entries(patch)) { ctx.state[k] = v; session?.noteUserChange(k, v); } },
    emit: (type, payload) => { events.push([type, payload]); if (type === 'scene:highlight') session?.noteUserChange('highlight', payload); },
    toast: (m) => toasts.push(m),
    scenarioIds: SCENARIOS,
    scenarioLabel: (id) => DATA.scenarios[id]?.label || id,
    outletsOf: (unitId) => DATA.units.find((u) => u.id === unitId)?.outs || [],
    unitSize: (unitId) => scene.unitSize(unitId),
    isolate: (unitId) => scene.isolate(unitId),
    getPose: () => scene.getPose(),
  };
  session = createTourSession(host);
  assert.equal(scene.available(), false);

  const tour = TOURS.find((t) => t.id === 'isobutanol-recovery');   // focuses low units, switches scenario
  assert.ok(tour, 'the tour of the decanter');
  assert.equal(session.start(tour, 0), true);
  assert.equal(session.saved.pose, null, 'no camera pose to give back');
  const seen = [];
  for (let i = 0; i < tour.stops.length; i++) {
    assert.equal(session.index, i);
    // what the player shows at this stop: the narration with its numbers, the question, the position
    const v = stopView(tour, i, DATA, SCENARIOS, ctx.state.scenario);
    assert.equal(v.scenario, session.scenario);
    assert.equal(ctx.state.scenario, v.scenario, 'the plant data follow the tour without a scene');
    assert.ok(v.text.length > 40 && !BROKEN.test(v.text), `stop ${i + 1}: ${v.text}`);
    assert.equal(v.hidden, 0, `stop ${i + 1}: a sentence was hidden`);
    assert.match(v.text, /\d/, `stop ${i + 1}: numbers from the simulation`);
    if (tour.stops[i].question) assert.ok(v.question.prompt && v.question.answer && !BROKEN.test(v.question.prompt + v.question.answer));
    // the camera request of a low unit carries no close-up: there is no scene to measure it in
    const cam = stopCamera(tour.stops[i], host.unitSize);
    if (cam) assert.ok(!cam.closeUp && !cam.isolate);
    seen.push(v.text);
    assert.equal(session.next(), i < tour.stops.length - 1, 'Next');
  }
  assert.equal(new Set(seen).size, tour.stops.length);
  assert.equal(session.back(), true, 'Back');
  assert.equal(session.index, tour.stops.length - 2);
  assert.equal(session.goTo(0), true);
  assert.equal(session.lookAgain(), true, 'a request nobody answers, not an error');
  assert.equal(session.exit(), true);
  assert.equal(ctx.state.scenario, 'B', 'the student\'s scenario is back');
  assert.ok(!events.some((e) => e[0] === 'camera:focus' && e[1].type === 'pose'), 'no pose to fly back to');
  assert.ok(toasts.length >= 1);

  // an exercise: data, answer check, hints and solution need no scene
  const ex = EXERCISES.find((e) => e.id === 'ethanol-per-tonne');
  const pick = pickScenario(ex, SCENARIOS, ctx.state.scenario);
  const view = exerciseView(ex, DATA, pick.scenario);
  assert.equal(view.error, null);
  assert.ok(view.rows.length >= 1 && view.refs.length >= 1, 'data rows and the places they come from');
  assert.equal(checkAnswer(parseAnswer(answerText(view.answer)).values, view.answer, view.tolerance, { units: view.units }).verdict, 'correct');
  assert.ok(['high', 'low'].includes(checkAnswer(view.answer * 1.4, view.answer, view.tolerance).verdict));
  assert.ok(view.hints.length >= 1 && view.steps.length >= 1);
});

test('the Learn card takes cutaway support from the equipment library, not from a list of its own', () => {
  const card = fs.readFileSync(path.join(SRC, 'ui/learn/card.js'), 'utf8');
  assert.match(card, /import \{ supportsCutaway \} from '\.\.\/\.\.\/equipment\/index\.js';/);
  assert.ok(!fs.existsSync(path.join(SRC, 'ui/learn/kinds.js')), 'no hand-kept mirror of the list');
  assert.ok(!/CUTAWAY_KINDS\s*=/.test(card));
  // what the card is told agrees with what the library really builds
  for (const kind of KINDS) {
    const group = buildEquipment({ id: 'T1', kind, ins: ['a'], outs: ['b'] }, undefined, {});
    assert.equal(supportsCutaway(kind), !!group.userData.hasCutaway, `kind "${kind}"`);
  }
  for (const kind of CUTAWAY_KINDS) assert.ok(KINDS.includes(kind), `"${kind}" is an equipment kind`);
  assert.equal(supportsCutaway('no_such_kind'), false);
  // a unit record works as well as a kind name
  for (const u of DATA.units) assert.equal(supportsCutaway(u), supportsCutaway(u.kind), u.id);
});

test('tour session: starting a second tour restores the first before it begins; missing scenarios are skipped', () => {
  const host = fakeHost({ scenario: 'C' });
  host.scenarioIds = ['A', 'C'];                      // scenario B is not in the data
  const s = createTourSession(host);
  host.bind(s);
  s.start(TOUR, 2);
  assert.equal(s.scenario, null);
  assert.equal(host.state.scenario, 'C', 'no switch to a scenario that does not exist');
  const other = { id: 'u', scenario: 'A', stops: [{ title: 'only', focus: { type: 'unit', id: 'Z' }, text: 'z' }] };
  s.start(other);
  assert.equal(s.tour.id, 'u');
  assert.equal(host.state.scenario, 'A');
  s.exit();
  assert.equal(host.state.scenario, 'C');
});

test('every tour stop renders to clean text in its scenario, with nothing hidden', () => {
  let stops = 0;
  for (const tour of TOURS) {
    const plan = tourPlan(tour, SCENARIOS);
    tour.stops.forEach((stop, i) => {
      const at = `${tour.id}#${i}`;
      assert.ok(plan[i].scenario, `${at}: scenario missing from the data`);
      const v = stopView(tour, i, DATA, SCENARIOS);
      assert.ok(v.text.length > 40, `${at}: narration`);
      assert.equal(v.hidden, 0, `${at}: a sentence was hidden`);
      assert.ok(!BAD_TEXT.test(v.text), `${at}: ${v.text}`);
      assert.equal(!!v.question, !!stop.question, `${at}: question`);
      if (v.question) assert.ok(!BAD_TEXT.test(v.question.prompt + v.question.answer), `${at}: question text`);
      const dwell = stopDwellMs(v);
      assert.ok(dwell >= 8000 && dwell <= 45000, `${at}: dwell ${dwell}`);
      stops++;
    });
  }
  assert.ok(stops >= 60, `${stops} stops`);
  const short = stopDwellMs({ text: 'Two words.' });
  const long = stopDwellMs({ text: 'word '.repeat(80), question: { prompt: 'why?' } });
  assert.ok(short < long);
});

// ------------------------------------- view models, in all ten scenarios
// One test per workspace. Each builds what the workspace puts on screen (the
// DOM only wraps these strings in elements) for every scenario of the data,
// and fails on a raw placeholder or a value that was not a value.
const clean = (text, at) => {
  assert.equal(typeof text, 'string', `${at}: ${typeof text} instead of text`);
  assert.ok(!BROKEN.test(text), `${at}: ${text}`);
};

test('Tours view model: every stop of every tour is clean text in all ten scenarios', () => {
  assert.equal(SCENARIOS.length, 10);
  let views = 0;
  for (const sc of SCENARIOS) {
    for (const tour of TOURS) {
      // (a) the tour as authored, started while the plant shows scenario `sc`
      // (b) the same stops forced into scenario `sc` (what a stop would say if its scenario were this one)
      const forced = { ...tour, scenario: sc, stops: tour.stops.map(({ scenario, ...stop }) => stop) };
      for (const [how, t] of [['as authored', tour], ['forced', forced]]) {
        const plan = tourPlan(t, SCENARIOS, (id) => DATA.units.find((u) => u.id === id)?.outs || []);
        t.stops.forEach((stop, i) => {
          const at = `${tour.id}#${i + 1} [${sc}, ${how}]`;
          const v = stopView(t, i, DATA, SCENARIOS, sc);
          clean(v.title, at); clean(v.text, at);
          assert.ok(!/—/.test(v.text), `${at}: a missing value was written out: ${v.text}`);
          if (how === 'forced') assert.equal(v.scenario, sc);
          else assert.ok(v.text.length > 40 && v.hidden === 0, `${at}: the narration is complete in its own scenario`);
          if (v.question) { clean(v.question.prompt, at); clean(v.question.answer, at); }
          clean(String(v.scenario), at); clean(v.overlay, at);
          assert.ok(Number.isFinite(stopDwellMs(v)), at);
          for (const id of [...plan[i].highlight.units, ...plan[i].highlight.streams]) clean(id, at);
          // glossary links never change the text they are laid over
          const segs = matcher.segment(v.text, new Set());
          assert.equal(segs.map((x) => x.text).join(''), v.text, `${at}: linking changed the text`);
          for (const x of segs) if (x.term) assert.ok(GLOSSARY.some((g) => g.id === x.term), `${at}: link to ${x.term}`);
          views++;
        });
      }
      clean(tour.title, tour.id); clean(tour.summary, tour.id);
    }
  }
  assert.ok(views >= 10 * 2 * 60, `${views} stop views`);
});

test('Exercises view model: every exercise is clean in all ten scenarios, with its feedback and its answer key', () => {
  let views = 0;
  for (const active of SCENARIOS) {
    const rows = [];
    for (const ex of EXERCISES) {
      // the player shows the exercise in the active scenario if it allows it, else in one it allows
      const pick = pickScenario(ex, SCENARIOS, active);
      const at = `${ex.id} [plant in ${active}, shown in ${pick.scenario}]`;
      assert.ok(pick.scenario, at);
      const v = exerciseView(ex, DATA, pick.scenario);
      assert.equal(v.error, null, `${at}: ${v.error}`);
      clean(ex.title, at); clean(v.prompt, at);
      for (const r of v.rows) { clean(r.label, at); clean(r.value, at); clean(r.units, at); assert.ok(r.value.length > 0, `${at}: ${r.label}`); }
      for (const t of [...v.given, ...v.hints, ...v.steps]) clean(t, at);
      if (v.type === 'numeric') {
        clean(answerText(v.answer), at); clean(String(v.units), at);
        assert.ok(answerText(v.answer).length > 0, at);
        clean(toleranceText(v.tolerance, v.answer, v.units), at);
        // every kind of feedback the checker can give for this answer
        const typed = [v.answer, v.answer * 1.02, v.answer * 1000, v.answer / 3600, -v.answer, v.answer * 1.37, v.answer * 50, v.answer + 273.15, 0, 1e-9, -1e12];
        const hours = DATA.meta?.operating_hours;
        for (const x of typed) {
          const r = checkAnswer(x, v.answer, v.tolerance, { units: v.units, hours });
          clean(r.message, `${at}: feedback for ${x}`);
          assert.ok(!/\d\^|\de[+-]?\d/.test(r.message), `${at}: ${r.message}`);
        }
        clean(checkAnswer(parseAnswer('abc').values || [], v.answer, v.tolerance).message, at);
      } else {
        for (const c of v.choices) { clean(c.text, at); clean(c.feedback, at); }
        assert.ok(v.choices.some((c) => c.id === v.correct), at);
      }
      // the same exercise asked for in the plant's scenario directly: a clean view or a clean reason, never a throw
      const direct = exerciseView(ex, DATA, active);
      if (direct.error) clean(direct.error, `${ex.id} [${active}] error`);
      else { clean(direct.prompt, `${ex.id} [${active}]`); for (const t of direct.steps) clean(t, `${ex.id} [${active}]`); }
      const row = answerKeyRow(ex, DATA, SCENARIOS, active);
      for (const k of ['title', 'scenario', 'answer', 'units', 'tolerance', 'solution']) clean(String(row[k] ?? ''), `${at}: key ${k}`);
      rows.push(row);
      views++;
    }
    clean(answerKeyTSV(rows, COURSES), `TSV [${active}]`);
    clean(answerKeyMarkdown(rows, COURSES), `Markdown [${active}]`);
  }
  assert.equal(views, 10 * EXERCISES.length);
});

test('Glossary view model: entries, search and "where it shows up" are clean, and no scenario can change them', () => {
  const { index } = buildWhereIndex({
    glossary: GLOSSARY, kindInfo: KIND_INFO, unitInfo: UNIT_INFO, tours: TOURS, exercises: EXERCISES, units: DATA.units, matcher,
  });
  const ids = new Set(GLOSSARY.map((g) => g.id));
  for (const g of GLOSSARY) {
    const at = `glossary ${g.id}`;
    for (const t of [g.term, g.definition, ...(g.aka || [])]) {
      clean(t, at);
      // glossary text holds no placeholders, so it reads the same in every scenario
      for (const sc of SCENARIOS) {
        const r = renderLive(t, DATA, sc);
        assert.equal(r.hidden, 0, `${at} [${sc}]`);
        assert.equal(r.text.replace(/\s+/g, ' ').trim(), t.replace(/\s+/g, ' ').trim(), `${at} [${sc}]: the scenario changed the text`);
      }
    }
    assert.match(letterOf(g), /^[A-Z]$/, at);
    for (const see of g.see || []) assert.ok(ids.has(see), `${at}: see also ${see}`);
    // the definition with its cross-links is still the definition
    const segs = matcher.segment(g.definition, new Set([g.id]));
    assert.equal(segs.map((x) => x.text).join(''), g.definition, at);
    // where it shows up: labels the list is built from
    const w = index.get(g.id);
    for (const u of w.units) clean(String(DATA.units.find((x) => x.id === u)?.label ?? u), `${at}: unit ${u}`);
    for (const t of w.tours) clean(TOURS.find((x) => x.id === t.tour).stops[t.stop].title, `${at}: tour stop`);
    for (const e of w.exercises) clean(EXERCISES.find((x) => x.id === e).title, `${at}: exercise`);
    for (const k of w.kinds) clean(String(KIND_INFO[k]?.title ?? k), `${at}: kind ${k}`);
  }
  // search results are entries of the glossary, whatever is typed
  for (const q of ['e', 'é', 'batch', 'heat duty', 'zzz', '%', '<b>', '{{x}}', 'null', 'undefined']) {
    for (const g of searchGlossary(GLOSSARY, q)) assert.ok(ids.has(g.id));
  }
  // The fourth surface, the Learn card of a unit, is covered for every unit in every
  // scenario by 'unit notes render cleanly for every unit in every scenario' above.
});

// ----------------------------------------------------------- exercises

test('pickScenario follows the active scenario when allowed, else switches', () => {
  const forced = { scenario: 'A' };
  const multi = { scenarios: ['B', 'A'] };
  const free = {};
  assert.deepEqual(pickScenario(forced, ['A', 'B'], 'B'), { scenario: 'A', switched: true, forced: true, allowed: ['A'] });
  assert.deepEqual(pickScenario(forced, ['A', 'B'], 'A'), { scenario: 'A', switched: false, forced: true, allowed: ['A'] });
  assert.equal(pickScenario(multi, ['A', 'B', 'C'], 'A').scenario, 'A');
  assert.deepEqual(pickScenario(multi, ['A', 'B', 'C'], 'C'), { scenario: 'B', switched: true, forced: false, allowed: ['B', 'A'] });
  assert.equal(pickScenario(free, ['A', 'B'], 'B').scenario, 'B');
  assert.equal(pickScenario({ scenario: 'Z' }, ['A', 'B'], 'A').scenario, null);
  assert.deepEqual(exerciseScenarios({ scenarios: ['A', 'Z'] }, ['A', 'B']), ['A']);
});

test('every exercise evaluates in the player for each scenario it allows', () => {
  let checked = 0;
  for (const ex of EXERCISES) {
    const allowed = exerciseScenarios(ex, SCENARIOS);
    assert.ok(allowed.length >= 1, `${ex.id}: none of its scenarios is in the data`);
    for (const sc of allowed) {
      const at = `${ex.id} [${sc}]`;
      const v = exerciseView(ex, DATA, sc);
      assert.equal(v.error, null, `${at}: ${v.error}`);
      assert.ok(v.prompt && !BAD_TEXT.test(v.prompt), `${at}: prompt`);
      assert.equal(v.rows.length, ex.data.length, `${at}: every data item resolves`);
      for (const row of v.rows) {
        assert.ok(row.label && row.value && !BAD_TEXT.test(row.value), `${at}: data row ${row.label}`);
        if (row.ref) assert.ok(['unit', 'stream', 'area'].includes(row.ref.type));
      }
      assert.equal(v.hints.length, ex.hints.length, `${at}: hints`);
      for (const hint of v.hints) assert.ok(!BAD_TEXT.test(hint), `${at}: hint`);
      assert.ok(v.steps.length >= 1, `${at}: solution`);
      for (const step of v.steps) assert.ok(!BAD_TEXT.test(step), `${at}: step "${step}"`);
      if (v.type === 'numeric') {
        assert.ok(Number.isFinite(v.answer), `${at}: answer`);
        assert.ok(v.tolerance > 0, `${at}: tolerance`);
        // the exact answer and its displayed form are both accepted
        assert.equal(checkAnswer(v.answer, v.answer, v.tolerance, { units: v.units }).verdict, 'correct', at);
        const shown = answerText(v.answer);
        const typed = parseAnswer(shown);
        assert.ok(typed.ok, `${at}: "${shown}" should parse`);
        assert.equal(checkAnswer(typed.values, v.answer, v.tolerance, { units: v.units }).verdict, 'correct', `${at}: typing ${shown}`);
        // a typical unit slip is diagnosed, a far-off answer is not accepted
        if (v.answer !== 0) {
          assert.equal(checkAnswer(v.answer * 1000, v.answer, v.tolerance, { units: v.units }).verdict, 'units', at);
          assert.ok(['high', 'low'].includes(checkAnswer(v.answer * 1.37, v.answer, v.tolerance).verdict), at);
        }
      } else {
        assert.ok(v.choices.length >= 2, `${at}: choices`);
        assert.ok(v.choices.some((c) => c.id === v.correct), `${at}: correct choice`);
        for (const c of v.choices) assert.ok(c.text && c.feedback && !BAD_TEXT.test(c.text + c.feedback), `${at}: choice ${c.id}`);
      }
      checked++;
    }
  }
  assert.ok(checked >= EXERCISES.length, `${checked} evaluations`);
});

test('exerciseView reports a failure instead of throwing', () => {
  const broken = { id: 'b', type: 'numeric', prompt: 'p', data: [{ label: 'x', path: 'stream.nope.F_mass' }], hints: [],
    answer: { compute: () => { throw new Error('boom'); }, units: 'kg', tolerance: 0.01 }, solve: () => ({ steps: [], answer: 0 }) };
  const v = exerciseView(broken, DATA, SCENARIOS[0]);
  assert.equal(v.error, 'boom');
  assert.deepEqual(v.rows, []);
  const noPrompt = exerciseView({ ...broken, prompt: 'Needs {{unit.NOPE.power}}.' }, DATA, SCENARIOS[0]);
  assert.match(noPrompt.error, /missing/);
});

test('answer key: one row per exercise, copyable as TSV and Markdown', () => {
  for (const active of SCENARIOS) {
    const rows = EXERCISES.map((ex) => answerKeyRow(ex, DATA, SCENARIOS, active));
    assert.equal(rows.length, EXERCISES.length);
    for (const r of rows) {
      assert.equal(r.error, null, `${r.id} [${active}]: ${r.error}`);
      assert.ok(r.answer && r.solution && r.scenario, `${r.id}: answer, solution, scenario`);
      const ex = EXERCISES.find((e) => e.id === r.id);
      assert.ok(exerciseScenarios(ex, SCENARIOS).includes(r.scenario), `${r.id}: answered in an allowed scenario`);
      if (exerciseScenarios(ex, SCENARIOS).includes(active)) assert.equal(r.scenario, active, `${r.id}: active scenario`);
    }
    const tsv = answerKeyTSV(rows, COURSES).split('\n');
    assert.equal(tsv.length, rows.length + 1);
    for (const line of tsv) assert.equal(line.split('\t').length, 8);
    const md = answerKeyMarkdown(rows, COURSES).split('\n');
    assert.equal(md.length, rows.length + 2);
    assert.match(md[1], /^\| --- \|/);
    for (const line of md) assert.equal(line.replace(/\\\|/g, '').split('|').length, 9, line);
  }
});

// ------------------------------------------------------- where it shows up

test('"where it shows up" index points at existing units, tours and exercises', () => {
  const { index, termsOfKind, termsOfUnit } = buildWhereIndex({
    glossary: GLOSSARY, kindInfo: KIND_INFO, unitInfo: UNIT_INFO, tours: TOURS, exercises: EXERCISES, units: DATA.units, matcher,
  });
  assert.equal(index.size, GLOSSARY.length);
  const unitIds = new Set(DATA.units.map((u) => u.id));
  const kinds = new Set(DATA.units.map((u) => u.kind));
  let used = 0;
  for (const [id, w] of index) {
    for (const k of w.kinds) assert.ok(kinds.has(k), `${id}: kind ${k} is not in the plant`);
    for (const u of w.units) assert.ok(unitIds.has(u), `${id}: unit ${u}`);
    for (const t of w.tours) assert.ok(TOURS.find((x) => x.id === t.tour)?.stops[t.stop], `${id}: tour stop`);
    for (const e of w.exercises) assert.ok(EXERCISES.some((x) => x.id === e), `${id}: exercise ${e}`);
    assert.equal(new Set(w.exercises).size, w.exercises.length);
    if (w.kinds.length + w.units.length + w.tours.length + w.exercises.length) used++;
  }
  assert.ok(used >= GLOSSARY.length * 0.6, `${used} of ${GLOSSARY.length} terms show up somewhere`);
  // spot checks against the content
  assert.ok(index.get('azeotrope').kinds.includes('distillation_column'));
  assert.ok(index.get('azeotrope').tours.some((t) => t.tour === 'ethanol-train'));
  assert.ok(index.get('mpsp').exercises.includes('mpsp-meaning'));
  assert.ok(index.get('titer').units.includes('V406'));
  assert.ok(termsOfKind.get('fermentor').has('titer'));
  assert.ok(termsOfUnit.get('V406').has('fed-batch'));
});

test('relatedForUnit finds the exercises and tour stops of a unit', () => {
  const unit = (id) => DATA.units.find((u) => u.id === id);
  const d201 = relatedForUnit(unit('D201'), { tours: TOURS, exercises: EXERCISES });
  assert.ok(d201.exercises.some((e) => e.id === 'beer-column-steam' && e.direct));
  assert.ok(d201.tours.some((t) => t.tour === 'corn-to-ethanol' && t.stop === 6));
  assert.equal(new Set(d201.tours.map((t) => t.tour)).size, d201.tours.length, 'one stop per tour');
  const v406 = relatedForUnit(unit('V406'), { tours: TOURS, exercises: EXERCISES });
  assert.ok(v406.exercises.length >= 3 && v406.tours.some((t) => t.tour === 'inside-the-fermentor'));
  const direct = v406.exercises.map((e) => e.direct);
  assert.deepEqual(direct, [...direct].sort((a, b) => Number(b) - Number(a)), 'direct exercises come first');
  assert.deepEqual(relatedForUnit(null, { tours: TOURS, exercises: EXERCISES }), { exercises: [], tours: [] });
  assert.deepEqual(pathRef('unit.V406.design.Reactor volume'), { type: 'unit', id: 'V406' });
  assert.deepEqual(pathRef('@A:stream.corn.F_mass'), { type: 'stream', id: 'corn' });
  assert.deepEqual(pathRef('tea.by_area.fermentation.installed_cost'), { type: 'area', id: 'fermentation' });
  assert.equal(pathRef('tea.MPSP.ethanol'), null);
  const refs = exerciseRefs(EXERCISES.find((e) => e.id === 'ethanol-per-tonne'));
  assert.deepEqual(refs[0], { type: 'unit', id: 'V513' });
  assert.ok(refs.some((r) => r.type === 'stream' && r.id === 'corn'));
});
