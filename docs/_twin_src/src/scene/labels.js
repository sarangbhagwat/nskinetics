// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Labels as DOM elements over the canvas (always crisp, no texture memory).
//
// Decluttering, redone only when the camera or the scene changed:
//   * a unit tag appears once the unit is large enough on screen, so big
//     equipment is named from far away and pumps only when you get close;
//   * labels are placed in priority order (pinned > areas > units by screen
//     size > boundary streams) and a label that would overlap an already
//     placed one is dropped;
//   * pinned labels (selected, hovered, highlighted) are always shown.
// The layer never takes pointer events.
import * as THREE from 'three';

const CSS = `
.tws-labels{position:absolute;inset:0;overflow:hidden;pointer-events:none;z-index:1;contain:strict;
  font:500 11px/1.25 var(--font-ui,"Segoe UI",system-ui,-apple-system,"Helvetica Neue",Arial,sans-serif);
  --tws-bg:rgba(255,255,255,.9);--tws-fg:#16212b;--tws-muted:#52616e;--tws-border:rgba(22,33,43,.22);--tws-accent:#0a6a8c;--tws-area:rgba(30,44,56,.62);--tws-area-fg:#fff}
.tws-labels.tws-dark{--tws-bg:rgba(18,26,34,.86);--tws-fg:#e6edf3;--tws-muted:#a3b1bd;--tws-border:rgba(226,233,239,.24);--tws-accent:#62c4e6;--tws-area:rgba(10,16,22,.66);--tws-area-fg:#e6edf3}
.tws-label{position:absolute;left:0;top:0;white-space:nowrap;will-change:transform,opacity;opacity:0;transition:opacity .14s linear;
  padding:1px 5px;border-radius:4px;background:var(--tws-bg);color:var(--tws-fg);border:1px solid var(--tws-border);box-shadow:0 1px 2px rgba(0,0,0,.18)}
.tws-label b{font:600 11px/1.25 var(--font-mono,ui-monospace,"SF Mono","Cascadia Mono",Menlo,Consolas,monospace);letter-spacing:.01em}
.tws-label i{font-style:normal;color:var(--tws-muted);margin-left:5px;display:none}
.tws-label.tws-detail i{display:inline}
.tws-label.tws-pin{border-color:var(--tws-accent);box-shadow:0 0 0 1px var(--tws-accent),0 2px 6px rgba(0,0,0,.25);z-index:2}
.tws-label.tws-pin i{display:inline}
.tws-area{background:var(--tws-area);color:var(--tws-area-fg);border:0;font-weight:600;font-size:11.5px;padding:2px 8px;border-radius:10px;letter-spacing:.02em;box-shadow:none}
.tws-area b{font:700 12px/1.25 var(--font-ui,system-ui,sans-serif);margin-right:6px;opacity:.85}
.tws-area i{color:inherit;margin:0;display:inline}
.tws-stream{background:transparent;border:0;box-shadow:none;color:var(--tws-fg);font-size:10.5px;text-shadow:0 0 3px var(--tws-bg),0 0 3px var(--tws-bg),0 0 2px var(--tws-bg)}
.tws-stream i{display:inline;margin:0}
.tws-tip{position:absolute;left:0;top:0;z-index:3;pointer-events:none;white-space:nowrap;padding:3px 8px;border-radius:5px;opacity:0;transition:opacity .1s linear;
  background:var(--tws-bg);color:var(--tws-fg);border:1px solid var(--tws-border);box-shadow:0 2px 8px rgba(0,0,0,.25);font-size:12px}
.tws-tip b{font:600 12px/1.25 var(--font-mono,ui-monospace,Menlo,Consolas,monospace);margin-right:6px}
.tws-msg{position:absolute;inset:0;z-index:5;display:none;place-items:center;text-align:center;padding:24px;background:rgba(14,20,26,.82);color:#e6edf3;
  font:15px/1.5 var(--font-ui,system-ui,sans-serif)}
.tws-canvas{display:block;width:100%;height:100%;outline:none;touch-action:none}
.tws-canvas:focus-visible{box-shadow:inset 0 0 0 2px var(--accent,#0a6a8c)}
`;

let styleUsers = 0;
function acquireStyle() {
  styleUsers += 1;
  if (document.getElementById('tws-style')) return;
  const el = document.createElement('style');
  el.id = 'tws-style';
  el.textContent = CSS;
  document.head.appendChild(el);
}
function releaseStyle() {
  styleUsers -= 1;
  if (styleUsers <= 0) { document.getElementById('tws-style')?.remove(); styleUsers = 0; }
}

const _v = new THREE.Vector3();

export class LabelLayer {
  constructor(container) {
    acquireStyle();
    this.root = document.createElement('div');
    this.root.className = 'tws-labels';
    this.root.setAttribute('aria-hidden', 'true');
    container.appendChild(this.root);
    this.tip = document.createElement('div');
    this.tip.className = 'tws-tip';
    this.root.appendChild(this.tip);
    this.labels = new Map();              // key -> label
    this.pinned = new Set();
    this.enabled = true;
    this.dirtyMeasure = true;
  }

  /**
   * Replace all labels of one type.
   * @param {'unit'|'area'|'stream'} type
   * @param {Array<{id, text, sub, pos: THREE.Vector3, size: number}>} items
   */
  set(type, items) {
    const keep = new Set();
    for (const it of items) {
      const key = `${type}:${it.id}`;
      keep.add(key);
      let l = this.labels.get(key);
      if (!l) {
        const el = document.createElement('div');
        el.className = `tws-label tws-${type}`;
        this.root.appendChild(el);
        l = { key, type, id: it.id, el, pos: new THREE.Vector3(), shown: false, x: NaN, y: NaN, w: 60, h: 18, cls: '' };
        this.labels.set(key, l);
      }
      if (l.text !== it.text || l.sub !== it.sub) {
        l.text = it.text; l.sub = it.sub;
        l.el.textContent = '';
        const b = document.createElement('b'); b.textContent = it.text; l.el.appendChild(b);
        if (it.sub) { const i = document.createElement('i'); i.textContent = it.sub; l.el.appendChild(i); }
        this.dirtyMeasure = true;
      }
      l.pos.copy(it.pos);
      l.size = it.size ?? 4;
    }
    for (const [key, l] of this.labels) {
      if (l.type === type && !keep.has(key)) { l.el.remove(); this.labels.delete(key); }
    }
  }

  setPinned(keys) { this.pinned = keys; }
  setEnabled(on) { this.enabled = !!on; }
  setTheme(theme) { this.root.classList.toggle('tws-dark', theme === 'dark'); }

  /** Small name tooltip at a position of the container (null hides it). */
  showTip(html, x, y) {
    if (!html) { this.tip.style.opacity = '0'; return; }
    if (this.tipText !== html.key) {
      this.tip.textContent = '';
      const b = document.createElement('b'); b.textContent = html.tag; this.tip.appendChild(b);
      this.tip.appendChild(document.createTextNode(html.name ?? ''));
      this.tipText = html.key;
      this.tipW = this.tip.offsetWidth;
    }
    const w = this.root.clientWidth;
    const tx = Math.min(Math.max(4, x + 14), Math.max(4, w - (this.tipW ?? 120) - 4));
    this.tip.style.transform = `translate(${Math.round(tx)}px,${Math.round(Math.max(4, y - 30))}px)`;
    this.tip.style.opacity = '1';
  }

  /** Re-project and declutter. `pxPerMetreAt(dist)` converts sizes to pixels. */
  update(camera, width, height) {
    if (width < 2 || height < 2) return;
    if (this.dirtyMeasure) {
      // one layout pass for all new texts (sizes with the detail part hidden and shown)
      for (const l of this.labels.values()) {
        if (l.measured === l.text + l.sub) continue;
        l.el.classList.add('tws-detail');
        l.wFull = l.el.offsetWidth; l.h = l.el.offsetHeight || 18;
        l.el.classList.remove('tws-detail');
        l.wTag = l.el.offsetWidth;
        if (l.cls.includes('tws-detail')) l.el.classList.add('tws-detail');
        l.measured = l.text + l.sub;
      }
      this.dirtyMeasure = false;
    }
    const pxScale = height / (2 * Math.tan(THREE.MathUtils.degToRad(camera.fov) / 2));   // px per metre at 1 m
    const cand = [];
    for (const l of this.labels.values()) {
      const pin = this.pinned.has(l.key);
      let show = false, detail = false, prio = 0;
      _v.copy(l.pos).project(camera);
      const onScreen = _v.z > -1 && _v.z < 1 && Math.abs(_v.x) < 1.05 && Math.abs(_v.y) < 1.1;
      if (onScreen) {
        const dist = camera.position.distanceTo(l.pos);
        const px = (l.size * pxScale) / Math.max(1, dist);
        if (l.type === 'area') { show = px > 30 && px < 1500; detail = px > 110; prio = 1e6 + px; }
        else if (l.type === 'unit') { show = pin || (this.enabled && px > 30); detail = px > 130; prio = px; }
        else { show = pin || (this.enabled && dist < 75); prio = 10 - dist * 0.01; }
        if (pin) { prio = 1e9; detail = true; }
      }
      if (!show) { this.hide(l); continue; }
      l.cx = (_v.x * 0.5 + 0.5) * width;
      l.cy = (-_v.y * 0.5 + 0.5) * height;
      l.detail = detail || l.type !== 'unit';
      l.pin = pin; l.prio = prio;
      cand.push(l);
    }
    cand.sort((a, b) => b.prio - a.prio);
    const placed = [];
    for (const l of cand) {
      const w = l.detail || l.pin ? l.wFull : l.wTag;
      // a label near the edge slides inwards instead of being cut off
      const slide = (lw) => (width > lw + 8 ? Math.min(Math.max(l.cx, lw / 2 + 4), width - lw / 2 - 4) : width / 2);
      l.cy = Math.max(l.cy, l.h + 8);
      l.sx = slide(w);
      const x0 = l.sx - w / 2 - 2, x1 = l.sx + w / 2 + 2, y1 = l.cy - 3, y0 = y1 - l.h - 2;
      let free = true;
      if (!l.pin) {
        for (const p of placed) { if (x0 < p.x1 && x1 > p.x0 && y0 < p.y1 && y1 > p.y0) { free = false; break; } }
        // a unit tag that does not fit with its name may still fit alone
        if (!free && l.detail && l.type === 'unit') {
          l.sx = slide(l.wTag);
          const a0 = l.sx - l.wTag / 2 - 2, a1 = l.sx + l.wTag / 2 + 2;
          free = true; l.detail = false;
          for (const p of placed) { if (a0 < p.x1 && a1 > p.x0 && y0 < p.y1 && y1 > p.y0) { free = false; break; } }
          if (free) { placed.push({ x0: a0, x1: a1, y0, y1 }); this.show(l, l.wTag); continue; }
        }
      }
      if (!free) { this.hide(l); continue; }
      placed.push({ x0, x1, y0, y1 });
      this.show(l, w);
    }
  }

  show(l, w) {
    const x = Math.round(l.sx - w / 2), y = Math.round(l.cy - l.h - 4);
    const cls = `${l.detail ? ' tws-detail' : ''}${l.pin ? ' tws-pin' : ''}`;
    if (cls !== l.cls) { l.el.classList.toggle('tws-detail', !!l.detail); l.el.classList.toggle('tws-pin', !!l.pin); l.cls = cls; }
    if (x !== l.x || y !== l.y) { l.el.style.transform = `translate(${x}px,${y}px)`; l.x = x; l.y = y; }
    if (!l.shown) { l.el.style.opacity = '1'; l.shown = true; }
  }

  hide(l) {
    if (l.shown) { l.el.style.opacity = '0'; l.shown = false; }
  }

  dispose() {
    this.root.remove();
    this.labels.clear();
    releaseStyle();
  }
}
