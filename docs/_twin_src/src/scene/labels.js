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
//     landmark equipment that runs (columns, fermentors, dryer, boiler) is
//     named from any distance, and idle equipment yields to running equipment;
//   * area names sit on the ground at the outer corner of their pad, where
//     they cover no equipment;
//   * a label whose anchor is hidden behind other equipment is not shown;
//   * labels are placed in priority order (pinned > landmarks > areas > units
//     by screen size > boundary streams) and a label that would overlap an
//     already placed one is dropped;
//   * pinned labels (selected, hovered, highlighted) are always shown, above
//     their object at the end of a leader line, so they never cover it.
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
.tws-label em{position:absolute;left:50%;top:100%;width:0;border-left:1.5px solid var(--tws-accent);transform-origin:0 0;display:none;pointer-events:none}
.tws-label.tws-led em{display:block}
.tws-area{background:var(--tws-area);color:var(--tws-area-fg);border:0;font-weight:600;font-size:11.5px;padding:2px 8px;border-radius:10px;letter-spacing:.02em;box-shadow:none}
.tws-area b{font:700 12px/1.25 var(--font-ui,system-ui,sans-serif);margin-right:6px;opacity:.85}
.tws-area i{color:inherit;margin:0;display:inline}
.tws-stream{background:transparent;border:0;box-shadow:none;color:var(--tws-fg);font-size:10.5px;text-shadow:0 0 3px var(--tws-bg),0 0 3px var(--tws-bg),0 0 2px var(--tws-bg)}
.tws-stream i{display:inline;margin:0 0 0 5px}
.tws-tip{position:absolute;left:0;top:0;z-index:3;pointer-events:none;white-space:nowrap;padding:3px 8px;border-radius:5px;opacity:0;transition:opacity .1s linear;
  background:var(--tws-bg);color:var(--tws-fg);border:1px solid var(--tws-border);box-shadow:0 2px 8px rgba(0,0,0,.25);font-size:12px}
.tws-tip b{font:600 12px/1.25 var(--font-mono,ui-monospace,Menlo,Consolas,monospace);margin-right:6px}
.tws-msg{position:absolute;inset:0;z-index:5;display:none;place-items:center;text-align:center;padding:24px;background:rgba(14,20,26,.82);color:#e6edf3;
  font:15px/1.5 var(--font-ui,system-ui,sans-serif)}
.tws-block{background:var(--tws-area);color:var(--tws-area-fg);border:0;font-weight:600;font-size:11.5px;padding:2px 8px;border-radius:10px;letter-spacing:.02em;box-shadow:none}
.tws-block b{font:700 12px/1.25 var(--font-ui,system-ui,sans-serif)}
.tws-area.tws-far,.tws-block.tws-far{font-size:10.5px;padding:1px 6px}
.tws-area.tws-far b,.tws-block.tws-far b{font-size:10.5px;margin-right:4px}
.tws-play{background:var(--tws-bg);border:1px solid var(--tws-accent);box-shadow:0 2px 8px rgba(0,0,0,.28);font-size:12px;padding:4px 9px 6px;border-radius:6px;z-index:2;text-align:center}
.tws-play b{font:600 12px/1.3 var(--font-ui,system-ui,sans-serif);letter-spacing:0}
.tws-play u{display:block;height:3px;margin-top:4px;border-radius:2px;background:var(--tws-border);text-decoration:none;overflow:hidden}
.tws-play u s{display:block;height:100%;width:0;background:var(--tws-accent);text-decoration:none}
.tws-hud{position:absolute;right:10px;bottom:10px;display:flex;flex-direction:column;align-items:flex-end;gap:5px;color:var(--tws-fg);opacity:.9;
  font:600 10px/1 var(--font-ui,system-ui,sans-serif);text-shadow:0 0 3px var(--tws-bg),0 0 3px var(--tws-bg)}
.tws-hud svg{width:34px;height:34px;filter:drop-shadow(0 1px 1.5px rgba(0,0,0,.35))}
.tws-hud .tws-scale{display:flex;flex-direction:column;align-items:flex-end;gap:2px}
.tws-hud .tws-bar{height:5px;box-sizing:border-box;border:1.5px solid var(--tws-fg);border-top:0;background:transparent;box-shadow:0 1px 0 var(--tws-bg)}
.tws-hud .tws-note{display:none;max-width:230px;padding:3px 7px;border-radius:5px;background:var(--tws-bg);border:1px solid var(--tws-border);
  font:500 11px/1.3 var(--font-ui,system-ui,sans-serif);text-align:right;white-space:normal;text-shadow:none}
.tws-hud .tws-note.tws-on{display:block}
.tws-focus{position:absolute;inset:0;border:2px solid var(--tws-accent);border-radius:3px;display:none;z-index:4}
.tws-focus.tws-on{display:block}
.tws-canvas{display:block;width:100%;height:100%;outline:none;touch-action:none}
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

const _v = new THREE.Vector3(), _hit = new THREE.Vector3(), _ray = new THREE.Ray();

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
    // north arrow and scale bar: part of the view, so always inside it whatever its size
    this.hud = document.createElement('div');
    this.hud.className = 'tws-hud';
    this.hud.innerHTML = '<div class="tws-note"></div><svg viewBox="-20 -20 40 40" aria-hidden="true"><g class="tws-north">'
      + '<circle r="17" fill="var(--tws-bg)" stroke="currentColor" stroke-width="1.2"/>'
      + '<path d="M0 -14 L6 6 L0 2 L-6 6 Z" fill="currentColor"/>'
      + '<text y="15.5" text-anchor="middle" font-size="7.5" font-weight="700" fill="currentColor">N</text></g></svg>'
      + '<div class="tws-scale"><span></span><div class="tws-bar"></div></div>';
    this.root.appendChild(this.hud);
    this.north = this.hud.querySelector('.tws-north');
    this.scaleText = this.hud.querySelector('.tws-scale span');
    this.scaleBar = this.hud.querySelector('.tws-bar');
    this.note = this.hud.querySelector('.tws-note');
    // keyboard focus ring around the uncovered part of the view
    this.focusRing = document.createElement('div');
    this.focusRing.className = 'tws-focus';
    this.root.appendChild(this.focusRing);
    this.insets = { left: 0, right: 0, top: 0, bottom: 0 };
    this.labels = new Map();              // key -> label
    this.pinned = new Set();
    this.enabled = true;
    this.dirtyMeasure = true;
  }

  /** Pixels of the view covered by UI panels: labels, HUD and focus ring keep to the free rectangle. */
  setInsets(insets) {
    this.insets = { left: insets.left || 0, right: insets.right || 0, top: insets.top || 0, bottom: insets.bottom || 0 };
    const i = this.insets;
    this.hud.style.right = `${Math.round(i.right + 10)}px`;
    this.hud.style.bottom = `${Math.round(i.bottom + 10)}px`;
    Object.assign(this.focusRing.style, { left: `${Math.round(i.left)}px`, right: `${Math.round(i.right)}px`, top: `${Math.round(i.top)}px`, bottom: `${Math.round(i.bottom)}px` });
  }

  setFocused(on) { this.focusRing.classList.toggle('tws-on', !!on); }

  /** A line above the north arrow about the state of the view (empty: none). */
  setNote(text) {
    if (this.note.textContent !== text) this.note.textContent = text;
    this.note.classList.toggle('tws-on', !!text);
  }

  /** North arrow and scale bar for the present camera (the scale holds at the orbit target). */
  updateHud(camera, target, width, height) {
    _v.copy(target).project(camera);
    const x0 = _v.x * width, y0 = _v.y * height;
    _v.copy(target); _v.z -= 10; _v.project(camera);                   // north is -Z
    const angle = Math.atan2(_v.x * width - x0, _v.y * height - y0) * 180 / Math.PI;
    const a = Math.round(angle);
    if (a !== this.northAngle) { this.north.setAttribute('transform', `rotate(${a})`); this.northAngle = a; }
    const mPerPx = (2 * camera.position.distanceTo(target) * Math.tan(THREE.MathUtils.degToRad(camera.fov) / 2)) / height;
    let len = 1;
    for (const v of [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]) { if (v / mPerPx <= 72) len = v; }
    const px = Math.max(8, Math.round(len / mPerPx));
    const key = `${len}|${px}`;
    if (key !== this.scaleKey) {
      this.scaleKey = key;
      this.scaleText.textContent = `${len} m`;
      this.scaleBar.style.width = `${px}px`;
    }
  }

  /**
   * Replace all labels of one type.
   * @param {'unit'|'area'|'block'|'stream'|'tag'|'play'} type
   * @param {Array<{id, text, sub, pos: THREE.Vector3, size: number, parentSize?: number, progress?: number}>} items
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
        l.progress = undefined; l.lead = null; l.leadKey = '';
        l.el.textContent = '';
        const b = document.createElement('b'); b.textContent = it.text; l.el.appendChild(b);
        if (it.sub) { const i = document.createElement('i'); i.textContent = it.sub; l.el.appendChild(i); }
        this.dirtyMeasure = true;
      }
      l.pos.copy(it.pos);
      l.size = it.size ?? 4;
      l.parentSize = it.parentSize ?? 0;       // an area that shares its pad with others: see update()
      l.rank = it.rank ?? 0;                   // 1 landmark, 0 ordinary, -1 idle in this scenario
      l.box = it.box ?? null;                  // world box of the labelled object (leader placement, occlusion)
      if (it.progress !== undefined && l.progress !== it.progress) {
        l.progress = it.progress;
        let bar = l.el.querySelector('u');
        if (it.progress == null) bar?.remove();
        else {
          if (!bar) { bar = document.createElement('u'); bar.appendChild(document.createElement('s')); l.el.appendChild(bar); this.dirtyMeasure = true; l.measured = null; }
          bar.firstChild.style.width = `${Math.round(Math.min(1, Math.max(0, it.progress)) * 100)}%`;
        }
      }
    }
    for (const [key, l] of this.labels) {
      if (l.type === type && !keep.has(key)) { l.el.remove(); this.labels.delete(key); }
    }
  }

  setPinned(keys) { this.pinned = keys; }
  /** Boxes that can hide a label anchor: [{id, box: THREE.Box3}] (the equipment). */
  setOccluders(list) { this.occluders = list; }
  setEnabled(on) { this.enabled = !!on; }
  setTheme(theme) { this.root.classList.toggle('tws-dark', theme === 'dark'); }

  /**
   * Small name tooltip next to the pointer (null hides it). `labelKeys` are
   * the labels that say the same: while one of them is on screen the tooltip
   * stays away, so the name is not shown twice.
   */
  showTip(html, x, y, labelKeys = []) {
    this.tipKeys = html ? labelKeys : [];
    if (!html) { this.tip.style.opacity = '0'; this.tipOn = false; return; }
    if (this.tipText !== html.key) {
      this.tip.textContent = '';
      const b = document.createElement('b'); b.textContent = html.tag; this.tip.appendChild(b);
      this.tip.appendChild(document.createTextNode(html.name ?? ''));
      this.tipText = html.key;
      this.tipW = this.tip.offsetWidth;
    }
    const w = this.root.clientWidth, h = this.root.clientHeight;
    const tx = Math.min(Math.max(4, x + 16), Math.max(4, w - (this.tipW ?? 120) - 4));
    const ty = y + 22 + 26 > h ? y - 34 : y + 22;                // below the pointer, off the object
    this.tip.style.transform = `translate(${Math.round(tx)}px,${Math.round(Math.max(4, ty))}px)`;
    this.tipOn = true;
    this.syncTip();
  }

  syncTip() {
    if (!this.tipOn) return;
    const dup = (this.tipKeys ?? []).some((k) => this.labels.get(k)?.shown);
    this.tip.style.opacity = dup ? '0' : '1';
  }

  /**
   * Re-project and declutter.
   *
   * Areas: an area that has its pad to itself is named whenever it is large
   * enough on screen. Areas that share a pad (the utilities, the distillation
   * trains) are named one by one only from close up; from afar the pad shows
   * one label for all of them, so the overview is not a pile of pills.
   */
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
    const fx0 = this.insets.left, fx1 = width - this.insets.right, fy0 = this.insets.top, fy1 = height - this.insets.bottom;
    const SPLIT = 430;            // px size of a shared pad from which its areas are named one by one
    const eye = camera.position;
    const occluders = this.occluders ?? [];
    const hidden = (l, dist) => {
      _ray.origin.copy(eye);
      _ray.direction.copy(l.pos).sub(eye).normalize();
      for (const o of occluders) {
        if (o.id === l.id && l.type === 'unit') continue;
        if (_ray.intersectBox(o.box, _hit) && _hit.distanceTo(eye) < dist - 0.6 && !o.box.containsPoint(l.pos)) return true;
      }
      return false;
    };
    const cand = [];
    for (const l of this.labels.values()) {
      const pin = this.pinned.has(l.key);
      let show = false, detail = false, prio = 0, far = false, opacity = 1;
      _v.copy(l.pos).project(camera);
      const cx = (_v.x * 0.5 + 0.5) * width, cy = (-_v.y * 0.5 + 0.5) * height;
      const onScreen = _v.z > -1 && _v.z < 1 && cx > fx0 - 8 && cx < fx1 + 8 && cy > fy0 - 4 && cy < fy1 + 24;
      if (onScreen) {
        const dist = Math.max(1, eye.distanceTo(l.pos));
        const px = (l.size * pxScale) / dist;
        if (l.type === 'area') {
          const shared = l.parentSize > 0;
          show = px > 34 && px < 1500 && (!shared || (l.parentSize * pxScale) / dist > SPLIT);
          far = px < 95; prio = 1e6 + px; opacity = Math.min(1, 0.62 + px / 260);
        } else if (l.type === 'block') {
          show = px > 60 && px <= SPLIT;
          far = px < 150; prio = 1e6 + px; opacity = Math.min(1, 0.62 + px / 400);
        } else if (l.type === 'unit') {
          const landmark = l.rank > 0;
          show = pin || (this.enabled && (px > 30 || (landmark && px > 8)));
          detail = px > 130;
          // running landmarks first, then areas, then the rest by size; idle equipment last
          prio = landmark ? 3e6 + px : l.rank < 0 ? px * 0.2 : px;
          if (l.rank < 0) opacity = 0.8;
        } else if (l.type === 'play') { show = true; prio = 2e9; }
        else { show = pin || (this.enabled && dist < 75); prio = 10 - dist * 0.01; }
        if (pin) { prio = 1e9; detail = true; opacity = 1; }
        else if (show && (l.type === 'unit' || l.type === 'stream') && hidden(l, dist)) show = false;
      }
      if (!show) { this.hide(l); continue; }
      l.cx = cx; l.cy = cy; l.ax = cx; l.ay = cy; l.led = false;
      if ((pin || l.type === 'play') && l.type !== 'stream') {
        // above the object, at the end of a leader line (the label must not cover what it names)
        let top = cy;
        if (l.box) {
          for (let i = 0; i < 8; i++) {
            _hit.set(i & 1 ? l.box.max.x : l.box.min.x, i & 2 ? l.box.max.y : l.box.min.y, i & 4 ? l.box.max.z : l.box.min.z).project(camera);
            if (_hit.z < 1) top = Math.min(top, (-_hit.y * 0.5 + 0.5) * height);
          }
        }
        l.ay = Math.min(cy, top + 2);
        l.cy = l.ay - 16;
        l.led = true;
      }
      l.detail = detail || l.type !== 'unit';
      l.pin = pin || l.type === 'play'; l.prio = prio; l.far = far && !pin; l.opacity = opacity;
      cand.push(l);
    }
    cand.sort((a, b) => b.prio - a.prio);
    const placed = [];
    const fw = fx1 - fx0;
    const clash = (x0, x1, y0, y1, list) => list.some((p) => x0 < p.x1 && x1 > p.x0 && y0 < p.y1 && y1 > p.y0);
    for (const l of cand) {
      const w = l.detail || l.pin ? l.wFull : l.wTag;
      // a label near the edge of the free view slides inwards instead of being cut off
      const slide = (lw) => (fw > lw + 8 ? Math.min(Math.max(l.cx, fx0 + lw / 2 + 4), fx1 - lw / 2 - 4) : fx0 + fw / 2);
      l.cy = Math.min(Math.max(l.cy, fy0 + l.h + 8), fy1 - 2);
      l.sx = slide(w);
      let x0 = l.sx - w / 2 - 2, x1 = l.sx + w / 2 + 2, y1 = l.cy - 3, y0 = y1 - l.h - 2;
      let free = true;
      if (l.pin) {
        // pinned labels are always shown: stack upwards (then sideways) past the ones already placed
        for (let k = 0; k < 9 && clash(x0, x1, y0, y1, placed); k++) {
          l.cy -= l.h + 5;
          if (l.cy < fy0 + l.h + 8) { l.cy = l.ay - 16; l.sx += (k % 2 ? -1 : 1) * (w * 0.5 + 10) * (k + 1) * 0.5; l.sx = Math.min(Math.max(l.sx, fx0 + w / 2 + 4), fx1 - w / 2 - 4); }
          x0 = l.sx - w / 2 - 2; x1 = l.sx + w / 2 + 2; y1 = l.cy - 3; y0 = y1 - l.h - 2;
        }
      } else {
        free = !clash(x0, x1, y0, y1, placed);
        // a unit tag that does not fit with its name may still fit alone
        if (!free && l.detail && l.type === 'unit') {
          l.sx = slide(l.wTag);
          const a0 = l.sx - l.wTag / 2 - 2, a1 = l.sx + l.wTag / 2 + 2;
          l.detail = false;
          free = !clash(a0, a1, y0, y1, placed);
          if (free) { placed.push({ x0: a0, x1: a1, y0, y1 }); this.show(l, l.wTag); continue; }
        }
      }
      if (!free) { this.hide(l); continue; }
      placed.push({ x0, x1, y0, y1 });
      this.show(l, w);
    }
    this.syncTip();
  }

  show(l, w) {
    const x = Math.round(l.sx - w / 2), y = Math.round(l.cy - l.h - 4);
    const cls = `${l.detail ? ' tws-detail' : ''}${l.pin ? ' tws-pin' : ''}${l.far ? ' tws-far' : ''}${l.led ? ' tws-led' : ''}`;
    if (cls !== l.cls) {
      l.el.classList.toggle('tws-detail', !!l.detail); l.el.classList.toggle('tws-pin', !!l.pin && l.type !== 'play');
      l.el.classList.toggle('tws-far', !!l.far); l.el.classList.toggle('tws-led', !!l.led);
      l.cls = cls;
    }
    if (x !== l.x || y !== l.y) { l.el.style.transform = `translate(${x}px,${y}px)`; l.x = x; l.y = y; }
    if (l.led) {
      // leader from the bottom centre of the label to the object
      const dx = Math.round(l.ax - (x + w / 2)), dy = Math.round(l.ay - (y + l.h));
      const key = `${dx}|${dy}`;
      if (key !== l.leadKey) {
        if (!l.lead || !l.lead.isConnected) { l.lead = document.createElement('em'); l.el.appendChild(l.lead); }
        l.lead.style.height = `${Math.max(0, Math.hypot(dx, dy) - 1).toFixed(1)}px`;
        l.lead.style.transform = `rotate(${Math.atan2(-dx, Math.max(1, dy)).toFixed(4)}rad)`;
        l.leadKey = key;
      }
    }
    const op = (l.opacity ?? 1).toFixed(2);
    if (!l.shown || l.op !== op) { l.el.style.opacity = op; l.shown = true; l.op = op; }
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
