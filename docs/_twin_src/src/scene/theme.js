// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Scene palettes of the two themes: sky, ground, light rig and the quiet
// service colours of the piping. Equipment colours belong to the equipment
// library; overlay colours to core/overlays.js.
//
// light = an overcast-bright morning on a clean site;
// dark  = dusk / night shift: a blue hour sky, cool fill light, a low warm
//         key so equipment keeps its shape, and lamps along the pipe rack.

export const THEMES = {
  light: {
    skyTop: 0x8fb8e2, skyHorizon: 0xdfe9f1, skyBottom: 0xc5cfd4,
    fog: 0xd3dfe8, fogNear: 1.6, fogFar: 9.0,              // distances behind the orbit target, in site radii
    ground: 0xa2ad98, apron: 0xb4bcb8, pad: 0xd3d7d3, padEdge: 0xc2c8c7,
    road: 0x7c858b, roadLine: 0xf2f2ea, rackSteel: 0x8a97a1, fence: 0x98a3aa, paint: 0x56646e,
    hemiSky: 0xdce9ff, hemiGround: 0x9a958a, hemiIntensity: 0.85,
    sun: 0xfff1d6, sunIntensity: 3.1, sunDir: [-0.42, 0.78, 0.46],
    envIntensity: 0.5, exposure: 0.95, lamps: 0,
    truck: 0xe8ecef, truckTank: 0xc7d0d6, truckDark: 0x39424a,
    concrete: 0xb7bbb4, wall: 0xdbd6ca, roof: 0x5f6a72, glass: 0x35566b, tote: 0xf2f2ec, sign: 0xd9a514,
    // Pipe classes. Chosen with a colour-vision-deficiency simulation (Machado
    // et al. 2009, severity 1): every pair stays apart (CIELAB dE > 20) for
    // normal vision, deuteranopia and protanopia, on the ground and pad
    // colours of this theme. Each class also has a cue that is not colour
    // (see pipeLegendFor).
    pipe: {
      liquid: 0x1f55b5, gas: 0xe8a51c, solid: 0x4a3110, mixed: 0xa31c78,
      utility: 0x35c4e6, product: 0x14893f, idle: 0xa3a2a6,
    },
    band: 0x0b1d2b,                  // rings of a utility pipe
    dash: 0xffffff, dashEmissive: 0.0, dashMix: 0.5,
    arrow: 0x000000, arrowMix: 0.42,  // still arrowheads: the pipe colour, shaded towards this
    neutral: 0xa9b1b6,               // objects without a value under an overlay
    dim: 0xc3c9cb,                   // de-emphasised objects (scene:highlight)
    hover: 0x0a84d6, select: 0xff6a00, highlight: 0xf2b600, outlineEdge: 0x1b1206,
    selectEmissive: 0x4a2100, hoverEmissive: 0x10303f, highlightEmissive: 0x3d2e00,
  },
  dark: {
    skyTop: 0x101d33, skyHorizon: 0x4a5673, skyBottom: 0x232d3b,
    fog: 0x2a3547, fogNear: 1.0, fogFar: 8.0,
    ground: 0x3a4744, apron: 0x424f5a, pad: 0x58656f, padEdge: 0x1d2429,
    road: 0x2a333b, roadLine: 0xa9ad9f, rackSteel: 0x7d8a95, fence: 0x66727c, paint: 0xa3b0ba,
    hemiSky: 0x8fb0e6, hemiGround: 0x3a342c, hemiIntensity: 1.9,
    sun: 0xffd2a1, sunIntensity: 2.4, sunDir: [-0.55, 0.52, 0.5],
    envIntensity: 0.9, exposure: 1.25, lamps: 1,
    truck: 0xaab4bb, truckTank: 0x8a959c, truckDark: 0x1c2227,
    concrete: 0x6b747a, wall: 0x8b8f8c, roof: 0x2c343a, glass: 0xf0c060, tote: 0xb9bdb6, sign: 0xc9981a,
    pipe: {
      liquid: 0x2f86f0, gas: 0xe6c030, solid: 0x8a5a2a, mixed: 0xf58ad6,
      utility: 0xbff3fb, product: 0x36de8a, idle: 0x7b7e86,
    },
    band: 0x0a1a26,
    dash: 0xffffff, dashEmissive: 0.12, dashMix: 0.5,
    arrow: 0xffffff, arrowMix: 0.5,
    neutral: 0x59636b,
    dim: 0x3a434a,
    hover: 0x62c4e6, select: 0xffa040, highlight: 0xffd84d, outlineEdge: 0x05080b,
    selectEmissive: 0x5a2b00, hoverEmissive: 0x123a4c, highlightEmissive: 0x3e3200,
  },
};

/**
 * Legend of the default pipe colours (overlay "none"), for the UI.
 *
 * Every class differs from the others by more than its colour: `cue` is the
 * line style a legend swatch shows for it ('solid' | 'thick' | 'banded' |
 * 'thin-dashed', from the vocabulary of the UI legend), `cueText` says in
 * words what the 3D view draws, `dashed` marks the no-flow class.
 * @param {'light'|'dark'} theme
 * @returns {Array<{key, label, color, cue, cueText, dashed, description}>}
 */
export function pipeLegendFor(theme, still = false) {
  const p = THEMES[theme === 'dark' ? 'dark' : 'light'].pipe;
  const hex = (n) => `#${n.toString(16).padStart(6, '0')}`;
  const moving = still ? 'arrowheads pointing with the flow' : 'light dashes moving with the flow';
  const item = (key, label, cueText, description, cue = 'solid') => ({ key, label, color: hex(p[key]), cue, cueText, dashed: cue === 'thin-dashed', description: `${description} In 3D: ${cueText}.` });
  return [
    item('liquid', 'Process liquid', `round pipe, ${moving}`, 'Liquid process stream (mash, beer, stillage, condensate).'),
    item('gas', 'Vapor / gas', `round pipe, ${moving}`, 'Vapor or gas stream (column overheads, vents, air, biogas).'),
    item('solid', 'Solids', 'square duct instead of a round pipe', 'Conveyed solids (corn, wet cake, DDGS): an enclosed conveyor.', 'thick'),
    item('mixed', 'Mixed phases', `round pipe, ${moving}`, 'Stream carrying more than one phase.'),
    item('product', 'Product', `round pipe, ${moving}`, 'Stream sold at the plant gate (ethanol, isobutanol, DDGS, corn oil).'),
    item('utility', 'Utility', 'dark rings along the pipe', 'Utility stream of the flowsheet (steam, water, air, natural gas).', 'banded'),
    item('idle', 'No flow', 'thin, translucent, broken line; nothing moves', 'No flow in this scenario.', 'thin-dashed'),
  ];
}
