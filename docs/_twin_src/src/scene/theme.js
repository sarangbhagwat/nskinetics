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
    fog: 0xd9e3ea, fogNear: 1.2, fogFar: 9.0,              // distances behind the orbit target, in site radii
    ground: 0xaab4b0, apron: 0xbcc5c3, pad: 0xdcdfdb, padEdge: 0xc2c8c7,
    road: 0x7c858b, roadLine: 0xf2f2ea, rackSteel: 0x8a97a1, fence: 0x98a3aa, paint: 0x56646e,
    hemiSky: 0xdce9ff, hemiGround: 0x9a958a, hemiIntensity: 0.85,
    sun: 0xfff1d6, sunIntensity: 3.1, sunDir: [-0.42, 0.78, 0.46],
    envIntensity: 0.5, exposure: 0.95, lamps: 0,
    truck: 0xe8ecef, truckTank: 0xc7d0d6, truckDark: 0x39424a,
    pipe: {
      liquid: 0x5f8fb5, gas: 0xd3a84b, solid: 0x957550, mixed: 0x9a7fb8,
      utility: 0x73a79a, product: 0x3f9e6c, idle: 0x9aa4ab,
    },
    dash: 0xffffff, dashEmissive: 0.0, dashMix: 0.5,
    neutral: 0xa9b1b6,               // objects without a value under an overlay
    dim: 0xd3d8d9,                   // de-emphasised objects (scene:highlight)
    hover: 0x1c94c4, select: 0xff8a1f,
    selectEmissive: 0x7a3600, hoverEmissive: 0x15394a, highlightEmissive: 0x2b2400,
  },
  dark: {
    skyTop: 0x0b1626, skyHorizon: 0x3a4660, skyBottom: 0x1a222e,
    fog: 0x1f2937, fogNear: 1.0, fogFar: 8.0,
    ground: 0x222a30, apron: 0x272f35, pad: 0x333c43, padEdge: 0x1d2429,
    road: 0x191f24, roadLine: 0x8f9488, rackSteel: 0x55626d, fence: 0x44505a, paint: 0x8d9aa5,
    hemiSky: 0x7f9fd0, hemiGround: 0x2a2620, hemiIntensity: 1.05,
    sun: 0xffd2a1, sunIntensity: 1.55, sunDir: [-0.55, 0.52, 0.5],
    envIntensity: 0.5, exposure: 1.12, lamps: 1,
    truck: 0xaab4bb, truckTank: 0x8a959c, truckDark: 0x1c2227,
    pipe: {
      liquid: 0x5b9bd0, gas: 0xe0b354, solid: 0xa98759, mixed: 0xa98ad0,
      utility: 0x6fb5a4, product: 0x4dbd82, idle: 0x5d6870,
    },
    dash: 0xffffff, dashEmissive: 0.5, dashMix: 0.45,
    neutral: 0x59636b,
    dim: 0x3a434a,
    hover: 0x62c4e6, select: 0xffa040,
    selectEmissive: 0x8a4200, hoverEmissive: 0x123a4c, highlightEmissive: 0x3a3000,
  },
};

/**
 * Legend of the default pipe colours (overlay "none"), for the UI.
 * @param {'light'|'dark'} theme
 */
export function pipeLegendFor(theme) {
  const p = THEMES[theme === 'dark' ? 'dark' : 'light'].pipe;
  const hex = (n) => `#${n.toString(16).padStart(6, '0')}`;
  return [
    { key: 'liquid', label: 'Process liquid', color: hex(p.liquid), description: 'Liquid process stream (mash, beer, stillage, condensate).' },
    { key: 'gas', label: 'Vapor / gas', color: hex(p.gas), description: 'Vapor or gas stream (column overheads, vents, air, biogas).' },
    { key: 'solid', label: 'Solids', color: hex(p.solid), description: 'Conveyed solids (corn, wet cake, DDGS).' },
    { key: 'mixed', label: 'Mixed phases', color: hex(p.mixed), description: 'Stream carrying more than one phase.' },
    { key: 'product', label: 'Product', color: hex(p.product), description: 'Stream sold at the plant gate (ethanol, isobutanol, DDGS, corn oil).' },
    { key: 'utility', label: 'Utility', color: hex(p.utility), description: 'Utility stream of the flowsheet (steam, water, air, natural gas).' },
    { key: 'idle', label: 'No flow', color: hex(p.idle), description: 'No flow in this scenario: drawn thin, translucent and without flow dashes.' },
  ];
}
