#!/usr/bin/env node
/**
 * Headless check for a single-file Three.js presentation.
 *
 * WebGL cannot run in a container, but everything except rasterisation can.
 * This loads the REAL three.js and stubs only WebGLRenderer — a hand-written
 * three stub will happily pass code that the real library rejects.
 *
 *   npm install three@0.128.0           (in your project, or next to this script)
 *   node headless_check.js presentation.html           # desktop profile
 *   MOBILE=1  node headless_check.js presentation.html # coarse pointer, small viewport
 *   REDUCED=1 node headless_check.js presentation.html # prefers-reduced-motion
 *
 * For a standalone download with three.js inlined, give the bundling tag an id
 * (<script id="three-r128">) so it is not mistaken for app code; this script
 * then prefers the BUNDLED copy, testing the bytes that ship.
 *
 * Every check whose page element is missing prints SKIP — a skipped check has
 * tested nothing, so read the SKIP lines before trusting a PASS.
 */
const fs = require('fs'), path = require('path'), vm = require('vm');

/* The page contract this harness assumes. Adjust if your HUD uses other names. */
const CONTRACT = {
  start:    'gate',        // element clicked to begin
  lineHost: 'lines',       // element whose innerHTML holds the per-scene copy
  counter:  'counter',     // element whose text starts with the scene number
  captions: 'captions',    // element showing the sentence being spoken
  copyHosts: ['eyebrow', 'title', 'lines', 'transcript-body'],   // audience-facing text
  title:    'title',       // checked for formula headlines
  keyNext:  'ArrowRight',
  keyFirst: 'Home',
  keyAuto:  'a',
};

const FILE = process.argv[2] || 'index.html';
const MOBILE = !!process.env.MOBILE;
const REDUCED = !!process.env.REDUCED;
// comments may quote example tags (<script id="three-r128">…) that are not code
const html = fs.readFileSync(path.resolve(FILE), 'utf8').replace(/<!--[\s\S]*?-->/g, '');

/* ── locate the code: a bundled three.js, and every inline classic script ── */
const scripts = [...html.matchAll(/<script\b([^>]*)>([\s\S]*?)<\/script>/gi)]
  .map(m => ({ attrs: m[1], body: m[2] }));
const bundled = (scripts.find(s => /\bid\s*=\s*["']three/i.test(s.attrs)) || {}).body;
if (scripts.some(s => /type\s*=\s*["']module/i.test(s.attrs))) {
  console.error('this page uses <script type="module">, which this harness cannot load.\n' +
                'Use a classic <script> with the global THREE build (r128) instead.');
  process.exit(1);
}
const appSrc = scripts
  .filter(s => !/\bsrc\s*=/i.test(s.attrs) && !/\bid\s*=\s*["']three/i.test(s.attrs)
            && !/type\s*=\s*["'](?!text\/javascript)/i.test(s.attrs))
  .map(s => s.body).join('\n;\n');
if (!appSrc.trim()) { console.error('no inline <script> with app code found'); process.exit(1); }

/* ── minimal DOM ──────────────────────────────────────────────────────── */
const ctx2d = () => ({
  font:'', textBaseline:'', fillStyle:'', shadowColor:'', shadowBlur:0,
  measureText: t => ({ width: t.length * 30 }),
  createRadialGradient: () => ({ addColorStop(){} }),
  createLinearGradient: () => ({ addColorStop(){} }),
  fillRect(){}, fillText(){}, clearRect(){}, beginPath(){}, arc(){}, fill(){},
  createImageData: (w,h) => ({ data: new Uint8ClampedArray(Math.max(1,w*h*4)) }),
  putImageData(){},
});
const L = {}, on = (k,f) => ((L[k] = L[k] || []).push(f));
const fire = (k,e) => (L[k]||[]).forEach(f => f(e));
let anon = 0;
function mkEl(id){
  const attrs = {};
  return { id, textContent:'', innerHTML:'', children:[], style:{}, width:300, height:150,
    hidden:false, dataset:{},
    classList:{ _s:new Set(), add(...c){ c.forEach(x => this._s.add(x)); },
      remove(...c){ c.forEach(x => this._s.delete(x)); },
      toggle(c,f){ const v = f === undefined ? !this._s.has(c) : !!f;
                   v ? this._s.add(c) : this._s.delete(c); return v; },
      contains(c){ return this._s.has(c); } },
    appendChild(c){ this.children.push(c); return c; },
    addEventListener(t,f){ on(id+':'+t, f); },
    setAttribute(k,v){ attrs[k] = String(v); }, getAttribute(k){ return k in attrs ? attrs[k] : null; },
    removeAttribute(k){ delete attrs[k]; },
    focus(){}, blur(){}, closest(){ return null; },
    getContext: ctx2d };
}
const els = {};
const document = {
  body: null,
  getElementById(id){ return els[id] = els[id] || mkEl(id); },
  createElement(){ return mkEl('anon' + (++anon)); },
  createElementNS(){ return mkEl('anon' + (++anon)); },
  addEventListener(t,f){ on('doc:'+t, f); },
  documentElement:{ requestFullscreen(){} },
  fullscreenElement:null, exitFullscreen(){}, hidden:false, activeElement:null,
};
document.body = mkEl('body');

/* virtual clock shared by rAF and timers: a clock that jumps backwards is
   exactly what produces the NaN cascade, so it must only move forward here */
let vnow = 0, raf = [], timers = [], tid = 0;
function step(n){
  for (let i = 0; i < n; i++){
    vnow += 16.7;
    for (let g = 0; g < 200; g++){
      const due = timers.filter(t => t.at <= vnow);
      if (!due.length) break;
      timers = timers.filter(t => t.at > vnow);
      due.forEach(t => { if (t.every){ t.at = vnow + t.every; timers.push(t); } t.f(); });
    }
    const q = raf; raf = [];
    if (!q.length) throw new Error('render loop stopped scheduling frames');
    q.forEach(f => f(vnow));
  }
}

/* speechSynthesis as browsers expose it: `speaking`, `pending` and `paused`
   are boolean properties, not methods, and onstart arrives asynchronously */
const spoken = [];
const speechSynthesis = {
  _c:null, paused:false, pending:false, onvoiceschanged:null,
  get speaking(){ return !!this._c; },
  getVoices(){ return [{ name:'Daniel', lang:'en-GB', localService:true, voiceURI:'Daniel' }]; },
  speak(u){ spoken.push(u.text); this._c = u;
            sandbox.setTimeout(() => { if (this._c === u && u.onstart) u.onstart({}); }, 0); },
  pause(){ this.paused = true; }, resume(){ this.paused = false; },
  cancel(){ const u = this._c; this._c = null; if (u && u.onerror) u.onerror({ error:'canceled' }); },
  finish(){ const u = this._c; this._c = null; if (u && u.onend) u.onend({}); },
  errorCurrent(t){ const u = this._c; this._c = null; if (u && u.onerror) u.onerror({ error: t || 'network' }); },
};

/* The page's global object IS window, so bare `innerWidth` or
   `addEventListener(...)` must behave exactly like `window.` forms. */
const sandbox = {
  document, console,
  innerWidth: MOBILE ? 390 : 1600, innerHeight: MOBILE ? 844 : 900,
  devicePixelRatio: MOBILE ? 3 : 2,
  matchMedia: q => ({ matches: (MOBILE && /coarse/.test(q)) || (REDUCED && /reduced-motion:\s*reduce/.test(q)),
                      media: q, addEventListener(){}, removeEventListener(){}, addListener(){} }),
  speechSynthesis, SpeechSynthesisUtterance: class { constructor(t){ this.text = t; } },
  AudioContext: undefined, webkitAudioContext: undefined,
  addEventListener(t,f){ on('win:'+t, f); }, removeEventListener(){},
  requestAnimationFrame(f){ raf.push(f); return raf.length; }, cancelAnimationFrame(){},
  performance:{ now: () => vnow },
  setTimeout:(f,ms) => { timers.push({ id:++tid, at: vnow + (ms||0), f }); return tid; },
  clearTimeout:(id) => { timers = timers.filter(t => t.id !== id); },
  setInterval:(f,ms) => { timers.push({ id:++tid, at: vnow + (ms||0), f, every: Math.max(1, ms||1) }); return tid; },
  clearInterval:(id) => { timers = timers.filter(t => t.id !== id); },
  navigator:{ maxTouchPoints: MOBILE ? 5 : 0, userAgent:'headless-check' },
};
sandbox.window = sandbox.globalThis = sandbox.self = sandbox;
const ctx = vm.createContext(sandbox);

/* ── three.js: bundled copy if present, else the installed one ────────── */
function loadInstalledThree(){
  let where;
  try { where = require.resolve('three', { paths: [process.cwd(), __dirname] }); }
  catch (e) {
    console.error('three.js not found. Run  npm install three@0.128.0  in ' + process.cwd() +
                  '\n(or inline it into the page with <script id="three-r128">).');
    process.exit(1);
  }
  return require(where);
}
let REV;
if (bundled){
  vm.runInContext(bundled, ctx, { filename:'three.bundled.js' });
  if (!sandbox.THREE) { console.error('bundled three.js did not define THREE'); process.exit(1); }
  REV = sandbox.THREE.REVISION;
  console.log('   using the three.js bundled in the file — r' + REV);
} else {
  const REAL = loadInstalledThree();
  sandbox.THREE = {}; for (const k of Object.keys(REAL)) sandbox.THREE[k] = REAL[k];
  REV = REAL.REVISION;
  console.log('   using installed three — r' + REV);
}
let renders = 0, lastScene = null, lastCam = null;
sandbox.THREE.WebGLRenderer = class {
  constructor(){ this.domElement = mkEl('canvas'); }
  setPixelRatio(){} setSize(){} setClearColor(){}
  render(s,c){ renders++; lastScene = s; lastCam = c; }
};

/* ── helpers ──────────────────────────────────────────────────────────── */
const fail = (m, e) => {
  console.error('FAIL: ' + m + (e ? '\n' + (e.stack || e.message) : ''));
  process.exit(1);
};
const skip = m => console.log('SKIP ' + m);
/* real key and pointer events reach both document and window listeners */
const dispatch = (type, e) => { fire('doc:' + type, e); fire('win:' + type, e); };
const press = key => dispatch('keydown', { key, target:null, preventDefault(){} });
const finite3 = v => isFinite(v.x + v.y + v.z);
const has = id => id in els;
const at = () => String(els[CONTRACT.counter].innerHTML).replace(/<[^>]*>/g, '')
  .replace(/\D+/g, ' ').trim().split(' ')[0];

/* ── copy style: AI tells in anything the audience reads or hears ───────
   FAIL: dashes used as punctuation, emoji and decorative symbols, stock
   phrases, "Catchy phrase: explanation" titles. WARN: three-item lists, which
   are often real (DNA, RNA and protein) and need a human decision. */
const STOCK = [/\bdelv(e|es|ing)\b/i, /\bit'?s not (just|only) [^.]{1,40}, it'?s\b/i, /\bnot (just|only) [^.,]{1,40}, but\b/i,
  /\bin today'?s (fast-paced )?world\b/i, /\bunlock(s|ing)?\b/i, /\bseamless(ly)?\b/i, /\bgame[- ]?changer\b/i,
  /\ba testament to\b/i, /\bnavigat(e|ing) the (complex )?landscape\b/i, /\bever-evolving\b/i,
  /\btapestry\b/i, /\brevolutioni[sz]e\b/i, /\bharness(ing)? the power\b/i, /\bdive (deep )?into\b/i,
  /\bembark\b/i, /\bcutting-edge\b/i, /\bparadigm shift\b/i, /\bin conclusion\b/i, /\bat the end of the day\b/i];
const DASH = /[\u2014\u2013\u2012\u2015]|\s-\s|\s--\s/;
const DECOR = /\p{Extended_Pictographic}|[\u2192\u2190\u2191\u2193\u21d2\u2713\u2714\u2717\u2605\u2606\u2728\u2022\u25cf\u25b6\u27a4]/u;
const TRIAD = /\b[\w-]+, [\w-]+,? and [\w-]+\b/i;
const copySeen = new Map();                    // text -> where it was seen
function collectCopy(){
  CONTRACT.copyHosts.forEach(id => { if (has(id)){
    const t = String(els[id].innerHTML || els[id].textContent).replace(/<[^>]*>/g, ' ').replace(/&amp;/g, '&').replace(/\s+/g, ' ').trim();
    if (t) copySeen.set(t, '#' + id + (id === CONTRACT.title ? ':title' : ''));
  }});
}
function lintCopy(){
  spoken.forEach(t => copySeen.set(t, 'narration'));
  const problems = [], warnings = [];
  for (const [t, where] of copySeen){
    const q = JSON.stringify(t.length > 90 ? t.slice(0, 90) + '...' : t);
    if (DASH.test(t))  problems.push(where + ': dash used as punctuation in ' + q);
    if (DECOR.test(t)) problems.push(where + ': emoji or decorative symbol in ' + q);
    STOCK.forEach(re => { if (re.test(t)) problems.push(where + ': stock phrase "' + t.match(re)[0] + '" in ' + q); });
    if (where.endsWith(':title') && /^[^:]{2,60}:\s+\S/.test(t)) problems.push(where + ': formula headline (phrase: explanation) ' + q);
    if (TRIAD.test(t)) warnings.push(where + ': three-item list "' + t.match(TRIAD)[0] + '": keep only if it is a real list');
  }
  warnings.forEach(w => console.log('WARN ' + w));
  if (problems.length) fail('AI-style copy in the presentation:\n  ' + problems.join('\n  '));
  console.log('OK  copy style: no dashes, decorative symbols, stock phrases or formula titles (' + copySeen.size + ' texts)');
}

/* ── run ──────────────────────────────────────────────────────────────── */
try { vm.runInContext(appSrc, ctx, { filename:'presentation.js' }); }
catch (e) { fail('script threw at build time', e); }

try { fire(CONTRACT.start + ':click', {}); step(30); }
catch (e) { fail('failed to start', e); }
if (!lastScene || !lastCam) fail('nothing was rendered after starting');
console.log('OK  starts and renders (' + renders + ' frames)');

if (document.body.classList.contains('touch') !== MOBILE)
  fail('touch mode ' + (MOBILE ? 'not applied on a coarse pointer' : 'applied on a mouse'));

/* navigation must actually move — otherwise every check below tests scene 1 */
if (has(CONTRACT.counter)){
  const first = at();
  press(CONTRACT.keyNext); step(60);
  if (at() === first) fail('"' + CONTRACT.keyNext + '" did not advance the scene counter (' + first + ')');
  press(CONTRACT.keyFirst); step(60);
  if (at() !== first) fail('"' + CONTRACT.keyFirst + '" did not return to the first scene');
  console.log('OK  keyboard navigation moves the counter');
} else skip('navigation: no #' + CONTRACT.counter + ' element — scene steps below may all be scene 1');

/* markup must never leak into visible text; nothing may go non-finite */
const visible = h => String(h).replace(/<[^>]*>/g, '');
let peak = 0, scenes = 0;
for (let i = 0; i < 40; i++){
  if (has(CONTRACT.lineHost)){
    const v = visible(els[CONTRACT.lineHost].innerHTML);
    if (/class=|style=|<\/?(hl|num|warn)>|<span|span>/i.test(v))
      fail('markup leaked into visible text on step ' + (i+1) + ': ' + JSON.stringify(v.slice(0,100)));
  }
  let vis = 0;
  lastScene.traverse(o => {
    let p = o.parent, shown = o.visible;
    while (shown && p){ if (!p.visible) shown = false; p = p.parent; }
    if (shown && (o.isMesh || o.isPoints || o.isLine || o.isSprite)) vis++;
    const mats = o.material ? [].concat(o.material) : [];
    if (mats.some(m => Number.isNaN(m.opacity))) fail('NaN material opacity on step ' + (i+1));
    if (o.position && !finite3(o.position)) fail('non-finite position on step ' + (i+1));
  });
  peak = Math.max(peak, vis); scenes++;
  collectCopy();
  press(CONTRACT.keyNext);
  step(60);
}
if (!has(CONTRACT.lineHost)) skip('markup leak: no #' + CONTRACT.lineHost + ' element');
if (!finite3(lastCam.position)) fail('camera went non-finite');
console.log('OK  ' + scenes + ' scene steps clean, no NaN, peak drawable objects: ' + peak);

/* hostile clock — the condition that silently blanks the canvas */
[vnow - 50000, vnow - 1, NaN, vnow + 10, vnow - 900000].forEach(ts => {
  const q = raf; raf = []; q.forEach(f => f(ts));
});
vnow += 40; step(60);
let groupsVisible = 0, groups = 0;
lastScene.traverse(o => { if (o.isGroup && o.parent === lastScene){ groups++; if (o.visible) groupsVisible++; } });
if (!finite3(lastCam.position)) fail('camera poisoned by a backwards/NaN timestamp');
if (groupsVisible > 3)
  fail('culling collapsed after a bad timestamp: ' + groupsVisible + '/' + groups + ' groups visible');
console.log('OK  survives backwards and NaN timestamps (' + groupsVisible + '/' + groups + ' groups visible)');

/* reduced motion: scene changes cut instead of flying */
if (REDUCED){
  press(CONTRACT.keyFirst); step(5);
  const before = lastCam.position.clone();
  press(CONTRACT.keyNext); step(3);
  const p0 = lastCam.position.clone();
  step(60);
  if (before.distanceTo(p0) < 1)
    fail('prefers-reduced-motion: the camera did not move to the next scene at all');
  if (p0.distanceTo(lastCam.position) > 0.5)
    fail('prefers-reduced-motion is set but the camera still flies between scenes');
  console.log('OK  reduced motion: camera cuts between scenes');
}

/* narration: must hold autoplay while speaking, survive an error, be rescued when stalled */
if (!spoken.length) skip('narration: nothing was spoken after starting');
else if (!has(CONTRACT.counter)) skip('narration: no #' + CONTRACT.counter + ' element');
else {
  press(CONTRACT.keyFirst);
  press(CONTRACT.keyAuto);
  step(60);
  const held = at(), before = spoken.length;
  if (has(CONTRACT.captions)){
    const cap = String(els[CONTRACT.captions].textContent).trim();
    if (!speechSynthesis._c || cap !== speechSynthesis._c.text.trim())
      fail('captions do not show the sentence being spoken: ' + JSON.stringify(cap.slice(0,80)));
    console.log('OK  captions follow the spoken sentence');
  } else skip('captions: no #' + CONTRACT.captions + ' element');
  step(900);                                   // ~15 s with the utterance never ending
  if (at() !== held) fail('autoplay advanced while narration was still speaking');
  speechSynthesis.errorCurrent('network');
  step(60);
  if (spoken.length <= before) fail('a non-fatal utterance error stopped narration');
  if (at() !== held) fail('an utterance error advanced the slide');
  const stalled = spoken.length;
  step(2400);                                  // no end event at all
  if (spoken.length <= stalled) fail('watchdog never rescued a stalled utterance');
  console.log('OK  narration holds autoplay, recovers from errors, survives a stall');
  press(CONTRACT.keyAuto);                     // autoplay off again
}

/* touch gestures */
if (MOBILE && has(CONTRACT.counter)){
  press(CONTRACT.keyFirst);
  press(CONTRACT.keyNext);
  step(40);
  const base = at();
  const swipe = (x0,x1,y0,y1) => {
    dispatch('pointerdown', { clientX:x0, clientY:y0, pointerType:'touch', target:null });
    dispatch('pointerup',   { clientX:x1, clientY:y1, pointerType:'touch', target:null });
    step(30);
  };
  swipe(320,120,500,510); const next = at();
  swipe(110,330,500,492); const back = at();
  swipe(200,206,200,600); const vert = at();
  if (next === base) fail('swipe left did not advance');
  if (back !== base) fail('swipe right did not go back');
  if (vert !== base) fail('a vertical drag navigated');
  console.log('OK  swipe navigates both ways, vertical drag ignored');
} else if (MOBILE) skip('touch gestures: no #' + CONTRACT.counter + ' element');

lintCopy();

const profile = [MOBILE ? 'mobile' : 'desktop', REDUCED && 'reduced motion'].filter(Boolean).join(', ');
console.log('\nPASSED (' + profile + ' profile, three r' + REV + ')');
