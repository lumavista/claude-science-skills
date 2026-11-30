---
name: 3d-science-explainer
description: "Builds a single-file Three.js science explainer — a camera flown continuously through 3D scenes, with kinetic HUD typography, synthesized ambient audio, spoken narration with captions and a transcript — from a working starter page or converted from an existing .pptx. Every scene is checked twice before delivery: a headless harness for the failure modes that silently blank a WebGL page, break speech synthesis or leak AI-style copy, and a visual pass that screenshots each scene and corrects what it shows. Covers accessibility (reduced motion, captions, keyboard and touch), mobile performance and offline bundling. For ordinary slide decks use a slide artifact type or pptx instead."
license: MIT
compatibility: Three.js r128 (CDN or bundled; MIT). Node 18+ with three@0.128.0 installed for the headless check. Python 3.10+ with python-pptx for the .pptx converter and its tests. The visual check needs a browser tool (Claude's built-in browser or Claude in Chrome); WebGL is required only to view.
metadata:
  version: "1.0"
  skill-author: LumaVista.BIO
  last-reviewed: "2026-11-29"
---

# 3D science explainer

For "make a 3D explainer", "fly through these concepts", "turn this deck into
something immersive", "an interactive explainer with narration". Produces ONE
self-contained HTML page.

## Scope

**This skill does:** the scene-path architecture, HUD and kinetic typography,
synthesized audio, narration with captions, accessibility, mobile support,
offline bundling, headless testing, a visual check of every scene, and
conversion from an existing `.pptx`.

**This skill does not** produce slide decks. A deck with bullets and a title
bar belongs to a slide artifact type or the `pptx` skill. Reach for this only
when the *spatial* treatment is the point — structure, scale, process, or
anatomy that a flat slide cannot carry. A bar chart does not improve by being
extruded.

## Workflow

1. **Settle the subject.** These requests specify *how* in detail and often
   never say what the explainer is **about**. Ask that one question; infer the rest.
2. **Convert** an existing deck if there is one (below).
3. **Start from `assets/template.html`.** Replace `SCENES`; keep the engine.
4. **Write the copy** to the copy rules below.
5. **Headless check** in all three profiles until each prints `PASSED`.
6. **Visual check** every scene, fix what it finds, re-check.
7. **Deliver** with a short per-scene note of what the visual check changed,
   and any check that could not run.

Do not skip 5 or 6 and do not report them as done when they were not.

## From PowerPoint

`python scripts/pptx_to_scenes.py deck.pptx -o scenes.json [--media-dir media]`

Emits one scene per slide with a camera anchor already laid out. The title is
found by **type size rather than position** — decks stack a small all-caps
label (the eyebrow) above the real title — and where a deck inherits its sizes
from the layout, as most do, the slide's title placeholder wins. Footers, slide
numbers and dates are dropped by placeholder type; a bare number in the body
("42") is kept, because there it is usually the point of the slide. Text inside
grouped shapes is read.

Narration comes from **speaker notes**, because notes are already written to
be spoken. Presenter cues (`[click]`, `(pause)`, "Next slide") are removed, but
a sentence that merely starts with "Next" is kept. Slides without usable notes
are flagged `TODO rewrite as speech`.

What the script deliberately will not do, and you must:

- **Rewrite bullets into HUD copy.** Two short lines per scene. Six bullets
  become one sentence or a `beats` entry, not six lines of overlay.
- **Choose each scene's 3D subject.** The `subject` field is left as a TODO on
  purpose, and it is the whole job: deciding that "Throughput" becomes a
  widening pipe with stalled segments. Nothing can infer that from bullet text,
  and a scene chosen badly is worse than a slide left out.
- **Merge and cut.** A 20-slide deck is not 20 scenes. Agenda, thank-you and
  divider slides have no spatial content; fold or drop them.

Extracted images are for reference while deciding what to model — do not embed
deck screenshots in the page.

## Starter page

`assets/template.html` is a complete, working explainer with three placeholder
scenes (structure, scale, process). It already passes the headless check in all
profiles and implements everything in this file: the NaN guards, the marker
tokeniser, the narration engine, captions, transcript, reduced motion, touch,
the click gate and a review mode for the visual check.

Each scene is data plus a `build(g, P)` function that adds the 3D subject to
group `g` and may return `update(t, dt)`. Register every material through
`P.mat(material, baseOpacity)` so the fade reaches it. Scene positions come
from `place(i)`, the same path the converter lays out, so converted `cam` and
`look` values drop in unchanged.

**Three.js r128 is deliberate.** cdnjs, the CDN that claude.ai artifacts may
load from, carries the global `THREE` build only up to r128, and later releases
removed that build entirely. Do not "upgrade" it without also moving to ES
modules, which the harness cannot load.

## Architecture

**Scenes are places, not slides.** Anchors lie along a path in world space
(~195 units apart). Each scene declares `cam`, `look`, a chord, HUD copy and
narration. Advancing damps the camera toward the next `cam`/`look`, so
navigation *is* flight.

```js
function damp(cur, tgt, k, dt){ return tgt + (cur - tgt) * Math.exp(-k * dt); }
```

**Fade by distance in scene-index space.** Keep a `smooth` index that damps
toward `idx`; group *i* gets `f = smoothstep(1 - |i - smooth|)`. Register every
material once at build time with its base opacity; never traverse per frame.
`FogExp2` at ~0.0043 leaves neighbours half-dissolved — that sells the depth.

**Frame the subject beside the text, not behind it.** The HUD sits top-left, so
shift the projection with `camera.setViewOffset`: subject right of the text on
wide screens, below it on tall ones. The geometry and converted camera values
stay untouched.

**Budget.** Cull to `|i - smooth| <= 1`. Peak ~300 drawable objects is
comfortable; ~200 on a phone. Points need a round sprite texture or they render
as squares.

## Three failure modes that are invisible until they bite

### 1. The NaN cascade — silently blanks the whole canvas

A negative, zero or non-finite `dt` inverts the damping, overshoots to Infinity,
then NaN. The killer is the fade test: `if (f <= 0.004) hide()` is **false for
NaN**, so every group is switched *visible* with an unrenderable opacity and
nothing draws again. No error, no recovery, for the rest of the session.

```js
if (!(dt > 0)) dt = 1/60; else if (dt > 0.08) dt = 0.08;   // clamp both ends
if (!(f > 0.004)) { hide(); return; }                      // NaN-safe: unknown hides
if (!isFinite(camPos.x + camPos.y + camPos.z + smooth)) {  // snap back, don't die
  camPos.fromArray(S.cam); lookPos.fromArray(S.look); smooth = idx;
}
```

Schedule `requestAnimationFrame` **first** in the loop, wrap the body in
try/catch, and report the first failure into a visible on-page element. A blank
screen must never be silent.

### 2. Kinetic typography that eats its own markup

Staggering words by splitting HTML on whitespace tears `<span class="hl">` into
pieces, and the reader sees `class="hl">word` on screen. Use custom markers and
a tokeniser that tracks them — never a whitespace split on HTML:

```js
const re = /<(hl|num|warn)>|<\/(?:hl|num|warn)>|[^<]+/g;   // open | close | text
// on text runs only: split to words, wrap each with the active class + a stagger delay
```

### 3. Speech synthesis is unreliable by default

All of these are real, all are silent, and together they produce "narration
breaks up" and "autoplay advances too early".

- **`cancel()` then `speak()` in the same tick is swallowed** by Chrome and
  Edge. Delay the first utterance ~130 ms after a cancel.
- **Utterances are garbage-collected mid-speech**, firing no events. Hold them
  in a live array until `onend`.
- **`onerror` is not "finished".** `interrupted` and `canceled` are errors you
  caused — ignore them. Anything else should skip that *sentence* and continue.
  **If autoplay pacing reads a flag that `onerror` sets, one stalled utterance
  both kills the narration and advances the slide** — two complaints, one line.
- **Network voices stall with no `onend`.** Watchdog per utterance sized from
  word count (≈2.6 words/s at rate 0.95, ×2 plus 5 s), then force the queue on.
- **~15 s cutoff on local voices.** `pause()`/`resume()` every 9 s, desktop only
  and only for long sentences — the trick breaks speech on mobile.
- **Hidden tabs pause speech** and do not always resume: handle
  `visibilitychange`.
- **`speechSynthesis.speaking` is a property, not a method.** Calling it throws;
  testing `if (speechSynthesis.speaking)` against a stub that defines a method
  is always true.

Guard every callback with a generation counter bumped in `stop()`, or callbacks
from cancelled utterances drive the new queue.

Pace autoplay on the queue being genuinely empty, with a fallback cap derived
from the script's own length — a fixed ceiling cuts long scenes off mid-sentence.

## Narration quality

Quality depends on the **runtime**, not just the OS, and the gap is large:

| Runtime | What `getVoices()` offers |
|---|---|
| Electron app on Windows | only local SAPI5 — David, Mark, Zira. Robotic, and nothing better exists there |
| Edge | Microsoft *Online (Natural)* neural voices |
| Chrome | Google network voices |
| iOS / Android | good local voices |

So **pick one voice automatically and ship no picker** — a picker is useless
when the list holds nothing good. Rank: `premium|enhanced|neural|natural|siri`
+60, `localService === false` +26, `google` +22, en-GB +14; penalise
`compact|eloquence|` novelty names −80. When the winner is a legacy local voice,
disable pitch variation (SAPI warbles) and drop the rate to ~0.90.

**Always split narration into sentences** and speak them as separate utterances
with 150–260 ms gaps. One paragraph as a single utterance has no breath in it;
this is the largest naturalness gain available and it costs nothing.

When quality genuinely matters, recommend recording the script and embedding it
as base64 audio: four minutes of mono AAC is ~1 MB, well inside artifact limits,
and it sounds identical everywhere.

## Copy rules

Everything the audience reads or hears — eyebrow, title, HUD lines, narration,
captions, transcript — is written as plain human prose. These rules apply to
the presentation's output, not to code comments.

**Never:**

- **Dashes as punctuation:** no em dash (—), en dash (–), or spaced hyphen
  ( - ). Use a full stop, a comma, or a colon in body text. Hyphens inside
  words (two-step, 10-fold) and ranges written as "10 to 20" are fine.
- **Emoji or decorative symbols:** no ✨ → ✓ ★ • or similar. Units and maths
  (×, °, µ, ±, %) are content and are fine.
- **Stock phrases:** "delve", "it's not just X, it's Y", "not only X, but",
  "in today's world", "unlock", "seamless", "game-changer", "a testament to",
  "navigate the landscape", "ever-evolving", "tapestry", "harness the power",
  "dive into", "embark", "cutting-edge", "paradigm shift", "in conclusion".
- **Formula headlines:** no "Catchy phrase: explanation" titles. A title is one
  plain statement of what the scene shows.
- **Reflexive groups of three** ("fast, simple, and powerful"). A real list of
  three things (DNA, RNA and protein) is fine; a rhythm of three adjectives is not.

**Do:** short declarative sentences, numbers with units, the concrete noun
rather than the abstraction, one idea per HUD line.

The headless check enforces the first four automatically and fails on them; it
prints `WARN` for every three-item list so you decide each one.

## Accessibility

Built into the starter page; keep it when replacing the scenes.

- **Reduced motion.** Under `prefers-reduced-motion: reduce` the camera *cuts*
  between scenes instead of flying, the word stagger is off, and scene
  animations hold still. Fades still happen; nothing else moves.
- **Captions** of the sentence being spoken, on by default, toggled with `C` or
  a button. They are `aria-hidden` because the voice is already audible to
  screen-reader users; the HUD region is `aria-live="polite"` instead.
- **Transcript.** The full narration of every scene as text, behind a button
  and `T`. The only way to get the content without sound or motion.
- **Every action is a button** (≥42 px, `aria-pressed` on toggles, visible
  `:focus-visible` ring) as well as a key: arrows/PageUp/PageDown, Home/End,
  `A` autoplay, `M` sound, `C` captions, `T` transcript, `F` fullscreen, Esc.
- **Contrast.** HUD text keeps a dark shadow over the scene; captions sit on a
  solid panel.
- **Never color alone.** Where color carries meaning, repeat it in form: the
  starter's slow process stage is both warm-colored and narrower.

## Mobile

Treat it as a different device, not a narrow desktop.

- Detect `matchMedia('(pointer: coarse)')`; add a `touch` class to `<body>`.
- Tap advances; horizontal swipe (>44 px and >1.3× the vertical delta) navigates
  both ways; ignore vertical drags. **Gate swipe to `pointerType !== 'mouse'`**
  so a desktop parallax drag never navigates.
- No keyboard: ship the button row at ≥42 px tall. Hide any fullscreen control
  when `requestFullscreen` is absent (iPhone Safari).
- Perf: cap `pixelRatio` at 1.6 rather than 3 — the single biggest win —
  `antialias: false`, particle counts ×0.4 with point size ×1.45 to preserve
  apparent density, and drop blended overlays such as film grain.
- Add a `max-height` rule for landscape phones: shrink the title, hide secondary
  lines.
- Debounce resize ~180 ms; mobile fires it constantly as the address bar slides.
- `touch-action: none` on the canvas, `user-select: none` on the body.

Route keys, buttons and gestures through **one `act(name)` function**, with a
`syncBtns()` after each action, or the button states drift out of sync and lie.

## Offline download

Inline the library rather than linking a CDN: `npm install three@0.128.0`, then
replace the `<script src=…>` tag with `<script id="three-r128">` holding the
contents of `build/three.min.js`. The `id` keeps it apart from app code. Verify
zero remaining external `src`/`href` before shipping. ~640 KB total.

Everything used here works from `file://`: WebGL, Web Audio (after the click
gate) and speech synthesis. Tell the user the download is a frozen copy that
will not track later revisions.

## Headless check — not optional

```
npm install three@0.128.0                       # once, in the working directory
node scripts/headless_check.js page.html
MOBILE=1  node scripts/headless_check.js page.html
REDUCED=1 node scripts/headless_check.js page.html
```

WebGL cannot run in a container, but everything except rasterisation can. The
harness loads the **real** three.js and stubs only `WebGLRenderer`; a
hand-written three stub will pass code the real library rejects. Where the page
bundles three for offline use, it tests the **bundled** copy — the bytes that
ship. Its virtual timers run on the same clock as the frame loop, so watchdogs
and the post-cancel delay run at their true delays.

It asserts: navigation actually moves the scene counter (without that, every
later check silently tests scene 1); no NaN in any transform, opacity or the
camera; peak drawable object count; markup never leaking into visible text;
survival of backwards and NaN timestamps with culling intact; captions matching
the spoken sentence; autoplay holding while speech continues, recovering from a
`network` error mid-queue, and being rescued from a stall; under `REDUCED=1`,
that the camera cuts to the next scene rather than flying; on mobile, that
swipe navigates both ways while a vertical drag does not; and the copy rules.

The harness assumes a small page contract — a clickable start element, a host
element holding the per-scene copy, a counter element starting with the scene
number, a captions element, and keys for next/first/autoplay. These are named in
a `CONTRACT` object at the top of the script; change them to match your HUD.
Any check whose element is missing prints `SKIP`. **A SKIP tested nothing:
read the SKIP lines before trusting a PASS.**

Extend it with assertions for the failure you just fixed. Every check in it
exists because something silently broke first.

## Visual check — every scene, before delivery

The headless check cannot see. It will pass a scene whose subject sits behind
the title, renders as grey squares, or contradicts its own copy. So look at
every scene.

**How.** Use a browser tool: Claude's built-in browser, or Claude in Chrome.
Serve the folder (`python3 -m http.server 8765`) if the tool cannot open
`file://`, then load each scene in **review mode**:

```
http://localhost:8765/page.html#review&scene=1
```

Review mode skips the click gate, mutes sound, cuts the camera straight to the
scene and shows all text fully, so each screenshot is the scene's settled
frame. Changing the hash moves to another scene without reloading. Screenshot
at a desktop viewport, 1600×900 where the tool allows it.

If no browser tool is available, say so plainly and list the visual check as
not done. Never describe screenshots you did not take.

**For each scene, check:**

1. **It renders.** No red error banner, canvas not blank or black, the subject
   is present, materials are not black (missing light).
2. **Framing.** The subject is wholly in frame, clear of the title, HUD lines,
   counter, captions and controls, and large enough to read.
3. **Text.** Legible over what is behind it, nothing clipped or crossed by
   bright geometry, title at most two lines.
4. **The picture matches the words.** Every count, ratio, order and highlight
   the copy or narration claims is what the scene shows. "Each shell is 10×"
   over shells that are not 10× apart is an error, even though nothing failed.
   Numbers on screen match their source and carry their provenance.
5. **It reads in 3D.** Depth is legible (fog, light, overlap); nothing is
   cluttered past the point of reading; the eye lands on the right element
   first.
6. **Rendering artefacts.** Square particles, z-fighting, transparency sorting
   errors, shimmering thin lines, washed-out or blown highlights.
7. **Consistency.** Palette, marker colors (`hl`, `num`, `warn`) and type size
   mean the same thing in every scene.

**Fix, then look again.** Correct the scene (geometry, camera, copy, or all
three), re-screenshot that scene and re-check it. Repeat until it passes; after
three rounds on one scene, stop and report what remains to the user rather than
looping. When all scenes pass, run the headless check again, since visual fixes
change code.

**Report** one line per scene: what was wrong and what changed, or "clean".

## Tests

`python tests/test_pptx_to_scenes.py` builds decks with python-pptx and checks
the converter against each way a real deck fooled it: inherited font sizes,
headline numbers, cue-only notes, narration starting with "Next", grouped
shapes, soft line breaks, slide-number boxes.

## Scientific content

When the subject is the user's own work, reuse their established figures and
honour corrections made earlier in the conversation; carry the provenance of any
number that appears on screen. A beautiful scene asserting a superseded value is
worse than no scene. Where a claim rests on a single study, say so in the HUD
copy rather than letting the visual imply more certainty than the data supports.
