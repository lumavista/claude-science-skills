#!/usr/bin/env python3
"""
Turn a .pptx into a scene scaffold for a 3D science explainer.

Reads each slide's title, body text and speaker notes and emits scenes.json:
one scene per slide, with a camera anchor already laid out along a flight path.
The narration ("say") comes from the speaker notes when present, because notes
are written to be spoken and bullet text is not.

This produces a SCAFFOLD, never a finished deck. Bullet lists must still be
rewritten into HUD copy, and each scene needs a 3D subject chosen by hand —
a slide that was a bar chart does not become a 3D scene automatically.

Usage:
    python pptx_to_scenes.py deck.pptx -o scenes.json [--media-dir media]

Requires python-pptx. Standard library otherwise.
"""
import argparse
import json
import math
import os
import re
import sys

try:
    from pptx import Presentation
    from pptx.enum.shapes import MSO_SHAPE_TYPE, PP_PLACEHOLDER
except ImportError:
    sys.exit("python-pptx is required:  pip install python-pptx  (inside a virtualenv)")


# Camera path. Anchors march away from the origin while swinging side to side
# and rising and falling, so the flight reads as travel rather than a tunnel.
# The multipliers are deliberately not commensurate, so the path does not repeat.
SPACING = 195.0   # world units between consecutive scenes
SWING   = 64.0    # lateral excursion
RISE    = 38.0    # vertical excursion

CHROME_PLACEHOLDERS = {PP_PLACEHOLDER.FOOTER, PP_PLACEHOLDER.SLIDE_NUMBER, PP_PLACEHOLDER.DATE}
TITLE_PLACEHOLDERS = {PP_PLACEHOLDER.TITLE, PP_PLACEHOLDER.CENTER_TITLE, PP_PLACEHOLDER.VERTICAL_TITLE}

# A speaker-notes line that is only a presenter cue: "[click]", "(pause)",
# "Next slide", "Click.", "Advance". A line that merely STARTS with "Next" is
# narration ("Next, we look at the data") and must be kept.
CUE_LINE = re.compile(
    r"^\s*(\[[^\]]*\]|\([^)]*\)|(next|click|advance)(\s+(to\s+)?(the\s+)?(next\s+)?slide)?"
    r"|(go\s+to\s+)?(the\s+)?next\s+slide)\s*[.!:]?\s*$", re.I)
INLINE_CUE = re.compile(r"\[(click|next|advance|pause)[^\]]*\]", re.I)


def anchor_for(i, spacing=SPACING, swing=SWING, rise=RISE):
    z = -spacing * i
    x = round(swing * math.sin(i * 1.18 + 0.5), 1)
    y = round(rise * math.sin(i * 0.73 + 1.9), 1)
    return {
        "anchor": [x, y, round(z, 1)],
        # sit back from the anchor and look just past it
        "cam": [round(x * 0.9, 1), round(y + 9, 1), round(z + 74, 1)],
        "look": [x, y, round(z - 2, 1)],
    }


# A calm minor-ish palette; scenes cycle through it so the chord changes per scene.
CHORDS = [
    [98, 146.83, 196, 261.63],
    [87.31, 130.81, 174.61, 261.63],
    [110, 164.81, 220, 329.63],
    [73.42, 110, 146.83, 220],
    [98, 146.83, 174.61, 293.66],
    [65.41, 98, 130.81, 196],
    [82.41, 123.47, 164.81, 246.94],
    [58.27, 87.31, 116.54, 174.61],
]


def para_text(p):
    # python-pptx renders a soft line break (<a:br/>) as a vertical tab
    return re.sub(r"\s+", " ", p.text.replace("\v", " ")).strip()


def shape_text(shape):
    if not shape.has_text_frame:
        return ""
    return "\n".join(para_text(p) for p in shape.text_frame.paragraphs).strip()


def placeholder_type(shape):
    if not shape.is_placeholder:
        return None
    try:
        return shape.placeholder_format.type
    except (AttributeError, ValueError):
        return None


def flat_shapes(shapes, group_top=None):
    """Yield (shape, top) for every shape, descending into groups.

    A child's own offsets are in the group's coordinate space, so children are
    placed at the outermost group's top — close enough for the vertical
    heuristics below, which only need to know roughly where on the slide it is.
    """
    for sh in shapes:
        top = group_top if group_top is not None else (sh.top or 0)
        if sh.shape_type == MSO_SHAPE_TYPE.GROUP:
            yield from flat_shapes(sh.shapes, top)
        else:
            yield sh, top


def max_pt(shape):
    """Largest explicit font size in a shape, 0 when everything is inherited."""
    if not shape.has_text_frame:
        return 0.0
    best = 0.0
    for p in shape.text_frame.paragraphs:
        for r in p.runs:
            if r.font.size is not None:
                best = max(best, r.font.size.pt)
    return best


def is_chrome(shape, top, slide_h, text):
    """Footers, page numbers and date stamps are deck furniture, not content."""
    if not text:
        return True
    if placeholder_type(shape) in CHROME_PLACEHOLDERS:
        return True
    if slide_h and top > 0.86 * slide_h:              # bottom strip
        return True
    # A bare number is a page number only in a margin. In the body it is
    # usually the point of the slide ("42", "3.2-fold", "10/12").
    if re.fullmatch(r"\d{1,3}", text) and slide_h and top < 0.08 * slide_h:
        return True
    return False


def title_candidates(slide, slide_h):
    """(top, explicit_pt, first_line, shape, is_title_placeholder) in the upper 42%."""
    cands = []
    for sh, top in flat_shapes(slide.shapes):
        t = shape_text(sh)
        if is_chrome(sh, top, slide_h, t) or len(t) > 160:
            continue
        if slide_h and top > 0.42 * slide_h:
            continue
        is_ph = placeholder_type(sh) in TITLE_PLACEHOLDERS
        cands.append((top, max_pt(sh), t.split("\n")[0].strip(), sh, is_ph))
    return cands


def pick_title(cands):
    """
    Decks commonly stack a small all-caps section label above the real title,
    so the topmost box is the wrong one. Rank by type size instead. Most decks
    inherit sizes from the layout, leaving none set on the runs; a title
    placeholder with an inherited size is therefore treated as the largest,
    unless it carries an explicit size that something else beats.
    """
    def size(c):
        if c[4] and c[1] == 0:
            return math.inf
        return c[1]

    if any(size(c) > 0 for c in cands):
        return max(cands, key=lambda c: (size(c), -c[0]))
    # no sizes and no title placeholder: topmost box, skipping an eyebrow-like label
    ordered = sorted(cands, key=lambda c: c[0])
    first = ordered[0]
    if len(ordered) > 1 and len(first[2]) <= 40 and first[2].isupper():
        return ordered[1]
    return first


def title_and_eyebrow(slide, slide_h):
    cands = title_candidates(slide, slide_h)
    if not cands:
        return "", ""
    title = pick_title(cands)
    return title[2], pick_eyebrow(cands, title)


def pick_eyebrow(cands, title):
    """The nearest short label above the title, if it is all-caps or smaller type."""
    above = [c for c in cands if c[0] < title[0] and c[3] is not title[3]]
    if not above:
        return ""
    cand = min(above, key=lambda c: abs(c[0] - title[0]))
    txt = cand[2]
    smaller = title[4] and title[1] == 0 or cand[1] < title[1]
    if len(txt) <= 40 and (txt.isupper() or smaller):
        return txt
    return ""


def body_lines(slide, slide_h, skip):
    out = []
    for sh, top in flat_shapes(slide.shapes):
        if not sh.has_text_frame:
            continue
        if is_chrome(sh, top, slide_h, shape_text(sh)):
            continue
        for p in sh.text_frame.paragraphs:
            t = para_text(p)
            if not t or t in skip:
                continue
            t = re.sub(r"^[•●▪\-\*–]\s*", "", t).strip()
            if t and t not in out and (len(t) > 2 or t.isdigit()):
                out.append(t)
    return out


def notes_text(slide):
    try:
        if slide.has_notes_slide and slide.notes_slide.notes_text_frame is not None:
            return slide.notes_slide.notes_text_frame.text.replace("\v", "\n").strip()
    except (AttributeError, KeyError):
        pass
    return ""


def to_say(notes, title, lines):
    """Narration: prefer speaker notes; they are already written to be spoken."""
    if notes:
        kept = []
        for ln in notes.splitlines():
            ln = INLINE_CUE.sub("", ln).strip()
            if ln and not CUE_LINE.match(ln):
                kept.append(ln)
        if kept:
            return re.sub(r"\s+", " ", " ".join(kept))
    # fall back to the visible copy, flagged so the author knows to rewrite it
    return "TODO rewrite as speech: " + " ".join([title] + lines[:2])


def tick_for(title, i):
    w = re.sub(r"[^A-Za-z0-9 ]", "", title or "").split()
    return w[0][:10] if w else "S%d" % (i + 1)


def extract_media(slide, i, media_dir):
    saved = []
    if not media_dir:
        return saved
    for j, (sh, _top) in enumerate(flat_shapes(slide.shapes)):
        if sh.shape_type != MSO_SHAPE_TYPE.PICTURE:
            continue
        img = sh.image
        ext = (img.ext or "png").lstrip(".")
        name = "slide%02d_%d.%s" % (i + 1, j, ext)
        with open(os.path.join(media_dir, name), "wb") as fh:
            fh.write(img.blob)
        saved.append(name)
    return saved


def build_scene(i, slide, slide_h, spacing, media_dir):
    title, eyebrow = title_and_eyebrow(slide, slide_h)
    lines = body_lines(slide, slide_h, {title, eyebrow})
    return {
        "index": i,
        "tick": tick_for(title, i),
        "eyebrow": eyebrow,                  # section label, when the slide had one
        "title": title or "Scene %d" % (i + 1),
        "lines": lines[:3],                  # HUD copy — rewrite, do not ship bullets
        "beats": lines[3:6],
        "say": to_say(notes_text(slide), title, lines),
        "chord": CHORDS[i % len(CHORDS)],
        "subject": "TODO: what is modelled in 3D here",
        "media": extract_media(slide, i, media_dir),
        **anchor_for(i, spacing),
    }


def needs_narration(scene):
    return scene["say"].startswith("TODO")


def report(scenes, notes_found, out):
    print("%d slides -> %s" % (len(scenes), out))
    print("speaker notes found on %d/%d slides" % (notes_found, len(scenes)))
    todo = [s["index"] + 1 for s in scenes if needs_narration(s)]
    if todo:
        print("narration needs writing for slides: %s" %
              ", ".join(str(t) for t in todo))
    print("every scene still needs its 'subject' chosen before building")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pptx")
    ap.add_argument("-o", "--out", default="scenes.json")
    ap.add_argument("--spacing", type=float, default=SPACING,
                    help="world units between scenes (default %(default)s)")
    ap.add_argument("--media-dir", default=None,
                    help="extract slide images here for reference (they are NOT "
                         "embedded in the 3D page; use them to decide what to model)")
    args = ap.parse_args()

    if args.media_dir:
        os.makedirs(args.media_dir, exist_ok=True)

    prs = Presentation(args.pptx)
    slide_h = prs.slide_height or 0
    scenes = [build_scene(i, slide, slide_h, args.spacing, args.media_dir)
              for i, slide in enumerate(prs.slides)]
    doc = {
        "source": os.path.basename(args.pptx),
        "sceneCount": len(scenes),
        "notesFound": sum(1 for s in scenes if not needs_narration(s)),
        "scenes": scenes,
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=2, ensure_ascii=False)
    report(scenes, doc["notesFound"], args.out)


if __name__ == "__main__":
    main()
