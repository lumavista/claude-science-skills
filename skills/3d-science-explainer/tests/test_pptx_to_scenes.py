#!/usr/bin/env python3
"""
Tests for scripts/pptx_to_scenes.py against decks built with python-pptx.

Each case is a way a real deck fooled an earlier version of the converter:
the wrong title on decks that inherit their font sizes, headline numbers
discarded as page numbers, narration lines dropped because they began with
"Next", text inside grouped shapes skipped, and soft line breaks leaking
through as vertical tabs.

    python tests/test_pptx_to_scenes.py        (needs python-pptx)
"""
import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib

try:
    from pptx import Presentation
    from pptx.util import Inches, Pt
except ImportError:
    sys.exit("python-pptx is required for these tests:  pip install python-pptx")

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "pptx_to_scenes.py")

LAYOUT_TITLE_AND_CONTENT, LAYOUT_TITLE_ONLY, LAYOUT_BLANK = 1, 5, 6


def tiny_png():
    """A valid 1x1 PNG, so picture extraction has something real to write."""
    def chunk(kind, data):
        body = kind + data
        return struct.pack(">I", len(data)) + body + struct.pack(">I", zlib.crc32(body))
    ihdr = struct.pack(">IIBBBBB", 1, 1, 8, 2, 0, 0, 0)
    idat = zlib.compress(b"\x00\xff\x00\x00")
    return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", idat) + chunk(b"IEND", b"")


def textbox(shapes, text, top_in, size_pt=None, left_in=0.5, width_in=9, height_in=0.6):
    box = shapes.add_textbox(Inches(left_in), Inches(top_in), Inches(width_in), Inches(height_in))
    box.text_frame.text = text
    if size_pt:
        for p in box.text_frame.paragraphs:
            for r in p.runs:
                r.font.size = Pt(size_pt)
    return box


def slide_sized_title(prs):
    """Explicit sizes: small all-caps label above the larger real title."""
    s = prs.slides.add_slide(prs.slide_layouts[LAYOUT_BLANK])
    textbox(s.shapes, "RESULTS", 0.4, 12)
    textbox(s.shapes, "Throughput doubled", 0.9, 40)
    textbox(s.shapes, "\u2022 First point\n\u2022 Second point", 4.0, 18, height_in=1.5)
    textbox(s.shapes, "7", 7.0, 10, left_in=9, width_in=0.5)          # page number, bottom strip
    s.notes_slide.notes_text_frame.text = (
        "[click]\nNext, we look at the data.\nNext slide\n"
        "It shows a clear doubling. [click] Note the error bars.")


def slide_inherited_title(prs):
    """Title placeholder with no explicit size, plus a short body box near the
    top that the old fallback picked as the title."""
    s = prs.slides.add_slide(prs.slide_layouts[LAYOUT_TITLE_AND_CONTENT])
    s.shapes.title.text = "Viral entry pathway"
    s.placeholders[1].text = "Receptor binding"


def slide_number_and_group(prs, png_path):
    """A headline number in the body must survive; text in a group must be read."""
    s = prs.slides.add_slide(prs.slide_layouts[LAYOUT_TITLE_ONLY])
    s.shapes.title.text = "Key figure"
    textbox(s.shapes, "42", 3.0, 96, left_in=4, width_in=2, height_in=1.5)
    grp = s.shapes.add_group_shape()
    textbox(grp.shapes, "Grouped caption text", 5.0, 14)
    grp.shapes.add_picture(png_path, Inches(1), Inches(5), Inches(0.5), Inches(0.5))
    s.notes_slide.notes_text_frame.text = "(pause)\nAdvance"           # cues only -> no narration


def slide_soft_break(prs):
    """Soft line break in the title, an inherited-size eyebrow, no speaker notes."""
    s = prs.slides.add_slide(prs.slide_layouts[LAYOUT_TITLE_ONLY])
    s.shapes.title.text_frame.text = "Two-line\vtitle"
    textbox(s.shapes, "SECTION FOUR", 0.0, None, height_in=0.3)
    textbox(s.shapes, "Body line", 3.0, 18)


def build_deck(path, png_path):
    prs = Presentation()   # default 10in x 7.5in template
    slide_sized_title(prs)
    slide_inherited_title(prs)
    slide_number_and_group(prs, png_path)
    slide_soft_break(prs)
    prs.save(path)


class ConverterTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        png = os.path.join(d, "dot.png")
        with open(png, "wb") as fh:
            fh.write(tiny_png())
        deck = os.path.join(d, "deck.pptx")
        build_deck(deck, png)
        out = os.path.join(d, "scenes.json")
        cls.media = os.path.join(d, "media")
        cls.proc = subprocess.run(
            [sys.executable, SCRIPT, deck, "-o", out, "--media-dir", cls.media],
            capture_output=True, text=True)
        if cls.proc.returncode != 0:
            raise RuntimeError("converter failed:\n" + cls.proc.stderr)
        with open(out, encoding="utf-8") as fh:
            cls.doc = json.load(fh)
        cls.s = cls.doc["scenes"]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_scene_count_and_geometry(self):
        self.assertEqual(self.doc["sceneCount"], 4)
        zs = [sc["anchor"][2] for sc in self.s]
        self.assertEqual(zs, sorted(zs, reverse=True), "anchors must march away from the origin")
        for sc in self.s:
            self.assertEqual(len(sc["cam"]), 3)
            self.assertEqual(sc["subject"].split(":")[0], "TODO")

    def test_title_by_size_not_position(self):
        self.assertEqual(self.s[0]["title"], "Throughput doubled")
        self.assertEqual(self.s[0]["eyebrow"], "RESULTS")

    def test_inherited_sizes_use_title_placeholder(self):
        self.assertEqual(self.s[1]["title"], "Viral entry pathway")
        self.assertEqual(self.s[1]["eyebrow"], "")
        self.assertIn("Receptor binding", self.s[1]["lines"])

    def test_page_number_dropped_headline_number_kept(self):
        self.assertNotIn("7", self.s[0]["lines"] + self.s[0]["beats"])
        self.assertIn("42", self.s[2]["lines"] + self.s[2]["beats"])

    def test_bullets_stripped(self):
        self.assertEqual(self.s[0]["lines"][:2], ["First point", "Second point"])

    def test_group_text_and_media_extracted(self):
        self.assertIn("Grouped caption text", self.s[2]["lines"] + self.s[2]["beats"])
        self.assertEqual(len(self.s[2]["media"]), 1)
        self.assertTrue(os.path.isfile(os.path.join(self.media, self.s[2]["media"][0])))

    def test_narration_keeps_next_and_drops_cues(self):
        say = self.s[0]["say"]
        self.assertTrue(say.startswith("Next, we look at the data."), say)
        self.assertIn("It shows a clear doubling. Note the error bars.", say)
        for cue in ("[click]", "Next slide"):
            self.assertNotIn(cue, say)

    def test_cue_only_notes_flagged_for_writing(self):
        self.assertTrue(self.s[2]["say"].startswith("TODO"), self.s[2]["say"])

    def test_soft_line_break_and_missing_notes(self):
        self.assertEqual(self.s[3]["title"], "Two-line title")
        self.assertEqual(self.s[3]["eyebrow"], "SECTION FOUR")
        self.assertNotIn("\v", json.dumps(self.doc))
        self.assertTrue(self.s[3]["say"].startswith("TODO"))
        self.assertEqual(self.doc["notesFound"], 1)
        self.assertIn("narration needs writing for slides: 2, 3, 4", self.proc.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
