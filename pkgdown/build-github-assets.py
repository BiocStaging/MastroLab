#!/usr/bin/env python3
"""Generate the SVG pictures of the GitHub README and their text manifest.

Every color is parsed by CSS custom property name from pkgdown/extra.css
(:root for light, [data-bs-theme="dark"] for dark). The script stops if any
required token is missing. No hex color literal is written into this script.

Every visible word in banners, buttons, and badges is converted to compact SVG
path outlines using fontTools + IBM Plex Sans so GitHub <img> rendering never
depends on web fonts, while preserving the exact words in <title>, <desc>, and
pkgdown/github-assets-text.csv.

Run from the repository root:
    python3 pkgdown/build-github-assets.py
"""
import csv
import importlib.util
import math
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.ttLib import TTFont

REPO = Path(__file__).resolve().parent.parent
FIG_DIR = REPO / "man/figures"
FONT_DIR = Path(os.environ.get("MASTROLAB_FONT_DIR", "/usr/share/fonts/truetype/ibm-plex"))
FONT_BOLD = FONT_DIR / "IBMPlexSans-Bold.ttf"
FONT_SEMI = FONT_DIR / "IBMPlexSans-SemiBold.ttf"
FONT_REG = FONT_DIR / "IBMPlexSans-Regular.ttf"

def read_share_card_alt(repo_root: Path) -> str:
    """Return template.opengraph.image.alt from _pkgdown.yml.

    The website's share card and the manifest then carry the same alt text.
    The file is read line by line (standard library only): the value must be
    a double-quoted string on one line.
    """
    path = repo_root / "_pkgdown.yml"
    want = ["template", "opengraph", "image", "alt"]
    stack = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        m = re.match(r"^( *)([A-Za-z_][\w-]*):\s*(.*)$", raw)
        if not m:
            continue
        depth = len(m.group(1))
        while stack and stack[-1][0] >= depth:
            stack.pop()
        stack.append((depth, m.group(2)))
        if [k for _, k in stack] == want:
            val = re.fullmatch(r'"((?:[^"\\]|\\.)*)"', m.group(3).strip())
            if not val or not val.group(1).strip():
                raise RuntimeError(f"{path}: {'.'.join(want)} must be a non-empty double-quoted string")
            return val.group(1)
    raise RuntimeError(f"{path}: {'.'.join(want)} not found")


REQUIRED_LIGHT = [
    "--ml-plum", "--ml-plum-text", "--ml-teal", "--ml-teal-text",
    "--ml-amber", "--ml-violet", "--ml-violet-deep", "--ml-ink",
    "--ml-muted", "--ml-card-bg", "--ml-bg", "--ml-bg-subtle",
    "--ml-border", "--ml-border-strong", "--ml-dial-ink",
    "--ml-dial-muted", "--ml-hero-grad",
]
REQUIRED_DARK = [
    "--ml-plum", "--ml-plum-text", "--ml-teal", "--ml-teal-text",
    "--ml-amber", "--ml-violet", "--ml-violet-deep", "--ml-ink",
    "--ml-muted", "--ml-card-bg", "--ml-bg", "--ml-bg-subtle",
    "--ml-border", "--ml-border-strong", "--ml-dial-ink",
    "--ml-dial-muted", "--ml-hero-grad",
]


def parse_css_tokens(css_text: str, selector_pattern: str) -> dict:
    m = re.search(selector_pattern + r"\s*\{(.*?)\n\}", css_text, flags=re.S)
    if not m:
        raise RuntimeError(f"Missing CSS block for {selector_pattern}")
    out = {}
    for line in m.group(1).splitlines():
        tm = re.match(r"\s*(--ml-[a-z0-9-]+)\s*:\s*([^;]+);", line)
        if tm:
            out[tm.group(1)] = tm.group(2).strip()
    return out


def require_tokens(tokens: dict, names: list, block_name: str) -> dict:
    missing = [n for n in names if n not in tokens]
    if missing:
        raise KeyError(f"Missing required CSS tokens in {block_name}: {missing}")
    return {n: tokens[n] for n in names}


def hex_to_rgb(h: str) -> tuple:
    s = h.lstrip("#")
    return (int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16))


def rgb_to_hex(rgb: tuple) -> str:
    return "#{:02x}{:02x}{:02x}".format(
        max(0, min(255, int(round(rgb[0])))),
        max(0, min(255, int(round(rgb[1])))),
        max(0, min(255, int(round(rgb[2])))),
    )


def blend_over(fg_rgb: tuple, alpha: float, bg_hex: str) -> str:
    br, bg, bb = hex_to_rgb(bg_hex)
    return rgb_to_hex((
        fg_rgb[0] * alpha + br * (1.0 - alpha),
        fg_rgb[1] * alpha + bg * (1.0 - alpha),
        fg_rgb[2] * alpha + bb * (1.0 - alpha),
    ))


def parse_hero_grad_stops(grad_val: str, base_bg_hex: str) -> list:
    """Extract three (offset, hex_color) stops from --ml-hero-grad."""
    stops = []
    for m in re.finditer(
        r"(#[0-9a-fA-F]{6}|rgba\(\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*[0-9.]+\s*\))\s+(\d+)%",
        grad_val,
    ):
        col_raw, pct = m.group(1), m.group(2)
        if col_raw.startswith("#"):
            col_hex = col_raw.lower()
        else:
            nums = [float(x) for x in re.findall(r"[0-9.]+", col_raw)]
            col_hex = blend_over((nums[0], nums[1], nums[2]), nums[3], base_bg_hex)
        stops.append((f"{int(pct) / 100.0:g}", col_hex))
    if len(stops) < 2:
        raise RuntimeError(f"Could not parse gradient stops from: {grad_val}")
    return stops


def rel_luminance(hex_col: str) -> float:
    r, g, b = [c / 255.0 for c in hex_to_rgb(hex_col)]
    lin = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in (r, g, b)]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def contrast_ratio(c1: str, c2: str) -> float:
    l1, l2 = rel_luminance(c1), rel_luminance(c2)
    hi, lo = max(l1, l2), min(l1, l2)
    return (hi + 0.05) / (lo + 0.05)


def parse_description(desc_path: Path) -> dict:
    txt = desc_path.read_text(encoding="utf-8")
    fields = {}
    key = None
    for line in txt.splitlines():
        if not line.strip():
            continue
        if line[0].isspace() and key is not None:
            fields[key] = fields[key] + " " + line.strip()
        elif ":" in line:
            k, v = line.split(":", 1)
            key = k.strip()
            fields[key] = v.strip()
    return fields


class FontOutliner:
    """Converts UTF-8 text strings to compact deduplicated SVG <defs> + <use> outlines."""

    def __init__(self, font_path: Path):
        if not font_path.exists():
            raise FileNotFoundError(f"Font not found: {font_path}")
        self.font = TTFont(str(font_path))
        self.upem = self.font["head"].unitsPerEm
        self.cmap = self.font.getBestCmap()
        self.gset = self.font.getGlyphSet()
        self.hmtx = self.font["hmtx"].metrics
        self.kern_pairs = {}
        if "kern" in self.font:
            for st in self.font["kern"].kernTables:
                self.kern_pairs.update(st.kernTable)

    def _glyph_name(self, ch: str) -> str:
        cp = ord(ch)
        if cp not in self.cmap:
            raise KeyError(f"Character {ch!r} (U+{cp:04X}) missing from font")
        return self.cmap[cp]

    def measure(self, text: str, size: float, tracking: float = 0.0) -> float:
        scale = size / self.upem
        x = 0.0
        prev = None
        for ch in text:
            gname = self._glyph_name(ch)
            if prev is not None and (prev, gname) in self.kern_pairs:
                x += self.kern_pairs[(prev, gname)] * scale
            adv, _ = self.hmtx[gname]
            x += adv * scale + tracking
            prev = gname
        return max(0.0, x - tracking) if text else 0.0

    def render(self, text: str, x0: float, baseline_y: float, size: float,
               fill: str, id_prefix: str, tracking: float = 0.0) -> tuple:
        """Returns (defs_paths_str, uses_group_str, total_width).

        Emits glyph outlines in quantized 200-units/em integer space with
        relative SVG path commands so every SVG stays crisp and compact.
        """
        q_upem = 200.0
        q_ratio = q_upem / self.upem
        px_per_q = size / q_upem
        glyph_ids = {}
        defs = []
        uses = []
        x = x0 / px_per_q
        track_q = tracking / px_per_q
        prev = None
        for ch in text:
            gname = self._glyph_name(ch)
            if prev is not None and (prev, gname) in self.kern_pairs:
                x += self.kern_pairs[(prev, gname)] * q_ratio
            if ch != " ":
                if gname not in glyph_ids:
                    pen = SVGPathPen(self.gset)
                    self.gset[gname].draw(pen)
                    raw_d = pen.getCommands()
                    if raw_d:
                        gid = f"{id_prefix}{len(glyph_ids)}"
                        glyph_ids[gname] = gid
                        rel_d = self._quantize_rel_path(raw_d, q_ratio)
                        defs.append(f'<path id="{gid}" d="{rel_d}"/>')
                    else:
                        glyph_ids[gname] = None
                gid = glyph_ids[gname]
                if gid is not None:
                    uses.append(f'<use href="#{gid}" x="{int(round(x))}"/>')
            adv, _ = self.hmtx[gname]
            x += adv * q_ratio + track_q
            prev = gname
        total_w = max(0.0, (x - x0 / px_per_q - track_q) * px_per_q) if text else 0.0
        by = f"{baseline_y:.1f}".rstrip("0").rstrip(".")
        sc = f"{px_per_q:.4f}".rstrip("0").rstrip(".")
        group = f'<g fill="{fill}" transform="translate(0,{by}) scale({sc},-{sc})">' + "".join(uses) + "</g>"
        return "".join(defs), group, total_w

    @staticmethod
    def _quantize_rel_path(d: str, ratio: float) -> str:
        """Convert absolute font-unit SVG path to compact relative integer path."""
        tokens = re.findall(r"[A-Za-z]|-?\d+(?:\.\d+)?", d)
        out = []
        cmd = ""
        idx = 0
        cx, cy = 0, 0
        sx, sy = 0, 0

        def q(v: str) -> int:
            return int(round(float(v) * ratio))

        def fmt_nums(nums: list) -> str:
            parts = []
            for n in nums:
                s = str(n)
                if parts and not s.startswith("-"):
                    parts.append(" " + s)
                else:
                    parts.append(s)
            return "".join(parts)

        while idx < len(tokens):
            tk = tokens[idx]
            if tk.isalpha():
                cmd = tk
                idx += 1
                if cmd in ("Z", "z"):
                    out.append("z")
                    cx, cy = sx, sy
                continue
            if cmd == "M":
                nx, ny = q(tokens[idx]), q(tokens[idx + 1])
                out.append("m" + fmt_nums([nx - cx, ny - cy]))
                cx, cy = nx, ny
                sx, sy = nx, ny
                cmd = "L"
                idx += 2
            elif cmd == "L":
                nx, ny = q(tokens[idx]), q(tokens[idx + 1])
                dx, dy = nx - cx, ny - cy
                if dx == 0 and dy != 0:
                    out.append(f"v{dy}")
                elif dy == 0 and dx != 0:
                    out.append(f"h{dx}")
                elif dx != 0 or dy != 0:
                    out.append("l" + fmt_nums([dx, dy]))
                cx, cy = nx, ny
                idx += 2
            elif cmd == "H":
                nx = q(tokens[idx])
                if nx != cx:
                    out.append(f"h{nx - cx}")
                cx = nx
                idx += 1
            elif cmd == "V":
                ny = q(tokens[idx])
                if ny != cy:
                    out.append(f"v{ny - cy}")
                cy = ny
                idx += 1
            elif cmd in ("Q", "S"):
                x1, y1 = q(tokens[idx]), q(tokens[idx + 1])
                x2, y2 = q(tokens[idx + 2]), q(tokens[idx + 3])
                out.append(cmd.lower() + fmt_nums([x1 - cx, y1 - cy, x2 - cx, y2 - cy]))
                cx, cy = x2, y2
                idx += 4
            elif cmd == "T":
                nx, ny = q(tokens[idx]), q(tokens[idx + 1])
                out.append("t" + fmt_nums([nx - cx, ny - cy]))
                cx, cy = nx, ny
                idx += 2
            elif cmd == "C":
                x1, y1 = q(tokens[idx]), q(tokens[idx + 1])
                x2, y2 = q(tokens[idx + 2]), q(tokens[idx + 3])
                x3, y3 = q(tokens[idx + 4]), q(tokens[idx + 5])
                out.append("c" + fmt_nums([x1 - cx, y1 - cy, x2 - cx, y2 - cy, x3 - cx, y3 - cy]))
                cx, cy = x3, y3
                idx += 6
            else:
                idx += 1
        return "".join(out)


def extract_mark_inner(mark_svg: str, light_tok: dict, dark_tok: dict, theme: str) -> str:
    inner = re.sub(r"^.*?<svg[^>]*>", "", mark_svg, flags=re.S)
    inner = re.sub(r"</svg>\s*$", "", inner, flags=re.S)
    inner = re.sub(r"<!--.*?-->", "", inner, flags=re.S)
    inner = re.sub(r"\s+", " ", inner)
    inner = re.sub(r">\s+<", "><", inner).strip()
    if theme == "dark":
        # Map every light token present in meridian-mark.svg to its dark counterpart
        replacements = [
            (light_tok["--ml-ink"], dark_tok["--ml-dial-ink"]),
            (light_tok["--ml-dial-ink"], dark_tok["--ml-dial-ink"]),
            (light_tok["--ml-plum"], dark_tok["--ml-plum"]),
            (light_tok["--ml-teal"], dark_tok["--ml-teal"]),
            (light_tok["--ml-amber"], dark_tok["--ml-amber"]),
            (light_tok["--ml-card-bg"], dark_tok["--ml-card-bg"]),
        ]
        # Recolor muted limb strokes/band from meridian-mark.svg using dark tokens
        # Identify any remaining non-token neutral fills/strokes in meridian-mark.svg dynamically
        neutrals = sorted(set(re.findall(r"#[0-9a-fA-F]{6}", inner)))
        known_light = {k.lower() for k, _ in replacements}
        for h in neutrals:
            hl = h.lower()
            if hl not in known_light:
                lum = rel_luminance(hl)
                if lum > 0.75:
                    replacements.append((hl, dark_tok["--ml-bg-subtle"]))
                else:
                    replacements.append((hl, dark_tok["--ml-dial-muted"]))
        # Two-pass swap to avoid collisions
        for i, (src, _) in enumerate(replacements):
            inner = re.sub(re.escape(src), f"@@TOK{i}@@", inner, flags=re.I)
        for i, (_, dst) in enumerate(replacements):
            inner = inner.replace(f"@@TOK{i}@@", dst)
    return inner


def build_banner(theme: str, tok: dict, light_tok: dict, dark_tok: dict,
                 pkg_name: str, pkg_title: str, mark_svg: str,
                 f_bold: FontOutliner, f_reg: FontOutliner,
                 f_semi: FontOutliner, link_label: str) -> str:
    u = theme
    stops = parse_hero_grad_stops(tok["--ml-hero-grad"], tok["--ml-card-bg"])
    stop_xml = "".join(f'<stop offset="{o}" stop-color="{c}"/>' for o, c in stops)

    # Unrolled limb ruler (compact single-path geometry)
    x0, x1, n = 72, 760, 48
    maj_segs = []
    min_segs = []
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        xs = f"{x:.1f}".rstrip("0").rstrip(".")
        if i % 6 == 0:
            maj_segs.append(f"M{xs} 252v16")
        else:
            min_segs.append(f"M{xs} 259v9")
    xa = lambda idx: x0 + (x1 - x0) * idx / n

    d_title, g_title, _ = f_bold.render(pkg_name, 72.0, 142.0, 76.0, tok["--ml-ink"], f"t{u[0]}", tracking=-1.5)
    d_sub, g_sub, _ = f_reg.render(pkg_title, 74.0, 192.0, 24.5, tok["--ml-muted"], f"s{u[0]}", tracking=-0.1)
    emblem = extract_mark_inner(mark_svg, light_tok, dark_tok, theme)

    # Link pill above the title: the README wraps the banner in a link to the
    # website, and the pill says so.
    pill_fs, pill_pad, pill_h, pill_y = 21.0, 20.0, 42, 30
    pill_tw = f_semi.measure(link_label, pill_fs)
    pill_w = int(math.ceil(pill_tw + 2 * pill_pad))
    d_pill, g_pill, _ = f_semi.render(
        link_label, 72.0 + pill_pad, pill_y + 28.5, pill_fs, light_tok["--ml-card-bg"], f"p{u[0]}",
    )
    pill = (
        f'<rect x="72" y="{pill_y}" width="{pill_w}" height="{pill_h}" rx="21" fill="{light_tok["--ml-plum"]}"/>'
        f'{g_pill}'
    )

    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1280 320" width="1280" height="320" '
        f'role="img" aria-labelledby="bt-{u} bd-{u}">'
        f'<title id="bt-{u}">{pkg_name}: {pkg_title}</title>'
        f'<desc id="bd-{u}">{pkg_name} banner with Meridian M astrolabe emblem and degree scale ruler.</desc>'
        f'<defs>'
        f'<linearGradient id="bg-{u}" x1="0" y1="0" x2="1" y2="1">{stop_xml}</linearGradient>'
        f'<linearGradient id="top-{u}" x1="0" y1="0" x2="1" y2="0">'
        f'<stop offset="0" stop-color="{tok["--ml-plum"]}"/>'
        f'<stop offset="0.5" stop-color="{tok["--ml-amber"]}"/>'
        f'<stop offset="1" stop-color="{tok["--ml-teal"]}"/>'
        f'</linearGradient>'
        f'<clipPath id="cl-{u}"><rect x="1" y="1" width="1278" height="318" rx="20"/></clipPath>'
        f'{d_title}{d_sub}{d_pill}'
        f'</defs>'
        f'<rect x="1" y="1" width="1278" height="318" rx="20" fill="url(#bg-{u})" '
        f'stroke="{tok["--ml-border"]}" stroke-width="2"/>'
        f'<g clip-path="url(#cl-{u})">'
        f'<rect x="0" y="0" width="1280" height="7" fill="url(#top-{u})"/>'
        f'<circle cx="1040" cy="170" r="235" fill="none" stroke="{tok["--ml-plum"]}" stroke-opacity="0.16" stroke-width="1.5"/>'
        f'<circle cx="1040" cy="170" r="310" fill="none" stroke="{tok["--ml-teal"]}" stroke-opacity="0.14" stroke-width="1.5" stroke-dasharray="4 7"/>'
        f'<circle cx="1040" cy="170" r="390" fill="none" stroke="{tok["--ml-plum"]}" stroke-opacity="0.09" stroke-width="1.5"/>'
        f'</g>'
        f'<g transform="translate(905,28) scale(1.32)">{emblem}</g>'
        f'{g_title}{g_sub}{pill}'
        f'<path d="{"".join(maj_segs)}" fill="none" stroke="{tok["--ml-dial-ink"]}" stroke-linecap="round" stroke-width="2" opacity="0.9"/>'
        f'<path d="{"".join(min_segs)}" fill="none" stroke="{tok["--ml-dial-ink"]}" stroke-linecap="round" stroke-width="1.2" opacity="0.45"/>'
        f'<line x1="{x0}" y1="268" x2="{x1}" y2="268" stroke="{tok["--ml-dial-ink"]}" stroke-width="1.6" opacity="0.9"/>'
        f'<circle cx="{xa(12):.1f}" cy="240" r="7" fill="{tok["--ml-plum"]}"/>'
        f'<circle cx="{xa(24):.1f}" cy="240" r="6" fill="{tok["--ml-card-bg"]}" stroke="{tok["--ml-amber"]}" stroke-width="3"/>'
        f'<circle cx="{xa(36):.1f}" cy="240" r="7" fill="{tok["--ml-teal"]}"/>'
        f'</svg>'
    )


def build_rule(theme: str, tok: dict) -> str:
    maj = []
    mn = []
    for i in range(0, 121):
        x = 4.0 + i * 5.6
        xs = f"{x:.1f}".rstrip("0").rstrip(".")
        if i % 10 == 0:
            maj.append(f"M{xs} 3v10")
        else:
            mn.append(f"M{xs} 8v5")
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 680 16" width="680" height="16" aria-hidden="true">'
        f'<path d="{"".join(maj)}" fill="none" stroke="{tok["--ml-dial-ink"]}" stroke-width="1.4" opacity="0.7"/>'
        f'<path d="{"".join(mn)}" fill="none" stroke="{tok["--ml-dial-ink"]}" stroke-width="0.9" opacity="0.35"/>'
        f'<circle cx="340" cy="8" r="3.4" fill="{tok["--ml-bg"]}" stroke="{tok["--ml-amber"]}" stroke-width="2"/>'
        f'</svg>'
    )


def build_ring(colour: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 20 15" width="20" height="15" aria-hidden="true">'
        f'<circle cx="7.5" cy="7.5" r="4.6" fill="none" stroke="{colour}" stroke-width="3"/>'
        f'</svg>'
    )


def build_button(label: str, bg: str, border: str, fg: str, f_semi: FontOutliner, prefix: str) -> tuple:
    font_size = 14.0
    pad_x = 18.0
    tw = f_semi.measure(label, font_size)
    w = int(math.ceil(tw + 2 * pad_x))
    h = 36
    x0 = (w - tw) / 2.0
    baseline = 23.0
    d_txt, g_txt, _ = f_semi.render(label, x0, baseline, font_size, fg, prefix)
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'role="img" aria-label="{label}">'
        f'<title>{label}</title>'
        f'<defs>{d_txt}</defs>'
        f'<rect x="1" y="1" width="{w - 2}" height="{h - 2}" rx="17" fill="{bg}" '
        f'stroke="{border}" stroke-width="1.6"/>'
        f'{g_txt}</svg>'
    )
    return svg, w, h


def build_badge(left_txt: str, right_txt: str, left_bg: str, right_bg: str,
                fg: str, f_semi: FontOutliner, prefix: str) -> tuple:
    fs = 11.2
    pad = 8.0
    lw = f_semi.measure(left_txt, fs)
    rw = f_semi.measure(right_txt, fs)
    w1 = int(math.ceil(lw + 2 * pad))
    w2 = int(math.ceil(rw + 2 * pad))
    w = w1 + w2
    h = 20
    baseline = 14.0
    d1, g1, _ = f_semi.render(left_txt, (w1 - lw) / 2.0, baseline, fs, fg, f"{prefix}l")
    d2, g2, _ = f_semi.render(right_txt, w1 + (w2 - rw) / 2.0, baseline, fs, fg, f"{prefix}r")
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'role="img" aria-label="{left_txt}: {right_txt}">'
        f'<title>{left_txt}: {right_txt}</title>'
        f'<defs><clipPath id="cp-{prefix}"><rect width="{w}" height="{h}" rx="4"/></clipPath>{d1}{d2}</defs>'
        f'<g clip-path="url(#cp-{prefix})">'
        f'<rect width="{w1}" height="{h}" fill="{left_bg}"/>'
        f'<rect x="{w1}" width="{w2}" height="{h}" fill="{right_bg}"/>'
        f'</g>{g1}{g2}</svg>'
    )
    return svg, w, h


def build_foot_emblem(tok: dict) -> str:
    """Crisp 34px-optimized Meridian M emblem using theme tokens only."""
    ink = tok["--ml-dial-ink"]
    cut = tok["--ml-bg"]
    plum = tok["--ml-plum"]
    teal = tok["--ml-teal"]
    amber = tok["--ml-amber"]
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 200 200" width="34" height="34" aria-hidden="true">'
        f'<circle cx="100" cy="18" r="7.5" fill="none" stroke="{ink}" stroke-width="5"/>'
        f'<path d="M 83 37 C 90 35 94 27 100 25 C 106 27 110 35 117 37" fill="none" stroke="{ink}" stroke-width="4.5" stroke-linecap="round"/>'
        f'<circle cx="100" cy="108" r="73" fill="none" stroke="{ink}" stroke-width="5.5"/>'
        f'<circle cx="100" cy="96" r="44" fill="none" stroke="{amber}" stroke-width="3.6" opacity="0.9"/>'
        f'<path d="M 60 144 L 74 75 L 100 113 L 126 75 L 140 144" fill="none" stroke="{ink}" stroke-width="9" stroke-linecap="round" stroke-linejoin="round"/>'
        f'<circle cx="74" cy="75" r="12" fill="{plum}" stroke="{cut}" stroke-width="3.2"/>'
        f'<circle cx="126" cy="75" r="12" fill="{teal}" stroke="{cut}" stroke-width="3.2"/>'
        f'<circle cx="100" cy="113" r="8" fill="{cut}" stroke="{amber}" stroke-width="3.8"/>'
        f'<circle cx="100" cy="113" r="3" fill="{ink}"/>'
        f'</svg>'
    )


def main() -> None:
    css_text = (REPO / "pkgdown/extra.css").read_text(encoding="utf-8")
    light_tok = require_tokens(parse_css_tokens(css_text, r":root"), REQUIRED_LIGHT, ":root")
    dark_tok = require_tokens(
        parse_css_tokens(css_text, r'\[data-bs-theme="dark"\]'), REQUIRED_DARK, '[data-bs-theme="dark"]'
    )

    desc = parse_description(REPO / "DESCRIPTION")
    pkg_name = desc["Package"]
    pkg_title = desc["Title"]
    m_r = re.search(r"R\s*\(([^)]+)\)", desc["Depends"])
    if not m_r:
        raise RuntimeError(f"Could not parse R version from DESCRIPTION Depends: {desc.get('Depends')}")
    r_ver = m_r.group(1).strip()
    lic_short = desc["License"].split("+")[0].strip()

    mark_svg = (REPO / "pkgdown/assets/meridian-mark.svg").read_text(encoding="utf-8")

    f_bold = FontOutliner(FONT_BOLD)
    f_semi = FontOutliner(FONT_SEMI)
    f_reg = FontOutliner(FONT_REG)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    part1_files = []
    manifest_rows = []

    def write_fig(rel_name: str, content: str, theme: str, role: str, words: str, alt: str, src: str):
        ET.fromstring(content)  # Guard: every generated SVG must be XML-well-formed
        p = FIG_DIR / rel_name
        p.write_text(content, encoding="utf-8")
        sz = p.stat().st_size
        part1_files.append((f"man/figures/{rel_name}", sz))
        manifest_rows.append({
            "file": f"man/figures/{rel_name}",
            "theme": theme,
            "role": role,
            "visible_words": words,
            "alt_text": alt,
            "source_of_words": src,
            "bytes": sz,
        })

    # Banner (light & dark)
    link_label = "Open the website \u2192"
    banner_alt = f"{pkg_name}: {pkg_title}"
    write_fig(
        "banner-light.svg",
        build_banner("light", light_tok, light_tok, dark_tok, pkg_name, pkg_title, mark_svg, f_bold, f_reg, f_semi, link_label),
        "light", "banner", f"{banner_alt}; {link_label}", banner_alt, "DESCRIPTION Package + Title; link pill",
    )
    write_fig(
        "banner-dark.svg",
        build_banner("dark", dark_tok, light_tok, dark_tok, pkg_name, pkg_title, mark_svg, f_bold, f_reg, f_semi, link_label),
        "dark", "banner", f"{banner_alt}; {link_label}", banner_alt, "DESCRIPTION Package + Title; link pill",
    )

    # Limb rule (light & dark)
    write_fig("rule-light.svg", build_rule("light", light_tok), "light", "limb rule", "", "", "decorative")
    write_fig("rule-dark.svg", build_rule("dark", dark_tok), "dark", "limb rule", "", "", "decorative")

    # Four heading rings
    v_cr = contrast_ratio(light_tok["--ml-violet"], light_tok["--ml-bg"])
    vd_cr = contrast_ratio(light_tok["--ml-violet-deep"], light_tok["--ml-bg"])
    ring4_col = light_tok["--ml-violet"] if v_cr >= 3.0 else light_tok["--ml-violet-deep"]
    ring4_tok = "--ml-violet" if v_cr >= 3.0 else "--ml-violet-deep"
    print(f"Heading ring violet contrast on light bg: --ml-violet={v_cr:.2f}:1, --ml-violet-deep={vd_cr:.2f}:1 -> using {ring4_tok}")

    for idx, (col, tok_name) in enumerate([
        (light_tok["--ml-plum"], "--ml-plum"),
        (light_tok["--ml-teal"], "--ml-teal"),
        (light_tok["--ml-amber"], "--ml-amber"),
        (ring4_col, ring4_tok),
    ], start=1):
        write_fig(
            f"ring-{idx}.svg",
            build_ring(col),
            "both", "heading ring", "", "", "decorative",
        )

    # Three link buttons (exact README link texts)
    btn1_svg, _, _ = build_button(
        "Run your first analysis \u2192",
        light_tok["--ml-plum"], light_tok["--ml-plum"], light_tok["--ml-card-bg"],
        f_semi, "b1",
    )
    write_fig(
        "btn-start.svg", btn1_svg, "both", "link button",
        "Run your first analysis \u2192", "Run your first analysis", "README link 1",
    )

    for slug, label, src_lbl in [
        ("import", "Import your spreadsheet", "README link 2"),
        ("workflow", "Choose a workflow for your study", "README link 3"),
    ]:
        bl, _, _ = build_button(
            label, light_tok["--ml-card-bg"], light_tok["--ml-border-strong"],
            light_tok["--ml-ink"], f_semi, f"b{slug[0]}l",
        )
        bd, _, _ = build_button(
            label, dark_tok["--ml-card-bg"], dark_tok["--ml-border-strong"],
            dark_tok["--ml-ink"], f_semi, f"b{slug[0]}d",
        )
        write_fig(f"btn-{slug}-light.svg", bl, "light", "link button", label, label, src_lbl)
        write_fig(f"btn-{slug}-dark.svg", bd, "dark", "link button", label, label, src_lbl)

    # Two fixed badges
    b_lic, _, _ = build_badge(
        "license", lic_short, light_tok["--ml-ink"], light_tok["--ml-plum"],
        light_tok["--ml-card-bg"], f_semi, "bl",
    )
    write_fig(
        "badge-license.svg", b_lic, "both", "badge",
        f"license | {lic_short}", f"License: {lic_short}", "DESCRIPTION License",
    )
    b_r, _, _ = build_badge(
        "R", r_ver, light_tok["--ml-ink"], light_tok["--ml-teal-text"],
        light_tok["--ml-card-bg"], f_semi, "br",
    )
    write_fig(
        "badge-r.svg", b_r, "both", "badge",
        f"R | {r_ver}", f"R {r_ver}", "DESCRIPTION Depends",
    )

    # Foot emblem (light & dark)
    write_fig("foot-light.svg", build_foot_emblem(light_tok), "light", "foot", "", "", "decorative")
    write_fig("foot-dark.svg", build_foot_emblem(dark_tok), "dark", "foot", "", "", "decorative")

    # Size budget check: all README pictures together under 70,000 bytes
    total_part1 = sum(sz for _, sz in part1_files)
    print(f"README SVGs ({len(part1_files)} files): total = {total_part1} bytes (limit 70000)")
    for fn, sz in part1_files:
        print(f"  {fn:36s} {sz:6d} bytes")
    if total_part1 >= 70000:
        raise RuntimeError(f"README SVG total {total_part1} bytes exceeds the 70000 byte limit")

    # Add existing logo + share cards to github-assets-text.csv
    logo_svg_p = FIG_DIR / "logo.svg"
    manifest_rows.append({
        "file": "man/figures/logo.svg",
        "theme": "light",
        "role": "Package hex logo",
        "visible_words": pkg_name,
        "alt_text": "MastroLab hex logo: The Meridian M astrolabe",
        "source_of_words": "DESCRIPTION Package",
        "bytes": logo_svg_p.stat().st_size if logo_svg_p.exists() else 0,
    })

    # Read exact share-card words from pkgdown/build-og-card.py so the manifest
    # can never diverge from the rendered PNGs.
    og_spec = importlib.util.spec_from_file_location("build_og_card", REPO / "pkgdown/build-og-card.py")
    og_mod = importlib.util.module_from_spec(og_spec)
    og_spec.loader.exec_module(og_mod)
    share_words = og_mod.get_share_card_words(REPO)
    share_alt = read_share_card_alt(REPO)
    for card_rel, role_lbl in [
        ("pkgdown/assets/og-card.png", "website share card (1200x630)"),
        ("pkgdown/social-preview.png", "repository share card (1280x640)"),
    ]:
        cp = REPO / card_rel
        manifest_rows.append({
            "file": card_rel,
            "theme": "light",
            "role": role_lbl,
            "visible_words": share_words,
            "alt_text": share_alt,
            "source_of_words": "pkgdown/build-og-card.py (counts computed from the package sources)",
            "bytes": cp.stat().st_size if cp.exists() else 0,
        })

    csv_path = REPO / "pkgdown/github-assets-text.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["file", "theme", "role", "visible_words", "alt_text", "source_of_words", "bytes"],
        )
        w.writeheader()
        w.writerows(manifest_rows)
    print(f"Wrote {csv_path} ({len(manifest_rows)} rows)")


if __name__ == "__main__":
    main()
