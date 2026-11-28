"""Hand-built pixel-art anatomy figure (native resolution, no downscaling of an illustration).

Every part is rasterised straight onto a 192 x 237 pixel grid as a crisp silhouette, then coloured from a small, clearly
separated ramp (outline, shadow, base, light, highlight). Light always comes from the top left. Contours are one pixel, inner
detail is drawn as deliberate 1-pixel lines, overlaps get a one-pixel shadow band. No noise, no dithering, no blur.

Anatomy: an anterior skeleton reference sets the proportions and joints; organs follow the original figure's placement.
Run:  python gui/tools/anatomy_px.py      Output: gui/assets/xray_figure.png (192 x 237, RGBA, hard alpha)
"""
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

ASSETS = "gui/assets/"
AW, AH = 144, 178                       # the approved art grid (silhouette and landmarks live on it)
S = 192 / 144.0                         # pixels per art unit
PW, PH = 192, 237
SS = 8                                  # supersampling used only to decide which pixels a shape covers
src = np.asarray(Image.open(ASSETS + "xray_figure.before_retone.png").convert("RGBA"))[3::6, 3::6]
Ld = np.array([-0.5, -0.6, 0.62]); Ld /= np.linalg.norm(Ld)

rid = np.full((PH, PW), -1, np.int16); tone = np.zeros((PH, PW), np.int8); isout = np.zeros((PH, PW), bool)
RAMPS = []
def ramp(out, a, b, c, d): RAMPS.append({"out": out, "t": [a, b, c, d]}); return len(RAMPS) - 1

# ---- ramps: one family per material, four separated tones plus a darker outline
BODY = ramp((14, 30, 42), (30, 54, 68), (40, 72, 88), (52, 90, 108), (68, 112, 130))
BONE = ramp((70, 48, 44), (150, 120, 102), (212, 188, 156), (238, 222, 192), (255, 247, 224))
BONE_D = ramp((60, 42, 40), (120, 96, 84), (178, 154, 126), (208, 188, 158), (232, 216, 186))     # posterior bones sit a step darker
CART = ramp((70, 52, 48), (140, 126, 112), (190, 174, 152), (216, 202, 178), (238, 226, 204))
DARK = ramp((8, 8, 14), (14, 12, 20), (24, 20, 30), (38, 32, 44), (56, 48, 62))
LUNG = ramp((92, 40, 66), (150, 80, 108), (200, 118, 138), (230, 152, 166), (248, 190, 198))
HEART = ramp((70, 14, 28), (110, 26, 42), (158, 44, 58), (204, 70, 78), (236, 118, 112))
LIVER = ramp((78, 34, 44), (112, 52, 62), (150, 74, 80), (184, 100, 100), (214, 130, 122))
STOM = ramp((84, 34, 46), (126, 60, 70), (168, 86, 92), (204, 116, 114), (230, 150, 140))
SMALL = ramp((96, 44, 52), (156, 82, 84), (196, 112, 108), (226, 144, 132), (244, 176, 158))
COLON = ramp((84, 38, 46), (130, 66, 72), (166, 90, 92), (200, 118, 114), (226, 146, 136))
SPLEEN = ramp((60, 24, 56), (96, 46, 90), (132, 70, 120), (166, 98, 150), (196, 130, 176))
TRACH = ramp((60, 52, 56), (120, 108, 112), (170, 158, 156), (208, 196, 190), (232, 224, 216))

def spline(pts, closed=True, n=20):
    P = [np.array(p, float) for p in pts]; P = [P[-1]] + P + [P[0], P[1]] if closed else [P[0]] + P + [P[-1]]; out = []
    for i in range(1, len(P) - 2):
        p0, p1, p2, p3 = P[i - 1], P[i], P[i + 1], P[i + 2]
        for t in np.linspace(0, 1, n, endpoint=False):
            out.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t * t + (-p0 + 3 * p1 - 3 * p2 + p3) * t ** 3))
    if not closed: out.append(P[-2])
    return np.array(out)

def box_of(allpts, pad=3):
    a = np.vstack([np.array(p, float) for p in allpts]) * S
    return (int(max(0, np.floor(a[:, 0].min()) - pad)), int(max(0, np.floor(a[:, 1].min()) - pad)),
            int(min(PW, np.ceil(a[:, 0].max()) + pad)), int(min(PH, np.ceil(a[:, 1].max()) + pad)))

def raster(box, polys=(), strokes=(), holes=()):
    x0, y0, x1, y1 = box; w, h = x1 - x0, y1 - y0
    im = Image.new("L", (w * SS, h * SS), 0); d = ImageDraw.Draw(im)
    for pts in polys: d.polygon([((x * S - x0) * SS, (y * S - y0) * SS) for x, y in spline(pts)], fill=255)
    for pts, ws in strokes:
        pp = spline(pts, False, 14); seg = np.hypot(*np.diff(pp, axis=0).T); cum = np.r_[0, np.cumsum(seg)]; tt = cum / max(cum[-1], 1e-6)
        wl = ws if isinstance(ws, (list, tuple)) else [ws, ws]
        for i in range(len(pp) - 1):
            for f in np.linspace(0, 1, 4, endpoint=False):
                p = pp[i] + (pp[i + 1] - pp[i]) * f; t = tt[i] + (tt[i + 1] - tt[i]) * f
                r = max(np.interp(t, np.linspace(0, 1, len(wl)), wl) * S / 2, 0.5)
                cx, cy = (p[0] * S - x0) * SS, (p[1] * S - y0) * SS; d.ellipse([cx - r * SS, cy - r * SS, cx + r * SS, cy + r * SS], fill=255)
    for pts in holes: d.polygon([((x * S - x0) * SS, (y * S - y0) * SS) for x, y in spline(pts)], fill=0)
    return np.asarray(im.resize((w, h), Image.BOX), np.float32) > 0.5

def lines(box, polylines, width=1.0):                       # deliberate 1-pixel lines, in art coordinates
    x0, y0, x1, y1 = box; w, h = x1 - x0, y1 - y0
    im = Image.new("L", (w * SS, h * SS), 0); d = ImageDraw.Draw(im)
    for pl in polylines: d.line([((x * S - x0) * SS, (y * S - y0) * SS) for x, y in spline(pl, False, 10)], fill=255, width=int(width * SS), joint="curve")
    return np.asarray(im.resize((w, h), Image.BOX), np.float32) > 0.38

def shift(m, dy, dx):
    o = np.zeros_like(m); h, w = m.shape
    o[max(dy, 0):h + min(dy, 0), max(dx, 0):w + min(dx, 0)] = m[max(-dy, 0):h + min(-dy, 0), max(-dx, 0):w + min(-dx, 0)]; return o

def paint(box, mask, rampid, R, detail=None, outline=True, rim=True, shadow=True, base_bias=0):
    x0, y0, x1, y1 = box
    if not mask.any(): return
    e = ndi.distance_transform_edt(mask).astype(np.float32); Rp = max(R * S, 1.5)
    d = np.clip(e / Rp, 0, 1); hg = ndi.gaussian_filter((1 - (1 - d) ** 2) * Rp * 0.8, 0.6); gy, gx = np.gradient(hg); nl = np.sqrt(gx ** 2 + gy ** 2 + 1)
    dif = np.clip((-gx * Ld[0] - gy * Ld[1] + Ld[2]) / nl, 0, 1); u = (dif - 0.22) / 0.68
    t = np.digitize(u, [0.36, 0.66, 0.90]).astype(np.int8) + base_bias
    t = np.where(mask, ndi.median_filter(t, size=3), 0).astype(np.int8)            # clean colour clusters: no stray pixels
    if detail is not None: t = detail(t, mask, e, box)
    out = mask & (e <= 1.0) if outline else np.zeros_like(mask)
    if rim: t = np.where(mask & (e > 1.0) & (e <= 2.0) & (dif > 0.80), 3, t)
    sl = (slice(y0, y1), slice(x0, x1))
    if shadow:                                                                      # one-pixel shadow band on whatever lies beneath
        sh = (shift(mask, 1, 1) | shift(mask, 2, 2)) & ~mask & (rid[sl] >= 0) & (rid[sl] != rampid) & ~isout[sl]
        tone[sl] = np.where(sh, np.maximum(tone[sl] - 1, 0), tone[sl])
    rid[sl] = np.where(mask, rampid, rid[sl]); tone[sl] = np.where(mask, np.clip(t, 0, 3), tone[sl]); isout[sl] = np.where(mask, out, isout[sl])

def part(rampid, polys=(), strokes=(), holes=(), R=1.0, detail=None, **kw):
    box = box_of([spline(p) for p in polys] + [spline(s[0], False) for s in strokes], 3)
    if box[2] <= box[0] or box[3] <= box[1]: return
    paint(box, raster(box, polys, strokes, holes), rampid, R, (lambda t, m, e, b: detail(t, m, e, b)) if detail else None, **kw)

def erase_under(box, mask): pass

CX = 71.4
M = lambda pts: [(2 * CX - x, y) for x, y in pts]
def circ(x, y, r, n=14, sy=1.0): return [(x + r * np.cos(a), y + r * sy * np.sin(a)) for a in np.linspace(0, 2 * np.pi, n, endpoint=False)]
def sym(half): return half + M(half[1:-1])[::-1]
TX = lambda p: (71.4 + (p[0] - 73.2) * 0.86, p[1])
TL = lambda p: (71.4 + (p[0] - 73.2) * 0.72, 56.0 + (p[1] - 56.0) * 0.9)         # lungs sit well inside the ribcage
def TLs(pts): return [TL(p) for p in pts]
def T(pts): return [TX(p) for p in pts]

# ================================================================= body: clean human contour, quiet and dark
# Front-view human contour, left half from the crown down the arm, torso and leg to the crotch; the right half is its mirror.
# The distance to the bones varies with soft tissue: deltoid, forearm swell, waist, hip, thigh, knee, calf and ankle.
HALF = [(71.4, 9.4), (67.6, 9.8), (64.6, 11.6), (62.6, 14.6), (61.6, 18.4), (61.7, 22.6), (61.0, 24.2), (61.2, 27.4), (62.5, 28.8), (63.4, 31.8), (64.6, 33.4),   # head and ear
        (63.4, 34.4), (60.2, 35.2), (56.4, 36.2), (53.0, 38.0), (50.4, 40.8), (48.8, 44.4), (48.1, 49.0),                                                       # neck, sloping shoulder, deltoid
        (47.7, 54.0), (47.1, 58.6), (46.4, 62.4), (45.9, 65.4), (45.2, 69.0), (44.9, 72.6), (45.3, 77.0), (45.8, 81.6), (45.8, 85.6),                                           # upper arm, elbow, forearm to wrist
        (44.8, 87.6), (43.4, 90.6), (42.9, 94.4), (43.4, 97.2), (44.8, 98.2), (45.6, 100.6), (47.6, 102.2), (50.2, 102.2), (52.6, 100.6), (53.5, 97.6), (53.6, 92.0), (53.2, 88.0), (53.0, 85.4),   # hand
        (53.7, 79.0), (54.2, 72.6), (54.2, 67.6), (53.9, 64.6), (54.2, 60.0), (54.1, 56.4), (54.7, 53.2),                                                                       # inner arm up to the armpit
        (55.5, 54.6), (55.2, 59.6), (55.5, 65.4), (56.3, 70.8), (56.6, 75.4), (56.0, 80.6), (55.1, 85.6), (54.7, 90.6), (54.6, 96.0),                                           # chest side, waist, hip
        (54.4, 102.4), (54.7, 109.0), (55.5, 116.6), (56.6, 124.0), (57.0, 129.4), (56.5, 133.2), (56.9, 137.2), (56.2, 141.6), (56.4, 146.8), (57.4, 152.4), (58.2, 156.8),     # thigh, knee, calf, ankle
        (57.0, 160.8), (55.5, 164.4), (55.2, 169.0), (56.0, 172.8), (58.8, 175.2), (63.4, 175.6), (67.2, 174.2), (68.4, 170.6), (68.0, 165.6), (66.6, 161.4),                    # foot
        (66.0, 157.4), (66.6, 152.6), (67.9, 147.0), (68.2, 142.2), (67.3, 137.6), (67.6, 133.4), (67.3, 129.8), (68.2, 123.6), (69.2, 115.4), (70.2, 108.4), (70.8, 104.0), (71.4, 102.6)]   # inner calf, knee, thigh, crotch
OUTLINE = HALF + [(2 * 71.4 - x, y) for x, y in HALF[1:-1]][::-1]
bim = Image.new("L", (PW * SS, PH * SS), 0); ImageDraw.Draw(bim).polygon([(x * S * SS, y * S * SS) for x, y in OUTLINE], fill=255)
body = ndi.gaussian_filter(np.asarray(bim.resize((PW, PH), Image.BOX), np.float32) / 255, 0.55) > 0.5
def body_edges(t, m, e, box):                      # clean two-pixel bands: lit on edges facing the light (left), shaded on edges facing away
    left = m & ~(np.roll(m, 1, 1) & np.roll(m, 2, 1) & np.roll(m, 3, 1)); right = m & ~(np.roll(m, -1, 1) & np.roll(m, -2, 1) & np.roll(m, -3, 1))
    out_ = np.where(m, 1, 0); out_ = np.where(right, 0, out_); out_ = np.where(left, 2, out_); return out_.astype(np.int8)
paint((0, 0, PW, PH), body, BODY, 3.0, rim=False, shadow=False, detail=body_edges)
BODYMASK = body.copy()

def LD(spec):                                                   # detail: deliberate lines at given tones, never on the outline ring
    def fn(t, m, e, box):
        for polylines, val, width in spec:
            L = lines(box, polylines, width); t = np.where(L & m & (e > 1.0), val, t)
        return t.astype(np.int8)
    return fn
def chain(*fns):
    def fn(t, m, e, box):
        for f in fns: t = f(t, m, e, box)
        return t
    return fn
def bone(polys=(), strokes=(), holes=(), R=0.9, ramp=BONE, detail=None, **kw): part(ramp, polys=polys, strokes=strokes, holes=holes, R=R, detail=detail, **kw)
def hollow(polys): part(DARK, polys=polys, R=1.0, outline=False, rim=False, shadow=False)

# ================================================================= skeleton (back to front)
V = [circ(CX, 34.6 + i * 1.5, 1.15 + i * 0.07, 12, 0.62) for i in range(4)] + [circ(CX, 40.4 + i * 2.35, 1.3 + i * 0.045, 12, 0.8) for i in range(12)] + [circ(CX, 70.2 + i * 2.7, 2.0 + i * 0.06, 12, 0.66) for i in range(5)]
bone(polys=V, R=0.8, ramp=BONE_D, outline=False)
bone(polys=[[(68.0, 83.2), (74.8, 83.2), (73.8, 90.0), (71.4, 93.4), (69.0, 90.0)]], R=2.0, ramp=BONE_D)                               # sacrum
SC = [(57.4, 38.6), (59.8, 39.4), (61.8, 41.8), (61.9, 46.0), (61.2, 50.6), (60.0, 54.6), (58.4, 55.0), (57.2, 50.6), (56.2, 46.4), (56.0, 42.2)]
for sx in (-1, 1):                                                                                                                          # scapula, spine of the scapula as a light line
    P = (lambda p: p) if sx == -1 else M
    bone(polys=[P(SC)], R=2.0, ramp=BONE_D, detail=LD([([P([(62.0, 42.8), (59.8, 41.0), (57.6, 39.0)])], 3, 1.0), ([P([(61.4, 46.4), (60.6, 51.4), (59.4, 54.4)])], 0, 1.0)]))
ILI = [(68.6, 84.4), (64.6, 82.6), (60.4, 81.6), (57.0, 82.8), (55.4, 85.8), (55.4, 89.4), (56.8, 92.6), (59.2, 95.0), (62.6, 95.4), (65.2, 93.6), (66.8, 90.2), (67.8, 87.0)]
for sx in (-1, 1):
    P = (lambda p: p) if sx == -1 else M
    bone(polys=[P(ILI)], R=2.6, ramp=BONE, detail=LD([([P([(66.0, 83.4), (62.0, 82.0), (58.2, 82.6), (56.2, 85.2)])], 3, 1.0), ([P([(66.6, 86.6), (65.8, 90.6), (63.4, 94.4)])], 0, 1.0), ([P([(66.0, 85.4), (62.4, 87.0), (58.6, 89.6)])], 0, 1.0), ([P([(56.4, 86.0), (56.6, 88.6)])], 3, 1.0)]))   # crest lit, iliac fossa line

# --- intestines (reference: a front-view gastrointestinal diagram): a soft folded mass, small-bowel coils framed by a segmented colon
def tube(rampid, pts, radius, creases=(), soft=False):
    """One rounded tube drawn straight onto the pixel grid. radius(s, length) gives the half width in art units along the path.
    Tones follow the curve (lit toward the top left, shaded away), a one-pixel outline sits around it so it passes in front of
    whatever is beneath, and it casts a short shadow on the coils it crosses."""
    pp = spline(pts, False, 40); seg = np.hypot(*np.diff(pp, axis=0).T); cum = np.r_[0, np.cumsum(seg)]; L_ = cum[-1]
    su = np.arange(0, L_, 0.12); cx = np.interp(su, cum, pp[:, 0]) * S; cy = np.interp(su, cum, pp[:, 1]) * S
    rr_ = np.array([radius(v, L_) for v in su]) * S
    yy, xx = np.mgrid[0:PH, 0:PW].astype(np.float32); mask = np.zeros((PH, PW), bool); best = np.full((PH, PW), 9e9); tn = np.ones((PH, PW), np.int8); at = np.zeros((PH, PW))
    for x_, y_, r_, v in zip(cx, cy, rr_, su):
        x0, x1 = max(0, int(x_ - r_ - 1)), min(PW, int(x_ + r_ + 2)); y0, y1 = max(0, int(y_ - r_ - 1)), min(PH, int(y_ + r_ + 2))
        dx = xx[y0:y1, x0:x1] + 0.5 - x_; dy = yy[y0:y1, x0:x1] + 0.5 - y_; d = np.hypot(dx, dy) / r_
        inside = (d <= 1.0) & (d < best[y0:y1, x0:x1]); k = (-0.55 * dx - 0.83 * dy) / r_
        hi_, mid_ = (0.50, 0.02) if soft else (0.72, 0.22); t_ = np.where(k > hi_, 3, np.where(k > mid_, 2, np.where(k < -0.42, 0, 1)))
        mask[y0:y1, x0:x1] |= inside; best[y0:y1, x0:x1] = np.where(inside, d, best[y0:y1, x0:x1]); tn[y0:y1, x0:x1] = np.where(inside, t_, tn[y0:y1, x0:x1]); at[y0:y1, x0:x1] = np.where(inside, v, at[y0:y1, x0:x1])
    for c_ in creases:                                                                        # fold lines across the tube at the haustral constrictions
        tn = np.where(mask & (np.abs(at - c_) < 0.34), 0, tn)
    ring = ndi.binary_dilation(mask, structure=ndi.generate_binary_structure(2, 1)) & ~mask
    gut = np.isin(rid, [SMALL, COLON])
    sh = (shift(mask | ring, 1, 1) | shift(mask | ring, 2, 2)) & ~mask & ~ring & gut & ~isout
    tone[sh] = np.maximum(tone[sh] - (2 if soft else 1), 0)
    rid[mask] = rampid; tone[mask] = tn[mask]; isout[mask] = False
    if soft:                                                  # coils: hard line only where this tube falls into shadow, elsewhere a gentle shade
        dark = ring & (shift(mask, 1, 0) | shift(mask, 0, 1) | shift(mask, 1, 1)); light = ring & ~dark
        rid[light] = COLON; tone[light] = 0; isout[light] = False; rid[dark] = rampid; isout[dark] = True
    else:
        rid[ring] = rampid; isout[ring] = True

# Construction follows a front-view gastrointestinal diagram: a broad segmented colon (ascending side with the rounded cecum,
# a sagging transverse colon rising to a high splenic flexure, descending side, a sigmoid sweeping back to the middle, rectum)
# around irregular small-bowel loops of different sizes and directions. Nothing is drawn below the pelvis.
part(COLON, polys=[[(61.0, 82.0), (66.0, 81.8), (71.0, 83.2), (76.0, 82.6), (81.0, 80.2), (83.4, 82.8), (82.8, 88.4), (80.4, 91.6), (75.0, 92.8), (69.0, 93.0), (63.4, 92.6), (60.8, 89.0), (60.6, 85.0)]],
     R=2.0, detail=lambda t, m, e, box: np.zeros_like(t), outline=False, rim=False, shadow=False)               # deep recess behind the loops
LOOPS = [   # (path in art coordinates, half width), drawn back to front: turns point every which way, sizes differ
    ([(62.9, 88.2), (62.7, 85.2), (64.5, 83.7), (66.5, 84.7), (66.2, 87.0)], 1.12),                    # upright turn beside the ascending colon
    ([(74.4, 83.9), (77.2, 83.6), (78.3, 85.7), (76.4, 87.2), (74.8, 86.2)], 1.08),                    # round turn, upper side
    ([(80.9, 82.6), (79.7, 85.3), (81.5, 87.4), (80.3, 89.9)], 1.12),                                  # upright S along the descending colon
    ([(67.3, 83.9), (70.2, 84.1), (69.7, 86.5), (71.8, 87.5), (73.7, 85.4)], 1.18),                    # slanting loop under the transverse colon
    ([(61.8, 90.8), (64.1, 88.9), (67.0, 89.3), (68.9, 87.3)], 1.15),                                  # rising limb, lower side
    ([(73.9, 90.0), (76.1, 88.2), (78.8, 89.2), (78.4, 91.7), (75.9, 92.2)], 1.12),                    # turn above the sigmoid
    ([(70.3, 93.0), (68.9, 90.5), (70.5, 88.5), (73.0, 89.1), (73.5, 91.6), (75.0, 92.9)], 1.16),      # front loop in the middle
    ([(62.8, 92.9), (65.1, 90.9), (67.2, 91.2), (68.2, 93.2)], 1.02),                                  # small low turn
]
for pts, hw in LOOPS: tube(SMALL, pts, lambda v, L_, hw=hw: 1.13 * hw * min(1.0, 0.80 + 0.20 * min(v, L_ - v) / 1.4), soft=True)
COLP = [(62.0, 94.2), (59.8, 92.4), (58.9, 89.2), (59.0, 85.6), (59.3, 82.0), (60.8, 79.3), (63.4, 78.2),                     # cecum, ascending colon, hepatic flexure
        (66.4, 79.5), (70.0, 80.9), (73.8, 81.3), (77.4, 80.2), (80.2, 78.1), (82.8, 76.8),                                   # transverse colon rising to the splenic flexure
        (84.9, 78.4), (85.1, 82.0), (84.4, 85.8), (84.5, 88.8), (82.8, 91.9), (79.8, 93.7), (76.6, 93.9),                     # descending colon into the sigmoid
        (74.2, 92.2), (72.6, 90.6), (71.2, 90.8), (71.3, 92.8)]                                                               # sigmoid back to the middle, rectum behind the pubic joint
HAUSTRA = 3.5
def colon_radius(v, L_):
    bulge = abs(np.sin(np.pi * v / HAUSTRA)) ** 0.7; r = 0.86 + 0.88 * bulge                  # deep scallops: the segmented outline
    if v < 5.0: r += 0.45 * (1 - v / 5.0)                                                    # the broad rounded cecum
    tail = L_ - v
    if tail < 14: r = min(r, 0.85 + 0.075 * tail)                                            # sigmoid narrows into the rectum
    return r
_pp = spline(COLP, False, 40); _len = np.hypot(*np.diff(_pp, axis=0).T).sum()
tube(COLON, COLP, colon_radius, creases=[v for v in np.arange(HAUSTRA, _len - 6.0, HAUSTRA)])
# pubic and ischial rings of the pelvis lie in front of the lowest loops
PUB = [(59.0, 94.6), (59.6, 98.6), (61.8, 100.9), (65.2, 100.7), (67.4, 98.4), (68.0, 95.8), (70.0, 93.6), (71.4, 92.8), (71.4, 91.6), (69.4, 92.2), (66.6, 94.0), (65.8, 96.6), (64.4, 98.8), (62.8, 98.4), (61.6, 96.6), (62.0, 94.8)]
for sx in (-1, 1): bone(polys=[(PUB if sx == -1 else M(PUB))], R=1.2, ramp=BONE)

# --- legs: femur (head, angled neck, trochanter, flared condyles), patella, tibia (broad plateau), fibula
def leg(sx):
    P = (lambda p: p) if sx == -1 else M
    fem = [(P([(59.4, 103.6), (60.1, 112.0), (60.9, 122.0), (62.0, 131.2)]), [3.1, 2.3, 2.2, 2.6, 3.4]), (P([(62.4, 97.4), (60.6, 100.2), (59.4, 103.0)]), [2.1, 2.3, 2.7])]
    polys = [P(circ(62.6, 97.0, 2.1, 14)), P(circ(58.3, 102.4, 1.5, 10, 1.1)), P([(58.2, 131.0), (61.0, 130.4), (64.0, 130.8), (66.0, 132.4), (65.8, 134.8), (63.6, 135.6), (61.4, 134.4), (59.6, 135.4), (58.0, 134.0)])]
    bone(strokes=fem, polys=polys, R=1.1, detail=LD([([P([(60.2, 106.0), (60.8, 118.0), (61.8, 128.0)])], 3, 1.0)]))
    tib = [(P([(62.8, 136.8), (62.6, 148.0), (62.2, 158.4)]), [3.4, 2.2, 1.9, 2.5]), (P([(58.8, 138.0), (58.6, 148.0), (59.4, 158.8)]), [1.5, 1.0, 1.0, 1.3])]
    polys = [P([(59.4, 135.4), (63.0, 135.0), (66.0, 135.6), (66.2, 137.2), (63.0, 137.8), (59.6, 137.4)]), P(circ(63.4, 160.0, 1.3, 8)), P(circ(59.0, 160.2, 1.1, 8, 1.1)), P(circ(58.8, 137.4, 1.1, 8))]
    bone(strokes=tib, polys=polys, R=1.0, detail=LD([([P([(62.9, 140.0), (62.7, 150.0), (62.4, 156.0)])], 3, 1.0)]))
for sx in (-1, 1): leg(sx)

# --- arms: humerus with flared ends, ulna and radius sharing the elbow, wrist, palm, thumb and four fingers
def arm(sx):
    P = (lambda p: p) if sx == -1 else M
    hum = [(P([(53.6, 45.2), (51.8, 54.0), (50.6, 63.4)]), [2.6, 2.1, 1.8, 2.3])]
    hp = [P(circ(54.4, 44.2, 2.2, 12)), P(circ(52.0, 44.8, 1.2, 8)), P([(48.2, 63.0), (50.4, 62.6), (52.6, 63.0), (53.6, 65.0), (52.4, 67.2), (50.4, 67.8), (48.6, 67.2), (47.8, 65.0)])]
    bone(strokes=hum, polys=hp, R=1.0, detail=LD([([P([(53.0, 47.0), (51.8, 55.0), (50.8, 61.0)])], 3, 1.0), ([P([(49.2, 64.2), (50.4, 65.2), (52.2, 64.2)])], 0, 1.0)]))
    rad = [(P([(49.0, 67.6), (48.4, 77.0), (47.6, 86.0)]), [1.4, 1.2, 1.5, 2.3])]
    uln = [(P([(52.2, 66.0), (52.4, 76.0), (52.0, 86.0)]), [2.2, 1.3, 1.1, 1.3])]
    bone(strokes=rad, polys=[P(circ(49.2, 67.4, 1.1, 8))], R=0.9, detail=LD([([P([(48.8, 70.0), (48.4, 78.0), (48.0, 84.0)])], 3, 1.0)]))
    bone(strokes=uln, polys=[P([(51.0, 64.4), (53.4, 64.8), (53.6, 66.6), (51.2, 66.8)]), P(circ(52.0, 86.4, 0.9, 8))], R=0.9, detail=LD([([P([(52.5, 69.0), (52.5, 77.0), (52.1, 84.0)])], 3, 1.0)]))
for sx in (-1, 1): arm(sx)

# --- hands and feet: drawn pixel by pixel from small templates so every bone, gap and joint is placed deliberately.
# Letters are tones of the bone ramp: s shadow, a base, l light, h highlight. Dark gaps between bones come from the one-pixel outline.
TN = {"s": 0, "a": 1, "l": 2, "h": 3}
def stamp(tpl, x0, y0, mirror=False):
    mask = np.zeros((PH, PW), bool); tn = np.zeros((PH, PW), np.int8)
    for r_, row in enumerate(tpl):
        for c_, ch in enumerate(row):
            if ch == ".": continue
            x = x0 + c_ if not mirror else 189 - (x0 + c_); y = y0 + r_
            if 0 <= x < PW and 0 <= y < PH: mask[y, x] = True; tn[y, x] = TN[ch]
    ring = ndi.binary_dilation(mask, structure=ndi.generate_binary_structure(2, 1)) & ~mask
    ring &= (rid == -1) | (rid == BODY)
    rid[mask] = BONE; tone[mask] = tn[mask]; isout[mask] = False
    rid[ring] = BONE; isout[ring] = True
# relaxed left hand, palm to the viewer: compact carpals, four palm bones, fingers of different lengths with joint gaps, thumb outward and separate
HAND = ["....llhllll.",
        "....aaasaaa.",
        "...alasaslal",
        "..aaaaaaaaaa",
        "..l.l.l.l.l.",
        "..a.a.a.a.a.",
        ".a..a.a.a.a.",
        ".l..l.l.l.l.",
        "............",
        "a...a.a.a.a.",
        "a...a.a.a.a.",
        "....a.a.a...",
        "l.........a.",
        "a...a.a.a.a.",
        "....a.a.a...",
        "......a...a.",
        "....a...a.a.",
        "....l.a.l...",
        "......l....."]
# left foot, front view: talus under the ankle, lateral heel bone, midfoot block, five metatarsals fanning slightly outward, short toes on a curved contour, big toe on the inner side
FOOT_T = ["....lhhlll....",
          "...llaaaaal...",
          "..aalaaaaaal..",
          ".aaasaaaaaaal.",
          ".aaalaaasaaal.",
          "..aasaaaasaa..",
          "..aaaaaaaaaa..",
          "..l.l.l.l.ll..",
          "..a.a.a.a.aa..",
          "..a.a.a.a.aa..",
          ".a.a..a.a.aa..",
          ".l.l..l.l.ll..",
          "..............",
          ".a.a..a.a.aa..",
          ".l.a..a.a.aa..",
          "...l..l.a.aa..",
          "........l.....",
          "..........aa..",
          "..........ll.."]
for mirror_ in (False, True):
    stamp(HAND, 59, 116, mirror_); stamp(FOOT_T, 76, 213, mirror_)

# --- skull: cranium, cheekbones, maxilla and jaw are one outline; orbits, nose and mouth are openings in it
SKH = [(71.4, 11.6), (68.0, 12.2), (65.2, 14.6), (63.6, 18.0), (63.4, 21.6), (63.8, 24.2), (63.2, 26.4), (64.2, 28.4), (64.6, 31.0), (65.6, 33.4), (67.8, 35.0), (71.4, 35.8)]
SKULL = sym(SKH)
bone(polys=[SKULL], holes=[circ(CX - 3.1, 25.6, 1.85, 12, 0.8), circ(CX + 3.1, 25.6, 1.85, 12, 0.8), [(71.4, 26.8), (70.3, 29.2), (72.5, 29.2)], [(67.0, 29.8), (75.8, 29.8), (75.8, 32.4), (67.0, 32.4)]], R=3.6,
     detail=LD([([[(CX - 5.2, 14.4), (CX - 2.6, 13.0), (CX, 12.7), (CX + 2.6, 13.0), (CX + 5.2, 14.4)]], 0, 1.0),
                ([[(CX - 7.4, 25.8), (CX - 6.0, 27.6), (CX - 4.2, 28.2)], [(CX + 7.4, 25.8), (CX + 6.0, 27.6), (CX + 4.2, 28.2)]], 3, 1.0),
                ([[(CX - 6.8, 28.4), (CX - 6.6, 31.6), (CX - 5.0, 33.6)], [(CX + 6.8, 28.4), (CX + 6.6, 31.6), (CX + 5.0, 33.6)]], 0, 1.0)]))
hollow([circ(CX - 3.1, 25.6, 1.75, 12, 0.78), circ(CX + 3.1, 25.6, 1.75, 12, 0.78), [(71.4, 27.0), (70.5, 29.0), (72.3, 29.0)], [(67.4, 29.9), (75.4, 29.9), (75.4, 32.3), (67.4, 32.3)]])
TEETH = ramp((90, 76, 64), (150, 136, 116), (214, 202, 178), (240, 232, 210), (255, 250, 236))
def teeth_d(t, m, e, box):
    L = lines(box, [[(CX + i * 1.5 + 0.8, 29.0), (CX + i * 1.5 + 0.8, 32.5)] for i in range(-3, 3)], 0.8); return np.where(L & m, 0, t).astype(np.int8)
part(TEETH, polys=[[(67.4, 29.9), (75.4, 29.9), (75.4, 31.0), (67.4, 31.0)]], R=0.6, detail=teeth_d, outline=False, rim=False, shadow=False)
part(TEETH, polys=[[(67.6, 31.3), (75.2, 31.3), (75.2, 32.3), (67.6, 32.3)]], R=0.6, detail=teeth_d, outline=False, rim=False, shadow=False)

# --- brain: fills the cranial cutaway; winding sulci drawn as 1-pixel lines that follow each hemisphere's dome
BRAIN = ramp((84, 40, 62), (140, 84, 106), (186, 126, 140), (214, 154, 164), (238, 186, 192))
BH = [(71.4, 13.0), (68.4, 13.4), (65.8, 15.4), (64.8, 18.2), (64.9, 21.0), (66.0, 22.8), (67.8, 23.6), (69.6, 23.2), (71.4, 22.4)]
def brain_d(t, m, e, box):
    h, w = m.shape; rg = np.random.default_rng(7); n = ndi.gaussian_filter(rg.standard_normal((h, w)), 1.8); n /= n.std() + 1e-6
    ys, xs = np.nonzero(m); x0, x1 = xs.min(), xs.max(); wd = x1 - x0; ht = ys.max() - ys.min(); cy = ys.max() + 0.22 * ht
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float32)
    r = np.where(xx < (x0 + x1) / 2, np.hypot(xx - (x0 + 0.27 * wd), (yy - cy) * 1.1), np.hypot(xx - (x0 + 0.73 * wd), (yy - cy) * 1.1))
    f = np.sin(2 * np.pi * r / 5.4 + 1.6 * n)
    g = (f < -0.72) & m & (e > 1.0); cnt = ndi.convolve(g.astype(np.int8), np.ones((3, 3), np.int8), mode="constant"); g = g & (cnt >= 3)
    ridge = (f > 0.9) & m & (e > 1.6) & ~g
    t = np.where(ridge, 3, t); t = np.where(g, 0, t)
    cx = (x0 + x1) // 2; fis = m & (np.abs(xx - cx) < 0.6) & (yy < ys.max() - 0.25 * ht) & (e > 1.0); t = np.where(fis, 0, t)
    return t.astype(np.int8)
bone(polys=[sym(BH)], R=4.0, ramp=BRAIN, detail=brain_d)

# --- trachea and bronchi (behind the ribs)
def rings(t, m, e, box):
    L = lines(box, [[(70.0 + 0.0, y), (74.4, y)] for y in np.arange(38.4, 48.6, 1.15)], 0.8); return np.where(L & m & (e > 1.0), 0, t).astype(np.int8)
part(TRACH, strokes=[(T([(73.2, 37.6), (73.2, 43), (73.2, 49.2)]), 2.2), (T([(73.2, 48.8), (70, 51.2), (66.2, 54.4)]), [1.7, 1.1]), (T([(73.2, 48.8), (76.8, 51.2), (81.8, 54.6)]), [1.7, 1.1])], R=1.0, detail=rings)

# --- ribcage, sternum, clavicles: behind the lungs and larger than them, so the cage encloses the lungs without covering them
RW = [6.5, 8.5, 10.5, 12.2, 13.4, 14.2, 14.8, 14.8, 14.2, 13.0, 11.4, 9.8]
RD = [2.0, 4.5, 6.5, 8.0, 9.2, 10.0, 10.5, 10.5, 10.0, 9.0, 6.0, 4.0]
for k in range(10):
    ys = 40.0 + k * 2.9; w = RW[k] * 1.12; d = RD[k] * 0.8; yb = ys + d
    for sd in (-1, 1):
        X = lambda dx, sd=sd: CX + sd * dx
        bony = [(X(2.2), ys), (X(0.35 * w), ys + 0.14 * d), (X(0.72 * w), ys + 0.42 * d), (X(0.97 * w), ys + 0.74 * d), (X(0.93 * w), ys + 0.96 * d), (X(0.74 * w), yb)]
        bone(strokes=[(bony, 0.8)], R=0.5, ramp=BONE, outline=False, rim=False, shadow=False)
        if k < 7:
            yst = 40.2 + k * 2.9 * 0.86; rise = yb - yst
            cart = [(X(0.74 * w), yb), (X(0.52 * w), yb - 0.2 * rise), (X(0.28 * w), yb - 0.62 * rise), (X(1.6), yst)]
        elif k < 10: cart = [(X(0.74 * w), yb), (X(0.55 * w), yb - 1.6), (X(0.38 * w), yb - 4.0 + (k - 7) * 0.5)]
        else: continue
        bone(strokes=[(cart, 0.85)], ramp=CART, R=0.5, outline=False, rim=False, shadow=False)
bone(polys=[[(69.0, 38.2), (70.4, 37.9), (72.4, 37.9), (73.8, 38.2), (73.6, 43.4), (72.6, 43.8), (72.4, 56.2), (71.4, 56.8), (70.4, 56.2), (70.2, 43.8), (69.2, 43.4)], [(70.5, 56.4), (72.3, 56.4), (71.4, 59.6)]], R=1.0,
     detail=LD([([[(69.6, 43.8), (73.2, 43.8)]], 0, 1.0)]))
for sx in (-1, 1):                                              # clavicle rises from the manubrium to the acromion, which meets the scapula
    P = (lambda p: p) if sx == -1 else M
    bone(strokes=[(P([(70.2, 39.3), (66.2, 40.0), (61.8, 39.0), (58.2, 37.6)]), [1.9, 1.5, 1.4, 1.7])], polys=[P(circ(70.4, 39.2, 1.25, 8, 0.9)), P([(56.2, 37.0), (58.6, 36.9), (59.2, 38.6), (57.0, 39.0)])], R=0.9)

# --- lungs: smaller than the ribcage and drawn in front of it
RL = TLs([(65.5, 45.4), (68, 46.4), (70, 49), (71.8, 53), (72.2, 58), (71.6, 62.5), (69.4, 65.4), (66, 64.6), (62.5, 66.2), (60, 64.4), (58.4, 60), (58, 55), (59.3, 50), (62, 46.6)])
LL = TLs([(80.5, 45.6), (83.5, 46), (87, 48.5), (90.2, 53), (92, 58.5), (92, 63.5), (90, 66.4), (86, 66.2), (83.8, 64.8), (83.6, 62.4), (83.4, 59.6), (82.4, 56.0), (80.8, 52.4), (79.8, 49.2), (79.2, 47.0)])
lungR = [TLs(p) for p in ([(70.6, 50.8), (67.6, 53.6), (64.0, 56.2)], [(67.6, 53.6), (66.4, 50.4)], [(66.0, 55.0), (63.2, 52.8)], [(64.0, 56.2), (61.4, 59.6)], [(64.0, 56.2), (64.6, 60.4)])]
lungL = [TLs(p) for p in ([(77.4, 50.8), (80.8, 53.6), (84.6, 56.4)], [(80.8, 53.6), (82.0, 50.4)], [(82.8, 55.0), (85.4, 53.0)], [(84.6, 56.4), (87.2, 59.8)], [(84.6, 56.4), (84.0, 60.6)])]
fisR = [TLs(p) for p in ([(70.0, 58.4), (64.8, 59.0), (59.6, 57.6)],)]; fisL = [TLs(p) for p in ([(86.0, 48.4), (85.0, 56.0), (87.4, 63.0)],)]
part(LUNG, polys=[RL], R=4.5, detail=LD([(lungR, 0, 1.0), (fisR, 0, 1.0)]))
part(LUNG, polys=[LL], R=4.5, detail=LD([(lungL, 0, 1.0), (fisL, 0, 1.0)]))

# --- heart with its aortic arch (one form, in front of the ribcage)
HP = T([(76.8 + (x - 76.8) * 1.12, 56.4 + (y - 56.4) * 1.14) for x, y in [(72.4, 52.2), (75.6, 50.6), (79.4, 52), (82.6, 56.5), (83.6, 61.6), (80.4, 61), (76.8, 59.6), (73.8, 57.2), (72, 54.6)]])
AO = T([(76.2, 53.6), (76.4, 49.0), (78.2, 47.2), (80.2, 48.4), (80.6, 52.8)])
heart_lines = [([T([(73.4, 55.8), (76.6, 54.6), (80.4, 55.6), (82.4, 58.4)]), T([(77.0, 55.4), (78.8, 58.4), (80.8, 61.4)])], 0, 1.0),
               ([T([(75.0, 52.6), (77.0, 52.0)])], 3, 1.0)]
part(HEART, polys=[HP], strokes=[(AO, 2.3)], R=3.0, detail=LD(heart_lines))

# --- stomach and the spleen beside it
def SG(pts): return T([(76.0 + (x - 76.0) * 1.28, 65.0 + (y - 65.0) * 1.20) for x, y in pts])    # larger stomach, grown down and outward from under the heart
# the stomach's outlet runs straight on as the duodenum into the small-bowel loops, drawn as one shape so there is no seam
DUODENUM = [(71.8, 77.0), (70.4, 78.4), (69.9, 80.8), (70.2, 83.8), (71.4, 86.2), (73.8, 87.0)]
_before = (rid.copy(), tone.copy(), isout.copy())                      # the colon as drawn, to lay it back over the duodenum
part(STOM, strokes=[(DUODENUM, [2.6, 2.7, 2.9, 3.0, 3.0, 2.6])], polys=[SG([(75, 64.2), (78.6, 63), (82.6, 64.4), (85.6, 68), (86.2, 72.4), (84.2, 75.8), (80.6, 76.2), (77.4, 74.8), (75.8, 74.4), (74.6, 75.6), (73.2, 76.0), (73.6, 74.2), (75.4, 72.6), (75.8, 69.6), (75, 67.8)])], R=3.6,
     detail=LD([([SG([(78.0, 65.6), (80.4, 68.6), (80.6, 72.4)]), SG([(81.6, 65.4), (83.4, 68.4), (83.4, 72.0)])], 0, 1.0)]))
_bag = [SG([(75, 64.2), (78.6, 63), (82.6, 64.4), (85.6, 68), (86.2, 72.4), (84.2, 75.8), (80.6, 76.2), (77.4, 74.8), (75.8, 74.4), (74.6, 75.6), (73.2, 76.0), (73.6, 74.2), (75.4, 72.6), (75.8, 69.6), (75, 67.8)])]
_bx = (0, 0, PW, PH); _bag_m = raster(_bx, polys=_bag)
_behind = (_before[0] == COLON) & (rid == STOM) & ~_bag_m              # the duodenum passes behind the transverse colon
rid[_behind] = _before[0][_behind]; tone[_behind] = _before[1][_behind]; isout[_behind] = _before[2][_behind]
_under = (rid == STOM) & ~_bag_m & ~isout & (shift(_behind, 1, 0) | shift(_behind, 2, 0))
tone[_under] = np.maximum(tone[_under] - 1, 0)                          # the colon's shadow where the tube comes out below it
_join = (rid == STOM) & isout & ndi.binary_dilation((rid == SMALL) & ~isout, iterations=2) & (np.arange(PW)[None, :] >= int(72.4 * S)) & (np.arange(PH)[:, None] >= int(85.4 * S))
isout[_join] = False; tone[_join] = 1                                                      # open the lower end into the loop it joins
_below = (rid == STOM) & ~_bag_m & (np.arange(PH)[:, None] >= int(83.0 * S))
rid[_below] = SMALL                                                        # below the colon it carries on as small bowel
part(SPLEEN, polys=[T([(82.8, 64.6), (84.0, 64.8), (84.7, 67.2), (84.2, 69.6), (82.9, 69.2), (82.4, 66.8)])], R=1.2)

# --- liver: same shape as before, finished like the other organs (clean contour, few deliberate lines)
lv = Image.open(ASSETS + "liver_hd.png").convert("RGBA"); lw = int(round(104 / 864 * PW * 0.0 + 17.33 * S)); lh = int(round(lw * lv.size[1] / lv.size[0]))
lvm = np.asarray(lv.resize((lw, lh), Image.LANCZOS))[..., 3] > 127
cxp, cyp = 0.4618 * AW * S, 0.3661 * AH * S; lx0, ly0 = int(round(cxp - lw / 2)), int(round(cyp - lh / 2))
LB = (lx0 - 1, ly0 - 1, lx0 + lw + 1, ly0 + lh + 1); big = np.zeros((LB[3] - LB[1], LB[2] - LB[0]), bool); big[1:1 + lh, 1:1 + lw] = lvm
def liver_d(t, m, e, box):
    h, w = m.shape; X = lambda fx, fy: ((1 + fx * lw - 1) / S + box[0] / S, (1 + fy * lh - 1) / S + box[1] / S)
    L = lines(box, [[X(0.70, 0.08), X(0.62, 0.34), X(0.58, 0.62), X(0.60, 0.92)], [X(0.28, 0.30), X(0.40, 0.42), X(0.58, 0.46)], [X(0.30, 0.72), X(0.44, 0.62), X(0.58, 0.58)]], 1.0)
    return np.where(L & m & (e > 1.0), 0, t).astype(np.int8)
paint(LB, big, LIVER, 4.5, detail=liver_d)

# ----------------------------------------------------------------- write the sprite
colors = np.zeros((PH, PW, 4), np.uint8)
for r_i, rp in enumerate(RAMPS):
    sel = rid == r_i
    if not sel.any(): continue
    o = sel & isout; colors[o, :3] = rp["out"]; colors[o, 3] = 255
    for ti in range(4):
        s2 = sel & ~isout & (tone == ti); colors[s2, :3] = rp["t"][ti]; colors[s2, 3] = 255
Image.fromarray(colors, "RGBA").save(ASSETS + "xray_figure.png")
print("sprite", PW, PH, "colours", len(np.unique(colors[colors[..., 3] > 0][:, :3], axis=0)))
