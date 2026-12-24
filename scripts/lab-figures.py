"""Draw the SVG figures of lab-ja.html from the CSV files written by lab-figures.R.
Usage: python3 lab-figures.py CSV_DIR IMAGE_DIR"""
import csv, math, sys
SRC, OUT = sys.argv[1:]
BLUE, ORANGE, AXIS = '#2f7cc8', '#d9622b', '#8a949d'   # readable on the light and the dark page
W, H = 480, 320

def read(name):
    with open(f'{SRC}/{name}.csv') as f:
        return [[float(v) for v in r] for r in list(csv.reader(f))[1:]]
def write(name, body, w=W, h=H):
    open(f'{OUT}/{name}.svg', 'w').write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}">{body}</svg>\n')
def line(pts, colour, width, opacity=1):
    d = 'M' + ' '.join(f'{x:.1f},{y:.1f}' for x, y in pts)
    return f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}" stroke-opacity="{opacity}" stroke-linejoin="round" stroke-linecap="round"/>'
def scale(lo, hi, a, b):
    return lambda v: a + (v - lo) / (hi - lo) * (b - a)
def axis(y):
    return f'<path d="M0,{y:.1f}H{W}" stroke="{AXIS}" stroke-opacity=".5"/>'

# 1. plane trajectories on the dark banner, brighter as time passes
for name, colour in (('plane-bm', '#8fc4f5'), ('plane-stable', '#ff9d66')):
    p = read(name); xs, ys = zip(*p); n = 460
    r = max(max(xs) - min(xs), max(ys) - min(ys)); k = (n - 24) / r
    ox, oy = (n - k * (max(xs) + min(xs))) / 2, (n - k * (max(ys) + min(ys))) / 2
    q = [(ox + k * x, oy + k * y) for x, y in p]; m = len(q) // 12 + 1
    write(name, ''.join(line(q[i:i + m + 1], colour, 1.1, round(.35 + .65 * i / len(q), 2)) for i in range(0, len(q), m)), n, n)

# 2-3. single paths; jumps larger than a threshold are drawn in orange
def single(name, lo, hi, jump=None, width=2.4):
    p = read(name); X, Y = scale(0, 1, 4, W - 4), scale(lo, hi, H - 8, 8)
    parts, run, jumps = [], [(X(p[0][0]), Y(p[0][1]))], []
    for a, b in zip(p, p[1:]):
        if jump and abs(b[1] - a[1]) > jump:
            jumps.append(line([(X(b[0]), Y(a[1])), (X(b[0]), Y(b[1]))], ORANGE, 3)); parts.append(run); run = [(X(b[0]), Y(b[1]))]
        else: run.append((X(b[0]), Y(b[1])))
    parts.append(run)
    write(name, axis(Y(0)) + ''.join(line(r, BLUE, width) for r in parts if len(r) > 1) + ''.join(jumps))
def span(names):
    v = [r[1] for n in names for r in read(n)]; return min(v), max(v)
walks = ['walk-20', 'walk-200', 'walk-bm']; lo, hi = span(walks)
for n in walks: single(n, lo, hi)
single('levy-bm', *span(['levy-bm'])); single('levy-cp', *span(['levy-cp']), jump=1e-9, width=3)
lo, hi = span(['levy-stable']); single('levy-stable', lo, hi, jump=(hi - lo) * .05)

# 4. mean reversion from many starting points (common scale)
for name in ('ou', 'ouj'):
    p = read(name); X, Y = scale(0, 8, 4, W - 4), scale(-14, 14, H - 4, 4)
    out = sum(abs(v) > 14 for r in p for v in r[1:])
    if out: print(name, out, 'points outside the frame')
    write(name, axis(Y(0)) + ''.join(line([(X(r[0]), Y(r[j])) for r in p], BLUE, 1.7, .8) for j in range(1, len(p[0]))))

# 5. distribution of the estimator and its normal approximation N(1, 2/T); x from 0 to 2
q = read('qmle'); top = math.sqrt(400 / 2 / (2 * math.pi)) * 1.12; X, Y = scale(0, 2, 0, W), scale(0, top, H - 4, 4)
for T in (25, 100, 400):
    v = [b for a, b in q if a == T]; print(T, 'n', len(v), 'mean %.3f' % (sum(v) / len(v)), 'sd %.3f' % (math.sqrt(sum((x - sum(v) / len(v)) ** 2 for x in v) / len(v))), 'theory %.3f' % math.sqrt(2 / T), 'outside', sum(x > 2 or x < 0 for x in v))
    w = {25: .1, 100: .05, 400: .025}[T]; body = ''
    for i in range(round(2 / w)):
        d = sum(i * w <= x < (i + 1) * w for x in v) / len(v) / w
        if d: body += f'<rect x="{X(i * w) + .75:.1f}" y="{Y(d):.1f}" width="{X(w) - 1.5:.1f}" height="{Y(0) - Y(d):.1f}" fill="{BLUE}" fill-opacity=".8"/>'
    s = 2 / T
    c = [(X(i / 200), Y(math.exp(-(i / 200 - 1) ** 2 / 2 / s) / math.sqrt(2 * math.pi * s))) for i in range(401)]
    write(f'qmle-{T}', axis(Y(0)) + body + line(c, ORANGE, 3.4))
