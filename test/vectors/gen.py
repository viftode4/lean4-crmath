#!/usr/bin/env python3
"""
Generates `f64_F.txt.gz` and `f32_F.txt.gz` in Berkeley TestFloat format (`x [y] result flags`,
hex bit patterns) for the functions `F` other than `expm1`, which has its own script.

Usage: gen.py CORE_MATH_SRC [F...]   (default: all; CORE_MATH_SRC is CORE-MATH's `src` directory,
for example `native/core-math`)

The expected values are independent of CORE-MATH's code: they are computed with mpmath at 1200 and
1600 bits, which must round to the same result, and rounded to nearest-even with exact rational
arithmetic. A value within 2^-1100 (relative) of a floating-point number or of a midpoint between
two is checked for being exact (for example `pow 4 0.5` or `hypot 3 4`); if it is not, a value
near a midpoint is recomputed with more precision.
Special values (infinities, zeros, NaN, domain errors) follow C99 Annex F.

Flags: 0x01 inexact, 0x02 underflow (tiny before rounding and inexact), 0x04 overflow, 0x08 divide
by zero, 0x10 invalid. The inputs are special values and their neighbors, a sample of CORE-MATH's
hard-to-round cases (`.wc` files) and random inputs. Requires the `mpmath` package.
"""
import gzip, math, multiprocessing, os, random, struct, sys
from fractions import Fraction
import mpmath
from mpmath import mp, mpf

FORMATS = {
    64: dict(mbits=53, emin=-1022, emax=1023, nan=0x7FF8000000000000, digits=16, pack='d', int='Q'),
    32: dict(mbits=24, emin=-126, emax=127, nan=0x7FC00000, digits=8, pack='f', int='I'),
}
PRECS = (1200, 1600)

def to_bits(x, w):
    f = FORMATS[w]
    return struct.unpack('<' + f['int'], struct.pack('<' + f['pack'], x))[0]

def of_bits(b, w):
    f = FORMATS[w]
    return struct.unpack('<' + f['pack'], struct.pack('<' + f['int'], b))[0]

def rnd(x, w):
    """`x` rounded to format `w` (a Python float)."""
    return x if w == 64 else of_bits(to_bits(x, 32), 32)

def frac(v):
    sign, man, exp, _ = v._mpf_
    q = Fraction(int(man)) * Fraction(2) ** int(exp)
    return -q if sign else q

def grid(q, w):
    """`(ulp, e)`: the spacing of format `w` around the nonzero rational `q` and its exponent."""
    f = FORMATS[w]
    q = abs(q)
    e = q.numerator.bit_length() - q.denominator.bit_length()
    while Fraction(2) ** e > q: e -= 1
    while Fraction(2) ** (e + 1) <= q: e += 1
    return Fraction(2) ** (max(e, f['emin']) - (f['mbits'] - 1)), e

def round_rational(q, w, prec=None):
    """Rounds the nonzero rational `q` to format `w`: `(bits, flags, near)`. If `q` is only a
    `prec`-bit approximation, `near` is `'mid'` or `'rep'` when `q` is within 2^-(prec - 100)
    (relative) of a midpoint or of a floating-point number, else `None`. Otherwise `q` is exact."""
    f = FORMATS[w]
    s = -1 if q < 0 else 1
    ulp, e = grid(q, w)
    y = abs(q) / ulp
    n, r = divmod(y.numerator, y.denominator)
    r = Fraction(r, y.denominator)
    near = None
    if prec:
        tol = y / Fraction(2) ** (prec - 100)
        if abs(r - Fraction(1, 2)) < tol: near = 'mid'
        elif r < tol or 1 - r < tol: near = 'rep'
    if r > Fraction(1, 2) or (r == Fraction(1, 2) and n % 2): n += 1
    flags = 0 if r == 0 and not prec else 0x01
    v = n * ulp
    if v >= Fraction(2) ** (f['emax'] + 1):
        return to_bits(s * math.inf, w), 0x05, near
    if e < f['emin'] and flags: flags |= 0x02
    return to_bits(s * float(v), w), flags, near

def mp_value(g, args, w, exact_fn):
    """Rounds `g(*args)` computed by mpmath, at two working precisions that must agree. Near a
    midpoint or a floating-point number `c`, `exact_fn(c)` decides whether the value is exactly
    `c`; if not, a value near a midpoint is recomputed with more precision (Ziv's strategy)."""
    res = []
    for p in PRECS:
        while True:
            mp.prec = p
            q = frac(g(*[mpf(a) for a in args]))
            if q == 0: raise ValueError(f'zero value for {g} {args}')
            b, fl, near = round_rational(q, w, p)
            if near:
                ulp, _ = grid(q, w)
                c = round(q / (ulp / 2)) * (ulp / 2)
                if exact_fn is not None and exact_fn(c):
                    return round_rational(c, w)[:2]
            if near != 'mid': break
            p *= 2
            if p > 40000: raise ValueError(f'cannot decide {g} {args} (format {w})')
        res.append((b, fl))
    if res[0] != res[1]: raise ValueError(f'unstable result for {g} {args}')
    return res[0]

def is_int(x): return math.isfinite(x) and x == math.floor(x)
def is_odd_int(x): return is_int(x) and abs(x) < 2 ** 53 and int(x) % 2 == 1

# Each function maps finite or special inputs to `(bits, flags)`. `nan(w)` is invalid.
def nan(w, flags=0x10): return FORMATS[w]['nan'], flags
def val(x, w, flags=0): return to_bits(x, w), flags
def pi_over(k, w, sign=1): return mp_value(lambda: sign * mpmath.pi / k, [], w, None)

def unary(name, g, special, exact=None, clamp=None):
    def run(x, w):
        if math.isnan(x): return nan(w, 0)
        r = special(x, w)
        if r is not None: return r
        if clamp:
            r = clamp(x, w)
            if r is not None: return r
        return mp_value(g, [x], w, exact and (lambda c: exact(x, c)))
    return run

def zero_odd(x, w):
    return val(x, w) if x == 0 else None

def sp_exp(minus_inf):
    def sp(x, w):
        if x == math.inf: return val(math.inf, w)
        if x == -math.inf: return val(minus_inf, w)
        if x == 0: return val(1.0, w)
    return sp

def clamp_exp(hi, lo, low_val=0.0):
    def cl(x, w):
        if x > hi: return val(math.inf, w, 0x05)
        if x < lo: return val(low_val, w, 0x03 if low_val == 0.0 else 0x01)
    return cl

def sp_log(one_zero=True):
    def sp(x, w):
        if x == 0: return val(-math.inf, w, 0x08)
        if x < 0: return nan(w)
        if x == math.inf: return val(math.inf, w)
        if x == 1.0: return val(0.0, w)
    return sp

def exact_pow2(x, c):
    return c == 2 ** int(x) if is_int(x) else False

def exact_log2(x, c):
    m, e = math.frexp(x)
    return m == 0.5 and c == e - 1

def exact_log10(x, c):
    return c.denominator == 1 and 0 <= c <= 22 and Fraction(x) == 10 ** int(c)

def sp_trig(at_zero):
    def sp(x, w):
        if math.isinf(x): return nan(w)
        if x == 0: return val(x, w) if at_zero is None else val(at_zero, w)
    return sp

def sp_sinh(x, w):
    if math.isinf(x) or x == 0: return val(x, w)

def sp_cosh(x, w):
    if math.isinf(x): return val(math.inf, w)
    if x == 0: return val(1.0, w)

def sp_tanh(x, w):
    if math.isinf(x): return val(math.copysign(1.0, x), w)
    if x == 0: return val(x, w)
    if abs(x) > 50: return val(math.copysign(1.0, x), w, 0x01)

def sp_acosh(x, w):
    if x < 1: return nan(w)
    if x == 1: return val(0.0, w)
    if x == math.inf: return val(x, w)

def sp_atanh(x, w):
    if abs(x) > 1: return nan(w)
    if abs(x) == 1: return val(math.copysign(math.inf, x), w, 0x08)
    if x == 0: return val(x, w)

def sp_asin(x, w):
    if abs(x) > 1: return nan(w)
    if x == 0: return val(x, w)

def sp_acos(x, w):
    if abs(x) > 1: return nan(w)
    if x == 1: return val(0.0, w)

def sp_atan(x, w):
    if math.isinf(x): return pi_over(2, w, 1 if x > 0 else -1)
    if x == 0: return val(x, w)

def sp_rsqrt(x, w):
    if x == 0: return val(math.copysign(math.inf, x), w, 0x08)
    if x < 0: return nan(w)
    if math.isinf(x): return val(0.0, w)

def exact_rsqrt(x, c): return c != 0 and 1 / (c * c) == Fraction(x)

def sp_cbrt(x, w):
    if math.isinf(x) or x == 0: return val(x, w)

def exact_cbrt(x, c): return c ** 3 == Fraction(x)

def sp_log1p(x, w):
    if x == -1: return val(-math.inf, w, 0x08)
    if x < -1: return nan(w)
    if x == math.inf or x == 0: return val(x, w)

def atan2(y, x, w):
    if math.isnan(x) or math.isnan(y): return nan(w, 0)
    sy = 1 if math.copysign(1.0, y) > 0 else -1
    if y == 0:
        if math.copysign(1.0, x) > 0: return val(y, w)
        return pi_over(1, w, sy)
    if math.isinf(y):
        if x == math.inf: return pi_over(4, w, sy)
        if x == -math.inf: return mp_value(lambda: sy * 3 * mpmath.pi / 4, [], w, None)
        return pi_over(2, w, sy)
    if x == 0: return pi_over(2, w, sy)
    if x == math.inf: return val(sy * 0.0, w)
    if x == -math.inf: return pi_over(1, w, sy)
    return mp_value(mpmath.atan2, [y, x], w, None)

def hypot(x, y, w):
    if math.isinf(x) or math.isinf(y): return val(math.inf, w)
    if math.isnan(x) or math.isnan(y): return nan(w, 0)
    if x == 0 and y == 0: return val(0.0, w)
    s = Fraction(x) ** 2 + Fraction(y) ** 2
    return mp_value(mpmath.hypot, [x, y], w, lambda c: c >= 0 and c * c == s)

def pow_(x, y, w):
    if y == 0 or x == 1.0: return val(1.0, w)
    if math.isnan(x) or math.isnan(y): return nan(w, 0)
    odd = is_odd_int(y)
    if x == 0:
        if y < 0: return val(math.copysign(math.inf, x) if odd else math.inf, w, 0x08)
        return val(x if odd else 0.0, w)
    if math.isinf(y):
        if x == -1: return val(1.0, w)
        if (abs(x) < 1) == (y < 0): return val(math.inf, w)
        return val(0.0, w)
    if math.isinf(x):
        if x < 0: return val((-1.0 if odd else 1.0) * (0.0 if y < 0 else math.inf), w)
        return val(0.0 if y < 0 else math.inf, w)
    if x < 0 and not is_int(y): return nan(w)
    sign = -1 if x < 0 and odd else 1
    ax = abs(x)
    mp.prec = 64
    l2 = float(y * mpmath.log(ax, 2))
    if l2 > 1100: return val(sign * math.inf, w, 0x05)
    if l2 < -1200: return val(sign * 0.0, w, 0x03)
    if ax == 1: return val(sign * 1.0, w)
    def exact(c):
        # is `ax ^ y = c`? Write `ax = m * 2 ^ e` with `m` odd and `y = n / d` with `d = 2 ^ k`.
        if c <= 0: return False
        q = Fraction(ax)
        m = q.numerator * q.denominator
        m //= m & -m
        n, d = Fraction(y).numerator, Fraction(y).denominator
        if m == 1:  # `ax = 2 ^ e`, so `ax ^ y = 2 ^ (e * y)` is exact iff `e * y` is an integer
            e = q.numerator.bit_length() - q.denominator.bit_length()
            t = e * Fraction(y)
            return t.denominator == 1 and c == Fraction(2) ** int(t)
        # otherwise `m ^ n` is the odd part of `c ^ d`, a `d`-th power of an integer below 2 ^ 54,
        # so `n > 0`, `n / d ≤ 54 / log2 3` and `m` (below 2 ^ 53) is a `d`-th power, so `d < 53`
        if n <= 0 or y > 35 or d > 52: return False
        return c ** d == q ** n
    return mp_value(lambda a, b: sign * mpmath.power(a, b), [ax, y], w,
                    lambda c: exact(sign * c))

UNARY = {
    'exp': (unary('exp', mpmath.exp, sp_exp(0.0), None, clamp_exp(2000, -2000)), (-750, 710)),
    'exp2': (unary('exp2', lambda x: mpmath.power(2, x), sp_exp(0.0), exact_pow2,
                   clamp_exp(3000, -3000)), (-1080, 1025)),
    'log': (unary('log', mpmath.log, sp_log()), (0, 1e3)),
    'log2': (unary('log2', lambda x: mpmath.log(x, 2), sp_log(), exact_log2), (0, 1e3)),
    'log10': (unary('log10', mpmath.log10, sp_log(), exact_log10), (0, 1e3)),
    'log1p': (unary('log1p', mpmath.log1p, sp_log1p), (-1, 1e3)),
    'cbrt': (unary('cbrt', lambda x: mpmath.sign(x) * mpmath.cbrt(abs(x)), sp_cbrt, exact_cbrt),
             (-1e3, 1e3)),
    'sinh': (unary('sinh', mpmath.sinh, sp_sinh, None,
                   lambda x, w: val(math.copysign(math.inf, x), w, 0x05) if abs(x) > 2000
                   else None), (-720, 720)),
    'cosh': (unary('cosh', mpmath.cosh, sp_cosh, None,
                   lambda x, w: val(math.inf, w, 0x05) if abs(x) > 2000 else None), (-720, 720)),
    'tanh': (unary('tanh', mpmath.tanh, sp_tanh), (-20, 20)),
    'asinh': (unary('asinh', mpmath.asinh, sp_sinh), (-1e3, 1e3)),
    'acosh': (unary('acosh', mpmath.acosh, sp_acosh), (1, 1e3)),
    'atanh': (unary('atanh', mpmath.atanh, sp_atanh), (-1, 1)),
    'asin': (unary('asin', mpmath.asin, sp_asin), (-1, 1)),
    'acos': (unary('acos', mpmath.acos, sp_acos), (-1, 1)),
    'atan': (unary('atan', mpmath.atan, sp_atan), (-1e3, 1e3)),
    'sin': (unary('sin', mpmath.sin, sp_trig(None)), (-1e3, 1e3)),
    'cos': (unary('cos', mpmath.cos, sp_trig(1.0)), (-1e3, 1e3)),
    'tan': (unary('tan', mpmath.tan, sp_trig(None)), (-1e3, 1e3)),
    # Float32 only: CORE-MATH has no binary64 rsqrt, so there is no binary64 vector file.
    'rsqrt': (unary('rsqrt', lambda x: 1 / mpmath.sqrt(x), sp_rsqrt, exact_rsqrt), (0, 1e3)),
}
FLOAT32_ONLY = {'rsqrt'}
BINARY = {'atan2': atan2, 'hypot': hypot, 'pow': pow_}

def parse(t, w):
    t = t.strip().lstrip('+')
    x = float.fromhex(t) if '0x' in t.lower() else float(t)
    return rnd(x, w)

def hard_cases(path, w, arity, n):
    """About `n` evenly spaced cases of a CORE-MATH `.wc` file."""
    if not os.path.exists(path): return []
    rows = []
    for line in open(path):
        line = line.split('#')[0].strip()
        if not line: continue
        try:
            row = tuple(parse(t, w) for t in line.replace(',', ' ').split()[:arity])
        except ValueError:
            continue
        if len(row) == arity: rows.append(row)
    step = max(1, len(rows) // n)
    return rows[::step][:n]

def special_inputs(w, lo, hi):
    f = FORMATS[w]
    tiny = 5e-324 if w == 64 else 1e-45
    big = 1.7976931348623157e308 if w == 64 else 3.4028234663852886e38
    xs = [0.0, 1.0, 2.0, 0.5, 3.0, 10.0, 100.0, 0.1, 1e-5, math.pi, math.pi / 2, math.pi / 4,
          tiny, 2.0 ** f['emin'], big, math.inf, math.nan, 2.0 ** -(f['mbits'] + 1), lo, hi]
    out = []
    for x in xs:
        x = rnd(x, w)
        if math.isnan(x): out.append(x); continue
        out += [x, -x]
        if math.isfinite(x) and x != 0:
            b = to_bits(abs(x), w)
            for c in (b - 1, b + 1):
                v = of_bits(c, w)
                if math.isfinite(v): out += [v, -v]
    return out

def random_inputs(w, lo, hi, n, rng):
    out = []
    emin = -1074 if w == 64 else -149
    for i in range(n):
        k = i % 3
        if k == 0: x = rng.uniform(lo, hi)
        elif k == 1: x = rng.uniform(-1, 1) * 2.0 ** rng.randint(emin, 64)
        else: x = of_bits(rng.getrandbits(w), w)
        out.append(rnd(x, w))
    return out

def binary_inputs(name, w, n, rng):
    sp = special_inputs(w, -2, 2)
    pairs = [(a, b) for a in sp[::3] for b in sp[::3]]
    for i in range(n):
        k = i % 4
        if k == 0:
            a, b = of_bits(rng.getrandbits(w), w), of_bits(rng.getrandbits(w), w)
        elif k == 1:
            a = rng.uniform(0 if name == 'pow' else -1, 1) * 2.0 ** rng.randint(-40, 40)
            b = rng.uniform(-1, 1) * 2.0 ** rng.randint(-40, 40)
        elif name == 'pow':
            a = rng.uniform(0, 4) if k == 2 else -rng.uniform(0, 4)
            b = rng.uniform(-200, 200) if k == 2 else float(rng.randint(-200, 200))
        else:
            a = rng.uniform(-1e3, 1e3); b = rng.uniform(-1e3, 1e3)
        pairs.append((rnd(a, w), rnd(b, w)))
    return pairs

def wc_path(src, name, w):
    if w == 64: return f'{src}/binary64/{name}/{name}.wc'
    return f'{src}/binary32/{name}/{name}f.wc'

def job(args):
    src, name, w = args
    rng = random.Random(f'{name}{w}')
    d = FORMATS[w]['digits']
    lines = []
    if name in UNARY:
        g, (lo, hi) = UNARY[name]
        xs = special_inputs(w, lo, hi)
        wp = wc_path(src, name, w)
        if os.path.exists(wp): xs += [r[0] for r in hard_cases(wp, w, 1, 1000)]
        xs += random_inputs(w, lo, hi, 4000, rng)
        for x in xs:
            try:
                r, fl = g(x, w)
            except Exception as ex:
                raise ValueError(f'{name} {w} {x!r}: {ex!r}')
            lines.append(f'{to_bits(x, w):0{d}X} {r:0{d}X} {fl:02X}')
    else:
        g = BINARY[name]
        ps = binary_inputs(name, w, 4000, rng) + hard_cases(wc_path(src, name, w), w, 2, 1000)
        for a, b in ps:
            try:
                r, fl = g(a, b, w)
            except Exception as ex:
                raise ValueError(f'{name} {w} {a!r} {b!r}: {ex!r}')
            lines.append(f'{to_bits(a, w):0{d}X} {to_bits(b, w):0{d}X} {r:0{d}X} {fl:02X}')
    path = f'f{w}_{name}.txt.gz'
    with gzip.GzipFile(path, 'wb', mtime=0) as out:
        out.write(('\n'.join(lines) + '\n').encode())
    return f'{path}: {len(lines)} cases'

if __name__ == '__main__':
    src = sys.argv[1]
    names = sys.argv[2:] or list(UNARY) + list(BINARY)
    jobs = [(src, n, w) for n in names for w in (64, 32)
            if not (w == 64 and n in FLOAT32_ONLY)]
    with multiprocessing.Pool() as pool:
        for msg in pool.imap_unordered(job, jobs): print(msg, flush=True)
