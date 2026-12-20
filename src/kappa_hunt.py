"""
Решающий заход по kappa — последнему необъяснённому параметру.

Канонический вид TKlog: pi(alpha^k) = T(K(k)), T линейна БЕЗ константы.
Значит kappa(i) = U(f(i)) с линейным U, и раз kappa(11) = 0, то f(11) = 0.
Переходим в 4-битные координаты и бьём с трёх сторон:
  A) каталог простых форм f (только выходная сторона свободна — так и есть по смыслу)
  B) спектры kappa как 4-битной подстановки против известных S-блоков
  C) полная аффинная эквивалентность (свободны обе стороны) для совпавших спектров

Внимание: класс GF из gost.py рассчитан на 8 бит. Для GF(16) здесь своя арифметика.
"""
from math import gcd
from itertools import product
from gost import GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


class GF16f:
    """GF(2^4) = GF(2)[x]/(poly), poly со старшим битом 0x10."""

    def __init__(self, poly):
        self.poly = poly

    def mul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & 0x10:
                a ^= self.poly
        return r

    def pow(self, a, n):
        r, x = 1, a
        while n:
            if n & 1:
                r = self.mul(r, x)
            x = self.mul(x, x)
            n >>= 1
        return r

    def order(self, a):
        if a == 0:
            return 0
        n, cur = 1, a
        while cur != 1:
            cur = self.mul(cur, a)
            n += 1
            if n > 20:
                return 0
        return n


# самопроверка арифметики малого поля
_g = GF16f(0x13)
assert _g.mul(2, 8) == 3 and _g.pow(2, 15) == 1 and _g.order(2) == 15, "GF(16) считается неверно"

F = GF(0x11D)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
KSTAR = 220
BASIS = [1, 10, 68, 146]


def U0(n):
    r = 0
    for b in range(4):
        if (n >> b) & 1:
            r ^= BASIS[b]
    return r


U0INV = {U0(n): n for n in range(16)}
assert set(U0INV) == set(GF16)
N = [U0INV[v] for v in KAPPA]
NHAT = N + [U0INV[KSTAR]]

p("=" * 78)
p("kappa В 4-БИТНЫХ КООРДИНАТАХ  (базис GF(16): 1, 10, 68, 146)")
p("=" * 78)
p(f"kappa  = {KAPPA}")
p(f"n(i)   = {N}")
p(f"n(11)  = {N[11]} — ноль ровно там, где требует каноническая форма")
p(f"расширение n(15) = {NHAT[15]}  (это kappa* = {KSTAR});  перестановка 0..15: "
  f"{sorted(NHAT) == list(range(16))}")
p("")


def solve_lin4(pairs):
    basis = []
    for m, v in pairs:
        for bm, bv in basis:
            hb = bm.bit_length() - 1
            if (m >> hb) & 1:
                m ^= bm
                v ^= bv
        if m == 0:
            if v != 0:
                return None
        else:
            basis.append((m, v))
            basis.sort(key=lambda t: -t[0])
    return basis


def fits(g, off=0):
    return solve_lin4([(g[i], N[i] ^ off) for i in range(15)]) is not None


# ------------------------------------------------------------------ A
p("=" * 78)
p("A) КАТАЛОГ ПРОСТЫХ ФОРМ f:  kappa(i) = U(f(i)),  U линейно")
p("=" * 78)
cands = {}
for a in range(1, 15):
    if gcd(a, 15) == 1:
        for b in range(15):
            cands[f"({a}i+{b}) mod 15"] = [(a * i + b) % 15 for i in range(15)]
for a in range(1, 16, 2):
    for b in range(16):
        g = [(a * i + b) % 16 for i in range(15)]
        cands[f"({a}i+{b}) mod 16"] = g
        cands[f"reverse(({a}i+{b}) mod 16)"] = [int(f"{x:04b}"[::-1], 2) for x in g]
        cands[f"gray(({a}i+{b}) mod 16)"] = [x ^ (x >> 1) for x in g]
for e in range(1, 15):
    if gcd(e, 15) == 1:
        cands[f"i^{e} mod 15"] = [pow(i, e, 15) for i in range(15)]
for poly in (0x13, 0x19):
    G = GF16f(poly)
    gens = [g for g in range(2, 16) if G.order(g) == 15]
    for e in range(1, 15):
        if gcd(e, 15) == 1:
            cands[f"i^{e} в GF(16)/{hex(poly)}"] = [G.pow(i, e) for i in range(15)]
    for gen in gens[:4]:
        lg = {G.pow(gen, t): t for t in range(15)}
        cands[f"log_{gen} GF(16)/{hex(poly)} (0->15)"] = [lg.get(i, 15) for i in range(15)]
        cands[f"{gen}^i GF(16)/{hex(poly)}"] = [G.pow(gen, i) for i in range(15)]
        cands[f"{gen}^i (+)1 GF(16)/{hex(poly)}"] = [G.pow(gen, i) ^ 1 for i in range(15)]

valid = {k: v for k, v in cands.items() if len(set(v)) == 15}
p(f"кандидатов построено: {len(cands)}, из них инъективных: {len(valid)}")
exact = [k for k, g in valid.items() if fits(g)]
offs = [f"{k} (+сдвиг {c})" for k, g in valid.items()
        for c in GF16 if c and fits(g, U0INV[c])]
p(f"  точных совпадений (канонический вид, без константы): {exact if exact else 'НЕТ'}")
p(f"  совпадений со сдвигом (неканонический вид):          "
  f"{offs[:6] if offs else 'НЕТ'}{' …' if len(offs) > 6 else ''}")
p("")

# ------------------------------------------------------------------ B
p("=" * 78)
p("B) kappa КАК 4-БИТНАЯ ПОДСТАНОВКА: СПЕКТРЫ")
p("=" * 78)


def ddt_spec(s):
    d = {}
    for a in range(1, 16):
        c = {}
        for x in range(16):
            v = s[x ^ a] ^ s[x]
            c[v] = c.get(v, 0) + 1
        for v in c.values():
            d[v] = d.get(v, 0) + 1
    return tuple(sorted(d.items()))


def lat_spec(s):
    d = {}
    for a in range(1, 16):
        for b in range(1, 16):
            t = sum(1 if not ((bin(a & x).count("1") ^ bin(b & s[x]).count("1")) & 1) else -1
                    for x in range(16))
            d[abs(t)] = d.get(abs(t), 0) + 1
    return tuple(sorted(d.items()))


MAGMA = [
    [12, 4, 6, 2, 10, 5, 11, 9, 14, 8, 13, 7, 0, 3, 15, 1],
    [6, 8, 2, 3, 9, 10, 5, 12, 1, 14, 4, 7, 11, 13, 0, 15],
    [11, 3, 5, 8, 2, 15, 10, 13, 14, 1, 7, 4, 12, 9, 6, 0],
    [12, 8, 2, 1, 13, 4, 15, 6, 7, 0, 10, 5, 3, 14, 9, 11],
    [7, 15, 5, 10, 8, 1, 6, 13, 0, 9, 3, 14, 11, 4, 2, 12],
    [5, 13, 15, 6, 9, 2, 12, 10, 11, 7, 8, 1, 4, 3, 14, 0],
    [8, 14, 2, 5, 6, 9, 1, 12, 15, 4, 11, 0, 13, 10, 3, 7],
    [1, 7, 14, 13, 0, 5, 8, 3, 4, 15, 10, 6, 9, 12, 11, 2],
]
lib = {}
for poly in (0x13, 0x19):
    G = GF16f(poly)
    for e in range(1, 15):
        if gcd(e, 15) == 1:
            lib[f"x^{e} в GF(16)/{hex(poly)}"] = [G.pow(x, e) for x in range(16)]
for k, s in enumerate(MAGMA):
    lib[f"Magma Pi'_{k}"] = s

dk, lk = max(k for k, _ in ddt_spec(NHAT)), max(k for k, _ in lat_spec(NHAT))
p(f"kappa-расширенная: DDT_max = {dk}, |LAT|_max = {lk}   (оптимум для 4 бит: 4 и 8)")
p(f"   DDT-спектр: {ddt_spec(NHAT)}")
p(f"   LAT-спектр: {lat_spec(NHAT)}")
p("")
p(f"{'образец':<26} {'DDT':>4} {'|LAT|':>6}  оба спектра как у kappa")
matches = []
for name, s in lib.items():
    same = ddt_spec(s) == ddt_spec(NHAT) and lat_spec(s) == lat_spec(NHAT)
    if same:
        matches.append(name)
    if "x^14" in name or "Magma" in name or same:
        p(f"{name:<26} {max(k for k,_ in ddt_spec(s)):>4} "
          f"{max(k for k,_ in lat_spec(s)):>6}  {'ДА' if same else ''}")
p("")
p(f"образцов проверено: {len(lib)};  совпали оба спектра: {matches if matches else 'ни один'}")
p("")

# ------------------------------------------------------------------ C
p("=" * 78)
p("C) АФФИННАЯ ЭКВИВАЛЕНТНОСТЬ (свободны обе стороны)")
p("=" * 78)


def linear_bijections():
    res = []
    for cols in product(range(1, 16), repeat=4):
        seen = {0}
        ok = True
        for c in cols:
            if c in seen:
                ok = False
                break
            seen |= {s ^ c for s in seen}
        if ok and len(seen) == 16:
            res.append(cols)
    return res


LIN = linear_bijections()
p(f"линейных биекций F2^4: {len(LIN)}  (должно быть 20160)")


def apply_lin(cols, x):
    r = 0
    for b in range(4):
        if (x >> b) & 1:
            r ^= cols[b]
    return r


def affine_equiv(s, t):
    tinv = [0] * 16
    for x in range(16):
        tinv[t[x]] = x
    for cols in LIN:
        lin = [apply_lin(cols, x) for x in range(16)]
        linv = [0] * 16
        for x in range(16):
            linv[lin[x]] = x
        for a in range(16):
            c0 = s[linv[tinv[0] ^ a]]
            e = [s[linv[tinv[1 << k] ^ a]] ^ c0 for k in range(4)]
            good = True
            for y in range(16):
                acc = c0
                yy = y
                k = 0
                while yy:
                    if yy & 1:
                        acc ^= e[k]
                    yy >>= 1
                    k += 1
                if acc != s[linv[tinv[y] ^ a]]:
                    good = False
                    break
            if good:
                return True
    return False


targets = matches if matches else []
if targets:
    for name in targets[:6]:
        p(f"   {name}: эквивалентна kappa? {'ДА' if affine_equiv(NHAT, lib[name]) else 'нет'}")
else:
    p("   спектры ни с чем не совпали — проверять нечего.")
    p("   (совпадение спектров необходимо для аффинной эквивалентности,")
    p("    поэтому его отсутствие уже исключает все образцы библиотеки)")

with open("out_kappa_hunt.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
