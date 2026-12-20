"""
Финальный заход по kappa.

1) Широкий перебор: композиции простых отображений + арифметика по модулю 17.
2) Позитивная проверка: не выглядит ли kappa просто СЛУЧАЙНОЙ 4-битной подстановкой.
3) Сравнение kappa с другими kappa, дающими тот же оптимум (8, 56).
"""
from math import gcd
import random
import numpy as np
from gost import PI, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


class GF16f:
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
        n, c = 1, a
        while c != 1 and n <= 20:
            c = self.mul(c, a)
            n += 1
        return n if c == 1 else 0


F = GF(0x11D)
GF16B = sorted(x for x in range(256) if F.pow(x, 16) == x)
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
KSTAR, BASIS = 220, [1, 10, 68, 146]


def U0(n):
    r = 0
    for b in range(4):
        if (n >> b) & 1:
            r ^= BASIS[b]
    return r


U0INV = {U0(n): n for n in range(16)}
N = [U0INV[v] for v in KAPPA]
NHAT = N + [U0INV[KSTAR]]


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
    if len(set(g)) != 15 or any(v > 15 or v < 0 for v in g):
        return False
    return solve_lin4([(g[i], N[i] ^ off) for i in range(15)]) is not None


# ------------------------------------------------------------- 1) широкий перебор
p("=" * 78)
p("1) ШИРОКИЙ ПЕРЕБОР ФОРМ:  kappa(i) = U(f(i)),  U линейно")
p("=" * 78)

inner = {}
for a in range(1, 15):
    if gcd(a, 15) == 1:
        for b in range(15):
            inner[f"({a}i+{b})m15"] = [(a * i + b) % 15 for i in range(15)]
for a in range(1, 16, 2):
    for b in range(16):
        inner[f"({a}i+{b})m16"] = [(a * i + b) % 16 for i in range(15)]

outer = {"id": list(range(16)),
         "rev": [int(f"{x:04b}"[::-1], 2) for x in range(16)],
         "gray": [x ^ (x >> 1) for x in range(16)]}
for e in range(1, 15):
    if gcd(e, 15) == 1:
        outer[f"^{e}m15"] = [pow(x, e, 15) if x < 15 else 15 for x in range(16)]
for poly in (0x13, 0x19):
    G = GF16f(poly)
    for e in range(1, 15):
        if gcd(e, 15) == 1:
            outer[f"x^{e}GF/{poly:x}"] = [G.pow(x, e) for x in range(16)]
    for gen in [g for g in range(2, 16) if G.order(g) == 15][:4]:
        lg = {G.pow(gen, t): t for t in range(15)}
        outer[f"log{gen}/{poly:x}"] = [lg.get(x, 15) for x in range(16)]
        outer[f"{gen}^x/{poly:x}"] = [G.pow(gen, x % 15) for x in range(16)]

# арифметика по модулю 17
mod17 = {}
for a in range(1, 17):
    for b in range(17):
        v = [((a * i + b) % 17) - 1 for i in range(15)]
        mod17[f"({a}i+{b})m17-1"] = v
        v2 = [(pow(a, i, 17) * 1 + b) % 17 - 1 for i in range(15)]
        mod17[f"({a}^i+{b})m17-1"] = v2
        try:
            v3 = [(pow((a * i + b) % 17, 15, 17)) - 1 if (a * i + b) % 17 else 16
                  for i in range(15)]
            mod17[f"1/({a}i+{b})m17-1"] = v3
        except Exception:
            pass

total = 0
hits = []
for ni, iv in inner.items():
    for no, ov in outer.items():
        g = [ov[x] for x in iv]
        total += 1
        if fits(g):
            hits.append(f"{no}({ni})")
        else:
            for c in GF16B:
                if c and fits(g, U0INV[c]):
                    hits.append(f"{no}({ni}) +сдвиг{c}")
                    break
for nm, g in mod17.items():
    total += 1
    if fits(g):
        hits.append(nm)
    else:
        for c in GF16B:
            if c and fits(g, U0INV[c]):
                hits.append(nm + f" +сдвиг{c}")
                break

p(f"композиций внешнее(внутреннее): {len(inner)} x {len(outer)} = {len(inner)*len(outer)}")
p(f"форм по модулю 17: {len(mod17)}")
p(f"ВСЕГО проверено форм: {total}")
p(f"совпадений: {hits if hits else 'НИ ОДНОГО'}")
p("")

# ------------------------------------------------------------- 2) kappa против случайных
p("=" * 78)
p("2) ПОХОЖА ЛИ kappa НА ПРОСТО СЛУЧАЙНУЮ 4-БИТНУЮ ПОДСТАНОВКУ?")
p("=" * 78)


def d4(s):
    m = 0
    for a in range(1, 16):
        c = {}
        for x in range(16):
            v = s[x ^ a] ^ s[x]
            c[v] = c.get(v, 0) + 1
        m = max(m, max(c.values()))
    return m


def l4(s):
    m = 0
    for a in range(1, 16):
        for b in range(1, 16):
            t = sum(1 if not ((bin(a & x).count("1") ^ bin(b & s[x]).count("1")) & 1) else -1
                    for x in range(16))
            m = max(m, abs(t))
    return m


rng = random.Random(1234)
cnt = {}
M = 3000
for _ in range(M):
    s = list(range(16))
    rng.shuffle(s)
    cnt[(d4(s), l4(s))] = cnt.get((d4(s), l4(s)), 0) + 1
mine = (d4(NHAT), l4(NHAT))
p(f"kappa: DDT_max {mine[0]}, |LAT|_max {mine[1]}")
p(f"{M} случайных 4-битных подстановок, самые частые пары (DDT, |LAT|):")
for k in sorted(cnt, key=lambda t: -cnt[t])[:6]:
    p(f"   {k} : {100*cnt[k]/M:5.1f} %" + ("   <- как у kappa" if k == mine else ""))
p(f"доля случайных ровно с таким профилем: {100*cnt.get(mine,0)/M:.1f} %")
p(f"доля случайных НЕ ХУЖЕ kappa: "
  f"{100*sum(v for k,v in cnt.items() if k[0]<=mine[0] and k[1]<=mine[1])/M:.1f} %")
p("")

# ------------------------------------------------------------- 3) kappa среди оптимумов
p("=" * 78)
p("3) ЧЕМ kappa ВЫДЕЛЯЕТСЯ СРЕДИ ДРУГИХ, ДАЮЩИХ ТОТ ЖЕ ОПТИМУМ (8, 56)?")
p("=" * 78)
POPPAR = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
AR = np.arange(256)
EXP2, _ = F.table(2)
T_PI = (18, 38, 36, 48)


def build(kappa):
    nu = {}
    for j in range(1, 17):
        y, t = j - 1, 0
        for b in range(4):
            if (y >> b) & 1:
                t ^= T_PI[b]
        nu[j] = t
    s = [0] * 256
    s[0] = KSTAR ^ nu[16]
    for i in range(15):
        for j in range(17):
            x = EXP2[(17 * i + j) % 255]
            s[x] = (KSTAR ^ nu[i if i >= 1 else 15]) if j == 0 else (kappa[i] ^ nu[j])
    return s


def ddt8(s):
    s = np.asarray(s, dtype=np.int64)
    return max(int(np.bincount(s[AR ^ a] ^ s, minlength=256).max()) for a in range(1, 256))


def lat8(s):
    s = np.asarray(s, dtype=np.int64)
    h = (1 - 2 * POPPAR[np.bitwise_and.outer(AR, s)].astype(np.int32))
    st = 1
    while st < 256:
        h = h.reshape(256, -1, 2, st)
        a1 = h[:, :, 0, :].copy()
        a2 = h[:, :, 1, :].copy()
        h[:, :, 0, :] = a1 + a2
        h[:, :, 1, :] = a1 - a2
        h = h.reshape(256, 256)
        st *= 2
    return int(np.abs(h[1:, 1:]).max())


assert build(KAPPA) == PI
D0, L0 = 8, 56


def sc(k):
    s = build(k)
    d = ddt8(s)
    return ((d, 999) if d > D0 else (d, lat8(s))), s


rs = random.Random(99)
opt = []
for _ in range(25):
    cur = [u for u in GF16B if u != KSTAR]
    rs.shuffle(cur)
    s0, _ = sc(cur)
    moved = True
    while moved:
        moved = False
        for a in range(15):
            for b in range(a + 1, 15):
                c = cur[:]
                c[a], c[b] = c[b], c[a]
                s2, _ = sc(c)
                if s2 < s0:
                    cur, s0, moved = c, s2, True
                    break
            if moved:
                break
    if s0 == (D0, L0):
        opt.append(cur)

p(f"найдено kappa с оптимумом (8, 56): {len(opt)}, различных: {len({tuple(k) for k in opt})}")
p(f"совпала ли хоть одна с kappa из стандарта: {'ДА' if KAPPA in opt else 'НЕТ'}")
p("")
p("собственное качество этих kappa как 4-битных подстановок:")
prof = collections_counter = {}
for k in opt:
    nn = [U0INV[v] for v in k] + [U0INV[KSTAR]]
    key = (d4(nn), l4(nn))
    prof[key] = prof.get(key, 0) + 1
for k in sorted(prof):
    p(f"   DDT {k[0]}, |LAT| {k[1]} : {prof[k]}" + ("   <- как у kappa из стандарта" if k == mine else ""))
p("")
p(f"профиль kappa из стандарта: DDT {mine[0]}, |LAT| {mine[1]} — "
  f"{'в общей массе' if mine in prof else 'ОТЛИЧАЕТСЯ от всех найденных'}")

with open("out_kappa_final.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
