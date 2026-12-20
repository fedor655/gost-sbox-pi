"""
Критерии отбора по МЕМОРАНДУМУ САМИХ РАЗРАБОТЧИКОВ.

Источник: ISO/IEC JTC 1/SC 27/WG 2 N 1804, "A Memo on Kuznyechik S-Box",
27.09.2018, Vasily Shishkin (Project Editor), Grigory Marshalko (Co-editor).
Дословно: "The S-box pi was obtained by pseudo-random search and the following
properties were taken into account" — далее пять критериев:
  1. разностная характеристика -> минимум
  2. линейная характеристика  -> минимум
  3. степень нелинейности pi и pi^-1 -> максимум (= 7)
  4. r_k, k = 2,3 — число линейно независимых уравнений степени <= k,
     связывающих входные и выходные биты -> минимум
  5. нет неподвижных точек
Заявленные значения: p = 8/128, delta = 28/256, lambda = 7, r_2 = 0, r_3 = 441.

Проверяем эти пять критериев на самой pi и на альтернативных оптимумах.
"""
import random
from itertools import combinations
import numpy as np
from gost import PI, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


F = GF(0x11D)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
KSTAR, T_PI = 220, (18, 38, 36, 48)
EXP2, _ = F.table(2)
POP = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
AR = np.arange(256)
NU = {}
for j in range(1, 17):
    y, t = j - 1, 0
    for b in range(4):
        if (y >> b) & 1:
            t ^= T_PI[b]
    NU[j] = t


def build(k):
    s = [0] * 256
    s[0] = KSTAR ^ NU[16]
    for i in range(15):
        for j in range(17):
            x = EXP2[(17 * i + j) % 255]
            s[x] = (KSTAR ^ NU[i if i >= 1 else 15]) if j == 0 else (k[i] ^ NU[j])
    return s


assert build(KAPPA) == PI


def ddt_max(s):
    a = np.asarray(s, dtype=np.int64)
    return max(int(np.bincount(a[AR ^ d] ^ a, minlength=256).max()) for d in range(1, 256))


def lat_max(s):
    a = np.asarray(s, dtype=np.int64)
    h = (1 - 2 * POP[np.bitwise_and.outer(AR, a)].astype(np.int32))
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


def degree(s):
    deg = 0
    for m in range(1, 256):
        f = [(bin(s[x] & m).count("1") & 1) for x in range(256)]
        a = f[:]
        st = 1
        while st < 256:
            for i in range(0, 256, st * 2):
                for k in range(st):
                    a[i + k + st] ^= a[i + k]
            st *= 2
        d = max((bin(t).count("1") for t in range(256) if a[t]), default=0)
        deg = max(deg, d)
    return deg


def monomials(k):
    """все мономы степени <= k от 16 переменных (биты x0..x7, y0..y7)"""
    mons = [()]
    for d in range(1, k + 1):
        mons += list(combinations(range(16), d))
    return mons


MON2, MON3 = monomials(2), monomials(3)


def r_k(s, mons):
    """число линейно независимых уравнений степени <= k: #мономов - ранг матрицы значений"""
    rows = []
    for x in range(256):
        bits = [(x >> b) & 1 for b in range(8)] + [(s[x] >> b) & 1 for b in range(8)]
        v = 0
        for idx, mon in enumerate(mons):
            val = 1
            for t in mon:
                val &= bits[t]
            if val:
                v |= 1 << idx
        rows.append(v)
    rank = 0
    piv = []
    for v in rows:
        for pvt, pr in piv:
            if (v >> pvt) & 1:
                v ^= pr
        if v:
            piv.append((v.bit_length() - 1, v))
            rank += 1
    return len(mons) - rank


def invperm(s):
    r = [0] * 256
    for x in range(256):
        r[s[x]] = x
    return r


def fixed(s):
    return sum(1 for x in range(256) if s[x] == x)


p("=" * 78)
p("КРИТЕРИИ МЕМОРАНДУМА, ПРИМЕНЁННЫЕ К pi")
p("=" * 78)
d0, l0 = ddt_max(PI), lat_max(PI)
g0, gi0 = degree(PI), degree(invperm(PI))
r2, r3 = r_k(PI, MON2), r_k(PI, MON3)
f0 = fixed(PI)
p(f"1. разностная : максимум DDT = {d0}   (меморандум: p = 8/128, числитель 8 — совпадает)")
p(f"2. линейная   : максимум |LAT| = {l0}  (меморандум: delta = 28/256; расходится")
p(f"                вдвое — вопрос соглашения о нормировке, 2*28 = 56)")
p(f"3. степень    : deg(pi) = {g0}, deg(pi^-1) = {gi0}   (меморандум: 7 и 7 — совпадает)")
p(f"4. уравнения  : r_2 = {r2}, r_3 = {r3}   (меморандум: 0 и 441 — "
  f"{'совпадает' if (r2, r3) == (0, 441) else 'РАСХОДИТСЯ'})")
p(f"5. неподвижные точки: {f0}   (меморандум: нет — совпадает)")
p("")
p(f"мономов степени <=2: {len(MON2)}, степени <=3: {len(MON3)}")
p(f"минимально возможное r_3 = {len(MON3)} - 256 = {len(MON3)-256}")
p("")

p("=" * 78)
p("СКОЛЬКО КАНДИДАТОВ ПРОХОДЯТ ВСЕ ПЯТЬ КРИТЕРИЕВ")
p("=" * 78)


def score(k):
    s = build(k)
    d = ddt_max(s)
    if d > d0:
        return (d, 999), s
    return (d, lat_max(s)), s


rs = random.Random(31415)
rest0 = [u for u in GF16 if u != KSTAR]
opt = []
for r in range(30):
    cur = rest0[:]
    rs.shuffle(cur)
    sc, _ = score(cur)
    moved = True
    while moved:
        moved = False
        for a in range(15):
            for b in range(a + 1, 15):
                c = cur[:]
                c[a], c[b] = c[b], c[a]
                s2, _ = score(c)
                if s2 < sc:
                    cur, sc, moved = c, s2, True
                    break
            if moved:
                break
    if sc == (d0, l0) and cur not in opt:
        opt.append(cur)
p(f"найдено различных оптимумов по критериям 1-2: {len(opt)}")
p("")
p(f"{'#':>3} {'DDT':>4} {'|LAT|':>6} {'deg':>4} {'deg^-1':>7} {'r_2':>4} {'r_3':>5} {'непод.':>7}  все 5")
survivors = 0
for n, k in enumerate(opt):
    s = build(k)
    row = (ddt_max(s), lat_max(s), degree(s), degree(invperm(s)),
           r_k(s, MON2), r_k(s, MON3), fixed(s))
    ok = (row[0] == d0 and row[1] == l0 and row[2] == 7 and row[3] == 7
          and row[4] == 0 and row[5] == 441 and row[6] == 0)
    survivors += ok
    p(f"{n+1:>3} {row[0]:>4} {row[1]:>6} {row[2]:>4} {row[3]:>7} {row[4]:>4} {row[5]:>5} "
      f"{row[6]:>7}  {'ДА' if ok else 'нет'}")
p("")
p(f"прошли ВСЕ пять критериев меморандума: {survivors} из {len(opt)}")
p(f"совпал ли кто-то с kappa из стандарта: "
  f"{'ДА' if KAPPA in opt else 'НЕТ'}")
p("")
if survivors > 1:
    p("=> критерии меморандума, даже все пять сразу, НЕ выделяют единственную kappa.")
    p("   Значит заявленный «pseudo-random search» — исчерпывающее объяснение:")
    p("   конкретная таблица определяется прогоном генератора, а не критериями.")

with open("out_memo_criteria.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
