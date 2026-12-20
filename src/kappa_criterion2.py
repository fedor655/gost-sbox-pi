"""
Действительно ли оптимумы (8, 56) равноценны?

Если критерий уточнить естественным образом — не только МАКСИМУМ разностной и
линейной характеристик, но и ЧИСЛО их достижений, — множество кандидатов может
сузиться до одного. Это проверяемо, и это прямой тест гипотезы «перебор».

Заодно оцениваем реальный размер множества оптимумов (а не 15! целиком).
"""
import random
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


def ddt_stats(s):
    """(максимум, сколько раз достигнут)"""
    a = np.asarray(s, dtype=np.int64)
    mx, cnt = 0, 0
    for d in range(1, 256):
        bc = np.bincount(a[AR ^ d] ^ a, minlength=256)
        m = int(bc.max())
        if m > mx:
            mx, cnt = m, int((bc == m).sum())
        elif m == mx:
            cnt += int((bc == m).sum())
    return mx, cnt


def lat_stats(s):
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
    v = np.abs(h[1:, 1:])
    mx = int(v.max())
    return mx, int((v == mx).sum())


D0, DC0 = ddt_stats(PI)
L0, LC0 = lat_stats(PI)
p("=" * 78)
p("ТОЧНЫЙ ПРОФИЛЬ pi")
p("=" * 78)
p(f"разностная : максимум {D0}, достигается {DC0} раз")
p(f"линейная   : максимум {L0}, достигается {LC0} раз")
p("")

# ---------------- размер множества оптимумов ----------------
p("=" * 78)
p("РЕАЛЬНЫЙ РАЗМЕР МНОЖЕСТВА ОПТИМУМОВ")
p("=" * 78)
rng = random.Random(2024)
N = 40000
pass_d = 0
hits = 0
rest0 = [u for u in GF16 if u != KSTAR]
for n in range(N):
    k = rest0[:]
    rng.shuffle(k)
    s = build(k)
    d, _ = ddt_stats(s)
    if d > D0:
        continue
    pass_d += 1
    l, _ = lat_stats(s)
    if l <= L0:
        hits += 1
import math
p(f"случайных kappa проверено: {N}")
p(f"   прошли по разностной (<= {D0}): {pass_d}  ({100*pass_d/N:.2f} %)")
p(f"   прошли и по линейной (<= {L0}): {hits}")
tot = math.factorial(15)
if hits:
    frac = hits / N
    p(f"доля оптимумов: ~{frac:.2e}  ->  оценка размера множества: "
      f"~{frac*tot:.3g} = 2^{math.log2(frac*tot):.1f}")
else:
    p(f"ни одного за {N} попыток -> доля < {1/N:.1e}, размер < "
      f"2^{math.log2(tot/N):.1f} из 2^{math.log2(tot):.1f}")
p("")

# ---------------- вторичный критерий ----------------
p("=" * 78)
p("ВЫДЕЛЯЕТ ЛИ pi УТОЧНЁННЫЙ КРИТЕРИЙ?")
p("=" * 78)
p("ищем оптимумы подъёмом и сравниваем ЧИСЛО достижений максимумов")


def score(k):
    s = build(k)
    d, dc = ddt_stats(s)
    if d > D0:
        return (d, 10 ** 9, 0, 0), s
    l, lc = lat_stats(s)
    return (d, l, dc, lc), s


rs = random.Random(555)
found = []
for r in range(60):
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
                if s2[:2] < sc[:2]:
                    cur, sc, moved = c, s2, True
                    break
            if moved:
                break
    if sc[:2] == (D0, L0):
        found.append((tuple(cur), sc))

p(f"найдено оптимумов (max = {D0} и {L0}): {len(found)}, различных kappa: "
  f"{len({f[0] for f in found})}")
p(f"совпал ли хоть один с kappa из стандарта: {'ДА' if tuple(KAPPA) in {f[0] for f in found} else 'НЕТ'}")
p("")
p(f"{'#':>3} {'DDT=8 раз':>10} {'|LAT|=56 раз':>13}")
p(f"{'pi':>3} {DC0:>10} {LC0:>13}   <- стандарт")
better_d = better_l = 0
for n, (k, sc) in enumerate(sorted(found, key=lambda t: (t[1][2], t[1][3]))[:12]):
    p(f"{n+1:>3} {sc[2]:>10} {sc[3]:>13}")
for k, sc in found:
    better_d += sc[2] < DC0
    better_l += sc[3] < LC0
p("")
p(f"оптимумов с МЕНЬШИМ числом достижений разностного максимума: {better_d} из {len(found)}")
p(f"оптимумов с МЕНЬШИМ числом достижений линейного максимума:   {better_l} из {len(found)}")
mind = min((sc[2] for _, sc in found), default=None)
minl = min((sc[3] for _, sc in found), default=None)
p(f"минимум среди найденных: DDT-максимум {mind} раз, LAT-максимум {minl} раз")
p("")
if better_d == 0 and better_l == 0:
    p("=> уточнённый критерий pi НЕ УЛУЧШАЕТ: она на минимуме и по числу достижений.")
else:
    p("=> уточнённый критерий pi не выделяет: есть варианты строго лучше неё,")
    p("   значит отбор шёл не по нему, и оптимумы действительно равноценны")
    p("   только по исходной паре максимумов.")

with open("out_kappa_criterion2.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
