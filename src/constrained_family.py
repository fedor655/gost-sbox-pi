"""
Пересчёт с учётом того, что nu задана линейно.

Прошлый эксперимент перебирал nu как произвольную перестановку (44 бита свободы).
На самом деле nu(j) = T(j-1), T линейна — это всего 16 бит. Настоящее семейство
гораздо уже, и сравнивать pi надо с ним.

Дальше: единственный оставшийся свободный параметр — kappa. Поднимаемся по нему
локальным поиском и смотрим, достижимо ли что-то лучше pi.
"""
import numpy as np
from gost import PI, GF

POLY = 0x11D
F = GF(POLY)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
V_PI = [0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54]
DEC_PI = {u ^ v: (u, v) for u in GF16 for v in V_PI}
PRIM = [a for a in range(2, 256) if F.order(a) == 255]
POPPAR = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
AR = np.arange(256)

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def ddt_max(s):
    s = np.asarray(s, dtype=np.int64)
    best = 0
    for a in range(1, 256):
        v = int(np.bincount(s[AR ^ a] ^ s, minlength=256).max())
        if v > best:
            best = v
    return best


def lat_max(s):
    s = np.asarray(s, dtype=np.int64)
    h = (1 - 2 * POPPAR[np.bitwise_and.outer(AR, s)].astype(np.int32))
    step = 1
    while step < 256:
        h = h.reshape(256, -1, 2, step)
        a1 = h[:, :, 0, :].copy()
        a2 = h[:, :, 1, :].copy()
        h[:, :, 0, :] = a1 + a2
        h[:, :, 1, :] = a1 - a2
        h = h.reshape(256, 256)
        step *= 2
    return int(np.abs(h[1:, 1:]).max())


def build(alpha, Tbits, kappa, kstar):
    """Tbits = (T(1),T(2),T(4),T(8));  nu(j) = T(j-1);  kappa — список из 15."""
    EXP, _ = F.table(alpha)
    nu = {}
    for j in range(1, 17):
        y, t = j - 1, 0
        for b in range(4):
            if (y >> b) & 1:
                t ^= Tbits[b]
        nu[j] = t
    s = [0] * 256
    s[0] = kstar ^ nu[16]
    for i in range(15):
        for j in range(17):
            x = EXP[(17 * i + j) % 255]
            s[x] = (kstar ^ nu[i if i >= 1 else 15]) if j == 0 else (kappa[i] ^ nu[j])
    return s


# ---- параметры самой pi ----
KAPPA_PI = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
T_PI = (18, 38, 36, 48)
assert build(2, T_PI, KAPPA_PI, 220) == PI, "параметры pi не воспроизводят таблицу"
D0, L0 = ddt_max(PI), lat_max(PI)
p(f"pi воспроизведена из: alpha=2, T={T_PI}, kappa*=220, kappa (15 значений)")
p(f"показатели pi: DDT {D0}, |LAT| {L0}")
p("")

p("=" * 78)
p("ОБЪЁМ ОПИСАНИЯ — ПЕРЕСЧЁТ")
p("=" * 78)
import math
p(f"  поле              : log2(30)   = {math.log2(30):5.1f} бит")
p(f"  alpha             : log2(128)  = {math.log2(128):5.1f} бит  (на деле выделен однозначно: alpha=2)")
p(f"  T (4 константы)   :              {4*8:5.1f} бит  (было: log2(16!) = {math.log2(math.factorial(16)):.1f})")
p(f"  kappa             : log2(15!)  = {math.log2(math.factorial(15)):5.1f} бит")
tot = math.log2(30) + math.log2(128) + 32 + math.log2(math.factorial(15))
p(f"  итого             :              {tot:5.1f} бит   (было 96)")
p("")

# ---- случайное семейство С ОГРАНИЧЕНИЕМ ----
def span_of(basis):
    out = [0]
    for b in basis:
        out += [v ^ b for v in out]
    return out


def random_T(rng):
    """случайная линейная инъекция F2^4 -> F2^8, образ — дополнение к GF(16)"""
    g16 = set(GF16)
    while True:
        bits, cur = [], {0}
        for _ in range(4):
            cand = [x for x in range(1, 256)
                    if x not in cur and all((x ^ c) not in g16 for c in cur)]
            if not cand:
                break
            bits.append(int(cand[rng.integers(len(cand))]))
            cur = set(span_of(bits))
        else:
            return tuple(bits)


rng = np.random.default_rng(31337)
N = 1200
p("=" * 78)
p(f"{N} СЛУЧАЙНЫХ ЧЛЕНОВ СЕМЕЙСТВА (nu линейна — как у pi)")
p("=" * 78)
import collections
D, L = collections.Counter(), collections.Counter()
d_ok = l_ok = both = 0
for _ in range(N):
    alpha = int(PRIM[rng.integers(len(PRIM))])
    Tb = random_T(rng)
    kstar = GF16[rng.integers(16)]
    rest = np.array([u for u in GF16 if u != kstar])
    rng.shuffle(rest)
    s = build(alpha, Tb, [int(v) for v in rest], kstar)
    assert sorted(s) == list(range(256))
    d, l = ddt_max(s), lat_max(s)
    D[d] += 1
    L[l] += 1
    d_ok += d <= D0
    l_ok += l <= L0
    both += (d <= D0 and l <= L0)

p("DDT_max:")
for k in sorted(D):
    p(f"   {k:>3} : {D[k]:>5}  {100*D[k]/N:5.1f} %" + ("   <- уровень pi" if k == D0 else ""))
p("|LAT|max:")
for k in sorted(L):
    p(f"   {k:>3} : {L[k]:>5}  {100*L[k]/N:5.1f} %" + ("   <- уровень pi" if k == L0 else ""))
p("")
p(f"DDT  <= {D0}: {d_ok}/{N} = {100*d_ok/N:.2f} %")
p(f"|LAT|<= {L0}: {l_ok}/{N} = {100*l_ok/N:.2f} %")
p(f"оба сразу  : {both}/{N}")
p("")

# ---- локальный поиск по kappa ----
p("=" * 78)
p("ЛОКАЛЬНЫЙ ПОИСК ПО kappa (alpha=2, T и kappa* как у pi)")
p("=" * 78)
p("вопрос: достижимо ли внутри семейства что-то ЛУЧШЕ pi?")
p("")


def score(kappa):
    s = build(2, T_PI, kappa, 220)
    d = ddt_max(s)
    if d > D0:
        return (d, 999)
    return (d, lat_max(s))


best_overall = None
RESTARTS = 5
for r in range(RESTARTS):
    cur = np.array([u for u in GF16 if u != 220])
    rng.shuffle(cur)
    cur = [int(v) for v in cur]
    sc = score(cur)
    improved = True
    steps = 0
    while improved:
        improved = False
        for a in range(15):
            for b in range(a + 1, 15):
                cand = cur[:]
                cand[a], cand[b] = cand[b], cand[a]
                s2 = score(cand)
                if s2 < sc:
                    cur, sc, improved = cand, s2, True
                    steps += 1
                    break
            if improved:
                break
    p(f"  запуск {r+1}: итог DDT {sc[0]}, |LAT| {sc[1] if sc[1]!=999 else '>'+str(L0)}  "
      f"(шагов {steps})" + ("   <- равен pi" if sc == (D0, L0) else ""))
    if best_overall is None or sc < best_overall[0]:
        best_overall = (sc, cur)

p("")
p(f"лучшее найденное: DDT {best_overall[0][0]}, |LAT| {best_overall[0][1]}")
p(f"у pi:             DDT {D0}, |LAT| {L0}")
if best_overall[0] < (D0, L0):
    p("=> внутри семейства ЕСТЬ варианты лучше pi — значит критерий был не только DDT/LAT")
    p(f"   пример kappa: {best_overall[1]}")
elif best_overall[0] == (D0, L0):
    p("=> pi лежит на достижимом оптимуме семейства по этим двум критериям")
else:
    p("=> поиск до уровня pi не добрался: pi лучше случайных стартов")

with open("out_constrained_family.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
