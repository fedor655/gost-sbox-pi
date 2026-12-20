"""
Что эта структура значит: криптографические свойства pi и пригодность структуры для атаки.

1) DDT / LAT / алгебраическая степень pi против случайных подстановок
2) точная вероятность найденного разбиения (аналитически)
3) ГЛАВНОЕ: переносится ли структура на СДВИГИ подпространств?
   Именно от этого зависит, можно ли построить атаку (subspace trail):
   раундовый ключ прибавляется XOR-ом, т.е. подпространство превращается в свой сдвиг.
"""
import math
import numpy as np
from gost import PI, GF

POLY = 0x11D
F = GF(POLY)
EXP, LOG = F.table(2)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def ddt_max(s):
    s = np.asarray(s, dtype=np.int16)
    x = np.arange(256, dtype=np.int16)
    best = 0
    for a in range(1, 256):
        d = s[x ^ a] ^ s
        best = max(best, int(np.bincount(d, minlength=256).max()))
    return best


def walsh_max(s):
    """максимум |LAT| по ненулевым маскам"""
    s = np.asarray(s, dtype=np.int64)
    best = 0
    x = np.arange(256)
    for b in range(1, 256):
        f = np.array([bin(int(v) & b).count("1") & 1 for v in s], dtype=np.int64)
        t = 1 - 2 * f
        # быстрое преобразование Уолша-Адамара
        h = t.copy()
        step = 1
        while step < 256:
            for i in range(0, 256, step * 2):
                a1 = h[i:i + step].copy()
                a2 = h[i + step:i + 2 * step].copy()
                h[i:i + step] = a1 + a2
                h[i + step:i + 2 * step] = a1 - a2
            step *= 2
        best = max(best, int(np.abs(h).max()))
    return best


def algebraic_degree(s):
    """максимальная алгебраическая степень координатных функций (через преобразование Мёбиуса)"""
    deg = 0
    for b in range(1, 256):
        f = [(bin(s[x] & b).count("1") & 1) for x in range(256)]
        a = f[:]
        step = 1
        while step < 256:
            for i in range(0, 256, step * 2):
                for k in range(step):
                    a[i + k + step] ^= a[i + k]
            step *= 2
        d = max((bin(m).count("1") for m in range(256) if a[m]), default=0)
        deg = max(deg, d)
    return deg


p("=" * 78)
p("1. КРИПТОГРАФИЧЕСКИЕ СВОЙСТВА pi")
p("=" * 78)
d = ddt_max(PI)
w = walsh_max(PI)
g = algebraic_degree(PI)
fixed = [x for x in range(256) if PI[x] == x]
p(f"макс. разностная характеристика (DDT) : {d}/256 = 2^{math.log2(d / 256):.2f}")
p(f"макс. линейная характеристика (|LAT|) : {w}/256")
p(f"алгебраическая степень                : {g} (максимум для биекции 8 бит = 7)")
p(f"неподвижные точки                     : {fixed}")
p("")

rng = np.random.default_rng(20261220)
N = 300
dd, ww = [], []
for _ in range(N):
    s = rng.permutation(256).tolist()
    dd.append(ddt_max(s))
    ww.append(walsh_max(s))
p(f"для {N} случайных подстановок:")
p(f"   DDT_max : мин {min(dd)}, медиана {int(np.median(dd))}, макс {max(dd)}   "
  f"(у pi: {d}; доля случайных с DDT <= {d}: {100 * sum(v <= d for v in dd) / N:.1f} %)")
p(f"   |LAT|max: мин {min(ww)}, медиана {int(np.median(ww))}, макс {max(ww)}   "
  f"(у pi: {w}; доля случайных с |LAT| <= {w}: {100 * sum(v <= w for v in ww) / N:.1f} %)")
p("")
p("вывод: pi заметно ЛУЧШЕ случайной подстановки по обоим параметрам ->")
p("       её выбирали целенаправленно, а не бросали кости.")
p("")

p("=" * 78)
p("2. ТОЧНАЯ ВЕРОЯТНОСТЬ НАЙДЕННОГО РАЗБИЕНИЯ")
p("=" * 78)


def gauss_binom(n, k, q=2):
    r = 1
    for i in range(k):
        r = r * (q ** (n - i) - 1) // (q ** (i + 1) - 1)
    return r


n_lin4 = gauss_binom(8, 4)
n_aff4 = n_lin4 * 2 ** 4
good15 = n_aff4 * 16          # 15-элементных подмножеств, лежащих в 4-мерной плоскости
all15 = math.comb(256, 15)
p1 = good15 / all15
p(f"4-мерных линейных подпространств в F2^8 : {n_lin4}")
p(f"4-мерных плоскостей (с учётом сдвигов)  : {n_aff4}")
p(f"P(15 случайных точек лежат в плоскости) : {p1:.3e} = 2^{math.log2(p1):.1f}")
p(f"P(все 17 классов сразу), грубая оценка  : 2^{17 * math.log2(p1):.0f}")
p("")
p("для сравнения: атомов в наблюдаемой Вселенной ~2^266.")
p("")

p("=" * 78)
p("3. МОЖНО ЛИ ИЗ ЭТОГО СДЕЛАТЬ АТАКУ?")
p("=" * 78)
p("Структура живёт на 17 подпространствах U_j = alpha^j * GF(16) (спрэд).")
p("Раундовый ключ прибавляется XOR-ом -> подпространство переходит в свой СДВИГ.")
p("Проверяем: сохраняется ли структура на сдвигах U_j (+) c ?")
p("")


def span_dim(vals):
    basis = []
    for v in vals:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis)


U = []
for j in range(17):
    Uj = sorted({F.mul(F.pow(2, j), u) for u in GF16})
    assert len(Uj) == 16 and span_dim(Uj) == 4
    U.append(Uj)

tot = 0
flat_shifted = 0
rows = []
for j in range(17):
    cnt = 0
    reps = set()
    for c in range(256):
        coset = frozenset(u ^ c for u in U[j])
        if coset in reps:
            continue
        reps.add(coset)
        img = [PI[x] for x in coset]
        tot += 1
        if span_dim([v ^ img[0] for v in img]) == 4:
            cnt += 1
            flat_shifted += 1
    rows.append((j, len(reps), cnt))
p(f"{'j':>3} | всего сдвигов U_j | из них с 4-мерным образом")
for j, nr, cnt in rows:
    p(f"{j:>3} | {nr:>17} | {cnt:>25}")
p("")
p(f"итого: {flat_shifted} из {tot} сдвигов дают 4-мерный образ")
p("")
p("Смысл: структура держится ТОЛЬКО на самих подпространствах (c = 0) и ломается")
p("на сдвигах. Любой раундовый ключ != 0 её уничтожает -> subspace trail не строится,")
p("атаки из этого не следует. Это свойство ОПИСАНИЯ S-блока, а не слабость шифра.")

with open("out_properties.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
