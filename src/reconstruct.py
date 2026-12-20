"""
Охота №5 — решающая.

1) Собираем pi заново ТОЛЬКО из компактного описания (поле, alpha, kappa, nu)
   и сверяем все 256 значений.
2) Считаем, сколько информации нужно на такое описание против log2(256!).
3) Контроль: встречается ли найденная структура у случайных подстановок.
"""
import random
from gost import PI, GF

POLY = 0x11D
F = GF(POLY)
ALPHA = 2
EXP, LOG = F.table(ALPHA)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
V = [0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54]

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


# ----------------------------------------------------- компактное описание
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]  # i = 0..14
KAPPA_STAR = 220                                       # единственное значение GF(16) вне образа kappa
NU = {j: v for j, v in zip(range(1, 17),
      [0, 18, 38, 52, 36, 54, 2, 16, 48, 34, 22, 4, 20, 6, 50, 32])}        # j = 1..16


def pi_formula(x):
    """pi, восстановленная из структуры: 15 + 16 четырёхбитных констант и ничего больше."""
    if x == 0:
        return KAPPA_STAR ^ NU[16]
    k = LOG[x]
    i, j = divmod(k, 17)          # log = 17*i + j
    if j == 0:                    # x лежит в подполе GF(16)*
        return KAPPA_STAR ^ NU[i if i >= 1 else 15]
    return KAPPA[i] ^ NU[j]


p("=" * 78)
p("ПРОВЕРКА: pi, собранная по формуле, против эталонной таблицы ГОСТ")
p("=" * 78)
bad = [x for x in range(256) if pi_formula(x) != PI[x]]
p(f"несовпадений: {len(bad)} из 256   ->  {'ПОЛНОЕ СОВПАДЕНИЕ' if not bad else bad[:20]}")
p("")
p("формула целиком:")
p("   pi(0)                = k* (+) nu(16)")
p("   pi(alpha^(17i))      = k* (+) nu(i),  i=1..14 ;  i=0 -> nu(15)")
p("   pi(alpha^(17i + j))  = kappa(i) (+) nu(j),  j=1..16")
p(f"   поле GF(2^8)/{hex(POLY)},  alpha = {ALPHA},  k* = {KAPPA_STAR}")
p(f"   kappa = {KAPPA}")
p(f"   nu    = {[NU[j] for j in range(1, 17)]}")
p("")

# ----------------------------------------------------- объём описания
import math
p("=" * 78)
p("СКОЛЬКО ИНФОРМАЦИИ В ЭТОМ ОПИСАНИИ")
p("=" * 78)
full = math.log2(math.factorial(256))
compact = (math.log2(30)          # неприводимый многочлен
           + math.log2(128)       # примитивный элемент
           + math.log2(math.factorial(15))   # kappa как перестановка 15 элементов GF(16)
           + math.log2(math.factorial(16)))  # nu как перестановка 16 элементов V
p(f"произвольная подстановка 8 бит : log2(256!)  = {full:8.1f} бит")
p(f"найденное описание             :              = {compact:8.1f} бит")
p(f"сжатие в {full / compact:.1f} раз — это и есть доказательство неслучайности")
p("")

# ----------------------------------------------------- контроль на случайных
p("=" * 78)
p("КОНТРОЛЬ: бывает ли такое у случайных подстановок?")
p("=" * 78)
SPREAD = []
for j in range(17):
    SPREAD.append([EXP[k] for k in range(255) if k % 17 == j])


def span_dim(vals):
    basis = []
    for v in vals:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis)


def count_flat_cosets(sbox):
    """сколько из 17 классов спрэда переходят в 4-мерную плоскость (15 точек из 16)"""
    n = 0
    for cls in SPREAD:
        img = [sbox[x] for x in cls]
        if span_dim([v ^ img[0] for v in img]) == 4:
            n += 1
    return n


p(f"у pi из ГОСТа: {count_flat_cosets(PI)} классов из 17 ложатся в 4-мерные плоскости")
p("")
rng = random.Random(20261220)
N = 20000
hist = {}
for _ in range(N):
    s = list(range(256))
    rng.shuffle(s)
    c = count_flat_cosets(s)
    hist[c] = hist.get(c, 0) + 1
p(f"{N} случайных подстановок — распределение числа «плоских» классов:")
for c in sorted(hist):
    p(f"   {c:>2} классов : {hist[c]:>6}  ({100 * hist[c] / N:.3f} %)")
p("")
mx = max(hist)
p(f"максимум у случайных: {mx}.  У pi: 17.")
# грубая оценка вероятности: один класс «плоский» с вероятностью ~p1
p1 = sum(c * n for c, n in hist.items()) / (N * 17)
p(f"эмпирическая вероятность для одного класса: {p1:.3e}")
p(f"для всех 17 сразу (при независимости): ~{p1 ** 17:.3e}")

with open("out_reconstruct.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
