"""
Откуда взялись 12 раундовых констант «Стрибога»?

Их происхождение не объяснено нигде. Бьём по ним тем же способом, что и по S-блоку:
ищем, не являются ли они образами чего-то простого под собственными преобразованиями
алгоритма, и не вырождаются ли при движении В ОБРАТНУЮ сторону.
"""
import collections
from functools import reduce
from gost import GF, PI, PI_INV
from streebog import A, C, TAU, S, P, Lt, LPS, E, g, xor, ell

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


F = GF(0x11D)

# ---- обратные преобразования -------------------------------------------------
# L — это матрица 8x8 над GF(2^8)/0x11d (установлено в linear_streebog.py)
def unit(c):
    b = bytearray(8)
    b[c] = 1
    return bytes(b)


M = [[ell(unit(c))[r] for c in range(8)] for r in range(8)]


def mat_inv(mat):
    n = len(mat)
    a = [row[:] + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if a[r][col])
        a[col], a[piv] = a[piv], a[col]
        iv = F.pow(a[col][col], 254)
        a[col] = [F.mul(v, iv) for v in a[col]]
        for r in range(n):
            if r != col and a[r][col]:
                f = a[r][col]
                a[r] = [a[r][k] ^ F.mul(f, a[col][k]) for k in range(2 * n)]
    return [row[n:] for row in a]


MINV = mat_inv(M)


def ell_inv(word):
    return bytes(reduce(lambda x, y: x ^ y,
                        (F.mul(MINV[r][c], word[c]) for c in range(8)))
                 for r in range(8))


def L_inv(x):
    return b"".join(ell_inv(x[i * 8:(i + 1) * 8]) for i in range(8))


def S_inv(x):
    return bytes(PI_INV[b] for b in x)


def P_inv(x):
    out = bytearray(64)
    for i in range(64):
        out[TAU[i]] = x[i]
    return bytes(out)


def LPS_inv(x):
    return S_inv(P_inv(L_inv(x)))


# самопроверка
import os
t = os.urandom(64)
assert LPS_inv(LPS(t)) == t, "обратное LPS посчитано неверно"
p("обратное LPS проверено на случайных данных: OK")
p("")

p("=" * 78)
p("1. СТАТИСТИКА КОНСТАНТ")
p("=" * 78)
p(f"{'#':>3} {'вес Хэмминга':>13} {'различных байт':>15} {'нулевых байт':>13} {'макс повтор':>12}")
for i, c in enumerate(C):
    w = bin(int.from_bytes(c, "big")).count("1")
    cnt = collections.Counter(c)
    p(f"{i+1:>3} {w:>13} {len(cnt):>15} {c.count(0):>13} {max(cnt.values()):>12}")
allb = b"".join(C)
cnt = collections.Counter(allb)
p("")
p(f"всего байт: {len(allb)}, различных значений: {len(cnt)} из 256")
p(f"ожидание для случайных: ~{256*(1-(255/256)**len(allb)):.0f} различных")
p(f"средний вес: {sum(bin(int.from_bytes(c,'big')).count('1') for c in C)/12:.1f} из 512")
p("")

p("=" * 78)
p("2. СВЯЗИ МЕЖДУ КОНСТАНТАМИ")
p("=" * 78)
rel = []
for i in range(11):
    a, b = C[i], C[i + 1]
    if LPS(a) == b:
        rel.append(f"C{i+2} = LPS(C{i+1})")
    if LPS_inv(a) == b:
        rel.append(f"C{i+2} = LPS^-1(C{i+1})")
    if S(a) == b:
        rel.append(f"C{i+2} = S(C{i+1})")
    if Lt(a) == b:
        rel.append(f"C{i+2} = L(C{i+1})")
    if P(a) == b:
        rel.append(f"C{i+2} = P(C{i+1})")
p(f"прямые связи соседних констант: {rel if rel else 'НЕТ'}")

# итерации LPS от C1
cur = C[0]
hits = []
for k in range(1, 200):
    cur = LPS(cur)
    for j, c in enumerate(C):
        if cur == c:
            hits.append(f"LPS^{k}(C1) = C{j+1}")
p(f"C_j = LPS^k(C1) при k<200: {hits if hits else 'НЕТ'}")

# через саму функцию сжатия
hits = []
for i in range(12):
    for j in range(12):
        if i != j and g(bytes(64), C[i], C[j]) == C[(i + 1) % 12]:
            hits.append(f"g(0, C{i+1}, C{j+1}) = C{(i+1)%12+1}")
p(f"связи через функцию сжатия g: {hits if hits else 'НЕТ'}")
p("")

p("=" * 78)
p("3. ДВИЖЕНИЕ НАЗАД: не вырождаются ли прообразы?")
p("=" * 78)
p("идея: если константы — образы чего-то простого, обратное LPS это покажет")
p(f"{'шагов назад':>12} " + " ".join(f"{'C'+str(i+1):>5}" for i in range(12)))
back = list(C)
for step in range(0, 5):
    ws = [bin(int.from_bytes(x, "big")).count("1") for x in back]
    zb = [x.count(0) for x in back]
    p(f"{step:>12} " + " ".join(f"{w:>5}" for w in ws) + "   (вес Хэмминга)")
    p(f"{'':>12} " + " ".join(f"{z:>5}" for z in zb) + "   (нулевых байт)")
    back = [LPS_inv(x) for x in back]
p("")
p("вперёд:")
fwd = list(C)
for step in range(1, 4):
    fwd = [LPS(x) for x in fwd]
    ws = [bin(int.from_bytes(x, "big")).count("1") for x in fwd]
    p(f"{step:>12} " + " ".join(f"{w:>5}" for w in ws) + "   (вес Хэмминга)")
p("")
p("Ориентир: у случайной 512-битной строки вес ~256 +- 11.")
p("Резкое отклонение в какую-то сторону означало бы простой прообраз.")

with open("out_constants.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
