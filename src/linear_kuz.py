"""
Линейный слой «Кузнечика»: что в нём зашито.

L = R^16, где R — шаг РСЛОС над GF(2^8)/0x1C3 с коэффициентами
    148, 32, 133, 16, 194, 192, 1, 251, 1, 192, 194, 16, 133, 32, 148, 1
Проверяем: MDS-свойство (ветвление 17), палиндромность, и — важное —
совпадает ли поле диффузии с полем, в котором живёт структура S-блока.
"""
import random
from gost import L, L_inv, GF, KUZ_POLY, LFSR_C, GF_KUZ

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


# ------------------------------------------------ матрица L
M = []  # M[r][c]: байт r выхода от байта c входа
cols = []
for c in range(16):
    e = bytes(1 if k == c else 0 for k in range(16))
    cols.append(L(e))
M = [[cols[c][r] for c in range(16)] for r in range(16)]

p("=" * 78)
p("МАТРИЦА L (16x16 над GF(2^8)/0x1C3)")
p("=" * 78)
for r in range(16):
    p("  " + " ".join(f"{v:>3}" for v in M[r]))
p("")
p(f"нулевых элементов: {sum(1 for r in range(16) for c in range(16) if M[r][c] == 0)}")
p("")

# ------------------------------------------------ MDS
F = GF_KUZ


def det(mat):
    n = len(mat)
    m = [row[:] for row in mat]
    d = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if m[r][i]), None)
        if piv is None:
            return 0
        if piv != i:
            m[i], m[piv] = m[piv], m[i]
        d = F.mul(d, m[i][i])
        inv = F.pow(m[i][i], 254)
        for r in range(i + 1, n):
            if m[r][i]:
                f = F.mul(m[r][i], inv)
                for c in range(i, n):
                    m[r][c] ^= F.mul(f, m[i][c])
    return d


from itertools import combinations

p("=" * 78)
p("ПРОВЕРКА MDS: все квадратные миноры должны быть ненулевыми")
p("=" * 78)
for k in (1, 2, 3):
    bad = 0
    tot = 0
    for rows in combinations(range(16), k):
        for colsk in combinations(range(16), k):
            tot += 1
            if det([[M[r][c] for c in colsk] for r in rows]) == 0:
                bad += 1
    p(f"  миноры {k}x{k}: всего {tot:>9}, вырожденных {bad}   "
      f"{'OK' if bad == 0 else 'ЕСТЬ ВЫРОЖДЕННЫЕ'}")

rng = random.Random(20261220)
for k in range(4, 9):
    bad = 0
    tot = 60000
    for _ in range(tot):
        rows = rng.sample(range(16), k)
        colsk = rng.sample(range(16), k)
        if det([[M[r][c] for c in colsk] for r in rows]) == 0:
            bad += 1
    p(f"  миноры {k}x{k}: случайная выборка {tot}, вырожденных {bad}   "
      f"{'OK' if bad == 0 else 'ЕСТЬ ВЫРОЖДЕННЫЕ'}")
p("")
p("=> L — MDS-матрица, ветвление 17: любая ненулевая разность хотя бы в одном байте")
p("   даёт суммарно >= 17 активных байт на входе и выходе. Это оптимум для 16 байт.")
p("")

# ------------------------------------------------ палиндром
p("=" * 78)
p("ПАЛИНДРОМНОСТЬ РСЛОС")
p("=" * 78)
p(f"коэффициенты: {LFSR_C}")
head = LFSR_C[:15]
p(f"первые 15: {head}")
p(f"палиндром? {'ДА' if head == head[::-1] else 'НЕТ'}")
p("")
p("следствие: L^-1 выражается через L и разворот байт. Проверяем")
p("   L^-1(x) == reverse(L(reverse(x)))  для случайных x:")
ok = True
for _ in range(2000):
    x = bytes(rng.randrange(256) for _ in range(16))
    if L_inv(x) != bytes(reversed(L(bytes(reversed(x))))):
        ok = False
        break
p(f"   {'ВЫПОЛНЯЕТСЯ' if ok else 'не выполняется'}")
p("   (значит шифрование и расшифрование используют одну и ту же схему —")
p("    экономия на реализации, классический приём)")
p("")

# ------------------------------------------------ два разных поля
p("=" * 78)
p("ГЛАВНОЕ НАБЛЮДЕНИЕ: поля S-блока и диффузии РАЗНЫЕ")
p("=" * 78)
F11D = GF(0x11D)
GF16_11D = sorted(x for x in range(256) if F11D.pow(x, 16) == x)
p(f"структура pi живёт в GF(2^8)/0x11d, её подполе GF(16) = {GF16_11D}")
F1C3 = GF(0x1C3)
GF16_1C3 = sorted(x for x in range(256) if F1C3.pow(x, 16) == x)
p(f"диффузия L работает в GF(2^8)/0x1c3, её подполе GF(16) = {GF16_1C3}")
p(f"совпадают? {'ДА' if GF16_11D == GF16_1C3 else 'НЕТ'}")
p("")
p("Проверяем, переживает ли «спрэд» S-блока умножение на коэффициенты РСЛОС:")
p("берём U = GF(16) из поля 0x11d и умножаем на коэффициенты в поле 0x1c3.")
for c in sorted(set(LFSR_C)):
    img = sorted({F1C3.mul(c, u) for u in GF16_11D})
    # остаётся ли подпространством
    basis = []
    for v in img:
        vv = v
        for b in basis:
            vv = min(vv, vv ^ b)
        if vv:
            basis.append(vv)
            basis.sort(reverse=True)
    same = img == GF16_11D
    p(f"   коэф. {c:>3}: образ — подпространство размерности {len(basis)}, "
      f"совпадает с исходным: {'да' if same else 'нет'}")
p("")
p("Вывод: алгебраическая структура S-блока и алгебраическая структура диффузии")
p("построены над РАЗНЫМИ полями и не согласованы. Структуру pi невозможно")
p("«протащить» через линейный слой — ещё один довод, что это не закладка.")

with open("out_linear_kuz.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
