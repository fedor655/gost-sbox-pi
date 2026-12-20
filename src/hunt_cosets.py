"""
Охота №2: раз подполе GF(16) переходит в аффинное подпространство — что с его смежными классами?

GF(256)* распадается на 17 смежных классов по мультипликативной подгруппе GF(16)* (|.|=15):
        S_j = alpha^j * GF(16)*,  j = 0..16   <-> { x : log(x) mod 17 == j }
и на 15 смежных классов по подгруппе порядка 17 (контрольная, «дуальная» гипотеза).

Проверяем: образ каждого класса + pi(0) = аффинное подпространство?
"""
from gost import PI, PI_INV, GF

POLY = 0x11D
F = GF(POLY)
ALPHA = 2
assert F.is_primitive(ALPHA)
EXP, LOG = F.table(ALPHA)

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def span_dim(vals):
    basis = []
    for v in vals:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis), basis


def is_affine_space(vals):
    """vals — множество байт; аффинное подпространство размерности d <=> |vals| = 2^d и сдвиг замкнут."""
    s = set(vals)
    t = next(iter(s))
    lin = {v ^ t for v in s}
    d, basis = span_dim(lin)
    return (len(s) == 2 ** d and all((a ^ b) in lin for a in lin for b in lin)), d, t, basis


p(f"поле GF(2^8)/{hex(POLY)}, примитивный элемент alpha = {ALPHA}")
p(f"pi(0) = {PI[0]}")
p("")
p("--- 17 смежных классов по GF(16)*  (S_j = alpha^j * GF(16)*, 15 элементов) ---")
p(f"{'j':>3} | {'образ pi(S_j) + pi(0)':<22} | аффинное? | dim | сдвиг | базис")
ok_all = True
subspaces = {}
for j in range(17):
    Sj = [EXP[k] for k in range(255) if k % 17 == j]
    assert len(Sj) == 15
    img = set(PI[x] for x in Sj) | {PI[0]}
    aff, d, t, basis = is_affine_space(img)
    subspaces[j] = (img, basis, t)
    ok_all &= aff and d == 4
    p(f"{j:>3} | {'размер ' + str(len(img)):<22} | {str(aff):>9} | {d:>3} | {t:>5} | {sorted(basis)}")

p("")
p("ВСЕ 17 классов -> 4-мерные аффинные подпространства: " + ("ДА" if ok_all else "НЕТ"))
p("")

# Контроль: дуальное разбиение по подгруппе порядка 17
p("--- контроль: 15 смежных классов по подгруппе порядка 17 ---")
cnt = 0
for j in range(15):
    Dj = [EXP[k] for k in range(255) if k % 15 == j]
    assert len(Dj) == 17
    img = set(PI[x] for x in Dj)
    d, _ = span_dim({v ^ min(img) for v in img})
    aff = is_affine_space(img)[0]
    cnt += aff
    if j < 4:
        p(f"{j:>3} | dim оболочки сдвига = {d}  аффинное? {aff}")
p(f"аффинных среди 15: {cnt}  (ожидаемо 0 — структура односторонняя)")
p("")

# Как 17 подпространств соотносятся друг с другом?
p("--- линейные части W_j = pi(S_j) + pi(0) + сдвиг ---")
for j in range(17):
    img, basis, t = subspaces[j]
    lin = sorted({v ^ PI[0] for v in img})
    p(f"j={j:>3}: W_j = {lin}")
p("")

# Пересечения: 17 подпространств 4-й размерности в 8-мерном пространстве
p("--- попарные пересечения W_i ∩ W_j (размер) ---")
W = {}
for j in range(17):
    img, basis, t = subspaces[j]
    W[j] = frozenset(v ^ PI[0] for v in img)
inter = {}
for i in range(17):
    for j in range(i + 1, 17):
        n = len(W[i] & W[j])
        inter[n] = inter.get(n, 0) + 1
p(f"распределение размеров пересечений: {inter}")
p(f"объединение всех W_j: {len(set().union(*W.values()))} элементов из 256")

with open("out_hunt_cosets.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
