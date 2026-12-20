"""
Охота №3: точная форма разбиения.

Прошлый тест добавлял pi(0) к каждому образу — и это портило картину.
Правильный тест: содержится ли образ 15-элементного класса в 4-мерном АФФИННОМ подпространстве
(т.е. это 15 точек из 16 возможных)?
"""
from gost import PI, PI_INV, GF

POLY = 0x11D
F = GF(POLY)
ALPHA = 2
EXP, LOG = F.table(ALPHA)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def span(vals):
    basis = []
    for v in vals:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    out = {0}
    for b in basis:
        out |= {o ^ b for o in out}
    return basis, out


p("=" * 78)
p("ЧАСТЬ 1. Образ каждого мультипликативного класса — 15 точек 4-мерной плоскости?")
p("=" * 78)
p(f"{'j':>3} | dim | недостающая | плоскость = сдвиг + линейная часть")
missing = {}
planes = {}
all4 = True
for j in range(17):
    Sj = [EXP[k] for k in range(255) if k % 17 == j]
    img = [PI[x] for x in Sj]
    t = img[0]
    basis, lin = span(v ^ t for v in img)
    plane = {v ^ t for v in lin}
    miss = sorted(plane - set(img))
    all4 &= len(basis) == 4
    missing[j] = miss[0] if len(miss) == 1 else None
    planes[j] = (sorted(lin), t)
    p(f"{j:>3} | {len(basis):>3} | {str(miss):>11} | {sorted(lin)[:5]}... лин.часть={sorted(basis)}")

p("")
p(f"ВСЕ 17 образов лежат в 4-мерных плоскостях: {'ДА' if all4 else 'НЕТ'}")
p("")
p("линейные части этих плоскостей (различных вариантов):")
variants = {}
for j in range(17):
    key = tuple(planes[j][0])
    variants.setdefault(key, []).append(j)
for key, js in variants.items():
    p(f"  j = {js}")
    p(f"     линейное подпространство = {list(key)}")
p("")

GF16_set = set(GF16)
V = {0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54}
p(f"GF(16) как байты       = {GF16}")
p(f"V = span(2,4,16,32)    = {sorted(V)}")
p(f"GF(16) ∩ V             = {sorted(GF16_set & V)}   -> GF(256) = GF(16) (+) V: "
  f"{'ДА' if GF16_set & V == {0} else 'НЕТ'}")
p("")

p("=" * 78)
p("ЧАСТЬ 2. Пропущенные точки")
p("=" * 78)
miss_all = sorted(v for v in missing.values() if v is not None)
p(f"16 пропущенных точек (j=1..16) + pi(0): {miss_all}")
basis, lin = span(v ^ miss_all[0] for v in miss_all)
p(f"образуют ли они плоскость? dim = {len(basis)}, линейная часть = {sorted(basis)}")
p(f"это ровно V? {'ДА' if set(lin) == V else 'НЕТ'}")
p(f"а образ подполя pi(GF(16)) = {sorted(PI[x] for x in GF16)}")
p(f"совпадает с множеством пропущенных точек? "
  f"{'ДА' if set(PI[x] for x in GF16) == set(miss_all) else 'НЕТ'}")
p("")

p("=" * 78)
p("ЧАСТЬ 3. Координаты: каждый байт = u (+) v, u из GF(16), v из V")
p("=" * 78)
# таблица разложения
decomp = {}
for u in GF16:
    for v in V:
        decomp[u ^ v] = (u, v)
assert len(decomp) == 256

p("v-часть образа pi(alpha^(17i+j)) — зависит ли только от j?")
p(f"{'j':>3} | v-части при i=0..14")
const_v = True
vmap = {}
for j in range(17):
    vs = []
    for i in range(15):
        x = EXP[(17 * i + j) % 255]
        vs.append(decomp[PI[x]][1])
    const_v &= len(set(vs)) == 1
    vmap[j] = sorted(set(vs))
    p(f"{j:>3} | {sorted(set(vs))}")
p("")
p(f"v-часть постоянна внутри класса: {'ДА' if const_v else 'НЕТ'}")
p("")

p("u-части: таблица u(i, j), строки i = 0..14, столбцы j = 0..16")
p("     " + "".join(f"{j:>5}" for j in range(17)))
U = {}
for i in range(15):
    row = []
    for j in range(17):
        x = EXP[(17 * i + j) % 255]
        u = decomp[PI[x]][0]
        U[(i, j)] = u
        row.append(u)
    p(f"i={i:>2} " + "".join(f"{u:>5}" for u in row))

with open("out_hunt_partition.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
