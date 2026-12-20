"""
Охота №1: не отображает ли pi мультипликативную структуру GF(2^8) в аддитивную?

Главная гипотеза (из структуры TKlog): подполе GF(16) = {x : x^16 = x} внутри GF(256)
переходит под действием pi в 4-мерное ЛИНЕЙНОЕ подпространство F2^8.
Для случайной подстановки это событие имеет вероятность ~1e-17.

Поле зависит от выбора неприводимого многочлена степени 8 (их 30) -> перебираем все.
"""
from gost import PI, PI_INV, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def irreducible_polys8():
    """Все неприводимые многочлены степени 8 над GF(2), в виде чисел 0x1xx."""
    res = []
    for poly in range(0x101, 0x200, 2):  # свободный член обязан быть 1
        # пробное деление на все многочлены степени 1..4
        ok = True
        for d in range(2, 0x20):
            # остаток от деления poly на d
            r, dl = poly, d.bit_length()
            while r.bit_length() >= dl:
                r ^= d << (r.bit_length() - dl)
            if r == 0:
                ok = False
                break
        if ok:
            res.append(poly)
    return res


def is_subspace(vals):
    """Является ли множество байт линейным подпространством (0 внутри, замкнуто по XOR)?"""
    s = set(vals)
    if 0 not in s:
        return False
    for a in s:
        for b in s:
            if a ^ b not in s:
                return False
    return True


def is_affine(vals):
    """Аффинное подпространство = сдвиг линейного."""
    s = list(vals)
    t = s[0]
    return is_subspace([v ^ t for v in s])


def dim_of_span(vals):
    basis = []
    for v in vals:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis)


polys = irreducible_polys8()
p(f"неприводимых многочленов степени 8: {len(polys)}")
p("")

hits = []
for poly in polys:
    F = GF(poly)
    sub16 = [x for x in range(256) if F.pow(x, 16) == x]
    assert len(sub16) == 16, (hex(poly), len(sub16))
    img = [PI[x] for x in sub16]
    pre = [PI_INV[x] for x in sub16]
    primitive = F.is_primitive(2)
    flags = []
    if is_subspace(img):
        flags.append("pi(GF16) = ЛИНЕЙНОЕ подпр.")
    elif is_affine(img):
        flags.append("pi(GF16) = АФФИННОЕ подпр.")
    if is_subspace(pre):
        flags.append("pi^-1(GF16) = ЛИНЕЙНОЕ подпр.")
    elif is_affine(pre):
        flags.append("pi^-1(GF16) = АФФИННОЕ подпр.")
    if flags:
        hits.append((poly, sub16, img, pre, flags))
    p(
        f"poly={hex(poly):>6}  x=2 примитивен: {str(primitive):5}  "
        f"dim span pi(GF16)={dim_of_span(img)}  dim span pi^-1(GF16)={dim_of_span(pre)}  "
        + ("  <<< " + "; ".join(flags) if flags else "")
    )

p("")
p("=" * 70)
if not hits:
    p("ПРЯМОГО попадания нет: ни для одного многочлена подполе не переходит в подпространство.")
else:
    for poly, sub16, img, pre, flags in hits:
        p(f"ПОПАДАНИЕ: poly = {hex(poly)}")
        p(f"  GF(16) как байты : {sorted(sub16)}")
        p(f"  pi(GF(16))       : {sorted(img)}")
        p(f"  pi^-1(GF(16))    : {sorted(pre)}")
        for f in flags:
            p("  " + f)

with open("out_hunt_subfield.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
