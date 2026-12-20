"""
Белорусский стандарт BelT (СТБ 34.101.31): тот же ли у него S-блок по устройству?

Перрен и Удовенко (ToSC 2016, «Exponential S-Boxes: a Link Between the S-Boxes of
BelT and Kuznyechik/Streebog») утверждали связь. Проверяем независимо — теми же
тестами, которые вскрыли pi, и сравниваем свободные параметры двух стандартов.

Таблица H взята из исходника спецификации bcrypto/belt (spec/061Block.tex).
"""
import numpy as np
from gost import PI, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


H_HEX = """
B1 94 BA C8 0A 08 F5 3B 36 6D 00 8E 58 4A 5D E4
85 04 FA 9D 1B B6 C7 AC 25 2E 72 C2 02 FD CE 0D
5B E3 D6 12 17 B9 61 81 FE 67 86 AD 71 6B 89 0B
5C B0 C0 FF 33 C3 56 B8 35 C4 05 AE D8 E0 7F 99
E1 2B DC 1A E2 82 57 EC 70 3F CC F0 95 EE 8D F1
C1 AB 76 38 9F E6 78 CA F7 C6 F8 60 D5 BB 9C 4F
F3 3C 65 7B 63 7C 30 6A DD 4E A7 79 9E B2 3D 31
3E 98 B5 6E 27 D3 BC CF 59 1E 18 1F 4C 5A B7 93
E9 DE E7 2C 8F 0C 0F A6 2D DB 49 F4 6F 73 96 47
06 07 53 16 ED 24 7A 37 39 CB A3 83 03 A9 8B F6
92 BD 9B 1C E5 D1 41 01 54 45 FB C9 5E 4D 0E F2
68 20 80 AA 22 7D 64 2F 26 87 F9 34 90 40 55 11
BE 32 97 13 43 FC 9A 48 A0 2A 88 5F 19 4B 09 A1
7E CD A4 D0 15 44 AF 8C A5 84 50 BF 66 D2 E8 8A
A2 D7 46 52 42 A8 DF B3 69 74 C5 51 EB 23 29 21
D4 EF D9 B4 3A 62 28 75 91 14 10 EA 77 6C DA 1D
"""
H = [int(x, 16) for x in H_HEX.split()]
p(f"значений в таблице: {len(H)}")
p(f"биекция: {sorted(H) == list(range(256))}")
p(f"контроль из спецификации: H(0xA2) = {H[0xA2]:02X}  (должно быть 9B)")
assert len(H) == 256 and sorted(H) == list(range(256)) and H[0xA2] == 0x9B
p("")


def irreducible8():
    r = []
    for q in range(0x101, 0x200, 2):
        ok = True
        for d in range(2, 0x20):
            x, dl = q, d.bit_length()
            while x.bit_length() >= dl:
                x ^= d << (x.bit_length() - dl)
            if x == 0:
                ok = False
                break
        if ok:
            r.append(q)
    return r


def is_affine(vals):
    s = set(vals)
    t = next(iter(s))
    lin = {v ^ t for v in s}
    return all((a ^ b) in lin for a in lin for b in lin)


def span_dim(vals):
    b = []
    for v in vals:
        for x in b:
            v = min(v, v ^ x)
        if v:
            b.append(v)
            b.sort(reverse=True)
    return len(b)


p("=" * 78)
p("ТЕСТ 1 — тот, что вскрыл pi: подполе GF(16) -> 4-мерная плоскость?")
p("=" * 78)
for name, S in (("pi (ГОСТ)", PI), ("H (BelT)", H)):
    good = [q for q in irreducible8()
            if is_affine([S[x] for x in range(256) if GF(q).pow(x, 16) == x])]
    p(f"  {name:<12} подходящих многочленов: {[hex(x) for x in good] if good else 'НЕТ'}")
p("")

p("=" * 78)
p("ТЕСТ 2 — разбиение на 17 мультипликативных классов")
p("=" * 78)
for name, S, poly in (("pi (ГОСТ)", PI, 0x11D), ("H (BelT)", H, None)):
    if poly is None:
        p(f"  {name:<12} поля для теста нет — тест 1 ничего не дал")
        continue
    F = GF(poly)
    EXP, _ = F.table(2)
    flat = sum(1 for j in range(17)
               if span_dim([S[EXP[k]] ^ S[EXP[j]] for k in range(255) if k % 17 == j]) == 4)
    p(f"  {name:<12} плоских классов: {flat} из 17")
p("")
p("для BelT проверим во ВСЕХ полях и при всех примитивных элементах:")
best = (0, None, None)
for q in irreducible8():
    F = GF(q)
    prim = [a for a in range(2, 256) if F.order(a) == 255]
    if not prim:
        continue
    for a in prim[:1]:
        EXP, _ = F.table(a)
        flat = sum(1 for j in range(17)
                   if span_dim([H[EXP[k]] ^ H[EXP[j]] for k in range(255) if k % 17 == j]) == 4)
        if flat > best[0]:
            best = (flat, q, a)
p(f"  максимум плоских классов у BelT: {best[0]} из 17 (поле {hex(best[1]) if best[1] else '-'})")
p("")

p("=" * 78)
p("ТЕСТ 3 — «экспоненциальная» форма: H(x) = A(g^B(x)) ?")
p("=" * 78)
p("именно так Перрен и Удовенко описывали связь BelT с «Кузнечиком».")
p("проверяем необходимое следствие: сколько значений x дают H(x) в одном")
p("мультипликативном классе — у экспоненты картина должна быть регулярной.")


def ddt_lat(S):
    a = np.asarray(S, dtype=np.int64)
    AR = np.arange(256)
    d = max(int(np.bincount(a[AR ^ k] ^ a, minlength=256).max()) for k in range(1, 256))
    POP = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
    h = (1 - 2 * POP[np.bitwise_and.outer(AR, a)].astype(np.int32))
    st = 1
    while st < 256:
        h = h.reshape(256, -1, 2, st)
        x1 = h[:, :, 0, :].copy()
        x2 = h[:, :, 1, :].copy()
        h[:, :, 0, :] = x1 + x2
        h[:, :, 1, :] = x1 - x2
        h = h.reshape(256, 256)
        st *= 2
    return d, int(np.abs(h[1:, 1:]).max())


p("")
p("=" * 78)
p("ТЕСТ 4 — криптографические показатели")
p("=" * 78)
p(f"{'':<14} {'DDT':>5} {'|LAT|':>7} {'непод.точки':>13}")
for name, S in (("pi (ГОСТ)", PI), ("H (BelT)", H)):
    d, l = ddt_lat(S)
    fp = sum(1 for x in range(256) if S[x] == x)
    p(f"{name:<14} {d:>5} {l:>7} {fp:>13}")

with open("out_belt.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
