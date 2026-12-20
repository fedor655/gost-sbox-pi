"""
Одна команда, проверяющая всю цепочку выводов этого разбора.

    python verify_all.py

Каждая строка — проверяемое утверждение и его результат.
"""
import numpy as np
from itertools import combinations
from gost import PI, GF, encrypt, decrypt, key_schedule
import streebog as sb

OK = "OK "
BAD = "СБОЙ"
fails = []


def check(name, cond, detail=""):
    print(f"[{OK if cond else BAD}] {name}" + (f"   {detail}" if detail else ""))
    if not cond:
        fails.append(name)


F = GF(0x11D)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
V = [0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54]
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
KSTAR, T_PI = 220, (18, 38, 36, 48)
EXP2, LOG2 = F.table(2)

print("=" * 72)
print("1. ПОДЛИННОСТЬ ТАБЛИЦЫ")
print("=" * 72)
k = bytes.fromhex("8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef")
pt = bytes.fromhex("1122334455667700ffeeddccbbaa9988")
ct = bytes.fromhex("7f679d90bebc24305a468d42b9d4edcd")
check("«Кузнечик»: шифрование совпадает с приложением А ГОСТ Р 34.12-2015",
      encrypt(k, pt) == ct)
check("«Кузнечик»: расшифрование", decrypt(k, ct) == pt)
check("«Кузнечик»: раундовый ключ K10 из стандарта",
      key_schedule(k)[9].hex() == "72e9dd7416bcf45b755dbaa88e4a4043")
M1 = bytes.fromhex("32313039383736353433323130393837363534333231303938373635343332"
                   "3130393837363534333231303938373635343332313039383736353433323130")
check("«Стрибог»-512: контрольный вектор RFC 6986",
      sb.hash_streebog(M1, 512).hex() ==
      "486f64c1917879417fef082b3381a4e211c324f074654c38823a7b76f830ad00"
      "fa1fbae42b1285c0352f227524bc9ab16254288dd6863dccd5b9f54a1ad0541b")
check("π в хеше и в шифре — одна и та же таблица", sb.PI == PI)

print()
print("=" * 72)
print("2. СТРУКТУРА")
print("=" * 72)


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


good = [q for q in irreducible8()
        if is_affine([PI[x] for x in range(256) if GF(q).pow(x, 16) == x])]
check("подполе GF(16) -> 4-мерная плоскость ровно для одного многочлена из 30",
      good == [0x11D], f"найдено: {[hex(x) for x in good]}")


def span_dim(vals):
    b = []
    for v in vals:
        for x in b:
            v = min(v, v ^ x)
        if v:
            b.append(v)
            b.sort(reverse=True)
    return len(b)


flat = sum(1 for j in range(17)
           if span_dim([PI[EXP2[kk]] ^ PI[EXP2[j]]
                        for kk in range(255) if kk % 17 == j]) == 4)
check("все 17 мультипликативных классов -> 4-мерные плоскости", flat == 17,
      f"{flat} из 17")


def build(kap):
    nu = {}
    for j in range(1, 17):
        y, t = j - 1, 0
        for b in range(4):
            if (y >> b) & 1:
                t ^= T_PI[b]
        nu[j] = t
    s = [0] * 256
    s[0] = KSTAR ^ nu[16]
    for i in range(15):
        for j in range(17):
            x = EXP2[(17 * i + j) % 255]
            s[x] = (KSTAR ^ nu[i if i >= 1 else 15]) if j == 0 else (kap[i] ^ nu[j])
    return s


check("π собирается из (поле, α=2, T из 4 байт, κ из 15 значений)", build(KAPPA) == PI)

DEC = {u ^ v: (u, v) for u in GF16 for v in V}


def nu_linear(alpha):
    E, _ = F.table(alpha)
    nu = {}
    for i in range(15):
        for j in range(1, 17):
            v = DEC[PI[E[(17 * i + j) % 255]]][1]
            if j in nu and nu[j] != v:
                return False
            nu[j] = v
    base = [nu[2], nu[3], nu[5], nu[9]]
    for j in range(1, 17):
        y, t = j - 1, 0
        for b in range(4):
            if (y >> b) & 1:
                t ^= base[b]
        if t != nu[j]:
            return False
    return True


prim = [a for a in range(2, 256) if F.order(a) == 255]
lin = [a for a in prim if nu_linear(a)]
labels = {LOG2[a] % 17 for a in lin}
check("ν линейна по (j−1) ровно для одной нумерации классов из 17",
      labels == {1} and 2 in lin,
      f"подходят {len(lin)} образующих, все с показателем ≡ {labels} (mod 17)")

print()
print("=" * 72)
print("3. ПЯТЬ КРИТЕРИЕВ МЕМОРАНДУМА ISO/IEC JTC1/SC27/WG2 N 1804")
print("=" * 72)
AR = np.arange(256)
POP = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
ddt = max(int(np.bincount(np.array(PI)[AR ^ d] ^ np.array(PI), minlength=256).max())
          for d in range(1, 256))
h = (1 - 2 * POP[np.bitwise_and.outer(AR, np.array(PI))].astype(np.int32))
st = 1
while st < 256:
    h = h.reshape(256, -1, 2, st)
    a1, a2 = h[:, :, 0, :].copy(), h[:, :, 1, :].copy()
    h[:, :, 0, :], h[:, :, 1, :] = a1 + a2, a1 - a2
    h = h.reshape(256, 256)
    st *= 2
lat = int(np.abs(h[1:, 1:]).max())


def degree(s):
    d = 0
    for m in range(1, 256):
        a = [(bin(s[x] & m).count("1") & 1) for x in range(256)]
        s2 = 1
        while s2 < 256:
            for i in range(0, 256, s2 * 2):
                for q in range(s2):
                    a[i + q + s2] ^= a[i + q]
            s2 *= 2
        d = max(d, max((bin(t).count("1") for t in range(256) if a[t]), default=0))
    return d


inv = [0] * 256
for x in range(256):
    inv[PI[x]] = x


def r_k(kk):
    mons = [()] + [c for d in range(1, kk + 1) for c in combinations(range(16), d)]
    piv, rank = [], 0
    for x in range(256):
        bits = [(x >> b) & 1 for b in range(8)] + [(PI[x] >> b) & 1 for b in range(8)]
        v = 0
        for idx, mon in enumerate(mons):
            t = 1
            for q in mon:
                t &= bits[q]
            if t:
                v |= 1 << idx
        for pv, pr in piv:
            if (v >> pv) & 1:
                v ^= pr
        if v:
            piv.append((v.bit_length() - 1, v))
            rank += 1
    return len(mons) - rank


check("1. разностная характеристика, числитель 8 (меморандум: 8/128)", ddt == 8, f"= {ddt}")
check("2. линейная характеристика 56 = 2x28 (меморандум: 28/256)", lat == 56, f"= {lat}")
check("3. степень π и π⁻¹ равна 7", degree(PI) == 7 and degree(inv) == 7)
check("4. r_2 = 0 и r_3 = 441", (r_k(2), r_k(3)) == (0, 441), f"= {(r_k(2), r_k(3))}")
check("5. неподвижных точек нет", not any(PI[x] == x for x in range(256)))

print()
print("=" * 72)
print("4. ОТСУТСТВИЕ ПРАВИЛА ЗА κ")
print("=" * 72)
BETA = F.pow(2, 17)
L16 = {F.pow(BETA, t): t for t in range(15)}
S = [L16[KAPPA[i] ^ KSTAR] for i in range(15)]
bad = [(m, r) for m in (3, 5) for r in range(m)
       if len({S[j] % m for j in range(15) if j % m == r}) > 1]
check("s не является многочленной функцией над Z15 ни при какой степени",
      len(bad) > 0, f"нарушений сравнения: {len(bad)}")

print()
print("=" * 72)
print("СБОЕВ:", len(fails) if fails else "нет — все утверждения воспроизведены")
if fails:
    for f in fails:
        print("   -", f)
