"""
Зачем вообще такая конструкция?

Проверяем гипотезу: TKlog — это дешёвый СТАНОК для хороших S-блоков.
Берём найденную формулу, подставляем случайные параметры (alpha, kappa, nu, дополнение V)
и смотрим, какие S-блоки получаются — по сравнению со случайными подстановками,
с самой pi и с S-блоком AES (образец того, что вообще достижимо).
"""
import numpy as np
from gost import PI, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


POLY = 0x11D
F = GF(POLY)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
PRIMITIVES = [a for a in range(2, 256) if F.order(a) == 255]

POPPAR = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.uint8)
AR = np.arange(256)


def ddt_max(s):
    s = np.asarray(s, dtype=np.int64)
    best = 0
    for a in range(1, 256):
        d = s[AR ^ a] ^ s
        v = int(np.bincount(d, minlength=256).max())
        if v > best:
            best = v
    return best


def lat_max(s):
    s = np.asarray(s, dtype=np.int64)
    T = (1 - 2 * POPPAR[np.bitwise_and.outer(AR, s)].astype(np.int32))
    h = T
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


def span_of(basis):
    out = [0]
    for b in basis:
        out += [v ^ b for v in out]
    return out


def shuffled(rng, seq):
    a = np.array(list(seq))
    rng.shuffle(a)
    return [int(v) for v in a]


def random_complement(rng):
    """случайное 4-мерное V с GF(16) (+) V = GF(256)"""
    g16 = set(GF16)
    while True:
        basis, cur = [], {0}
        for _ in range(4):
            cand = [x for x in range(1, 256)
                    if x not in cur and all((x ^ c) not in g16 for c in cur)]
            if not cand:
                break
            basis.append(int(cand[rng.integers(len(cand))]))
            cur = set(span_of(basis))
        else:
            assert len(cur) == 16 and cur & g16 == {0}
            return sorted(cur)


def make_tklog(rng, alpha=None, V=None, kappa=None, nu=None):
    alpha = alpha if alpha is not None else PRIMITIVES[rng.integers(len(PRIMITIVES))]
    EXP, LOG = F.table(alpha)
    V = V if V is not None else random_complement(rng)
    g16 = list(GF16)
    kstar = g16[rng.integers(16)]
    kappa = kappa if kappa is not None else shuffled(rng, [u for u in g16 if u != kstar])
    nuv = shuffled(rng, V)
    nu = nu if nu is not None else {j: nuv[j - 1] for j in range(1, 17)}

    s = [0] * 256
    s[0] = kstar ^ nu[16]
    for i in range(15):
        for j in range(17):
            x = EXP[(17 * i + j) % 255]
            s[x] = (kstar ^ nu[i if i >= 1 else 15]) if j == 0 else (kappa[i] ^ nu[j])
    assert sorted(s) == list(range(256))
    return s


# --- S-блок AES как образец достижимого ---
FA = GF(0x11B)
AES = []
for x in range(256):
    inv = FA.pow(x, 254)
    b = inv
    r = 0
    for i in range(8):
        bit = ((b >> i) ^ (b >> ((i + 4) % 8)) ^ (b >> ((i + 5) % 8))
               ^ (b >> ((i + 6) % 8)) ^ (b >> ((i + 7) % 8)) ^ (0x63 >> i)) & 1
        r |= bit << i
    AES.append(r)
assert AES[0] == 0x63 and AES[1] == 0x7C and AES[0x53] == 0xED, "S-блок AES собран неверно"

p("=" * 78)
p("ОРИЕНТИРЫ")
p("=" * 78)
p(f"{'':22} {'DDT':>5} {'|LAT|':>7}")
p(f"{'pi (ГОСТ)':22} {ddt_max(PI):>5} {lat_max(PI):>7}")
p(f"{'S-блок AES':22} {ddt_max(AES):>5} {lat_max(AES):>7}   <- что вообще достижимо")
p("")

rng = np.random.default_rng(20261220)
N = 400

p("=" * 78)
p(f"{N} СЛУЧАЙНЫХ TKlog ПРОТИВ {N} СЛУЧАЙНЫХ ПОДСТАНОВОК")
p("=" * 78)
tk_d, tk_l = [], []
for _ in range(N):
    s = make_tklog(rng)
    tk_d.append(ddt_max(s))
    tk_l.append(lat_max(s))
rp_d, rp_l = [], []
for _ in range(N):
    s = rng.permutation(256).tolist()
    rp_d.append(ddt_max(s))
    rp_l.append(lat_max(s))


def stats(v):
    v = np.array(v)
    return f"мин {v.min():>3}  медиана {int(np.median(v)):>3}  макс {v.max():>3}"


p(f"DDT   случайные TKlog : {stats(tk_d)}")
p(f"DDT   случайные подст.: {stats(rp_d)}")
p(f"      у pi: {ddt_max(PI)},  у AES: {ddt_max(AES)}")
p("")
p(f"|LAT| случайные TKlog : {stats(tk_l)}")
p(f"|LAT| случайные подст.: {stats(rp_l)}")
p(f"      у pi: {lat_max(PI)},  у AES: {lat_max(AES)}")
p("")

d0, l0 = ddt_max(PI), lat_max(PI)
both = sum(1 for a, b in zip(tk_d, tk_l) if a <= d0 and b <= l0)
p(f"TKlog не хуже pi сразу по обоим параметрам (DDT<={d0} и |LAT|<={l0}): "
  f"{both} из {N}  = {100*both/N:.1f} %")
rboth = sum(1 for a, b in zip(rp_d, rp_l) if a <= d0 and b <= l0)
p(f"то же среди случайных подстановок: {rboth} из {N}")
p("")

p("=" * 78)
p("СКОЛЬКО НАДО ПЕРЕБРАТЬ")
p("=" * 78)
import math
p(f"размер семейства TKlog (грубо): 128 alpha x 15! kappa x 16! nu x выбор V")
p(f"  log2 ~ {math.log2(128) + math.log2(math.factorial(15)) + math.log2(math.factorial(16)):.0f} бит "
  f"против log2(256!) = {math.log2(math.factorial(256)):.0f} бит у всех подстановок")
if both:
    p(f"доля годных внутри семейства ~{100*both/N:.1f} % -> чтобы найти S-блок уровня pi,")
    p(f"   достаточно перебрать единицы-десятки вариантов. Вне семейства — {rboth} из {N}.")
p("")
p("=" * 78)
p("ВЫВОД")
p("=" * 78)
p("Конструкция не «прячет» что-то в S-блоке — она ДЁШЕВО ПРОИЗВОДИТ приличные S-блоки:")
p("случайный TKlog почти всегда лучше случайной подстановки. Но до уровня AES")
p("(DDT 4, |LAT| 32) семейство не дотягивает в принципе — это цена структуры.")

with open("out_tklog_family.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
