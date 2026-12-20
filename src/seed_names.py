"""
Новая гипотеза о происхождении pi, выведенная из сегодняшней находки.

Установлено: константы «Стрибога» — это хеши ИМЁН разработчиков. То есть у команды
была привычка брать в качестве затравки собственные имена. А Шишкин на заседании ISO
описал отбор S-блока так: «chosen one byte at a time», свойства проверялись после.

Отсюда проверяемое предположение: поток, из которого брали байты в 2007 году,
мог порождаться ГОСТ-шифром 28147-89 («Магма»), засеянным теми же именами.

Проверяем. Реализация «Магмы» сверяется с контрольными векторами RFC 8891.
"""
from gost import PI, GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


# ----------------------------------------------------------------- Магма
SB = [
    [12, 4, 6, 2, 10, 5, 11, 9, 14, 8, 13, 7, 0, 3, 15, 1],
    [6, 8, 2, 3, 9, 10, 5, 12, 1, 14, 4, 7, 11, 13, 0, 15],
    [11, 3, 5, 8, 2, 15, 10, 13, 14, 1, 7, 4, 12, 9, 6, 0],
    [12, 8, 2, 1, 13, 4, 15, 6, 7, 0, 10, 5, 3, 14, 9, 11],
    [7, 15, 5, 10, 8, 1, 6, 13, 0, 9, 3, 14, 11, 4, 2, 12],
    [5, 13, 15, 6, 9, 2, 12, 10, 11, 7, 8, 1, 4, 3, 14, 0],
    [8, 14, 2, 5, 6, 9, 1, 12, 15, 4, 11, 0, 13, 10, 3, 7],
    [1, 7, 14, 13, 0, 5, 8, 3, 4, 15, 10, 6, 9, 12, 11, 2],
]
M32 = 0xFFFFFFFF


def t32(a):
    r = 0
    for i in range(8):
        r |= SB[i][(a >> (4 * i)) & 0xF] << (4 * i)
    return r


def gk(k, a):
    v = t32((a + k) & M32)
    return ((v << 11) | (v >> 21)) & M32


def magma_keys(key32):
    K = [int.from_bytes(key32[4 * i:4 * i + 4], "big") for i in range(8)]
    return K * 3 + K[::-1]


def magma_encrypt(key32, block8):
    K = magma_keys(key32)
    a1 = int.from_bytes(block8[:4], "big")
    a0 = int.from_bytes(block8[4:], "big")
    for i in range(31):
        a1, a0 = a0, gk(K[i], a0) ^ a1
    a1 = gk(K[31], a0) ^ a1
    return a1.to_bytes(4, "big") + a0.to_bytes(4, "big")


# контрольный вектор RFC 8891, приложение A
assert t32(0xFDB97531) == 0x2A196F34, "t посчитана неверно"
assert gk(0x87654321, 0xFEDCBA98) == 0xFDCBC20C, "g посчитана неверно"
_k = bytes.fromhex("ffeeddccbbaa99887766554433221100f0f1f2f3f4f5f6f7f8f9fafbfcfdfeff")
_c = magma_encrypt(_k, bytes.fromhex("fedcba9876543210"))
assert _c.hex() == "4ee901e5c2d8ca3d", f"шифрование неверно: {_c.hex()}"
p("«Магма» проверена контрольными векторами RFC 8891: t, g и полное шифрование — OK")
p("")

# ----------------------------------------------------------------- затравки
NOTE_MSGS = [
    "e2e5ede1e5f0c3", "f7e8e2eef0e8ece8e4e0ebc220e9e5e3f0e5d1",
    "f5f3ecc4", "f7e8e2eef0e4ede0f1eae5ebc020e9e5f0e4edc0",
    "ede8e3fbc4", "f7e8e2eeebe9e0f5e8cc20f1e8ede5c4",
    "ede8f5fef2e0cc", "f7e8e2eef0eef2eae8c220e9e8f0f2e8ecc4",
    "e9eeeaf1e4f3d0", "f7e8e2e5f0eee3c820f0e8ece8e4e0ebc2",
    "ede8eaf8e8d8", "f7e8e2e5e5f1eae5ebc020e9e8ebe8f1e0c2",
]
seeds = {}
for i, h in enumerate(NOTE_MSGS):
    b = bytes.fromhex(h)
    seeds[f"M{i+1} как есть"] = b
    seeds[f"M{i+1} развёрнутое"] = b[::-1]
# пары фамилия+имя и их склейки
for i in range(0, 12, 2):
    a = bytes.fromhex(NOTE_MSGS[i])
    b = bytes.fromhex(NOTE_MSGS[i + 1])
    seeds[f"пара {i//2+1}"] = a + b
    seeds[f"пара {i//2+1} разв."] = (a + b)[::-1]
    seeds[f"пара {i//2+1} имя+фам"] = b + a
seeds["все 12 подряд"] = b"".join(bytes.fromhex(h) for h in NOTE_MSGS)
seeds["нулевой ключ"] = bytes(32)


def keys_from(seed):
    out = []
    out.append((seed + bytes(32))[:32])                       # дополнение нулями
    rep = (seed * (32 // max(len(seed), 1) + 1))[:32]
    out.append(rep)                                           # повтор
    out.append((bytes(32) + seed)[-32:])                      # дополнение слева
    return out


def stream_counter(key):
    i = 0
    while True:
        for b in magma_encrypt(key, i.to_bytes(8, "big")):
            yield b
        i += 1


def stream_ofb(key, seed):
    x = (seed + bytes(8))[:8]
    while True:
        x = magma_encrypt(key, x)
        for b in x:
            yield b


# ----------------------------------------------------------------- цели
F = GF(0x11D)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
REST = [u for u in GF16 if u != 220]
TARGETS = {
    "вся таблица pi (256 байт)": list(PI),
    "kappa (15 байт)": KAPPA,
    "kappa как индексы": [REST.index(v) for v in KAPPA],
}


def reject_match(gen, target, alphabet, skip):
    """отбраковочная выборка: берём из потока значения алфавита без повторов"""
    for _ in range(skip):
        next(gen)
    seen = set()
    got = 0
    guard = 0
    while got < len(target) and guard < 20000:
        v = next(gen)
        guard += 1
        if alphabet is not None:
            if v >= len(alphabet):
                continue
            v = alphabet[v]
        if v in seen:
            continue
        if v != target[got]:
            return False
        seen.add(v)
        got += 1
    return got == len(target)


p("=" * 78)
p("ПРОВЕРКА ГИПОТЕЗЫ")
p("=" * 78)
p(f"затравок: {len(seeds)}, вариантов ключа на затравку: 3, режимов: 2")
p(f"целей: {len(TARGETS)}, смещений в потоке: 0..49")
total = 0
hits = []
for sname, seed in seeds.items():
    for key in keys_from(seed):
        for mode in ("счётчик", "OFB"):
            for tname, target in TARGETS.items():
                alpha = None if "256" in tname else (REST if "kappa (15" in tname else list(range(15)))
                for skip in range(50):
                    total += 1
                    gen = stream_counter(key) if mode == "счётчик" else stream_ofb(key, seed)
                    if reject_match(gen, target, alpha, skip):
                        hits.append(f"{sname} / {mode} / {tname} / смещение {skip}")
p(f"всего проверок: {total:,}")
p(f"совпадений: {hits if hits else 'НИ ОДНОГО'}")
p("")
p("Граница: проверены только «Магма» в двух режимах и затравки из имён,")
p("смещения до 50. Иные генераторы 2007 года, иные режимы и иные затравки")
p("не охвачены. Это проверка названной гипотезы, а не доказательство.")

with open("out_seed_names.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
