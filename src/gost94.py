"""
ГОСТ Р 34.11-94 — хеш-функция, которая в 2007 году была бы естественным
источником псевдослучайности. Реализация по RFC 5831.

Соглашения подобраны по ИТОГОВЫМ хешам контрольных примеров RFC (оба сходятся).
Промежуточный K[1] в приложении 7.3.1 RFC напечатан с опечаткой — в нём
переставлены два 32-битных слова, — поэтому калибровка по нему не работает.

Затем: проверка гипотезы, что pi или kappa порождены этим хешем как генератором,
засеянным именами разработчиков (как это было сделано с константами «Стрибога»).
"""
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


TBL = """1 D 4 6 7 5 E 4
F B B C D 8 B A
D 4 A 7 A 1 4 9
0 1 0 1 1 D C 2
5 3 7 5 0 A 6 D
7 F 2 F 8 3 D 8
A 5 1 D 9 4 F 0
4 9 D 8 F 2 A E
9 0 3 4 E E 2 6
2 A 6 A 4 F 3 B
3 E 8 9 6 C 8 1
E 7 5 E C 7 1 C
6 6 9 0 B 6 0 7
B 8 C 3 2 0 7 F
8 2 F B 5 9 5 5
C C E 2 3 B 9 3"""
_rows = [[int(x, 16) for x in ln.split()] for ln in TBL.strip().split("\n")]
PIS = [[_rows[i][8 - j] for i in range(16)] for j in range(1, 9)]
M32 = 0xFFFFFFFF
PHI = [0] * 33
for _i in range(4):
    for _k in range(1, 9):
        PHI[_i + 1 + 4 * (_k - 1)] = 8 * _i + _k


def t32(a):
    r = 0
    for i in range(8):
        r |= PIS[i][(a >> (4 * i)) & 0xF] << (4 * i)
    return r


def gk(k, a):
    v = t32((a + k) & M32)
    return ((v << 11) | (v >> 21)) & M32


def E(key32, blk8):
    w = [int.from_bytes(key32[4 * i:4 * i + 4], "big") for i in range(8)][::-1]
    K = w * 3 + w[::-1]
    a1 = int.from_bytes(blk8[:4], "big")
    a0 = int.from_bytes(blk8[4:], "big")
    for i in range(31):
        a1, a0 = a0, gk(K[i], a0) ^ a1
    a1 = gk(K[31], a0) ^ a1
    return a1.to_bytes(4, "big") + a0.to_bytes(4, "big")


def P(x):
    o = bytearray(32)
    for k in range(1, 33):
        o[32 - k] = x[32 - PHI[k]]
    return bytes(o)


def A(x):
    x4, x3, x2, x1 = (int.from_bytes(x[8 * i:8 * i + 8], "big") for i in range(4))
    return b"".join(v.to_bytes(8, "big") for v in (x1 ^ x2, x4, x3, x2))


C3 = bytes.fromhex("FF00FFFF000000FFFF0000FF00FFFF0000FF00FF00FF00FFFF00FF00FF00FF00")
CC = {2: bytes(32), 3: C3, 4: bytes(32)}


def xo(a, b):
    return bytes(i ^ j for i, j in zip(a, b))


def psi(x):
    w = [int.from_bytes(x[2 * i:2 * i + 2], "big") for i in range(16)]
    nw = w[15] ^ w[14] ^ w[13] ^ w[12] ^ w[3] ^ w[0]
    return b"".join(v.to_bytes(2, "big") for v in [nw] + w[:15])


def psin(x, n):
    for _ in range(n):
        x = psi(x)
    return x


def chi(m, h):
    U, V = h, m
    K = [P(xo(U, V))]
    for i in (2, 3, 4):
        U = xo(A(U), CC[i])
        V = A(A(V))
        K.append(P(xo(U, V)))
    S = E(K[3], h[0:8]) + E(K[2], h[8:16]) + E(K[1], h[16:24]) + E(K[0], h[24:32])
    return psin(xo(h, psi(xo(m, psin(S, 12)))), 61)


def add256(a, b):
    return ((int.from_bytes(a, "big") + int.from_bytes(b, "big")) % (1 << 256)).to_bytes(32, "big")


def gost94(msg, h0=bytes(32)):
    H, Sg, L = h0, bytes(32), bytes(32)
    while len(msg) > 32:
        b = msg[-32:]
        H = chi(b, H)
        L = add256(L, (256).to_bytes(32, "big"))
        Sg = add256(Sg, b)
        msg = msg[:-32]
    L = add256(L, (8 * len(msg)).to_bytes(32, "big"))
    m = bytes(32 - len(msg)) + msg
    Sg = add256(Sg, m)
    H = chi(m, H)
    H = chi(L, H)
    H = chi(Sg, H)
    return H


if __name__ == "__main__":
    from gost import PI, GF

    p("СВЕРКА С КОНТРОЛЬНЫМИ ВЕКТОРАМИ RFC 5831")
    vecs = [
        ("A, 256 бит",
         "73657479622032333D6874676E656C202C6567617373656D2073692073696854",
         "FAFF37A615A816691CFF3EF8B68CA247E09525F39F8119832EB81975D366C4B1"),
        ("B, 400 бит",
         "736574796220" "3035203D20687467" "6E656C2073616820" "6567617373656D20"
         "6C616E696769726F" "2065687420657368" "6F70707553",
         "0852F5623B89DD57AEB4781FE54DF14EEAFBC1350613763A0D770AA657BA1A47"),
    ]
    MB = bytes.fromhex("7365" "74796220" "3035203D" "20687467" "6E656C20" "73616820"
                       "65676173" "73656D20" "6C616E69" "6769726F" "20656874"
                       "2065736F" "70707553")
    okA = gost94(bytes.fromhex(vecs[0][1])).hex().upper() == vecs[0][2]
    okB = gost94(MB).hex().upper() == "0852F5623B89DD57AEB4781FE54DF14EEAFBC1350613763A0D770AA657BA1A47"
    p(f"  вектор A: {'СОВПАЛО' if okA else 'НЕ СОВПАЛО'}")
    p(f"  вектор B: {'СОВПАЛО' if okB else 'НЕ СОВПАЛО'}")
    assert okA and okB
    p("")

    p("=" * 78)
    p("ГИПОТЕЗА: pi или kappa порождены 34.11-94 как генератором")
    p("=" * 78)
    F = GF(0x11D)
    GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
    KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
    REST = [u for u in GF16 if u != 220]
    NOTE = ["e2e5ede1e5f0c3", "f7e8e2eef0e8ece8e4e0ebc220e9e5e3f0e5d1", "f5f3ecc4",
            "f7e8e2eef0e4ede0f1eae5ebc020e9e5f0e4edc0", "ede8e3fbc4",
            "f7e8e2eeebe9e0f5e8cc20f1e8ede5c4", "ede8f5fef2e0cc",
            "f7e8e2eef0eef2eae8c220e9e8f0f2e8ecc4", "e9eeeaf1e4f3d0",
            "f7e8e2e5f0eee3c820f0e8ece8e4e0ebc2", "ede8eaf8e8d8",
            "f7e8e2e5e5f1eae5ebc020e9e8ebe8f1e0c2"]
    seeds = {}
    for i, h in enumerate(NOTE):
        b = bytes.fromhex(h)
        seeds[f"M{i+1}"] = b
        seeds[f"M{i+1} разв."] = b[::-1]
    for i in range(0, 12, 2):
        a_, b_ = bytes.fromhex(NOTE[i]), bytes.fromhex(NOTE[i + 1])
        seeds[f"пара {i//2+1}"] = a_ + b_
        seeds[f"пара {i//2+1} разв."] = (a_ + b_)[::-1]
    seeds["все 12"] = b"".join(bytes.fromhex(h) for h in NOTE)
    seeds["пусто"] = b""

    targets = {"pi (256)": list(PI), "kappa (15)": KAPPA,
               "kappa индексы": [REST.index(v) for v in KAPPA]}

    def stream_iter(seed):
        x = gost94(seed)
        while True:
            for b in x:
                yield b
            x = gost94(x)

    def stream_ctr(seed):
        i = 0
        while True:
            for b in gost94(seed + i.to_bytes(4, "big")):
                yield b
            i += 1

    def match(gen, target, alphabet, skip):
        for _ in range(skip):
            next(gen)
        seen, got, guard = set(), 0, 0
        while got < len(target) and guard < 8000:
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

    total, hits = 0, []
    for sn, sd in seeds.items():
        for mn, sf in (("итерация", stream_iter), ("счётчик", stream_ctr)):
            for tn, tg in targets.items():
                alpha = None if "256" in tn else (REST if "(15)" in tn else list(range(15)))
                for skip in range(16):
                    total += 1
                    if match(sf(sd), tg, alpha, skip):
                        hits.append(f"{sn} / {mn} / {tn} / смещение {skip}")
    p(f"затравок {len(seeds)}, режимов 2, целей 3, смещений 16 -> проверок {total}")
    p(f"совпадений: {hits if hits else 'НИ ОДНОГО'}")
    p("")
    p("Граница: охвачены два режима потока, затравки из имён и смещения до 16.")
    p("Иные затравки, режимы и номера попыток не охвачены.")
    with open("out_gost94.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(OUT) + "\n")
