"""
ВОСПРОИЗВЕДЕНИЕ 12 РАУНДОВЫХ КОНСТАНТ «СТРИБОГА».

Источник метода: V. Rudskoy, «Note on Streebog constants origin», ТК26, 2015.
Документ получен из веб-архива (оригинальный хост не отвечает).

Дословно из записки:
  «During the development of Streebog it was decided to generate pseudorandom
   constants with Streebog-like hash function, which we denote Hinit, provided
   with 12 different natural language input messages.»
  «Hinit function is almost equal to Streebog-512 except two minor differences:
   round constants and the linear transformation L. All constants of Hinit are
   zero vectors: Ci = 0^512. Linear transformation L of Hinit is defined the same
   way as for H ... but with different matrix Ainit. In turn Ainit is obtained by
   reversing the columns order of matrix A, e.g. the first row of A is
   8e20faa72ba0b470, thus the first row of Ainit is 0e2d05d4e55f0471.»

То есть: C_i = Hinit(M_i).
"""
from streebog import A, C, P, S, xor, add512

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


# ---------------------------------------------------------------- Ainit
def bitrev64(x):
    return int(f"{x:064b}"[::-1], 2)


A_INIT = [bitrev64(a) for a in A]
p("ПРОВЕРКА ПРИМЕРА ИЗ ЗАПИСКИ")
p(f"  первая строка A     = {A[0]:016x}")
p(f"  первая строка Ainit = {A_INIT[0]:016x}")
p(f"  в записке указано   = 0e2d05d4e55f0471")
ok = A_INIT[0] == 0x0E2D05D4E55F0471
p(f"  совпадает: {'ДА' if ok else 'НЕТ'}")
assert ok, "обращение порядка столбцов понято неверно"
p("")


def ell_i(w):
    v = int.from_bytes(w, "big")
    r = 0
    for i in range(64):
        if (v >> (63 - i)) & 1:
            r ^= A_INIT[i]
    return r.to_bytes(8, "big")


def Lt_i(x):
    return b"".join(ell_i(x[i * 8:(i + 1) * 8]) for i in range(8))


def LPS_i(x):
    return Lt_i(P(S(x)))


def E_i(K, m):
    """все раундовые константы нулевые -> K_(i+1) = LPS(K_i)"""
    s, k = m, K
    for _ in range(12):
        s = LPS_i(xor(s, k))
        k = LPS_i(k)
    return xor(s, k)


def g_i(N, h, m):
    return xor(xor(E_i(LPS_i(xor(h, N)), m), h), m)


def H_init(msg):
    """Streebog-512 с нулевыми константами и матрицей Ainit"""
    h = bytes(64)
    N = bytes(64)
    Sg = bytes(64)
    while len(msg) >= 64:
        m = msg[-64:]
        h = g_i(N, h, m)
        N = add512(N, (512).to_bytes(64, "big"))
        Sg = add512(Sg, m)
        msg = msg[:-64]
    m = bytes(64 - len(msg) - 1) + bytes([1]) + msg
    h = g_i(N, h, m)
    N = add512(N, (8 * len(msg)).to_bytes(64, "big"))
    Sg = add512(Sg, m)
    h = g_i(bytes(64), h, N)
    h = g_i(bytes(64), h, Sg)
    return h


# ---------------------------------------------------------------- сообщения
MSG = [
    "e2e5ede1e5f0c3",
    "f7e8e2eef0e8ece8e4e0ebc220e9e5e3f0e5d1",
    "f5f3ecc4",
    "f7e8e2eef0e4ede0f1eae5ebc020e9e5f0e4edc0",
    "ede8e3fbc4",
    "f7e8e2eeebe9e0f5e8cc20f1e8ede5c4",
    "ede8f5fef2e0cc",
    "f7e8e2eef0eef2eae8c220e9e8f0f2e8ecc4",
    "e9eeeaf1e4f3d0",
    "f7e8e2e5f0eee3c820f0e8ece8e4e0ebc2",
    "ede8eaf8e8d8",
    "f7e8e2e5e5f1eae5ebc020e9e8ebe8f1e0c2",
]

p("=" * 78)
p("ЧТО ЭТО ЗА СООБЩЕНИЯ")
p("=" * 78)
p("байты, прочитанные задом наперёд, в кодировке CP1251:")
for i, h in enumerate(MSG):
    b = bytes.fromhex(h)
    try:
        txt = b[::-1].decode("cp1251")
    except Exception:
        txt = "(не декодируется)"
    p(f"  M{i+1:<3} {h:<42} -> «{txt}»")
p("")

p("=" * 78)
p("ВОСПРОИЗВЕДЕНИЕ КОНСТАНТ:  C_i = Hinit(M_i)")
p("=" * 78)
good = 0
for i, h in enumerate(MSG):
    got = H_init(bytes.fromhex(h))
    exp = C[i]
    same = got == exp
    good += same
    p(f"C{i+1:<3} {'СОВПАЛО' if same else 'НЕ СОВПАЛО'}")
    if not same:
        p(f"      получено : {got.hex()}")
        p(f"      в ГОСТе  : {exp.hex()}")
p("")
p(f"ИТОГ: {good} из 12 констант воспроизведены из описанной процедуры")
if good == 12:
    p("")
    p("Происхождение всех 12 раундовых констант «Стрибога» установлено")
    p("и проверено вычислением: это хеши фамилий разработчиков, взятые")
    p("урезанной версией самой хеш-функции.")

with open("out_constants_reproduce.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
