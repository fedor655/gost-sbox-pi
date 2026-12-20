"""
Ядро: S-блок pi (ГОСТ Р 34.12-2015 / 34.11-2012), поле GF(2^8), «Кузнечик».
Всё проверяется официальными тестовыми векторами -> гарантия, что таблица та самая.
"""

PI = [
    252, 238, 221,  17, 207, 110,  49,  22, 251, 196, 250, 218,  35, 197,   4,  77,
    233, 119, 240, 219, 147,  46, 153, 186,  23,  54, 241, 187,  20, 205,  95, 193,
    249,  24, 101,  90, 226,  92, 239,  33, 129,  28,  60,  66, 139,   1, 142,  79,
      5, 132,   2, 174, 227, 106, 143, 160,   6,  11, 237, 152, 127, 212, 211,  31,
    235,  52,  44,  81, 234, 200,  72, 171, 242,  42, 104, 162, 253,  58, 206, 204,
    181, 112,  14,  86,   8,  12, 118,  18, 191, 114,  19,  71, 156, 183,  93, 135,
     21, 161, 150,  41,  16, 123, 154, 199, 243, 145, 120, 111, 157, 158, 178, 177,
     50, 117,  25,  61, 255,  53, 138, 126, 109,  84, 198, 128, 195, 189,  13,  87,
    223, 245,  36, 169,  62, 168,  67, 201, 215, 121, 214, 246, 124,  34, 185,   3,
    224,  15, 236, 222, 122, 148, 176, 188, 220, 232,  40,  80,  78,  51,  10,  74,
    167, 151,  96, 115,  30,   0,  98,  68,  26, 184,  56, 130, 100, 159,  38,  65,
    173,  69,  70, 146,  39,  94,  85,  47, 140, 163, 165, 125, 105, 213, 149,  59,
      7,  88, 179,  64, 134, 172,  29, 247,  48,  55, 107, 228, 136, 217, 231, 137,
    225,  27, 131,  73,  76,  63, 248, 254, 141,  83, 170, 144, 202, 216, 133,  97,
     32, 113, 103, 164,  45,  43,   9,  91, 203, 155,  37, 208, 190, 229, 108,  82,
     89, 166, 116, 210, 230, 244, 180, 192, 209, 102, 175, 194,  57,  75,  99, 182,
]
PI_INV = [0] * 256
for _i, _v in enumerate(PI):
    PI_INV[_v] = _i

# ---------------------------------------------------------------- GF(2^8)
class GF:
    """GF(2^8) = GF(2)[x]/(poly). poly задаётся числом со старшим битом, напр. 0x1C3."""

    def __init__(self, poly):
        self.poly = poly
        self.exp = [0] * 512
        self.log = [None] * 256

    def mul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & 0x100:
                a ^= self.poly
        return r

    def pow(self, a, n):
        r, b = 1, a
        while n:
            if n & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            n >>= 1
        return r

    def order(self, a):
        """Мультипликативный порядок a (a != 0)."""
        if a == 0:
            return 0
        n, cur = 1, a
        while cur != 1:
            cur = self.mul(cur, a)
            n += 1
        return n

    def is_primitive(self, a):
        return self.order(a) == 255

    def table(self, alpha):
        """exp/log по основанию alpha (должен быть примитивным)."""
        exp = [0] * 255
        log = [None] * 256
        cur = 1
        for i in range(255):
            exp[i] = cur
            log[cur] = i
            cur = self.mul(cur, alpha)
        assert cur == 1 and all(log[x] is not None for x in range(1, 256))
        return exp, log


KUZ_POLY = 0x1C3  # x^8+x^7+x^6+x+1   — поле линейного слоя «Кузнечика»
STREEBOG_POLY = 0x11D  # x^8+x^4+x^3+x^2+1 — поле матрицы A «Стрибога»

GF_KUZ = GF(KUZ_POLY)

# ---------------------------------------------------------------- Кузнечик
# l(a15..a0) = 148*a15 ^ 32*a14 ^ 133*a13 ^ 16*a12 ^ 194*a11 ^ 192*a10 ^ 1*a9
#            ^ 251*a8 ^ 1*a7 ^ 192*a6 ^ 194*a5 ^ 16*a4 ^ 133*a3 ^ 32*a2 ^ 148*a1 ^ 1*a0
LFSR_C = [148, 32, 133, 16, 194, 192, 1, 251, 1, 192, 194, 16, 133, 32, 148, 1]


def ell(block):
    r = 0
    for c, b in zip(LFSR_C, block):
        r ^= GF_KUZ.mul(c, b)
    return r


def R(block):
    return bytes([ell(block)]) + block[:15]


def R_inv(block):
    tail = block[1:] + bytes([0])
    a0 = ell(tail) ^ block[0]  # ell(tail) уже включает 1*0 в последней позиции
    return tail[:15] + bytes([a0])


def L(block):
    for _ in range(16):
        block = R(block)
    return block


def L_inv(block):
    for _ in range(16):
        block = R_inv(block)
    return block


def S(block):
    return bytes(PI[b] for b in block)


def S_inv(block):
    return bytes(PI_INV[b] for b in block)


def xor(a, b):
    return bytes(x ^ y for x, y in zip(a, b))


def key_schedule(key):
    assert len(key) == 32
    k = [key[:16], key[16:]]
    C = [L(bytes(15) + bytes([i])) for i in range(1, 33)]
    for i in range(4):
        a, b = k[2 * i], k[2 * i + 1]
        for j in range(8):
            a, b = xor(L(S(xor(a, C[8 * i + j]))), b), a
        k += [a, b]
    return k


def encrypt(key, block):
    k = key_schedule(key)
    for i in range(9):
        block = L(S(xor(block, k[i])))
    return xor(block, k[9])


def decrypt(key, block):
    k = key_schedule(key)
    for i in range(9, 0, -1):
        block = S_inv(L_inv(xor(block, k[i])))
    return xor(block, k[0])


# ---------------------------------------------------------------- самопроверка
if __name__ == "__main__":
    assert sorted(PI) == list(range(256)), "pi не биекция"

    # ГОСТ Р 34.12-2015, приложение А
    key = bytes.fromhex("8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef")
    pt = bytes.fromhex("1122334455667700ffeeddccbbaa9988")
    ct = bytes.fromhex("7f679d90bebc24305a468d42b9d4edcd")

    got = encrypt(key, pt)
    print("E(K, a) =", got.hex())
    print("ожидалось", ct.hex(), "->", "СОВПАЛО" if got == ct else "НЕ СОВПАЛО")
    back = decrypt(key, ct)
    print("D(K, b) =", back.hex(), "->", "СОВПАЛО" if back == pt else "НЕ СОВПАЛО")

    # промежуточные векторы развёртки ключа из стандарта
    k = key_schedule(key)
    exp = [
        "8899aabbccddeeff0011223344556677",
        "fedcba98765432100123456789abcdef",
        "db31485315694343228d6aef8cc78c44",
        "3d4553d8e9cfec6815ebadc40a9ffd04",
        "57646468c44a5e28d3e59246f429f1ac",
        "bd079435165c6432b532e82834da581b",
        "51e640757e8745de705727265a0098b1",
        "5a7925017b9fdd3ed72a91a22286f984",
        "bb44e25378c73123a5f32f73cdb6e517",
        "72e9dd7416bcf45b755dbaa88e4a4043",
    ]
    ok = all(k[i].hex() == exp[i] for i in range(10))
    print("раундовые ключи K1..K10 ->", "СОВПАЛИ" if ok else "НЕ СОВПАЛИ")
    if not ok:
        for i in range(10):
            print(i + 1, k[i].hex(), exp[i], k[i].hex() == exp[i])

    # L на тестовом векторе стандарта: R и L
    print("R(64a8d6e313d58c2e...) =", R(bytes.fromhex("64a8d6e313d58c2eadcbfbb0c9b40000")).hex())
    print("L(64a8d6e313d58c2e...) =", L(bytes.fromhex("64a8d6e313d58c2eadcbfbb0c9b40000")).hex())
