"""
«Стрибог» (ГОСТ Р 34.11-2012) целиком, с константами из RFC 6986.
Если контрольные векторы сойдутся — значит все 64 строки матрицы A и все 12 констант C
переписаны верно, и дальнейший анализу линейного слоя можно доверять.
"""
from gost import PI

TAU = [
    0, 8, 16, 24, 32, 40, 48, 56,
    1, 9, 17, 25, 33, 41, 49, 57,
    2, 10, 18, 26, 34, 42, 50, 58,
    3, 11, 19, 27, 35, 43, 51, 59,
    4, 12, 20, 28, 36, 44, 52, 60,
    5, 13, 21, 29, 37, 45, 53, 61,
    6, 14, 22, 30, 38, 46, 54, 62,
    7, 15, 23, 31, 39, 47, 55, 63,
]

A = [int(h, 16) for h in """
8e20faa72ba0b470 47107ddd9b505a38 ad08b0e0c3282d1c d8045870ef14980e
6c022c38f90a4c07 3601161cf205268d 1b8e0b0e798c13c8 83478b07b2468764
a011d380818e8f40 5086e740ce47c920 2843fd2067adea10 14aff010bdd87508
0ad97808d06cb404 05e23c0468365a02 8c711e02341b2d01 46b60f011a83988e
90dab52a387ae76f 486dd4151c3dfdb9 24b86a840e90f0d2 125c354207487869
092e94218d243cba 8a174a9ec8121e5d 4585254f64090fa0 accc9ca9328a8950
9d4df05d5f661451 c0a878a0a1330aa6 60543c50de970553 302a1e286fc58ca7
18150f14b9ec46dd 0c84890ad27623e0 0642ca05693b9f70 0321658cba93c138
86275df09ce8aaa8 439da0784e745554 afc0503c273aa42a d960281e9d1d5215
e230140fc0802984 71180a8960409a42 b60c05ca30204d21 5b068c651810a89e
456c34887a3805b9 ac361a443d1c8cd2 561b0d22900e4669 2b838811480723ba
9bcf4486248d9f5d c3e9224312c8c1a0 effa11af0964ee50 f97d86d98a327728
e4fa2054a80b329c 727d102a548b194e 39b008152acb8227 9258048415eb419d
492c024284fbaec0 aa16012142f35760 550b8e9e21f7a530 a48b474f9ef5dc18
70a6a56e2440598e 3853dc371220a247 1ca76e95091051ad 0edd37c48a08a6d8
07e095624504536c 8d70c431ac02a736 c83862965601dd1b 641c314b2b8ee083
""".split()]
assert len(A) == 64

C = [bytes.fromhex(h) for h in [
    "b1085bda1ecadae9ebcb2f81c0657c1f2f6a76432e45d016714eb88d7585c4fc"
    "4b7ce09192676901a2422a08a460d31505767436cc744d23dd806559f2a64507",
    "6fa3b58aa99d2f1a4fe39d460f70b5d7f3feea720a232b9861d55e0f16b50131"
    "9ab5176b12d699585cb561c2db0aa7ca55dda21bd7cbcd56e679047021b19bb7",
    "f574dcac2bce2fc70a39fc286a3d843506f15e5f529c1f8bf2ea7514b1297b7b"
    "d3e20fe490359eb1c1c93a376062db09c2b6f443867adb31991e96f50aba0ab2",
    "ef1fdfb3e81566d2f948e1a05d71e4dd488e857e335c3c7d9d721cad685e353f"
    "a9d72c82ed03d675d8b71333935203be3453eaa193e837f1220cbebc84e3d12e",
    "4bea6bacad4747999a3f410c6ca923637f151c1f1686104a359e35d7800fffbd"
    "bfcd1747253af5a3dfff00b723271a167a56a27ea9ea63f5601758fd7c6cfe57",
    "ae4faeae1d3ad3d96fa4c33b7a3039c02d66c4f95142a46c187f9ab49af08ec6"
    "cffaa6b71c9ab7b40af21f66c2bec6b6bf71c57236904f35fa68407a46647d6e",
    "f4c70e16eeaac5ec51ac86febf240954399ec6c7e6bf87c9d3473e33197a93c9"
    "0992abc52d822c3706476983284a05043517454ca23c4af38886564d3a14d493",
    "9b1f5b424d93c9a703e7aa020c6e41414eb7f8719c36de1e89b4443b4ddbc49a"
    "f4892bcb929b069069d18d2bd1a5c42f36acc2355951a8d9a47f0dd4bf02e71e",
    "378f5a541631229b944c9ad8ec165fde3a7d3a1b258942243cd955b7e00d0984"
    "800a440bdbb2ceb17b2b8a9aa6079c540e38dc92cb1f2a607261445183235adb",
    "abbedea680056f52382ae548b2e4f3f38941e71cff8a78db1fffe18a1b336103"
    "9fe76702af69334b7a1e6c303b7652f43698fad1153bb6c374b4c7fb98459ced",
    "7bcd9ed0efc889fb3002c6cd635afe94d8fa6bbbebab07612001802114846679"
    "8a1d71efea48b9caefbacd1d7d476e98dea2594ac06fd85d6bcaa4cd81f32d1b",
    "378ee767f11631bad21380b00449b17acda43c32bcdf1d77f82012d430219f9b"
    "5d80ef9d1891cc86e71da4aa88e12852faf417d5d9b21b9948bc924af11bd720",
]]
assert all(len(c) == 64 for c in C) and len(C) == 12


def xor(a, b):
    return bytes(x ^ y for x, y in zip(a, b))


def S(x):
    return bytes(PI[b] for b in x)


def P(x):
    return bytes(x[TAU[i]] for i in range(64))


def ell(word8):
    """l: V64 -> V64, умножение на матрицу A (старший бит -> строка 0)."""
    v = int.from_bytes(word8, "big")
    r = 0
    for i in range(64):
        if (v >> (63 - i)) & 1:
            r ^= A[i]
    return r.to_bytes(8, "big")


def Lt(x):
    return b"".join(ell(x[i * 8:(i + 1) * 8]) for i in range(8))


def LPS(x):
    return Lt(P(S(x)))


def E(K, m):
    s, k = m, K
    for i in range(12):
        s = LPS(xor(s, k))
        k = LPS(xor(k, C[i]))
    return xor(s, k)


def g(N, h, m):
    return xor(xor(E(LPS(xor(h, N)), m), h), m)


def add512(a, b):
    n = (int.from_bytes(a, "big") + int.from_bytes(b, "big")) % (1 << 512)
    return n.to_bytes(64, "big")


def hash_streebog(msg, bits=512):
    h = bytes(64) if bits == 512 else bytes([1]) * 64
    N = bytes(64)
    Sg = bytes(64)
    while len(msg) >= 64:
        m = msg[-64:]
        h = g(N, h, m)
        N = add512(N, (512).to_bytes(64, "big"))
        Sg = add512(Sg, m)
        msg = msg[:-64]
    m = bytes(64 - len(msg) - 1) + bytes([1]) + msg
    h = g(N, h, m)
    N = add512(N, (8 * len(msg)).to_bytes(64, "big"))
    Sg = add512(Sg, m)
    h = g(bytes(64), h, N)
    h = g(bytes(64), h, Sg)
    return h if bits == 512 else h[:32]


if __name__ == "__main__":
    # таблица pi из RFC 6986 — сверка с нашей
    rfc_pi = [
        252, 238, 221, 17, 207, 110, 49, 22, 251, 196, 250, 218, 35, 197, 4, 77, 233, 119,
        240, 219, 147, 46, 153, 186, 23, 54, 241, 187, 20, 205, 95, 193, 249, 24, 101, 90,
        226, 92, 239, 33, 129, 28, 60, 66, 139, 1, 142, 79, 5, 132, 2, 174, 227, 106, 143,
        160, 6, 11, 237, 152, 127, 212, 211, 31, 235, 52, 44, 81, 234, 200, 72, 171, 242,
        42, 104, 162, 253, 58, 206, 204, 181, 112, 14, 86, 8, 12, 118, 18, 191, 114, 19, 71,
        156, 183, 93, 135, 21, 161, 150, 41, 16, 123, 154, 199, 243, 145, 120, 111, 157,
        158, 178, 177, 50, 117, 25, 61, 255, 53, 138, 126, 109, 84, 198, 128, 195, 189, 13,
        87, 223, 245, 36, 169, 62, 168, 67, 201, 215, 121, 214, 246, 124, 34, 185, 3, 224,
        15, 236, 222, 122, 148, 176, 188, 220, 232, 40, 80, 78, 51, 10, 74, 167, 151, 96,
        115, 30, 0, 98, 68, 26, 184, 56, 130, 100, 159, 38, 65, 173, 69, 70, 146, 39, 94,
        85, 47, 140, 163, 165, 125, 105, 213, 149, 59, 7, 88, 179, 64, 134, 172, 29, 247,
        48, 55, 107, 228, 136, 217, 231, 137, 225, 27, 131, 73, 76, 63, 248, 254, 141, 83,
        170, 144, 202, 216, 133, 97, 32, 113, 103, 164, 45, 43, 9, 91, 203, 155, 37, 208,
        190, 229, 108, 82, 89, 166, 116, 210, 230, 244, 180, 192, 209, 102, 175, 194, 57,
        75, 99, 182,
    ]
    print("pi из RFC 6986 == pi из 34.12-2015:", rfc_pi == PI, f"({len(rfc_pi)} значений)")

    M1 = bytes.fromhex("3231303938373635343332313039383736353433323130393837363534333231"
                       "30393837363534333231303938373635343332313039383736353433323130")
    M2 = bytes.fromhex("fbe2e5f0eee3c820fbeafaebef20fffbf0e1e0f0f520e0ed20e8ece0ebe5f0f2"
                       "f120fff0eeec20f120faf2fee5e2202ce8f6f3ede220e8e6eee1e8f0f2d1202c"
                       "e8f0f2e5e220e5d1")
    tests = [
        ("M1-512", M1, 512, "486f64c1917879417fef082b3381a4e211c324f074654c38823a7b76f830ad00"
                            "fa1fbae42b1285c0352f227524bc9ab16254288dd6863dccd5b9f54a1ad0541b"),
        ("M1-256", M1, 256, "00557be5e584fd52a449b16b0251d05d27f94ab76cbaa6da890b59d8ef1e159d"),
        ("M2-512", M2, 512, "28fbc9bada033b1460642bdcddb90c3fb3e56c497ccd0f62b8a2ad4935e85f03"
                            "7613966de4ee00531ae60f3b5a47f8dae06915d5f2f194996fcabf2622e6881e"),
        ("M2-256", M2, 256, "508f7e553c06501d749a66fc28c6cac0b005746d97537fa85d9e40904efed29d"),
    ]
    allok = True
    for name, m, b, want in tests:
        got = hash_streebog(m, b).hex()
        ok = got == want
        allok &= ok
        print(f"{name}: {'СОВПАЛО' if ok else 'НЕ СОВПАЛО'}")
        if not ok:
            print("   получено:", got)
            print("   ожидалось:", want)
    print()
    print("ИТОГ:", "все контрольные векторы ГОСТ Р 34.11-2012 сошлись"
          if allok else "есть расхождения")
