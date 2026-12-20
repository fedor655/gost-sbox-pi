"""
Охота №4: найденное разбиение означает, что pi факторизуется:

   log_alpha(x) = 17*i + j,   i = 0..14,  j = 0..16
   pi(alpha^(17i+j)) = kappa(i) (+) nu(j)      для j = 1..16
   pi(GF(16))        = 220 (+) V               (подполе — особый случай)

где kappa(i) из GF(16), nu(j) из V = span(2,4,16,32), GF(256) = GF(16) (+) V.
Вопрос: есть ли у kappa и nu алгебраическая форма? Тогда pi сжимается до пары констант.
"""
from gost import PI, PI_INV, GF

POLY = 0x11D
F = GF(POLY)
ALPHA = 2
EXP, LOG = F.table(ALPHA)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
V = [0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54]
BETA = F.pow(ALPHA, 17)  # образующая GF(16)*

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


decomp = {u ^ v: (u, v) for u in GF16 for v in V}

p(f"alpha = {ALPHA}, beta = alpha^17 = {BETA}, порядок beta = {F.order(BETA)}")
p(f"GF(16)* = <beta> : {[F.pow(BETA, t) for t in range(15)]}")
p("")

# --- извлекаем kappa и nu ---
kappa = {}
nu = {}
for i in range(15):
    for j in range(1, 17):
        x = EXP[(17 * i + j) % 255]
        u, v = decomp[PI[x]]
        kappa.setdefault(i, u)
        nu.setdefault(j, v)
        assert kappa[i] == u and nu[j] == v, "факторизация не выполняется!"
p("ФАКТОРИЗАЦИЯ pi(alpha^(17i+j)) = kappa(i) (+) nu(j) при j=1..16: ПОДТВЕРЖДЕНА (240 точек)")
p("")
p(f"kappa(i), i=0..14 : {[kappa[i] for i in range(15)]}")
p(f"nu(j),    j=1..16 : {[nu[j] for j in range(1, 17)]}")
p("")

# --- алгебраическая форма kappa ---
p("-" * 70)
p("kappa: пробуем kappa(i) = 220 (+) beta^(a*i+b)")
LOG16 = {F.pow(BETA, t): t for t in range(15)}
kp = [kappa[i] ^ 220 for i in range(15)]
p(f"kappa(i) (+) 220  : {kp}")
p(f"все в GF(16)*?    : {all(v in LOG16 for v in kp)}")
logs = [LOG16[v] for v in kp]
p(f"log_beta          : {logs}")
diffs = [(logs[(i + 1) % 15] - logs[i]) % 15 for i in range(15)]
p(f"разности подряд   : {diffs}")
if len(set(diffs)) == 1:
    a = diffs[0]
    b = logs[0]
    p(f">>> kappa(i) = 220 (+) beta^({a}*i + {b})   — АФФИННАЯ по i в показателе!")
    assert all(kappa[i] == 220 ^ F.pow(BETA, (a * i + b) % 15) for i in range(15))
    p(">>> проверено на всех 15 значениях")
else:
    p(">>> не аффинная; ищем иначе")
p("")

# --- алгебраическая форма nu ---
p("-" * 70)
p("nu: проверяем, линейна ли nu как функция от alpha^j, т.е. существует ли")
p("    F2-линейное T с T(alpha^j) = nu(j) для j=1..16")


def solve_linear_map(pairs):
    """Ищем F2-линейное T: F2^8 -> F2^8 с T(x)=y для заданных пар. None, если несовместно."""
    # неизвестные: T(e_0..e_7) — 8 байт. Уравнение: T(x) = XOR_{bit k in x} T(e_k) = y
    rows = []  # (маска базисных векторов, правая часть)
    for x, y in pairs:
        rows.append((x, y))
    basis = []  # приведённые строки (mask, val)
    for mask, val in rows:
        m, v = mask, val
        for bm, bv in basis:
            if m & (m & -m) and (m.bit_length() and (m >> (bm.bit_length() - 1)) & 1) and bm.bit_length() <= m.bit_length():
                pass
        # честное исключение Гаусса по старшему биту маски
        for bm, bv in basis:
            hb = bm.bit_length() - 1
            if (m >> hb) & 1:
                m ^= bm
                v ^= bv
        if m == 0:
            if v != 0:
                return None  # противоречие
        else:
            basis.append((m, v))
            basis.sort(key=lambda t: -t[0])
    # достроим T на недостающих базисных векторах нулями
    T = [0] * 8
    for bm, bv in sorted(basis, key=lambda t: t[0].bit_length()):
        hb = bm.bit_length() - 1
        rest = bm ^ (1 << hb)
        val = bv
        k = 0
        while rest:
            if rest & 1:
                val ^= T[k]
            rest >>= 1
            k += 1
        T[hb] = val
    return T


def apply_T(T, x):
    r = 0
    k = 0
    while x:
        if x & 1:
            r ^= T[k]
        x >>= 1
        k += 1
    return r


pairs = [(F.pow(ALPHA, j), nu[j]) for j in range(1, 17)]
T = solve_linear_map(pairs)
if T is None:
    p(">>> линейного T с T(alpha^j) = nu(j) НЕ существует")
else:
    ok = all(apply_T(T, x) == y for x, y in pairs)
    p(f">>> линейное T существует: T(e_k) = {T}, проверка: {ok}")

# вариант со сдвигом: nu(j) = T(alpha^j (+) alpha)
pairs2 = [(F.pow(ALPHA, j) ^ ALPHA, nu[j]) for j in range(1, 17)]
T2 = solve_linear_map(pairs2)
if T2 is not None and all(apply_T(T2, x) == y for x, y in pairs2):
    p(f">>> и вариант nu(j) = T(alpha^j (+) alpha) тоже линеен: T(e_k) = {T2}")
p("")

# --- подполе: pi(GF(16)) ---
p("-" * 70)
p("подполе: pi(alpha^(17i)) = 220 (+) nu0(i), pi(0) = 220 (+) 32")
nu0 = {}
for i in range(15):
    x = EXP[(17 * i) % 255]
    u, v = decomp[PI[x]]
    assert u == 220
    nu0[i] = v
p(f"nu0(i), i=0..14 : {[nu0[i] for i in range(15)]}")
p(f"pi(0) = {PI[0]} = 220 (+) {decomp[PI[0]][1]}")
p("")
p("связь nu0 с nu: nu0(i) = nu(f(i))?")
inv_nu = {v: j for j, v in nu.items()}
f_map = [inv_nu.get(nu0[i]) for i in range(15)]
p(f"f(i) = nu^-1(nu0(i)) : {f_map}")
p("")
p("связь nu0 с kappa через линейное L0: nu0(i) = L0(kappa(i) (+) 220)?")
pairs3 = [(kappa[i] ^ 220, nu0[i]) for i in range(15)]
L0 = solve_linear_map(pairs3)
if L0 is not None and all(apply_T(L0, x) == y for x, y in pairs3):
    p(f">>> ДА: L0(e_k) = {L0}")
else:
    p(">>> нет")
    # попробуем nu0(i) = L0(kappa(-i) (+) 220)
    for shift in range(15):
        for sgn in (1, -1):
            pr = [(kappa[(sgn * i + shift) % 15] ^ 220, nu0[i]) for i in range(15)]
            Lx = solve_linear_map(pr)
            if Lx is not None and all(apply_T(Lx, x) == y for x, y in pr):
                p(f">>> ДА при kappa(({sgn})*i+{shift} mod 15): L0(e_k) = {Lx}")
                break

with open("out_hunt_formula.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
