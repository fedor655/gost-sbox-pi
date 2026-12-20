"""
Поиск правила за kappa и nu.

Подозрение: nu(j) линейна по ДВОИЧНОЙ записи (j-1). Если так, nu задаётся
четырьмя константами, а не перестановкой из 16 элементов, и прошлый вывод
«параметры искали перебором» надо пересматривать.
"""
from gost import PI, GF

POLY = 0x11D
F = GF(POLY)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
V = [0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38, 48, 50, 52, 54]
DEC = {u ^ v: (u, v) for u in GF16 for v in V}
PRIM = [a for a in range(2, 256) if F.order(a) == 255]

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def solve_lin(pairs):
    """F2-линейное T с T(x)=y на всех парах; None если несовместно, иначе функция T."""
    basis = []
    for m, v in pairs:
        for bm, bv in basis:
            hb = bm.bit_length() - 1
            if (m >> hb) & 1:
                m ^= bm
                v ^= bv
        if m == 0:
            if v != 0:
                return None
        else:
            basis.append((m, v))
            basis.sort(key=lambda t: -t[0])

    def T(x):
        r = 0
        for bm, bv in basis:
            hb = bm.bit_length() - 1
            if (x >> hb) & 1:
                x ^= bm
                r ^= bv
        return r if x == 0 else None
    return T


def params_for(alpha):
    """kappa, nu, kappa* для данного примитивного элемента."""
    EXP, LOG = F.table(alpha)
    kappa, nu = {}, {}
    for i in range(15):
        for j in range(1, 17):
            u, v = DEC[PI[EXP[(17 * i + j) % 255]]]
            if i in kappa and kappa[i] != u:
                return None
            if j in nu and nu[j] != v:
                return None
            kappa[i], nu[j] = u, v
    kstar = (set(GF16) - set(kappa.values())).pop()
    return kappa, nu, kstar


p("=" * 78)
p("ЧАСТЬ 1.  nu(j) = T(j-1) для линейного T?")
p("=" * 78)
good_alpha = []
for alpha in PRIM:
    r = params_for(alpha)
    if r is None:
        continue
    kappa, nu, kstar = r
    T = solve_lin([(j - 1, nu[j]) for j in range(1, 17)])
    if T is not None and all(T(j - 1) == nu[j] for j in range(1, 17)):
        good_alpha.append(alpha)
p(f"примитивных элементов всего: {len(PRIM)}")
p(f"из них nu линейна по (j-1):  {len(good_alpha)}  ->  {good_alpha}")
p("")

if good_alpha:
    alpha = 2 if 2 in good_alpha else good_alpha[0]
    kappa, nu, kstar = params_for(alpha)
    T = solve_lin([(j - 1, nu[j]) for j in range(1, 17)])
    p(f"для alpha = {alpha}:")
    p(f"   nu(j) = T(j-1),  T задана образами битов:")
    for b in (1, 2, 4, 8):
        p(f"      T({b:>2}) = {T(b):>3}")
    p(f"   проверка на всех 16 значениях: "
      f"{all(T(j-1) == nu[j] for j in range(1,17))}")
    p(f"   значит nu — это 4 константы (16 бит), а не перестановка (44 бита)")
p("")

p("=" * 78)
p("ЧАСТЬ 2.  есть ли такое же правило у kappa?")
p("=" * 78)
alpha = 2
kappa, nu, kstar = params_for(alpha)
BETA = F.pow(alpha, 17)
p(f"alpha = {alpha}, beta = {BETA}, kappa* = {kstar}")
p(f"kappa = {[kappa[i] for i in range(15)]}")
p("")

tests = []
for c in GF16:
    tests.append((f"kappa(i) = T(beta^i) (+) {c}",
                  [(F.pow(BETA, i), kappa[i] ^ c) for i in range(15)]))
    tests.append((f"kappa(i) = T(beta^-i) (+) {c}",
                  [(F.pow(BETA, (-i) % 15), kappa[i] ^ c) for i in range(15)]))
    tests.append((f"kappa(i) = T(i) (+) {c}",
                  [(i, kappa[i] ^ c) for i in range(15)]))
    tests.append((f"kappa(i) = T(14-i) (+) {c}",
                  [(14 - i, kappa[i] ^ c) for i in range(15)]))
    tests.append((f"kappa(i) = T(alpha^i) (+) {c}",
                  [(F.pow(alpha, i), kappa[i] ^ c) for i in range(15)]))

found = []
for name, pairs in tests:
    T2 = solve_lin(pairs)
    if T2 is not None and all(T2(x) == y for x, y in pairs):
        found.append(name)
p(f"проверено форм: {len(tests)}")
if found:
    for n in found:
        p(f"   НАЙДЕНО: {n}")
else:
    p("   ни одна из линейных форм не подошла")
p("")

# показатели log_beta — вдруг там простая арифметика
LOG16 = {F.pow(BETA, t): t for t in range(15)}
m = [LOG16[kappa[i] ^ kstar] for i in range(15)]
p(f"m(i) = log_beta(kappa(i) (+) kappa*) : {m}")
hits = []
for a in range(1, 15):
    for b in range(15):
        if all(m[i] == (a * i + b) % 15 for i in range(15)):
            hits.append(f"m(i) = {a}*i + {b} mod 15")
        if all(m[i] == (a * (14 - i) + b) % 15 for i in range(15)):
            hits.append(f"m(i) = {a}*(14-i) + {b} mod 15")
p(f"аффинные формы m(i) = a*i+b mod 15: {hits if hits else 'нет'}")
p("")
p("перестановка m как таблица — проверяем, не является ли она степенной:")
pw = []
for e in range(1, 15):
    if all(m[i] == pow(i, e, 15) for i in range(15)):
        pw.append(f"m(i) = i^{e} mod 15")
p(f"   {pw if pw else 'нет'}")

with open("out_criterion.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
